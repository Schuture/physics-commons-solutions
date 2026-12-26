# PC-007082: Atomic (LANL TOPS) and Dust Opacity Escape-vs-Fallback Phase Boundaries in Sub-Eddington AGN Disk Winds

**Problem statement (`still_open`):** *"Over what physical conditions does the lifted mass escape as a wind or remain gravitationally bound and return?"* — pairing the **dust opacity** regime ($T \lesssim 1500\,\mathrm{K}$, outer disk / BLR) and the **atomic iron opacity peak** ($T \sim 1.4\text{–}3.5\times 10^5\,\mathrm{K}$, inner disk).

**Reproduce:** `bash work/PC-007082/run_all.sh` (uses `OMP_NUM_THREADS=2 NUMBA_NUM_THREADS=2`, no GPU; Part 1: `~63 s`, extra Part 1 checks: `~15 s`, Part 2: `218.1 s`, figures: `<2 s`; total `~5 min`). Real Los Alamos TOPS/OPLIB opacity tables are cached in `work/PC-007082/data/tops_tables.npz` (`fetch_lanl_tops.py` reproduces the live download from `https://aphysics2.lanl.gov/apps/` via `--refetch-tops`).

**Verdict:** `partial` — quantifies the physical escape-vs-bound phase boundaries for both dust-driven (global 2.5D spherical-gravity trajectories comparing density-dependent sublimation vs fixed-$T_{\rm sub}$ FRADO) and atomic-opacity-driven (1D hydrostatic + self-quenching vertical radiative-work trajectories using real LANL TOPS/OPLIB $\kappa_R, \kappa_P$) sub-Eddington AGN winds, while explicitly omitting 3D RMHD convective porosity/turbulence, photoionization suppression of LTE H/He opacity, UV/X-ray line-driven CAK forces, and relativistic radiation drag inside the ODE.

---

## Executive Summary

1. **Part 1 — Global dusty AGN disk escape-vs-fallback boundary (extending Owen & Lin 2025 `2511.02920v1`):**
   - We document two print discrepancies in `2511.02920v1` (verified verbatim against `arxiv.org/html/2511.02920v1`): (a) Eq. (13) prints $(T - T_{\rm evap})/\Delta T$, which must be $(T_{\rm evap} - T)/\Delta T$ so cold gas has $X_d \to 1$; (b) Eq. (16) omits the $\kappa$ factor required for global energy conservation $\int_0^\infty \Gamma_{\rm irr}\,\mathrm{d}z = \mu F_R$. Using exact Levermore–Pomraning FLD $\mathrm{d}J/\mathrm{d}z = -\rho\kappa F/(4\pi\lambda)$ (fixed after independent audit #54 removed an extra factor of 3), the nominal $\mu = 0.003152$ vertical atmosphere develops a flat radiation-supported dusty shelf of thickness **`13.13 H`** (`z_top = 39.72 H`, `max a = 0.595`, `T_mid = 28,043 K`, `tau_mid = 5.84e5`, `F_visc/F_acc = 1.009`), close to `2511.02920v1`'s reported `~20 H` plateau (with `41.95 H` at $\mu=0.001516$ and `0.89 H` at $\mu=0.02666$).
   - Using a singularity-free **cloud-centered log-polar quadrature** (infinite-sheet check: $F_z/F_0 = 1.0000000$, $cU/(2F_0) = 0.99990$, $|F_R|/F_0 = 8.84\times 10^{-17}$; ballistic energy conservation $1.44\times 10^{-11}$) across $M_\bullet = 10^6\text{–}10^9\,M_\odot$, $\Gamma \in [0.02, 0.95]$, $R_0 \in [1500, 10^5]\,r_g$, $Z/Z_\odot \in [0.1, 5]$, gray ($k_0=12.5\text{–}50$) and two-band UV/IR ($\gamma_{\rm UV}=1\text{–}30$) opacities:
     - **Escape at $Z = Z_\odot$ is shut off:** Over all 70 $(R_0, \Gamma)$ grid points at $M_\bullet=10^8\,M_\odot, Z=Z_\odot$, both fixed-$1500\,\mathrm{K}$ FRADO and density-dependent Owen & Lin (`OL25`) yield **zero escaping winds** (`frado_Z1_sh005`: 49 `no_launch`, 21 `failed_wind`; `ol25_Z1_sh005`: 54 `no_launch`, 16 `failed_wind`).
     - **Super-solar metallicity ($Z \ge 3\,Z_\odot$) or massive BHs ($10^9\,M_\odot$) open a narrow escape island** (`frado_Z3_sh005`: `4/70` escaping cells vs `ol25_Z3_sh005`: `3/70`). At $M_\bullet = 10^9\,M_\odot$ ($R = 2785\,r_g, Z = 3\,Z_\odot$, gray), `OL25` raises $\Gamma_{\rm esc}$ by **$1.77\times$** over FRADO (`0.172` vs `0.097`). At $M_\bullet = 10^8\,M_\odot, R = 6000\,r_g, Z = 5\,Z_\odot$, $\Gamma_{\rm esc}$ shifts from `0.137` to `0.141`.
     - **Density-dependent sublimation creates a re-entry shift and finite-$\tau_{\rm sub}$ sensitivity:** Along $R_0 = 6000\,r_g, Z = 3\,Z_\odot$, FRADO escapes only in a narrow tongue $\Gamma = 0.20\text{–}0.22$ ($z_{\max}=2.21\text{–}2.30\,R_0$) before failing at $\Gamma \ge 0.25$. Under `OL25` ($\rho_{\rm surf}=10^{-13}\,\mathrm{g\,cm^{-3}}, T_{\rm evap,0}=1199\,\mathrm{K}\to 957\,\mathrm{K}$ during expansion), $\Gamma = 0.20\text{–}0.25$ fails unless **$\tau_{\rm sub} \ge 5\,\mathrm{yr}$** (flipping `failed_wind` at $z_{\max}=0.44\text{–}0.50\,R_0$ to `escape` at $v_\infty = 349\text{–}2586\,\mathrm{km\,s^{-1}}$), while reversible re-condensation at large radius opens a separate escape point at $\Gamma = 0.40$ ($z_{\max}=3.40\,R_0$). Raising $\rho_{\rm surf}$ from $10^{-15}$ to $10^{-11}\,\mathrm{g\,cm^{-3}}$ boosts $T_{\rm evap,0}$ (`1096 -> 1312 K`) and lifts $z_{\max}$ nearly $10\times$ (`0.114 -> 1.061 R_0`).
     - **UV/IR opacity ratio $\gamma_{\rm UV}$ is non-monotonic:** At $R_0 = 12{,}000\,r_g, Z = Z_\odot$, raising $\gamma_{\rm UV}$ from $1\to 5$ enables FRADO escape ($\Gamma_{\rm esc}=0.641$; `OL25` still bound), whereas $\gamma_{\rm UV} \ge 7\text{–}30$ **shuts escape off again** via UV superheating of grains above sublimation.
     - **Photon-tiring ceiling** at $M_\bullet=10^8\,M_\odot, \Gamma=0.5, R=6000\,r_g$: $\dot{M}_{\max} = L_{\rm disk}/v_{\rm esc}^2 = 389.5\,M_\odot\,\mathrm{yr}^{-1}$ (vs $\dot{M}_{\rm acc}=1.30\,M_\odot\,\mathrm{yr}^{-1}$), so escaping dust winds are force/sublimation-limited rather than energy-limited.

2. **Part 2 — Atomic opacity (Fe + H/He bumps) escape-vs-fallback using real LANL TOPS/OPLIB tables (rebuilt on spike-free 1D hydrostatic vertical structure with one continuous launch rule after audit #54):**
   - Real gray Rosseland ($\kappa_R$) and Planck ($\kappa_P$) opacities from public **Los Alamos TOPS/OPLIB** (`https://aphysics2.lanl.gov/apps/`, the exact Planck-mean source cited by Jiang & Blaes 2020 `2006.08657`) across $Z/Z_\odot \in \{0.0, 0.1, 1.0, 3.0, 5.0\}$, $35\,T \in [5802, 2.90\times 10^6]\,\mathrm{K}$, $17\,\rho \in [10^{-14}, 10^{-6}]\,\mathrm{g\,cm^{-3}}$ (`0` NaNs). At $\rho = 10^{-8}\,\mathrm{g\,cm^{-3}}$ inside the Fe M-shell window $[1.4, 3.5]\times 10^5\,\mathrm{K}$, $\kappa_R/\kappa_{\rm es}$ peaks at **`1.19` ($Z=0$), `1.67` ($0.1$), `3.21` ($1.0$), `5.19` ($3.0$), `6.77` ($5.0\,Z_\odot$)**.
   - Consistent upward hydrostatic integration from $z=0$ to $\tau=2/3$ with $\Sigma = 8 F_0 / (9\alpha\Omega^3 H^2)$, linearly rising viscous flux $F(z) = F_0 \min(1, z/H)$, $P_{\rm mag} = \beta_{\rm mag}(P_{\rm gas} + P_{\rm rad})$, physical density-inversion cap $\rho \le 5\,\rho_0$ (asserted across all runs: `max_rho/rho_mid <= 5.00`, eliminating the earlier `10^5x` fake spike!), and **one continuous launch rule** (outermost $z\in[0.1H, z_{\rm phot}]$ where $\Gamma_{\rm eff}(z) > 1$, else photosphere $\tau=2/3$) reveals a **clean, dramatic answer to `still_open`**:
     - **Under optically thick Rosseland opacity, the Fe opacity bump produces overwhelmingly bound failed fountains (`16–23/48`) and no-launch zones (`24–46/48`), NOT escaping winds (`1/48` at $\Gamma=0.80, R_0=15\,r_g$)!** Specifically across `6 × 8 = 48` cells ($M_\bullet = 10^8\,M_\odot$, $R_0 \in [15, 500]\,r_g, \Gamma \in [0.03, 0.80]$, cooling):
       - **`Z=0.0` (metal-free control):** `no=18`, `fail=30`, **`esc=0`** (`max_kR_fe = 1.05 x k_es` — confirming **zero Fe-bump escape without metals**!).
       - **`Z=1.0, 3.0, 5.0` ($\beta_{\rm mag}=0$):** `no=29/30/31`, `fail=18/17/16`, **`esc=1/1/1`** (only the innermost highest-Eddington cell `R=15 r_g, Gamma=0.80`, with mildly relativistic Newtonian $v_\infty = 0.303 / 0.331 / 0.348\,c$, `W/E_esc = 0.51 / 0.78 / 0.95` — flagged `>0.3 c`!). `max_kR_fe` rises cleanly `1.05 -> 2.35 -> 3.13 -> 3.57 x k_es`.
       - **Smooth, continuous $R_0=60\,r_g$ slice (`Z=3, beta=0`):** All `Gamma = 0.05..0.80` cells launch right at the photosphere `tau = 0.7` (`T_l = 142–172 kK`, `Gamma_eff,0 = 2.47–2.70`), lift to `z_max = 0.07 -> 0.28 R`, deliver negligible net radiative work `W/E_esc = 0.000–0.006`, and **return as bound failed fountains** (no re-entry island!).
     - **Magnetic pressure support ($\beta_{\rm mag} = P_{\rm mag}/(P_{\rm gas}+P_{\rm rad})$) collapses the Fe-bump fountain zone:** Raising $\beta_{\rm mag}$ from `0 -> 1 -> 5 -> 10` at $Z=3\,Z_\odot$ lowers `max_kR_fe` from **`3.13 -> 2.66 -> 1.55 -> 1.55 x k_es`** and collapses bound fountain cells from **`17 -> 23 -> 3 -> 1`** (raising `no_launch` from **`30 -> 44 -> 46/48`**!), leaving only the single inner `R=15 r_g, Gamma=0.80` cell escaping.
     - **Black-hole mass sweep ($\Gamma=0.30, Z=3, R_0=50\,r_g$, Rosseland cooling):** **ALL FIVE masses (`1e6, 1e7, 1e8, 5e8, 1e9 M_sun`) are bound (`failed_wind` or `no_launch`, `z_max = 0.12–0.49 R`, `W/E_esc = 0.00–0.12`)** — consistent with Jiang, Davis & Stone (`1601.06836`) and Jiang & Blaes (`2006.08657`) finding puffed-up convective turbulence and fountains, not steady escaping outflows, at `5e8 M_sun`.
     - **Optically thin Planck-mean upper bound (`tau_blend`):** Bridging $\kappa_R \to \kappa_P$ as $\tau \to 0$ drives escape in **`24/48` ($Z=1$)** and **`21/48` ($Z=3$)** cells (all 20–21 escaping cells exceed `0.3 c`, raw Newtonian `v_inf > c` NOT reported as physical speeds). **Thus, sub-Eddington Fe-bump lifting yields bound fountains when optically thick, and can only unbind substantial gas if parcels become optically thin and remain exposed to the large Planck/line opacity before photoionization strips the ions.**

---

## 1. Sources Opened and Verified

Only directly opened URLs/papers are cited:

| Source / arXiv ID | Authors & Date | Sections Opened | Role |
|---|---|---|---|
| `2511.02920v1` | Owen & Lin (2025-11-04) | HTML Sec. 1, 3, 3.1–3.4, 4, 5.1, 6, 7, App. A | Dust opacity Eq. (12)–(15), vertical FLD Eqs. (5)–(11), Fig. 2 params |
| `2102.00336` | Naddaf, Czerny & Szczerba (2021) | HTML Sec. I, II, II.1–II.4, III, III.1, IV.9, V | Fixed-$T_{\rm sub}=1500\,\mathrm{K}$ 3D/2.5D FRADO baseline & shielding |
| `2006.08657` | Jiang & Blaes (2020) | HTML Sec. I, II.1, II.2, Fig. 1 caption, Disc. | $5\times 10^8\,M_\odot$ Fe-bump disk context; TOPS URL citation |
| `https://aphysics2.lanl.gov/apps/` | LANL TOPS/OPLIB web service | Live 2-step gray opacity query ($Z=0,0.1,1,3,5$) | Real tabulated $\kappa_R(T,\rho,Z)$ and $\kappa_P(T,\rho,Z)$ |
| `1601.06836` | Jiang, Davis & Stone (2016) | `abs/` page | Iron-bump thermal stabilization & vertical advection context |
| `2603.23642v1` | Scepi et al. (2026-03-24) | HTML Sec. 2.1, 4.1, 5 | Confirmed line-driven only (0 Fe-bump / 0 dust hits) |
| `2504.00117v1` | Dyda et al. (2025-03-31) | API abstract + HTML Sec. 2.1, 4 | Line-driven sub-Eddington wind context |
| `2310.18557v1` | Dyda, Davis & Proga (2023-10-28) | API metadata/abstract | Line-driven scattered X-ray context |
| `2107.14256v1` | Nomura, Omukai & Ohsuga (2021-07-29) | API metadata/abstract | Line-driven metallicity context |
| `2101.08839v1` | Davis & Tchekhovskoy (2021-01-21) | API metadata/abstract | AGN disk radiation/MHD review context |

*(Excluded after opening `abs/`/`html/` pages: `1605.07615` and `2003.11056`, which were wrong web-search IDs. `opalopacity.llnl.gov` returned curl exit 35 [SSL failure]; we used the official public LANL TOPS service cited by Jiang & Blaes 2020 instead.)*

---

## 2. Part 1: Dust-Driven Global Escape vs Fallback (`part1_dust_results.json`, `extra_part1_checks.json`)

### 2.1 Static 1D Vertical Atmosphere Benchmark vs Owen & Lin (2025) Fig. 2

Model: $M_\bullet = 10^8\,M_\odot$, $\dot{M} = 0.25\,M_\odot\,\mathrm{yr}^{-1}$, $R = 6.78\times 10^{16}\,\mathrm{cm}$ ($T_{\rm eff}=1090\,\mathrm{K}$), $Z = 3\,Z_\odot$, $\gamma' = 300$, $\alpha_{\rm MRI} = 0.01$, central luminosity $\dot{M} c^2 / 12$, flux limiter $\xi = 2$. Fixing the Eq. (13) sign (`T_evap - T`), restoring $\kappa$ in Eq. (16), and using exact Levermore–Pomraning FLD $\mathrm{d}J/\mathrm{d}z = -\rho\kappa F/(4\pi\lambda)$ gives:

| $\mu$ (flaring angle) | $z_{\rm top}/H_{\rm gas}$ | Dusty atm. $\Delta z/H_{\rm gas}$ ($0.01<X_d<0.99, \tau<10$) | $\max a = (\partial\ln\kappa/\partial\ln\rho)_T$ | $T_{\rm mid}$ [K] | $\tau_{\rm mid}$ | $F_{\rm visc}/F_{\rm acc}$ |
|---:|---:|---:|---:|---:|---:|---:|
| `0.001516` | 63.83 | 41.95 | 0.595 | 27,749 | $5.60\times 10^5$ | 0.962 |
| `0.003152` | 39.72 | 13.13 | 0.595 | 28,043 | $5.84\times 10^5$ | 1.009 |
| `0.026660` | 35.94 | 0.89 | 0.062 | 27,975 | $5.78\times 10^5$ | 0.998 |

*Note:* The nominal $\mu=0.003152$ profile (`fig1_dust_phase.png` panel a) exhibits a flat radiation-supported dusty shelf spanning `13.1 H` (`z ≈ 16–29 H`), close to `2511.02920v1`'s `~20 H` plateau, capped by a density inversion at `~29.5 H`. The $\mu$ trend runs opposite to `2511.02920v1`'s Fig. 2 caption because holding constant $\gamma'/\mu$ in $F(\tau)$ raises surface heating at larger $\mu$ (we shoot from fixed $P_{\rm top}=10^{-18}\,\mathrm{dyn\,cm^{-2}}$).

### 2.2 Global 2.5D Phase Maps & Sensitivity ($M_\bullet=10^8\,M_\odot$, $z_0/R_0=0.015$, `shield=0.05`)

| Map (`7 × 10 = 70` cells) | `no_launch` | `failed_wind` | `escape` | Key takeaway |
|---|---:|---:|---:|---|
| `frado_Z1_sh005` ($Z=Z_\odot$, gray) | 49 | 21 | **0** | Sub-Eddington solar gray dust fails to escape |
| `ol25_Z1_sh005` ($Z=Z_\odot$, gray) | 54 | 16 | **0** | Lower $T_{\rm evap}(\rho)$ shrinks launch zone further |
| `ol25_irrev_Z1_sh005` | 54 | 16 | **0** | Same as reversible at $Z=Z_\odot$ |
| `ol25_Z1_nosh` (no shadow cone) | 54 | 16 | **0** | Inner disk cone affects heating as well as radial push |
| `frado_Z1_uv10_sh005` ($\gamma_{\rm UV}=10$) | 49 | 21 | **0** | UV superheating destroys grains early |
| `ol25_Z1_uv10_sh005` ($\gamma_{\rm UV}=10$) | 52 | 18 | **0** | Same |
| `frado_Z3_sh005` ($Z=3\,Z_\odot$, gray) | 38 | 28 | **4** | Escapes at `(6000, 0.25)` and `(12000, 0.65–0.95)` |
| `ol25_Z3_sh005` ($Z=3\,Z_\odot$, gray) | 40 | 27 | **3** | Loses `(6000, 0.25)` escape; `v_inf` 3–4% lower at `12000` |

Key $\Gamma_{\rm esc}$ cuts (`None` = no escape up to $\Gamma=0.95$):
- $M_\bullet$ at constant $T_{\rm eff}$ ($Z=3$, gray): $10^6$ (`27850 r_g`): `None`/`None`; $10^7$ (`12927 r_g`): `None`/`None`; $10^8$ (`6000 r_g`): `0.215`/`None`; $10^9$ (`2785 r_g`): **`0.097` (FRADO) / `0.172` (`OL25`, $1.77\times$ higher)**.
- $Z$ at $M_\bullet=10^8, R_0=6000\,r_g$, gray: $Z \le 1$: `None`/`None`; $Z=3$: `0.215`/`None`; $Z=5$: **`0.137` / `0.141`**.
- $\gamma_{\rm UV}$ at $M_\bullet=10^8, R_0=12000\,r_g, Z=1$: $\gamma_{\rm UV}=1$: `None`/`None`; **$\gamma_{\rm UV}=5$: `0.641`/`None`**; $\gamma_{\rm UV}=10, 30$: `None`/`None`.
- Finite sublimation lag $\tau_{\rm sub}$ at $(R_0=6000\,r_g, \Gamma=0.25, Z=3, \text{gray})$: $\tau_{\rm sub} = 0.0, 0.1, 0.5, 1.0\,\mathrm{yr}$ all give `failed_wind` ($z_{\max}=0.44\text{–}0.50\,R_0$); **$\tau_{\rm sub} = 5, 20, 100\,\mathrm{yr}$ escape** ($v_\infty = 349, 2167, 2586\,\mathrm{km\,s^{-1}}$).
- Launch-height sensitivity at $(6000, 0.25, Z=3)$: `z0/R0 = 0.005, 0.015` fail; `0.030, 0.050` give FRADO escape (`v_inf=2071 km/s` at `0.030`), `OL25` bound (`z_max=0.63, 0.54 R_0`). *(Sharp `z_c/d < 0.05` shadow-cone edge causes `(6000, 0.25)` FRADO to flip between `escape` at `(40,28)` and `failed_wind` at `(48,32)` where `G=0.22` escapes and `G=0.25` fails.)*

![Part 1 dusty AGN atmosphere and escape phase maps](figs/fig1_dust_phase.png)

---

## 3. Part 2: Atomic Opacity (Real LANL TOPS/OPLIB) Escape vs Fallback (`part2_febump_results.json`)

### 3.1 Real LANL TOPS/OPLIB Table Summary

Downloaded directly from `https://aphysics2.lanl.gov/apps/` (10-element GS98-like mixture `H, He, C, N, O, Ne, Mg, Si, S, Fe`, $Z_\odot = 0.01624$, `35 T × 17 rho`, 0 NaNs). Peak $\kappa_R/\kappa_{\rm es}$ inside the Fe M-shell window $[1.4, 3.5]\times 10^5\,\mathrm{K}$ (and H/He ionization bump $[1, 6]\times 10^4\,\mathrm{K}$):

| $Z/Z_\odot$ | Fe peak @ $\rho=10^{-8}$ ($T_{\rm pk}$) | Fe peak @ $\rho=10^{-10}$ | $\kappa_P/\kappa_{\rm es}$ @ $\rho=10^{-10}$ | H/He peak @ $\rho=10^{-10}$ |
|---:|---:|---:|---:|---:|
| 0.0 | 1.19 (145 kK) | 0.99 | 1.24 | 7.78 |
| 0.1 | 1.67 (145 kK) | 1.28 | 5.21 | 8.55 |
| 1.0 | **3.21** (174 kK) | **1.84** | 41.07 | 9.80 |
| 3.0 | **5.19** (174 kK) | **2.39** | 123.32 | 10.66 |
| 5.0 | **6.77** (174 kK) | **2.75** | 205.73 | 11.01 |

![LANL TOPS/OPLIB Rosseland and Planck mean opacities](figs/fig2_tops_opacities.png)

### 3.2 Hydrostatic Escape-vs-Fallback Grid Across $(Z, \beta_{\rm mag}, \text{thermo}, \text{opacity})$ (`M_BH = 10^8 M_sun`, `6 × 8 = 48` cells)

All runs enforce `max(rho)/rho_mid <= 5.00` (zero `10^5x` density spike) and use one continuous launch rule (outermost `Gamma_eff > 1` in `[0.1 H, z_phot]`, else `tau = 2/3`). Every grid cell stores `rho_launch`, `T_launch`, `tau_launch`, `z_launch_R`, `max_rho_ratio`, and `launch_is_super` in `part2_febump_results.json`.

| Case | `no_launch` | `failed_wind` | `escape` | H/He-boosted | `>0.3 c` | $\max(\kappa_{R,\rm Fe}/\kappa_{\rm es})$ | Escaping cell(s) / $v_\infty$ |
|---|---:|---:|---:|---:|---:|---:|---|
| `Z0_b0_cool_R` ($Z=0$) | 18 | 30 | **0** | 29 | 0 | 1.05 | none |
| `Z1_b0_cool_R` ($Z=1$) | 29 | 18 | **1** | 18 | 1 | 2.35 | `(15, 0.8)`: `0.303 c`, `W=0.51` |
| `Z3_b0_cool_R` ($Z=3$) | 30 | 17 | **1** | 16 | 1 | 3.13 | `(15, 0.8)`: `0.331 c`, `W=0.78` |
| `Z5_b0_cool_R` ($Z=5$) | 31 | 16 | **1** | 15 | 1 | 3.57 | `(15, 0.8)`: `0.348 c`, `W=0.95` |
| `Z3_b1_cool_R` ($\beta_{\rm mag}=1$) | 24 | 23 | **1** | 23 | 1 | 2.66 | `(15, 0.8)`: `0.324 c`, `W=0.71` |
| `Z3_b5_cool_R` ($\beta_{\rm mag}=5$) | 44 | **3** | **1** | 7 | 1 | 1.55 | `(15, 0.8)`: `0.321 c`, `W=0.68` |
| `Z3_b10_cool_R` ($\beta_{\rm mag}=10$) | 46 | **1** | **1** | 1 | 1 | 1.55 | `(15, 0.8)`: `0.321 c`, `W=0.68` |
| `Z3_b0_adia_R` (adiabatic) | 28 | 19 | **1** | 1 | 0 | 3.13 | `(15, 0.8)`: `0.254 c`, `W=0.10` |
| `Z3_b0_iso_R` (isothermal $T_{\rm eff}$) | 30 | 16 | **2** | 1 | 1 | 3.13 | `(15, 0.8)`: `0.332 c`; `(30, 0.8)`: `0.192 c` |
| `Z1_b0_cool_tau` ($\kappa_R\to\kappa_P$) | 23 | 1 | **24** | 18 | 20 | 2.35 | *non-rel. bound* (`>0.3 c` / `>c`) |
| `Z3_b0_cool_tau` ($\kappa_R\to\kappa_P$) | 26 | 1 | **21** | 16 | 21 | 3.13 | *non-rel. bound* (`>0.3 c` / `>c`) |

*Relativistic caveat:* Every cell with `v_inf > 0.3 c` is explicitly counted above (`(15, 0.8)` in `Z=1,3,5` is mildly relativistic at `0.303–0.348 c`; `tau_blend` cells exceed `c` under Newtonian acceleration and are strictly optically thin **escape-threshold upper bounds**, NOT physical wind velocities).

**Black-hole mass dependence** ($\Gamma=0.30, Z=3\,Z_\odot, R_0=50\,r_g$, Rosseland cooling):
- $M_\bullet = 10^6\,M_\odot$: $T_{\rm mid}=6.48\times 10^5\,\mathrm{K}$, $\rho=7.1\times 10^{-9}$, `failed_wind` ($z_{\max}=0.22\,R, W=0.01$; `tau_blend`: escape).
- $10^7\,M_\odot$: $T_{\rm mid}=3.63\times 10^5\,\mathrm{K}$, $\rho=6.9\times 10^{-10}$, `no_launch` ($z_{\max}=0.36\,R$ from initial thermal kick, $W=0.06$).
- $10^8\,M_\odot$: $T_{\rm mid}=1.90\times 10^5\,\mathrm{K}$, $\rho=2.7\times 10^{-11}$, $\kappa_{R,\rm Fe}/\kappa_{\rm es}=1.86$ ($\beta=0$) vs $0.00$ ($\beta=5$), `failed_wind` ($z_{\max}=0.16\,R, W=0.00$; `tau_blend`: escape).
- $5\times 10^8\,M_\odot$ (Jiang & Blaes 2020 mass): $T_{\rm mid}=1.21\times 10^5\,\mathrm{K}$, $\rho=3.3\times 10^{-12}$, `failed_wind` ($z_{\max}=0.12\,R, W=0.00$).
- $10^9\,M_\odot$: $T_{\rm mid}=1.06\times 10^5\,\mathrm{K}$, $\rho=2.6\times 10^{-12}$, `no_launch`.

![Part 2 atomic opacity escape-vs-fallback phase maps](figs/fig3_febump_phase.png)

---

## 4. Verification & Convergence Checks

- **Part 1 analytic infinite-sheet quadrature check** ($z/R_{\rm out}=10^{-4}$): $F_z/F_0 = 0.99999998$, $cU/(2F_0) = 0.99990$, $|F_R|/F_0 = 8.84\times 10^{-17}$.
- **Part 1 ballistic energy conservation** ($\Gamma=0$): $\max|\Delta E| = 1.44\times 10^{-11}$.
- **Part 1 FRADO asymptotic limit** ($T_{\rm evap}\to 1500\,\mathrm{K}, \Delta T=0.5\,\mathrm{K}$): `z_max/R0 = 0.1661` vs FRADO `0.1591` ($4.4\%$ finite-width offset).
- **Part 1 quadrature & ODE convergence** ($R_0=3000\,r_g, \Gamma=0.02, Z=3$): `(28,20,1e-5)` $\to$ `0.02973`; `(40,28,1e-6)` $\to$ `0.02976`; `(64,40,1e-8)` $\to$ `0.02977`; `(96,60,1e-9)` $\to$ `0.02975` (`0.07%` across $3.4\times$ grid refinement; `E/Ek0 = -0.99966`).
- **Part 2 pure $\kappa_{\rm es}$ limit** ($\Gamma=0.30$): `no_launch`, $\Gamma_{\rm eff,0} = 0.300$ exactly.
- **Part 2 constant super-Eddington analytic limit** ($\kappa=5\kappa_{\rm es}, \Gamma_{\rm eff}=1.5$): $v_\infty = 56{,}877.7\,\mathrm{km\,s^{-1}}$ vs exact analytic $56{,}877.7\,\mathrm{km\,s^{-1}}$ (`0.000%` error).
- **Part 2 metal-free $Z=0$ Fe-window check** ($M_\bullet=10^8, \Gamma=0.30, R=50\,r_g$): `0.995 x k_es` (expect `~1.00`).
- **Part 2 interpolation & BDF `rtol` convergence** (`Z=1, R=50, Gamma=0.30`): `(linear, 1e-5)` $\to$ `z_max=0.1861, W=0.0024`; `(linear, 1e-7)` $\to$ `0.1512, 0.0021`; `(linear, 1e-9)` $\to$ `0.1512, 0.0021` (`0.00%`!); `(cubic, 1e-7)` $\to$ `0.1499, 0.0020` (`0.9%`).
- **Part 2 hydrostatic density-spike assertion:** `assert max_rho_ratio <= 5.01` passes on all 528+ trajectories.

---

## 5. Explicit Scope, Assumptions, and Weakest Steps

1. **No 3D RMHD convective porosity or radial advection:** As demonstrated by Jiang, Davis & Stone (`1601.06836`) and Jiang & Blaes (`2006.08657`), supersonic radiation-dominated convection creates porous low-density channels and vertical/radial advection; our 1D hydrostatic profile caps the density inversion at `rho_cap = 5.0 * rho_0` (hit across super-Eddington cells) rather than solving 3D convective transport.
2. **LTE H/He photoionization caveat:** LANL TOPS/OPLIB assumes LTE at $T_{\rm gas} = T_{\rm rad}$; central AGN UV/X-ray photoionization strips H/He above the photosphere and suppresses LTE H/He recombination opacity (which contributes to the `H/He-boosted` count in bound fountains and `tau_blend`).
3. **Non-relativistic radiative ODE & missing photon tiring/drag:** `v_inf > 0.3 c` cells (`(15, 0.8)` at `0.303–0.348 c` for Rosseland; `20–21` cells in `tau_blend`) omit special-relativistic inertia and radiation drag $(1 - 4v/3c)$; `tau_blend` is strictly an optically thin escape-threshold upper bound.
4. **1D/2.5D dust trajectory assumptions:** Clouds move ballistically with fixed conical expansion, single gray $k_0$, and sharp `z_c/d < 0.05` shadow-cone edge (causing discrete edge sensitivity at `(6000, 0.25)`). No UV/X-ray line-driven CAK force multiplier (`2107.14256v1`, `2310.18557v1`, `2504.00117v1`, `2603.23642v1`) is coupled here.
