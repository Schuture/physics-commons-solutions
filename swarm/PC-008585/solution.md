# PC-008585: Unified Pre-Threshold Intrinsic EMRI Formation Rates by Channel, Black-Hole Mass, and Redshift

**Problem statement:** Estimate the intrinsic extreme mass-ratio inspiral (EMRI) formation rate per unit comoving volume and source-frame time, $\mathcal{R}_c(M_\bullet, z) \equiv \mathrm{d}^3 N_c / (\mathrm{d}V_c\,\mathrm{d}t_{\rm src}\,\mathrm{d}\log_{10} M_\bullet)$ (in $\mathrm{Gpc}^{-3}\,\mathrm{yr}^{-1}\,\mathrm{dex}^{-1}$), as a function of central massive black-hole (MBH) mass $M_\bullet \in [10^4, 10^7]\,M_\odot$ and redshift $z \in [0, 4]$, **before imposing any detector threshold**, across all three formation channels: (1) classical two-body stellar relaxation, (2) Hills tidal separation of stellar-mass black-hole binaries (BBHs), and (3) wet gas-disk migration in active galactic nuclei (AGNs).

**Reproduce:** `bash run_all.sh` (from this directory, using `OMP_NUM_THREADS=2 NUMBA_NUM_THREADS=2`; ~16 min end-to-end: Stage 1 ~6.3 min at converged `F_safe=0.025`, Stage 2 ~2.6 min including converged `F_safe=0.025` same-profile Dehnen Monte Carlo checks, Stage 3 ~30 s, supplementary checks ~4.9 min including mass-segregated Dehnen reconciliation, 10-factor Sobol, legacy flux-exponent cosmic ablation, and out-of-sample Table 1 / 5-seed MC uncertainty checks, figures ~2 s). All numeric outputs are stored in `data/`.

**Verdict:** `partial` — implements the published Alush, Stone & Hughes (2026) and Gair & Glampedakis (2006) geodesic GW flux prescriptions without any tuned parameters (independently reproducing all 8 rows of Alush+26 Table 1 within `0.87–1.07×`), reconciles the 2026 classical relativistic-correction discrepancy, audits the Xue et al. (2026) AGN-disk table and its interpolation/lifetime sensitivity, computes pre-threshold $\mathcal{R}_c(M_\bullet, z)$ and host-/CO-mass-conserving Sobol variance budgets, and explicitly bounds the unvalidated Hills mass extrapolation away from $4\times 10^6\,M_\odot$. Framed as `partial` because Hills rates away from the single $4\times 10^6\,M_\odot$ benchmark are an unvalidated static-profile extrapolation (spanning `1.5–10.9 yr^-1` fiducial across MC-based models, or up to `28.4 yr^-1` under the biased analytic denominator), AGN-disk rates depend by $\sim 2\times$ on linear-vs-logarithmic interpolation of Xue et al. Table 2 (which itself does not reproduce their stated `0.025–0.39 Gpc^-3 yr^-1` local range) and extrapolate below $10^5\,M_\odot$, dry NSC parameters do not evolve with $z$, and Gair & Glampedakis (2006) strong-field fluxes underestimate exact Teukolsky losses at small $r_p$ (contributing a `+11%` classical sensitivity when Alush+26 Eqs. 22–25 $F_{E,L_z,Q}$ fits are applied).

---

## Executive Summary

1. **Published relativistic flux implementation & resolution of the 2026 classical discrepancy (`2603.09547` $\sim 8\times$ vs `2610.18964` $\sim 2\text{–}4\times$):**
   - We reproduce Feng & Tang (`2603.09547v1`) Table 1 across all 18 $(M_\bullet, \gamma)$ rows (max relative error **`9.04%` at $M_\bullet=10^5\,M_\odot,\gamma=2$** [`R_N`]; `8.43%` at $10^6, \gamma=2$; $<0.5\%$ for $\gamma\le 1.75$) and derive their exact scaling laws: $a_{\rm cri}^{\rm FT}/a_{\rm cri}^{\rm N} = 2^{5/[2(3-\gamma)]}$ and $\Gamma^{\rm FT}/\Gamma^{\rm N} \simeq 2^{5(9-4\gamma)/[4(3-\gamma)]}$. Their energy-dependent $L_{\rm lc}(E)$ changes rates by $<0.4\%$ (`ELlc_only = 0.9962–1.0000`); the $1.8\text{–}10.8\times$ jump comes from inserting $r_{p,\rm lc}=4\,r_g$ into Keplerian Peters (1964) together with step-function $S(a)$ and single-mass $\eta_\bullet=1$.
   - Replacing our earlier ad-hoc `F_E * (r_{p,Kep}/r_p)^2` factor with the **exact published prescriptions** of Alush, Stone & Hughes (`2610.18964v1`) — exact Schwarzschild geodesic turning points $(r_p, r_a) \to (p_{\rm geo}, e_{\rm geo})$ with pure Peters (1964) Eq. (2) fluxes for 2D geodesics, exact Kerr geodesic turning points $(r_p, r_a) \to (p, e, \iota)$ with Gair & Glampedakis (2006, `gr-qc/0510129`) Eqs. (20), (59), (60) for 3D Kerr (unit-tested to `0.081%` max $\dot{E}$ error across all 22 rows of GG06 Table I, with **no** $F_{E,L_z,Q}$ and **no** tuned exponent), and Alush+26's Eq. (28) $M_\star(<r_{\rm inf}) = 2 M_\bullet$, Eq. (11) $\ln\Lambda = \ln(0.4 M_\bullet/m_{\rm CO})$, Eq. (31) loss-cone flux, and Sec. IV diffusive-regime boundaries ($e_{\rm init}=0.999, L/L_c \le 0.2, a \le r_{\rm inf}/3$) — yields a **parameter-free independent match to all 8 benchmarks of Alush+26 Table 1 within `0.87–1.07×`** at converged `F_safe=0.025`:
     - $10^6\,M_\odot$: `2D_Kepler` `6.62e-9` vs `7.20e-9` (`0.92`), `2D_Geod` `1.39e-8` vs `1.30e-8` (`1.07`), `3D_0.5` `1.66e-8` vs `1.90e-8` (`0.87`), `3D_0.9` `2.59e-8` vs `2.80e-8` (`0.92`), `3D_0.99` `2.88e-8` vs `3.10e-8` (`0.93`).
     - $10^4\,M_\odot$: `2D_Kepler` `1.74e-8` vs `1.90e-8` (`0.92`), `2D_Geod` `1.89e-8` vs `2.10e-8` (`0.90`), `3D_0.9` `1.91e-8` vs `2.10e-8` (`0.91`; cliffhanger fraction `0.60`, matching Mancieri+24 `2409.09122v2` up to $\sim 55\%$).
   - **Flux-prescription sensitivity (fiducial setup, $z \le 4$):** Primary published 3D Kerr $\chi=0.9$ GG06 gives **`224.9 yr^-1`** relaxation (`241.4 yr^-1` total). Multiplying GG06 by Alush+26 Eqs. (22)–(25) Teukolsky strong-field fits $F_{E,L_z,Q}$ raises relaxation by `+11.1%` to **`249.8 yr^-1`** (`266.3` total). Using 2D Schwarzschild geodesic Peters gives `186.8` (`203.3` total); stripping geodesic $(p, e)$ and GG06 back to Keplerian Peters with Kerr IBSO only drops relaxation to `142.2` (`158.7` total); 2D Keplerian Peters gives `114.5` (`131.0` total). Under the legacy `M_enc = M_BH` setup, varying the removed ad-hoc factor `F_E*(r_{p,Kep}/r_p)^alpha` shifts $10^6$ Schw. from `1.53e-8` (`FE, exp=2`) to `9.13e-9` (`noFE, exp=0`) and $4\times 10^6$ Kerr `0.9` from `1.78e-8` to `9.35e-9`, shifting legacy cosmic relaxation across `106.0–149.5 yr^-1` (`exp = 0` to `3.5`).

2. **Hills BBH capture benchmark ($4\times 10^6\,M_\odot$) and unvalidated mass extrapolation ($M_\bullet \in [10^4, 10^7]\,M_\odot$):**
   - Direct Numba restricted 3-body Hill RK4 integration yields $f_{\rm sep}(\beta)=0.571$ at $\beta=1.0$ ($0.637$ at $1.5$, $0.808$ at $5.0$; pinhole-weighted $58.5\%$ vs Sersante+26 `2610.13294v1` $64\%$) and median energy kick **`|D| = 0.667 [0.389, 0.840]`** at $\beta=1.0$. Captured-BH evolution now uses the same published 2D Schwarzschild geodesic Peters prescription (no `F_E`, no `geo_fac`), giving `med_a_cap = 2.44e-3 pc`, `f_cap->EMRI = 94.4%` (`48.0%` with Sersante+26 Eq. 16's $t_{\rm comb}=100\,\mathrm{Myr}$ SE cutoff vs `59%`), and `mean_e_pl = 0.043` (vs `0.034`).
   - At the sole external benchmark ($4\times 10^6\,M_\odot, \sigma=88\,\mathrm{km/s}, a_{\rm BBH}=0.1\,\mathrm{AU}, \mu_b=1$), our uncalibrated static ratio is **`1.418`** (`1.439` at Gültekin $\sigma$, analytic Dehnen), **`10.51–13.83`** (same-profile Dehnen $\gamma=1.5$ MC $\le 4r_{\rm inf}$ / $\le r_{\rm inf}$), and **`20.23`** (`20.37` Gültekin, Stage 1 $\gamma=1.5$ MC), against Sersante+26's evolving 2D Fokker–Planck **`0.116`** (`156 / 1,344`). This gap decomposes into static-vs-evolving BBH supply (`2.43%` vs `1.04%`, `2.33×`), `f_sep` (`0.91×`), `f_cap->EMRI` (`94.4%` at 10 Gyr vs `59%`; `48.0%` at $t_{\rm comb}=100\,\mathrm{Myr}$), and unsegregated static $\gamma=1.5$ classical rates (`2.65e-9`–`5.11e-9 yr^-1` MC, `3.78e-8` biased analytic) vs Sersante+26's mass-segregated evolving FP rate (`1.344e-7 yr^-1`). Directly adding a mass-conserving ($N_{\rm BH}=80{,}000$) mass-segregated Dehnen cusp ($\gamma_{\rm BH}=2.00\text{–}2.15$) plus $t_{\rm comb}=100\,\mathrm{Myr}$ drives the classical rate to `6.97e-8`–`3.15e-7 yr^-1` and reconciles the uncalibrated anchor ratio down to **`0.391–0.087`**, bracketing `0.116`.
   - Across $[10^4, 10^7]\,M_\odot$, the biased analytic Dehnen denominator exceeded Stage 1's $\gamma=1.5$ MC rate by `1.48–17.32×` (driving a spurious `28.35 yr^-1` cosmic Hills rate). Using Stage 1's converged $\gamma=1.5$ MC rate (anchor rescaling factor **`0.0057`**) lowers fiducial Hills ($z \le 4$) to **`4.00 yr^-1`**, closely matching same-profile Dehnen MC (`4.16 yr^-1` $\le r_{\rm inf}$, `5.29 yr^-1` $\le 4r_{\rm inf}$) and a constant `0.116` anchor (`5.42 yr^-1`).
   - **Narrowed claim:** All Hills rates away from $4\times 10^6\,M_\odot$ remain an **unvalidated static-profile extrapolation**. Below $10^5\,M_\odot$, static `frac_rt_10Gyr = 1.92–20.38` exceeds unity; enforcing a 10 Gyr closed-cluster depletion cap lowers fiducial Hills to **`1.53–1.64 yr^-1`** (and extending $\gamma_{\rm BH}=2.00 + t_{\rm comb}=100\,\mathrm{Myr}$ across mass gives `4.22–10.85 yr^-1`).

3. **AGN-disk local-rate audit, Table 2 interpolation sensitivity, and unified pre-threshold rates ($M_\bullet\in[10^4, 10^7]\,M_\odot, z\in[0,4]$):**
   - **Direct check vs Xue+26 (`2605.29305v1`) local rate for $\xi_2$ (`0.025–0.39 Gpc^-3 yr^-1`):** Log-rate interpolation of Table 2 on $[10^5, 10^7]\,M_\odot$ gives `0.0090–0.0931 Gpc^-3 yr^-1`; linear-in-rate interpolation (`RegularGridInterpolator` on $\Gamma_{\rm EMRI}$, matching Xue+26 Fig. 2) gives **`0.0147–0.1980 Gpc^-3 yr^-1`** (`0.0185–0.2743` on Fig. 6's $[10^{4.75}, 10^{7.25}]\,M_\odot$ span). Xue+26 Fig. 2 side panels confirm $\mathrm{d}\log_{10} M$ integration on $[10^5, 10^7]\,M_\odot$ to $\sim 1\text{–}2\%$, and Table 2's strict $l_E$-cell-maximum ceiling is **`0.0268–0.4166 Gpc^-3 yr^-1`** (`0.0332–0.4807` 2D 4-corner max) — showing Xue+26's stated `0.025–0.39` sits at `93–94%` of the cell-maximum ceiling and does not follow from Table 2 + Eqs. (18)–(22) under standard interpolation.
   - **Interpolation & lifetime sensitivity:** Linear vs log-rate interpolation roughly doubles disk totals: fiducial (`100 Myr`) `6.29 -> 12.53 yr^-1`, conservative `1.75 -> 4.10`, optimistic at Xue+26's `100 Myr` baseline `150.79 -> 300.43`, and optimistic with our added `5×` burst factor for `20 Myr` `753.97 -> 1502.16 yr^-1`. Extrapolated wet cosmic shares below $10^5\,M_\odot$ (`M_BH^0.5`) are **`4.2%`** (fiducial), **`0.1%`** (conservative), **`33.9%`** (optimistic `100` or `20 Myr`), and **`0.4%`** (wet no-int).
   - **Revised unified pre-threshold rates** (published Alush+26/GG06 fluxes, linear Table 2, Stage 1 $\gamma=1.5$ MC Hills scaling, strict host $f_{\rm AGN}+f_{\rm quies}=1$ and CO-mass $(1-\mu_b)$ conservation, Neumayer+20 $f_{\rm NSC}$, Shen+20 Global Fit A QLF evolution):
     - **Fiducial** (`Barausse12`, Kerr $\chi=0.9$ GG06, $\eta_\bullet=10^{-2}$, $\mu_b=0.2$, $\Phi_2/\xi_1$, recoil ON, $t_{\rm AGN}=100\,\mathrm{Myr}$): $z=0$ **`0.442 Gpc^-3 yr^-1`** (`0.411` cls / `0.007` Hil / `0.024` wet); $z\le 4$ **`241.4 yr^-1`** (`224.9` [flux sens. `142.2–249.8`] / `4.0` [extrap. `1.5–10.9` MC, `28.4` analytic] / `12.5` [log-interp `6.3`]). Classical dominates `94.6%` of $(M_\bullet, z)$ (wet `5.4%`).
     - **Conservative** (`Gair10`, $f_{\rm NSC,low}$, Schw., $\mu_b=0.05$, $\Phi_1/\xi_1$, recoil ON, `100 Myr`): $z=0$ **`0.030 Gpc^-3 yr^-1`**, $z\le 4$ **`16.7 yr^-1`** (`12.5` / `0.10` / `4.1` [log `1.75`]).
     - **Optimistic, recoil ON at Xue+26 `100 Myr` baseline** (`Barausse12`, $f_{\rm NSC}=1$, segregated cusp, log-flat Hills $\mu_b=0.5$, $\Phi_3/\xi_2$): $z=0$ **`1.102 Gpc^-3 yr^-1`**, $z\le 4$ **`677.6 yr^-1`** (`351.1` / `26.0` / `300.4` [log `150.8`]; classical `59.1%`, wet `40.9%`).
     - **Optimistic, recoil ON with added `5×` factor for `20 Myr` lifetime**: $z=0$ **`2.732 Gpc^-3 yr^-1`**, $z\le 4$ **`1879.3 yr^-1`** (`351.1` / `26.0` / `1502.2` [log `754.0`]; wet `94.1%`, classical `5.9%`).
     - **Wet no-interaction reference** (fiducial dry + $\Phi_2/\xi_2$, no recoil, `100 Myr`): $z=0$ **`1.387 Gpc^-3 yr^-1`**, $z\le 4$ **`2016.2 yr^-1`** (`222.7` / `4.0` / `1789.6` [log `1451.4`]; wet `51.6%`, classical `48.4%`).
   - **Host- and CO-mass-conserving Sobol variance decomposition** (`Saltelli`, $N_{\rm base}=32{,}768$): at fixed $\eta_\bullet=10^{-2}$, $\log_{10} R_{\rm tot}(z\le 4)$ spans `[1.72, 2.42, 3.08]` (`52–1202 yr^-1`), dominated by **`AGN_demography_ERDF` ($S_T = 0.493$)** and **`Wet_recoil_toggle` ($S_T = 0.423$)** (~92% combined), while `BHMF_slope_model` is `0.063`, `GR_Kerr_spin` is **`0.007`**, and `Hills_binary_frac` is `0.003` (`0.791` of `Hil/Cls`). With $\eta_\bullet \in [0.01, 0.10]$: `AGN_demog` `0.364`, `Wet_recoil` `0.284`, `BHMF` `0.194`, `CO_frac_10x` `0.165`, `GR_Kerr_spin` `0.021`.

---

## 1. Sources Opened and Verified

| arXiv ID | Authors & Date | Sections Opened | Role |
|---|---|---|---|
| `2603.09547v1` | Feng & Tang (2026-03-10) | Full HTML (Sec. I–V, Table 1) | Schwarzschild loss-cone $\sim 8\times$ claim & ablation target |
| `2610.18964v1` | Alush, Stone & Hughes (2026-10-13) | Full HTML (Sec. I–VII, Eqs. 1–32, Table 1, App. D–E) | Kerr 3D geodesic MC benchmark, cluster normalization & flux prescription |
| `gr-qc/0510129` | Gair & Glampedakis (2006) | Full LaTeX source (Eqs. 20, 44–46, 56–60, Table I) | Exact hybrid Kerr GW fluxes ($\dot{E}, \dot{L}_z, \dot{Q}$) & 22-row Table I unit test |
| `2409.09122v2` | Mancieri, Broggi, Bonetti & Sesana (2025-02-05) | HTML (Sec. 2.1, 3.1, 4.1–4.2, 5) | Cliffhanger threshold ($M_\bullet \lesssim 3\times 10^5\,M_\odot$, $\le 55\%$) |
| `2610.13294v1` | Sersante et al. (2026-10-09) | HTML (Sec. 2.1–2.3, Eq. 16, Sec. 3–4) | Hills BBH anchor ($4\times 10^6\,M_\odot$, `156` vs `1,344`, $\mu/(1-\mu)$, $t_{\rm comb}=100\,\mathrm{Myr}$) |
| `2605.29305v1` | Xue, Haiman, Tagawa & Bartos (2026-05-28) | HTML (Sec. II–IV, Figs. 2 & 6, Tables 1–3, Eqs. 17–24) | Wet AGN Table 2 rates, ERDFs $\xi_{1,2}$, BHMFs $\Phi_{1..4}$, local rate & Table 3 |
| `1703.09722v2` | Babak et al. (2018-04-11) | HTML (Sec. II, Eqs. 5–6, Table 1) | `Barausse12`, `Gair10` BHMFs & $z\le 4.5$ reference rates |
| `2001.02696` | Shen et al. (2020) | HTML (Sec. 3.1, 4.1–4.2, Eqs. 11, 14, Table 4) | Bolometric QLF redshift evolution (Global Fit A) |
| `2001.03626` | Neumayer, Seth & Böker (2020) | HTML (NSC occupation fraction) | $f_{\rm NSC}(M_\star)$ peak $\gtrsim 80\%$ near $10^9\,M_\odot$ |
| `2101.09146v6` | Pan & Yang (2021-06-15) | Abstract | Background wet-channel context |
| `2110.10175v2` | Volonteri, Habouzit & Colpi (2022-04-15) | Abstract | Problem context |

---

## 2. Stage 1: Relativistic Loss-Cone Reconciliation & Published-Flux Classical Rates (`F_safe=0.025`)

### 2.1 Feng & Tang (2026) Ablation Ladder

$$a_{\rm cri} \propto r_{p,\rm lc}^{-5/[2(3-\gamma)]} \implies \frac{a_{\rm cri}(4\,r_g)}{a_{\rm cri}(8\,r_g)} = 2^{5/[2(3-\gamma)]}, \qquad \frac{\Gamma(4\,r_g)}{\Gamma(8\,r_g)} \simeq 2^{5(9-4\gamma)/[4(3-\gamma)]}$$

All 18 rows in `data/stage1_results.json` agree with FT Table 1 to $<0.5\%$ for $\gamma \le 1.75$ and max **`9.04%` at $M_\bullet=10^5\,M_\odot,\gamma=2$ (`R_N`)** (`8.43%` at $10^6, \gamma=2$); `ELlc_only = 0.9962–1.0000`.

### 2.2 Schwarzschild Parabolic Geodesic Zoom-Whirl Check

$\Delta E_{\rm quad,geo}/\Delta E_{\rm Kep}$ at fixed $L$: `18.23` ($L=4.02$), `13.21` (`4.05`), `9.85` (`4.10`), `6.21` (`4.25`), `4.17` (`4.50`), `2.75` (`5.00`), `1.87` (`6.00`), `1.38` (`8.00`), `1.14` (`12.00` vs $(r_{p,\rm Kep}/r_{p,\rm Schw})^{7/2}=1.11$).

### 2.3 Published Flux Prescription, Independent Table 1 Benchmark, and Flux Ablation

Following Alush, Stone & Hughes (2026, Secs. II–V & App. E), we evolve the conserved geodesic integrals $(E, L_z, Q)$ directly with **zero tuned flux parameters**:
- **2D Kepler (`mode=0`):** Keplerian $(a, e_{\rm Kep})$ with $L_{\rm IBCO} = 4\,r_g$ ($r_{p,\min} = 8\,r_g$) and Peters (1964) Eq. (2) fluxes.
- **2D Geodesics (`mode=1`, Schwarzschild):** Exact Schwarzschild radial turning points $(r_p, r_a)$ from $(E^2 - 1)r^3 + 2 r^2 - L^2 r + 2 L^2 = 0$, defining geodesic $p_{\rm geo} = 2 r_a r_p / (r_a + r_p)$ and $e_{\rm geo} = (r_a - r_p)/(r_a + r_p)$, plugged into pure **Peters (1964)** Eq. (2) fluxes (no $F_E$, no tuned exponent). Because relativistic steepening of the effective potential reduces $r_p$ from $8\,r_g$ (Keplerian) to $4\,r_g$ (geodesic) at fixed $L \to 4\,r_g$, geodesic Peters naturally boosts $\Delta E_{\rm GW} \propto p_{\rm geo}^{-7/2}$ and $\Delta L_{\rm GW} \propto p_{\rm geo}^{-2}$.
- **3D Kerr Geodesics (`mode=2`):** Exact Kerr radial turning points $(r_p, r_a)$ from $R(r) = -(1-E^2)r^4 + 2 r^3 - [L_z^2 + Q + \chi^2(1-E^2)]r^2 + 2[(L_z - \chi E)^2 + Q]r - \chi^2 Q = 0$, defining $(p, e, \iota)$ with $\tan^2\iota = Q/L_z^2$, plugged into exact **Gair & Glampedakis (2006)** Eqs. (20), (59), (60) (with Eqs. 44–45, 56–58; unit-tested to **`0.081%`** max error on $\dot{E}$ and **`0.164%`** on regular $\dot{L}_z$ across all 22 Hybrid rows of GG06 Table I). As Alush+26 explicitly state in Sec. III, their production runs retain raw GG06 fluxes **without** Eqs. (22)–(25) $F_{E,L_z,Q}$; we test `GG06 * F_{E,L_z,Q}` (`mode=3`) separately as a strong-field sensitivity bound.
- **Cluster normalization & boundaries:** Exact Alush+26 Eq. (28) ($M_\star(<r_{\rm inf}) = 2 M_\bullet$, fixing our previous factor-of-2 underprediction at $10^4\,M_\odot$), Eq. (11) ($\ln\Lambda = \ln(0.4 M_\bullet/m_{\rm CO})$), Eq. (31)–(32) orbit-averaged diffusion and loss-cone flux, and Sec. IV diffusive boundaries ($e_{\rm init}=0.999$, $L/L_c \le 0.2$, $a \le r_{\rm inf}/3$).

Independent benchmark vs Alush+26 Table 1 (`F_safe=0.025, n_orbits=1400/bin`, zero free parameters):

| Benchmark ($F_{\rm safe}=0.025$, published fluxes) | Ours [$\mathrm{yr}^{-1}$] | Alush+26 Table 1 [$\mathrm{yr}^{-1}$] | Ratio | Cliffhanger frac. |
|---|---:|---:|---:|---:|
| $10^6\,M_\odot$, 2D Kepler (Kep. Peters) | $6.619\times 10^{-9}$ | $7.20\times 10^{-9}$ | **0.92** | 0.00 |
| $10^6\,M_\odot$, 2D Schw. Geo. (geo. Peters) | $1.393\times 10^{-8}$ | $1.30\times 10^{-8}$ | **1.07** | 0.06 |
| $10^6\,M_\odot$, 3D Kerr $\chi=0.5$ (GG06) | $1.661\times 10^{-8}$ | $1.90\times 10^{-8}$ | **0.87** | 0.12 |
| $10^6\,M_\odot$, 3D Kerr $\chi=0.9$ (GG06) | $2.587\times 10^{-8}$ | $2.80\times 10^{-8}$ | **0.92** | 0.34 |
| $10^6\,M_\odot$, 3D Kerr $\chi=0.99$ (GG06) | $2.879\times 10^{-8}$ | $3.10\times 10^{-8}$ | **0.93** | 0.39 |
| $10^4\,M_\odot$, 2D Kepler (Kep. Peters) | $1.739\times 10^{-8}$ | $1.90\times 10^{-8}$ | **0.92** | 0.54 |
| $10^4\,M_\odot$, 2D Schw. Geo. (geo. Peters) | $1.888\times 10^{-8}$ | $2.10\times 10^{-8}$ | **0.90** | 0.59 |
| $10^4\,M_\odot$, 3D Kerr $\chi=0.9$ (GG06) | $1.907\times 10^{-8}$ | $2.10\times 10^{-8}$ | **0.91** | 0.60 |

*Out-of-sample Table 1 check & 5-seed MC uncertainty (`data/extra_checks.json`):* Running the exact same zero-parameter code on Alush+26 Table 1's other two compact-object masses (`800/bin, F_safe=0.025`) matches all 6 $m_{\rm CO}=1.4\,M_\odot$ ($\eta_\bullet=10^{-2}$) benchmarks within **`0.79–1.33×`** ($10^6$: `9.82e-9` [`1.33`], `2.20e-8` [`1.16`], `3.14e-8` [`0.79`]; $10^4$: `5.17e-8` [`1.23`], `9.48e-8` [`1.17`], `1.002e-7` vs `1.00e-7` [`1.00`]), and at $m_{\rm CO}=50\,M_\odot$ ($\eta_\bullet=5\times 10^{-3}$) reproduces the exact relative GR and cliffhanger ratios (`1e6` Geod/Kep `1.86` vs `1.88`, Kerr/Geod `1.17` vs `1.06`; `1e4` `1.07` vs `1.00`) while sitting `1.76–3.03×` higher in normalization (consistent with omitted mass-dependent dynamical-friction drift at $50\,M_\odot$ where $L_{\rm up}/L_c = 0.089$). Across 5 independent random seeds (`1000/bin, F_safe=0.025`), 1$\sigma$ MC uncertainties are **`2.1%`** (`1e6` 2D Kepler: `6.66 ± 0.14e-9`), **`2.8%`** (`1e6` 2D Geod: `1.37 ± 0.04e-8`), **`7.8%`** (`1e6` 3D Kerr 0.9: `2.47 ± 0.19e-8`), and **`5.8%`** (`4e6` 3D Kerr 0.9: `1.41 ± 0.08e-8`), explaining the single-seed scatter across `800–1400/bin` runs.

Flux-prescription & legacy-exponent ablation (`data/stage1_results.json`, `data/stage3_results.json`, `data/extra_checks.json`):

| Flux prescription | $R(10^6)$ [$\mathrm{yr}^{-1}$] | $R(4\times 10^6)$ [$\mathrm{yr}^{-1}$] | Fiducial $z=0$ cls / tot [$\mathrm{Gpc}^{-3}\,\mathrm{yr}^{-1}$] | Fiducial $z\le 4$ cls / tot [$\mathrm{yr}^{-1}$] |
|---|---:|---:|---:|---:|
| **Published 3D Kerr $\chi=0.9$ GG06 (primary)** | **`2.74e-8`** (`2.59e-8` at `1400/bin`) | **`1.36e-8`** | **`0.411` / `0.442`** | **`224.9` / `241.4`** |
| 3D Kerr $\chi=0.9$ GG06 $\times F_{E,L_z,Q}$ (Alush Eqs. 22–25) | `3.00e-8` (`3.40e-8` at `1000/bin`) | `1.97e-8` | `0.457` / `0.487` | `249.8` / `266.3` |
| Published 2D Schw. Geodesic (geodesic Peters) | `1.38e-8` | `8.71e-9` | `0.341` / `0.372` | `186.8` / `203.3` |
| 3D Kerr $\chi=0.9$ IBSO + Keplerian Peters (ablation) | `1.07e-8` | `6.71e-9` | `0.260` / `0.291` | `142.2` / `158.7` |
| Published 2D Keplerian Peters | `6.65e-9` | `4.78e-9` | `0.209` / `0.240` | `114.5` / `131.0` |
| Legacy ($M_{\rm enc}=M_\bullet$) Kerr `0.9`, `noFE, exp=0.0` | `1.38e-8` (`9.13e-9` Schw.) | `9.12e-9` (`9.35e-9` at `800/bin`) | `0.194` / `0.225` | `106.0` / `122.5` |
| Legacy ($M_{\rm enc}=M_\bullet$) Kerr `0.9`, `noFE, exp=2.0` | `1.92e-8` (`1.41e-8` Schw.) | `1.74e-8` (`1.68e-8` at `800/bin`) | `0.240` / `0.271` | `131.3` / `147.8` |
| Legacy ($M_{\rm enc}=M_\bullet$) Kerr `0.9`, `FE, exp=2.0` (prev.) | `2.07e-8` (`1.53e-8` Schw.) | `1.87e-8` (`1.78e-8` at `800/bin`) | `0.250` / `0.281` | `137.0` / `153.5` |
| Legacy ($M_{\rm enc}=M_\bullet$) Kerr `0.9`, `noFE, exp=3.5` | `2.36e-8` (`1.87e-8` Schw.) | `2.28e-8` (`2.19e-8` at `800/bin`) | `0.273` / `0.304` | `149.5` / `166.1` |

*(Legacy cosmic rows above pair the legacy classical rate with the revised primary Hills `4.0 yr^-1` and wet `12.5 yr^-1` totals for apples-to-apples comparison; on the original `F_safe=0.025` grid with `10.0` Hills + `12.5` wet, `legacy FE, exp=2.0` gave `141.6 / 164.1 yr^-1`.)*

Mass grid ($\gamma=7/4, \eta_\bullet=10^{-2}$, `F_safe=0.025`, published Alush+26/GG06 prescriptions):

| $M_\bullet\,[M_\odot]$ | 2D Kepler | 2D Schw. Geo. | 3D Kerr $\chi=0.9$ (GG06) | GG06 $\times F_{ELQ}$ | Kerr IBSO + Kep. Pet. | Geo/Kep | Kerr/Kep | Cliff. (Schw/K9) | Shallow | Segreg. ($\gamma_\bullet=2$) | $\gamma=1.5$ Schw. MC |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $10^4$ | $1.75\times 10^{-8}$ | $1.91\times 10^{-8}$ | $1.92\times 10^{-8}$ | $1.95\times 10^{-8}$ | $1.76\times 10^{-8}$ | 1.09 | 1.10 | 0.60 / 0.61 | $3.18\times 10^{-9}$ | $2.75\times 10^{-8}$ | $4.42\times 10^{-9}$ |
| $3\times 10^4$ | $2.13\times 10^{-8}$ | $2.55\times 10^{-8}$ | $2.57\times 10^{-8}$ | $2.64\times 10^{-8}$ | $2.18\times 10^{-8}$ | 1.20 | 1.21 | 0.57 / 0.59 | $5.58\times 10^{-9}$ | $3.64\times 10^{-8}$ | $7.26\times 10^{-9}$ |
| $10^5$ | $1.67\times 10^{-8}$ | $3.05\times 10^{-8}$ | $3.21\times 10^{-8}$ | $3.40\times 10^{-8}$ | $2.09\times 10^{-8}$ | 1.82 | 1.92 | 0.51 / 0.56 | $8.74\times 10^{-9}$ | $4.56\times 10^{-8}$ | $1.06\times 10^{-8}$ |
| $3\times 10^5$ | $9.35\times 10^{-9}$ | $2.37\times 10^{-8}$ | $2.98\times 10^{-8}$ | $3.52\times 10^{-8}$ | $1.59\times 10^{-8}$ | 2.53 | 3.19 | 0.28 / 0.42 | $1.19\times 10^{-8}$ | $4.98\times 10^{-8}$ | $1.10\times 10^{-8}$ |
| $10^6$ | $6.65\times 10^{-9}$ | $1.38\times 10^{-8}$ | $2.74\times 10^{-8}$ | $3.00\times 10^{-8}$ | $1.07\times 10^{-8}$ | 2.08 | 4.13 | 0.06 / 0.38 | $1.03\times 10^{-8}$ | $3.95\times 10^{-8}$ | $5.50\times 10^{-9}$ |
| $3\times 10^6$ | $5.12\times 10^{-9}$ | $9.35\times 10^{-9}$ | $1.61\times 10^{-8}$ | $2.34\times 10^{-8}$ | $7.53\times 10^{-9}$ | 1.83 | 3.15 | 0.00 / 0.11 | $6.93\times 10^{-9}$ | $2.80\times 10^{-8}$ | $2.99\times 10^{-9}$ |
| $4\times 10^6$ | $4.78\times 10^{-9}$ | $8.71\times 10^{-9}$ | $1.36\times 10^{-8}$ | $1.97\times 10^{-8}$ | $6.71\times 10^{-9}$ | 1.82 | 2.84 | 0.00 / 0.02 | $6.01\times 10^{-9}$ | $2.53\times 10^{-8}$ | $2.65\times 10^{-9}$ |
| $10^7$ | $3.50\times 10^{-9}$ | $7.18\times 10^{-9}$ | $1.05\times 10^{-8}$ | $1.55\times 10^{-8}$ | $5.17\times 10^{-9}$ | 2.05 | 2.99 | 0.00 / 0.00 | $3.87\times 10^{-9}$ | $1.92\times 10^{-8}$ | $1.91\times 10^{-9}$ |

![Stage 1 GR ablation and S(a) curves](figs/fig1_gr_ablation.png)

---

## 3. Stage 2: Restricted 3-Body Hills Capture, Benchmark Audit, and Unvalidated Mass Extrapolation

### 3.1 Benchmark Decomposition at $M_\bullet = 4\times 10^6\,M_\odot$ (Sersante+26)

On Sersante+26's anchor ($M_\bullet=4\times 10^6\,M_\odot$, Dehnen $\gamma=1.5$, $\sigma=88\,\mathrm{km/s}, a_{\rm BBH}=0.1\,\mathrm{AU}, \mu_b=1.0$) using published 2D Schwarzschild geodesic Peters evolution (zero `F_E` or `geo_fac`): `D_med(beta=1) = 0.667 [0.389, 0.840]`, `med_a_cap = 2.44e-3 pc`, `mean_e_plunge = 0.043` (ref `0.034`), `Gamma_H = 5.36e-8 yr^-1`, and our uncalibrated Hills/classical ratio is **`1.418`** (`1.439` at Gültekin $\sigma$, analytic Dehnen), **`10.51`** (`10.67` Gültekin, same-profile Dehnen MC $\le 4r_{\rm inf}$), **`13.83`** (`14.30` Gültekin, Dehnen MC $\le r_{\rm inf}$), and **`20.23`** (`20.37` Gültekin, Stage 1 $\gamma=1.5$ MC), against Sersante+26's evolving 2D Fokker–Planck **`0.116`** (`156 / 1,344`). This gap separates cleanly into four static-vs-evolving physical ingredients:

| Benchmark component ($4\times 10^6\,M_\odot, \sigma=88\,\mathrm{km/s}$) | Ours (static Dehnen) | Sersante+26 (evolving 2D FP) | Ratio (ours / ref) | Physical origin |
|---|---:|---:|---:|---|
| BBH supply `frac_rt_10Gyr` | `2.43%` | `1.04%` | `2.33×` | Static profile omits 10 Gyr loss-cone depletion & core evolution |
| Tidal separation `f_sep` | `58.5%` | `64%` | `0.91×` | Restricted parabolic Hill 3-body vs bound 3-body encounters |
| Captured $\to$ EMRI `f_cap->EMRI` | `94.4%` (`10 Gyr`) | `59%` | `1.60×` | Sersante Eq. (16) stops SE orbits at $t_{\rm comb} = 100\,\mathrm{Myr}$ |
| Classical reference rate [$\mathrm{yr}^{-1}$] | `3.78e-8` (analytic) / `5.11e-9` (Deh. MC $\le 4r_{\rm inf}$) | `1.344e-7` | `0.281×` / `0.038×` | Static unsegregated $\gamma=1.5$ vs evolving mass-segregated ($\gamma_{\rm BH}\approx 2$) FP |
| **Product $\Gamma_{\rm H}/\Gamma_{\rm C}(\mu_b=1)$** | **`1.418`** (analytic) / **`10.51`** (Deh. MC $\le 4r_{\rm inf}$) | **`0.116`** | **`12.23×`** / **`90.6×`** | Empirical anchor (`anchor_fac = 0.0057` Stage 1 MC15, `0.0109` Deh. MC4, `0.0806` analytic) |

Direct test of Sersante+26 Eq. (16)'s slowly-evolving threshold $t_{\rm comb} = (1/t_{\rm GW} + 1/t_{\rm rlx})^{-1}$ inside our captured-BH MC (`data/stage2_results.json`): `f_cap->EMRI = 48.0%` (`SE = 52.0%`) at `t_comb = 100 Myr`, `74.0%` at `1 Gyr`, and `94.4%` at `10 Gyr`.

**Physical reconciliation check at $4\times 10^6\,M_\odot$ and across $[10^4, 10^7]\,M_\odot$ (`data/extra_checks.json`):** Running Stage 1's published 2D Schwarzschild geodesic MC (`F_safe=0.025`) on a mass-conserving ($N_{\rm BH} = 80{,}000$) mass-segregated Dehnen inner BH cusp ($\gamma_{\rm BH} \in \{1.50, 1.75, 2.00, 2.15\}$) paired with Sersante+26 Eq. (16)'s $t_{\rm comb}=100\,\mathrm{Myr}$ SE cutoff drives the classical rate from `5.18e-9` ($\gamma_{\rm BH}=1.50$) to `1.40e-8` (`1.75`), **`6.97e-8`** (`2.00`, `0.52×` Sersante+26's `1.344e-7 yr^-1`), and **`3.15e-7 yr^-1`** (`2.15`), while the uncalibrated Hills/classical ratio drops from `10.36` ($\gamma_{\rm BH}=1.50$, 10 Gyr) to `5.27` (with $t_{\rm comb}=100\,\mathrm{Myr}$), **`0.391`** (`2.00`), and **`0.087`** (`2.15`) — directly bracketing Sersante+26's **`0.116`**. Across the mass grid, $t_{\rm comb}=100\,\mathrm{Myr}$ leaves `f_cap->EMRI = 1.000` for $M_\bullet \le 3\times 10^5\,M_\odot$ while dropping it to `0.567` ($10^6$), `0.472` ($4\times 10^6$), and `0.397` ($10^7\,M_\odot$). Extending the mass-segregated $\gamma_{\rm BH}=2.00$ Dehnen MC + $t_{\rm comb}=100\,\mathrm{Myr}$ model across all 8 masses (`uncal_HC(4e6) = 0.376`) yields anchored $H/C(10^4, \mu_b=1) = 0.344$ (un-depleted) vs `0.017` (closed-cluster 10 Gyr depletion cap, peaking at `0.157` at $3\times 10^5\,M_\odot$), giving fiducial cosmic Hills rates of **`10.85`** and **`4.22 yr^-1`**.

### 3.2 Reconciling the Analytic-Dehnen vs Published MC Classical Denominator

With Stage 1 now using Alush+26's exact $M_\star(<r_{\rm inf}) = 2 M_\bullet$ normalization (nearly matching Dehnen's $1.79 M_\bullet$ inside $r_{\rm inf}$) and published geodesic Peters fluxes, `R_deh_MC(<=4r_inf) / R_s1_15MC` sits near unity (`1.24–2.79×`) across all 8 masses, while the legacy analytic Dehnen formula (`R_class_dehnen_matched_yr`) diverges severely at high mass (`an / s1MC = 1.48` at $10^4$ up to `14.16` at $4\times 10^6$ and `17.32` at $10^7\,M_\odot$) due to inserting $r_p = 4\,r_g$ into Keplerian Peters with a slow $1/(1+t_{\rm gw}/t_{\rm rlx})$ tail out to $40\,r_{\rm inf}$. Using Stage 1's converged $\gamma=1.5$ MC denominator (anchor rescaling factor **`0.0057`**) yields a fiducial cosmic Hills rate of **`4.00 yr^-1`**, in close agreement with same-profile Dehnen MC (`4.16 yr^-1` $\le r_{\rm inf}$, `5.29 yr^-1` $\le 4r_{\rm inf}$) and a constant `0.116` anchor (`5.42 yr^-1`), whereas the biased analytic denominator inflates it to `28.35 yr^-1`.

### 3.3 Unvalidated Extrapolation & Sensitivity Away from $4\times 10^6\,M_\odot$

**Explicit scope narrowing:** Because only $M_\bullet = 4\times 10^6\,M_\odot$ is benchmarked against an evolving 2D Fokker–Planck calculation, **all Hills rates away from $4\times 10^6\,M_\odot$ are an unvalidated static-profile extrapolation**. Below $10^5\,M_\odot$, static `frac_rt_10Gyr = 1.92–20.38` exceeds unity; applying a 10 Gyr closed-cluster finite-reservoir cap $(1 - e^{-f})/f$ suppresses low-mass ratios to $0.008\text{–}0.010$ at $10^4\,M_\odot$.

| $M_\bullet\,[M_\odot]$ | $a_{\rm hard}$ [AU] | $t_{\rm evap}$ [Gyr] | `frac_rt` (10 Gyr) | `R_an / S1_MC15` | $H/C$ (S1 MC15, prim.) | $H/C$ (Deh. MC $\le 4r_{\rm inf}$) | $H/C$ (Deh. MC $\le r_{\rm inf}$) | $H/C$ (analytic, orig.) | $H/C$ (closed-cluster cap) | Log-flat (S1 MC15) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $10^4$ | 174.1 | 0.44 | **20.38** | 1.48 | **0.170** | 0.263 | 0.196 | 1.636 | **0.010** | 0.271 |
| $3\times 10^4$ | 103.7 | 0.96 | **6.93** | 1.58 | **0.105** | 0.158 | 0.120 | 0.939 | **0.018** | 0.144 |
| $10^5$ | 58.8 | 2.28 | **1.92** | 1.82 | **0.065** | 0.093 | 0.072 | 0.507 | **0.033** | 0.079 |
| $3\times 10^5$ | 35.0 | 5.08 | 0.55 | 2.52 | **0.052** | 0.057 | 0.046 | 0.292 | **0.036** | 0.059 |
| $10^6$ | 19.8 | 12.38 | 0.13 | 6.58 | **0.081** | 0.055 | 0.051 | 0.174 | **0.048** | 0.084 |
| $3\times 10^6$ | 11.8 | 28.10 | 0.03 | 12.77 | **0.110** | 0.093 | 0.096 | 0.122 | **0.096** | 0.096 |
| $4\times 10^6$ *(anchor)* | 10.3 | 34.87 | 0.02 | 14.16 | **0.116** | **0.116** | **0.116** | **0.116** | **0.116** | 0.093 |
| $10^7$ | 6.7 | 69.51 | 0.01 | 17.32 | **0.121** | 0.156 | 0.135 | 0.099 | **0.136** | 0.084 |

*(All $H/C$ values above are for $\mu_b = 1.0$ vs Stage 1 `SchwGeo`; at fiducial `Kerr0.9`, $H/C(4\times 10^6, \mu_b=1) = 0.0746$, and scaling by $\mu_b = 0.2$ reduces all ratios by $5\times$. For binary-mass variants under S1 MC15 scaling, `20+20 M_sun (0.25 AU)` gives `0.118` ($10^4$) $\to$ `0.068` ($4\times 10^6$) $\to$ `0.063` ($10^7$), and `15+5 M_sun (0.1 AU)` gives `0.171` $\to$ `0.113` $\to$ `0.118`. Across all MC-based extrapolation variants, fiducial cosmic Hills ($z\le 4$) spans **`1.53–10.85 yr^-1`**: `deh_mc1_depcap` `1.53`, `s1_mc15_depcap` `1.64`, revised primary `s1_mc15` **`4.00`**, `deh_mc1` `4.16`, `seg_g2.0_se100_depcap` `4.22`, `deh_mc4` `5.29`, `const_0116` `5.42`, `seg_g2.0_se100_nodep` `10.85 yr^-1`; the biased `analytic_orig` denominator gives `28.35 yr^-1`.)*

![Stage 2 Hills scaling and unvalidated extrapolation envelope](figs/fig2_hills_scaling.png)

---

## 4. Stage 3: AGN-Disk Audit, Pre-Threshold Intrinsic Volumetric Rates $\mathcal{R}_c(M_\bullet, z)$, and Variance Budget

### 4.1 Direct Local-Rate Audit vs Xue+26 (`0.025–0.39 Gpc^-3 yr^-1` for $\xi_2$)

Xue et al. (2026, Sec. III.3) state a local wet EMRI rate of **`0.025–0.39 Gpc^-3 yr^-1`** for the log-normal ERDF $\xi_2$. Direct integration of their Table 2 (with stellar interactions) and Eqs. (18)–(22) yields:

| Scheme (`with_interactions`, ERDF $\xi_2$) | $\Phi_4$ | $\Phi_1$ | $\Phi_2$ | $\Phi_3$ | Range [$\mathrm{Gpc}^{-3}\,\mathrm{yr}^{-1}$] |
|---|---:|---:|---:|---:|---|
| Log-rate interp. on $[10^5, 10^7]\,M_\odot$ (original) | 0.0090 | 0.0193 | 0.0504 | 0.0931 | `0.0090–0.0931` |
| **Linear-in-rate interp. on $[10^5, 10^7]\,M_\odot$ (primary)** | **0.0147** | **0.0245** | **0.0695** | **0.1980** | **`0.0147–0.1980`** |
| Linear-in-rate extended to $\log_{10} l_E \in [-3, +1]$ (linear extrap.) | 0.0150 | 0.0247 | 0.0702 | 0.2044 | `0.0150–0.2044` |
| Linear-in-rate clamped on $[10^{4.75}, 10^{7.25}]\,M_\odot$ (5-bin Fig. 6 span) | 0.0185 | 0.0289 | 0.0971 | 0.2743 | `0.0185–0.2743` |
| Linear-in-rate clamped on Fig. 6 linear-midpoint edges $[10^{4.818}, 10^{7.318}]$ | 0.0188 | 0.0299 | 0.1052 | 0.2546 | `0.0188–0.2546` |
| Discrete 4-bin $l_E$ weights on $[10^5, 10^7]$ / $[10^{4.75}, 10^{7.25}]$ | 0.0140 / 0.0178 | 0.0243 / 0.0290 | 0.0680 / 0.0967 | 0.1818 / 0.2509 | `0.0140–0.1818` / `0.0178–0.2509` |
| Cubic spline / linear in $(M, l_E)$ on $[10^5, 10^7]$ | 0.0145 / 0.0116 | 0.0294 / 0.0231 | 0.0798 / 0.0625 | 0.1600 / 0.1301 | `0.0145–0.1600` / `0.0116–0.1301` |
| $M$-cell max + linear in $\log_{10} l_E$ on $[10^5, 10^7]$ | 0.0171 | 0.0282 | 0.0805 | 0.2232 | `0.0171–0.2232` |
| **Strict $l_E$-cell max ceiling of Table 2 on $[10^5, 10^7]\,M_\odot$** | **0.0268** | **0.0360** | **0.1110** | **0.4166** | **`0.0268–0.4166`** |
| **Strict 2D 4-corner cell-max ceiling on $[10^5, 10^7]\,M_\odot$** | **0.0332** | **0.0475** | **0.1389** | **0.4807** | **`0.0332–0.4807`** |
| Xue+26 Sec. III.3 stated range | — | — | — | — | `0.025–0.39` |

*(For $\xi_1$ on $[10^5, 10^7]\,M_\odot$, local rates across $\Phi_1\text{–}\Phi_4$ are `0.0030–0.0563` [log-rate] and `0.0051–0.0793 Gpc^-3 yr^-1` [linear-in-rate].)*

Integrating $\Phi_1$ with $\mathrm{d}\log_{10} M$ over $[10^5, 10^7]\,M_\odot$ matches Xue+26's Fig. 2 side panels to $\sim 1\text{–}2\%$ (ruling out $\mathrm{d}\ln M$). Because $\xi_2$ places `90.55%` of its mass on $\log_{10} l_E \in [-1, 0]$ where Table 2 jumps by $11\text{–}65\times$ for $M_\bullet \le 10^6\,M_\odot$, linear-in-rate interpolation (`0.0147–0.1980`) roughly doubles log-rate interpolation (`0.0090–0.0931`), while Xue+26's stated `0.025–0.39` sits at `93–94%` of Table 2's strict $l_E$-cell-maximum ceiling (`0.0268–0.4166`) and does not follow from Table 2 + Eqs. (18)–(22) under standard interpolation.

*Table 3 & Babak+17 rough checks:* Using an approximate chosen LISA horizon $z_{\max}(M)$ yields `0.75–24.9` (log-rate) or `1.43–48.5` (linear-rate) vs Xue+26 Table 3 (`0.6–29.3 yr^-1`); a first-principles Robson, Cornish & Liu (2019) 4-yr LISA SNR $\ge 20$ horizon gives Table 3 ratios of `0.21–3.19` (`Schw 30 M_sun`), `0.29–4.57` (`Schw 50 M_sun`), and `1.42–5.50` (`Kerr 0.9, 40 M_sun`), showing Table 3 cannot substitute for the direct local-rate check. Over $z\le 4.5$, `Barausse12` classical/total = `243.0 / 260.3 yr^-1` (Babak+17 `M1/M10`: `1600/1520`, near `M8: 180`), and `Gair10` classical = `17.6 yr^-1` (Babak `M11: 13`, `M5: 140`).

### 4.2 Wet Table 2 Interpolation & AGN-Lifetime Sensitivity

| Scenario ($M_\bullet \in [10^4, 10^7]\,M_\odot, z \le 4$) | Wet $z=0$ (log10 / **linear**) [$\mathrm{Gpc}^{-3}\,\mathrm{yr}^{-1}$] | Wet $z\le 4$ (log10 / **linear**) [$\mathrm{yr}^{-1}$] | Total $z\le 4$ (log10 / **linear**) [$\mathrm{yr}^{-1}$] | Note |
|---|---:|---:|---:|---|
| Fiducial ($\Phi_2/\xi_1$, recoil ON, $t_{\rm AGN}=100\,\mathrm{Myr}$) | `0.0128` / **`0.0236`** | `6.29` / **`12.53`** | `235.1` / **`241.4`** | Linear is `1.99×` log10 |
| Conservative ($\Phi_1/\xi_1$, recoil ON, $100\,\mathrm{Myr}$) | `0.0031` / **`0.0070`** | `1.75` / **`4.10`** | `14.3` / **`16.7`** | Linear is `2.34×` log10 |
| Optimistic ($\Phi_3/\xi_2$, recoil ON, **$100\,\mathrm{Myr}$ baseline**) | `0.1833` / **`0.4075`** | `150.79` / **`300.43`** | `527.9` / **`677.6`** | No added lifetime boost |
| Optimistic ($\Phi_3/\xi_2$, recoil ON, **$20\,\mathrm{Myr}$, added $5\times$**) | `0.9163` / **`2.0374`** | `753.97` / **`1502.16`** | `1131.1` / **`1879.3`** | Includes added `5×` burst factor |
| Wet no-interaction ref. ($\Phi_2/\xi_2$, no recoil, $100\,\mathrm{Myr}$) | `0.8113` / **`0.9692`** | `1451.44` / **`1789.58`** | `1678.1` / **`2016.2`** | Recoil-free ceiling |

### 4.3 Unified Pre-Threshold Intrinsic Rate Matrix (Published Fluxes, Linear Table 2, Stage 1 $\gamma=1.5$ MC Hills, `(1 - mu_b)` CO-Mass Conservation)

Full $49\times 41$ grid in `data/stage3_grids.npz` and CSV in `data/intrinsic_rates_grid.csv`. Extrapolated wet cosmic rate shares below $10^5\,M_\odot$ (`M_BH^0.5`): **fiducial `4.2%`, conservative `0.1%`, optimistic (`100` or `20 Myr`) `33.9%`, wet no-int `0.4%`** (varying the $<10^5\,M_\odot$ taper from a hard cutoff to flat $M_\bullet^0$ shifts fiducial wet across `11.95–12.81 yr^-1` and optimistic `100 Myr` across `193.7–382.6 yr^-1`).

Mass-integrated rates over $M_\bullet\in[10^4, 10^7]\,M_\odot$ [$\mathrm{Gpc}^{-3}\,\mathrm{yr}^{-1}$]:

| $z$ | Classical (fid., `1-mu_b`) | Hills (fid., MC-scaled, extrap.) | Wet (fid., linear / log) | Wet (opt., `100 Myr` / `20 Myr, 5×`) | Wet (no int., $\xi_2$, linear) |
|---:|---:|---:|---:|---:|---:|
| 0.0 | 0.411 | 0.007 | `0.0236` / `0.0128` | `0.407` / `2.037` | 0.969 |
| 0.5 | 0.409 | 0.007 | `0.0489` / `0.0253` | `1.040` / `5.199` | 4.921 |
| 1.0 | 0.409 | 0.007 | `0.0418` / `0.0210` | `0.987` / `4.935` | 5.685 |
| 2.0 | 0.411 | 0.007 | `0.0168` / `0.0082` | `0.440` / `2.199` | 3.005 |
| 3.0 | 0.412 | 0.007 | `0.0090` / `0.0044` | `0.227` / `1.136` | 1.475 |
| 4.0 | 0.412 | 0.007 | `0.0090` / `0.0046` | `0.193` / `0.967` | 0.948 |

![Stage 3 intrinsic rates and dominant-channel phase diagram](figs/fig3_intrinsic_rates_phase.png)

### 4.4 Host- and CO-Mass-Conserving Sobol Global Variance Decomposition

| Uncertainty Factor | $S_1$ (fixed $\eta_\bullet$) | $S_T$ (fixed $\eta_\bullet$) | $S_T(\mathrm{wet/cls})$ | $S_T(\mathrm{hil/cls})$ | $S_T$ ($\eta_\bullet\in[0.01,0.10]$) |
|---|---:|---:|---:|---:|---:|
| `AGN_demography_ERDF` | **0.484** | **0.493** | 0.339 | 0.000 | **0.364** |
| `Wet_recoil_toggle` | **0.411** | **0.423** | 0.307 | 0.000 | **0.284** |
| `BHMF_slope_model` | 0.029 | 0.063 | 0.196 | 0.002 | **0.194** |
| `CO_frac_10x` ($\eta_\bullet$) | — | — | — | — | **0.165** |
| `AGN_lifetime` ($20\text{–}100\,\mathrm{Myr}$) | 0.027 | 0.036 | 0.029 | 0.000 | 0.025 |
| `Cusp_slope_segreg` | 0.008 | 0.026 | 0.088 | 0.149 | — |
| `NSC_occupation` | 0.013 | 0.013 | 0.033 | 0.001 | 0.038 |
| `GR_Kerr_spin` | 0.005 | 0.007 | 0.027 | 0.046 | 0.021 |
| `Hills_binary_frac` ($\mu_b\in[0.02,0.5]$) | 0.000 | 0.003 | 0.011 | **0.791** | 0.008 |

*(Sensitivity checks: log10 Table 2 + original analytic Hills at $N_{\rm base}=16{,}384$ gives `AGN_demog = 0.440`, `Wet_recoil = 0.439`, `p5/p50/p95 = [1.60, 2.30, 2.98]` vs revised primary `[1.72, 2.42, 3.08]`. The expanded 10-factor Sobol diagnostic in `data/extra_checks.json` explicitly adding `Wet_Table2_interp` [log10 $\leftrightarrow$ linear] and `Hills_extrap_model` [closed-cluster depletion cap $\leftrightarrow$ Stage 1 MC15 $\leftrightarrow$ analytic] confirms `AGN_demography_ERDF` [`0.471`] and `Wet_recoil_toggle` [`0.430`] still dominate `log10 R_tot` [`Wet_Table2_interp = 0.009`, `Hills_extrap_model = 0.000`], while `Hills_extrap_model` contributes `S_T = 0.259` to `log10(Hil/Cls)`, second behind `Hills_binary_frac` [`0.607`].)*

![Stage 4 Sobol variance decomposition and convergence](figs/fig4_variance_budget.png)

---

## 5. Verification & Convergence Tables

- **GG06 Table I unit test (22 Hybrid rows):** max relative error `0.081%` on $\dot{E}$, `0.164%` on regular $\dot{L}_z$ (`<0.2%` on $\dot{\iota}$); Kerr IBSO residuals `<1e-6`; Kerr turning-point residuals `<1e-9`.
- **Stage 1 MC orbit count** ($10^6\,M_\odot, \gamma=7/4$, published 2D SchwGeo, `F_safe=0.025`): `400/bin` $\to$ `1.3781e-8` (`cliff=0.038`), `1200/bin` $\to$ `1.4018e-8` (`0.066`), `2400/bin` $\to$ `1.3795e-8` (`0.057`).
- **Stage 1 `F_safe` plateau** ($10^6\,M_\odot$, published fluxes):
  - 2D SchwGeo: `0.20` $\to$ `9.1334e-9`, `0.10` $\to$ `1.1477e-8`, `0.05` $\to$ `1.2351e-8`, **`0.025` $\to$ `1.3838e-8`, `0.0125` $\to$ `1.3832e-8`** (`0.04%` diff).
  - 3D Kerr $\chi=0.9$ (GG06): `0.05` $\to$ `2.2567e-8`, **`0.025` $\to$ `2.3628e-8`, `0.0125` $\to$ `2.4014e-8`** (`1.6%` diff).
- **Stage 1 5-seed MC uncertainty (`1000/bin, F_safe=0.025`):** `1e6` 2D Kepler `2.1%`, 2D SchwGeo `2.8%`, 3D Kerr 0.9 `7.8%` (`2.47 ± 0.19e-8`), `4e6` 3D Kerr 0.9 `5.8%` (`1.41 ± 0.08e-8`); out-of-sample Alush+26 Table 1 $m_{\rm CO}=1.4\,M_\odot$ (`6` entries): `0.79–1.33×`.
- **Stage 2 Hill 3-body** ($\beta=1.0$): `(t=1, dt=1)` $\to$ `f_sep=0.5525, D_med=0.6585`; `(t=2, dt=1)` $\to$ `0.5550, 0.6484`; `(t=1, dt=0.5)` $\to$ `0.5467, 0.6563`. Captured-BH MC (`4e6`): `1000` $\to$ `0.9481`, `4000` $\to$ `0.9439`, `12000` $\to$ `0.9441`.
- **Stage 3 quadrature** `(n_M, n_z, n_lE)` (`z<=4`, revised primary): `(25,21,16)` $\to$ `224.87/4.00/12.52/241.38`; `(50,41,31)` $\to$ `224.80/4.00/12.53/241.33`; `(100,81,61)` $\to$ `224.85/4.00/12.53/241.38` (`<0.03%`).
- **Stage 3 Sobol Saltelli `n_base`** (revised primary): `2048` $\to$ `[1.73, 2.40, 3.08], 0.503`; `8192` $\to$ `[1.72, 2.42, 3.08], 0.505`; `32768` $\to$ `[1.72, 2.42, 3.08], 0.493`.
- **Conservation & analytic checks:** $L=12\,r_g$ quadrupole ratio `1.14` vs `1.11`; `ELlc_only = 0.9962–1.0000`; $V_c(z\le 4) = 1653.3\,\mathrm{Gpc}^3$; ERDF norms `1.00000006, 1.00000230`; `f_AGN + f_quies = 1` and `R_class` `(1 - mu_b)` CO-mass conservation enforced across grid and Sobol.

---

## 6. Explicit Scope, Assumptions, and Weakest Steps

1. **Unvalidated Hills mass extrapolation:** Only $M_\bullet = 4\times 10^6\,M_\odot$ is anchored to Sersante+26's evolving 2D FP benchmark (`0.116`, requiring rescaling factor `0.0057` for Stage 1 $\gamma=1.5$ MC, `0.0109` Dehnen MC $\le 4r_{\rm inf}$, `0.0806` analytic). Values at other masses are an unvalidated static-profile extrapolation spanning `1.5–10.9 yr^-1` across MC-based models (up to `28.4 yr^-1` under the biased analytic denominator) depending on whether closed-cluster BBH depletion (`frac_rt_10Gyr > 1` below $10^5\,M_\odot$) suppresses the low-mass rate.
2. **Wet AGN Table 2 interpolation, normalization gap, and low-mass extrapolation:** Coarse Table 2 sampling causes a $\sim 2\times$ swing between log-rate and linear-in-rate interpolation (`6.3` vs `12.5 yr^-1` fiducial; `150.8` vs `300.4 yr^-1` optimistic at `100 Myr`; `754` vs `1502 yr^-1` with our added `5×` burst factor for `20 Myr`). Even linear interpolation (`0.015–0.198 Gpc^-3 yr^-1` on $[10^5, 10^7]\,M_\odot$, `0.019–0.274` on $[10^{4.75}, 10^{7.25}]\,M_\odot$) sits below Xue+26's stated `0.025–0.39` (`93–94%` of Table 2's strict cell-maximum ceiling). Extrapolated low-mass ($M_\bullet < 10^5\,M_\odot$) wet shares are `4.2%` (fiducial), `0.1%` (conservative), `33.9%` (optimistic), and `0.4%` (wet no-int), `E_AGN(logM=4, z=3, xi1) = 0.145` hits the lower `0.2` clip, ERDF shape does not evolve with $z$, and super-Eddington AGNs are excluded.
3. **Dry-channel microphysics scope:** $z$-independent NSC profiles, fixed $m_{\rm CO}=10\,M_\odot$, orbit-averaged diffusion without vector resonant relaxation or cusp scouring, and Gair & Glampedakis (2006) kludge fluxes for 3D Kerr (which underestimate exact strong-field Teukolsky fluxes near $r_p \approx 2\,r_g$; applying Alush+26 Eqs. 22–25 $F_{E,L_z,Q}$ raises fiducial relaxation from `224.9` to `249.8 yr^-1`).
