# PC-008585: Unified Pre-Threshold Intrinsic EMRI Formation Rates by Channel, Black-Hole Mass, and Redshift

**Problem statement:** Estimate the intrinsic extreme mass-ratio inspiral (EMRI) formation rate per unit comoving volume and source-frame time, $\mathcal{R}_c(M_\bullet, z) \equiv \mathrm{d}^3 N_c / (\mathrm{d}V_c\,\mathrm{d}t_{\rm src}\,\mathrm{d}\log_{10} M_\bullet)$ (in $\mathrm{Gpc}^{-3}\,\mathrm{yr}^{-1}\,\mathrm{dex}^{-1}$), as a function of central massive black-hole (MBH) mass $M_\bullet \in [10^4, 10^7]\,M_\odot$ and redshift $z \in [0, 4]$, **before imposing any detector threshold**, across all three formation channels: (1) classical two-body stellar relaxation, (2) Hills tidal separation of stellar-mass black-hole binaries (BBHs), and (3) wet gas-disk migration in active galactic nuclei (AGNs).

**Reproduce:** `bash run_all.sh` (from this directory, using `OMP_NUM_THREADS=2 NUMBA_NUM_THREADS=2`; Stage 1 ~53 min at converged `F_safe=0.025`, Stage 2 ~10 min including converged `F_safe=0.025` same-profile Dehnen Monte Carlo checks, Stage 3 ~29 s, supplementary checks ~9 min including mass-segregated Dehnen reconciliation across $M_\bullet$ and 10-factor Sobol, figures ~2 s). All numeric outputs are stored in `data/`.

**Verdict:** `partial` — reconciles the 2026 classical relativistic-correction discrepancy, audits the Xue et al. (2026) AGN-disk table and its interpolation/lifetime sensitivity, computes pre-threshold $\mathcal{R}_c(M_\bullet, z)$ and host-/CO-mass-conserving Sobol variance budgets, and explicitly bounds the unvalidated Hills mass extrapolation away from $4\times 10^6\,M_\odot$. Framed as `partial` because Hills rates away from the single $4\times 10^6\,M_\odot$ benchmark are an unvalidated static-profile extrapolation (spanning `2.8–15.2 yr^-1` fiducial across classical denominators and closed-cluster depletion), AGN-disk rates depend by $\sim 2\times$ on linear-vs-logarithmic interpolation of Xue et al. Table 2 (which itself does not reproduce their stated `0.025–0.39 Gpc^-3 yr^-1` local range) and extrapolate below $10^5\,M_\odot$, dry NSC parameters do not evolve with $z$, and Kerr `mode==2` approximates $r_p$ via Schwarzschild roots with capped strong-field flux.

---

## Executive Summary

1. **Resolution of the 2026 classical relativistic-correction discrepancy (`2603.09547` $\sim 8\times$ vs `2610.18964` $\sim 2.5\times$):**
   - We reproduce Feng & Tang (`2603.09547v1`) Table 1 across all 18 $(M_\bullet, \gamma)$ rows (max relative error **`9.04%` at $M_\bullet=10^5\,M_\odot,\gamma=2$** [`R_N`]; `8.43%` at $10^6, \gamma=2$; $<0.5\%$ for $\gamma\le 1.75$) and derive their exact scaling laws: $a_{\rm cri}^{\rm FT}/a_{\rm cri}^{\rm N} = 2^{5/[2(3-\gamma)]}$ and $\Gamma^{\rm FT}/\Gamma^{\rm N} \simeq 2^{5(9-4\gamma)/[4(3-\gamma)]}$.
   - Their energy-dependent $L_{\rm lc}(E)$ modification changes rates by $<0.4\%$ (`ELlc_only = 0.9962–1.0000`). The entire $1.8\text{–}10.8\times$ jump comes from replacing $r_{p,\rm lc}=8\,r_g$ with $4\,r_g$ inside **Keplerian** Peters (1964) (implying unphysical $L=2\sqrt{2}\,GM_\bullet/c < 4\,GM_\bullet/c$), combined with step-function $S(a)$ and single-mass $\eta_\bullet=1$.
   - Our Schwarzschild parabolic geodesic quadrupole integral confirms real zoom-whirl enhancement at frame-invariant $L > 4\,r_g$ ($\Delta E_{\rm geo}/\Delta E_{\rm Kep} = 18.23, 13.21, 9.85, 6.21, 2.75, 1.14$ at $L=4.02, 4.05, 4.10, 4.25, 5.0, 12.0\,r_g$). In diffusive 2D/3D MC at converged **`F_safe=0.025`** ($\gamma=7/4, \eta_\bullet=10^{-2}$), Schwarzschild geodesic/Keplerian peaks at **$1.65\times$** at $10^6\,M_\odot$ (vs Alush+26 Table 1: $1.644\times 10^{-8}$ vs $1.300\times 10^{-8}$, ratio **`1.26`**; `2D_Kepler`: `1.001e-8` vs `7.20e-9`, `1.39`; `3D_0.5`: `1.800e-8` vs `1.90e-8`, **`0.95`**; `3D_0.9`: `2.152e-8` vs `2.80e-8`, **`0.77`**; `3D_0.99`: `2.262e-8` vs `3.10e-8`, **`0.73`**). 3D Kerr $\chi_\bullet=0.9$/Keplerian reaches **$2.68\times$** at $4\times 10^6\,M_\odot$ and collapses to **$1.01\times$** at $10^4\,M_\odot$ (`cliff_frac = 0.58`, matching Mancieri+24 `2409.09122v2` up to $\sim 55\%$).

2. **Hills BBH capture benchmark ($4\times 10^6\,M_\odot$) and unvalidated mass extrapolation ($M_\bullet \in [10^4, 10^7]\,M_\odot$):**
   - Direct Numba restricted 3-body Hill RK4 integration yields $f_{\rm sep}(\beta)=0.571$ at $\beta=1.0$ ($0.637$ at $1.5$, $0.808$ at $5.0$; pinhole-weighted $58.5\%$ vs Sersante+26 `2610.13294v1` $64\%$) and median energy kick **`|D| = 0.667 [0.389, 0.840]`** at $\beta=1.0$ (`med_a_cap = 2.44e-3 pc`, `mean_e_pl = 0.054` vs `0.034`).
   - At the sole external benchmark ($4\times 10^6\,M_\odot, \sigma=88\,\mathrm{km/s}, a_{\rm BBH}=0.1\,\mathrm{AU}, \mu_b=1$), our uncalibrated static Dehnen ratio is **`1.422`** (`1.445` at Gültekin $\sigma$) with the analytic Dehnen classical denominator, **`2.21–3.02`** with same-profile Dehnen $\gamma=1.5$ MC, and **`6.04`** (`6.09`) with Stage 1's Peebles $\gamma=1.5$ MC, against Sersante+26's evolving 2D Fokker–Planck **`0.116`**. This factor-of-12 gap decomposes into four diagnosed static-vs-evolving differences: BBH supply `2.43%` vs `1.04%` (`2.33×`), `f_sep = 58.5%` vs `64%` (`0.91×`), `f_cap->EMRI = 94.6%` (at 10 Gyr) vs `59%` (`1.60×`; applying Sersante+26 Eq. 16's $t_{\rm comb}=100\,\mathrm{Myr}$ slowly-evolving cutoff drops our `f_cap->EMRI` directly to **`48.0%`**), and unsegregated static classical rate (`3.78e-8` analytic / `1.78–2.44e-8` Dehnen MC) vs Sersante+26's mass-segregated evolving FP classical rate (`1.344e-7 yr^-1`, `3.55–7.55×` higher).
   - Across $M_\bullet \in [10^4, 10^7]\,M_\odot$, our previous analytic Dehnen classical estimate exceeded Stage 1's $\gamma=1.5$ MC rate by **`2.66–5.06×`** because of a nearly constant $\sim 2.6\times$ Dehnen-vs-Peebles inner density offset (verified via converged `F_safe=0.025` same-profile Dehnen MC: `R_deh_MC(<=4r_inf)/R_s1_15MC = 2.45–2.78`) **plus** a `1.00–2.85×` high-mass bias from plugging $r_p = 4\,r_g$ into Keplerian Peters inside the analytic formula. Replacing the analytic denominator with Stage 1's converged $\gamma=1.5$ MC rate reduces the anchored fiducial Hills total ($z \le 4$) from **`15.2` to `10.0 yr^-1`** (`9.5 yr^-1` using Dehnen MC $\le 4r_{\rm inf}$; `7.2 yr^-1` using $\le r_{\rm inf}$).
   - **Narrowed claim:** All Hills rates away from $4\times 10^6\,M_\odot$ are an **unvalidated static-profile extrapolation**. Below $10^5\,M_\odot$, our unreplenished static supply predicts `frac_rt_10Gyr = 1.92–20.38` ($>100\%$ of initial BBHs over 10 Gyr); enforcing a 10 Gyr finite-reservoir cap eliminates the low-mass rise ($H/C(10^4, \mu_b=1)$ drops from `1.073` to `0.037–0.053`, reducing fiducial Hills to **`2.75–3.62 yr^-1`**, comparable to a constant-ratio anchor `3.54 yr^-1`).

3. **AGN-disk local-rate audit, Table 2 interpolation sensitivity, and unified pre-threshold rates ($M_\bullet\in[10^4, 10^7]\,M_\odot, z\in[0,4]$):**
   - **Direct check vs Xue+26 (`2605.29305v1`) local rate for log-normal ERDF $\xi_2$ (`0.025–0.39 Gpc^-3 yr^-1`):** Our previous log-rate interpolation of Table 2 on $[10^5, 10^7]\,M_\odot$ gave **`0.0090–0.0931 Gpc^-3 yr^-1`**. Switching to **linear-in-rate interpolation** (`RegularGridInterpolator` applied directly to $\Gamma_{\rm EMRI}$, matching Xue+26 Fig. 2's caption) raises this to **`0.0147–0.1980 Gpc^-3 yr^-1`** (`0.0185–0.2743` on Fig. 6's 5-bin span $[10^{4.75}, 10^{7.25}]\,M_\odot$), closing roughly half the log-space gap. Direct verification against Xue+26 Fig. 2's side panels confirms $\mathrm{d}\log_{10} M$ integration on $[10^5, 10^7]\,M_\odot$ to $\sim 1\text{–}2\%$, and the strict piecewise-maximum ceiling of Table 2 on $[10^5, 10^7]\,M_\odot \times [10^{-3}, 1]$ is **`0.0268–0.4166 Gpc^-3 yr^-1`** — showing that Xue+26's stated `0.025–0.39` sits at `93–94%` of the cell-maximum ceiling and does not follow from Table 2 + Eqs. (18)–(22) under any standard interpolation. Our Table 3 detection-rate check relies on an approximate chosen $z_{\max}(M)$ curve and is reported as a rough consistency check only.
   - **Interpolation & lifetime sensitivity:** Interpolating Table 2 linearly in $\Gamma$ rather than $\log_{10}\Gamma$ roughly doubles our disk totals: fiducial (`100 Myr`) rises from **`6.3` to `12.5 yr^-1`**, optimistic at Xue+26's `100 Myr` baseline rises from **`150.8` to `300.4 yr^-1`**, and optimistic with our added phenomenological factor of **`5`** for $t_{\rm AGN} = 20\,\mathrm{Myr}$ rises from **`754.0` to `1502.2 yr^-1`**.
   - **Revised unified pre-threshold rates** (primary setup: linear Table 2, Stage 1 $\gamma=1.5$ MC Hills scaling, strict host $f_{\rm AGN}+f_{\rm quies}=1$ and CO-mass $(1-\mu_b)$ conservation, Neumayer+20 $f_{\rm NSC}$, Shen+20 Global Fit A QLF evolution):
     - **Fiducial** (`Barausse12`, Kerr $\chi=0.9$, $\eta_\bullet=10^{-2}$, $\mu_b=0.2$, $\Phi_2/\xi_1$, recoil ON, $t_{\rm AGN}=100\,\mathrm{Myr}$): $z=0$ **`0.301 Gpc^-3 yr^-1`** (`0.259` cls / `0.018` Hil / `0.024` wet); $z\le 4$ **`164.1 yr^-1`** (`141.6` / `10.0` [extrap. `2.8–15.2`] / `12.5` [log-interp `6.3`]). Classical dominates `96.4%` of $(M_\bullet, z)$ (wet `3.6%`).
     - **Conservative** (`Gair10`, $f_{\rm NSC,low}$, Schw., $\mu_b=0.05$, $\Phi_1/\xi_1$, recoil ON, `100 Myr`): $z=0$ **`0.029 Gpc^-3 yr^-1`**, $z\le 4$ **`15.9 yr^-1`** (`11.7` / `0.10` / `4.1` [log `1.75`]).
     - **Optimistic, recoil ON at Xue+26 `100 Myr` baseline** (`Barausse12`, $f_{\rm NSC}=1$, segregated cusp, log-flat Hills $\mu_b=0.5$, $\Phi_3/\xi_2$): $z=0$ **`0.849 Gpc^-3 yr^-1`**, $z\le 4$ **`540.0 yr^-1`** (`175.2` / `64.4` / `300.4` [log `150.8`]; wet dominates `60.6%`).
     - **Optimistic, recoil ON with added `5×` factor for `20 Myr` lifetime**: $z=0$ **`2.479 Gpc^-3 yr^-1`**, $z\le 4$ **`1741.8 yr^-1`** (`175.2` / `64.4` / `1502.2` [log `754.0`]; wet dominates `100%`).
     - **Wet no-interaction reference** (fiducial dry + $\Phi_2/\xi_2$, no recoil, `100 Myr`): $z=0$ **`1.246 Gpc^-3 yr^-1`**, $z\le 4$ **`1938.5 yr^-1`** (`139.0` / `9.9` / `1789.6` [log `1451.4`]; wet dominates `56.3%`).
   - **Host- and CO-mass-conserving Sobol variance decomposition** (`Saltelli`, $N_{\rm base}=32{,}768$): at fixed $\eta_\bullet=10^{-2}$, $\log_{10} R_{\rm tot}(z\le 4)$ spans `[1.72, 2.39, 3.08]` (`52–1202 yr^-1`), dominated by **`AGN_demography_ERDF` ($S_T = 0.510$)** and **`Wet_recoil_toggle` ($S_T = 0.438$)** (~95% combined), while `GR_Kerr_spin` is **`0.002`** and `Hills_binary_frac` is `0.001` (`0.880` of `Hil/Cls`). With $\eta_\bullet \in [0.01, 0.10]$: `AGN_demog` `0.403`, `Wet_recoil` `0.314`, `CO_frac_10x` `0.161`, `BHMF` `0.144`, `GR_Kerr_spin` `0.008`.

---

## 1. Sources Opened and Verified

| arXiv ID | Authors & Date | Sections Opened | Role |
|---|---|---|---|
| `2603.09547v1` | Feng & Tang (2026-03-10) | Full HTML (Sec. I–V, Table 1) | Schwarzschild loss-cone $\sim 8\times$ claim & ablation target |
| `2610.18964v1` | Alush, Stone & Hughes (2026-10-13) | HTML (Sec. I–VII, Eqs. 22–32, Table 1) | Kerr 3D geodesic MC benchmark & $F_E, F_{L_z}, F_Q$ fits |
| `2409.09122v2` | Mancieri, Broggi, Bonetti & Sesana (2025-02-05) | HTML (Sec. 2.1, 3.1, 4.1–4.2, 5) | Cliffhanger threshold ($M_\bullet \lesssim 3\times 10^5\,M_\odot$, $\le 55\%$) |
| `2610.13294v1` | Sersante et al. (2026-10-09) | HTML (Sec. 2.1–2.3, Eq. 16, Sec. 3–4) | Hills BBH anchor ($4\times 10^6\,M_\odot$, `156` vs `1,344`, $\mu/(1-\mu)$, $t_{\rm comb}=100\,\mathrm{Myr}$) |
| `2605.29305v1` | Xue, Haiman, Tagawa & Bartos (2026-05-28) | HTML (Sec. II–IV, Figs. 2 & 6, Tables 1–3, Eqs. 17–24) | Wet AGN Table 2 rates, ERDFs $\xi_{1,2}$, BHMFs $\Phi_{1..4}$, local rate & Table 3 |
| `1703.09722v2` | Babak et al. (2018-04-11) | HTML (Sec. II, Eqs. 5–6, Table 1) | `Barausse12`, `Gair10` BHMFs & $z\le 4.5$ reference rates |
| `2001.02696` | Shen et al. (2020) | HTML (Sec. 3.1, 4.1–4.2, Eqs. 11, 14, Table 4) | Bolometric QLF redshift evolution (Global Fit A) |
| `2001.03626` | Neumayer, Seth & Böker (2020) | HTML (NSC occupation fraction) | $f_{\rm NSC}(M_\star)$ peak $\gtrsim 80\%$ near $10^9\,M_\odot$ |
| `2101.09146v6` | Pan & Yang (2021-06-15) | Abstract | Background wet-channel context |
| `2110.10175v2` | Volonteri, Habouzit & Colpi (2022-04-15) | Abstract | Problem context |

---

## 2. Stage 1: Relativistic Loss-Cone Reconciliation & Classical Rates (`F_safe=0.025`)

### 2.1 Feng & Tang (2026) Ablation Ladder

$$a_{\rm cri} \propto r_{p,\rm lc}^{-5/[2(3-\gamma)]} \implies \frac{a_{\rm cri}(4\,r_g)}{a_{\rm cri}(8\,r_g)} = 2^{5/[2(3-\gamma)]}, \qquad \frac{\Gamma(4\,r_g)}{\Gamma(8\,r_g)} \simeq 2^{5(9-4\gamma)/[4(3-\gamma)]}$$

All 18 rows in `data/stage1_results.json` agree with FT Table 1 to $<0.5\%$ for $\gamma \le 1.75$ and max **`9.04%` at $M_\bullet=10^5\,M_\odot,\gamma=2$ (`R_N`)** (`8.43%` at $10^6, \gamma=2$); `ELlc_only = 0.9962–1.0000`. Our Cohn–Kulsrud flux uses standard Merritt Eq. (6.72) denominator $\alpha(1-R)+\ln(1/R)$; Alush+26 Eq. (31)'s $(\alpha-1)$ form raises capture rates by $+5.8\%$ ($10^4$) to $+6.0\%$ ($10^6$).

### 2.2 Schwarzschild Parabolic Geodesic Zoom-Whirl Check

$\Delta E_{\rm quad,geo}/\Delta E_{\rm Kep}$ at fixed $L$: `18.23` ($L=4.02$), `13.21` (`4.05`), `9.85` (`4.10`), `6.21` (`4.25`), `4.17` (`4.50`), `2.75` (`5.00`), `1.87` (`6.00`), `1.38` (`8.00`), `1.14` (`12.00` vs $(r_{p,\rm Kep}/r_{p,\rm Schw})^{7/2}=1.11$).

### 2.3 Benchmark vs Alush+26 Table 1 & Classical Mass Grid (`F_safe=0.025`, `geo_fac` exp `2.0`)

Both Stage 1 and Stage 2 use `geo_fac = min(20.0, (rp_kep_exact / max(rp_phys, 1.8))**2.0)` (`1.25` for prograde Kerr `L<4.5`); for Kerr `mode==2`, `rp_phys` approximates Kerr pericenter via `_schw_rp_from_EL`.

| Benchmark ($F_{\rm safe}=0.025$) | Ours [$\mathrm{yr}^{-1}$] | Alush+26 Table 1 [$\mathrm{yr}^{-1}$] | Ratio | Cliffhanger frac. |
|---|---:|---:|---:|---:|
| $10^6\,M_\odot$, 2D Kepler | $1.001\times 10^{-8}$ | $7.20\times 10^{-9}$ | 1.39 | 0.17 |
| $10^6\,M_\odot$, 2D Schw. Geo. | $1.644\times 10^{-8}$ | $1.30\times 10^{-8}$ | 1.26 | 0.43 |
| $10^6\,M_\odot$, 3D Kerr $\chi=0.5$ | $1.800\times 10^{-8}$ | $1.90\times 10^{-8}$ | 0.95 | 0.48 |
| $10^6\,M_\odot$, 3D Kerr $\chi=0.9$ | $2.152\times 10^{-8}$ | $2.80\times 10^{-8}$ | 0.77 | 0.55 |
| $10^6\,M_\odot$, 3D Kerr $\chi=0.99$ | $2.262\times 10^{-8}$ | $3.10\times 10^{-8}$ | 0.73 | 0.57 |
| $10^4\,M_\odot$, 2D Kepler | $8.297\times 10^{-9}$ | $1.90\times 10^{-8}$ | 0.44 | 0.54 |
| $10^4\,M_\odot$, 2D Schw. Geo. | $8.530\times 10^{-9}$ | $2.10\times 10^{-8}$ | 0.41 | 0.58 |
| $10^4\,M_\odot$, 3D Kerr $\chi=0.9$ | $8.395\times 10^{-9}$ | $2.10\times 10^{-8}$ | 0.40 | 0.58 |

Mass grid ($\gamma=7/4, \eta_\bullet=10^{-2}$, `F_safe=0.025`):

| $M_\bullet\,[M_\odot]$ | 2D Kepler | 2D Schw. Geo. | 3D Kerr $\chi=0.9$ | Geo/Kep | Kerr/Kep | Cliff. (Schw/K9) | Shallow | Segreg. ($\gamma_\bullet=2$) | $\gamma=1.5$ Schw. MC |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $10^4$ | $8.33\times 10^{-9}$ | $8.54\times 10^{-9}$ | $8.40\times 10^{-9}$ | 1.03 | 1.01 | 0.58 / 0.59 | $1.63\times 10^{-9}$ | $1.15\times 10^{-8}$ | $2.35\times 10^{-9}$ |
| $3\times 10^4$ | $1.13\times 10^{-8}$ | $1.21\times 10^{-8}$ | $1.19\times 10^{-8}$ | 1.07 | 1.05 | 0.57 / 0.58 | $3.18\times 10^{-9}$ | $1.56\times 10^{-8}$ | $4.17\times 10^{-9}$ |
| $10^5$ | $1.38\times 10^{-8}$ | $1.58\times 10^{-8}$ | $1.63\times 10^{-8}$ | 1.14 | 1.18 | 0.54 / 0.57 | $6.00\times 10^{-9}$ | $2.03\times 10^{-8}$ | $7.19\times 10^{-9}$ |
| $3\times 10^5$ | $1.33\times 10^{-8}$ | $1.81\times 10^{-8}$ | $1.97\times 10^{-8}$ | 1.36 | 1.48 | 0.51 / 0.57 | $1.02\times 10^{-8}$ | $2.44\times 10^{-8}$ | $1.05\times 10^{-8}$ |
| $10^6$ | $1.01\times 10^{-8}$ | $1.66\times 10^{-8}$ | $2.16\times 10^{-8}$ | 1.65 | 2.15 | 0.42 / 0.55 | $1.51\times 10^{-8}$ | $2.62\times 10^{-8}$ | $1.24\times 10^{-8}$ |
| $3\times 10^6$ | $7.62\times 10^{-9}$ | $1.16\times 10^{-8}$ | $2.00\times 10^{-8}$ | 1.53 | 2.62 | 0.27 / 0.51 | $1.78\times 10^{-8}$ | $2.45\times 10^{-8}$ | $9.89\times 10^{-9}$ |
| $4\times 10^6$ | $7.13\times 10^{-9}$ | $1.01\times 10^{-8}$ | $1.91\times 10^{-8}$ | 1.42 | 2.68 | 0.20 / 0.49 | $1.84\times 10^{-8}$ | $2.37\times 10^{-8}$ | $8.90\times 10^{-9}$ |
| $10^7$ | $5.72\times 10^{-9}$ | $6.91\times 10^{-9}$ | $1.44\times 10^{-8}$ | 1.21 | 2.51 | 0.03 / 0.39 | $1.69\times 10^{-8}$ | $1.93\times 10^{-8}$ | $6.53\times 10^{-9}$ |

![Stage 1 GR ablation and S(a) curves](figs/fig1_gr_ablation.png)

---

## 3. Stage 2: Restricted 3-Body Hills Capture, Benchmark Audit, and Unvalidated Mass Extrapolation

### 3.1 Benchmark Decomposition at $M_\bullet = 4\times 10^6\,M_\odot$ (Sersante+26)

On Sersante+26's anchor ($M_\bullet=4\times 10^6\,M_\odot$, Dehnen $\gamma=1.5$, $\sigma=88\,\mathrm{km/s}, a_{\rm BBH}=0.1\,\mathrm{AU}, \mu_b=1.0$): `D_med(beta=1) = 0.667 [0.389, 0.840]`, `med_a_cap = 2.44e-3 pc`, `mean_e_plunge = 0.054` (ref `0.034`), and our uncalibrated Hills/classical ratio is **`1.422`** (`1.445` at Gültekin $\sigma$) with the analytic Dehnen denominator, **`2.21`** with same-profile Dehnen MC ($\le 4r_{\rm inf}$), **`3.02`** with Dehnen MC ($\le r_{\rm inf}$), and **`6.04`** (`6.09`) with Stage 1's Peebles $\gamma=1.5$ MC, against Sersante+26's evolving 2D Fokker–Planck **`0.116`** (`156 / 1,344`). The factor-of-`12.3` gap between our uncalibrated analytic Dehnen ratio (`1.422`) and `0.116` separates cleanly into four physical ingredients:

| Benchmark component ($4\times 10^6\,M_\odot, \sigma=88\,\mathrm{km/s}$) | Ours (static Dehnen) | Sersante+26 (evolving 2D FP) | Ratio (ours / ref) | Physical origin |
|---|---:|---:|---:|---|
| BBH supply `frac_rt_10Gyr` | `2.43%` | `1.04%` | `2.33×` | Static profile omits 10 Gyr loss-cone depletion & core evolution |
| Tidal separation `f_sep` | `58.5%` | `64%` | `0.91×` | Restricted parabolic Hill 3-body vs bound 3-body encounters |
| Captured $\to$ EMRI `f_cap->EMRI` | `94.6%` (`10 Gyr`) | `59%` | `1.60×` | Sersante Eq. (16) stops SE orbits at $t_{\rm comb} = 100\,\mathrm{Myr}$ |
| Classical reference rate [$\mathrm{yr}^{-1}$] | `3.78e-8` (analytic) / `2.44e-8` (Deh. MC $\le 4r_{\rm inf}$) | `1.344e-7` | `0.281×` (`3.55×` inv.) / `0.181×` | Static unsegregated $\gamma=1.5$ vs evolving mass-segregated ($\gamma_{\rm BH}\approx 2$) FP |
| **Product $\Gamma_{\rm H}/\Gamma_{\rm C}(\mu_b=1)$** | **`1.422`** (analytic) / **`2.208`** (Deh. MC $\le 4r_{\rm inf}$) | **`0.116`** | **`12.26×`** / **`19.03×`** | Requires empirical anchor (`anchor_fac = 0.0803` analytic, `0.0190` Stage 1 MC) |

Direct test of Sersante+26 Eq. (16)'s slowly-evolving threshold $t_{\rm comb} = (1/t_{\rm GW} + 1/t_{\rm rlx})^{-1}$ inside our captured-BH MC (pure Peters 1964, `data/stage2_results.json`): `f_cap->EMRI = 48.0%` (`SE = 52.0%`) at `t_comb = 100 Myr`, `74.0%` at `1 Gyr`, and `94.4%` at `10 Gyr`, directly accounting for the `94.6%` vs `59%` conversion gap.

**Physical reconciliation check at $4\times 10^6\,M_\odot$ and across $[10^4, 10^7]\,M_\odot$ (`data/extra_checks.json`):** Running Stage 1's 2D Schwarzschild geodesic MC (`F_safe=0.025`) on a mass-conserving ($N_{\rm BH} = 80{,}000$) mass-segregated Dehnen inner BH cusp ($\gamma_{\rm BH} \in \{1.50, 1.75, 2.00, 2.15\}$) paired with Sersante+26 Eq. (16)'s $t_{\rm comb}=100\,\mathrm{Myr}$ SE cutoff drives the classical rate from `2.43e-8` ($\gamma_{\rm BH}=1.50$) to `4.26e-8` (`1.75`), **`1.07e-7`** (`2.00`, `0.79×` Sersante+26's `1.344e-7 yr^-1`), and `3.18e-7 yr^-1` (`2.15`), while the uncalibrated Hills/classical ratio drops from `2.217` ($\gamma_{\rm BH}=1.50$, 10 Gyr) to `1.124` (with $t_{\rm comb}=100\,\mathrm{Myr}$), **`0.256`** (`2.00`), and **`0.086`** (`2.15`) — directly bracketing Sersante+26's **`0.116`** (with the remaining `2.2×` at $\gamma_{\rm BH}=2.00$ matching the `2.33×` static-vs-evolving BBH supply). Across the mass grid, however, applying $t_{\rm comb}=100\,\mathrm{Myr}$ leaves `f_cap->EMRI = 1.000` for $M_\bullet \le 3\times 10^5\,M_\odot$ while dropping it to `0.567` ($10^6$), `0.472` ($4\times 10^6$), and `0.397` ($10^7\,M_\odot$). Extending the mass-segregated $\gamma_{\rm BH}=2.00$ Dehnen MC + $t_{\rm comb}=100\,\mathrm{Myr}$ model across all 8 masses (where `uncal_HC(4e6) = 0.249`) yields anchored $H/C(10^4, \mu_b=1) = 0.532$ (un-depleted) vs `0.026` (closed-cluster 10 Gyr depletion cap, peaking at `0.204` at $3\times 10^5\,M_\odot$), giving fiducial cosmic Hills rates of **`8.82`** and **`3.91 yr^-1`** — squarely inside our `2.75–15.22 yr^-1` sensitivity bracket and confirming that mass scaling away from $4\times 10^6\,M_\odot$ cannot be pinned down without a time-dependent 2D evolving Fokker–Planck calculation.

### 3.2 Reconciling the `2.66–5.06×` Analytic-Dehnen vs Stage-1-MC Classical Discrepancy

In our original submission, dividing `Gamma_hills_yr` by the analytic Dehnen classical rate `R_class_dehnen_matched_yr` introduced a mass-dependent distortion because `R_class_dehnen_matched_yr / R_dehnen15_Schw_yr` varied from **`2.66` to `5.06`** across $[10^4, 10^7]\,M_\odot$. Running Stage 1's 2D Schwarzschild geodesic MC directly on the Stage 2 Dehnen $\gamma=1.5$ cluster at Stage 1's converged production accuracy (`mc_classical_dehnen_pair` in `src/stage2_hills_scaling.py`, `F_safe=0.025, n_orbits=1000`) splits this discrepancy into two exact parts:
1. **Nearly constant Dehnen-vs-Peebles profile offset (`2.45–2.78×`):** Because the Dehnen normalization ($N_\star = 20 M_\bullet/M_\odot, r_a = 4 r_{\rm inf}$) has $2.50\times$ higher inner number density than Stage 1's Peebles normalization ($M_\star(<r_{\rm inf}) = M_\bullet$), partially offset by Spitzer vs orbit-averaged $\kappa_\star$, `R_deh_MC(<=4r_inf) / R_s1_15MC` stays nearly flat across all 8 masses (`2.69, 2.72, 2.77, 2.78, 2.65, 2.63, 2.58, 2.45`).
2. **High-mass bias in the analytic Dehnen $S_{\rm eff}$ (`1.00–2.85×`):** Comparing the analytic formula to same-profile Dehnen MC (`R_deh_an / R_deh_MC(<=r_inf)` = `1.04, 1.03, 1.00, 1.04, 1.34, 2.01, 2.27, 2.85`; vs `<=4r_inf`: `1.03, 1.01, 0.96, 0.96, 1.10, 1.47, 1.64, 2.06`) shows that evaluating Peters (1964) at $r_p = 4\,r_g$ with a slow $1/(1+t_{\rm gw}/t_{\rm rlx})$ tail out to $40\,r_{\rm inf}$ artificially inflated `R_deh_an` at $M_\bullet \ge 10^6\,M_\odot$ — the same Keplerian-$4\,r_g$ bias diagnosed in Stage 1 — thereby artificially steepening the anchored low-mass Hills/Classical rise.

We therefore replace the biased analytic denominator in our revised primary model with **Stage 1's converged `F_safe=0.025` $\gamma=1.5$ MC rate (`R_dehnen15_Schw_yr`)**, which agrees to `~5%` with full same-profile Dehnen MC ($\le 4r_{\rm inf}$) on the anchored cosmic Hills rate (`9.99` vs `9.45 yr^-1`) and lowers the fiducial Hills rate from `15.22` to **`9.99 yr^-1`** (`10.0 yr^-1`).

### 3.3 Unvalidated Extrapolation & Sensitivity Away from $4\times 10^6\,M_\odot$

**Explicit scope narrowing:** Because only $M_\bullet = 4\times 10^6\,M_\odot$ is benchmarked against an evolving 2D Fokker–Planck calculation, **all Hills rates away from $4\times 10^6\,M_\odot$ are an unvalidated static-profile extrapolation**. In particular, for a closed NSC without continuous binary formation, our static steady-state loss-cone supply predicts `frac_rt_10Gyr = 1.92` ($10^5$), `6.93` ($3\times 10^4$), and `20.38` ($10^4\,M_\odot$) — exhausting the entire initial BBH population well within 10 Gyr. Applying a closed-cluster 10 Gyr finite-reservoir depletion factor $(1 - e^{-f})/f$ completely reverses the low-mass rise.

| $M_\bullet\,[M_\odot]$ | $a_{\rm hard}$ [AU] | $t_{\rm evap}$ [Gyr] | `frac_rt` (10 Gyr) | `R_an / S1_MC15` | $H/C$ (S1 MC15, prim.) | $H/C$ (Deh. MC $\le 4r_{\rm inf}$) | $H/C$ (Deh. MC $\le r_{\rm inf}$) | $H/C$ (analytic, orig.) | $H/C$ (closed-cluster cap) | Log-flat (S1 MC15) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $10^4$ | 174.1 | 0.44 | **20.38** | 2.78 | **1.073** | 1.029 | 0.750 | 1.628 | **0.037** | 1.629 |
| $3\times 10^4$ | 103.7 | 0.96 | **6.93** | 2.75 | **0.608** | 0.576 | 0.424 | 0.934 | **0.062** | 0.793 |
| $10^5$ | 58.8 | 2.28 | **1.92** | 2.67 | **0.320** | 0.298 | 0.224 | 0.505 | **0.101** | 0.360 |
| $3\times 10^5$ | 35.0 | 5.08 | 0.55 | 2.66 | **0.183** | 0.170 | 0.134 | 0.291 | **0.104** | 0.187 |
| $10^6$ | 19.8 | 12.38 | 0.13 | 2.93 | **0.120** | 0.117 | 0.102 | 0.173 | **0.097** | 0.110 |
| $3\times 10^6$ | 11.8 | 28.10 | 0.03 | 3.87 | **0.112** | 0.110 | 0.108 | 0.122 | **0.108** | 0.086 |
| $4\times 10^6$ *(anchor)* | 10.3 | 34.87 | 0.02 | 4.22 | **0.116** | **0.116** | **0.116** | **0.116** | **0.116** | 0.082 |
| $10^7$ | 6.7 | 69.51 | 0.01 | 5.06 | **0.119** | 0.125 | 0.125 | 0.099 | **0.126** | 0.073 |

*(All $H/C$ values above are for $\mu_b = 1.0$ vs Stage 1 `SchwGeo`; at fiducial `Kerr0.9`, $H/C(4\times 10^6, \mu_b=1) = 0.0614$, and scaling by $\mu_b = 0.2$ reduces all ratios by $5\times$. For binary-mass variants under S1 MC15 scaling, `20+20 M_sun (0.25 AU)` gives `0.743` ($10^4$) $\to$ `0.067` ($4\times 10^6$) $\to$ `0.062` ($10^7$), and `15+5 M_sun (0.1 AU)` gives `1.071` $\to$ `0.112` $\to$ `0.116`. Across all 7 extrapolation variants, fiducial cosmic Hills ($z\le 4$) spans **`2.75–15.22 yr^-1`**: `deh_mc1_depcap` `2.75`, `const_0116` `3.54`, `s1_mc15_depcap` `3.62`, `deh_mc1` `7.22`, `deh_mc4` `9.45`, revised primary `s1_mc15` **`9.99`**, original `analytic_orig` `15.22 yr^-1`.)*

![Stage 2 Hills scaling and unvalidated extrapolation envelope](figs/fig2_hills_scaling.png)

---

## 4. Stage 3: AGN-Disk Audit, Pre-Threshold Intrinsic Volumetric Rates $\mathcal{R}_c(M_\bullet, z)$, and Variance Budget

### 4.1 Direct Local-Rate Audit vs Xue+26 (`0.025–0.39 Gpc^-3 yr^-1` for $\xi_2$)

Xue et al. (2026, Sec. III.3) state a local wet EMRI rate of **`0.025–0.39 Gpc^-3 yr^-1`** for the log-normal ERDF $\xi_2$. Direct integration of their Table 2 (with stellar interactions) and Eqs. (18)–(22) yields:

| Scheme (`with_interactions`, ERDF $\xi_2$) | $\Phi_4$ | $\Phi_1$ | $\Phi_2$ | $\Phi_3$ | Range [$\mathrm{Gpc}^{-3}\,\mathrm{yr}^{-1}$] |
|---|---:|---:|---:|---:|---|
| Log-rate interp. on $[10^5, 10^7]\,M_\odot$ (original) | 0.0090 | 0.0193 | 0.0504 | 0.0931 | `0.0090–0.0931` |
| **Linear-in-rate interp. on $[10^5, 10^7]\,M_\odot$ (revised primary)** | **0.0147** | **0.0245** | **0.0695** | **0.1980** | **`0.0147–0.1980`** |
| Linear-in-rate extended to $\log_{10} l_E \in [-3, +1]$ (linear extrap.) | 0.0150 | 0.0247 | 0.0702 | 0.2044 | `0.0150–0.2044` |
| Linear-in-rate clamped on $[10^{4.75}, 10^{7.25}]\,M_\odot$ (5-bin Fig. 6 span) | 0.0185 | 0.0289 | 0.0971 | 0.2743 | `0.0185–0.2743` |
| Linear-in-rate clamped on Fig. 6 linear-midpoint edges $[10^{4.818}, 10^{7.318}]$ | 0.0188 | 0.0299 | 0.1052 | 0.2546 | `0.0188–0.2546` |
| Discrete 4-bin $l_E$ weights on $[10^5, 10^7]$ / $[10^{4.75}, 10^{7.25}]$ | 0.0140 / 0.0178 | 0.0243 / 0.0290 | 0.0680 / 0.0967 | 0.1818 / 0.2509 | `0.0140–0.1818` / `0.0178–0.2509` |
| Cubic spline / linear in $(M, l_E)$ on $[10^5, 10^7]$ | 0.0145 / 0.0116 | 0.0294 / 0.0231 | 0.0798 / 0.0625 | 0.1600 / 0.1301 | `0.0145–0.1600` / `0.0116–0.1301` |
| $M$-cell max + linear in $\log_{10} l_E$ on $[10^5, 10^7]$ | 0.0171 | 0.0282 | 0.0805 | 0.2232 | `0.0171–0.2232` |
| **Strict $l_E$-cell max ceiling of Table 2 on $[10^5, 10^7]\,M_\odot$** | **0.0268** | **0.0360** | **0.1110** | **0.4166** | **`0.0268–0.4166`** |
| **Strict 2D 4-corner cell-max ceiling on $[10^5, 10^7]\,M_\odot$** | **0.0332** | **0.0475** | **0.1389** | **0.4807** | **`0.0332–0.4807`** |
| Xue+26 Sec. III.3 stated range | — | — | — | — | `0.025–0.39` |

*(For the broken power-law ERDF $\xi_1$ on $[10^5, 10^7]\,M_\odot$, the corresponding local rates across $\Phi_1\text{–}\Phi_4$ are `0.0030–0.0563` [log-rate] and `0.0051–0.0793 Gpc^-3 yr^-1` [linear-in-rate].)*

Two findings explain the gap completely:
1. **Log-rate vs linear-in-rate interpolation:** Because $\xi_2$ places `90.55%` of its probability mass on $\log_{10} l_E \in [-1, 0]$ (peaking at $l_E=0.25, \log_{10} l_E=-0.602$) where Table 2 jumps by $11\text{–}65\times$ for $M_\bullet \le 10^6\,M_\odot$ (e.g., $35 \to 2258\,\mathrm{Gyr}^{-1}$ at $10^{5.5}\,M_\odot$), convex log-rate interpolation underpredicts linear-in-rate interpolation (`RegularGridInterpolator` applied directly to $\Gamma_{\rm EMRI}$, as Xue+26 Fig. 2's caption specifies) by up to $5\times$ at $l_E=0.25$. Adopting linear-in-rate interpolation raises our $\xi_2$ local rate from `0.0090–0.0931` to **`0.0147–0.1980 Gpc^-3 yr^-1`** (`0.0185–0.2743` on $[10^{4.75}, 10^{7.25}]\,M_\odot$), closing roughly half of the log-space gap (`2.8–4.2×` $\to$ `1.7–2.0×`).
2. **Table 2 ceiling proof:** Integrating $\Phi_1$ with $\mathrm{d}\log_{10} M$ over $[10^5, 10^7]\,M_\odot$ yields `[0.0316, 0.7316, 0.5184, 0.1083]` (no int.) and `[0.00555, 0.00050, 0.02229, 0.02646]` $\mathrm{Gyr}^{-1}\,\mathrm{Mpc}^{-3}$ (with int.) across $\log_{10} l_E = -3, -2, -1, 0$, matching Xue+26's own Fig. 2 side panels (`[0.0324, 0.7269, 0.5178, 0.1101]` and `[0.0053, 0.00049, 0.0218, 0.0260]`) to $\sim 1\text{–}2\%$ and ruling out a $\mathrm{d}\ln M$ convention. Maximizing over $M$ alone with linear $\log_{10} l_E$ interpolation only reaches `0.0171–0.2232 Gpc^-3 yr^-1`. Even replacing $\Gamma(M, l_E)$ on every $\log_{10} l_E$ cell by the **maximum of its two Table 2 endpoints** gives `0.0268–0.4166 Gpc^-3 yr^-1` (and taking the **strict 2D 4-corner maximum** on every $[M_i, M_{i+1}]\times[l_j, l_{j+1}]$ cell gives `0.0332–0.4807 Gpc^-3 yr^-1`); thus Xue+26's stated `0.025–0.39` sits at `93–94%` of the $l_E$-cell-max ceiling (`75–81%` of the absolute 2D 4-corner ceiling) and does not follow from Table 2 + Eqs. (18)–(22) on $[10^5, 10^7]\,M_\odot \times [10^{-3}, 1]$ under any standard interpolation (reaching `0.023–0.38` from Table 2 requires expanding the mass integral to $[10^{4.5}, 10^{7.5}]\,M_\odot$ or reflects unprinted internal grid/lifetime choices).

*Table 3 & Babak+17 rough checks:* Using an approximate chosen LISA horizon $z_{\max}(M)$ curve yields `0.75–24.9` (log-rate) or `1.43–48.5` (linear-rate) vs Xue+26 Table 3 (`0.6–29.3 yr^-1`). An independent first-principles circular-inspiral LISA SNR $\ge 20$ horizon calculation using the Robson, Cornish & Liu (2019) 4-yr sensitivity curve (`data/extra_checks.json`) gives Table 3 ratios spanning `0.21–3.19` (Schwarzschild, $m_{\rm BH}=30\,M_\odot$), `0.29–4.57` (Schwarzschild, $50\,M_\odot$), and `1.42–5.50` (Kerr $\chi=0.9$, $40\,M_\odot$) — demonstrating that Table 3 depends by $>5\times$ on secondary-mass and spin assumptions and cannot substitute for the direct threshold-free local-rate audit above. Over $z\le 4.5$, `Barausse12` classical/total = `153.1 / 176.9 yr^-1` (Babak+17 `M1/M10`: `1600/1520`, near `M8: 180`), and `Gair10` classical = `15.7 yr^-1` (Babak `M11: 13`, `M5: 140`).

### 4.2 Wet Table 2 Interpolation & AGN-Lifetime Sensitivity

Interpolating Table 2 linearly in rate rather than in $\log_{10}\Gamma$ roughly doubles both our fiducial and optimistic disk totals, and our previous optimistic `754 yr^-1` (now `1502 yr^-1` linear) included an added phenomenological factor of **`5`** for an assumed $t_{\rm AGN} = 20\,\mathrm{Myr}$ burst relative to Xue+26's $100\,\mathrm{Myr}$ baseline (`Eq. 23`):

| Scenario ($M_\bullet \in [10^4, 10^7]\,M_\odot, z \le 4$) | Wet $z=0$ (log10 / **linear**) [$\mathrm{Gpc}^{-3}\,\mathrm{yr}^{-1}$] | Wet $z\le 4$ (log10 / **linear**) [$\mathrm{yr}^{-1}$] | Note |
|---|---:|---:|---|
| Fiducial ($\Phi_2/\xi_1$, recoil ON, $t_{\rm AGN}=100\,\mathrm{Myr}$) | `0.0128` / **`0.0236`** | `6.29` / **`12.53`** | Linear is `1.99×` log10 |
| Conservative ($\Phi_1/\xi_1$, recoil ON, $100\,\mathrm{Myr}$) | `0.0031` / **`0.0070`** | `1.75` / **`4.10`** | Linear is `2.34×` log10 |
| Optimistic ($\Phi_3/\xi_2$, recoil ON, **$100\,\mathrm{Myr}$ Xue+26 baseline**) | `0.1833` / **`0.4075`** | `150.79` / **`300.43`** | No added lifetime boost |
| Optimistic ($\Phi_3/\xi_2$, recoil ON, **$20\,\mathrm{Myr}$, added $5\times$ factor**) | `0.9163` / **`2.0374`** | `753.97` / **`1502.16`** | Includes added `5×` burst factor |
| Wet no-interaction ref. ($\Phi_2/\xi_2$, no recoil, $100\,\mathrm{Myr}$) | `0.8113` / **`0.9692`** | `1451.44` / **`1789.58`** | Recoil-free ceiling |

### 4.3 Unified Pre-Threshold Intrinsic Rate Matrix (`linear` Table 2, Stage 1 $\gamma=1.5$ MC Hills, `(1 - mu_b)` CO-Mass Conservation)

Full $49\times 41$ grid in `data/stage3_grids.npz` and CSV in `data/intrinsic_rates_grid.csv`. Extrapolated wet cosmic rate shares below $10^5\,M_\odot$ (`M_BH^0.5`): **fiducial `4.2%`, conservative `0.1%`, optimistic (`100` or `20 Myr`) `33.9%`, wet no-int `0.4%`** (varying the $<10^5\,M_\odot$ taper from a hard cutoff to flat $M_\bullet^0$ shifts fiducial wet by $<5\%$, `11.95–12.81 yr^-1`, and optimistic `100 Myr` across `193.7–382.6 yr^-1`).

Mass-integrated rates over $M_\bullet\in[10^4, 10^7]\,M_\odot$ [$\mathrm{Gpc}^{-3}\,\mathrm{yr}^{-1}$]:

| $z$ | Classical (fid., `1-mu_b`) | Hills (fid., MC-scaled, extrap.) | Wet (fid., linear / log) | Wet (opt., `100 Myr` / `20 Myr, 5×`) | Wet (no int., $\xi_2$, linear) |
|---:|---:|---:|---:|---:|---:|
| 0.0 | 0.259 | 0.018 | `0.0236` / `0.0128` | `0.407` / `2.037` | 0.969 |
| 0.5 | 0.256 | 0.018 | `0.0489` / `0.0253` | `1.040` / `5.199` | 4.921 |
| 1.0 | 0.257 | 0.018 | `0.0418` / `0.0210` | `0.987` / `4.935` | 5.685 |
| 2.0 | 0.259 | 0.018 | `0.0168` / `0.0082` | `0.440` / `2.199` | 3.005 |
| 3.0 | 0.260 | 0.018 | `0.0090` / `0.0044` | `0.227` / `1.136` | 1.475 |
| 4.0 | 0.260 | 0.018 | `0.0090` / `0.0046` | `0.193` / `0.967` | 0.948 |

![Stage 3 intrinsic rates and dominant-channel phase diagram](figs/fig3_intrinsic_rates_phase.png)

### 4.4 Host- and CO-Mass-Conserving Sobol Global Variance Decomposition

| Uncertainty Factor | $S_1$ (fixed $\eta_\bullet$) | $S_T$ (fixed $\eta_\bullet$) | $S_T(\mathrm{wet/cls})$ | $S_T(\mathrm{hil/cls})$ | $S_T$ ($\eta_\bullet\in[0.01,0.10]$) |
|---|---:|---:|---:|---:|---:|
| `AGN_demography_ERDF` | **0.510** | **0.510** | 0.396 | 0.000 | **0.403** |
| `Wet_recoil_toggle` | **0.431** | **0.438** | 0.359 | 0.000 | **0.314** |
| `CO_frac_10x` ($\eta_\bullet$) | — | — | — | — | **0.161** |
| `BHMF_slope_model` | 0.017 | 0.042 | 0.165 | 0.039 | **0.144** |
| `AGN_lifetime` ($20\text{–}100\,\mathrm{Myr}$) | 0.030 | 0.037 | 0.034 | 0.000 | 0.028 |
| `NSC_occupation` | 0.010 | 0.009 | 0.028 | 0.009 | 0.028 |
| `Cusp_slope_segreg` | 0.000 | 0.006 | 0.025 | 0.040 | — |
| `GR_Kerr_spin` | 0.003 | 0.002 | 0.013 | 0.020 | 0.008 |
| `Hills_binary_frac` ($\mu_b\in[0.02,0.5]$) | -0.001 | 0.001 | 0.013 | **0.880** | 0.005 |

*(Sensitivity checks: log10 Table 2 + original analytic Hills at $N_{\rm base}=16{,}384$ gives `AGN_demog = 0.468`, `Wet_recoil = 0.469`, `p5/p50/p95 = [1.59, 2.25, 2.96]` vs revised primary `[1.72, 2.39, 3.08]`. An expanded 10-factor Sobol diagnostic in `data/extra_checks.json` explicitly adding `Wet_Table2_interp` [log10 $\leftrightarrow$ linear] and `Hills_extrap_model` [closed-cluster depletion cap $\leftrightarrow$ Stage 1 MC15 $\leftrightarrow$ analytic] confirms `AGN_demography_ERDF` [`0.491`] and `Wet_recoil_toggle` [`0.449`] still dominate `log10 R_tot` [`Wet_Table2_interp = 0.009`, `Hills_extrap_model = 0.000`], while `Hills_extrap_model` contributes `S_T = 0.123` to `log10(Hil/Cls)`, second behind `Hills_binary_frac` [`0.814`].)*

![Stage 4 Sobol variance decomposition and convergence](figs/fig4_variance_budget.png)

---

## 5. Verification & Convergence Tables

- **Stage 1 MC orbit count** ($10^6\,M_\odot, \gamma=7/4$, 2D Schw., `F_safe=0.025`): `400/bin` $\to$ `1.6243e-8` (`cliff=0.441`), `1200/bin` $\to$ `1.6622e-8` (`0.425`), `2400/bin` $\to$ `1.6130e-8` (`0.429`; binomial $1\sigma$ half-width $\le 0.0129$ at `1500`).
- **Stage 1 `F_safe` plateau** (`1000/bin`, `800/bin` at `0.0125`): `0.20` $\to$ `1.1788e-8 (0.564)`, `0.10` $\to$ `1.3513e-8 (0.483)`, `0.05` $\to$ `1.4708e-8 (0.457)`, **`0.025` $\to$ `1.6522e-8 (0.429)`, `0.0125` $\to$ `1.5576e-8 (0.423)`**.
- **Stage 2 Hill 3-body** ($\beta=1.0$): `(t=1, dt=1)` $\to$ `f_sep=0.5525, D_med=0.6585`; `(t=2, dt=1)` $\to$ `0.5550, 0.6484`; `(t=1, dt=0.5)` $\to$ `0.5467, 0.6563`.
- **Stage 3 quadrature** `(n_M, n_z, n_lE)` (`z<=4`, revised primary): `(25,21,16)` $\to$ `141.58/9.99/12.52/164.08`; `(50,41,31)` $\to$ `141.61/9.99/12.53/164.13`; `(100,81,61)` $\to$ `141.64/9.99/12.53/164.16` (`<0.02%`).
- **Stage 3 Sobol Saltelli `n_base`** (revised primary): `2048` $\to$ `[1.73, 2.37, 3.08], 0.518`; `8192` $\to$ `[1.71, 2.39, 3.08], 0.522`; `32768` $\to$ `[1.72, 2.39, 3.08], 0.510`.
- **Conservation & analytic checks:** Kerr IBSO residuals $<10^{-6}$; $L=12\,r_g$ quadrupole ratio `1.14` vs `1.11`; `ELlc_only = 1.0000`; $V_c(z\le 4) = 1653.3\,\mathrm{Gpc}^3$; ERDF norms `1.00000006, 1.00000230`; `f_AGN + f_quies = 1` and `R_class` `(1 - mu_b)` CO-mass conservation enforced across grid and Sobol.

---

## 6. Explicit Scope, Assumptions, and Weakest Steps

1. **Unvalidated Hills mass extrapolation:** Only $M_\bullet = 4\times 10^6\,M_\odot$ is anchored to Sersante+26's evolving 2D FP benchmark (`0.116`, where our uncalibrated static ratio is `1.42–6.09`). Values at other masses are an unvalidated static-profile extrapolation spanning `2.8–15.2 yr^-1` (fiducial $z\le 4$) depending on the classical denominator and whether closed-cluster BBH depletion (`frac_rt_10Gyr > 1` below $10^5\,M_\odot$) suppresses the low-mass rate.
2. **Wet AGN Table 2 interpolation, normalization gap, and low-mass extrapolation:** Coarse Table 2 sampling causes a $\sim 2\times$ swing between log-rate and linear-in-rate interpolation (`6.3` vs `12.5 yr^-1` fiducial; `150.8` vs `300.4 yr^-1` optimistic at `100 Myr`; `754` vs `1502 yr^-1` with our added `5×` burst factor for `20 Myr`). Even linear interpolation (`0.015–0.198 Gpc^-3 yr^-1` on $[10^5, 10^7]\,M_\odot$, `0.019–0.274` on $[10^{4.75}, 10^{7.25}]\,M_\odot$) sits below Xue+26's stated `0.025–0.39` (which lies at `93–94%` of Table 2's strict cell-maximum ceiling). In addition, `4.2%` (fiducial) and `33.9%` (optimistic) of the cosmic wet rate extrapolates below $10^5\,M_\odot$ as $M_\bullet^{0.5}$, `E_AGN(logM=4, z=3, xi1) = 0.145` hits the lower `0.2` clip, ERDF shape does not evolve with $z$, and super-Eddington AGNs are excluded.
3. **Dry-channel microphysics scope:** $z$-independent NSC profiles, fixed $m_{\rm CO}=10\,M_\odot$, orbit-averaged diffusion, Schwarzschild `r_p` approximation inside Kerr `mode==2`, capped strong-field flux (`geo_fac <= 20`), and no vector resonant relaxation or cusp scouring.
