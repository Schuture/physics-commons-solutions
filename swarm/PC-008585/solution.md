# PC-008585: Unified Pre-Threshold Intrinsic EMRI Formation Rates by Channel, Black-Hole Mass, and Redshift

**Problem statement:** Estimate the intrinsic extreme mass-ratio inspiral (EMRI) formation rate per unit comoving volume and source-frame time, $\mathcal{R}_c(M_\bullet, z) \equiv \mathrm{d}^3 N_c / (\mathrm{d}V_c\,\mathrm{d}t_{\rm src}\,\mathrm{d}\log_{10} M_\bullet)$ (in $\mathrm{Gpc}^{-3}\,\mathrm{yr}^{-1}\,\mathrm{dex}^{-1}$), as a function of central massive black-hole (MBH) mass $M_\bullet \in [10^4, 10^7]\,M_\odot$ and redshift $z \in [0, 4]$, **before imposing any detector threshold**, across all three formation channels: (1) classical two-body stellar relaxation, (2) Hills tidal separation of stellar-mass black-hole binaries (BBHs), and (3) wet gas-disk migration in active galactic nuclei (AGNs).

**Reproduce:** `bash work/PC-008585/run_all.sh` (uses `OMP_NUM_THREADS=3 NUMBA_NUM_THREADS=3`, total ~54 min at converged `F_safe=0.025`: Stage 1 ~53 min, Stage 2 ~18 s, Stage 3 ~22 s, extra checks ~10 s, figures ~2 s). All numeric outputs are stored in `work/PC-008585/data/`.

**Verdict:** `partial` — reconciles the 2026 classical relativistic-correction discrepancy, extends Hills/Classical across $M_\bullet \in [10^4, 10^7]\,M_\odot$, and produces unified pre-threshold $\mathcal{R}_c(M_\bullet, z)$ + Sobol variance budgets with strict host and CO-mass conservation; framed as `partial` because the Hills scaling anchors static Dehnen $\gamma=1.5$ to evolving 2D FP (`anchor_fac = 0.0803`), `7.5%` (fiducial) / `29.0%` (optimistic) of the cosmic wet rate extrapolates below $10^5\,M_\odot$, dry NSC parameters do not evolve with $z$, and Kerr `mode==2` uses Schwarzschild $r_p$ with a capped strong-field flux.

---

## Executive Summary

*(Re-run after independent verifier audit #35 fixing: Hill `D_val` `+` sign, `t_evap` `m_star` factor, `(1 - mu_b)` CO-mass conservation on `R_class`, tighter `F_safe=0.025` Stage 1 convergence, exact `n_AGN<=n_tot` / `f_quies=1-f_AGN` inside Sobol, harmonized `geo_fac` exp `2.0`, and `fig2(c)` layout.)*

1. **Resolution of the 2026 classical relativistic-correction discrepancy (`2603.09547` $\sim 8\times$ vs `2610.18964` $\sim 2.5\times$):**
   - We reproduce Feng & Tang (`2603.09547v1`) Table 1 across all 18 $(M_\bullet, \gamma)$ rows (max relative error **`9.04%` at $M_\bullet=10^5\,M_\odot,\gamma=2$** [`R_N`]; `8.43%` at $10^6, \gamma=2$; $<0.5\%$ for $\gamma\le 1.75$) and derive their exact scaling laws: $a_{\rm cri}^{\rm FT}/a_{\rm cri}^{\rm N} = 2^{5/[2(3-\gamma)]}$ and $\Gamma^{\rm FT}/\Gamma^{\rm N} \simeq 2^{5(9-4\gamma)/[4(3-\gamma)]}$.
   - Their energy-dependent $L_{\rm lc}(E)$ modification changes rates by $<0.4\%$ (`ELlc_only = 0.9962–1.0000`). The entire $1.8\text{–}10.8\times$ jump comes from replacing $r_{p,\rm lc}=8\,r_g$ with $4\,r_g$ inside **Keplerian** Peters (1964) (implying unphysical $L=2\sqrt{2}\,GM_\bullet/c < 4\,GM_\bullet/c$), combined with step-function $S(a)$ and single-mass $\eta_\bullet=1$.
   - Our Schwarzschild parabolic geodesic quadrupole integral confirms real zoom-whirl enhancement at frame-invariant $L > 4\,r_g$ ($\Delta E_{\rm geo}/\Delta E_{\rm Kep} = 18.23, 13.21, 9.85, 6.21, 2.75, 1.14$ at $L=4.02, 4.05, 4.10, 4.25, 5.0, 12.0\,r_g$). In diffusive 2D/3D MC at converged **`F_safe=0.025`** ($\gamma=7/4, \eta_\bullet=10^{-2}$), Schwarzschild geodesic/Keplerian peaks at **$1.65\times$** at $10^6\,M_\odot$ (vs Alush+26 Table 1: $1.644\times 10^{-8}$ vs $1.300\times 10^{-8}$, ratio **`1.26`**; `2D_Kepler`: `1.001e-8` vs `7.20e-9`, `1.39`; `3D_0.5`: `1.800e-8` vs `1.90e-8`, **`0.95`**; `3D_0.9`: `2.152e-8` vs `2.80e-8`, **`0.77`**; `3D_0.99`: `2.262e-8` vs `3.10e-8`, **`0.73`**). 3D Kerr $\chi_\bullet=0.9$/Keplerian reaches **$2.68\times$** at $4\times 10^6\,M_\odot$ and collapses to **$1.01\times$** at $10^4\,M_\odot$ (`cliff_frac = 0.58`, matching Mancieri+24 `2409.09122v2` up to $\sim 55\%$).

2. **Mass-dependent Hills BBH capture scaling ($M_\bullet \in [10^4, 10^7]\,M_\odot$):**
   - Direct Numba restricted 3-body Hill RK4 integration (with corrected `+0.5 r·R/R^3` potential term, verified against full Newtonian 3-body) yields $f_{\rm sep}(\beta)=0.571$ at $\beta=1.0$ ($0.637$ at $1.5$, $0.808$ at $5.0$; pinhole-weighted $58.5\%$ vs Sersante+26 `2610.13294v1` $64\%$) and median energy kick **`|D| = 0.667 [0.389, 0.840]`** at $\beta=1.0$ (matching Sari+2010 and giving `med_a_cap = 2.44e-3 pc`).
   - On Sersante+26's Dehnen $\gamma=1.5$ anchor ($4\times 10^6\,M_\odot, \sigma=88\,\mathrm{km/s}, a_{\rm BBH}=0.1\,\mathrm{AU}, \mu_b=1.0$): `frac_rt_10Gyr = 2.43%` (ref `1.04%`), `f_cap->EMRI = 94.6%` (ref `59%`), `f_cap->DP = 0.13%`, **`mean_e_pl = 0.054`** (ref `0.034`), $\Gamma_{\rm H} = 5.38\times 10^{-8}\,\mathrm{yr}^{-1}$ (ref `1.56e-8`), unsegregated classical $3.75\times 10^{-8}\,\mathrm{yr}^{-1}$ (ref `1.344e-7`).
   - Anchoring the ratio at $4\times 10^6\,M_\odot$ to Sersante's **`0.116`** vs `SchwGeo` (`anchor_fac = 0.0803`; note **relative to fiducial `Kerr0.9`, `H/C(4e6, mu_b=1) = 0.0614`**!), rising $f_{\rm pinhole}$ (`0.07 -> 0.69`), $f_{\rm cap\to EMRI}$ (`0.90 -> 1.00`), and $a_{\rm hard}$ (`6.7 -> 174.1 AU`, `t_evap = 0.44–69.51 Gyr`, all `f_surv = 1.0`) drive $\Gamma_{\rm H}/\Gamma_{\rm C}(\mu_b=1)$ from **`0.099` ($10^7$) $\to 0.116$ ($4\times 10^6$) $\to 0.173$ ($10^6$) $\to 0.505$ ($10^5$) $\to 0.934$ ($3\times 10^4$) $\to 1.628$ ($10^4\,M_\odot$)** (**`2.473`** for log-flat `[0.1, a_hard]`; **`0.326`** at $\mu_b=0.2$).

3. **Unified pre-threshold intrinsic volumetric rates $\mathcal{R}_c(M_\bullet, z)$ and Sobol variance budget ($M_\bullet\in[10^4, 10^7]\,M_\odot, z\in[0,4]$):**
   - End-to-end validation vs Xue+26 (`2605.29305v1`) Table 3 reproduces all 8 $(\xi_{1,2}, \Phi_{1..4})$ rates within **`0.85–1.49×`**. Enforcing strict host conservation ($f_{\rm AGN} + f_{\rm quies} = 1$), **strict CO-mass conservation (`(1 - mu_b)` on `R_class`, matching Sersante's $\mu/(1-\mu)$ convention!)**, Neumayer+20 NSC occupation, and Shen+20 Global Fit A bolometric QLF downsizing (`E_AGN(4,3,xi1) = 0.145` clipped to `[0.2, 50.0]`):
     - **Fiducial** (`Barausse12`, Kerr $\chi=0.9$, $\eta_\bullet=10^{-2}$, $\mu_b=0.2$, $\Phi_2/\xi_1$, recoil ON, $t_{\rm AGN}=100\,\mathrm{Myr}$): $z=0$ **`0.300 Gpc^-3 yr^-1`** (`0.259` cls / `0.028` Hil / `0.013` wet); $z\le 4$ **`163.1 yr^-1`** (`141.6` / `15.2` / `6.3`). **Classical dominates `99.2%` of $(M_\bullet, z)$** (wet `0.8%`).
     - **Conservative** (`Gair10`, $f_{\rm NSC,low}$, Schw., $\mu_b=0.05$, $\Phi_1/\xi_1$, recoil ON): $z=0$ **`0.025 Gpc^-3 yr^-1`**, $z\le 4$ **`13.6 yr^-1`** (`11.7` / `0.14` / `1.75`).
     - **Optimistic (recoil ON)** (`Barausse12`, $f_{\rm NSC}=1$, segregated cusp, log-flat Hills $\mu_b=0.5$, $\Phi_3/\xi_2$, $t_{\rm AGN}=20\,\mathrm{Myr}$): $z=0$ **`1.420 Gpc^-3 yr^-1`**, $z\le 4$ **`1027.8 yr^-1`** (`175.2` / `98.6` / `754.0`). **Wet dominates `92.7%` of $(M_\bullet, z)$** (Hills `6.9%`, classical `0.4%`).
     - **Wet no-interaction reference** (fiducial dry + $\Phi_2/\xi_2$, no recoil): $z=0$ **`1.098 Gpc^-3 yr^-1`**, $z\le 4$ **`1605.6 yr^-1`** (`139.0` / `15.2` / `1451.4`). **Wet dominates `55.9%`**.
   - **Host-conserving Sobol variance decomposition** (`Saltelli`, $N_{\rm base}=32{,}768$, enforcing $n_{\rm AGN}\le n_{\rm tot}$, $f_{\rm quies}=1-f_{\rm AGN}$, and $(1-\mu_b)$): at fixed $\eta_\bullet=10^{-2}$, $\log_{10} R_{\rm tot}(z\le 4)$ spans `[1.59, 2.26, 2.97]` (`39–933 yr^-1`), dominated by **`Wet_recoil_toggle` ($S_T = 0.464$)** and **`AGN_demography_ERDF` ($S_T = 0.462$)** (~93% combined), while `GR_Kerr_spin` is **`0.004`** and `Hills_binary_frac` is `0.001` (`0.872` of `Hil/Cls`). With $\eta_\bullet \in [0.01, 0.10]$: `AGN_demog` `0.329`, `Wet_recoil` `0.305`, `CO_frac_10x` `0.205`, `BHMF` `0.186`, `GR_Kerr_spin` `0.009`.

---

## 1. Sources Opened and Verified

| arXiv ID | Authors & Date | Sections Opened | Role |
|---|---|---|---|
| `2603.09547v1` | Feng & Tang (2026-03-10) | Full HTML (Sec. I–V, Table 1) | Schwarzschild loss-cone $\sim 8\times$ claim & ablation target |
| `2610.18964v1` | Alush, Stone & Hughes (2026-10-13) | HTML (Sec. I–VII, Eqs. 22–32, Table 1) | Kerr 3D geodesic MC benchmark & $F_E, F_{L_z}, F_Q$ fits |
| `2409.09122v2` | Mancieri, Broggi, Bonetti & Sesana (2025-02-05) | HTML (Sec. 2.1, 3.1, 4.1–4.2, 5) | Cliffhanger threshold ($M_\bullet \lesssim 3\times 10^5\,M_\odot$, $\le 55\%$) |
| `2610.13294v1` | Sersante et al. (2026-10-09) | HTML (Sec. 2.1–2.2, 3.1–3.2, 4) | Hills BBH anchor ($4\times 10^6\,M_\odot$, `156` vs `1,344`, $\mu/(1-\mu)$) |
| `2605.29305v1` | Xue, Haiman, Tagawa & Bartos (2026-05-28) | HTML (Sec. II–IV, Tables 1–3, Eqs. 17–24) | Wet AGN Table 2 rates, ERDFs $\xi_{1,2}$, BHMFs $\Phi_{1..4}$, Table 3 |
| `1703.09722v2` | Babak et al. (2018-04-11) | HTML (Sec. II, Eqs. 5–6, Table 1) | `Barausse12`, `Gair10` BHMFs & $z\le 4.5$ reference rates |
| `2001.02696` | Shen et al. (2020) | HTML (Sec. 3.1, 4.1–4.2, Eqs. 11, 14, Table 4) | Bolometric QLF redshift evolution (Global Fit A) |
| `2001.03626` | Neumayer, Seth & Böker (2020) | HTML (NSC occupation fraction) | $f_{\rm NSC}(M_\star)$ peak $\gtrsim 80\%$ near $10^9\,M_\odot$ |
| `2101.09146v6` | Pan & Yang (2021-06-15) | API abstract | Background wet-channel context |
| `2110.10175v2` | Volonteri, Habouzit & Colpi (2022-04-15) | API abstract | Problem context |

*(Excluded after opening: `2603.01353` [LLM paper] and `1906.03981` [nonlinear oscillators].)*

---

## 2. Stage 1: Relativistic Loss-Cone Reconciliation & Classical Rates (`F_safe=0.025`)

### 2.1 Feng & Tang (2026) Ablation Ladder

$$a_{\rm cri} \propto r_{p,\rm lc}^{-5/[2(3-\gamma)]} \implies \frac{a_{\rm cri}(4\,r_g)}{a_{\rm cri}(8\,r_g)} = 2^{5/[2(3-\gamma)]}, \qquad \frac{\Gamma(4\,r_g)}{\Gamma(8\,r_g)} \simeq 2^{5(9-4\gamma)/[4(3-\gamma)]}$$

All 18 rows in `data/stage1_results.json` agree with FT Table 1 to $<0.5\%$ for $\gamma \le 1.75$ and max **`9.04%` at $M_\bullet=10^5\,M_\odot,\gamma=2$ (`R_N`)** (`8.43%` at $10^6, \gamma=2$); `ELlc_only = 0.9962–1.0000`. Note: our Cohn–Kulsrud flux uses standard Merritt Eq. (6.72) denominator $\alpha(1-R)+\ln(1/R)$; Alush+26 Eq. (31)'s $(\alpha-1)$ form raises capture rates by $+5.8\%$ ($10^4$) to $+6.0\%$ ($10^6$).

### 2.2 Schwarzschild Parabolic Geodesic Zoom-Whirl Check

$\Delta E_{\rm quad,geo}/\Delta E_{\rm Kep}$ at fixed $L$: `18.23` ($L=4.02$), `13.21` (`4.05`), `9.85` (`4.10`), `6.21` (`4.25`), `4.17` (`4.50`), `2.75` (`5.00`), `1.87` (`6.00`), `1.38` (`8.00`), `1.14` (`12.00` vs $(r_{p,\rm Kep}/r_{p,\rm Schw})^{7/2}=1.11$).

### 2.3 Benchmark vs Alush+26 Table 1 & Classical Mass Grid (`F_safe=0.025`, `geo_fac` exp `2.0`)

Note: Stage 1 and Stage 2 both use harmonized `geo_fac = min(20.0, (rp_kep_exact / max(rp_phys, 1.8))**2.0)` (`1.25` for prograde Kerr `L<4.5`); for Kerr `mode==2`, `rp_phys` approximates Kerr pericenter via `_schw_rp_from_EL`.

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

| $M_\bullet\,[M_\odot]$ | 2D Kepler | 2D Schw. Geo. | 3D Kerr $\chi=0.9$ | Geo/Kep | Kerr/Kep | Cliff. (Schw/K9) | Shallow | Segreg. ($\gamma_\bullet=2$) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $10^4$ | $8.33\times 10^{-9}$ | $8.54\times 10^{-9}$ | $8.40\times 10^{-9}$ | 1.03 | 1.01 | 0.58 / 0.59 | $1.63\times 10^{-9}$ | $1.15\times 10^{-8}$ |
| $3\times 10^4$ | $1.13\times 10^{-8}$ | $1.21\times 10^{-8}$ | $1.19\times 10^{-8}$ | 1.07 | 1.05 | 0.57 / 0.58 | $3.18\times 10^{-9}$ | $1.56\times 10^{-8}$ |
| $10^5$ | $1.38\times 10^{-8}$ | $1.58\times 10^{-8}$ | $1.63\times 10^{-8}$ | 1.14 | 1.18 | 0.54 / 0.57 | $6.00\times 10^{-9}$ | $2.03\times 10^{-8}$ |
| $3\times 10^5$ | $1.33\times 10^{-8}$ | $1.81\times 10^{-8}$ | $1.97\times 10^{-8}$ | 1.36 | 1.48 | 0.51 / 0.57 | $1.02\times 10^{-8}$ | $2.44\times 10^{-8}$ |
| $10^6$ | $1.01\times 10^{-8}$ | $1.66\times 10^{-8}$ | $2.16\times 10^{-8}$ | 1.65 | 2.15 | 0.42 / 0.55 | $1.51\times 10^{-8}$ | $2.62\times 10^{-8}$ |
| $3\times 10^6$ | $7.62\times 10^{-9}$ | $1.16\times 10^{-8}$ | $2.00\times 10^{-8}$ | 1.53 | 2.62 | 0.27 / 0.51 | $1.78\times 10^{-8}$ | $2.45\times 10^{-8}$ |
| $4\times 10^6$ | $7.13\times 10^{-9}$ | $1.01\times 10^{-8}$ | $1.91\times 10^{-8}$ | 1.42 | 2.68 | 0.20 / 0.49 | $1.84\times 10^{-8}$ | $2.37\times 10^{-8}$ |
| $10^7$ | $5.72\times 10^{-9}$ | $6.91\times 10^{-9}$ | $1.44\times 10^{-8}$ | 1.21 | 2.51 | 0.03 / 0.39 | $1.69\times 10^{-8}$ | $1.93\times 10^{-8}$ |

![Stage 1 GR ablation and S(a) curves](figs/fig1_gr_ablation.png)

---

## 3. Stage 2: Restricted 3-Body Hills Capture and Mass Scaling (`D_val` `+` fixed, `t_evap` fixed)

On Sersante+26's anchor ($M_\bullet=4\times 10^6\,M_\odot$, Dehnen $\gamma=1.5$, $\sigma=88\,\mathrm{km/s}, a_{\rm BBH}=0.1\,\mathrm{AU}, \mu_b=1.0$): `frac_rt_10Gyr = 2.43%` (ref `1.04%`), `f_sep = 58.5%` (ref `64%`), `D_med(beta=1) = 0.667 [0.389, 0.840]`, `med_a_cap = 2.44e-3 pc`, `f_cap->EMRI = 94.6%` (ref `59%`), `f_cap->DP = 0.13%`, `mean_e_plunge = 0.054` (ref `0.034`), $\Gamma_{\rm H} = 5.38\times 10^{-8}\,\mathrm{yr}^{-1}$ (ref `1.56e-8`), unsegregated classical $3.75\times 10^{-8}\,\mathrm{yr}^{-1}$ (ref `1.344e-7`). Anchoring to Sersante's **`0.116`** vs `SchwGeo` uses `anchor_fac = 0.0803` (**vs fiducial `Kerr0.9`, `H/C(4e6, mu_b=1) = 0.0614`**).

| $M_\bullet\,[M_\odot]$ | $a_{\rm hard}$ [AU] | $t_{\rm evap}$ [Gyr] | $f_{\rm pinhole}$ | $f_{\rm cap\to EMRI}$ | $\Gamma_{\rm H}/\Gamma_{\rm C}$ (0.1 AU, $\mu_b=1$) | Log-flat ($\mu_b=1$) | 0.1 AU ($\mu_b=0.2$) | $20+20$ ($\mu_b=1$) | $15+5$ ($\mu_b=1$) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $10^4$ | 174.1 | 0.44 | 0.69 | 1.00 | **1.628** | **2.473** | **0.326** | 1.128 | 1.625 |
| $3\times 10^4$ | 103.7 | 0.96 | 0.63 | 1.00 | **0.934** | **1.217** | 0.187 | 0.614 | 0.938 |
| $10^5$ | 58.8 | 2.28 | 0.52 | 1.00 | **0.505** | **0.568** | 0.101 | 0.315 | 0.505 |
| $3\times 10^5$ | 35.0 | 5.08 | 0.40 | 1.00 | **0.291** | 0.296 | 0.058 | 0.175 | 0.292 |
| $10^6$ | 19.8 | 12.38 | 0.25 | 1.00 | **0.173** | 0.158 | 0.035 | 0.104 | 0.172 |
| $3\times 10^6$ | 11.8 | 28.10 | 0.14 | 0.96 | **0.122** | 0.094 | 0.024 | 0.073 | 0.119 |
| $4\times 10^6$ | 10.3 | 34.87 | 0.12 | 0.96 | **0.116** | 0.082 | 0.023 | 0.067 | 0.112 |
| $10^7$ | 6.7 | 69.51 | 0.07 | 0.90 | **0.099** | 0.061 | 0.020 | 0.052 | 0.096 |

*(All `0.1 AU` binaries satisfy $a_{\rm BBH} < a_{\rm hard}$ with `f_surv = 1.0`; `t_evap` uses Binney & Tremaine Eq. 7.147 including `m_star` in the denominator.)*

![Stage 2 Hills scaling](figs/fig2_hills_scaling.png)

---

## 4. Stage 3: Pre-Threshold Intrinsic Volumetric Rates $\mathcal{R}_c(M_\bullet, z)$ and Variance Budget

### 4.1 Validation vs Xue+26 Table 3 and Babak+17 Table 1

All 8 $(\xi_{1,2}, \Phi_{1..4})$ combinations match Xue+26 Table 3 within `0.85–1.49×` (`0.75–24.90 yr^-1` vs `0.6–29.3 yr^-1`; ERDF norms `1.00000006` and `1.00000230`). Over $z\le 4.5$, `Barausse12` classical/total = `153.1 / 176.1 yr^-1` (Babak `M1/M10`: `1600/1520`, near `M8: 180`), and `Gair10` classical = `15.7 yr^-1` (Babak `M11: 13`, `M5: 140`).

### 4.2 Pre-Threshold Intrinsic Rate Matrix (`(1 - mu_b)` CO-mass conservation enforced)

Full $49\times 41$ grid in `data/stage3_grids.npz` and CSV in `data/intrinsic_rates_grid.csv`. Extrapolated wet cosmic rate shares below $10^5\,M_\odot$ (`M_BH^0.5`): **fiducial `7.5%`, conservative `0.1%`, optimistic `29.0%`, wet no-int `0.5%`**.

Mass-integrated rates over $M_\bullet\in[10^4, 10^7]\,M_\odot$ [$\mathrm{Gpc}^{-3}\,\mathrm{yr}^{-1}$]:

| $z$ | Classical (fid., `1-mu_b`) | Hills (fid., $\mu_b=0.2$) | Wet (fid., recoil) | Wet (opt., recoil, `20 Myr`) | Wet (no int., $\xi_2$) |
|---:|---:|---:|---:|---:|---:|
| 0.0 | 0.259 | 0.028 | 0.0128 | 0.916 | 0.811 |
| 0.5 | 0.256 | 0.028 | 0.0253 | 2.518 | 4.015 |
| 1.0 | 0.257 | 0.028 | 0.0210 | 2.463 | 4.614 |
| 2.0 | 0.259 | 0.028 | 0.0082 | 1.132 | 2.430 |
| 3.0 | 0.260 | 0.028 | 0.0044 | 0.579 | 1.194 |
| 4.0 | 0.260 | 0.028 | 0.0046 | 0.470 | 0.772 |

![Stage 3 intrinsic rates and dominant-channel phase diagram](figs/fig3_intrinsic_rates_phase.png)

### 4.3 Host- and CO-Mass-Conserving Sobol Global Variance Decomposition

| Uncertainty Factor | $S_1$ (fixed $\eta_\bullet$) | $S_T$ (fixed $\eta_\bullet$) | $S_T(\mathrm{wet/cls})$ | $S_T(\mathrm{hil/cls})$ | $S_T$ ($\eta_\bullet\in[0.01,0.10]$) |
|---|---:|---:|---:|---:|---:|
| `Wet_recoil_toggle` | **0.459** | **0.464** | 0.411 | 0.000 | **0.305** |
| `AGN_demography_ERDF` | **0.459** | **0.462** | 0.386 | 0.000 | **0.329** |
| `CO_frac_10x` ($\eta_\bullet$) | — | — | — | — | **0.205** |
| `BHMF_slope_model` | 0.035 | 0.067 | 0.139 | 0.047 | **0.186** |
| `AGN_lifetime` ($20\text{–}100\,\mathrm{Myr}$) | 0.022 | 0.028 | 0.029 | 0.000 | 0.019 |
| `NSC_occupation` | 0.014 | 0.013 | 0.024 | 0.010 | 0.035 |
| `Cusp_slope_segreg` | 0.002 | 0.009 | 0.021 | 0.040 | — |
| `GR_Kerr_spin` | 0.004 | 0.004 | 0.011 | 0.020 | 0.009 |
| `Hills_binary_frac` ($\mu_b\in[0.02,0.5]$) | -0.001 | 0.001 | 0.011 | **0.872** | 0.004 |

![Stage 4 Sobol variance decomposition and convergence](figs/fig4_variance_budget.png)

---

## 5. Verification & Convergence Tables

- **Stage 1 MC orbit count** ($10^6\,M_\odot, \gamma=7/4$, 2D Schw., `F_safe=0.025`): `400/bin` $\to$ `1.6243e-8` (`cliff=0.441`), `1200/bin` $\to$ `1.6622e-8` (`0.425`), `2400/bin` $\to$ `1.6130e-8` (`0.429`; binomial $1\sigma$ half-width $\le 0.0129$ at `1500`).
- **Stage 1 `F_safe` plateau** (`1000/bin`, `800/bin` at `0.0125`): `0.20` $\to$ `1.1788e-8 (0.564)`, `0.10` $\to$ `1.3513e-8 (0.483)`, `0.05` $\to$ `1.4708e-8 (0.457)`, **`0.025` $\to$ `1.6522e-8 (0.429)`, `0.0125` $\to$ `1.5576e-8 (0.423)`**.
- **Stage 2 Hill 3-body** ($\beta=1.0$, `+` sign fixed): `(t=1, dt=1)` $\to$ `f_sep=0.5525, D_med=0.6585`; `(t=2, dt=1)` $\to$ `0.5550, 0.6484`; `(t=1, dt=0.5)` $\to$ `0.5467, 0.6563`.
- **Stage 3 quadrature** `(n_M, n_z, n_lE)` (`z<=4`): `(25,21,16)` $\to$ `141.58/15.22/6.44/163.23`; `(50,41,31)` $\to$ `141.61/15.22/6.28/163.11`; `(100,81,61)` $\to$ `141.64/15.22/6.25/163.11` (`<0.002%`).
- **Stage 3 Sobol Saltelli `n_base`**: `2048` $\to$ `[1.60, 2.23, 2.97], 0.477`; `8192` $\to$ `[1.58, 2.25, 2.97], 0.475`; `32768` $\to$ `[1.59, 2.26, 2.97], 0.464`.
- **Conservation & analytic checks:** Kerr IBSO residuals $<10^{-6}$; $L=12\,r_g$ quadrupole ratio `1.14` vs `1.11`; `ELlc_only = 1.0000`; $V_c(z\le 4) = 1653.3\,\mathrm{Gpc}^3$; ERDF norms `1.00000006, 1.00000230`; `f_AGN + f_quies = 1` and `R_class` `(1 - mu_b)` CO-mass conservation enforced across grid AND Sobol.

---

## 6. Explicit Scope, Assumptions, and Weakest Steps

1. **Hills anchor (`anchor_fac = 0.0803`) & static Dehnen profile:** Anchoring static Dehnen $\gamma=1.5$ to Sersante+26's evolving 2D FP ratio `0.116` (`H/Kerr0.9 = 0.0614` at `4e6, mu_b=1`) assumes the static-to-evolving offset is mass-independent.
2. **Wet AGN extrapolation & QLF clip:** `7.5%` (fiducial) and `29.0%` (optimistic) of the total cosmic wet rate extrapolates Xue+26 Table 2 below $10^5\,M_\odot$ as $M_\bullet^{0.5}$; `E_AGN(logM=4, z=3, xi1) = 0.145` hits the lower `0.2` clip. Fixed ERDF shape with $z$; no super-Eddington AGNs.
3. **Dry-channel microphysics scope:** $z$-independent NSC profiles, fixed $m_{\rm CO}=10\,M_\odot$, orbit-averaged diffusion, Schwarzschild `r_p` approximation inside Kerr `mode==2`, capped strong-field flux (`geo_fac <= 20`), and no vector resonant relaxation or cusp scouring.
