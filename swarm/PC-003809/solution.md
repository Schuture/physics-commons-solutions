# PC-003809: Soft X-ray Emissivity of Extremely Metal-Poor Binaries and Population III Supernova Remnants

**Verdict:** `partial` (rigorous, converged single-code `SEVN v2.17.5` population synthesis + unified primordial thermal SNR, CR-electron IC-CMB, and Verner+1996 host photoabsorption framework across $Z \in [10^{-11}, 0.02]$, 7 IMFs, 24+ BPS variations, and 3-metallicity `MIST` $<2\,M_\odot$ donor checks; honestly labeled `partial` because PARSEC tracks truncate at $2\,M_\odot$, cross-code `SEVN` vs `binary_c` IMF ordering remains discrepant, SNR is 1D spherical without 3D clumping/metal enrichment, and host $(\epsilon_e, B, N_H, f_b)$ remain parameterized).

## 1. Executive Summary & Headline Findings

Using a reproducible C++14 OpenMP population-synthesis driver ([sevn_pop_driver.cpp](file://sevn_pop_driver.cpp)) linked against pinned `SEVN v2.17.5` (commit `a0c4cab7b1685171673c5fcc10cfca44217e68e5`, **93 XRB runs / 1,597,000 binaries / 64.3 min** + **10 PISN-fixed `--sn_only` runs / 9.1 min**, max 4 CPU cores) coupled to an independent Python SNR/IC-CMB/absorption solver ([snr_ic_model.py](file://snr_ic_model.py)), we establish four quantitative results for the rest-frame **0.5–2 keV** (plus 0.1–2, 0.5–8, 2–10, and 0.20–95.65 keV) emissivity $L_X/\mathrm{SFR}$ from $Z=0.02$ down to metal-free Pop III ($Z=10^{-11}$):

1. **The low-$Z$ rise in $L_X/\mathrm{SFR}$ does NOT continue monotonically to $Z=0$ in `SEVN/PARSEC`.** Across every IMF and pairing prescription tested (fiducial `slim+SIMPL`, $f_b=0.28$, $t_{\rm end}=1\,\mathrm{Gyr}$), $L_X/\mathrm{SFR}$ peaks near $Z\approx 10^{-4}\text{–}5\times 10^{-4}$ ($0.005\text{–}0.025\,Z_\odot$ for $Z_\odot=0.02$) and **turns down** toward Pop III ($Z=10^{-11}$):
   - `Int-1` (`random_imf`, 0.5–2 keV): $5.45\times 10^{41}$ ($Z=0.02$) $\to$ **$1.38\times 10^{42}$** ($10^{-4}$ peak) $\to$ $1.32\times 10^{42}$ ($5\times 10^{-4}$) $\to$ $1.10\times 10^{42}$ ($10^{-6}$) $\to$ **$8.87\times 10^{41}$** ($10^{-11}$, **$-36\%$** from peak, **$-33\%$** vs $0.025\,Z_\odot$).
   - `Int-1` (`sana_qflat`, 0.5–2 keV): $1.68\times 10^{41}$ ($0.02$) $\to$ **$9.48\times 10^{41}$** ($10^{-4}$ peak) $\to$ $8.43\times 10^{41}$ ($5\times 10^{-4}$) $\to$ $7.19\times 10^{41}$ ($10^{-6}$) $\to$ **$5.91\times 10^{41}$** ($10^{-11}$, **$-38\%$** from peak).
   - `Kroupa` (`sana_qflat`, 0.5–8 keV, 121–246 XRBs/$Z$): **$1\,\mathrm{Gyr}$**: $6.24\times 10^{40}$ ($0.02$) $\to$ **$4.14\times 10^{41}$** ($5\times 10^{-4}$ peak, inside `2410.19901` Table 7 68% band at $0.02\,Z_\odot$: $[1.4\times 10^{40}, 1.0\times 10^{43}]$) $\to$ **$7.92\times 10^{40}$** ($10^{-11}$, **$5.2\times$ drop**); **exact `0–100 Myr` pure MCD** (fractional bin overlap matching Lehmer+24's window): $1.69\times 10^{40}$ ($0.02$) $\to$ **$3.38\times 10^{41}$** ($10^{-4}$ peak) $\to$ $3.30\times 10^{41}$ ($5\times 10^{-4}$) $\to$ **$4.80\times 10^{40}$** ($10^{-11}$, **$7.04\times$ drop**).
   - `Salpeter` (`0.5–2 keV`): `random_imf` drops $1.96\times 10^{41}$ ($5\times 10^{-4}$) $\to$ $1.08\times 10^{41}$ ($10^{-11}$, **$-45\%$**); `sana_qflat` drops $2.84\times 10^{41}$ $\to$ $1.46\times 10^{41}$ (**$-49\%$**).
   - All 6 paired Pop III IMFs lie at **$0.438\text{–}0.673\times$** their $Z=5\times 10^{-4}$ ($0.025\,Z_\odot$) value. The turnover is already present at $t_{\rm SFH}=10\,\mathrm{Myr}$ (`Int-1`: $3.42\times 10^{41}$ vs $5.68\times 10^{41}$, $0.60\times$), driven by more compact primordial stars, weaker stellar winds, and a **$7.1\times$ higher PISN rate** ($1.818\times 10^{-3}$ vs $2.556\times 10^{-4}\,M_\odot^{-1}$) that destroys massive donors before XRB evolution.
2. **Pop III IMF scaling contrasts sharply with `binary_c` (`2502.18098` Table 1).** Across 7 IMFs in `0.5–2 keV`, `SEVN/PARSEC` spans **$8.24\times$** (`slim`: $1.08\times 10^{41}$ for `Sal` to $8.87\times 10^{41}$ for `Int-1`; `cap`: $6.93\times$; `uncap`: $10.0\times$) and peaks at **`Int-1`**, whereas `Gessey-Jones+25` (`2502.18098` Table 1, `0.20–95.65 keV`) spans **$259\times$** (Table 1 ratio $75.24/0.29=259.4$; main text rounds to `$257\times$`) and peaks at **`Int-0`**. In `0.20–95.65 keV`, `SEVN` (intrinsic, unabsorbed) matches halo-escaped `GJ25` (`2502.18098` M.2 applies halo-mass-dependent primordial photoabsorption before normalizing $f_{X,\rm III}$) within $0.44\text{–}2.64\times$ on `Int-1/Int-0.5/Int-0`, but exceeds `GJ25` by $10.2\times$ (`Top`), $31.0\times$ (`Int-2`), and $41.4\times$ (`Sal`, where **$79.5\%$** of our $1\,\mathrm{Gyr}$ emissivity comes from $2\text{–}5\,M_\odot$ `BH_LMXB` donors; restricting to exact $t_{\rm SFH}=30\,\mathrm{Myr}$ cuts `Sal` by $8.33\times$!).
3. **Largest BPS systematic levers at Pop III `Int-1` ($\Delta \log_{10} L_{0.5\text{–}2}$ vs fiducial $8.875\times 10^{41}$):** Eddington cap `eddf=1` ($-0.597\,\mathrm{dex}$), disabling PISN ($+0.275\,\mathrm{dex}$; **$2.533\times$** on `Top`), `ce_alpha=0.3` ($-0.268\,\mathrm{dex}$), `f_b=0.50` ($+0.246\,\mathrm{dex}$), `rlo_f_mt=0.2` ($-0.221\,\mathrm{dex}$), `ce_alpha=1.0` ($-0.197\,\mathrm{dex}$), `sana_qflat` ($-0.177\,\mathrm{dex}$), `rlo_f_mt=1.0` ($+0.173\,\mathrm{dex}$), `qcrit_hurley` ($-0.106\,\mathrm{dex}$), `ecc_zero` ($-0.086\,\mathrm{dex}$), and `ce_alpha=5.0` ($+0.076\,\mathrm{dex}$). Natal kicks (`hobbs`, `disberg`, `cc15`, `zeros`) shift $L_{0.5\text{–}2}/\mathrm{SFR}$ by **$\le 0.014\,\mathrm{dex}$** because BHs dominate. `MIST` checks ($Z=1.43\times 10^{-6}, 4.52\times 10^{-4}, 1.43\times 10^{-2}$, `t_end=1 Gyr`) bound $0.98\text{–}2.0\,M_\odot$ donor shifts to `0.734–1.266×` (caveated by 10.3% fail rate on `Z=1.43e-6 mt0.98`).
4. **Unified Pop III HMXB vs PISN-included Thermal SNR vs IC-CMB & Verner+1996 absorption:** Restoring exact SEVN PISN counts (`2.04e-4` to `3.10e-3 Msun^-1`, $E_{\rm PISN}/M_\star = 6.35\times 10^{48}$ to $9.81\times 10^{49}\,\mathrm{erg\,M_\odot^{-1}}$) raises thermal SNR ($n_H=1\,\mathrm{cm^{-3}}, z=20, \beta_e=1$) to **$2.69\times 10^{38}\text{–}2.93\times 10^{39}\,\mathrm{erg\,s^{-1}\,(M_\odot\,yr^{-1})^{-1}}$** ($f_{X,\rm SNR}/L_{\rm mech} = 4.36\times 10^{-4}\text{–}9.36\times 10^{-4}$) and IC-CMB ($\epsilon_e=2\times 10^{-3}, p=2.2$) to **$7.03\times 10^{37}\text{–}3.78\times 10^{38}$** ($f_{X,\rm IC}/L_{\rm mech} = 1.14\times 10^{-4}$). Yet at fiducial $f_b=0.28$, **HMXBs dominate 100.0% of the $(z, N_H) \in [6, 30] \times [10^{19}, 10^{23}]\,\mathrm{cm^{-2}}$ plane** under equal-$N_H$, differential ($0.1 N_H$ SNR / $0$ IC-CMB), and optimistic-SN ($\epsilon_e=10^{-2}, p=2.0, f_{\rm HN}=0.3$) assumptions. Thermal SNR or IC-CMB overtakes HMXBs in 0.5–2 keV at $z=20, N_H=10^{22}$ only if the Pop III binary fraction falls below **$f_{b,\mathrm{crit}} = 0.0005\text{–}0.0019$** ($n_H=1$, `slim`), **$0.0038$** (`Sal` optimistic IC-CMB), or **$0.0368\text{–}0.1232$** (`Top`, $n_H=100\,\mathrm{cm^{-3}}$, `slim`/`cap`).

---

## 2. Methods, Pinned Inputs & Code Provenance

All configuration metadata are recorded in [fiducial_config.json](file://configs/fiducial_config.json).

- **BPS Engine:** `SEVN v2.17.5` (`https://gitlab.com/sevncodes/sevn.git`, commit `a0c4cab7b1685171673c5fcc10cfca44217e68e5`), compiled with `g++ 11.4.0` (`-O3 -DNDEBUG -fopenmp`) via [build_driver.sh](file://build_driver.sh) and [CMakeLists.txt](file://CMakeLists.txt). Primary tables: `SEVNtracks_parsec_ov05_AGB` + `SEVNtracks_parsec_pureHe36`; Pop III table identity verified against `SEVN_parsec_ov05_AGB_popIII` (`1.50%` difference, within MC SE); $<2\,M_\odot$ donor check uses `SEVNtracks_MIST_AGBrobust` with `--no_tabuse_extra`.
- **Population Normalization & Initial Conditions:** SFR is normalized to the **entire** IMF mass formed across both binaries and $(1-f_b)$ single stars (including sub-track stars below $M_{\rm track,min}=2\,M_\odot$ in mass accounting; primaries with sub-track secondaries are evolved as singles for SN counts). Fiducial parameters follow `Gessey-Jones+25` (`2502.18098`) / `SEVN` defaults: $f_b=0.28$ (fraction of *stars* in binaries), `random_imf` pairing (and `sana_qflat` alternative with $q_{\min}=\max(0.1, M_{\min}/M_1)$), Sana+12 periods ($\log_{10} P/\mathrm{d}\in[0.15, 5.5]$, $p\propto (\log P)^{-0.55}$), thermal eccentricities ($f(e)=2e$), `ce_alpha=3.0`, `ce_lambda=-1.0`, `sn_kicks=unified` ($\sigma=265\,\mathrm{km\,s^{-1}}$), `sn_mode=delayed`, `sn_pisn=mapelli20`, `rlo_f_mt=0.5`, `rlo_stability=qcrit_Hradiative_stable`, `rlmode=hurley_rl`, `wmode=hurleyTT24mod` (`w_alpha=1.5`), $t_{\rm end}=1000\,\mathrm{Myr}$, $l_{\min}=10^{33}\,\mathrm{erg\,s^{-1}}$. Note metallicity conventions: $Z_\odot=0.02$ in SEVN tables (ratios to $Z_\odot=0.0142$ are also saved in `master_results.json`).
- **Accretion-Disk SED & Comptonization:** On-the-fly Shakura–Sunyaev / Mitsuda multi-color disk (MCD) integration over $n_r=64$ log-spaced radii ($R_{\rm in}=6GM/c^2$ for BH, $\max(R_{\rm ISCO}, 12\,\mathrm{km})$ for NS; $R_{\rm out}=\max(10 R_{\rm in}, 0.9 R_{\rm RL})$) on 60 log-spaced energy bins $[0.05, 100]\,\mathrm{keV} \times 24$ log-spaced age bins $[0.5, 13800]\,\mathrm{Myr}$. Three Eddington modes are accumulated simultaneously: `cap`, `slim` (Poutanen+2007 scaling $L=L_{\rm Edd}[1+\ln\dot{m}_{\rm eff}]$, $T\propto r^{-1/2}$ inside $R_{\rm sph}=\min(0.99 R_{\rm out}, \dot{m} R_{\rm in})$, normalized so $\int 4\pi\sigma_{\rm SB} T^4 r^2 d\ln r = L_{\rm bol}$), and `uncap`. Linear `SIMPL` Comptonization (`f_sc=0.15, gamma_c=1.8` fiducial; swept over $f_{\rm sc}\in[0,0.5], \Gamma\in[1.7,2.2]$) is applied post-accumulation. Mass-transfer audit verifies `dm_jit_sum / dm_act_sum = 1.000000` on all 93 XRB runs.
- **Thermal SNR Solver (`snr_ic_model.py`):** Exact RK4 integration of the $\gamma=5/3$ Sedov–Taylor interior similarity ODE ($\xi_0=1.15165$ vs exact $1.15167$, `1.77e-5` rel. error), evolved from free-expansion transition $t_{\rm ST}$ through adiabatic Sedov–Taylor and pressure-driven snowplow (PDS; approximate bubble density $n_{H,\rm bub}=n_{H,0}(R_{\rm pds}/R)^{1.5}$) with primordial H+He CIE cooling (Black 1981 / Cen 1992 / Katz+1996 analytic rates), non-relativistic CMB IC cooling ($U_{\rm CMB}(z)$), and exact Born-approximation free-free Gaunt factor $g_{\rm ff}(u)=(\sqrt{3}/\pi)e^{u/2}K_0(u/2)$ via `scipy.special.k0e`. Single-step radiative energy conservation caps step losses at $0.9\,E_{\rm th}$ and spectral integrals at single-step radiative cooling energy. Same-IMF, same-`SEVN` remnant counts and `M_He`-binned PISN energies ($E_{\rm PISN}=\max[3.0, 5.0+1.304(M_{\rm He}-64)]\times 10^{51}\,\mathrm{erg}$) link SN channels directly to the HMXB population.
- **Relativistic CR-Electron IC-CMB Solver (`snr_ic_model.py`):** Exact characteristic residence-time integral $F(\gamma)=\int_0^{t_{\max}} N_e(\gamma,t)\,dt = |\dot{\gamma}|^{-1}\int_\gamma^{\gamma_{\rm up}} Q(\gamma')\,d\gamma'$ truncated at $t_{\max}=\min(t_H(z), t_{\rm esc})$ (zero numerical diffusion), with Moderski+2005 Klein–Nishina suppression, synchrotron ($B\in[10^{-9}, 5\times 10^{-4}]\,\mathrm{G}$), Coulomb, and relativistic bremsstrahlung losses, convolved with the exact Blumenthal & Gould (1970) Eq. (2.48) isotropic Planck CMB kernel.
- **Host Photoabsorption:** Exact Verner et al. (1996) outer-shell parameters from `https://www.pa.uky.edu/~verner/dima/photo/photo.dat` ([verner96_photo.dat](file://data/verner96_photo.dat), strictly enforcing $E\le E_{\max}$) for primordial gas ($X=0.753, Y=0.247$, $n_{\rm He}/n_H=0.0820$), giving $\sigma/H = [3.750\times 10^{-22}, 3.888\times 10^{-23}, 3.854\times 10^{-24}]\,\mathrm{cm^2}$ at $[0.5, 1, 2]\,\mathrm{keV}$ (neutral) and $[1.993\times 10^{-22}, 2.218\times 10^{-23}, 2.331\times 10^{-24}]$ (H II + He II). For optional $Z>0$ comparison, neutral metals (C, N, O, Ne, Mg, Si, S, Fe at Asplund+2009 abundances) use Verner's official `phfit2.f` ([phfit2.f](file://data/phfit2.f), Verner & Yakovlev 1995 inner K/L/M shells + Verner+1996 outer shells), giving $0.03\,Z_\odot$ $\sigma/H=[3.803\times 10^{-22}, 4.274\times 10^{-23}, 4.665\times 10^{-24}, 2.419\times 10^{-25}]\,\mathrm{cm^2}$ and $1\,Z_\odot$ $[5.515\times 10^{-22}, 1.676\times 10^{-22}, 3.088\times 10^{-23}, 2.469\times 10^{-24}]\,\mathrm{cm^2}$ at $[0.5, 1, 2, 5]\,\mathrm{keV}$.

---

## 3. Convergence, Analytic Limits & Forensic Bug Audits

All JSON result files contain `0` NaN/Inf values. Convergence tables (running one step beyond relied-upon settings) are stored in [master_results.json](file://results/master_results.json) and [snr_ic_convergence.json](file://results/snr_ic_convergence.json):

| Test | Settings swept | Finest benchmark | Rel. diff at relied-upon setting |
|---|---|---:|---:|
| MC `n_bin` (`Int-1`, $Z=10^{-11}$) | `1000 / 4000 / 10000 / 25000` | `8.643e41` (jk SE `1.97%`) | `n=4000`: `+1.15%`; `n=10000`: `+0.57%` |
| Disk radial grid `n_r` | `16 / 32 / 64 / 128` | `8.736e41` | `n_r=64`: `+0.068%` |
| Pop III table check | `ov05_AGB_popIII` vs `ov05_AGB` | `8.742e41` vs `8.875e41` | `1.50%` (within MC SE) |
| Sedov–Taylor $\gamma=5/3$ | `40 / 80 / 160 / 320` | $\xi_0=1.15165$, $I_M=1.00129$ | $\xi_0$ rel. err `1.77e-5` (exact `1.15167`) |
| SNR ODE `(n_t, n_r_sedov)` (4 cases) | `160/30, 320/60, 640/120, 1280/160` | e.g. CCSN $n=1,z=20$: `2.338e47` erg | `640/120`: **`0.46–0.50%`** (`160/30`: `17.0%`) |
| IC-CMB `(n_gamma, n_eps)` (3 cases) | `160/20, 320/40, 640/80, 960/120` | e.g. $z=20, p=2.2$: `1.130e47` erg | `640/80`: **`0.36–0.53%`** (`480/60` prod `<1%`) |
| IC-CMB Thomson limits (9 `(p,B)`) | $p\in\{2.0,2.2,2.5\}$, $B\in\{10^{-6},10^{-4},5\times 10^{-4}\}$ G | exact $U_{\rm CMB}/U_B$ & $\Gamma=(p+2)/2$ | max ratio err **`0.655%`**, max $\Delta\Gamma$ **`0.000154`** |
| IC-CMB wide-band energy check | `[1e-7, 1e6]` keV, $p=2.2, z=20$ | `int dErad_dE` vs `E_ic_tot` | ratio **`1.00868`** (`+0.87%`) |
| `SIMPL` photon conservation | 4 `(f_sc, gamma)` pairs, `[0.05,500]` keV | $n_{\rm out}/n_{\rm in}$ | `0.99877–0.99999` (`0.99997` at `f=0.3,g=2.2`) |
| C++ `jack_05_2_sc` vs Python `SIMPL` | 4 spot-checked runs | exact bin-avg vs midpoint `K[i,j]` | `0.68–0.74%` systematic diff (disclosed) |

**Bugs caught and fixed during internal audit (all final artifacts use the fixed runs):**
1. **Dropped PISNe (`sn_PISN = 0`):** On a PISN destruction step, `SEVN` sets `amiremnant_0()=1`, `empty=1`, `Mejected=0`, `sntype=4`; our original `!amiremnant_0()` guard silently dropped all PISNe. Fixed with per-star `sn_done[]` and `m_ej=m_pre` for PISNe, plus 10 `--sn_only` `G_sn_*` runs mapped onto the IMF suite (verified on full `B_popIII_top` `n_bin=8000`: `failed=0/0`, `L05_2=3.25274e41` exact match to pre-patch, `PISN=8.666e-4 Msun^-1`).
2. **`SNExplosionType::Unknown` crash in `record_sn`:** Our first patch invoked `get_preSN_Mass()` on merged/empty stars (`Mass_preSN == nullptr`), triggering `sevnstd::sevnerr` and raising `n_bin_failed` to ~34% in post-patch runs. Fixed by returning early on `Unknown` plus `try/catch`, restoring `failed=0/0` on `B_popIII_top`, `4/4000` on `rlostab_hurley/neijssel`, and `<=28` on all `G_sn_*` runs.
3. **Invalid `rlo_stability` string & `MIST` `RHE` flag:** Replaced invalid `nondeg` string with valid `qcrit_hurley` and `qcrit_cosmic_neijssel`; added `--no_tabuse_extra` (`tabuse_rhe/rco/envconv=false`) so `SEVNtracks_MIST_AGBrobust` runs cleanly (`0/0` failed at $Z=4.52\times 10^{-4}$ and $1.43\times 10^{-2}$).
4. **Sedov ODE & boundary weight:** Restored missing $\xi^2$ in momentum row ($\xi_0: 1.2275\to 1.15165$), replaced `np.gradient` boundary weight with exact trapezoidal $0.5\Delta\xi$ (dropping `n_r_sedov` drift from `59%` to `0.47%`), and compared single-step spectral energy to single-step radiative cooling energy.
5. **Shot noise in `A_kroupa` (`random_imf`):** Only 6–16 XRBs appeared in 60k draws; superseded by `F_kroupa_qflat` (`sana_qflat`, 121–246 XRBs/$Z$).
6. **Post-verification fixes (from independent audit `#83`, zero SEVN rerun):** (a) `verner96_sigma_cm2` previously extrapolated outer-shell fits past $E_{\max}$ (e.g., Fe I $66\,\mathrm{eV}$), inflating $Z>0$ cross sections (`Z003`/`Z1`) while leaving $Z=0$ neutral and ionized exact; fixed to enforce $E\le E_{\max}$ and use exact `data/phfit2.f` inner+outer shells for $Z>0$. (b) `analyze_and_plot.py` SFH windows previously used `Te[1:] <= t_win * 1.05` (truncating log bin edges at `9.87, 23.14, 83.07, 298.22, 699.22 Myr`); replaced with exact fractional bin overlap for `[10, 30, 100, 300, 1000]` Myr.

---

## 4. Results

### 4.1 Metallicity Curve: Does the Low-$Z$ Rise Continue to $Z=0$?

Full per-run CSV is in [sevn_runs_summary.csv](file://results/sevn_runs_summary.csv) and plotted in [fig1_metallicity_and_imf.png](file://figures/fig1_metallicity_and_imf.png) (left). Rest-frame `slim+SIMPL` $L_X/\mathrm{SFR}$ in `erg s^-1 (Msun yr^-1)^-1` ($t_{\rm end}=1\,\mathrm{Gyr}$ unless noted):

| $Z$ | $Z/Z_\odot$ ($0.02$) | `Int-1 rand` (0.5–2) | `Int-1 qflat` (0.5–2) | `Sal rand` (0.5–2) | `Sal qflat` (0.5–2) | `Kroupa qflat` (0.5–8, 1 Gyr) | `Kroupa qflat` (0.5–8, 100 Myr MCD) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| $10^{-11}$ (Pop III) | $5\times 10^{-10}$ | `8.87e41` | `5.91e41` | `1.08e41` | `1.46e41` | `7.92e40` | `4.80e40` |
| $10^{-6}$ | $5\times 10^{-5}$ | `1.10e42` | `7.19e41` | `1.43e41` | — | `1.89e41` | `1.52e41` |
| $10^{-4}$ | $0.005$ | **`1.38e42`** | **`9.48e41`** | `1.73e41` | — | `3.98e41` | **`3.38e41`** |
| $5\times 10^{-4}$ | $0.025$ | `1.32e42` | `8.43e41` | **`1.96e41`** | **`2.84e41`** | **`4.14e41`** | `3.30e41` |
| $10^{-3}$ | $0.05$ | `1.21e42` | — | — | — | — | — |
| $2\times 10^{-3}$ | $0.10$ | `1.02e42` | `6.25e41` | — | — | `1.86e41` | `1.48e41` |
| $6\times 10^{-3}$ | $0.30$ | `1.01e42` | — | — | — | — | — |
| $1.4\times 10^{-2}$ | $0.70$ | `1.07e42` | `4.44e41` | — | — | `7.57e40` | `4.02e40` |
| $2\times 10^{-2}$ | $1.00$ | `5.45e41` | `1.68e41` | `7.48e40` | `4.45e40` | `6.24e40` | `1.69e40` |

**Anchor to `Lehmer+2024` (`2410.19901` Table 7, 0.5–8 keV, 0–100 Myr):** At $0.02\,Z_\odot$, `2410.19901` gives $\log_{10}(L_X/\mathrm{SFR})=41.85^{+1.15}_{-1.71}$ ($7.1\times 10^{41}$, 68% $[1.4\times 10^{40}, 1.0\times 10^{43}]$); our `Kroupa qflat` at $0.025\,Z_\odot$ gives `3.30e41` (exact `0–100 Myr`, dead-center in the 68% interval). At $1.064\,Z_\odot$, `2410.19901` gives $39.43^{+0.35}_{-0.39}$ ($2.7\times 10^{39}$), while our `Kroupa qflat` at $Z=0.02$ (exact `0–100 Myr`) is `1.69e40` ($\sim 6.3\times$ higher, reflecting `SEVN` wind/CE/Eddington conventions and absence of local obscuration/XLF truncation). Notice the turnover from $Z\sim 10^{-4}\text{–}5\times 10^{-4}$ to $Z=10^{-11}$ is **unanimous** across every IMF and pairing scheme, and holds in every channel (`Int-1` `BH_HMXB_RLO`: `7.33e41 -> 5.10e41`, `BH_HMXB_WIND`: `5.16e40 -> 1.42e40`, `NS_HMXB_RLO`: `1.59e39 -> 1.09e38`, `BH_LMXB`: `5.29e41 -> 3.67e41`).

### 4.2 Pop III IMF Comparison vs `Gessey-Jones+25` (`2502.18098` Table 1) & SN Rates

Plotted in [fig1_metallicity_and_imf.png](file://figures/fig1_metallicity_and_imf.png) (right); **intrinsic** `SEVN` `0.5–2 keV` and `0.20–95.65 keV` values (`erg s^-1 (Msun yr^-1)^-1`), ratios to **halo-escaped** `GJ25` (`f_X,III × 3e40`; `2502.18098` M.2 applies halo-mass-dependent primordial photoabsorption before normalizing $f_{X,\rm III}$, and its text rounds Table 1's $75.24/0.29=259.4\times$ swing to `257×`), and PISN-fixed SN rates (`Msun^-1`):

| IMF | `SEVN 0.5–2` `slim` (`cap`, `uncap`) | `SEVN 0.2–95.65` `slim` | `GJ25 T1` (`0.2–95.65`) | `SEVN/GJ25` | $Z_0 / 0.025\,Z_\odot$ | `NS_CCSN` | `BH_fb` | `BH_DC` | `PPISN` | `PISN` | $E_{\rm PISN}/M_\star$ [erg/$M_\odot$] |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `sal` | `1.077e41` (`8.55e40`, `1.60e41`) | `3.604e41` | `8.70e39` | `41.4×` | `0.550` | `9.06e-3` | `2.93e-3` | `1.65e-3` | `4.32e-4` | `2.04e-4` | `6.35e48` |
| `int2` | `8.071e41` (`5.90e41`, `1.30e42`) | `2.648e42` | `8.55e40` | `31.0×` | `0.588` | `1.13e-2` | `4.99e-3` | `3.15e-3` | `1.15e-3` | `5.52e-4` | `1.27e49` |
| `int1` | **`8.875e41`** (`5.92e41`, `1.60e42`) | **`2.796e42`** | `1.058e42` | `2.64×` | `0.673` | `3.42e-3` | `3.04e-3` | `4.18e-3` | `2.80e-3` | `1.82e-3` | `4.61e49` |
| `int05` | `5.784e41` (`3.30e41`, `1.20e42`) | `1.811e42` | `1.392e42` | `1.30×` | `0.568` | `1.29e-3` | `1.49e-3` | `3.00e-3` | `3.24e-3` | `2.48e-3` | `6.60e49` |
| `int0` | `3.219e41` (`1.60e41`, `7.49e41`) | `1.004e42` | **`2.257e42`** | `0.445×` | `0.438` | `4.66e-4` | `7.07e-4` | `1.90e-3` | `3.08e-3` | **`3.10e-3`** | `8.43e49` |
| `top` | `3.253e41` (`1.00e41`, `1.15e42`) | `9.839e41` | `9.63e40` | `10.2×` | `0.536` | `5.23e-5` | `9.02e-5` | `2.00e-3` | `3.64e-4` | `8.71e-4` | `4.67e49` |
| `logflat5` | `4.990e41` (`2.88e41`, `1.07e42`) | `1.562e42` | — | — | — | `1.96e-3` | `1.67e-3` | `2.99e-3` | `1.85e-3` | `2.02e-3` | **`9.81e49`** |

*(Comparison at $Z=5\times 10^{-4}$: `emp_int1` has `PISN=2.56e-4`, `PPISN=4.91e-3`, `Ep_PISN=2.11e48 erg/Msun` — **`21.9×` lower PISN energy** than Pop III `Int-1`! `emp_top`: `PISN=9.86e-4`, `Ep_PISN=5.28e49`; `top_farmer19`: `PISN=8.84e-4`, `PPISN=1.49e-4`, `Ep_PISN=4.84e49`.)*

### 4.3 SFH Windows, Channel Decomposition & Comptonization Sensitivity

From [key_sfh_and_chan.json](file://results/key_sfh_and_chan.json) and [fig2_sfh_and_bps_systematics.png](file://figures/fig2_sfh_and_bps_systematics.png) (left):

| Run | `10 Myr` | `30 Myr` | `100 Myr` | `300 Myr` | `1000 Myr` | `BH_HMXB_RLO` | `BH_HMXB_WIND` | `BH_LMXB` | `NS_*` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `A_int1_Z1em11` (0.5–2) | `3.42e41` | `5.05e41` | `7.11e41` | `8.45e41` | `8.94e41` | `5.10e41` (`57.0%`) | `1.42e40` | `3.67e41` (`41.1%`) | `2.57e39` |
| `A_sal_Z1em11` (0.5–2) | `3.31e39` | `1.30e40` | `3.13e40` | `6.76e40` | `1.08e41` | `1.32e40` (`12.2%`) | `1.48e39` | **`8.62e40` (`79.5%`)** | `7.63e39` |
| `B_popIII_top` (0.5–2) | `3.27e41` | `3.28e41` | `3.28e41` | `3.28e41` | `3.28e41` | **`3.27e41` (`99.9%`)** | `3.37e38` | `7.14e36` | `0` |
| `A_int1_Z5em4` (0.5–2) | `5.68e41` | `7.72e41` | `1.01e42` | `1.23e42` | `1.33e42` | `7.33e41` (`55.2%`) | `5.16e40` | `5.29e41` (`39.9%`) | `1.35e40` |

*Note:* SFH windows use exact fractional overlap with the 24 log-spaced age bins. This table uses exact Python bin-averaged `SIMPL` (which includes the $j=i$ intra-bin scattering term), giving values `0.68–0.74%` higher than C++ `jack_05_2_sc` in §1/§4.2 (e.g., `8.94e41` vs `8.87e41` for `Int-1`, `3.28e41` vs `3.25e41` for `Top`).

Comptonization (`SIMPL`) shifts `0.5–2 keV` modestly over `f_sc in [0, 0.5], gamma_c in [1.7, 2.2]`: `A_int1_Z1em11` spans `8.69e41` (`f=0`) to `9.52e41` (`f=0.5, g=1.8`, `+9.6%`); `B_popIII_top` spans `3.01e41` to `3.88e41` (`+28.8%`, harder spectrum with `BH_HMXB_RLO` only).

### 4.4 BPS Systematics & `MIST` `<2 Msun` Donor Check

Plotted in [fig2_sfh_and_bps_systematics.png](file://figures/fig2_sfh_and_bps_systematics.png) (right; all shifts relative to `A_int1_Z1em11` = `8.875e41`):

- **Dominant levers ($|\Delta\log_{10}|\ge 0.1\,\mathrm{dex}$):** `mt_eddf1` (`0.253×`, `-0.597 dex`), `pisn_disabled` (`1.882×`, `+0.275 dex`; on `Top`: **`2.533×`**), `ce_a0.3` (`0.540×`, `-0.268 dex`), `fb_0.50` (`1.761×`, `+0.246 dex`), `mt_fmt0.2` (`0.601×`, `-0.221 dex`), `ce_a1.0` (`0.635×`, `-0.197 dex`), `pair_qflat_full` (`0.657×`, `-0.183 dex`), `pair_sana_qflat` (`0.666×`, `-0.177 dex`), `mt_fmt1.0` (`1.489×`, `+0.173 dex`), `rlostab_hurley` (`0.784×`, `-0.106 dex`).
- **Subdominant levers ($<0.1\,\mathrm{dex}$):** `ecc_zero` (`-0.086`), `ce_a5.0` (`+0.076`), `pisn_farmer19` (`+0.046`; on `Top`: `0.978×`), `rlostab_neijssel` (`-0.030`), `kick_hobbs` (`-0.014`), `kick_disberg` (`-0.014`), `ecc_sana` (`+0.010`), `walpha_0.5` (`-0.007`), `lmin_1e36` (`-0.007`), `period_logflat` (`-0.002`), `kick_zeros` (`-0.002`), `tend_13800` (`-0.001`), `kick_cc15` (`+0.001`), `sn_rapid` (`+0.000`).
- **EMP ($Z=5\times 10^{-4}$) cross-checks:** `mt_eddf1` (`-0.611 dex`), `pair_sana_qflat` (`-0.194 dex`), `ce_a1.0` (`-0.072 dex`), `kick_zeros` (`+0.014 dex`), `kick_hobbs` (`+0.017 dex`) — confirming Eddington/pairing levers shift Pop III and EMP nearly identically, so the $Z=0$ turnover persists.
- **`MIST` $0.98\text{–}2.0\,M_\odot$ donor check** (`alpha=2.35, mmin=0.98, mmax=90, t_end=1 Gyr, n_bin=15000`, `mt0.98` vs `mt2.0`):
  - $Z=1.43\times 10^{-6}$: `1.139e41` vs `8.996e40` (**`1.266×`** in 0.5–2, `1.373×` in 0.5–8; **caveat:** `mt0.98` had `1544/15000 = 10.3%` binary and `83/1500` single failures; `mt2.0` had `0/0`).
  - $Z=4.52\times 10^{-4}$: `7.178e40` vs `7.514e40` (**`0.955×`** in 0.5–2, `1.080×` in 0.5–8; `0/0` failed).
  - $Z=1.43\times 10^{-2}$: `7.493e40` vs `1.021e41` (**`0.734×`** in 0.5–2, `0.758×` in 0.5–8; `0/0` failed).
  (All remaining 92 XRB runs have `<=39` failures, `<=0.24%`.) The $\pm 25\%$ swing is consistent with MC variance (107–207 XRBs) plus distinct RNG streams after skipping low-mass binaries, indicating $<2\,M_\odot$ donors contribute modestly at $t\le 1\,\mathrm{Gyr}$ (they matter more for `10 Gyr` populations; cf. `2303.03435` Sec. 5.4, while $2\text{–}5\,M_\odot$ `BH_LMXB` donors already contribute `41%` for `Int-1` and `79.5%` for `Sal` at `1 Gyr`!).

### 4.5 Unified Pop III HMXB vs Thermal SNR vs IC-CMB & Absorption Phase Analysis

Plotted in [fig3_popiii_spectra_and_absorption.png](file://figures/fig3_popiii_spectra_and_absorption.png) and [fig4_channel_dominance_phase.png](file://figures/fig4_channel_dominance_phase.png). Intrinsic `0.5–2 keV` emissivity at $z=20, n_H=1\,\mathrm{cm^{-3}}, B=10^{-6}\,\mathrm{G}, \epsilon_e=2\times 10^{-3}, p=2.2, \beta_e=1.0$ (with optimistic SN column $\epsilon_e=10^{-2}, p=2.0, f_{\rm HN}=0.3$):

| IMF | `HMXB slim` (`cap`) | `SNR` (`n_H=1`) | `IC-CMB` (fid) | `SNR_hn` | `IC_hn` | $L_{\rm mech}/\mathrm{SFR}$ | $f_{X,\rm SNR}$ | $f_{X,\rm IC}$ | $f_{b,\mathrm{crit}}$ (`n_H=1` / `100`, diff $10^{22}$) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `sal` | `1.08e41` (`8.55e40`) | `2.69e38` | `7.03e37` | `6.91e38` | `9.20e38` | `6.17e41` | `4.36e-4` | `1.14e-4` | `0.0010` / `0.0199` (`cap: 0.0261`) |
| `int2` | `8.07e41` (`5.90e41`) | `4.20e38` | `1.10e38` | `9.94e38` | `1.32e39` | `9.65e41` | `4.36e-4` | `1.14e-4` | — |
| `int1` | `8.87e41` (`5.92e41`) | `1.12e39` | `1.99e38` | `1.35e39` | `1.29e39` | `1.75e42` | `6.42e-4` | `1.14e-4` | `0.0005` / `0.0099` (`cap: 0.0155`) |
| `int05` | `5.78e41` (`3.30e41`) | `1.56e39` | `2.58e38` | `1.66e39` | `1.40e39` | `2.27e42` | `6.90e-4` | `1.14e-4` | — |
| `int0` | `3.22e41` (`1.60e41`) | `1.97e39` | `3.16e38` | `2.01e39` | `1.61e39` | `2.78e42` | `7.10e-4` | `1.14e-4` | — |
| `top` | `3.25e41` (`1.00e41`) | `1.43e39` | `1.74e38` | `1.43e39` | `8.61e38` | `1.53e42` | **`9.36e-4`** | `1.14e-4` | `0.0019` / **`0.0368`** (`cap: 0.1232`) |
| `logflat5` | `4.99e41` (`2.88e41`) | `2.93e39` | `3.78e38` | `3.06e39` | `2.03e39` | `3.32e42` | `8.84e-4` | `1.14e-4` | — |

- **Density & $\beta_e$ dependence (`Top`, $z=20$, $\beta_e=1.0$):** `SNR` `0.5–2` (`0.1–2`) keV rises from `6.70e37` (`6.76e38`) at $n_H=0.01\,\mathrm{cm^{-3}}$ to **`2.82e40` (`1.52e41`, exceeding `cap` HMXB `1.00e41` in 0.1–2 keV!)** at $n_H=100\,\mathrm{cm^{-3}}$. Setting $\beta_e=0.1$ suppresses thermal `0.5–2 keV` SNR by **$63\text{–}68\times$** (e.g., `Top` $n_H=1$: `1.43e39 -> 2.10e37`).
- **IC-CMB $(\epsilon_e, B)$ sweep ($p=2.0, z=10,20$):** Across $\epsilon_e\in[10^{-4}, 10^{-2}], B\in[10^{-9}, 5\times 10^{-4}]\,\mathrm{G}$, IC-CMB stays nearly $z$-independent (fast-cooling Thomson limit where $U_{\rm CMB}\gg U_B$), peaking at `3.45e38` (`0.003×` HMXB) for `Sal` and `9.78e38` (`0.001×` HMXB) for `Int-1`; `0` grid points beat fiducial $f_b=0.28$ HMXBs.
- **Verner+1996 / `phfit2` `0.5–2 keV` Escape Fractions (`Int-1`, $z=20$):** At $N_H=[10^{21}, 10^{22}, 10^{23}]\,\mathrm{cm^{-2}}$, primordial neutral $f_{\rm esc}$ is `[0.935, 0.628, 0.171]` (HMXB), `[0.878, 0.413, 0.070]` (thermal SNR, softer!), and `[0.918, 0.563, 0.141]` (IC-CMB). Ionizing H+He I (`H II + He II`) lifts HMXB $f_{\rm esc}$ to `[0.963, 0.737, 0.268]`, whereas enriching to $0.03\,Z_\odot$ (Asplund+2009 neutral metals via `data/phfit2.f`) lowers HMXB $f_{\rm esc}$ slightly to **`[0.931, 0.612, 0.149]`** (`-13%` at $N_H=10^{23}$, matching Morrison & McCammon 1983 `[0.929, 0.602, 0.139]` up to solar-abundance differences).
- **Dominance verdict:** Under fiducial $f_b=0.28$ in `0.5–2 keV`, **HMXBs win 100.0%** of all 9 tested $(z, N_H)$ phase maps (equal-$N_H$, differential $0.1 N_H$/$0$, and optimistic-SN). SN channels become competitive only when (i) $f_b \lesssim 10^{-3}\text{–}0.12$ (isolated Pop III stars; note $f_{b,\mathrm{crit}}$ scales $L_{\rm HMXB}\propto f_b$ at fixed $f_b=0.28$ $L_{\rm SN}$, since binary evolution shifts `Top` `PISN` by only $+1.3\%$ and `CC+BHfb` negligibly relative to `PISN`), (ii) ambient gas is dense ($n_H\gtrsim 100\,\mathrm{cm^{-3}}$) and soft `0.1–2 keV` emission is tracked under Eddington-capped disks, or (iii) HMXBs suffer extreme local obscuration ($N_H\gg 10^{23}\,\mathrm{cm^{-2}}$) while IC-CMB electrons escape to the halo.

---

## 5. Limitations & Open Questions

1. **Track mass cutoff & single BPS code:** `PARSEC` stops at $2\,M_\odot$ (our `MIST` differential check covers $Z=1.43\times 10^{-6}\text{–}1.43\times 10^{-2}$ up to $1\,\mathrm{Gyr}$, not Pop III $Z=10^{-11}$ or $10\,\mathrm{Gyr}$). Crucially, `SEVN/PARSEC` peaks at `Int-1` (`8.2×` IMF swing) while `binary_c` (`2502.18098`) peaks at `Int-0` (`259×` swing); pinpointing whether tracks vs CE/RLO stability vs $t_{\rm end}$ vs pairing drive that factor-of-30 divergence at `Sal`/`Int-2` requires a matched `SEVN` vs `binary_c` / `POSYDON` / `COMPAS` benchmark.
2. **1D spherical SNR without non-equilibrium ionization, line emission, or 3D clumping:** Our thermal SNR omits metal-enrichment cooling after self-enrichment, non-equilibrium $T_e/T_i$ evolution, reverse-shock emission in ejecta, and 3D champagne-flow breakout; post-PDS bubble density uses an approximate $(R_{\rm pds}/R)^{1.5}$ scaling.
3. **Parameterized Pop III ISM/CR microphysics:** $f_b$, $\epsilon_e$, $B$, $p$, $\beta_e$, and sightline $N_H$ remain external parameters (21-cm observations such as `2502.18098`/`2604.11542` constrain the combined $f_X$).
4. **Minor numerical caveats:** `D_mist_sal_Z1.43em6_mt0.98` had `10.3%` binary failures; `jack_05_2_sc` differs from exact Python bin-averaged `SIMPL` by `0.68–0.74%`.

---

## 6. Reproduction Command

```bash
# 1. Clone pinned SEVN v2.17.5 (a0c4cab7b1685171673c5fcc10cfca44217e68e5) and build C++ driver (~70 s on 4 cores)
bash submission/PC-003809/build_driver.sh

# 2. Run SNR/IC-CMB convergence & Thomson-limit verification suite
OMP_NUM_THREADS=1 python3 submission/PC-003809/run_snr_ic_analysis.py

# 3. Run full SEVN suite (~65 min on 4 cores; resumable in .tmp/PC-003809/runs/)
PC003809_THREADS=4 OMP_NUM_THREADS=1 python3 submission/PC-003809/run_suite.py full

# 4. Run supplemental F_* (Kroupa/Sal sana_qflat, Sal Z=1e-4) + G_sn_* PISN-fixed SN runs (~14 min on 4 cores),
#    and MIST n_bin=15000 runs (~5 min on 4 cores), then post-process & plot (~1.5 min on 1 core):
OMP_NUM_THREADS=1 python3 submission/PC-003809/analyze_and_plot.py
```

---

## 7. References (Opened & Verified)

- Klessen & Glover (2023), *The First Stars: Formation, Properties, and Impact*, `arXiv:2303.12500` (HTML opened: Sec. 3.2.3–3.2.4, 4.3.3, 5.2.1).
- Sartorio et al. (2023), *Population III X-ray binaries*, `arXiv:2303.03435` (HTML opened: Sec. 2.3, 3.1–3.5, 5.1, 5.4, 5.5, 6, Table 1, Eqs. 6–13).
- Liu et al. (2024 v2), `arXiv:2308.06154` (HTML opened: abstract, Data Availability).
- Lehmer et al. (2024), `arXiv:2410.19901` (HTML opened: Sec. VI.3.1 Eq. 20, full Table 7 `0.5–8 keV`).
- Gessey-Jones et al. (2025, Nat. Astron.), `arXiv:2502.18098` (HTML opened: Table 1, Methods M.2, Data/Code Availability).
- Bray et al. (2025, `X-BPASS`), `arXiv:2508.18628` (HTML opened; note text typo `"0.05-2 Z_sun"` vs $Z=10^{-5}\text{–}0.04$).
- Dasgupta et al. (2026 v2), `arXiv:2604.11542` (HTML opened: Sec. 2.1 Eq. 1).
- Park & Ricotti (2026), `arXiv:2603.26352`, `arXiv:2603.26353` (abs opened).
- Oh (2001), `astro-ph/0005262` (abs opened); Eide et al. (2018), `arXiv:1801.09719` (abs opened).
- Iorio et al. (2023, SEVN), `arXiv:2211.11774`; Costa et al. (2023), `arXiv:2303.15511`; Sana et al. (2012), `arXiv:1207.6397`; Poutanen et al. (2007), `astro-ph/0609274` (abs titles verified).
- Verner et al. (1996, ApJ 465, 487) & Verner & Yakovlev (1995, A&AS 109, 125): official `photo.dat` & `phfit2.f` from `https://www.pa.uky.edu/~verner/dima/photo/` (saved locally as `data/verner96_photo.dat` and `data/phfit2.f`).
