# Origin of Slowly Rising Dwarf-Galaxy Rotation Curves with Large Central Baryonic Contributions (`PC-006478`)

## 1. Executive Summary & Exact Claim

We address the open question posed in `PC-006478`: *Does the SPARC high-$\eta_{\rm bar}$, low-$\eta_{\rm rot}$ dwarf-galaxy population persist when H I kinematics and baryonic mass distributions are modeled with correlated observational uncertainties, finite disk thickness, pressure support (asymmetric drift), and non-circular motions? And if outliers remain, what physical conditions reproduce their inner rotation curves and baryonic masses together?*

### Scope
Our analysis covers the complete **SPARC** rotation-curve catalog (Lelli, McGaugh & Schombert 2016, `arXiv:1606.09251`, 175 galaxies), applying the exact Santos-Santos et al. (2020, `arXiv:1911.09116`, hereafter SS20) kinematic selection ($i > 30^\circ$, $r_{\rm last} \ge 2 r_{\rm fid}$, yielding **146** galaxies), focusing on all **94 dwarf/low-mass systems** with $V_{\rm max} < 150\text{ km s}^{-1}$ (54 `Q=1`, 34 `Q=2`, 6 `Q=3`) and the full cohort of **19 slowly-rising, low-$\eta_{\rm DM}$ outliers** ($\eta_{\rm DM} \equiv \eta_{\rm rot}\sqrt{1 - \eta_{\rm bar}} < 0.38$, $\eta_{\rm rot} < 0.65$; 5 `Q=1`, 12 `Q=2`, 2 `Q=3`), including the 15 galaxies in the rectangular bottom-right box ($\eta_{\rm rot} < 0.55$, $\eta_{\rm bar} > 0.40$) and the 8 galaxies in the extreme Regime II tail ($\eta_{\rm rot} < 0.45$, $\eta_{\rm bar} > 0.40$). All benchmark values match SS20 Table A1 to $\le 0.0049\text{ km s}^{-1}$.

### Main Quantitative Results
1. **Exact Kinematic Error-Coupling Law and $\Lambda$CDM Hyperbolic Boundary:**
   At $r_{\rm fid} = 2(V_{\rm max}/70\text{ km s}^{-1})\text{ kpc}$, the dimensionless dark-matter circular speed obeys the exact identity
   $$\eta_{\rm DM} \equiv \frac{V_{\rm DM}(r_{\rm fid})}{V_{\rm max}} = \eta_{\rm rot}\sqrt{1 - \eta_{\rm bar}} \quad \Longleftrightarrow \quad \eta_{\rm rot} = \frac{\eta_{\rm DM}}{\sqrt{1 - \eta_{\rm bar}}}.$$
   The lower-right exclusion boundary of feedback-cored $\Lambda$CDM simulations (NIHAO in SS20 Fig. 7 and Mancera Piña et al. 2026 `arXiv:2609.25220` Fig. 5; Marvelous Massive Dwarfs in Cruz et al. 2025 `arXiv:2510.11800` Fig. 5) is quantitatively captured by constant-$\eta_{\rm DM}$ hyperbolae: $\eta_{\rm DM} \approx 0.673$ (median NFW; $-2\sigma$: $0.531$), $\eta_{\rm DM} \approx 0.35\text{--}0.38$ (NIHAO empirical envelope and $-2\sigma$ Read et al. 2016 `coreNFW` at $r_c = 1.75 R_{\rm eff}, n=1$), and $\eta_{\rm DM} \approx 0.42$ (Cruz et al. 2025). Any fractional underestimate of the inner circular speed $V_{\rm obs}(r_{\rm fid}) = (1-\epsilon) V_{\rm circ}(r_{\rm fid})$ at fixed $(V_{\rm max}, V_{\rm bar}(r_{\rm fid}))$ moves a galaxy strictly along the invariant curve
   $$\eta_{\rm bar}\,\eta_{\rm rot}^2 = \frac{V_{\rm bar}^2(r_{\rm fid})}{V_{\rm max}^2} = \mathrm{const}, \qquad \frac{\Delta(\eta_{\rm DM}^2)}{\eta_{\rm DM,true}^2} = -\frac{\epsilon(2-\epsilon)}{1 - \eta_{\rm bar,true}},$$
   amplifying velocity underestimates by $(1-\eta_{\rm bar,true})^{-1}$ in baryon-rich inner regions and driving galaxies directly into the bottom-right corner (and $\eta_{\rm bar} > 1$ once $\epsilon > 1 - \sqrt{\eta_{\rm bar,true}}$).

2. **Individual Persistence Test (5-Stage Correlated Monte Carlo Backward Propagation across all 94 Dwarfs):**
   - **Zero (`0/54`) high-quality (`Q=1`) SPARC dwarfs remain $>2\sigma$ below $\eta_{\rm DM} = 0.38$** already under standard correlated SPARC measurement uncertainties (`M1_obs`: $D, i, \Upsilon_d, V_{\rm obs}$ with exact self-consistent re-evaluation of $V_{\rm max}, r_{\rm fid}$). Only **1/54** `Q=1` galaxy (`D631-7`) remains $>1\sigma$ below $0.38$ under `M1_obs`, dropping to **`0/54` even at $>1\sigma$** once any one of (i) exact 3D thick/flared H I disk gravitational softening (`M2_thickHI`), (ii) blue-dwarf stellar population synthesis $\Upsilon_d = 0.35$ (`M1b_blueSPS`), or (iii) asymmetric drift (`M3_thick_AD`) is included.
   - Across all **88 `Q<=2`** SPARC dwarfs, only **2/88** (`CamB` and `IC2574`, both `Q=2`) remain $>2\sigma$ below $\eta_{\rm DM} = 0.38$ under `M1–M3` (insensitive to $\sigma_{\rm HI} \in [0, 12]\text{ km s}^{-1}$, $\exp$ vs $\mathrm{sech}^2$ vertical gas profile, and radially correlated rotation-curve errors $\ell_R \in [0, 5]\text{ kpc}$). Both have documented kinematic pathologies: `CamB` has $V_{\rm fid} = 6.85\text{ km s}^{-1} < \sigma_{\rm HI}$ and unphysical nominal $\eta_{\rm bar} = 2.17 > 1$; `IC2574` uses a 1994 2D velocity field in SPARC and moves into the NIHAO region under 3D Barolo + flared-H I modeling (Mancera Piña et al. 2025/2026). Adding $A_{\rm nc} = 5\text{ km s}^{-1}$ bisymmetric $m=2$ non-circular streaming (`M4_nc5`) reduces surviving `Q<=2` $>2\sigma$ outliers to **`0/88`** (and `0/88` at $>1\sigma$ for $A_{\rm nc} = 10\text{ km s}^{-1}$). At the stricter boundary $\eta_{\rm DM} = 0.42$, `0/54` `Q=1` dwarfs survive $>2\sigma$ under `M1b`, `M1c`, `M2`, `M3`, or `M4`.

3. **Population-Level Attribution Test (Forward Mock-Observation Catalogs, $N_{\rm rep} = 500 \times 94$ Dwarfs, Per-Scenario $M_{200}$ Calibration & SS20 Re-Cut Sensitivity):**
   Forward-generating 500 synthetic 94-dwarf SPARC catalogs with exact per-galaxy radial grids, per-scenario $M_{200}$ calibration, and SPARC error budgets yields a decisive physical separation:
   - **Purely cuspy collisionless NFW halos are strongly disfavored under standard or moderate systematics**: `NFW_sym_only` produces $3.2 \pm 1.6$ outliers vs observed $19$ ($p < 0.001$; Regime II $0.8$ vs $8$, $p < 0.001$); `NFW_thAD_nc10` (thick H I + omitted AD + $10\text{ km s}^{-1}$ $m=2$ streaming) produces only $7.6 \pm 2.4$ ($p < 0.001$; Regime II $2.6$ vs $8$, $p = 0.002$); `NFW_thAD_dis10_nc7` (thick H I + AD + universal $-10\%$ disequilibrium + $7\text{ km s}^{-1}$ $m=2$) still yields only $10.8 \pm 3.0$ ($p = 0.008$; Box $7.2$ vs $15$; Regime II $3.0$ vs $8$, $p = 0.004$); and universal $15\text{ km s}^{-1}$ $m=2$ streaming (`NFW_thAD_nc15`) yields $11.6 \pm 3.1$ ($p = 0.018$; Box $8.9$ vs $15$). Only extreme universal $-15\%$ inner disequilibrium *plus* $10\text{ km s}^{-1}$ $m=2$ streaming on every dwarf (`NFW_thAD_dis15_nc10`) allows cuspy NFW to approach the total count ($17.4 \pm 3.6$, $p = 0.396$), while still falling short on both Box ($12.3$ vs $15$) and Regime II ($5.7$ vs $8$, $p = 0.198$).
   - **Feedback-cored $\Lambda$CDM halos placed around SPARC's actual observed baryonic disks** (mixed `coreNFW` with $n \sim U[0, 1], r_c = 1.75 R_{\rm eff}$ or `DC14`) combined with modest systematics quantitatively reproduce every population diagnostic simultaneously (and remain invariant under re-applying the SS20 cut $i>30^\circ, r_{\rm last}\ge 2 r_{\rm fid}, V_{\rm max}<150$): `coreNFW_mix_thAD_nc10` predicts **$19.7 \pm 4.0$** total outliers (obs $19$, $p = 0.632$; SS20 re-cut $19.5 \pm 4.0$), Box **$15.0$** (obs $15$), and Regime II **$9.0$** (obs $8$, $p = 0.708$); `coreNFW_mix_thAD_blue` ($\Upsilon_{d,\rm true}=0.35$ with only $5\text{ km s}^{-1}$ $m=2$ streaming) predicts **$21.0 \pm 3.6$** total (obs $19$, $p = 0.748$; SS20 re-cut $20.7 \pm 3.6$), Box **$14.8$** (obs $15$), and Regime II **$7.7$** (obs $8$, $p = 0.506$). Directly computed noiseless median-$c_{200}$ baselines show `DC14` + SPARC baryons alone already reaches $\eta_{\rm rot} = 0.473$ at $\eta_{\rm bar} > 0.40$ (13 total, 6 Box, 0 Regime II) and noiseless `coreNFW` ($n=1, 1.75 R_{\rm eff}$) yields 22 total, 14 Box, and 5 Regime II—demonstrating that **part of the apparent SPARC–simulation gap in Regime I ($0.45 \le \eta_{\rm rot} < 0.60$) stems from simulated dwarfs (e.g., NIHAO) having overly diffuse baryonic disks relative to SPARC**, whereas **Regime II ($\eta_{\rm rot} < 0.45, \eta_{\rm bar} > 0.40$; 0 galaxies in noiseless `DC14`) requires observational/kinematic systematics acting on feedback-cored halos**.

4. **Physical Conditions from Cosmological Full-Rotation-Curve Bayesian MCMC (`DM14` $c_{200}$ + `Moster+13` SHMR, Exact Fixed-Data $V_{\rm los}$ Likelihood):**
   Fitting all 19 outlier rotation curves jointly with deterministically seeded vectorized `emcee` (DE+Stretch moves, 6,000 production steps for `coreNFW` and 3,000 for `DC14`), Dutton & Macciò (2014) $c_{200}$ ($\sigma_{\log c} = 0.11\text{ dex}$), Moster et al. (2013) SHMR ($\sigma_{\rm SHMR} = 0.25\text{ dex}$), and SPARC nuisance priors $(D, i, \Upsilon_d)$ shows:
   - **Equilibrium feedback-cored `coreNFW` (free $r_c, n$, $\mathrm{dof} = \max(1, N_{\rm pts}-3)$)** achieves $\chi^2_{\rm red} \le 1.40$ for **15/19** outliers (**5/5 `Q=1`**), with $|\Delta\log c| \le 1.1\sigma$ for **17/19** galaxies and exact gravitational supernova core-formation coupling efficiency $\epsilon_{\rm SN}(<R_{\rm eff}) \le 6\%$ for **13/19** galaxies (`UGC07577` sits at $6.03\%$, and $\le 13.7\%$ for all 19; half those values relative to total stellar mass $M_*$). **Fixed-shape `DC14` ($\mathrm{dof} = \max(1, N_{\rm pts}-2)$)** independently achieves $\chi^2_{\rm red} \le 1.40$ for **13/19** (**4/5 `Q=1`**, with `D631-7` at $1.43$ and `F563-V1` at $1.47$, i.e. 14/19 at $\le 1.45$) and $|\Delta\log c| \le 1.1\sigma$ for **13/19** galaxies. (Four outliers have small radial grids $N_{\rm pts} \le 6$: `UGC00634` [4], `UGC00891` [5], `D564-8` [6], `F563-V1` [6].)
   - **Forensic resolution of the tightest `Q=1` case (`D631-7`):** On nominal SPARC data, `D631-7` (TRGB $D = 7.72 \pm 0.18\text{ Mpc}$, $i = 59 \pm 3^\circ$, $N_{\rm pts}=16$) requires an unusually large core $r_c / R_{\rm eff} = 5.15$ ($\epsilon_{\rm SN}(<R_{\rm eff}) = 9.53\%$, $4.76\%$ of total $M_*$, $\chi^2_{\rm red} = 1.13$) because SPARC had **no measured H I surface-density profile** for `D631-7` (Lelli et al. 2016 §3.3 assumed a compact razor-thin exponential proxy $R_g = 2 R_d = 1.40\text{ kpc}$ yielding $V_{\rm bar} > V_{\rm obs}$ at $R=0.45\text{ kpc}$), and its WSRT H I kinematics (Trachternach et al. 2009 `arXiv:0907.5533` Table 1) had a $57.7'' \times 12.0''$ ($2.16\text{ kpc} > r_{\rm fid} = 1.67\text{ kpc}$) beam modeled in 2D without asymmetric drift. Under `M3_full_blue_HIproxy` ($\Upsilon_d=0.35$, $R_g/R_d \sim U[2.0, 3.5]$, $q \sim U[0.15, 0.40]$, AD), $P(\eta_{\rm DM} \ge 0.38)$ rises from $0.11$ (`M1_obs`) to **$0.80$**. In the fixed-parameter full-RC audit (thick $q=0.25$, extended $R_g = 3.5 R_d$, model-side AD $\sigma_{\rm HI}=8\text{ km s}^{-1}$), `D631-7`'s `coreNFW` $\chi^2_{\rm red}$ drops $>4\times$ ($1.13 \to 0.26$), $r_c/R_{\rm eff}$ decreases to $4.47$, $\epsilon_{\rm SN}(<R_{\rm eff})$ falls to **$5.82\%$** ($2.91\%$ of total $M_*$), and $P(\eta_{\rm DM} \ge 0.38)$ rises to **$0.77$** at $\Upsilon_d=0.50$ and **$0.89$** at $\Upsilon_d=0.35$.
   - **Standard Read et al. (2016) $r_c = 1.75 R_{\rm eff}$ `coreNFW` + inner kinematic bias $\Delta V_{\rm nc}$:** Fits the 17 `Q<=2` outliers with $\Delta V_{\rm nc}(r_{\rm fid}) \in [-1.9, +14.9]\text{ km s}^{-1}$ (**median $+5.2\text{ km s}^{-1}$** raw) and **$\Delta V_{\rm nc}(r_{\rm fid}) \in [-1.3, +14.9]\text{ km s}^{-1}$ (median $+4.2\text{ km s}^{-1}$)** after thick H I ($q=0.25$) + model-side AD ($8\text{ km s}^{-1}$), with `D631-7` requiring $+13.3\text{ to }+15.0\text{ km s}^{-1}$ ($\chi^2_{\rm red} = 0.19\text{--}0.32$), matching non-circular/disequilibrium amplitudes in cosmological hydrodynamical dwarfs (Roper et al. 2023 `arXiv:2203.16652`; Sands et al. 2024 `arXiv:2404.16247`; Dado et al. 2026 `arXiv:2512.11033`).

---

## 2. Theoretical Framework & Physical Models

### 2.1 Exact Algebra of the $(\eta_{\rm bar}, \eta_{\rm rot})$ Plane
Following SS20 (`arXiv:1911.09116`), let $V_{\rm max} = \max_k V_{\rm obs}(R_k)$, $r_{\rm fid} = 2(V_{\rm max}/70\text{ km s}^{-1})\text{ kpc}$, $V_{\rm fid} = V_{\rm obs}(r_{\rm fid})$, and $V_{\rm b,fid} = V_{\rm bar}(r_{\rm fid})$ where $V_{\rm bar}^2 = |V_{\rm gas}|V_{\rm gas} + \Upsilon_d |V_{\rm disk}|V_{\rm disk} + \Upsilon_b |V_{\rm bul}|V_{\rm bul}$ ($\Upsilon_d = 0.5$, $\Upsilon_b = 0.7$ baseline). Then $\eta_{\rm rot} = V_{\rm fid}/V_{\rm max}$ and $\eta_{\rm bar} = \mathrm{sgn}(V_{\rm b,fid})(V_{\rm b,fid}/V_{\rm fid})^2$. Under spherical additivity $V_{\rm fid}^2 = V_{\rm b,fid}^2 + V_{\rm DM}^2(r_{\rm fid})$:
$$\eta_{\rm DM} \equiv \frac{V_{\rm DM}(r_{\rm fid})}{V_{\rm max}} = \eta_{\rm rot}\sqrt{\max(0, 1 - \eta_{\rm bar})}.$$
Now consider a fractional underestimate of the inner circular velocity $V_{\rm obs,fid} = (1-\epsilon) V_{\rm circ,fid}$ (due to $m=2$ elliptical streaming aligned with apocenter, omitted asymmetric drift, or beam smearing) at fixed outer $V_{\rm max}$ and baryonic $V_{\rm b,fid}$:
$$\eta_{\rm rot,obs} = (1-\epsilon)\eta_{\rm rot,true}, \qquad \eta_{\rm bar,obs} = \frac{\eta_{\rm bar,true}}{(1-\epsilon)^2} \quad \Longrightarrow \quad \eta_{\rm bar,obs}\,\eta_{\rm rot,obs}^2 = \eta_{\rm bar,true}\,\eta_{\rm rot,true}^2.$$
Consequently, the inferred dark-matter parameter drops as
$$\eta_{\rm DM,obs}^2 = \eta_{\rm DM,true}^2 - \epsilon(2-\epsilon)\,\eta_{\rm rot,true}^2 = \eta_{\rm DM,true}^2\left[1 - \frac{\epsilon(2-\epsilon)}{1 - \eta_{\rm bar,true}}\right].$$
For a galaxy with $\eta_{\rm bar,true} = 0.50$, a modest $15\%$ inner velocity underestimate ($\epsilon = 0.15$) reduces $\eta_{\rm DM}^2$ by $55.5\%$ ($\eta_{\rm DM}$ by $33\%$), whereas for a dark-matter-dominated dwarf ($\eta_{\rm bar,true} = 0.10$) the same $\epsilon = 0.15$ reduces $\eta_{\rm DM}^2$ by only $30.8\%$.

### 2.2 First-Principles $\Lambda$CDM Halo Profiles, Supernova Energetics, and 3D Thick-Disk Gravity
Implemented in [`halo_physics.py`](file://halo_physics.py) using Planck 2018 cosmology ($H_0 = 67.4\text{ km s}^{-1}\text{ Mpc}^{-1}$), Dutton & Macciò (2014) $c_{200}(M_{200})$ ($\sigma_{\log c} = 0.11\text{ dex}$), and Moster et al. (2013) $z=0$ SHMR:
- **NFW**, **coreNFW** ($M_{\rm cNFW}(r) = M_{\rm NFW}(r)\tanh^n(r/r_c)$, Read et al. 2016), and **DC14** (Di Cintio et al. 2014b exact $(\alpha,\beta,\gamma)(X)$ integrated via split-at-$t=1$ 48-point Gauss-Legendre quadrature using $t = y_1 w^2$ on $[0, \min(y, 1)]$ and $u = \ln t$ on $[1, y]$, achieving max relative error $5.83 \times 10^{-15}$ against `scipy.integrate.quad` across all $X \in [-4.1, -1.3]$ and $y \in [10^{-3}, 200]$).
- **Exact Supernova Core-Formation Energy (`Mancera Piña et al. 2026` Eqs. 8–12):**
  $$E_{\rm core} = \frac{1}{2}\left(\Delta W_{\rm DM} + \Delta W_{\rm bar-DM}\right), \qquad \Delta W_{\rm DM} = -\frac{1}{2}\int_0^{R_{200}} \frac{G(M_{\rm cNFW}^2 - M_{\rm NFW}^2)}{r^2}\,dr, \qquad \Delta W_{\rm bar-DM} = -\int_0^{R_{200}} \frac{G M_{\rm bar}(r)(M_{\rm cNFW} - M_{\rm NFW})}{r^2}\,dr,$$
  compared against $E_{\rm SN}(<R_{\rm eff}) = \frac{0.5\,M_*}{(1-R_f)\langle m_*\rangle}\xi(m_*>8\,M_\odot)\,e_{\rm SN} = 1.054 \times 10^{49}\text{ erg}\,(M_*/M_\odot)$ (Chabrier IMF: $R_f = 0.441$, $\langle m_*\rangle = 0.83\,M_\odot$, $\xi = 0.00978$, $e_{\rm SN} = 10^{51}\text{ erg}$).
- **Exact 3D Thick Exponential Gas Disk Softening:** SPARC computes $V_{\rm gas}$ assuming a thin disk (Lelli et al. 2016 §3.3). For an exponential radial disk $\Sigma(R) = \Sigma_0 e^{-R/R_g}$ with finite scale height $q = h_z / R_g$, the midplane circular velocity squared follows the exact Bessel-Hankel integral
  $$\frac{V_c^2(y; q)}{2\pi G\Sigma_0 R_g} = y \int_0^\infty \frac{u}{(1+u^2)^{3/2}} J_1(u y) F_z(u q)\,du,$$
  with $F_z(x) = (1+x)^{-1}$ for $\rho_z \propto e^{-|z|/h_z}$ and $F_z(x) = \int_0^1 \left(\frac{1-u}{1+u}\right)^x du$ for $\rho_z \propto \mathrm{sech}^2(z/2h_z)$. Integrated piecewise between consecutive zeros of $J_1$ with Euler series acceleration, this reproduces the exact analytic Freeman (1970) limit at $q=0$ to $<10^{-6}$ and yields softening factors $S_{\rm exp}(y=1, q=0.3) = 0.7204$ ($-28\%$ in $V_{\rm gas}^2$) and $S_{\rm sech^2}(y=1, q=0.3) = 0.6369$ ($-36\%$ in $V_{\rm gas}^2$).

#### Table 1: First-Principles $\Lambda$CDM $\eta_{\rm DM}$ Envelopes ($M_{200} \in [5\times 10^9, 5\times 10^{11}]\,M_\odot$)
| Halo Model | Median $c_{200}$ (min / med $\eta_{\rm DM}$) | $-1\sigma$ $c_{200}$ (min / med) | $-2\sigma$ $c_{200}$ (min / med) |
| :--- | :---: | :---: | :---: |
| Collisionless NFW | 0.605 / 0.673 | 0.536 / 0.600 | 0.474 / 0.531 |
| Read+16 `coreNFW` ($n=1, r_c=1.75 R_e, R_e=0.025 R_{200}$) | 0.418 / 0.474 | 0.362 / 0.413 | 0.314 / 0.358 |
| Peak `DC14` ($\log(M_*/M_{200})=-2.35$) | 0.331 / 0.412 | 0.260 / 0.324 | 0.204 / 0.255 |
| Energetic `coreNFW` ($n=1, \epsilon_{\rm SN}=1\%$ at $M_*/M_{200}=10^{-2}$) | 0.291 / 0.374 | 0.224 / 0.290 | 0.173 / 0.225 |
| Energetic `coreNFW` ($n=1, \epsilon_{\rm SN}=5\%$) | 0.190 / 0.222 | 0.159 / 0.176 | 0.133 / 0.147 |

We adopt $\eta_{\rm DM} = 0.38$ (matching both the empirical NIHAO lower-right contour in SS20 Fig. 7 / MP26 Fig. 5 and the median $\epsilon_{\rm SN}=1\%$ energetic `coreNFW` floor) as our fiducial threshold, with full sensitivity checks at $\eta_{\rm DM} = 0.35$ (`coreNFW` $-2\sigma$) and $\eta_{\rm DM} = 0.42$ (Cruz et al. 2025 Marvelous Massive Dwarfs).

---

## 3. SPARC Outlier Census & 5-Stage Correlated Uncertainty Ablation

Applying SS20's selection ($i > 30^\circ$, $r_{\rm last} \ge 2 r_{\rm fid}$) to all 175 SPARC galaxies yields 146 galaxies, of which **94 are dwarfs ($V_{\rm max} < 150\text{ km s}^{-1}$)**: 54 `Q=1`, 34 `Q=2`, 6 `Q=3`. Exactly **19** dwarfs lie in the slowly-rising, low-$\eta_{\rm DM}$ outlier cohort ($\eta_{\rm DM} < 0.38$, $\eta_{\rm rot} < 0.65$): **5 `Q=1`** (`UGC05750`, `UGC05005`, `UGC07125`, `DDO161`, `D631-7`), **12 `Q=2`**, and **2 `Q=3`** (`UGC02455`, `F563-V1`). Exactly **15** fall in the rectangular box ($\eta_{\rm rot} < 0.55, \eta_{\rm bar} > 0.40$: 5 `Q=1`, 8 `Q=2`, 2 `Q=3`), **8** in extreme Regime II ($\eta_{\rm rot} < 0.45, \eta_{\rm bar} > 0.40$: 2 `Q=1`, 5 `Q=2`, 1 `Q=3`), and **2** have formally unphysical $\eta_{\rm bar} > 1$ (`CamB`: $2.17$; `UGC02455`: $3.41$).

For every dwarf, we run $N_{\rm MC} = 20{,}000$ correlated forward draws self-consistently recomputing $V_{\rm max}, r_{\rm fid}, V_{\rm fid}, V_{\rm b,fid}, \eta_{\rm rot}, \eta_{\rm bar}, \eta_{\rm DM}$ on each realization under:
- `M1_obs`: SPARC errors $D \sim \mathcal{N}(D_0, e_D^2)$ ($R \propto D, V_{\rm bar} \propto \sqrt{D}$), $i \sim \mathcal{N}(i_0, e_i^2)$ ($V_{\rm obs} \propto \sin i_0/\sin i$), $\Upsilon_d \sim \mathrm{LogN}(\ln 0.5, 0.11\text{ dex})$, $V_{\rm obs} \sim \mathcal{N}(V_0, e_V^2)$.
- `M1b_blueSPS`: Blue-dwarf stellar population prior $\Upsilon_d \sim \mathrm{LogN}(\ln 0.35, 0.15\text{ dex})$.
- `M1c_corr2kpc`: Radially correlated rotation-curve errors ($\ell_R = 2\text{ kpc}$ exponential GP kernel, motivated by Chase et al. 2026 `arXiv:2511.23106`).
- `M2_thickHI`: `M1_obs` + 3D thick H I softening $q = h_z/R_g \sim U[0.15, 0.40]$.
- `M3_thick_AD`: `M2_thickHI` + asymmetric drift $V_{\rm circ}^2 = V_{\rm rot}^2 + \sigma_{\rm HI}^2(R/R_g)$ ($\sigma_{\rm HI} \sim \mathcal{N}(8, 2^2)\text{ km s}^{-1}$) applied **only** to galaxies whose original SPARC reference did not apply AD (16/19 outliers; galaxies from `Bm03`, `BC04`, `Co00` receive only zero-mean $\pm 2.5\text{ km s}^{-1}$ residual dispersion uncertainty).
- `M3_full_blue_HIproxy`: `M3_thick_AD` + blue SPS ($\Upsilon_d=0.35$) + relaxing SPARC's unmeasured $R_g = 2 R_d$ exponential H I proxy to $R_g/R_d \sim U[2.0, 3.5]$ for `D631-7` and `D564-8` (Lelli et al. 2016 §3.3).
- `M4_nc5`, `M4_nc10`, `M4_nc15`: `M3_thick_AD` + symmetric bisymmetric $m=2$ streaming $\delta V_{\rm nc} = -A_{\rm nc}\cos(2\phi_b)\exp[-R^2/(8 r_{\rm fid}^2)]$ ($\phi_b \sim U[0,\pi]$).

#### Table 2: Backward Correlated Uncertainty Ablation across All 94 SPARC Dwarfs ($N_{\rm MC} = 20{,}000$)
| Model | Med $\eta_{\rm DM}<0.38$ (All / Q1) | $>1\sigma$ below $0.38$ (Q≤2 / Q1) | $>2\sigma$ below $0.38$ (Q≤2 / Q1) | $>2\sigma$ below $0.35 / 0.42$ (Q1) | Surviving Q≤2 ($>2\sigma$ below $0.38$) |
| :--- | :---: | :---: | :---: | :---: | :--- |
| `M0` Baseline SPARC | 19 / 5 | — | — | — | 17 Q≤2 (5 Q1) point estimates |
| `M1_obs` (SPARC $D,i,\Upsilon_d,V$) | 18 / 5 | 6 / 1 | **2 / 0** | 0 / 1 | `CamB`, `IC2574` (`Q=2`) |
| `M1b_blueSPS` ($\Upsilon_d=0.35$) | 16 / 5 | 3 / 0 | **2 / 0** | 0 / 0 | `CamB`, `IC2574` (`Q=2`) |
| `M1c_corr2kpc` (GP $\ell_R=2\text{ kpc}$) | 18 / 5 | 6 / 1 | **2 / 0** | 0 / 0 | `CamB`, `IC2574` (`Q=2`) |
| `M2_thickHI` ($q\in[0.15,0.40]$) | 17 / 5 | 4 / 0 | **2 / 0** | 0 / 0 | `CamB`, `IC2574` (`Q=2`) |
| `M3_thick_AD` (+ AD on Tier-A) | 14 / 5 | 4 / 0 | **2 / 0** | 0 / 0 | `CamB`, `IC2574` (`Q=2`) |
| `M3_full_blue_HIproxy` | 11 / 4 | 2 / 0 | **2 / 0** | 0 / 0 | `CamB`, `IC2574` (`Q=2`) |
| `M4_nc5` (+ $5\text{ km s}^{-1}$ $m=2$) | 14 / 5 | 3 / 0 | **0 / 0** | 0 / 0 | *(none)* |
| `M4_nc10` (+ $10\text{ km s}^{-1}$ $m=2$) | 13 / 5 | **0 / 0** | **0 / 0** | 0 / 0 | *(none)* |

![SPARC dwarfs in the (eta_bar, eta_rot) plane and M0-to-M3 shifts](figures/fig1_eta_plane_envelopes.png)

---

## 4. Population-Level Forward Mock-Observation Experiment

Individual $>2\sigma$ consistency does not by itself rule out a collective excess if symmetric errors alone cannot scatter 19/94 dwarfs into $\eta_{\rm DM} < 0.38$. We therefore forward-simulate **$N_{\rm rep} = 500$ synthetic 94-dwarf SPARC catalogs** per physical hypothesis, calibrating each galaxy's true $M_{200}$ to its observed $V_{\rm max}$ using each scenario's exact mean core strength $\bar{n}$, gas disk thickness, and true $\Upsilon_d$ on its exact SPARC radial grid, sampling $c_{200}$ from Dutton & Macciò (2014) ($\sigma_{\log c} = 0.11\text{ dex}$), forward-injecting SPARC's exact $(e_D, e_i, e_V, \Upsilon_d)$ noise plus physical systematics (observer assumes razor-thin gas and $\Upsilon_d=0.5$, omits AD on Tier-A dwarfs, plus isotropic $m=2$ streaming or negative disequilibrium), and applying the exact SS20 pipeline. We also track a **SS20 selection re-cut sensitivity check** ($i_{\rm obs} > 30^\circ$, $r_{\rm last,obs} \ge 2 r_{\rm fid,obs}$, $V_{\rm max,obs} < 150\text{ km s}^{-1}$, which retains $\sim 82\text{--}85$ of the 94 dwarfs per catalog), confirming all population counts shift by $\le 0.3\text{--}0.7$ galaxies.

#### Table 3: Forward Population Mock Counts vs Observed SPARC ($N_{\rm rep} = 500 \times 94$ Dwarfs)
| Generative Scenario | All 94 ($\eta_{\rm DM}<0.38, \eta_{\rm rot}<0.65$) [obs = 19] | $p(\ge 19)$ | SS20 Re-Cut Mean | Q=1 [obs = 5] | Box ($\eta_{\rm rot}<0.55, \eta_{\rm bar}>0.40$) [obs = 15] | Regime II ($\eta_{\rm rot}<0.45, \eta_{\rm bar}>0.40$) [obs = 8] | $p_{\rm Reg2}(\ge 8)$ | $\eta_{\rm bar}>1$ [obs = 2] |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| *Noiseless median NFW (0 noise)* | 1 | — | — | 0 | 0 | 0 | — | 0 |
| *Noiseless median DC14 (0 noise; min $\eta_{\rm rot,Box}=0.473$)* | 13 | — | — | 9 | 6 | 0 | — | 0 |
| *Noiseless median `coreNFW` ($n=1, 1.75 R_e$)* | 22 | — | — | 13 | 14 | 5 | — | 0 |
| *Noiseless median `coreNFW` ($n=0.5, 1.75 R_e$)* | 3 | — | — | 1 | 2 | 1 | — | 0 |
| `NFW_sym_only` (cusps + SPARC errs) | $3.2 \pm 1.6$ | **0.000** | 3.2 | $1.4 \pm 1.2$ | 1.8 | 0.8 | **0.000** | 0.8 |
| `NFW_thAD_nc10` (cusps + thAD + 10 km/s) | $7.6 \pm 2.4$ | **0.000** | 7.5 | $3.0 \pm 1.7$ | 5.3 | 2.6 | **0.002** | 2.1 |
| `NFW_thAD_dis10_nc7` (cusps + thAD + $-10\%$ dis + 7 NC) | $10.8 \pm 3.0$ | **0.008** | 10.7 | $5.2 \pm 2.2$ | 7.2 | 3.0 | **0.004** | 2.8 |
| `NFW_thAD_nc15` (cusps + thAD + 15 km/s) | $11.6 \pm 3.1$ | **0.018** | 11.5 | $5.0 \pm 2.1$ | 8.9 | 5.1 | 0.126 | 3.8 |
| `NFW_thAD_dis15_nc10` (extreme $-15\%$ dis + 10 NC) | $17.4 \pm 3.6$ | 0.396 | 17.2 | $8.9 \pm 2.7$ | 12.3 | 5.7 | 0.198 | 4.9 |
| `coreNFW_mix_sym_only` ($n\sim U[0,1]$) | $13.6 \pm 3.1$ | 0.056 | 13.4 | $7.8 \pm 2.4$ | 8.9 | 4.0 | 0.048 | 1.8 |
| `coreNFW_mix_thickAD` (+ thick HI + AD) | $15.4 \pm 3.1$ | 0.158 | 15.2 | $8.6 \pm 2.3$ | 10.6 | 5.1 | 0.118 | 2.5 |
| `coreNFW_mix_thAD_nc5` (+ 5 km/s $m=2$) | $16.7 \pm 3.5$ | 0.304 | 16.5 | $8.7 \pm 2.6$ | 11.9 | 6.2 | 0.284 | 3.2 |
| **`coreNFW_mix_thAD_nc10`** (+ 10 km/s $m=2$) | **$19.7 \pm 4.0$** | **0.632** | **19.5** | $10.3 \pm 3.0$ | **15.0** | **9.0** | **0.708** | 5.1 |
| **`coreNFW_mix_thAD_blue`** ($\Upsilon_d=0.35$, +5 NC) | **$21.0 \pm 3.6$** | **0.748** | **20.7** | $11.9 \pm 2.9$ | **14.8** | **7.7** | **0.506** | 4.8 |
| `DC14_sym_only` (SPARC errs only) | $17.5 \pm 3.2$ | 0.374 | 17.3 | $11.1 \pm 2.6$ | 11.4 | 5.3 | 0.162 | 2.1 |
| `DC14_thAD_nc10` (+ thAD + 10 km/s) | $22.7 \pm 3.8$ | 0.864 | 22.4 | $13.0 \pm 2.7$ | 17.0 | 10.6 | 0.872 | 6.2 |
| `coreNFW175_thAD_dis10` ($n\in[0.5,1]$, $-10\%$ dis + 7 NC) | $35.2 \pm 4.3$ | 1.000 | 34.5 | $20.3 \pm 3.2$ | 26.4 | 15.4 | 0.996 | 8.3 |

**Key physical insight from Table 3:** Pure cusps with standard or moderately strong systematics (`NFW_thAD_nc10`: $p<0.001$; `NFW_thAD_dis10_nc7`: $p=0.008$, Regime II $p=0.004$; `NFW_thAD_nc15`: $p=0.018$) are ruled out, and even extreme universal $-15\%$ inner disequilibrium + $10\text{ km s}^{-1}$ $m=2$ on every single dwarf (`NFW_thAD_dis15_nc10`) still underpredicts Box ($12.3$ vs $15$) and Regime II ($5.7$ vs $8$). Likewise, mixed cores + symmetric measurement noise alone (`coreNFW_mix_sym_only`: $p=0.056$, Regime II $4.0$ vs $8$, $p=0.048$) falls short of the extreme tail. Instead, **genuine feedback-driven core formation in a mixed cusp/core population ($n \sim U[0,1]$)** placed around **SPARC's actual higher central baryonic densities** together with **documented observational systematics (finite H I thickness, omitted AD, blue-dwarf $\Upsilon_d$, and $5\text{--}10\text{ km s}^{-1}$ non-circular streaming)** reproduces every single population diagnostic simultaneously—without overproducing extreme outliers (as universal strong cores + $-10\%$ disequilibrium would: $35.2 \pm 4.3$). Note also that SPARC's `Q=1` subset has *fewer* observed outliers (5) than the uniform-$Q$ cored mocks ($8.7\text{--}11.9$), consistent with `Q=1` selecting more dynamically quiescent, symmetric disks than `Q=2,3`.

![Backward ablation and forward population mock catalogs](figures/fig2_population_mocks_and_ablation.png)

---

## 5. Full Rotation-Curve Cosmological MCMC & Galaxy-by-Galaxy Physical Conditions

We fit the complete SPARC rotation curves of all 19 outliers with deterministically seeded vectorized `emcee` using combined differential-evolution and stretch moves (`60% DEMove + 40% StretchMove`; 32 walkers, 2,000 burn-in, 6,000 production steps for `coreNFW` and `coreNFW+NC`; 24 walkers, 1,000 burn-in, 3,000 production steps for `DC14`) under Dutton & Macciò (2014) $c_{200}$ ($\sigma = 0.11\text{ dex}$) and Moster et al. (2013) SHMR ($\sigma = 0.25\text{ dex}$) priors plus SPARC $(D, i, \Upsilon_d)$ priors. The likelihood is evaluated in exact fixed-data line-of-sight velocity space $V_{\rm los} = V_0 \sin i_0$ ($\chi^2 = \sum_k [(V_{0,k} - V_{\rm rot,mod,k}\sin i/\sin i_0)/e_{V0,k}]^2$), with isotropic asymmetric drift applied purely on the model side ($V_{\rm rot,eq} = \sqrt{\max(10^{-6}, V_{\rm circ,mod}^2 - V_{\rm AD}^2)}$, never scaled by $\sin i_0/\sin i$). Reduced chi-squared is defined explicitly as $\chi^2_{\rm red} = \chi^2_{\rm best} / \mathrm{dof}$ with $\mathrm{dof} = \max(1, N_{\rm pts} - k_{\rm eff})$ where $k_{\rm eff} = 3$ for free `coreNFW` and `coreNFW(1.75)+NC` and $k_{\rm eff} = 2$ for `DC14` (reflecting strongly prior-constrained nuisances $D, i, \Upsilon_d, c_{200}$); four galaxies have small radial grids ($N_{\rm pts} \le 6$: `UGC00634` [4], `UGC00891` [5], `D564-8` [6], `F563-V1` [6]). Across all 19 `coreNFW` fits, real integrated autocorrelation times satisfy $\min(N/\tau) = 35.1$ (median $89\times$, 15/19 with $N/\tau \ge 52$) and proper multi-chain split-$\hat{R} \le 1.056$; across all 19 `DC14` fits, $\max\tau = 111.0$ ($\min(N/\tau) = 27.0$, median $89\times$, 16/19 with $N/\tau \ge 54$, $\max\hat{R} = 1.070$).

#### Table 4: Complete Galaxy-by-Galaxy Diagnostics & Cosmological MCMC Posteriors (All 19 Outliers)
| Galaxy | Q | $N_{\rm pts}$ | $\eta_{\rm rot}$ | $\eta_{\rm bar}$ | $\eta_{\rm DM}$ | $P_{\rm M1}(\ge 0.38)$ | $P_{\rm M3f}(\ge 0.38)$ | `cNFW` $r_c/R_e$ | `cNFW` $\Delta\log c$ [$\sigma$] | `cNFW` $\epsilon_{\rm SN}(<R_e)$ [%] | `cNFW` $\chi^2_r$ | `DC14` $\chi^2_r$ ($\Delta\log c$) | `cNFW`($1.75 R_e$)+NC $\Delta V_{\rm nc}$ ($\chi^2_r$): raw / w/thAD [km/s] |
| :--- | :-: | :-: | :-: | :-: | :-: | :-: | :-: | :-: | :-: | :-: | :-: | :-: | :-: |
| `CamB` | 2 | 9 | 0.341 | 2.168 | 0.000 | 0.00 | 0.01 | $7.17$ | $-0.88$ | $10.50$ | 2.66 | 2.14 ($-1.81\sigma$) | $+4.5$ (0.86) / $+4.2$ (0.87) |
| `UGC02455` | 3 | 8 | 0.499 | 3.407 | 0.000 | 0.08 | 0.12 | $3.20$ | $+0.96$ | $0.62$ | 2.94 | 2.45 ($+1.42\sigma$) | $+12.9$ (2.86) / $+14.0$ (2.85) |
| `F563-V1` | 3 | 6 | 0.262 | 0.576 | 0.171 | 0.12 | 0.19 | $7.12$ | $-0.57$ | $9.27$ | 1.30 | 1.47 ($-1.26\sigma$) | $-1.9$ (1.56) / $-1.8$ (1.52) |
| `UGC06818` | 2 | 8 | 0.428 | 0.806 | 0.189 | 0.10 | 0.25 | $3.44$ | $+0.07$ | $2.07$ | 1.80 | 1.59 ($+0.09\sigma$) | $+14.9$ (1.51) / $+14.6$ (1.57) |
| `UGC07577` | 2 | 9 | 0.376 | 0.681 | 0.212 | 0.18 | 0.66 | $8.63$ | $-1.60$ | $6.03$ | 0.37 | 0.37 ($-2.35\sigma$) | $+5.7$ (1.68) / $+3.9$ (0.64) |
| `IC2574` | 2 | 34 | 0.289 | 0.414 | 0.222 | 0.00 | 0.00 | $5.73$ | $-0.37$ | $13.67$ | 1.97 | 1.93 ($-2.03\sigma$) | $+1.2$ (2.76) / $+1.0$ (2.92) |
| **`UGC05750`** | **1** | 11 | 0.315 | 0.407 | 0.243 | **0.21** | **0.26** | $1.52$ | $-0.21$ | **$2.50$** | **0.13** | **0.24** ($-0.54\sigma$) | $+5.2$ (0.21) / $+6.7$ (0.15) |
| `UGC08837` | 2 | 8 | 0.387 | 0.510 | 0.271 | 0.03 | 0.27 | $4.22$ | $-0.38$ | $5.22$ | 0.88 | 0.69 ($-0.88\sigma$) | $+6.8$ (0.43) / $+6.6$ (0.45) |
| **`UGC05005`** | **1** | 11 | 0.379 | 0.439 | 0.284 | **0.39** | **0.45** | $3.96$ | $-0.09$ | **$4.73$** | **0.03** | **0.08** ($-0.83\sigma$) | $+9.0$ (0.10) / $+9.2$ (0.12) |
| **`UGC07125`** | **1** | 13 | 0.476 | 0.609 | 0.297 | **0.32** | **0.47** | $0.65$ | $-0.20$ | **$0.03$** | **0.29** | **0.25** ($+0.13\sigma$) | $-1.3$ (0.38) / $-1.1$ (0.35) |
| **`DDO161`** | **1** | 31 | 0.476 | 0.606 | 0.299 | **0.26** | **0.42** | $4.87$ | $-0.23$ | **$5.41$** | **0.27** | **0.24** ($-0.95\sigma$) | $+7.9$ (0.35) / $+7.8$ (0.34) |
| **`D631-7`** | **1** | 16 | 0.504 | 0.637 | 0.304 | **0.11** | **0.80** | $5.15$ | $+0.20$ | **$9.53$** | **1.13** | 1.43 ($-0.21\sigma$) | $+14.6$ (0.32) / $+14.9$ (0.30) |
| `NGC0055` | 2 | 21 | 0.498 | 0.609 | 0.312 | 0.07 | 0.48 | $1.64$ | $-0.41$ | $0.72$ | 0.29 | 0.47 ($-0.58\sigma$) | $+4.7$ (0.32) / $+4.1$ (0.31) |
| `DDO170` | 2 | 8 | 0.423 | 0.314 | 0.351 | 0.44 | 0.54 | $1.09$ | $-0.29$ | $0.39$ | 1.23 | 1.29 ($+0.53\sigma$) | $-1.9$ (1.77) / $-1.3$ (1.81) |
| `UGC00891` | 2 | 5 | 0.451 | 0.386 | 0.353 | 0.46 | 0.59 | $3.95$ | $+0.21$ | $4.44$ | 0.37 | 0.30 ($-0.16\sigma$) | $+10.9$ (0.19) / $+10.7$ (0.19) |
| `UGC07089` | 2 | 12 | 0.513 | 0.522 | 0.355 | 0.33 | 0.62 | $3.29$ | $-0.25$ | $2.07$ | 0.12 | 0.09 ($-0.88\sigma$) | $+1.6$ (0.12) / $+2.3$ (0.11) |
| `D564-8` | 2 | 6 | 0.447 | 0.355 | 0.359 | 0.39 | 0.94 | $7.60$ | $-1.19$ | $4.81$ | 0.68 | 0.75 ($-1.49\sigma$) | $+3.3$ (0.50) / $+3.0$ (0.21) |
| `KK98-251` | 2 | 15 | 0.473 | 0.420 | 0.360 | 0.45 | 0.55 | $5.72$ | $-0.46$ | $7.42$ | 0.36 | 0.38 ($-0.67\sigma$) | $+3.3$ (0.39) / $+3.2$ (0.40) |
| `UGC00634` | 2 | 4 | 0.442 | 0.272 | 0.377 | 0.52 | 0.58 | $2.43$ | $+0.03$ | $2.27$ | 0.38 | 0.58 ($-0.35\sigma$) | $+9.3$ (0.37) / $+9.8$ (0.25) |

### Forensic Audit of `D631-7` (The Cleanest Nominal `Q=1` Outlier)
`D631-7` (UGC 4115) is the most stringent test case in SPARC (`Q=1`, TRGB $D = 7.72\pm 0.18\text{ Mpc}$, $i = 59\pm 3^\circ$, $f_{\rm gas,fid} = 0.59$), omitted from Mancera Piña et al.'s (2026) 48-galaxy sample. Two primary-source findings explain its anomaly:
1. **Unmeasured H I surface-density proxy:** Lelli et al. (2016, §3.3) state explicitly that no H I surface-density profile was available for `D631-7`, `D564-8`, and `D512-2`, so SPARC assumed a razor-thin exponential H I disk with $R_g = 2 R_d = 1.40\text{ kpc}$ (peaking at $3.0\text{ kpc}$, whereas `D631-7`'s H I rotation curve extends to $7.19\text{ kpc} = 10.3 R_d$), forcing $V_{\rm gas}(0.45\text{ kpc}) = 8.40 \approx V_{\rm obs} = 8.41\text{ km s}^{-1}$ and $V_{\rm bar} > V_{\rm obs}$.
2. **Large 2D WSRT beam & omitted AD:** Trachternach et al. (2009, Table 1) observed `D631-7` with a $57.7'' \times 12.0''$ beam ($2.16 \times 0.45\text{ kpc}$ at $7.72\text{ Mpc}$, projected FWHM $\sim 1.80\text{ kpc} > r_{\rm fid} = 1.67\text{ kpc}$), deriving velocities via 2D `rotcur` without asymmetric drift.

#### Table 5: `D631-7` Cosmological `coreNFW` Sensitivity to H I Scale-Length Proxy, Disk Thickness, and Asymmetric Drift
*(Nominal row reuses the exact Section 5 run so Tables 4, 5, and 6 match identically; backward MC $P(\eta_{\rm DM} \ge 0.38)$ columns show fixed-$R_g/R_d$, fixed-$q=0.25$, fixed-AD $8\text{ km s}^{-1}$ probabilities at $\Upsilon_d=0.50$ and $\Upsilon_d=0.35$, separate from Table 4's marginalized $R_g/R_d \sim U[2.0, 3.5]$ `M3_full_blue_HIproxy` $=0.80$.)*

| `D631-7` Mass-Model Case | `cNFW` $\chi^2_{\rm red}$ | `cNFW` $r_c/R_{\rm eff}$ | `cNFW` $n$ | $\Delta\log c$ [$\sigma$] | $\epsilon_{\rm SN}(<R_e)$ [%] | `cNFW`($1.75 R_e$)+NC $\Delta V_{\rm nc}$ [km/s] ($\chi^2_r$) | $P(\eta_{\rm DM}\ge 0.38)$ ($\Upsilon_d=0.50 / 0.35$) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| Nominal SPARC ($R_g = 2.0 R_d$, thin, no AD) | 1.13 | 5.15 | 0.97 | $+0.20$ | 9.53 | $+14.62\,(+11.40, +17.32)$ (0.32) | 0.10 / 0.19 |
| Thick H I ($q=0.25$) + AD ($8\text{ km s}^{-1}$), $R_g = 2.0 R_d$ | 0.57 | 4.95 | 0.96 | $+0.39$ | 8.67 | $+14.96\,(+12.03, +17.61)$ (0.31) | 0.38 / 0.56 |
| Thick H I + AD, $R_g = 2.5 R_d$ | 0.38 | 4.67 | 0.94 | $+0.34$ | 6.74 | $+14.15\,(+10.81, +16.92)$ (0.23) | 0.59 / 0.75 |
| Thick H I + AD, $R_g = 3.0 R_d$ | 0.27 | 4.58 | 0.94 | $+0.42$ | 6.20 | $+14.11\,(+10.75, +17.17)$ (0.20) | 0.70 / 0.84 |
| Thick H I + AD, $R_g = 3.5 R_d$ | **0.26** | **4.47** | 0.94 | $+0.40$ | **5.82** | $+13.34\,(+9.74, +16.86)$ (0.19) | **0.77 / 0.89** |

![Cosmological coreNFW SN energetics and D631-7 audit](figures/fig3_mcmc_energetics_and_d631_7.png)

---

## 6. Convergence & Sensitivity Tables

Every relied-upon numerical setting is tested at least one resolution/sample/chain-length step beyond the baseline:

#### Table 6: Numerical Convergence Across All Modules
| Test Axis | Setting 1 | Relied-Upon Setting | Beyond-Baseline Step | Max Change (Relied $\to$ Beyond) |
| :--- | :---: | :---: | :---: | :---: |
| **MC sample size** (`D631-7` $P_{\rm M3}(\ge 0.38)$) | $N_{\rm MC}=2{,}000$: 0.4050 | $N_{\rm MC}=20{,}000$: 0.4108 | **$N_{\rm MC}=50{,}000$: 0.4082** | $0.0026$ ($\Delta\eta_{\rm DM,med}=0.0008$) |
| **MC sample size** (`NGC0055` $P_{\rm M3}(\ge 0.38)$) | $N_{\rm MC}=2{,}000$: 0.2105 | $N_{\rm MC}=20{,}000$: 0.2191 | **$N_{\rm MC}=50{,}000$: 0.2187** | $0.0004$ ($\Delta\eta_{\rm DM,med}=0.0012$) |
| **PopMock replicates** (`NFW_sym_only` / `NFW_thAD_nc10`) | $N_{\rm rep}=100$: 3.06 / 7.88 | $N_{\rm rep}=500$: 3.22 / 7.58 | **$N_{\rm rep}=1{,}000$: 3.34 / 7.82** | $0.12$ / $0.23$ galaxies |
| **PopMock replicates** (`coreNFW_mix_thAD_nc10` mean / Reg2) | $N_{\rm rep}=100$: 19.43 / 8.91 | $N_{\rm rep}=500$: 19.69 / 8.97 | **$N_{\rm rep}=1{,}000$: 19.63 / 8.92** | $0.06$ galaxies ($0.3\%$) |
| **PopMock replicates** (`coreNFW_mix_thAD_blue` mean / Reg2) | $N_{\rm rep}=100$: 20.29 / 7.89 | $N_{\rm rep}=500$: 20.99 / 7.72 | **$N_{\rm rep}=1{,}000$: 20.80 / 7.72** | $0.19$ galaxies ($0.9\%$) |
| **$E_{\rm core}$ radial grid** ($5\times 10^{10} M_\odot$) | $N_r=200$: $1.144548\times 10^{55}$ | $N_r=600$: $1.144548\times 10^{55}$ | **$N_r=1{,}500$: $1.144548\times 10^{55}$** | $2.32 \times 10^{-13}$ (relative) |
| **Thick-disk Bessel zeros** ($y=1, q=0.3$) | $N_z=20$: 0.72038384 | $N_z=40$: 0.72038384 | **$N_z=80$: 0.72038384** | $< 10^{-8}$ (relative) |
| **DC14 split-at-$t=1$ quadrature** ($X\in[-4.1,-1.3]$) | — | 48-pt GL split | vs `scipy.integrate.quad` | $5.83 \times 10^{-15}$ (max rel) |
| **MCMC steps** (`D631-7`: $\log M, r_c/R_e, \epsilon_{\rm SN}, N/\tau, \hat{R}$) | $3000$: 10.720, 5.07, 9.22%, 68x, 1.021 | $6000$: 10.720, 5.15, 9.53%, 103x, 1.010 | **$12000$: 10.719, 5.10, 9.00%, 194x, 1.008** | $\Delta\log M=0.001$, $\Delta(r_c/R_e)=1.1\%$ |
| **MCMC steps** (`NGC0055`: $\log M, r_c/R_e, \epsilon_{\rm SN}, N/\tau, \hat{R}$) | $3000$: 11.060, 1.68, 0.76%, 44x, 1.032 | $6000$: 11.057, 1.64, 0.72%, 100x, 1.015 | **$12000$: 11.056, 1.65, 0.73%, 187x, 1.006** | $\Delta\log M=0.001$, $\Delta(r_c/R_e)=0.4\%$ |
| **MCMC steps** (`DDO161`: $\log M, r_c/R_e, \epsilon_{\rm SN}, N/\tau, \hat{R}$) | $3000$: 10.730, 4.73, 5.10%, 22x, 1.097 | $6000$: 10.732, 4.87, 5.41%, 38x, 1.045 | **$12000$: 10.732, 4.87, 5.63%, 57x, 1.021** | $\Delta\log M=0.0005$, $\Delta(r_c/R_e)=0.04\%$ |

#### Table 7: Systematic Sensitivity Checks
- **Interpolation scheme** (linear vs PCHIP vs natural cubic spline at $r_{\rm fid}$ across all 19 outliers): max $|\Delta\eta_{\rm DM}| = 0.037$ (PCHIP) / $0.033$ (cubic); does not change the outlier membership or $>2\sigma$ survival counts.
- **Asymmetric drift dispersion** ($\sigma_{\rm HI} \in \{0, 6, 8, 10, 12\}\text{ km s}^{-1}$): `Q1` $>2\sigma$ survivors $= 0$ across all values; `Q<=2` $>2\sigma$ survivors $= 2$ (`CamB`, `IC2574`) across all values.
- **Vertical gas profile** (`exp` vs `sech2` at $q=0.20, 0.35$): `Q1` $>2\sigma$ survivors $= 0$, `Q<=2` $= 2$ across all 4 variants.
- **Radially correlated RC errors** ($\ell_R \in \{0, 2, 5\}\text{ kpc}$): `Q1` $>2\sigma$ survivors $= 0$, `Q<=2` $= 2$ across all values.
- **SHMR prior width** ($\sigma_{\rm SHMR} \in \{0.15, 0.25, 0.40, \text{flat}\}$ at 6,000 steps): on `D631-7`, $\epsilon_{\rm SN}(<R_e)$ varies smoothly from $8.15\%$ ($\sigma=0.15$) $\to 9.53\%$ ($\sigma=0.25$) $\to 11.57\%$ ($\sigma=0.40$) $\to 16.36\%$ (flat, where $\log M_{200}$ drifts to $11.08$); on `DDO161`, $5.66\% \to 5.41\% \to 5.06\% \to 4.37\%$; on `NGC0055`, $0.67\% \to 0.72\% \to 0.74\% \to 0.75\%$; on `UGC06818`, $2.00\% \to 2.07\% \to 2.94\% \to 20.62\%$ (confirming that without an SHMR prior, slowly rising dwarfs suffer a halo-mass/core-size degeneracy that artificially inflates $\epsilon_{\rm SN}$).

---

## 7. Weakest Steps, Caveats & What Remains Open

1. **No raw 21-cm H I data-cube re-extraction:** Our modeling uses SPARC's published 1D tilted-ring rotation curves and surface brightness profiles rather than refitting original 3D VLA/WSRT/ATCA data cubes with `3D Barolo`. Direct 3D kinematic modeling + measured H I surface-density profiles for `D631-7`, `DDO161`, `UGC07125`, `UGC05005`, `NGC0055`, and `UGC08837` (analogous to Mancera Piña et al. 2025/2026 on `IC2574` and `DDO87`) remains the decisive observational test.
2. **Spherical approximation for $\Delta W_{\rm bar-DM}$ and idealized radial $m=2$ profile:** Following Mancera Piña et al. (2026) footnote 2, $\Delta W_{\rm bar-DM}$ uses the spherical enclosed-mass integral, and our $m=2$ streaming profile uses a smooth Gaussian radial envelope $w(R) = \exp[-R^2/(8 r_{\rm fid}^2)]$. Full 3D non-axisymmetric hydrodynamical mock observations (Roper et al. 2023; Sands et al. 2024; Dado et al. 2026) across a large simulated dwarf sample that *simultaneously* reproduces the observed SPARC size–$M_*$ scatter (Cruz et al. 2025) are still required to confirm whether $\Lambda$CDM simulations match the joint $(\eta_{\rm bar}, \eta_{\rm rot}, \Sigma_{\rm bar}, Q)$ distribution without tuning feedback.
3. **Star-formation-history test:** As emphasized by Mancera Piña et al. (2026), resolving whether the genuine cored halos required by our forward-mock test (cuspy NFW ruled out at $p<0.001\text{--}0.018$ across standard/moderate systematics) originate strictly from bursty baryonic feedback vs alternative dark matter (e.g., velocity-dependent SIDM) requires homogeneous resolved SFHs for the SPARC dwarf sample.

---

## 8. Reproduction Instructions

All required SPARC data files (`SPARC_Lelli2016c.mrt`, `MassModels_Lelli2016c.mrt`) are bundled offline in `submission/PC-006478/data/`. To reproduce all numbers, CSV/JSON tables, convergence checks, and figures deterministically (bit-for-bit) on 1 CPU thread (~15.3 min, measured `916 s`):

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  python3 submission/PC-006478/analyze_sparc_outliers.py --n-mc 20000 --n-pop-rep 500 --mcmc-steps 6000 && \
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  python3 submission/PC-006478/make_figures.py \
    --data-dir submission/PC-006478/data \
    --results-dir submission/PC-006478/results \
    --fig-dir submission/PC-006478/figures
```

Key files:
- [`halo_physics.py`](file://halo_physics.py): Planck cosmology, NFW/coreNFW/DC14 profiles (split-at-$t=1$ machine-precision quadrature), exact SN core-formation energy, exact Bessel-Hankel thick-disk softening, $\Lambda$CDM envelopes.
- [`analyze_sparc_outliers.py`](file://analyze_sparc_outliers.py): SS20 reproduction, 5-stage MC ablation, 500-catalog population forward mocks (with noiseless baselines, per-scenario $M_{200}$ calibration, and SS20 re-cut), deterministically seeded vectorized cosmological MCMC fits, `D631-7` audit, and convergence/sensitivity suite.
- [`make_figures.py`](file://make_figures.py): Generates all 3 figures in `submission/PC-006478/figures/` (supports `--data-dir`, `--results-dir`, `--fig-dir`).
- [`results/summary_PC006478.json`](file://results/summary_PC006478.json), [`results/sparc_outliers_19.csv`](file://results/sparc_outliers_19.csv), [`results/outliers_mc_ablation.csv`](file://results/outliers_mc_ablation.csv).

## 9. References (All Directly Opened and Audited)
- Chase, H., Dado, D., Harborne, K. E., & Oman, K. A. (2026), MNRAS 549, stag981, `arXiv:2511.23106`
- Cruz, A., Brooks, A., Lisanti, M., et al. (2025), ApJ, `arXiv:2510.11800`
- Dado, D., Oman, K. A., Harborne, K. E., et al. (2026), MNRAS, `arXiv:2512.11033`
- Lelli, F., McGaugh, S. S., & Schombert, J. M. (2016), AJ 152, 157, `arXiv:1606.09251`
- Li, P., Lelli, F., McGaugh, S., & Schombert, J. (2020), ApJS 247, 31, `arXiv:2001.10538`
- Mancera Piña, P. E., Read, J. I., Kim, S., et al. (2025), A&A 699, A311, `arXiv:2505.22727`
- Mancera Piña, P. E., Read, J. I., Sarrato-Alós, J., & Muni, C. (2026), `arXiv:2609.25220`
- Roper, F. A., Oman, K. A., Frenk, C. S., et al. (2023), MNRAS 521, 1316, `arXiv:2203.16652`
- Sands, I. S., Hopkins, P. F., Shen, X., et al. (2024/2026), `arXiv:2404.16247`
- Santos-Santos, I. M. E., Navarro, J. F., Robertson, A., et al. (2020), MNRAS 495, 58, `arXiv:1911.09116`
- Trachternach, C., de Blok, W. J. G., McGaugh, S. S., et al. (2009), A&A 505, 577, `arXiv:0907.5533`
