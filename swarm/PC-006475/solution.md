# PC-006475: Origin of the Apparent Excess Compactness of Low-Mass Dark Matter Subhalos Inferred from GD-1 Stream Kinematics

## 1. Executive Summary

Nibauer et al. (2026, ApJ 1004, 62; `arXiv:2510.02247`) fit GD-1's spatially varying radial-velocity dispersion ($\sigma_{\Delta v_r} = [1.7\pm 1.2,\; 4.8^{+0.7}_{-1.2},\; 3.7^{+1.2}_{-1.8}]\,\mathrm{km\,s^{-1}}$ in $\phi_1 \in [-60,-40], [-40,-20], [-20,0]^\circ$) using unstripped Via Lactea II (VLII) Hernquist subhalos in a static Milky Way potential (`MilkyWayPotential2022`). Under their mass-dependent broken-power-law size parameterization (**Model II**, Eq. 7), they inferred 68% (95%) lower limits $c_{-2} > [422, 190, 90]$ ($[115, 57, 27]$) at $M_{200} = [10^5, 10^6, 10^7]\,M_\odot$—well above standard $\Lambda$CDM predictions ($c_{-2} \approx [50, 43, 37]$)—and under their single mass-independent size-factor model (**Model I**), $A_r \equiv r_s / r_{s,\mathrm{VLII}} \approx 0.30^{+0.3}_{-0.1}$ at CDM abundance.

In this revised study, we first diagnose and pass a strict **static control test** using a dedicated one-ingredient-at-a-time static ablation ([run_static_control.py](file://run_static_control.py)) and exact digitized Fig. 10 marginal posteriors (`D0_fig10`), and then execute a deterministic **24-cell controlled factorial ablation refit** ([run_ablation.py](file://run_ablation.py)) covering **both** candidate progenitor locations ($\phi_{1,\rm prog} = +20^\circ$ from Nibauer+25 App. A and $\phi_{1,\rm prog} = -21^\circ$ from `StreamSculptor`'s `GD1_progenitor.npy`) across both `D0_fig10` and the homogeneous 679-star DESI DR2 GD-1 catalog (`Jarvis+26`, `arXiv:2604.20958`, Zenodo 23599156). Our curvature-exact symplectic track-relative backward-adjoint engine is verified 1-to-1 against both 6D Cartesian linearization (`Cart6`) and **14 full simultaneous 6D nonlinear multi-subhalo orbit-integration regimes** ([run_verification.py](file://run_verification.py)).

### Headline Quantitative Findings (Like-with-Like Model Reporting)

1. **Static Control Diagnosis and Recovery (Why Round 1 Missed the Static Preference):**
   - By varying one ingredient at a time from our Round-1 baseline (`S0_A0_baseline`, which used a split-normal approximation `D0_nib26` and yielded `BF = 1.18`, Model II 68% lower limits `[373.6, 115.2, 38.5]` near the VLII prior `[360.9, 108.8, 36.2]`), we traced the static control failure specifically to the `D0_nib26` split-normal approximation (`run_static_control.py`, Sec. 4). That approximation shifted the Bin 1/2 medians downward by $\sim 0.3\,\mathrm{km\,s^{-1}}$ ($4.76\to 4.48$, $3.68\to 3.36$) and leaked a nonzero Gaussian tail down to $\sigma = 0$ ($p(1.5) = 0.0096$), whereas the published Fig. 10 Bin 1 posterior has **strictly zero support below $1.604\,\mathrm{km\,s^{-1}}$**.
   - Replacing **only** `D0_nib26` with the exact digitized Fig. 10 histograms (`D0_fig10`)—while retaining strictly $A_r$-invariant impact cylinders $b_{\max}(M)=5\,r_{s,\mathrm{VLII}}(M)$ and curvature-exact track-relative linearization `AdjTrack`—immediately recovers the published static compactness preference:
     - **Control sweep (`S1_only_D0_fig10`, `p20`):** $\mathrm{BF}_{\rm cmp/CDM} = 3.23$, **Model I** (CDM norm) $A_r = 0.25$ (68% UB `0.40`, 95% UB `1.18`), **Model II** 68% (95%) lower limits $c_{-2} > [589.5, 221.1, 87.3]$ ($[122.9, 50.4, 19.2]$), far above the VLII Model II prior-only floor (`[360.9, 108.8, 36.2]` / `[66.6, 23.8, 11.7]`).
     - **Production static baseline (`A0_baseline`, `p20`, `D0_fig10`):** $\mathrm{BF} = \mathbf{2.46}$, **Model I** (CDM norm) $A_r = 0.268$ (68% UB `0.439`, 95% UB `1.232`), **Model II** 68% (95%) lower limits $c_{-2} > \mathbf{[589.5,\; 235.6,\; 89.6]}$ ($[107.7, 47.1, 19.1]$)—matching Nibauer+26's `[422, 190, 90]` closely (`89.6` vs `90` at $10^7\,M_\odot$). Adding `StreamSculptor`'s $A_r$-shrinking impact cylinder (`C2_p20_fig10_shrk`) raises `BF` to `3.65`, pushes Model I 95% UB below CDM (`0.92` at CDM norm, `0.99` all-norm), and shifts Model II to `[589.5, 253.0, 96.0]` (`[159.3, 76.9, 33.1]`).
     - **Progenitor inside the stream (`M0_m21_baseline`, $\phi_{1,\rm prog} = -21^\circ$, $t_{\rm diss} = -200\,\mathrm{Myr}$, `D0_fig10`):** yields an even stronger static preference: $\mathrm{BF} = \mathbf{11.26}$, **Model I** (CDM norm) $A_r = 0.177$ (68% UB `0.253`, 95% UB `0.661`), **Model II** 68% (95%) lower limits $c_{-2} > \mathbf{[589.5,\; 366.9,\; 168.0]}$ ($[238.3, 107.6, 56.2]$).

2. **Calibrated Evolved-CDM Refit: Progenitor- and Dataset-Dependent Residual Compactness (Comparing Model II Like-with-Like):**
   Rerunning the evolved-CDM cells—combining Chandra+26 (`arXiv:2610.00456`) tidally stripped Baltz+09 truncated NFW (TNFW) subhalos with log-normal size scatter ($\sigma_{\ln r}=0.4$) and 30% disk depletion (`disk_factor = 0.70`), cosmologically growing MW + infalling LMC + reflex (`H1`) or triaxial growing MW+LMC (`H2`, $q=(1,0.92,0.82)$), and Carlberg+26 (`arXiv:2606.15863`) evolving encounter rates ($\gamma = 0.15\text{--}0.259\,\mathrm{Gyr}^{-1}$)—with the calibrated setup produces a clear, progenitor-dependent result. All **Model II** native TNFW $c_{-2}$ lower limits below are compared directly against the evolved TNFW CDM reference **`[32.8, 28.2, 24.3]`** and the **Model II prior-only floor `[216.0, 82.8, 35.9]`** (95% prior floor `[38.6, 18.3, 12.5]`) at $M_{200} = [10^5, 10^6, 10^7]\,M_\odot$:
   - **Progenitor at $\phi_{1,\rm prog} = +20^\circ$ (`p20`, Nibauer+25 App. A — stars in $[-60,0]^\circ$ stripped $3\text{--}6\,\mathrm{Gyr}$ ago):**
     - Static tidal stripping alone (`A1d_ch26_tnfw_disk70`) cuts `BF` on `D0_fig10` from `2.46` to `1.79`, leaving native TNFW Model II 68% lower limits `[296.9, 129.6, 59.1]` (still above the `[216.0, 82.8, 35.9]` prior floor).
     - **Joint evolved CDM removes the static discrepancy even on uncleaned `D0_fig10` (and further on cocoon-cleaned DESI DR2 `D2_pm1`):**
       - **`J1b_joint_ages3p5_8`** (3.5–8 Gyr, `H1`, $\gamma=0.259$, accurately verified against 6D NL): `D0_fig10` $\mathrm{BF} = \mathbf{0.91}$, **Model II** 68% (95%) lower limits **`[209.3, 80.5, 34.3]`** (`[36.8, 17.8, 12.5]`)—**strictly below the Model II prior-only floor `[216.0, 82.8, 35.9]`**; on `D2_pm1`, $\mathrm{BF} = \mathbf{0.67}$, **Model II** **`[193.0, 71.6, 29.8]`** (`[35.9, 17.5, 12.5]`). **Model I** (single mass-independent $A_r$, CDM norm): $r_{50}/r_{50,\mathrm{Ch26\text{-}CDM}} < 0.775$ (68%) / $<1.735$ (95%) on `D0_fig10` and $<0.971$ / $<1.800$ on `D2_pm1`.
       - **`J2_joint_conservative`** ($\gamma=0.15$, no LMC boost, 3.5–10 Gyr): `D0_fig10` $\mathrm{BF} = \mathbf{0.97}$, **Model II** **`[214.6, 82.0, 35.2]`** (`[37.8, 18.2, 12.5]`)—below the prior floor; on `D2_pm1`, $\mathrm{BF} = \mathbf{0.72}$, **Model II** **`[193.4, 72.4, 30.0]`**. **Model I** (CDM norm): $A_r < 0.755$ (`D0_fig10`) / $<0.932$ (`D2_pm1`) at 68% CL ($<1.740$ / $<1.782$ at 95% CL).
       - **`J3_joint_triax`** (`H2` triaxial, 5–10 Gyr, verified at 8 Gyr in 6D NL): `D0_fig10` $\mathrm{BF} = \mathbf{0.59}$, **Model II** **`[188.0, 69.6, 28.8]`** (`[35.6, 17.1, 12.5]`); on `D2_pm1`, $\mathrm{BF} = \mathbf{0.53}$, **Model II** **`[181.1, 67.3, 27.6]`** (`[34.8, 16.9, 12.5]`)—well below what the prior alone gives (`[216.0, 82.8, 35.9]`). **Model I** (CDM norm): $A_r < 1.040$ (`D0_fig10`) / $<1.111$ (`D2_pm1`) at 68% CL ($<1.833$ / $<1.850$ at 95% CL).
       - **`J1_joint_evolved_cdm`** (3.5–12 Gyr, upper envelope): `D0_fig10` $\mathrm{BF} = 1.17$, **Model II** `[216.3, 80.6, 34.6]` (at/below prior floor); on `D2_pm1`, $\mathrm{BF} = 0.67$, **Model II** `[188.0, 69.7, 29.0]`.
   - **Progenitor inside the stream at $\phi_{1,\rm prog} = -21^\circ$ (`m21`, `GD1_progenitor.npy`, $t_{\rm diss} = -200\,\mathrm{Myr}$ — central-bin stars stripped recently and shielded from early high-$z$ bombardment):**
     - On uncleaned **`D0_fig10`**, evolved CDM cuts `BF` nearly $3\times$ (from `11.26` to `3.98` in `M2_m21_J1b`, `4.21` in `M3_m21_J2`, `3.93` in `M4_m21_J3`) and shifts **Model I** 95% upper bounds to $r_{50}/r_{50,\mathrm{Ch26\text{-}CDM}} < 0.949\text{--}1.037$ (consistent with or marginally touching CDM $A_r=1$ at 95% CL), **but retains a genuine 68%-level residual compactness preference clearly above the Model II prior floor:** native TNFW **Model II** 68% (95%) lower limits are **`[351.2, 215.2, 115.4]`** (`[88.3, 53.0, 28.6]`) in `M2_m21_J1b`, **`[351.2, 227.6, 119.5]`** (`[92.7, 53.6, 30.2]`) in `M3_m21_J2`, and **`[351.2, 217.3, 116.3]`** (`[86.7, 49.4, 26.0]`) in `M4_m21_J3` (**Model I** CDM-norm 68% UB $A_r < 0.351\text{--}0.371$). Unrestricted **Model II-Free** confirms this residual resides strictly at $M \ge 10^7\,M_\odot$ ($A_{r,68} = [0.75\text{--}0.77,\; 0.71\text{--}0.74,\; 0.56\text{--}0.60,\; 0.48\text{--}0.50]$ across $10^5\text{--}10^8\,M_\odot$ vs prior `0.767`).
     - On velocity-blind cocoon-cleaned DESI DR2 (**`D2_pm1`**, peak dispersion $3.14^{+1.00}_{-1.64}\,\mathrm{km\,s^{-1}}$), **the `m21` residual vanishes**: $\mathrm{BF} = 0.96\text{--}0.99$, **Model I** (CDM norm) $A_{r,68} = 0.750\text{--}0.779$ (`95% < 1.695–1.726`), and native TNFW **Model II** 68% lower limits sit right at the prior floor (`[218.7, 83.8, 36.1]` in `M2_m21_J1b`, `[219.1, 85.1, 36.9]` in `M3_m21_J2`, `[218.1, 83.4, 36.0]` in `M4_m21_J3`).

3. **Five-Part Physical and Methodological Decomposition of GD-1's Compactness Signal:**
   - **(i) Monotonic Model II prior extrapolation below $10^7\,M_\odot$:** Even when genuine static or `m21` compactness preference exists at $M \ge 10^7\,M_\odot$, **Model II**'s monotonic broken power-law ($\alpha_1\ge\alpha_2\ge 0$) piles $57.3\%$ of sequential prior draws ($71.2\%$ triangle-uniform) at $10^5\,M_\odot$ onto the $A_r=0.1$ floor before seeing data, imposing zero-data Model II 68% lower limits of `[360.9, 108.8, 36.2]` (`vlii_hern`, or `[589.5, 142.2, 35.5]` triangle-uniform) and `[216.0, 82.8, 35.9]` (`ch26_tnfw`). Per-decade heating-variance decomposition proves $\sim 90\%$ of GD-1's velocity heating comes from $M \ge 10^7\,M_\odot$ ($\le 5.2\%$ from $10^5\text{--}10^7\,M_\odot$), and **Model II-Free** leaves $A_{r,68}$ at $10^5\text{--}10^6\,M_\odot$ near the `0.767` prior even in static `A0_baseline` (`[0.78, 0.77, 0.64, 0.60]`) and `M0_m21_baseline` (`[0.79, 0.78, 0.64, 0.35]`).
   - **(ii) Velocity-blind DESI DR2 cocoon contamination:** Inside Nibauer+26's thin spatial aperture on DESI DR2 (`D1_ap`, $N=386$: $\sigma_{\Delta v_r} = [1.72, 4.24, 2.54]\,\mathrm{km\,s^{-1}}$), projected cocoon membership ($P_{\rm coc}>0.5$) jumps $5.8\times$ in $[-40,-20]^\circ$ (`3.2%`, `18.3%`, `14.6%`). Jarvis+26's 100% velocity-blind proper-motion filter ($|\Delta\mu_{\phi_1}|<1.0\,\mathrm{mas\,yr^{-1}}$, `D2_pm1`, $N=364$) removes 8 mid-bin stars (mean $P_{\rm coc} = 0.9234$, catching $6/12$ $|\Delta v_r|>10\,\mathrm{km\,s^{-1}}$ outliers) and lowers peak dispersion by $-1.10\,\mathrm{km\,s^{-1}}$ ($-26\%$) to $3.14^{+1.00}_{-1.64}\,\mathrm{km\,s^{-1}}$ (`D3_pm2d`: $2.92\,\mathrm{km\,s^{-1}}$).
   - **(iii) Progenitor-location shielding (`p20` vs `m21`):** Stars in $[-40,-20]^\circ$ are $3\text{--}6\,\mathrm{Gyr}$ post-stripping for `p20` (exposing them to high-$z$ bombardment) but $<1.5\,\mathrm{Gyr}$ post-stripping for `m21` ($t_{\rm diss}=-200\,\mathrm{Myr}$), which shields the central bin from early cosmological rate growth and explains why a 68%-level residual persists at `m21` on uncleaned `D0_fig10` despite disappearing at `p20`.
   - **(iv) Synergy of tidal stripping + host/rate evolution and profile-definition shift in $c_{-2}$:** Neither static stripping alone nor static age alone removes the static `D0_fig10` preference; combining Chandra+26 stripped TNFW + scatter + growing MW/LMC + evolving rates raises narrow-stream heating probability $P(\max\sigma_v>3.6\wedge w<0.75^\circ)$ by $7\text{--}27\times$ (`0.0003` $\to$ `0.0020–0.0080` at `p20`; `0.0008` $\to$ `0.0050–0.0081` at `m21`). Moreover, at identical bound mass and $r_{50}$, $c_{-2}$ shifts by $\sim 2.1\times$ between equivalent Hernquist (`[73.2, 62.5, 53.4]`) and native TNFW (`[32.8, 28.2, 24.3]`).
   - **(v) Binary-star velocity scatter sensitivity:** Without binary subtraction (`D2_pm1_nobin`), static `A0_baseline` / `M0_m21_baseline` fail catastrophically ($\mathrm{BF} = 1.37\times 10^4$ / $2.75\times 10^{13}$), whereas evolved CDM reduces `BF` by $3\text{--}12$ orders of magnitude down to `1.44–4.16` at `p20` (`J2/J3/J4b/J1`, `J1b` `21.0`) and `7.54–36.5` at `m21` (`M3/M4/M2`)—still leaving a real preference if binary scatter were literally zero.

---

## 2. Physics Framework, Profile Conversions, & Curvature-Exact Adjoint Method

### 2.1 Exact Planck-2018 $c_{-2}$, Hernquist, and Baltz+09 TNFW Profile Conversions

All profile definitions and conversions are implemented in [gd1_physics.py](file://gd1_physics.py) using Planck 2018 cosmology ($H_0 = 67.4\,\mathrm{km\,s^{-1}\,Mpc^{-1}}$, $\rho_{\mathrm{crit},0} = 126.078\,M_\odot\,\mathrm{kpc}^{-3}$, $200\rho_{\mathrm{crit},0} = 25215.65\,M_\odot\,\mathrm{kpc}^{-3}$):

- **Via Lactea II unstripped Hernquist baseline (`vlii_hern`):** $r_{s,\mathrm{VLII}}(M_H) = 1.05\,\mathrm{kpc}\,(M_H / 10^8\,M_\odot)^{1/2}$ (Nibauer+26 Eq. 4), $r_{-2} = r_s/2$, $r_{50} = (1+\sqrt{2})r_s$, solving $(R_{200}, M_{200})$ self-consistently. Unit tests reproduce Nibauer+26 Sec. III.2's $M=10^6\,M_\odot$ benchmarks ($c_{-2}(A_r=0.1)=401.6$, $c_{-2}(A_r=2.0)=18.8$). At $M_{200}=[10^5, 10^6, 10^7, 10^8]\,M_\odot$, VLII Hernquist gives $c_{-2}=[57.1, 38.3, 25.5, 16.7]$.
- **Chandra+26 tidally stripped CDM population (`ch26_hern` & `ch26_tnfw`):** From inner-halo `galacticus` subhalos encountering MW streams (`arXiv:2610.00456` Eqs. 8–9), $r_{50,\mathrm{Ch26}}(M_{\rm sub}) = 0.4\,\mathrm{kpc}\,(M_{\rm sub}/10^7\,M_\odot)^{0.4}$ with log-normal scatter $\sigma_{\ln r}=0.4$ (clipped at $\pm 3\sigma$) and Galactic-disk depletion `disk_factor = 0.70`.
  - **Equivalent Hernquist (`ch26_hern`):** $r_{s,\mathrm{Ch26}} = r_{50,\mathrm{Ch26}}/(1+\sqrt{2})$, giving $c_{-2,\mathrm{Hern}} = [73.2, 62.5, 53.4, 45.6]$.
  - **Exact Baltz+09 Truncated NFW (`ch26_tnfw`):** $\rho(r) = \rho_s[(r/r_s)(1+r/r_s)^2]^{-1} r_t^2/(r^2+r_t^2)$ with infall $r_s(M_{\rm peak}=M_{\rm sub}/\mu)$ ($\mu=0.06$, capped at $2r_{50}$) and exact truncation ratio $\tau=r_t/r_s$ solved via fast Numba bisection `tnfw_rs_tau_nb` (verified to $1.26\times 10^{-13}$ max relative error against `scipy.optimize.brentq`) so $M_{\rm TNFW}(<r_{50}) = 0.5\,M_{\rm sub}$. Native TNFW reference concentration is $c_{-2,\mathrm{TNFW}} = R_{200}/r_{-2,\mathrm{TNFW}} = [32.8, 28.2, 24.3, 21.0]$—a $\sim 2.1\times$ profile-definition shift relative to equivalent Hernquist at identical $(M_{\rm sub}, r_{50})$.

### 2.2 Host Galaxy Potentials, Encounter Rates, and Progenitor Models

We model three parametric 6D host potentials in [gd1_physics.py](file://gd1_physics.py) using the `StreamSculptor` LMC & MW reflex trajectories bundled in [lmc_mw_tracks.npz](file://data/lmc_mw_tracks.npz) and Chen et al. (2025) particle-spray stripping:
- **`H0` (`mode=0`):** Static `MilkyWayPotential2022`.
- **`H1` (`mode=1`):** Cosmologically growing MW (`g_halo(t)`, `g_disk(t)` calibrated to Carlberg+26 Fig. 4) + infalling $1.5\times 10^{11}\,M_\odot$ NFW LMC + non-inertial MW reflex acceleration.
- **`H2` (`mode=2`):** Triaxial growing NFW halo ($q=(1.0, 0.92, 0.82)$) + growing disk/bulge + infalling LMC + reflex.

Subhalo encounter rates follow the Yoon+11 / Erkal+16 / `StreamSculptor` Einasto spatial profile ($f_{\rm sub,CDM} = 0.0745$ over $[10^5, 10^9]\,M_\odot$ for $M_{\rm vir}=1.3\times 10^{12}\,M_\odot$) integrated along the progenitor's actual orbital radius $r(t)$ and linearly growing segment length $l(t)$, with cosmological density evolution $n(t)=n_0\exp(-\gamma_{\rm evol}\,t_{\rm Gyr})$ ($\gamma_{\rm evol}=0.259\,\mathrm{Gyr}^{-1}$ from Carlberg+26 Fig. 5, conservative bracket $0.15\,\mathrm{Gyr}^{-1}$), evolving dispersion $\sigma(t)=\sigma_0\sqrt{g_{\rm halo}(t)}$, and recent ($t>-2\,\mathrm{Gyr}$) LMC flux boost ($1.3\times$). In all production cells, the sampling impact cylinder is fixed strictly to $b_{\max}(M)=5\,r_{s,\mathrm{VLII}}(M)$ independently of $A_r$ (preserving physical subhalo number density $dn/db$ as $A_r$ varies), while [run_static_control.py](file://run_static_control.py) explicitly isolates the effect of `StreamSculptor`'s $A_r$-shrinking cylinder `b_max = 5 A_r r_{s,VLII}`. We evaluate **both** candidate progenitor locations across static and evolved hosts: Nibauer+25 App. A (`GD1_PROG_P20`, $\phi_{1,\rm prog}=+20^\circ$) and `StreamSculptor`'s `GD1_progenitor.npy` (`GD1_PROG_M21`, $\phi_{1,\rm prog}=-21^\circ$, $t_{\rm diss}=-200\,\mathrm{Myr}$, plus $t_{\rm diss}=-500\,\mathrm{Myr}$ in `A3b_prog_m21`).

### 2.3 Exact 2D Impulse Kernels & Curvature-Exact Track-Relative Backward Adjoint

In [adjoint_engine.py](file://adjoint_engine.py), each subhalo flyby imparts the exact straight-line velocity impulse using closed-form Hernquist $f_{\rm 2D,Hern}(s)$ (verified to $<10^{-7}$ vs `scipy.integrate.quad`) or our $360\times 160$ log-bilinear Baltz+09 TNFW lookup table `f_2d_tnfw_lut_nb(s, tau)` (max relative error $4.24\times 10^{-4}$ vs `scipy.integrate.quad`). Linearizing the gauge-invariant track-relative residuals $r_v \equiv v_r - P_v(\phi_1)$ and $r_{\phi_2} \equiv \phi_2 - P_{\phi_2}(\phi_1)$,
$$\mathbf{J}_{r_v} = \mathbf{J}_{v_r} - P_v'(\phi_{1,0})\mathbf{J}_{\phi_1}, \qquad \mathbf{J}_{r_{\phi_2}} = \mathbf{J}_{\phi_2} - P_{\phi_2}'(\phi_{1,0})\mathbf{J}_{\phi_1},$$
eliminates quadratic curved-track bias $-\frac{1}{2}P_v''(\phi_{1,0})(\Delta\phi_1)^2$ identically to all orders in $\Delta\phi_1$. In Sec. 4.1 we verify `AdjTrack` directly against `StreamSculptor`-style 6D Cartesian linear perturbation (`Cart6`) and full simultaneous 6D nonlinear orbits.

### 2.4 Posterior Inference: Models I, II, II-Free & Exact Rao-Blackwellized Likelihood

For every cell we simulate stratified 8-half-decade encounter pools ($L_{\rm bin}=450$, 10 $\log_{10}A_r\in[-1,\log_{10}2]$ nodes) across five parameter configurations: `fixed_cdm` ($A_r=1$, $\mathrm{norm}=1$, $M_{\rm hm}=0$), `model1` (constant $A_r$, free $M_{\rm hm}$ & $\mathrm{norm}\sim\mathrm{LogU}[0.05, 3]$), `model1_cdm_shmf` (constant $A_r$, $M_{\rm hm}=0$), `model2` (Nibauer+26 Eq. 7 monotonic broken power-law: $M_{\rm hm}=0$, $a_1\sim U[\log_{10}0.1,\log_{10}2]$, $a_2\sim U[5,9]$, $\alpha_1\sim U[0,1]$, $\alpha_2\sim U[0,\alpha_1]$, clipped to $[0.1, 2.0]$), and `model2_free` (unrestricted per-decade $(A_{r,5},A_{r,6},A_{r,7},A_{r,8})\stackrel{\rm iid}{\sim}\mathrm{LogU}[0.1, 2.0]$). Realizations pass $|\Delta v_r|<30\,\mathrm{km\,s^{-1}}$, $\mathrm{rms}(\sigma_{\Delta\phi_2})<0.75^\circ$ (with sensitivity checks at $1.25^\circ$, $\mathrm{mid}$, and strict $\max<0.75^\circ$), and $N_b \ge 0.30\,N_{b,\rm unpert}$ ($N_b\ge 10$; plus literal $\min N/\max N \ge 0.30$). We evaluate exact $\epsilon\to 0$ Rao-Blackwellized likelihood weights $w_i = \frac{1}{6}\sum_{\pi\in S_3}\prod_{j=0}^2 P_j(\sigma_{\Delta v_r,\pi(j)}|D)$ alongside literal rejection ABC.

---

## 3. Exact Fig. 10 Posteriors (`D0_fig10`) & Homogeneous DESI DR2 Empirical Audit

In [prepare_desi_data.py](file://prepare_desi_data.py), we embed the exact marginal posterior histograms extracted directly from the vector curves of Nibauer et al. (2026) Fig. 10 (`D0_fig10`: normalized areas $1.0000$ in all three bins) alongside our Round-1 split-normal approximation (`D0_nib26`, retained solely for ablation transparency) and heteroscedastic Gaussian posteriors on the bundled 679-star DESI DR2 GD-1 catalog ([desi_dr2_gd1.csv](file://data/desi_dr2_gd1.csv), Jarvis+26 Zenodo 23599156), numerically marginalized over Nibauer+26's binary-star dispersion posterior ($\sigma_{\rm bin}=2.6^{+1.2}_{-1.4}\,\mathrm{km\,s^{-1}}$; plus $\sigma_{\rm bin}=0$ upper bounds `nobin`).

### Table 1: GD-1 Spatial Velocity-Dispersion Posteriors (`desi_audit.json`)

| Dataset / Selection Cut | $N$ in 3 bins | Bin 0 $[-60,-40]^\circ$ $\sigma_{\Delta v_r}$ [km/s] (`coc%`) | Bin 1 $[-40,-20]^\circ$ $\sigma_{\Delta v_r}$ [km/s] (`coc%`) | Bin 2 $[-20,0]^\circ$ $\sigma_{\Delta v_r}$ [km/s] (`coc%`) | Bin 1 $P(\sigma < 1.6)$ |
| :--- | :---: | :---: | :---: | :---: | :---: |
| **`D0_fig10`** (Nibauer+26 Fig. 10 exact histogram) | 160 | $1.68^{+1.28}_{-1.13}$ (—) | **$4.76^{+0.81}_{-1.11}$** (—) | $3.68^{+1.22}_{-1.81}$ (—) | **`0.0000`** (zero $<1.604$) |
| *`D0_nib26`* *(Round-1 split-normal approx.)* | *160* | *$1.82^{+1.14}_{-1.02}$ (—)* | *$4.48^{+0.86}_{-1.05}$ (—)* | *$3.36^{+1.36}_{-1.53}$ (—)* | *`0.0048` (`p(1.5)=0.0096`)* |
| **`D1_ap`** (DESI DR2 $|\Delta\phi_2|<0.75^\circ, |\Delta v|<30$) | 386 | $1.72^{+0.93}_{-1.11}$ (`3.2%`) | $4.24^{+0.92}_{-1.46}$ (**`18.3%`**) | $2.54^{+0.95}_{-1.49}$ (`14.6%`) | `0.0643` |
| **`D2_pm1`** (`D1_ap` + **velocity-blind** $|\Delta\mu_{\phi_1}|<1.0$) | 364 | $1.72^{+0.93}_{-1.11}$ (`3.2%`) | **$3.14^{+1.00}_{-1.64}$** (`9.5%`) | $2.04^{+0.95}_{-1.28}$ (`8.5%`) | `0.1724` |
| **`D3_pm2d`** (`D1_ap` + **velocity-blind** 2D PM $\chi^2_{\rm PM}<4$) | 344 | $1.68^{+0.92}_{-1.09}$ (`2.5%`) | **$2.92^{+1.02}_{-1.61}$** (`6.0%`) | $1.92^{+0.94}_{-1.22}$ (`4.5%`) | `0.2034` |
| **`D1_ap_nobin`** (`D1_ap`, $\sigma_{\rm bin}=0$ upper bound) | 386 | $2.89^{+0.37}_{-0.34}$ (`3.2%`) | $5.14^{+0.62}_{-0.54}$ (`18.3%`) | $3.75^{+0.35}_{-0.32}$ (`14.6%`) | `0.0000` |
| **`D2_pm1_nobin`** (`D2_pm1`, $\sigma_{\rm bin}=0$ upper bound) | 364 | $2.89^{+0.37}_{-0.34}$ (`3.2%`) | $4.25^{+0.56}_{-0.50}$ (`9.5%`) | $3.27^{+0.35}_{-0.31}$ (`8.5%`) | `0.0000` |

*Key empirical findings:* (1) `D0_fig10` reproduces Nibauer+26's reported $[1.7\pm 1.2,\; 4.8^{+0.7}_{-1.2},\; 3.7^{+1.2}_{-1.8}]\,\mathrm{km\,s^{-1}}$ and strictly excludes unheated CDM streams ($\sigma_{\max} < 1.60\,\mathrm{km\,s^{-1}}$), whereas legacy `D0_nib26` leaked nonzero Gaussian probability down to $\sigma=0$, admitting cold unheated realizations. (2) On DESI DR2 (`D1_ap`, Bin 1 $N=82$), Jarvis+26's **100% velocity-blind** proper-motion filter $|\Delta\mu_{\phi_1}|<1.0\,\mathrm{mas\,yr^{-1}}$ (`D2_pm1`) removes just **8 stars** (mean $P_{\rm coc} = 0.9234$, catching **6/12** $|\Delta v_r|>10\,\mathrm{km\,s^{-1}}$ outliers) and lowers peak dispersion by **$-1.10\,\mathrm{km\,s^{-1}}$ ($-26\%$)** to $3.14^{+1.00}_{-1.64}\,\mathrm{km\,s^{-1}}$ (`-0.89 km/s` even at $\sigma_{\rm bin}=0$).

---

## 4. Static Control Reproduction & One-Ingredient-at-a-Time Ablation

All diagnostics in this section are reproduced deterministically by [run_static_control.py](file://run_static_control.py) and stored in [static_control_ablation.json](file://data/static_control_ablation.json).

### 4.1 Track-Linearization Benchmark (Exact 6D NL vs. `AdjTrack` vs. `Cart6` vs. `Jv_raw`)

To verify whether track linearization contributed to the Round-1 static control mismatch, we compared three linear propagators—our curvature-exact track-relative adjoint (`AdjTrack`), exact 6D Cartesian linear perturbation (`Cart6`, matching `StreamSculptor`'s 6D linear map followed by nonlinear sky/polynomial projection), and naive curved-track `Jv_raw`—1-to-1 against full simultaneous 6D nonlinear orbit integration (`NL_exact`) across 20 identical multi-subhalo realizations (`H0`, 5 Gyr, $M_{\rm prog}=2\times 10^4\,M_\odot$, `p20`):
- **CDM ($A_r = 1.0$, `NL_exact` `max_vr q50/84 = [1.054, 1.219] km/s`):** `AdjTrack` achieves `med|Err| = 0.0307`, `p90 = 0.1353 km/s` (`bias = -0.0049`, `q50/84 = [1.073, 1.277]`), matching `Cart6` (`med|Err| = 0.0255`, `p90 = 0.1475 km/s`, `bias = -0.0070`, `q50/84 = [1.058, 1.244]`), whereas naive `Jv_raw` fails (`med|Err| = 0.0948`, `p90 = 0.8528 km/s`, fake `q84 = 2.649 km/s`).
- **Compact ($A_r = 0.25$, `NL_exact` `q50/84 = [1.128, 1.577] km/s`):** `AdjTrack` achieves `med|Err| = 0.0444`, `p90 = 0.2333 km/s` (`bias = +0.0114`, `q50/84 = [1.150, 1.455]`), again matching `Cart6` (`med|Err| = 0.0402`, `p90 = 0.2019 km/s`, `bias = +0.0036`, `q50/84 = [1.142, 1.681]`), versus naive `Jv_raw` (`med|Err| = 0.1273`, `p90 = 1.1011 km/s`, fake `q84 = 2.539 km/s`).

Thus track linearization is **not** responsible for the Round-1 static control failure: `AdjTrack` and `Cart6` agree closely with each other and with exact 6D nonlinear dynamics.

### 4.2 One-Ingredient-at-a-Time Static Control Ablation

Starting from `S0_A0_baseline` (`p20`, legacy `D0_nib26`, $A_r$-invariant $b_{\max}$, `AdjTrack`, segment length $l_{\rm seg}$, $\mathrm{norm}\in[0.05, 3]$, `rms < 0.75°`, relative survival cut, sequential Model II $\alpha$), we vary **one ingredient at a time** (`S1`–`S8`), then test calibrated `D0_fig10` combinations across `p20` (`C1`–`C3`) and `m21` (`C4`–`C7`, $t_{\rm diss}=-200\,\mathrm{Myr}$), using `L_per_bin=350`, `N_cdm=36k`, `N_pr=90k` per 6-model static ensemble.

### Table 2: Static Control Ablation vs. Nibauer+26 Published Targets (`static_control_ablation.json`)

| Config | Single Change / Combination | $\langle N_{\rm enc}\rangle$ | CDM `max_vr` q50/84/95 | $\mathrm{BF}_{\rm cmp/CDM}$ | **Model I** (CDM norm) $A_r$ q50 / q68 / q95 (`all95`) | **Model II** 68% LL $c_{-2}$ $[10^5, 10^6, 10^7]$ | **Model II** 95% LL $c_{-2}$ $[10^5, 10^6, 10^7]$ | `ESS2` |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| *Target (Nibauer+26)* | *Published static fit (`vlii_hern`)* | — | — | — | *`0.30` (`+0.3/-0.1`, `<1`)* | **`[422, 190, 90]`** | **`[115, 57, 27]`** | — |
| *VLII Prior-Only* | *Zero data (`model2` sequential)* | — | — | — | *`0.447 / 0.767 / 1.722`* | *`[360.9, 108.8, 36.2]`* | *`[66.6, 23.8, 11.7]`* | — |
| `S0_A0_baseline` | Round-1 static setup (`p20`, `D0_nib26`) | `52.6` | `1.36/1.55/1.75` | `1.18` | `0.41 / 0.70 / 1.66` (`1.71`) | `[373.6, 115.2, 38.5]` | `[68.7, 24.1, 11.7]` | `31851` |
| **`S1_only_D0_fig10`** | **ONLY replace `D0_nib26` $\to$ `D0_fig10`** | `52.6` | `1.36/1.55/1.75` | **`3.23`** | **`0.25 / 0.40 / 1.18`** (`1.27`) | **`[589.5, 221.1, 87.3]`** | **`[122.9, 50.4, 19.2]`** | `2472` |
| `S2_only_prog_m21` | ONLY move progenitor to `m21` (`D0_nib26`) | `56.5` | `1.20/1.28/1.41` | `2.30` | `0.26 / 0.45 / 1.50` (`1.58`) | `[495.6, 167.1, 59.3]` | `[81.4, 28.5, 11.7]` | `9345` |
| `S3_only_norm_1e-3` | ONLY widen `norm` $\in [10^{-3}, 3]$ (`D0_nib26`) | `52.6` | `1.36/1.55/1.75` | `1.13` | `0.41 / 0.69 / 1.69` (`1.72`) | `[374.5, 114.1, 37.8]` | `[67.6, 24.0, 11.7]` | `36017` |
| `S4_only_shrink_b` | ONLY shrink $b_{\max}=5 A_r r_{s,\rm VLII}$ (`D0_nib26`) | `52.6` | `1.36/1.55/1.75` | `0.80` | `0.51 / 0.79 / 1.70` (`1.73`) | `[364.2, 110.8, 37.1]` | `[67.6, 23.9, 11.7]` | `19553` |
| `S5_only_l_full` | ONLY scale rate to full stream $l_{\rm full}$ (`D0_nib26`) | `116.7` | `1.43/1.73/2.07` | `1.00` | `0.43 / 0.75 / 1.71` (`1.73`) | `[361.0, 108.7, 36.1]` | `[66.2, 23.6, 11.7]` | `22414` |
| `S6_only_Jv_raw` | ONLY use naive curved-track `Jv_raw` (`D0_nib26`) | `52.6` | `1.47/2.27/3.91` | `1.35` | `0.38 / 0.61 / 1.59` (`1.65`) | `[461.0, 145.5, 50.1]` | `[77.2, 28.0, 11.7]` | `12329` |
| `S7_only_lit_cuts` | ONLY strict `max_w<0.75°` + literal cnt (`D0_nib26`) | `52.6` | `1.36/1.55/1.75` | `1.19` | `0.39 / 0.68 / 1.68` (`1.72`) | `[375.4, 115.9, 38.7]` | `[69.3, 24.4, 11.7]` | `9952` |
| `S8_only_tri_alpha` | ONLY triangle-uniform $\alpha_2\le\alpha_1$ (`D0_nib26`) | `52.6` | `1.36/1.55/1.75` | `1.18` | `0.41 / 0.70 / 1.66` (`1.71`) | `[589.5, 149.6, 37.8]` | `[98.9, 23.0, 11.7]` | `32423` |
| `C1_p20_fig10_norm` | `p20` + `D0_fig10` + `norm[1e-3,3]` + lit. cnt | `52.6` | `1.36/1.55/1.75` | `3.12` | `0.27 / 0.40 / 1.18` (`1.19`) | `[589.5, 247.5, 93.0]` | `[138.0, 56.4, 22.5]` | `896` |
| **`C2_p20_fig10_shrk`** | `C1` + `StreamSculptor` shrinking $b_{\max}$ | `52.6` | `1.36/1.55/1.75` | **`3.65`** | **`0.29 / 0.42 / 0.92`** (**`0.99`**) | **`[589.5, 253.0, 96.0]`** | **`[159.3, 76.9, 33.1]`** | `898` |
| `C3_p20_fig10_sh_lf` | `C2` + full stream length $l_{\rm full}$ | `116.7` | `1.43/1.73/2.07` | `1.08` | `0.43 / 0.57 / 1.19` (`1.23`) | `[480.1, 173.3, 68.1]` | `[109.1, 47.0, 19.5]` | `1239` |
| **`C4_m21_fig10_prod`** | **`m21` + `D0_fig10` (clean production physics)** | `56.5` | `1.20/1.28/1.41` | **`11.05`** | **`0.18 / 0.24 / 0.66`** (**`0.70`**) | **`[589.5, 379.8, 171.5]`** | **`[239.2, 118.2, 59.0]`** | `804` |
| `C5_m21_fig10_norm` | `m21` + `D0_fig10` + `norm[1e-3,3]` + lit. cnt | `56.5` | `1.20/1.28/1.41` | `13.07` | `0.17 / 0.23 / 0.53` (`0.60`) | `[589.5, 369.8, 170.6]` | `[233.0, 120.8, 60.5]` | `418` |
| `C6_m21_fig10_shrk` | `C5` + `StreamSculptor` shrinking $b_{\max}$ | `56.5` | `1.20/1.28/1.41` | `34.75` | `0.17 / 0.21 / 0.46` (`0.50`) | `[589.5, 401.0, 210.3]` | `[316.8, 162.0, 85.8]` | `1137` |
| `C7_m21_fig10_sh_lf` | `C6` + full stream length $l_{\rm full}$ | `83.3` | `1.20/1.30/1.48` | `33.47` | `0.18 / 0.23 / 0.53` (`0.53`) | `[589.5, 401.0, 181.2]` | `[304.6, 148.5, 76.3]` | `1342` |

**Diagnosis summary:** Changing *only* `D0_nib26` $\to$ `D0_fig10` (`S1_only_D0_fig10`) lifts Model II 68% lower limits from `[373.6, 115.2, 38.5]` to **`[589.5, 221.1, 87.3]`** (and `[589.5, 235.6, 89.6]` in full `A0_baseline`), passing the static control cleanly with zero unphysical modifications. Every other ingredient changed alone on `D0_nib26` leaves Model II at $10^7\,M_\odot$ pinned to `36.1–38.7` (except `S2_only_prog_m21` at `59.3` and faulty `S6_only_Jv_raw` at `50.1`). Adding `StreamSculptor`'s $A_r$-shrinking impact cylinder (`C2_p20_fig10_shrk`, reflecting `perturbedstream.py` where `b_high = b_max_fac * r_s_vals` shrinks with $A_r$ at fixed $N_{\rm enc}$) further tightens the `p20` Model I 95% upper bound below `1.0` (`0.92` at CDM norm) and brackets Nibauer+26's 95% Model II limits (`[159.3, 76.9, 33.1]` vs `[115, 57, 27]`). Moving the progenitor inside the stream to `m21` (`C4_m21_fig10_prod`) produces an even stronger static preference (`BF = 11.05`, Model II `[589.5, 379.8, 171.5]`), because central-bin stars are younger and colder in CDM (`max_vr q95 = 1.41` vs `1.75 km/s`). We retain strictly $A_r$-invariant $b_{\max}$ and curvature-exact `AdjTrack` in all production runs below, evaluating **both** `p20` and `m21` on `D0_fig10` and DESI DR2.

---

## 5. Calibrated 24-Cell Factorial Ablation (`p20` & `m21`) & Model II Prior Audit

### 5.1 Prior-Only Baselines (`Model I`, `Model II` Sequential & Triangle-Uniform, `Model II-Free`)

### Table 3: Exact Prior-Only Baselines (`N = 400,000` Draws, Zero Data; `ablation_results.json`)

| Reference Profile | Prior Model | Ref. CDM $c_{-2}$ $[10^5, 10^6, 10^7]$ | Frac. on $A_r=0.1$ Floor ($10^5 / 10^6$) | Prior $A_{r,68}$ $[10^5, 10^6, 10^7]$ | Prior-Only $c_{-2}$ 68% LL $[10^5, 10^6, 10^7]$ | Prior-Only $c_{-2}$ 95% LL $[10^5, 10^6, 10^7]$ |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: |
| `vlii_hern` | `Model I` / `Model II-Free` | `[57.1, 38.3, 25.5]` | `0.2% / 0.2%` | `[0.767, 0.767, 0.767]` | `[75.1, 50.5, 33.8]` | `[32.4, 21.4, 13.9]` |
| `vlii_hern` | **`Model II` (Eq. 7 seq.)** | `[57.1, 38.3, 25.5]` | **`57.3% / 37.0%`** | **`[0.163, 0.364, 0.718]`** | **`[360.9, 108.8, 36.2]`** | **`[66.6, 23.8, 11.7]`** |
| `vlii_hern` | `Model II` (triangle-unif.) | `[57.1, 38.3, 25.5]` | `71.2% / 47.3%` | `[0.100, 0.279, 0.733]` | `[589.5, 142.2, 35.5]` | `[96.1, 22.6, 11.7]` |
| `ch26_hern` | `Model I` / `Model II-Free` | `[73.2, 62.5, 53.4]` | `0.2% / 0.2%` | `[0.768, 0.768, 0.768]` | `[95.8, 81.9, 70.1]` | `[41.8, 35.7, 30.4]` |
| `ch26_hern` | **`Model II` (Eq. 7 seq.)** | `[73.2, 62.5, 53.4]` | `57.5% / 37.1%` | `[0.161, 0.360, 0.715]` | `[462.4, 176.4, 75.3]` | `[85.3, 39.4, 25.9]` |
| `ch26_tnfw` | `Model I` / `Model II-Free` | **`[32.8, 28.2, 24.3]`** | `0.2% / 0.2%` | `[0.767, 0.767, 0.767]` | `[43.9, 38.1, 33.1]` | `[20.0, 16.8, 14.2]` |
| `ch26_tnfw` | **`Model II` (Eq. 7 seq.)** | **`[32.8, 28.2, 24.3]`** | **`57.4% / 37.1%`** | **`[0.163, 0.363, 0.716]`** | **`[216.0, 82.8, 35.9]`** | **`[38.6, 18.3, 12.5]`** |
| `ch26_tnfw` | `Model II` (triangle-unif.) | `[32.8, 28.2, 24.3]` | `71.1% / 47.3%` | `[0.100, 0.280, 0.732]` | `[351.2, 107.5, 35.1]` | `[58.4, 17.5, 12.5]` |

Because **Model II** enforces monotonic steepening toward lower mass ($\alpha_1\ge\alpha_2\ge 0$), $57.3\%$ of sequential draws ($71.2\%$ triangle-uniform) at $10^5\,M_\odot$ saturate on the $A_r=0.1$ floor before conditioning on any data. Crucially, our static control demonstrates **both** halves of the truth: on `D0_fig10`, static GD-1 genuinely drives **Model II** *above* its prior floor (`[589.5, 235.6, 89.6]` vs `[360.9, 108.8, 36.2]` at `p20`; `[589.5, 366.9, 168.0]` at `m21`), yet **Model II-Free** (`A_{r,68} = [0.78, 0.77, 0.64, 0.60]` at `p20`; `[0.79, 0.78, 0.64, 0.35]` at `m21`) and our per-decade variance decomposition (Sec. 6.3, $\sim 90\%$ of heating from $M\ge 10^7\,M_\odot$) prove that the data's direct leverage sits at $M \ge 10^7\,M_\odot$, with Model II's stringent $10^5\text{--}10^6\,M_\odot$ lower limits extrapolated downward via $\alpha_1\ge\alpha_2\ge 0$.

### 5.2 Complete 24-Cell Factorial Ablation (`p20` Blocks 1–3 and `m21` Block 4)

### Table 4: Complete 24-Cell Factorial Ablation on Calibrated `D0_fig10` and Cocoon-Cleaned DESI DR2 `D2_pm1` (`ablation_results.json`)

| Cell | Physics Configuration (`ref_profile`, $\langle N_{\rm enc}\rangle$) | Pure CDM `max_vr` q50 / q84 / q95 (`rms_w` q50/84) | $P(\max\sigma_v>3.6 \wedge w<0.75^\circ)$ | `D0_fig10` $\mathrm{BF}$ (`w<1.25`) | `D0_fig10` **Model I** $A_r$ q50 / q68 / q95 (CDM norm) | `D0_fig10` **M2F** $A_{r,68}$ $[10^5,10^6,10^7,10^8]$ | `D2_pm1` $\mathrm{BF}$ | `D2_pm1` **Model I** $A_r$ q50 / q68 / q95 (CDM norm) |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`A0_baseline`** | `H0`, `vlii_hern`, `p20`, 3.5–8 Gyr (`52.6`) | `1.37 / 1.56 / 1.75` (`0.60/0.65`) | `0.0003` | **`2.46`** (`3.76`) | **`0.268 / 0.439 / 1.232`** | `[0.78,0.77,0.64,0.60]` | `0.76` | `0.531 / 0.884 / 1.771` |
| **`A1a_ch26_hern`** | `p20` + Ch26 stripped Hern, $\sigma=0$ (`52.6`) | `1.42 / 1.79 / 2.40` (`0.61/0.71`) | `0.0023` | `1.63` (`2.11`) | `0.322 / 0.547 / 1.572` | `[0.77,0.75,0.71,0.69]` | `0.83` | `0.512 / 0.864 / 1.770` |
| **`A1b_ch26_hern_scat`** | `p20` + Ch26 scatter $\sigma_{\ln r}=0.4$ (`52.6`) | `1.42 / 1.79 / 2.49` (`0.61/0.71`) | `0.0024` | `1.52` (`2.08`) | `0.358 / 0.605 / 1.494` | `[0.80,0.72,0.71,0.68]` | `0.81` | `0.521 / 0.887 / 1.790` |
| **`A1c_ch26_tnfw_nodisk`** | `p20` + Exact Baltz+09 TNFW (`52.6`) | `1.43 / 1.80 / 2.44` (`0.61/0.72`) | `0.0019` | `1.53` (`2.13`) | `0.342 / 0.541 / 1.481` | `[0.79,0.75,0.65,0.72]` | `0.79` | `0.526 / 0.878 / 1.758` |
| **`A1d_ch26_tnfw_disk70`** | `p20` + Ch26 disk depletion `0.70` (`36.9`) | `1.39 / 1.66 / 2.18` (`0.60/0.68`) | `0.0013` | `1.79` (`2.34`) | `0.308 / 0.504 / 1.468` | `[0.76,0.73,0.72,0.68]` | `0.85` | `0.498 / 0.857 / 1.759` |
| **`A2a_H1_static_rate`** | `H1` growing MW+LMC, static rate (`50.4`) | `1.66 / 1.87 / 2.12` (`0.67/0.72`) | `0.0001` | `0.97` (`1.59`) | `0.443 / 0.739 / 1.679` | `[0.77,0.77,0.78,0.78]` | `0.70` | `0.546 / 0.909 / 1.761` |
| **`A2c_H1_evol_g150`** | `H1` + $\gamma=0.15$, LMC `1.15` (`75.5`) | `1.68 / 1.94 / 2.35` (`0.68/0.76`) | `0.0000` | `0.88` (`1.66`) | `0.491 / 0.835 / 1.744` | `[0.76,0.77,0.80,0.78]` | `0.59` | `0.632 / 1.003 / 1.803` |
| **`A2b_H1_evol_g259`** | `H1` + $\gamma=0.259$, LMC `1.3` (`105.2`) | `1.71 / 2.04 / 2.57` (`0.69/0.80`) | `0.0001` | `0.80` (`1.47`) | `0.506 / 0.850 / 1.747` | `[0.77,0.77,0.79,0.80]` | `0.53` | `0.662 / 1.039 / 1.822` |
| **`A2d_H2_triax_evol`** | `H2` triaxial + $\gamma=0.259$, 5–10 Gyr (`173.7`) | `2.47 / 3.18 / 4.26` (`0.76/0.97`) | `0.0008` | `0.47` (`0.90`) | `0.736 / 1.077 / 1.838` | `[0.77,0.78,0.84,0.85]` | `0.37` | `0.838 / 1.193 / 1.855` |
| **`A3a_old_10_12`** | `H0`, `vlii_hern`, `p20`, 3.5–12 Gyr (`74.9`) | `1.32 / 1.56 / 1.80` (`0.58/0.65`) | `0.0003` | `3.37` (`4.31`) | `0.240 / 0.369 / 1.153` | `[0.74,0.73,0.60,0.53]` | `0.73` | `0.546 / 0.894 / 1.762` |
| **`A3b_prog_m21`** | `H0`, `vlii_hern`, `m21` $t_d=-500$, 5–8 Gyr (`66.3`) | `1.09 / 1.24 / 1.33` (`0.41/0.45`) | `0.0015` | `16.23` (`20.32`) | `0.179 / 0.240 / 0.621` | `[0.76,0.70,0.60,0.30]` | `1.00` | `0.457 / 0.767 / 1.704` |
| **`A4a_spur_cdm`** | `A0` + 1 stripped-CDM spur (`52.6`) | `1.38 / 1.59 / 1.80` (`0.60/0.66`) | `0.0005` | `2.34` (`3.47`) | `0.289 / 0.466 / 1.321` | `[0.76,0.70,0.66,0.63]` | `0.78` | `0.522 / 0.877 / 1.776` |
| **`A4b_spur_bonaca`** | `A0` + 1 Bonaca-compact spur (`52.6`) | `1.50 / 1.96 / 2.68` (`0.63/0.76`) | `0.0048` | `1.25` (`1.54`) | `0.397 / 0.642 / 1.630` | `[0.76,0.75,0.72,0.74]` | `0.78` | `0.535 / 0.888 / 1.777` |
| **`J1b_joint_ages3p5_8`** | **`p20` Evolved CDM (`H1`, TNFW d70, $\gamma=0.259$, 3.5–8)** (`73.6`) | **`1.78 / 2.42 / 3.53`** (`0.70/0.92`) | `0.0020` | **`0.91`** (`1.33`) | **`0.490 / 0.775 / 1.735`** | `[0.75,0.78,0.79,0.74]` | **`0.67`** | **`0.595 / 0.971 / 1.800`** |
| **`J2_joint_conservative`** | **`p20` Conservative ($\gamma=0.15$, no LMC, 3.5–10)** (`63.9`) | **`1.75 / 2.43 / 3.63`** (`0.69/0.91`) | `0.0028` | **`0.97`** (`1.42`) | **`0.466 / 0.755 / 1.740`** | `[0.76,0.77,0.77,0.78]` | **`0.72`** | **`0.562 / 0.932 / 1.782`** |
| **`J1_joint_evolved_cdm`** | `p20` Full Evolved CDM (`H1`, 3.5–12 Gyr) (`132.0`) | `1.96 / 3.81 / 6.40` (`0.74/1.35`) | `0.0053` | `1.17` (`1.36`) | `0.418 / 0.703 / 1.729` | `[0.77,0.79,0.79,0.77]` | `0.67` | `0.590 / 0.983 / 1.812` |
| **`J3_joint_triax`** | **`p20` Triaxial Evolved CDM (`H2`, 5–10 Gyr)** (`121.6`) | **`2.64 / 4.00 / 5.94`** (`0.80/1.21`) | **`0.0071`** | **`0.59`** (`0.89`) | **`0.631 / 1.040 / 1.833`** | `[0.77,0.79,0.83,0.79]` | **`0.53`** | **`0.701 / 1.111 / 1.850`** |
| **`J4a_joint_spur_cdm`** | `J1` + 1 stripped-CDM spur (`132.0`) | `1.98 / 3.83 / 6.45` (`0.75/1.35`) | `0.0054` | `1.03` (`1.34`) | `0.431 / 0.762 / 1.717` | `[0.75,0.77,0.78,0.76]` | `0.64` | `0.601 / 0.988 / 1.812` |
| **`J4b_joint_spur_bonaca`** | `J1` + 1 Bonaca-compact spur (`132.0`) | `2.22 / 4.29 / 6.78` (`0.82/1.49`) | `0.0080` | `0.98` (`1.24`) | `0.445 / 0.759 / 1.714` | `[0.77,0.77,0.78,0.77]` | `0.65` | `0.597 / 0.976 / 1.822` |
| **`M0_m21_baseline`** | **`m21` Static Control (`H0`, `vlii_hern`, 3.5–8)** (`56.5`) | `1.20 / 1.28 / 1.43` (`0.38/0.40`) | `0.0008` | **`11.26`** (`14.30`) | **`0.177 / 0.253 / 0.661`** | `[0.79,0.78,0.64,0.35]` | `1.01` | `0.445 / 0.759 / 1.715` |
| **`M1_m21_ch26_tnfw_d70`** | `m21` Static + Ch26 TNFW d70 (`39.6`) | `1.21 / 1.34 / 1.79` (`0.39/0.42`) | `0.0030` | `4.44` (`4.75`) | `0.280 / 0.386 / 1.027` | `[0.77,0.74,0.64,0.46]` | `0.98` | `0.452 / 0.761 / 1.712` |
| **`M2_m21_J1b_ages3p5_8`** | **`m21` Evolved CDM (`H1`, TNFW d70, $\gamma=0.259$, 3.5–8)** (`81.4`) | `1.19 / 1.51 / 2.16` (`0.38/0.45`) | `0.0050` | **`3.98`** (`5.11`) | **`0.242 / 0.371 / 1.008`** | `[0.75,0.74,0.60,0.48]` | **`0.96`** | **`0.452 / 0.779 / 1.695`** |
| **`M3_m21_J2_conservative`** | **`m21` Conservative ($\gamma=0.15$, no LMC, 3.5–10)** (`70.5`) | `1.18 / 1.43 / 2.09` (`0.38/0.42`) | `0.0065` | **`4.21`** (`4.92`) | **`0.233 / 0.361 / 0.949`** | `[0.75,0.71,0.56,0.50]` | **`0.99`** | **`0.441 / 0.750 / 1.696`** |
| **`M4_m21_J3_triax`** | **`m21` Triaxial Evolved CDM (`H2`, 5–10 Gyr)** (`134.0`) | `1.41 / 1.78 / 2.62` (`0.40/0.46`) | `0.0081` | **`3.93`** (`3.90`) | **`0.244 / 0.351 / 1.037`** | `[0.77,0.74,0.60,0.50]` | **`0.98`** | **`0.462 / 0.777 / 1.726`** |

### 5.3 Like-with-Like Residual $c_{-2}(M_{200})$ Constraints (Model II vs. Prior Floor & Model I Labeled Explicitly)

### Table 5: Like-with-Like **Model II**, **Model II-Free**, and **Model I** $c_{-2}$ Lower Limits at $M_{200} = [10^5, 10^6, 10^7]\,M_\odot$ (`ablation_results.json`)

| Cell & Dataset | Reference Profile CDM $c_{-2}$ | **Model II** Native $c_{-2}$ 68% (95%) LL | **Model II** vs. Prior Floor? | **Model II-Free** Native $c_{-2}$ 68% (95%) LL | **Model I** (Single $A_r$, CDM norm) $A_{r,68}$ / $A_{r,95}$ | **Model I** Equiv.-Hernquist $c_{-2}$ 68% (95%) LL |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| *Nibauer+26 Published* | `vlii_hern` `[57.1, 38.3, 25.5]` | **`[422, 190, 90]`** (`[115, 57, 27]`) | **Above** (`[360.9, 108.8, 36.2]`) | — | `~0.30 (+0.3/-0.1)` | — |
| **`A0_baseline`** (`p20`, `D0_fig10`) | `vlii_hern` `[57.1, 38.3, 25.5]` | **`[589.5, 235.6, 89.6]`** (`[107.7, 47.1, 19.1]`) | **Above** prior | `[73.6, 50.5, 41.0]` (`[31.6, 21.7, 14.6]`) | `0.439 / 1.232` | `[132.9, 89.9, 60.6]` (`[46.0, 30.7, 20.3]`) |
| **`A1d_ch26_tnfw_disk70`** (`p20`, `D0_fig10`) | `ch26_tnfw` `[32.8, 28.2, 24.3]` | `[296.9, 129.6, 59.1]` (`[49.7, 23.8, 12.7]`) | **Above** (`[216.0, 82.8, 35.9]`) | `[44.6, 40.7, 35.7]` (`[19.8, 16.8, 14.4]`) | `0.504 / 1.468` | `[146.9, 125.8, 107.6]` (`[49.4, 42.1, 35.9]`) |
| **`A4b_spur_bonaca`** (`p20`, `D0_fig10`) | `vlii_hern` `[57.1, 38.3, 25.5]` | `[409.2, 128.9, 43.0]` (`[73.3, 25.5, 11.7]`) | Mildly above prior | `[75.8, 51.4, 36.0]` (`[32.8, 21.6, 14.2]`) | `0.642 / 1.630` | `[90.1, 60.7, 40.7]` (`[34.3, 22.7, 14.8]`) |
| **`J1b_joint_ages3p5_8`** (`p20`, `D0_fig10`) | `ch26_tnfw` `[32.8, 28.2, 24.3]` | **`[209.3, 80.5, 34.3]`** (`[36.8, 17.8, 12.5]`) | **Below prior** | `[45.1, 37.6, 32.0]` (`[20.1, 16.7, 14.1]`) | `0.775 / 1.735` | `[94.8, 81.1, 69.4]` (`[41.5, 35.4, 30.1]`) |
| **`J1b_joint_ages3p5_8`** (`p20`, `D2_pm1`) | `ch26_tnfw` `[32.8, 28.2, 24.3]` | **`[193.0, 71.6, 29.8]`** (`[35.9, 17.5, 12.5]`) | **Below prior** | `[44.1, 37.7, 30.9]` (`[20.0, 16.8, 14.0]`) | `0.971 / 1.800` | `[75.4, 64.4, 55.0]` (`[40.0, 34.0, 29.0]`) |
| **`J2_joint_conservative`** (`p20`, `D0_fig10`) | `ch26_tnfw` `[32.8, 28.2, 24.3]` | **`[214.6, 82.0, 35.2]`** (`[37.8, 18.2, 12.5]`) | **Below prior** | `[44.6, 38.0, 33.0]` (`[20.0, 16.8, 14.2]`) | `0.755 / 1.740` | `[97.4, 83.3, 71.3]` (`[41.4, 35.3, 30.0]`) |
| **`J2_joint_conservative`** (`p20`, `D2_pm1`) | `ch26_tnfw` `[32.8, 28.2, 24.3]` | **`[193.4, 72.4, 30.0]`** (`[35.7, 17.2, 12.5]`) | **Below prior** | `[43.8, 37.7, 31.4]` (`[19.9, 16.9, 14.1]`) | `0.932 / 1.782` | `[78.6, 67.2, 57.4]` (`[40.4, 34.4, 29.3]`) |
| **`J1_joint_evolved_cdm`** (`p20`, `D0_fig10`) | `ch26_tnfw` `[32.8, 28.2, 24.3]` | `[216.3, 80.6, 34.6]` (`[37.9, 17.8, 12.5]`) | **At/below prior** | `[43.7, 37.0, 32.1]` (`[20.1, 16.7, 14.2]`) | `0.703 / 1.729` | `[104.8, 89.7, 76.7]` (`[41.7, 35.5, 30.2]`) |
| **`J1_joint_evolved_cdm`** (`p20`, `D2_pm1`) | `ch26_tnfw` `[32.8, 28.2, 24.3]` | **`[188.0, 69.7, 29.0]`** (`[35.4, 17.2, 12.5]`) | **Below prior** | `[43.8, 37.3, 30.8]` (`[20.0, 16.8, 14.0]`) | `0.983 / 1.812` | `[74.5, 63.7, 54.4]` (`[39.7, 33.8, 28.8]`) |
| **`J3_joint_triax`** (`p20`, `D0_fig10`) | `ch26_tnfw` `[32.8, 28.2, 24.3]` | **`[188.0, 69.6, 28.8]`** (`[35.6, 17.1, 12.5]`) | **Below prior** | `[43.5, 37.0, 29.9]` (`[19.9, 16.8, 13.9]`) | `1.040 / 1.833` | `[70.3, 60.1, 51.3]` (`[39.2, 33.4, 28.4]`) |
| **`J3_joint_triax`** (`p20`, `D2_pm1`) | `ch26_tnfw` `[32.8, 28.2, 24.3]` | **`[181.1, 67.3, 27.6]`** (`[34.8, 16.9, 12.5]`) | **Below prior** | `[43.2, 37.2, 30.0]` (`[19.9, 16.8, 13.9]`) | `1.111 / 1.850` | `[65.7, 56.1, 47.9]` (`[38.8, 33.1, 28.2]`) |
| **`M0_m21_baseline`** (`m21`, `D0_fig10`) | `vlii_hern` `[57.1, 38.3, 25.5]` | **`[589.5, 366.9, 168.0]`** (`[238.3, 107.6, 56.2]`) | **Far above prior** | `[73.2, 49.7, 40.9]` (`[32.5, 21.1, 14.5]`) | `0.253 / 0.661` | `[232.0, 157.4, 106.6]` (`[87.5, 59.0, 39.6]`) |
| **`M1_m21_ch26_tnfw_d70`** (`m21`, `D0_fig10`) | `ch26_tnfw` `[32.8, 28.2, 24.3]` | `[351.2, 201.6, 107.6]` (`[89.2, 48.1, 22.1]`) | **Above prior** | `[43.4, 39.6, 40.5]` (`[19.8, 16.8, 14.2]`) | `0.386 / 1.027` | `[191.9, 164.4, 140.7]` (`[71.2, 60.9, 52.0]`) |
| **`M2_m21_J1b_ages3p5_8`** (`m21`, `D0_fig10`) | `ch26_tnfw` `[32.8, 28.2, 24.3]` | **`[351.2, 215.2, 115.4]`** (`[88.3, 53.0, 28.6]`) | **Above prior** | `[45.4, 39.7, 42.9]` (`[20.1, 16.6, 14.5]`) | `0.371 / 1.008` | `[199.8, 171.1, 146.5]` (`[72.6, 62.1, 53.0]`) |
| **`M3_m21_J2_conservative`** (`m21`, `D0_fig10`) | `ch26_tnfw` `[32.8, 28.2, 24.3]` | **`[351.2, 227.6, 119.5]`** (`[92.7, 53.6, 30.2]`) | **Above prior** | `[45.1, 41.7, 46.2]` (`[20.2, 17.0, 15.1]`) | `0.361 / 0.949` | `[205.5, 176.0, 150.7]` (`[77.2, 66.0, 56.4]`) |
| **`M4_m21_J3_triax`** (`m21`, `D0_fig10`) | `ch26_tnfw` `[32.8, 28.2, 24.3]` | **`[351.2, 217.3, 116.3]`** (`[86.7, 49.4, 26.0]`) | **Above prior** | `[43.9, 39.8, 43.0]` (`[19.9, 16.9, 14.6]`) | `0.351 / 1.037` | `[211.6, 181.3, 155.3]` (`[70.6, 60.3, 51.5]`) |
| **`M2_m21_J1b_ages3p5_8`** (`m21`, `D2_pm1`) | `ch26_tnfw` `[32.8, 28.2, 24.3]` | **`[218.7, 83.8, 36.1]`** (`[38.8, 18.3, 12.5]`) | **At prior floor** | `[44.5, 38.1, 33.4]` (`[20.0, 16.8, 14.2]`) | `0.779 / 1.695` | `[94.4, 80.7, 69.0]` (`[42.5, 36.2, 30.9]`) |
| **`M3_m21_J2_conservative`** (`m21`, `D2_pm1`) | `ch26_tnfw` `[32.8, 28.2, 24.3]` | **`[219.1, 85.1, 36.9]`** (`[38.5, 18.3, 12.5]`) | **At prior floor** | `[43.8, 38.6, 33.3]` (`[20.0, 16.8, 14.2]`) | `0.750 / 1.696` | `[98.1, 83.9, 71.7]` (`[42.5, 36.2, 30.8]`) |
| **`M4_m21_J3_triax`** (`m21`, `D2_pm1`) | `ch26_tnfw` `[32.8, 28.2, 24.3]` | **`[218.1, 83.4, 36.0]`** (`[38.1, 18.3, 12.5]`) | **At prior floor** | `[43.8, 38.1, 33.5]` (`[20.0, 16.8, 14.2]`) | `0.777 / 1.726` | `[94.6, 80.9, 69.2]` (`[41.7, 35.6, 30.3]`) |
| *Prior-Only Floor* (`ch26_tnfw` / `ch26_hern`) | `[32.8, 28.2, 24.3]` / `[73.2, 62.5, 53.4]` | *`[216.0, 82.8, 35.9]` (`[38.6, 18.3, 12.5]`)* | *Zero data* | *`[43.8, 38.2, 33.1]` (`[20.0, 16.8, 14.2]`)* | *`0.767 / 1.722`* | *`[95.8, 81.9, 70.1]` (`[41.8, 35.7, 30.4]`)* |

*Zero-binary ($\sigma_{\rm bin}=0$) stress test (`D1_ap_nobin` / `D2_pm1_nobin`):* Without binary-star velocity subtraction, static unstripped baselines fail completely (`A0_baseline`: `D1_ap_nobin` $\mathrm{BF}=2.74\times 10^{10}$, `D2_pm1_nobin` $\mathrm{BF}=1.37\times 10^4$; `M0_m21_baseline`: $\mathrm{BF}=5.36\times 10^{21}$ / $2.75\times 10^{13}$). Evolved CDM + velocity-blind cocoon cleaning (`D2_pm1_nobin`) collapses `BF` to `1.44` (`J2`), `2.14` (`J3`), `2.23` (`J4b`), `3.61` (`J4a`), `4.16` (`J1`), and `21.0` (`J1b`) at `p20` (and `7.54` in `M3_m21_J2`, `22.8` in `M4_m21_J3`, `36.5` in `M2_m21_J1b` at `m21`), while still leaving a real compactness preference if binaries contributed zero dispersion.

### 5.4 Age-Heating Calibration Against Carlberg+26 (`arXiv:2606.15863`)

### Table 6: Pure-CDM Adjoint Age-Heating Curve (`p20`, $M_{\rm prog}=2\times 10^4\,M_\odot$; `ablation_results.json`, Calibrated by 6D NL in Table 7)

| Dynamical Age [Gyr] | Static `H0` VLII (`N_enc`) `mid_vr` q50/84/95 [km/s] | Static `H0` Ch26 TNFW d70 (`N_enc`) `mid_vr` q50/84/95 [km/s] | Evolving `H1` Ch26 TNFW d70 $\gamma=0.259$ (`N_enc`) **Adjoint** `mid_vr` q50/84/95 [km/s] | Evolving `H1` **Adjoint** `max_vr` q50/84/95 [km/s] | **Direct 6D NL Calibration** `mid_vr` / `max_vr` q50–q84 [km/s] (Table 7) |
| :---: | :---: | :---: | :---: | :---: | :---: |
| `3.5` | `27.1`: `0.94 / 1.01 / 1.10` | `18.9`: `0.93 / 1.01 / 1.16` | `35.0`: `1.06 / 1.22 / 1.51` | `1.27 / 1.49 / 1.86` | — *(low-$N$ linear regime)* |
| `5.0` | `49.5`: `0.91 / 1.05 / 1.22` | `34.7`: `0.92 / 1.13 / 1.50` | `61.6`: `1.28 / 1.85 / 2.73` | `1.55 / 2.27 / 3.31` | **`[1.13, 1.69]` / `[1.43, 2.09]`** (`bias +0.045`) |
| `8.0` | `79.0`: `1.04 / 1.30 / 1.63` | `55.3`: `1.07 / 1.44 / 2.08` | `124.7`: `1.73 / 2.78 / 4.58` | `2.11 / 3.36 / 5.49` | **`[1.76, 2.21]` / `[1.91, 2.69]`** (`bias +0.026`) |
| `10.0` | `99.0`: `1.06 / 1.30 / 1.63` | `69.3`: `1.13 / 1.57 / 2.18` | `185.1`: `2.47 / 4.09 / 5.69` | `3.05 / 4.96 / 6.81` | **`[1.72, 2.65]` / `[2.13, 3.79]`** *(moderate `+0.422` bias)* |
| `12.0` | `118.7`: `1.03 / 1.32 / 1.77` | `83.1`: `1.12 / 1.61 / 2.37` | `256.4`: `5.02 / 6.99 / 8.69`\* | `5.73 / 7.75 / 9.59`\* | **`[1.88, 2.74]` / `[2.26, 2.77]`** *(linear breakdown `+3.19`; unpert wrap `3.07`)* |

Under static potentials, GD-1 remains cold ($<2.4\,\mathrm{km\,s^{-1}}$ at 95% CL) even at 12 Gyr. Under evolving `H1` + $\gamma=0.259\,\mathrm{Gyr}^{-1}$ + stripped TNFW, the curvature-exact adjoint matches full 6D nonlinear integration accurately through `5–8 Gyr` (`bias <= +0.045 km/s`), reaching `max q84 = 2.69 km/s` in exact 6D NL at `8 Gyr` (and **`5.01 km/s`** in triaxial `H2` at `8 Gyr`). At `10 Gyr`, exact 6D NL reaches `max q84 = 3.79 km/s` with moderate `+0.422 km/s` adjoint bias (`+0.309 km/s` in `J2`). \*At `12 Gyr` ($M_{\rm prog}=2\times 10^4\,M_\odot$), the unperturbed `H1` stream develops a second-wrap bimodal artifact in Bin 0 (`3.070 km/s`) and 256-subhalo linear superposition breaks down (`bias = +3.186 km/s`). Our headline conclusions therefore rely strictly on the accurately verified `3.5–8 Gyr` (`J1b`, `M2_m21_J1b`) and `8 Gyr` `H2` regimes.

---

## 6. Direct Full 6D Nonlinear Verification, Convergence, & Variance Decomposition

All tests in this section are generated deterministically by [run_verification.py](file://run_verification.py) and stored in [convergence_and_nl_verify.json](file://data/convergence_and_nl_verify.json).

- **Zero-mass limiting case ($M_{\rm sub}=0$):** Exact match to unperturbed stream ($\max|\Delta\sigma_v| = 2.22\times 10^{-16}\,\mathrm{km\,s^{-1}}$, $\max|\Delta\sigma_w| = 2.22\times 10^{-16}\,\mathrm{deg}$).
- **Unperturbed baseline diagnostics ($M_{\rm prog}=2\times 10^4\,M_\odot$):**
  - `p20`: `H0_age5` `sv=[1.030, 0.893, 0.820]`, `rms_w=0.428°`; `H1_age5` `[1.320, 1.068, 0.918]`, `0.493°`; `H1_age8` `[1.579, 1.247, 0.837]`, `0.562°`; `H1_age10` `[1.714, 1.207, 0.846]`, `0.567°`; `H1_age12` `[3.070, 1.763, 0.931]`, `0.683°` *(second wrap in Bin 0)*; `H2_age8` `[2.036, 1.936, 1.476]`, `0.645°` *(triaxial phase-mixing fanning)*.
  - `m21` ($t_{\rm diss}=-200\,\mathrm{Myr}$): `H0_age5_m21` `[0.640, 0.673, 0.743]`, `0.277°`; `H1_age8_m21` `[0.660, 0.619, 0.718]`, `0.274°`; `H2_age8_m21` `[0.742, 0.662, 0.846]`, `0.261°`—confirming directly why recently stripped central-bin `m21` stars remain cold and narrow even in growing or triaxial hosts.

### 6.1 Direct 14-Regime Full Simultaneous 6D Nonlinear Multi-Subhalo Verification (`p20` & `m21`)

### Table 7: Direct 1-to-1 Full Simultaneous 6D Nonlinear Verification (`integrate_stream_multi_subhalo_nb` vs. `AdjTrack`)

| Regime | Valid Trials | $\langle N_{\rm sub}\rangle$ | $\mathrm{med}|\Delta\sigma_v|$ [km/s] | $p_{90}|\Delta\sigma_v|$ [km/s] | Median Bias [km/s] | $\mathrm{med}|\Delta\sigma_w|$ [deg] | `max_vr` q50/q84: **6D NL** vs. **Adj** [km/s] | `mid_vr` q50/q84: **6D NL** vs. **Adj** [km/s] |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `H0_VLII_CDM_Ar1.0` | `20/20` | `50.1` | **`0.0241`** | `0.088` | `+0.0032` | `0.0139` | `[1.067, 1.110]` vs. `[1.066, 1.120]` | `[0.977, 1.044]` vs. `[0.970, 1.061]` |
| `H0_VLII_Compact_Ar0.25` | `19/20` | `50.1` | **`0.0466`** | `0.423` | `+0.0110` | `0.0292` | `[1.072, 1.214]` vs. `[1.112, 1.590]` | `[0.998, 1.081]` vs. `[1.022, 1.298]` |
| `H0_Ch26_TNFW_scat0.4` | `19/20` | `35.0` | **`0.0401`** | `0.296` | `+0.0079` | `0.0115` | `[1.117, 1.311]` vs. `[1.120, 1.336]` | `[1.001, 1.262]` vs. `[1.029, 1.130]` |
| `H0_Bonaca_CompactSpur` | `17/18` | `51.1` | **`0.1454`** | `0.424` | `+0.0314` | `0.0479` | `[1.490, 1.833]` vs. `[1.349, 1.651]` | `[1.262, 1.657]` vs. `[1.243, 1.499]` |
| `J1b_H1_5Gyr_g259` | `14/16` | `61.8` | **`0.1246`** | `0.553` | `+0.0454` | `0.0590` | `[1.427, 2.091]` vs. `[1.457, 2.259]` | `[1.128, 1.689]` vs. `[1.232, 1.837]` |
| `H1_Evolved_TNFW_8Gyr` | `14/16` | `124.1` | **`0.2339`** | `1.034` | `+0.0263` | `0.1214` | `[1.908, 2.687]` vs. `[2.054, 2.465]` | `[1.758, 2.214]` vs. `[1.673, 2.118]` |
| `J2_H1_10Gyr_g150` | `14/14` | `109.1` | `0.3196` | `1.184` | **`+0.3092`** | `0.1396` | `[1.686, 2.299]` vs. `[2.271, 2.902]` | `[1.379, 1.741]` vs. `[1.678, 2.846]` |
| `J1_H1_10Gyr_g259` | `13/14` | `184.5` | `0.5215` | `1.707` | **`+0.4222`** | `0.2574` | **`[2.129, 3.794]`** vs. `[3.162, 4.849]` | `[1.724, 2.649]` vs. `[2.649, 4.146]` |
| `J1_H1_12Gyr_g259`\* | `10/12` | `256.5` | `3.1861` | `5.671` | **`+3.1861`** | `0.6871` | `[2.263, 2.769]` vs. `[6.146, 7.714]` | `[1.881, 2.735]` vs. `[5.468, 7.269]` |
| `J3_H2_8Gyr_g259` | `12/14` | `123.8` | `0.4306` | `2.370` | **`+0.0692`** | `0.1938` | **`[3.443, 5.011]`** vs. `[3.512, 5.661]` | **`[2.757, 4.167]`** vs. `[2.848, 4.352]` |
| `H0_m21_CDM_Ar1.0` | `16/16` | `50.9` | **`0.0134`** | `0.103` | `-0.0073` | `0.0077` | `[0.855, 1.304]` vs. `[0.833, 1.037]` | `[0.710, 0.858]` vs. `[0.695, 0.778]` |
| `H0_m21_Compact_Ar0.25` | `16/16` | `50.9` | **`0.0520`** | `0.387` | `-0.0185` | `0.0269` | `[0.963, 1.442]` vs. `[0.916, 1.691]` | `[0.782, 1.123]` vs. `[0.733, 1.001]` |
| `M2_m21_H1_8Gyr_g259` | `14/14` | `134.1` | **`0.0503`** | `0.459` | `-0.0087` | `0.0286` | `[0.897, 1.568]` vs. `[0.964, 1.322]` | `[0.713, 0.865]` vs. `[0.685, 0.830]` |
| `M4_m21_H2_8Gyr_g259` | `12/12` | `134.7` | **`0.0520`** | `0.370` | `-0.0165` | `0.0201` | `[1.045, 1.511]` vs. `[0.948, 1.314]` | `[0.729, 0.992]` vs. `[0.736, 0.984]` |

Notably, all four `m21` regimes—including evolving `H1` and triaxial `H2` at 8 Gyr—match exact 6D nonlinear multi-subhalo integration to `med|NL - Adj| <= 0.052 km/s` (`|bias| <= 0.019 km/s`), confirming directly in exact 6D nonlinear dynamics that the `m21` residual on uncleaned `D0_fig10` is physical rather than a linearization artifact.

### 6.2 Explicit 7-Axis Convergence & Inference Robustness on Calibrated `D0_fig10`

### Table 8: Explicit Convergence Across All 7 Numerical Axes (`H0` 5 Gyr $2\times 10^4\,M_\odot$ on Calibrated `D0_fig10`; `convergence_and_nl_verify.json`)

| Convergence Axis | Tested Values (*prod* $\to$ **beyond**) | Pure CDM `max_vr` q50 / q84 / q95 [km/s] | **Model I** $A_r$ q50 / q68 / q95 (CDM norm) | $\mathrm{BF}_{\rm cmp/CDM}$ |
| :--- | :--- | :---: | :---: | :---: |
| Particle count `N_arm` | `1000` / *`1500`* / `3000` / **`4500`** | `1.066/1.271/1.644` $\to$ `1.062/1.237/1.552` $\to$ `1.076/1.239/1.559` $\to$ **`1.089/1.237/1.550`** | `0.211/0.316/0.688` $\to$ `0.225/0.327/0.874` $\to$ `0.236/0.329/0.938` $\to$ **`0.218/0.307/0.875`** | `9.49 $\to$ 6.29 $\to$ 5.36 $\to$ 6.38` |
| Timestep `dt` [Myr] | `2.0` / `1.0` / *`0.50`* / **`0.25`** | `1.057/1.237/1.565` $\to$ `1.061/1.237/1.550` $\to$ `1.062/1.237/1.552` $\to$ **`1.062/1.240/1.556`** | `0.219/0.328/0.876` $\to$ `0.220/0.327/0.744` $\to$ `0.225/0.327/0.874` $\to$ **`0.242/0.331/0.827`** | `6.86 $\to$ 6.83 $\to$ 6.29 $\to$ 6.26` |
| Adjoint slices `M_slices` | `21` / `41` / *`81`* / **`161`** | `1.066/1.250/1.561` $\to$ `1.061/1.235/1.541` $\to$ `1.062/1.237/1.552` $\to$ **`1.064/1.244/1.554`** | `0.225/0.277/0.688` $\to$ `0.238/0.315/0.747` $\to$ `0.225/0.327/0.874` $\to$ **`0.240/0.295/0.846`** | `6.98 $\to$ 8.21 $\to$ 6.29 $\to$ 7.39` |
| Cylinder `b_max_fac` | `3.0` / *`5.0`* / `8.0` / **`10.0`** | `1.056/1.198/1.491` $\to$ `1.062/1.237/1.552` $\to$ `1.069/1.274/1.572` $\to$ **`1.072/1.279/1.574`** | `0.239/0.301/0.731` $\to$ `0.225/0.327/0.874` $\to$ `0.253/0.337/0.872` $\to$ **`0.253/0.317/0.776`** | `6.88 $\to$ 6.29 $\to$ 8.49 $\to$ 12.25` |
| Pool size `L_per_bin` | `200` / *`450`* / **`900`** | `1.057/1.221/1.502` $\to$ `1.062/1.237/1.552` $\to$ **`1.051/1.187/1.446`** | `0.244/0.365/0.811` $\to$ `0.225/0.327/0.874` $\to$ **`0.244/0.357/0.746`** | `6.06 $\to$ 6.29 $\to$ 7.43` |
| Sample size `N_ABC` | `25k` / *`100k`* / `200k` / **`400k`** | `ESS_RB = 132.5 $\to$ 468.3 $\to$ 972.6 $\to$ 1,918.7` | `0.223/0.259/0.874` $\to$ `0.225/0.319/0.880` $\to$ `0.240/0.337/0.877` $\to$ **`0.243/0.340/0.854`** | — |
| ABC $\epsilon$ vs. Exact RB | `0.80` (`n=82`) / `0.50` (`n=9`) / **`Exact RB`** | `Ar_all` q50/q68/q95: `0.241/0.438/1.367` (`0.80`) $\to$ **`0.237/0.339/0.907`** (`ESS=1,918.7`) | — | — |

### Table 9: Inference Filter & Bin-Order Robustness (`N = 400,000`, `H0` 5 Gyr $2\times 10^4\,M_\odot$ on Calibrated `D0_fig10`)

| Robustness Variant | Valid Streams [%] | `ESS_RB` | `Ar_all` q50 / q68 / q95 | `Ar_cdmnorm` q50 / q68 / q95 |
| :--- | :---: | :---: | :---: | :---: |
| Production (`rms_w < 0.75°`, rel. count $\ge 0.30$, 6-perm) | `81.1%` | `1,918.7` | `0.237 / 0.339 / 0.907` | `0.243 / 0.340 / 0.854` |
| **Unpermuted bins** (fixed `[-60,-40], [-40,-20], [-20,0]`) | `81.1%` | `447.6` | `0.205 / 0.293 / 0.786` | `0.231 / 0.305 / 0.802` |
| Strict `max_w < 0.75°` + literal $\min N/\max N \ge 0.30$ | `51.9%` | `2,019.5` | `0.225 / 0.329 / 0.783` | `0.217 / 0.319 / 0.734` |
| Mid-bin width `sw[1] < 0.75°` | `80.8%` | `2,249.3` | `0.237 / 0.339 / 0.880` | `0.239 / 0.337 / 0.836` |
| Relaxed width `rms_w < 1.00°` | `82.5%` | `3,112.9` | `0.228 / 0.334 / 0.862` | `0.221 / 0.324 / 0.809` |

### 6.3 Per-Mass-Decade Subhalo Heating Variance Decomposition

### Table 10: Per-Mass-Decade Heating Variance Share (`H0` 5 Gyr $2\times 10^4\,M_\odot$; `convergence_and_nl_verify.json`)

| Compactness $A_r$ | $10^5\text{--}10^6\,M_\odot$ (`N=30.6`) | $10^6\text{--}10^7\,M_\odot$ (`N=12.2`) | $10^7\text{--}10^8\,M_\odot$ (`N=4.9`) | $10^8\text{--}10^9\,M_\odot$ (`N=1.9`) | Total $M \ge 10^7\,M_\odot$ Share |
| :---: | :---: | :---: | :---: | :---: | :---: |
| $A_r = 1.00$ | **2.0%** (`max_vr q95=1.08`) | **3.2%** (`1.09`) | **25.8%** (`1.18`) | **63.4%** (`1.45`) | **89.2%** |
| $A_r = 0.30$ | **0.8%** (`max_vr q95=1.08`) | **4.3%** (`1.16`) | **28.8%** (`1.61`) | **63.0%** (`2.42`) | **91.8%** |
| $A_r = 0.15$ | **0.6%** (`max_vr q95=1.09`) | **3.8%** (`1.20`) | **28.3%** (`1.92`) | **59.3%** (`2.92`) | **87.6%** |

Because $M < 10^7\,M_\odot$ subhalos account for $\le 5.2\%$ of the velocity-dispersion variance even at $A_r=0.15$, GD-1's direct kinematic constraint sits at $M \ge 10^7\,M_\odot$, matching the **Model II-Free** posteriors in Table 4.

---

## 7. Exact Scope, Limitations, & Weakest Step

- **Exact Scope:** Our results apply to GD-1's three-bin radial-velocity dispersion and width constraints modeled within a parametric family of smooth cosmologically growing MW + infalling LMC (+ optional static-orientation triaxiality $q=(1,0.92,0.82)$) potentials perturbed by straight-line impulsive subhalo flybys drawn from Aquarius/VLII and Chandra+26 `galacticus` subhalo populations with exponential Carlberg+26 rate evolution. They do **not** model full cosmological $N$-body merger chaos (e.g., Gaia–Sausage–Enceladus shocks), rotating Galactic bar resonances, giant molecular clouds, live self-gravitating subhalo orbits, or joint fine-scale 2D stream density power spectra and off-track spur morphology.
- **Weakest Step:** Four concrete limitations bound the conclusions:
  1. **Progenitor-location uncertainty (`p20` vs. `m21`):** Whether evolved CDM alone removes the compactness preference on uncleaned `D0_fig10` depends directly on where GD-1's progenitor dissolved: at $\phi_1=+20^\circ$ (`p20`), central-bin stars were stripped $3\text{--}6\,\mathrm{Gyr}$ ago and evolved CDM eliminates the discrepancy (`BF = 0.59–0.97`, Model II below prior floor); at $\phi_1=-21^\circ$ (`m21`, $t_{\rm diss}=-200\,\mathrm{Myr}$), central-bin stars were stripped recently and shielded from early bombardment, leaving a 68%-level residual on `D0_fig10` (`BF = 3.93–4.21`, Model II `[351.2, 215.2–227.6, 115.4–119.5]`) that disappears only once velocity-blind cocoon cleaning (`D2_pm1`) is applied.
  2. **Linear-superposition bias at `10 Gyr` and breakdown at `12 Gyr` in `H1`:** Direct 6D nonlinear checks (Table 7) confirm small bias through `5–8 Gyr` in `H1` and `8 Gyr` in `H2` (for both `p20` and `m21`), moderate positive bias at `10 Gyr` in `H1`, and linear-superposition breakdown at `12 Gyr` (compounded by a second-wrap artifact in Bin 0 for `p20`, $M_{\rm prog}=2\times 10^4\,M_\odot$). Our primary conclusions therefore rely on the accurately verified `3.5–8 Gyr` (`J1b`, `M2_m21_J1b`) and `8 Gyr` `H2` regimes rather than the biased `12 Gyr` adjoint tail.
  3. **Sensitivity to binary-star dispersion ($\sigma_{\rm bin}$):** While binary-marginalized posteriors show no excess compactness under evolved CDM at `p20` (and at `m21` on `D2_pm1`), the extreme $\sigma_{\rm bin}=0$ bound (`D2_pm1_nobin`) still leaves residual preference ($\mathrm{BF}=1.44\text{--}4.16$ at `p20`, `7.54–36.5` at `m21`) under strict $<0.75^\circ$ width cuts.
  4. **Triaxial `H2` unperturbed phase-mixing proximity to the `0.75°` cut:** At `p20`, unperturbed `H2` streams already exhibit triaxial fanning (`rms_w = 0.645°`, `sv = [2.04, 1.94, 1.48] km/s` at 8 Gyr), so `J3_joint_triax` represents a non-spherical upper-heating bracket alongside spherical `J1b`/`J2`.

---

## 8. Self-Contained Reproduction

All code and bundled data live in this folder with 100% deterministic seeding:
- [gd1_physics.py](file://gd1_physics.py) — Planck-2018 profile/concentration physics, `R_GD1`/GSR transforms, Numba 6D nonlinear host + simultaneous multi-subhalo integrators.
- [adjoint_engine.py](file://adjoint_engine.py) — Exact Hernquist & tabulated Baltz+09 TNFW 2D impulse kernels, fast Numba TNFW solver (`tnfw_rs_tau_nb`), curvature-exact track-relative backward adjoint, encounter pool builder, and ABC/exact-RB evaluator.
- [prepare_desi_data.py](file://prepare_desi_data.py) — Exact Nibauer+26 Fig. 10 marginal posteriors (`D0_fig10`), legacy `D0_nib26`, and DESI DR2 velocity-blind cocoon audit (`data/desi_audit.json`, `data/obs_posteriors.npz`).
- [run_static_control.py](file://run_static_control.py) — 6D linearization benchmark (`AdjTrack` vs `Cart6` vs `Jv_raw` vs exact 6D NL) and 16-configuration one-ingredient-at-a-time static control ablation (`data/static_control_ablation.json`, `398.6 s` on 2 cores).
- [run_ablation.py](file://run_ablation.py) — Complete 24-cell factorial ablation across `p20` and `m21`, prior-only baselines (sequential and triangle-uniform), and age-heating curve (`data/ablation_results.json`, `1503.1 s` on 2 cores).
- [run_verification.py](file://run_verification.py) — 14-regime direct 6D nonlinear verification (`p20` + `m21`), 7-axis convergence tables on `D0_fig10` (one step beyond production), inference robustness matrix, and per-decade heating-variance decomposition (`data/convergence_and_nl_verify.json`, `764.5 s` on 2 cores).

**Exact end-to-end deterministic reproduction command (zero external downloads required):**
```bash
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 NUMBA_NUM_THREADS=2 \
  python3 prepare_desi_data.py && \
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 NUMBA_NUM_THREADS=2 \
  python3 run_static_control.py && \
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 NUMBA_NUM_THREADS=2 \
  python3 run_ablation.py && \
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 NUMBA_NUM_THREADS=2 \
  python3 run_verification.py
```

---

## References

### Primary Papers & Public Code/Catalogs Directly Opened and Audited
1. **Nibauer, J., Bonaca, A., & Price-Whelan, A. M. (2026)**, *Evidence for Compact Dark Matter Subhalos from the GD-1 Stellar Stream*, ApJ 1004, 62 (`arXiv:2510.02247`).
2. **Nibauer, J., Bonaca, A., & Price-Whelan, A. M. (2025)**, *StreamSculptor: Differentiable Stream Modeling*, ApJ (`arXiv:2410.21174`; public release `jnibauer/streamsculptor` & Zenodo `19355442`).
3. **Chandra, V., et al. (2026)**, *Which Milky Way Streams Make the Best Dark Matter Detectors?* (`arXiv:2610.00456`).
4. **Carlberg, R. G., et al. (2026)**, *Joint Modeling of GD-1 and C-19 as Old Streams* (`arXiv:2606.15863`).
5. **Jarvis, M., et al. (2026)**, *DESI DR2 Observations of the GD-1 Stellar Stream* (`arXiv:2604.20958`; public 679-star catalog Zenodo `23599156`).

### Standard Parameterizations Adopted from the Primary Sources Above
- **Planck 2018 cosmology** ($H_0=67.4\,\mathrm{km\,s^{-1}\,Mpc^{-1}}$) and **Moliné et al. (2017)** CDM reference $c_{-2}=[50,43,37]$ at $M_{200}=[10^5,10^6,10^7]\,M_\odot$ (via `2510.02247`).
- **Baltz, Marshall & Oguri (2009)** truncated NFW density profile and enclosed mass formula (via `2610.00456` Sec. II.2).
- **Chen et al. (2025)** particle-spray release covariance and **Erkal et al. (2016) / Yoon et al. (2011)** impact-rate formalism (via `StreamSculptor`).
- **Bonaca et al. (2019)** GD-1 spur perturber compactness benchmark ($r_s \lesssim 20\,\mathrm{pc}$, $M\sim 10^7\,M_\odot$, via `2510.02247` & `2604.20958`).
