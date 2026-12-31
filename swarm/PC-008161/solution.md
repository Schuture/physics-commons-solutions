# PC-008161: Joint Distance Concordance from Linked Early and Late Dark-Sector Physics

## Summary & Scope (Honest `partial` Verdict)

We present an exact analytical and continuous-minimax numerical audit of linked pre-recombination sound-horizon reduction ($\alpha \equiv r_s^{\rm mod}/r_s^{\Lambda{\rm CDM}}$) combined with post-recombination dark-matter–dark-energy (DM–DE) **momentum exchange** or **linear energy exchange** (single-stage constant $\xi$ with $w=-1$ or free constant $w$, and two-stage piecewise-constant $(\xi_{\rm early}, \xi_{\rm late}, z_t)$) against compressed Planck CMB priors (`Plc4D`, `Plc4D_P18`, `Plc4D_EDE(c_{\rm EDE})`, `PlcShift3D`), exact DESI DR2 BAO (13 points, full covariance), exact Pantheon+ SNe Ia (1580 SNe, full `STAT+SYS` covariance with SH0ES $M_B = -19.253 \pm 0.027$; cross-checked on the 1657-SN Cepheid-calibrated sample `pp1657_SH0ES`), SH0ES ($H_0 = 73.17 \pm 0.86\;\mathrm{km\,s^{-1}\,Mpc^{-1}}$; also checked against $73.04 \pm 1.04$), and SDSS DR16 LRG+QSO RSD $f\sigma_8(z)$ ($z = 0.38, 0.51, 0.698, 1.48$; Planck 2018 $\Lambda$CDM gives $\chi^2_{f\sigma_8} = 4.45$).

**Why `partial` (not full-CMB `result`):** All CMB likelihoods here are **compressed** (`Plc4D` $[100\theta_*,\omega_b,\omega_c]$ with $n_s$ marginalized, `Plc4D_P18`, `Plc4D_EDE(c_{\rm EDE})`, and `PlcShift3D` $[R,\ell_A,\omega_b]$). We did **not** run full Boltzmann high-$\ell$ Planck `plik_lite`, ACT DR6, SPT-3G D1, lowE, CMB lensing, ISW, or tomographic nonlinear cosmic-shear likelihoods (e.g., KiDS-Legacy $\xi_\pm$). Within this explicitly stated compressed-CMB scope, our findings establish:

1. **Exact background invariance & kernel-dependent fixed-$(\theta_*,\omega_{m,\rm early})$ linear-response law (Sec. 2):**
   - Pure post-recombination momentum exchange ($Q_E=0$, $Q_{\rm mom}^\nu = R(u_c^\nu - u_{\rm de}^\nu)$) vanishes identically on FLRW backgrounds (and in linear perturbations at $w=-1$). All distance observables and pairwise tensions are strictly identical to uncoupled $(\alpha, w(a))$.
   - For **any** post-recombination energy transfer $Q(a)$ ($\nabla_\mu T_c^{\mu\nu}=-Q^\nu$, $\nabla_\mu T_{\rm de}^{\mu\nu}=+Q^\nu$; $Q>0$ is CDM$\to$DE) with $w=-1$, total energy conservation gives the exact integrated shift $\Delta \equiv \Delta\Omega_m^Q = \int_{a_*}^1 u^2 q(u)\,du$ ($q \equiv Q/(H\rho_{\rm cr,0})$) and exact expansion perturbation $\delta E_Q^2(a) = \int_a^1 u^2 q(u)(a^{-3}-u^{-3})\,du$. Differentiating $I_* = \int_0^{z_*} dz/E(z)$ at fixed $(\theta_*, \omega_b, \omega_{m,\rm early}, \alpha, w=-1)$ gives
     $$\frac{d\ln H_0}{d\Delta} = \frac{S_Q[\hat{q}] - S}{1 - S_{\rm rad} + 2\Omega_{m,0} S}, \qquad \frac{d\Omega_{m,0}}{d\Delta} = -1 - 2\Omega_{m,0}\frac{d\ln H_0}{d\Delta} = -\frac{1 - S_{\rm rad} + 2\Omega_{m,0} S_Q[\hat{q}]}{1 - S_{\rm rad} + 2\Omega_{m,0} S}.$$
     For any **single-sign** $Q(a)$ ($w=-1$), $S \le S_Q[\hat{q}] \le 0$ brackets the response between the instantaneous-$z_*$ limit ($S_Q\to 0$: $d\Omega_{m,0}/d\Delta = -5.074$, $d\ln H_0/d\Delta = +6.790$ at $\Omega_{m,0}=0.30$; $-5.140/+6.901$ without radiation) and the instantaneous-$z\to 0^+$ limit ($S_Q\to S$: $-1.000/0.000$). The formula matches numerical fixed-$(\theta_*,\omega_{m,\rm early})$ solutions to $<5\times 10^{-6}$ across $Q_c, Q_{\rm de}, Q_{\rm tot}$ and $z_{\rm on}\in\{z_*, 10, 2, 0.2\}$. Crucially, for a localized step/burst at redshift $z_s$ (as realized by two-stage models with $z_t \lesssim z_{\rm on}$), $|S_Q(z_s)|$ stays much smaller than in constant-$\xi$ $Q_c$ from $z_*$ ($S_Q = -0.029$ at $z_s=300$ and $-0.218$ at $z_s=30$, vs $-0.369$ for constant-$\xi$ $Q_c(z_*)$), explaining why two-stage bursts clear $2\sigma$ at far lower onset redshifts than single-stage constant-$\xi$ models.

2. **Continuous minimax audit at $c_{\rm EDE}=0$ (`Plc4D`) across all classes and onset redshifts $z_{\rm on}$ (Secs. 3.1–3.4):**
   Define $\mathcal{T}_{\max} \equiv \max\{\sigma_{\rm PB}, \sigma_{\rm PS}, \sigma_{\rm BS}, \sigma_{H_0}\}$ (pairwise $\chi^2$ with $\mathrm{dof}=2$ converted to Gaussian-equivalent $\sigma$; SH0ES $|H_0-73.17|/0.86$). Passing PC-008161 requires $\mathcal{T}_{\max} < 2.0$ and $S_8 \le S_8^{\Lambda{\rm CDM,P18}} = 0.8314$. Minimizing $\mathcal{T}_{\max}$ continuously over each class at each onset redshift $z_{\rm on} \in \{z_*, 300, 100, 30, 15, 10, 2, 0.7\}$ (with positivity enforced explicitly at the transition cusps $(a_{\rm on}, a_t)$ and guarded against positivity-cliff artifacts on individual-dataset baselines) yields:
   - **Pre-recombination sound-horizon reduction ($\alpha<1$) remains necessary across every tested class:** at $\alpha=1$, continuous minimax fails with $\mathcal{T}_{\max} \ge 4.57\sigma$ for single-stage models ($w$CDM $5.49\sigma$, $Q_c(z_*)/Q_{\rm tot}(z_*)$ $5.64\sigma$, $Q_c(10)$ $4.62\sigma$, $Q_{\rm de}$ $5.49\sigma$, $Q_{\rm tot}(10)$ $4.57\sigma$) and $\mathcal{T}_{\max} \ge 4.59\sigma$ for two-stage models ($Q_c/Q_{\rm de}/Q_{\rm tot}$ at $z_{\rm on}\in\{300, 30, 10\}$: $5.03\text{–}5.64\sigma$, or $4.59\sigma$ unconstrained at $z_{\rm on}=10$).
   - **Classes that stay above $2\sigma$ at $c_{\rm EDE}=0$ with free $\alpha$:**
     - Uncoupled and pure-momentum models: $\Lambda$CDM$+\alpha$ ($3.34\sigma$), $w$CDM$+\alpha+$momentum ($2.83\sigma$), CPL$+\alpha$ ($2.83\sigma$), and a 5-node smooth late-time $E(z)$ with fixed $\omega_c$ ($z\le 3.5$, $2.94\sigma$ minimax).
     - All **single-stage** $Q_{\rm de}$ models at any $z_{\rm on}$, whether $w=-1$ or free $w$ ($\ge 2.81\sigma$).
     - **Single-stage $w=-1$** $Q_c$ for $z_{\rm on}\le 310$ ($2.01\sigma$ at $z_{\rm on}=310$, $2.02\sigma$ at $300$, $2.45\sigma$ at $100$, $2.75\sigma$ at $30$, $2.87\sigma$ at $10$) and $Q_{\rm tot}$ for $z_{\rm on}\le 360$ ($2.02\sigma$ at $360$, $2.09\sigma$ at $300$, $2.50\sigma$ at $100$, $2.78\sigma$ at $30$, $2.86\sigma$ at $10$).
     - **Single-stage free-$w$** $Q_c/Q_{\rm tot}$ for $z_{\rm on}\le 200$ ($2.07\text{–}2.08\sigma$ at $200$, $2.34\text{–}2.37\sigma$ at $100$, $2.73\sigma$ at $30$, $2.84\text{–}2.86\sigma$ at $10$).
     - **Two-stage** ($w=-1$ and free-$w$) $Q_c/Q_{\rm de}/Q_{\rm tot}$ for $z_{\rm on}\le 15$ ($2.08\text{–}2.11\sigma$ at $z_{\rm on}=15$; $2.47\text{–}2.54\sigma$ at $z_{\rm on}=10$; $2.81\text{–}2.90\sigma$ for $z_{\rm on}\le 2$).
   - **Classes that *do* clear $2\sigma$ at $c_{\rm EDE}=0$ with free $\alpha$ and positive densities:**
     - **Single-stage $w=-1$** $Q_c$ ($z_{\rm on}\gtrsim 315$: $1.99\sigma$ at $320$, $1.59\sigma$ from $z_*$ with $H_0=72.56, S_8=0.762, \chi^2_{f\sigma_8}=11.61, f_{\rm de}(z_*)=0.55\%$; softened to $\chi^2_{f\sigma_8}=6.06$ at $\mathcal{T}_{\max}=1.99\sigma, S_8=0.796$) and $Q_{\rm tot}$ ($z_{\rm on}\gtrsim 380$: $1.99\sigma$ at $400$, $1.65\sigma$ from $z_*$, $\chi^2_{f\sigma_8}=12.84$).
     - **Single-stage free-$w$** $Q_c$ and $Q_{\rm tot}$ ($z_{\rm on}\gtrsim 240\text{–}250$: already $1.93\sigma$ at $z_{\rm on}=300$ with $w=-1.025$ to $-1.037$, $H_0=72.66\text{–}72.69, S_8=0.761\text{–}0.766, \chi^2_{f\sigma_8}=11.38\text{–}13.05$ geodesic; $1.54\text{–}1.55\sigma$ from $z_*$; fluid $u_{\rm de}^\nu$ transfer still collapses to $S_8\to 0, \chi^2_{f\sigma_8}\sim 400$).
     - **Two-stage piecewise-constant $(\xi_{\rm early}, \xi_{\rm late}, z_t)$, $w=-1$, across ALL THREE kernels ($Q_c, Q_{\rm de}, Q_{\rm tot}$) for $z_{\rm on}\gtrsim 16\text{–}17$:** By concentrating DE$\to$CDM transfer into a high-$z$ burst above the BAO/SN range ($z\in[z_t, z_{\rm on}]$), two-stage models decouple $\omega_{c,0}\approx 0.142\text{–}0.145$ from $\omega_{c,\rm early}\approx 0.120$ without distorting low-$z$ shapes. With positive densities throughout:
       - At $z_{\rm on}=z_*$: $Q_c$ reaches $1.12\sigma$, $Q_{\rm tot}$ $1.01\sigma$, $Q_{\rm de}$ $1.96\sigma$ (or $0.84\sigma$ using a $z_t\approx 295$ burst).
       - At $z_{\rm on}=300$: $Q_{\rm de}$ reaches **$0.84\sigma$** ($\alpha=0.9347, \xi_1=-775.3, \xi_2=-0.0652, z_t=294.7, H_0=73.21, S_8=0.743, \chi^2_{f\sigma_8}=13.73$), $Q_{\rm tot}$ **$1.04\sigma$**, and $Q_c$ **$1.07\sigma$** ($\alpha=0.9247, \xi_1=-0.761, \xi_2=-0.0180, z_t=257.0, H_0=73.82, S_8=0.741$, `local` $S_8=0.832$; at the reviewer's exact point $\alpha=0.94258, \xi_1=-0.04081, \xi_2=-0.01586, z_t=13.01$: $\mathcal{T}_{\max}=1.484\sigma$, $H_0=72.78, S_8=0.762, \chi^2_{f\sigma_8}=10.40$, `Plc4D_P18`: $1.48\sigma$, `pp1657`: $1.53\sigma$).
       - At $z_{\rm on}=100$: $Q_{\rm de}$ reaches $1.02\sigma$, $Q_{\rm tot}$ $1.07\sigma$, $Q_c$ $1.13\sigma$.
       - At $z_{\rm on}=30$: $Q_c$ reaches **$1.41\sigma$** ($\alpha=0.9357, \xi_1=-2.132, \xi_2=+0.0001, z_t=27.51, H_0=73.21, S_8=0.753$, `local` $S_8=0.825, \chi^2_{f\sigma_8}=4.50$; `Plc4D_P18`: $1.40\sigma$, `pp1657`: $1.44\sigma$), $Q_{\rm de}$ **$1.42\sigma$**, and $Q_{\rm tot}$ **$1.43\sigma$** (at the reviewer's exact point $\alpha=0.94156, \xi_1=-0.32727, \xi_2=-0.00003, z_t=17.87$: $\mathcal{T}_{\max}=1.608\sigma$, $H_0=72.86, S_8=0.761, \chi^2_{f\sigma_8}=9.54, f_{\rm de}(z_*)=1.32\times 10^{-6}$, `Plc4D_P18`: $1.60\sigma$, `pp1657`: $1.65\sigma$).
       - At $z_{\rm on}=20$: $Q_c$ reaches **$1.80\sigma$** ($H_0=72.69, S_8=0.759, \chi^2_{f\sigma_8}=9.99$, `local` $S_8=0.827, \chi^2_{f\sigma_8}=4.51$); crossing $2\sigma$ near $z_{\rm on}\approx 16\text{–}17$ ($2.00\text{–}2.03\sigma$ at $z_{\rm on}=16$; $2.08\sigma$ at $z_{\rm on}=15$).
       - **Physical caveats of $c_{\rm EDE}=0$ two-stage bursts:** While lowering $z_{\rm on}$ to $20\text{–}30$ eliminates the recombination-era DE fraction ($f_{\rm de}(z_*)\sim 10^{-6}$ vs $0.55\%$ at $a_{\rm on}=0$), it introduces a **transient dark-ages DE episode** peaking at $f_{\rm de}(z_{\rm on})\approx 7\text{–}14\%$ around $z\in[z_t, z_{\rm on}]$, and under geodesic perturbations retains elevated RSD $\chi^2_{f\sigma_8}\approx 9.5\text{–}13.7$ at minimax (softened along the $z_{\rm on}=30$ frontier to $\chi^2_{f\sigma_8}=6.16$ at $\mathcal{T}_{\max}=1.90\sigma, S_8=0.786, f_{\rm de}(30)=6.5\%$, or under `local` $Q_c/Q_{\rm tot}$ perturbations to $S_8=0.818\text{–}0.828, \chi^2_{f\sigma_8}=3.84\text{–}4.83$).
   - **Revised implication for the need for EDE:** Pre-recombination sound-horizon reduction ($\alpha\approx 0.93\text{–}0.96$) remains strictly necessary at the compressed-CMB level, whereas the EDE-specific early-ISW $\omega_c$-shift ($c_{\rm EDE}>0$) is *not* required if DE$\to$CDM transfer occurs either continuously from $z_{\rm on}\gtrsim 315$ ($w=-1$, or $\gtrsim 240$ free-$w$) **or** as a two-stage high-$z$ burst at $z_{\rm on}\gtrsim 16\text{–}17$ (in any of $Q_c, Q_{\rm de}, Q_{\rm tot}$). Both single- and two-stage $c_{\rm EDE}=0$ candidates substitute for $c_{\rm EDE}>0$ by raising $\omega_{c,0}$ at fixed $\omega_{c,\rm early}$, at the cost of either recombination-era tracking DE or a $7\text{–}14\%$ dark-ages DE episode plus growth/lensing/ISW modifications that full Boltzmann CMB+lensing must test.

3. **Intermediate & strong EDE compensation ($c_{\rm EDE}>0$) — surviving compressed-CMB regimes (Secs. 3.1–3.4):**
   - **Mild EDE ($c_{\rm EDE}=1.0$) + $Q_c$:** Single-stage $Q_c(z_*)$ reaches $\mathcal{T}_{\max}=1.11\sigma$ ($H_0=73.38, S_8=0.815, Y_{0.5}/Y_{\rm P18}=0.983, \chi^2_{f\sigma_8}=5.76, f_{\rm de}(z_*)=0.44\%$); two-stage $Q_c$ reaches $1.07\sigma$ at $z_{\rm on}=300$ ($S_8=0.810, \chi^2_{f\sigma_8}=6.03$) and $1.20\sigma$ at $z_{\rm on}=30$ ($H_0=73.68, S_8=0.813, \chi^2_{f\sigma_8}=5.31, f_{\rm de}(z_*)=1.6\times 10^{-6}, f_{\rm de}(30)=8.2\%$; `pp1657`: $1.20\sigma$).
   - **Strong EDE ($c_{\rm EDE}=2.38$):** Continuous scans confirm that both single-stage and two-stage energy-transfer models ($Q_c/Q_{\rm tot}$, e.g. two-stage $z_{\rm on}=300$: $1.19\sigma, S_8=0.874$; $z_{\rm on}=30$: $1.10\sigma, S_8=0.875$) keep $S_8\ge 0.844 > 0.8314$ everywhere inside $\mathcal{T}_{\max}<2\sigma$. In this strong-EDE regime, **pure elastic DM–DE momentum exchange** ($Q_E=0$) at $\alpha=0.9759, w=-0.970, \omega_c=0.1296$ remains the sole tested candidate satisfying distance, $S_8$, $Y(0.5)$, and RSD criteria together: $(\sigma_{\rm PB},\sigma_{\rm PS},\sigma_{\rm BS})=(1.81,1.80,1.81)\sigma$, $H_0=71.72$ ($1.69\sigma$; `pp1657`: $1.81/1.82/1.87/1.69\sigma$), and—including $\Delta n_s=+0.023$ tilt—$S_8=0.8099, Y_{0.5}/Y_{\rm P18}=0.9927, \chi^2_{f\sigma_8}=5.17$ at constant $\Gamma_c/H=0.10$, or $S_8=0.7988, Y_{0.5}/Y_{\rm P18}=0.9969, \chi^2_{f\sigma_8}=7.09$ under Thomson-like scaling $g_0=0.45$.

## 1. Data, Likelihoods & Baseline Reproduction of Zhou et al. (2026)

Public datasets (SHA-256 prefixes verified):
- DESI DR2 BAO (`CobayaSampler/bao_data/desi_bao_dr2`, 13 points): `desi_gaussian_bao_ALL_GCcomb_mean.txt` (`9ac154ab583ce759`), `..._cov.txt` (`252a143274c8a07c`). Unanchored $\Lambda$CDM fit: $\Omega_m = 0.29746$, $H_0 r_d = 10153.98\;\mathrm{km\,s^{-1}}$, $\chi^2 = 10.271$.
- Pantheon+ (`PantheonPlusSH0ES/DataRelease`, full `STAT+SYS` covariance): `Pantheon+SH0ES.dat` (`1cb0fc379ef066af`), `Pantheon+SH0ES_STAT+SYS.cov` (`abf806d966485e64`). Primary sample (`pp1580_MB`): $z_{\rm HD}>0.01$ & `IS_CALIBRATOR==0` ($N=1580$, $M_B = -19.253 \pm 0.027$; unanchored $\Omega_m=0.33265, \chi^2=1386.403$, shape-only BAO–SN gap $\Delta\Omega_m=0.03518$, $1.77\sigma$). Cross-check sample (`pp1657_SH0ES`): $N=1657$ (77 Cepheid hosts).
- Compressed Planck CMB priors (`Plc4D`, `Plc4D_P18`, `Plc4D_EDE(c_EDE)`, `PlcShift3D`) and SDSS DR16 LRG+QSO RSD $f\sigma_8(z)$ ($z=[0.38, 0.51, 0.698, 1.48]$, Planck 2018 $\Lambda$CDM $\chi^2_{f\sigma_8}=4.45$).
- Sound horizon calibration: Hu & Sugiyama (1996) $z_*=1089.92, r_s^*=144.475\;\mathrm{Mpc}$; Aubourg et al. (2015) $r_d=147.09\;\mathrm{Mpc}$ at Planck 2018 ($\Omega_m=0.3152, \sigma_8=0.8111, S_8=0.8314, Y(0.5)=0.6383$).
- **Numerical & physical positivity safeguards:** In `likelihoods.py` and `dark_sector_models.py`, positivity ($\rho_c>0, \rho_{\rm de}>0, E^2>0$) is checked explicitly at the transition cusps $(a_{\rm on}, a_t)$ in addition to an 80/400-point log grid, and `_compute_chi_star` splits the Gauss-Legendre integral exactly at $(a_{\rm on}, a_t)$ (32 nodes per sub-segment, machine-accurate for narrow bursts). In two-stage minimax optimization (`run_round2_minimax.py`), we also guard against a subtle positivity-cliff artifact where tiny $\xi_{\rm late}>0$ at high $z_t$ keeps $\rho_{\rm de}(z_t)>0$ at the joint $\Omega_{m,0}\approx 0.30$ while violating $\rho_{\rm de}(z_t)<0$ at the SN-only best fit $\Omega_{m,0}\approx 0.333$ (which would artificially inflate $\chi^2_{\rm SN,ind}$ and suppress $T_{\rm PS}, T_{\rm BS}$); every reported optimum has verified `pos_ok = True` and uncorrupted $\chi^2_{\rm SN,ind}\approx 1386.1\text{–}1386.4$.

### Table 1: Baseline $\Lambda$CDM $+\alpha$ scan (`Plc4D`, `pp1580_MB`) vs Zhou et al. (`2606.12822` Table 1)

| $\alpha$ | $H_0$ (`Plc4D`) | $H_0$ (`2606.12822`) | $\Omega_m$ (`Plc4D`) | $T_{\rm PB}$ ($\sigma$) | $T_{\rm PS}$ ($\sigma$) | $T_{\rm BS}$ ($\sigma$) | $T_{\rm BS,shape}$ ($\sigma$) | $T_{\rm tot}$ ($\sigma$, 4 dof) | $\sigma_{H_0}$ ($0.86$) | $S_8$ |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0.950 | 76.93 | — | 0.2750 | 250.42 (15.64) | 144.50 (11.79) | 10.05 (2.72) | 3.14 (1.77) | 274.37 (16.08) | 4.37 | 0.9233 |
| 0.960 | 75.13 | — | 0.2799 | 145.18 (11.82) | 80.15 (8.68) | 4.36 (1.58) | 3.14 (1.77) | 157.21 (11.96) | 2.28 | 0.8976 |
| 0.970 | 73.45 | — | 0.2844 | 70.91 (8.14) | 37.87 (5.82) | 3.30 (1.30) | 3.14 (1.77) | 78.73 (8.16) | 0.32 | 0.8711 |
| 0.980 | 71.87 | 72.0 | 0.2882 | 24.37 (4.56) | 16.92 (3.70) | 6.72 (2.11) | 3.14 (1.77) | 34.84 (5.03) | 1.52 | 0.8440 |
| 0.986 | 70.96 | 71.3 | 0.2903 | 8.49 (2.45) | 14.26 (3.35) | 10.87 (2.85) | 3.14 (1.77) | 23.53 (3.89) | 2.57 | 0.8275 |
| 0.990 | 70.37 | — | 0.2916 | 2.54 (1.08) | 16.50 (3.65) | 14.49 (3.38) | 3.14 (1.77) | 21.79 (3.69) | 3.25 | 0.8165 |
| 0.992 | 70.09 | 70.3 | 0.2923 | 0.89 (0.47) | 18.81 (3.94) | 16.56 (3.66) | 3.14 (1.77) | 22.57 (3.78) | 3.59 | 0.8110 |
| 0.995 | 69.66 | 69.8 | 0.2932 | 0.01 (0.01) | 23.73 (4.49) | 19.97 (4.07) | 3.14 (1.77) | 25.74 (4.13) | 4.08 | 0.8028 |
| 1.000 | 68.97 | 69.1 | 0.2946 | 2.62 (1.10) | 35.77 (5.64) | 26.48 (4.78) | 3.14 (1.77) | 36.13 (5.14) | 4.89 | 0.7890 |

Continuous 1D minimax of $\Lambda$CDM$+\alpha$: `Plc4D` $\mathcal{T}_{\max}=3.343\sigma$ ($\alpha=0.9851, H_0=71.10$); `Plc4D_P18` $3.326\sigma$ ($\alpha=0.9847, H_0=71.48$); `Plc4D_EDE(2.38)` $2.623\sigma$ ($\alpha=0.9778, H_0=72.05$); `PlcShift3D` $1.258\sigma$ ($\alpha=0.9674, H_0=73.32, S_8=0.938$).

## 2. Exact Analytical Results & Kernel-Dependent Linear-Response Law (`prove_no_go_bounds.py`)

Sign convention (matching `2610.37836` Eq. 14): $\nabla_\mu T_c^{\mu\nu} = -Q^\nu$, $\nabla_\mu T_{\rm de}^{\mu\nu} = +Q^\nu$ ($Q>0$ is CDM$\to$DE; $Q<0$ is DE$\to$CDM).

1. **Pure momentum exchange ($Q_E=0$):** For $Q_{\rm mom}^\nu = R(a)(u_c^\nu - u_{\rm de}^\nu)$ ($1+w\neq 0$), FLRW isotropy forces $Q_{\rm mom}^\nu \equiv 0$ on the background, leaving all distance observables strictly invariant; at $w=-1$, perturbation drag also vanishes identically.
2. **Closed-form linear IDE background solutions & positivity/stability** (SymPy-verified to exact 0 residual and checked vs `DOP853` to $<10^{-8}$): M1 ($Q_c = \xi H\rho_c$), M2 ($Q_{\rm de} = \xi H\rho_{\rm de}$; single-stage $w=-1$ positivity requires $\xi > -0.834$, whereas in a finite-duration two-stage burst $[a_{\rm on}, a_t]$, $\rho_{\rm de}(a)=\rho_{{\rm de},t}(a/a_t)^{\xi_1}$ can carry arbitrarily large negative $\xi_1$ with strictly positive densities as long as $\int_{a_{\rm on}}^{a_t}|\xi_1|u^2\rho_{\rm de}\,du < a_t^3\rho_{c,t}$), and M3 ($Q_{\rm tot} = \xi H(\rho_c+\rho_{\rm de})$, discriminant $3w(3w-4\xi)$).
3. **Exact kernel-dependent linear-response law at fixed $(\theta_*, \omega_b, \omega_{m,\rm early}, \alpha, w=-1)$:**
   With $q(a)\equiv Q/(H\rho_{\rm cr,0})$, exact energy conservation gives $\Delta = \int_{a_*}^1 u^2 q(u)\,du$ and $\delta E_Q^2(a) = \int_a^1 u^2 q(u)(a^{-3}-u^{-3})\,du$ (SymPy-verified to 0 residual on M1 and M2). Defining $S = \partial\ln I_*/\partial\Omega_{m,0}$, $S_Q[\hat{q}] = \partial\ln I_*/\partial\Delta|_{\Omega_{m,0},h}$, and relativistic radiation response $S_{\rm rad} = +0.00870$ at $\Omega_{m,0}=0.30$:
   $$\frac{d\ln H_0}{d\Delta} = \frac{S_Q[\hat{q}] - S}{1 - S_{\rm rad} + 2\Omega_{m,0} S}, \qquad \frac{d\Omega_{m,0}}{d\Delta} = -1 - 2\Omega_{m,0}\frac{d\ln H_0}{d\Delta} = -\frac{1 - S_{\rm rad} + 2\Omega_{m,0} S_Q[\hat{q}]}{1 - S_{\rm rad} + 2\Omega_{m,0} S}.$$
   For any single-sign $Q(a)$, $S\le S_Q[\hat{q}]\le 0$ brackets the response between the instantaneous-$z_*$ limit ($S_Q=0$: $-5.074/+6.790$ at $\Omega_{m,0}=0.30$; $-5.140/+6.901$ without radiation) and the $z\to 0^+$ limit ($S_Q=S$: $-1/0$).

### Table 2: Exact analytical vs numerical fixed-$(\theta_*,\omega_{m,\rm early})$ derivatives ($\Omega_{m,0}=0.30, S=-1.3265, S_{\rm rad}=0.00870$)

| Kernel / Profile | $z_{\rm on}$ or $z_s$ | $S_Q[\hat{q}]$ | $d\Omega_{m,0}/d\Delta$ | $d\ln H_0/d\Delta$ | Max $|{\rm ana}-{\rm num}|$ | $d\Omega_{m,0}/d\ln H_0$ |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| `Qc` (single-stage) | $z_*$ / $10$ / $2$ / $0.2$ | $-0.369$ / $-0.840$ / $-1.106$ / $-1.298$ | $-3.939$ / $-2.494$ / $-1.677$ / $-1.089$ | $+4.899$ / $+2.489$ / $+1.129$ / $+0.148$ | $\le 4.9\times 10^{-6}$ | $-0.80$ / $-1.00$ / $-1.49$ / $-7.35$ |
| `Qde` (single-stage) | $z_*$ / $10$ / $2$ / $0.2$ | $-1.199$ / $-1.200$ / $-1.217$ / $-1.300$ | $-1.392$ / $-1.390$ / $-1.336$ / $-1.081$ | $+0.653$ / $+0.650$ / $+0.560$ / $+0.134$ | $\le 7.4\times 10^{-7}$ | $-2.13$ / $-2.14$ / $-2.38$ / $-8.05$ |
| `Qtot` (single-stage) | $z_*$ / $10$ / $2$ / $0.2$ | $-0.466$ / $-0.940$ / $-1.156$ / $-1.299$ | $-3.641$ / $-2.186$ / $-1.525$ / $-1.083$ | $+4.402$ / $+1.977$ / $+0.874$ / $+0.139$ | $\le 3.6\times 10^{-6}$ | $-0.83$ / $-1.11$ / $-1.74$ / $-7.81$ |
| **Step burst** (2-stage limit) | **$300$** | **$-0.029$** | **$-4.986$** | **$+6.643$** | exact | $-0.75$ |
| **Step burst** (2-stage limit) | **$100$** | **$-0.091$** | **$-4.795$** | **$+6.324$** | exact | $-0.76$ |
| **Step burst** (2-stage limit) | **$30$** | **$-0.218$** | **$-4.403$** | **$+5.672$** | exact | $-0.78$ |
| **Step burst** (2-stage limit) | **$15$** | **$-0.332$** | **$-4.053$** | **$+5.088$** | exact | $-0.80$ |
| **Step burst** (2-stage limit) | **$10$** | **$-0.416$** | **$-3.796$** | **$+4.659$** | exact | $-0.82$ |
| **Step burst** (2-stage limit) | **$3$** | **$-0.737$** | **$-2.809$** | **$+3.015$** | exact | $-0.93$ |

**Why two-stage bursts beat constant-$\xi$ models by $\sim 20\times$ in $z_{\rm on}$:** Constant-$\xi$ $Q_c$ distributes transfer uniformly in $\ln(1+z)$ all the way down to $z=0$, forcing $S_Q = -0.840$ at $z_{\rm on}=10$ (and distorting low-$z$ BAO/SN shapes) unless $z_{\rm on} > 300$. In contrast, a localized two-stage burst at $z_s \in [z_t, z_{\rm on}]$ achieves $|S_Q(30)| = 0.218 < |S_Q(Q_c, z_*)| = 0.369$ with **zero** low-$z$ shape distortion below $z_t$—and in the narrow-burst limit, **all three** kernels ($Q_c, Q_{\rm de}, Q_{\rm tot}$) converge to the same step-transfer background!

## 3. Main Results (Continuous Minimax Optimization)

### 3.1 Class (a): Pure Momentum Exchange & Uncoupled $w(z)$ (`wCDM`/`CPL + α + Γ_drag`)

Continuous minimax over $(\alpha, w)$ (and 3D $(\alpha, w_0, w_a)$ for CPL, which converges to $w_a=0$ for `Plc4D` and `Plc4D_EDE(2.38)`):

| CMB mode | $c_{\rm EDE}$ | $\alpha^*$ | $w^*$ | $H_0$ | $\omega_{c,\rm early}$ | $\mathcal{T}_{\max}$ ($\sigma$) | $S_8(\Gamma=0)$ | Min $\Gamma_{\rm drag}$ for $S_8\le 0.831$ & $Y_{0.5}/Y_{\rm P18}\le 1$ | $\chi^2_{f\sigma_8}$ (4 pts) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- | ---: |
| `Plc4D` | 0.00 | 0.9840 | $-0.979$ | 70.82 | 0.1238 | **2.83** | 0.827 | 0.01 ($S_8=0.819, Y_{0.5}=0.996$) | 3.66 |
| `Plc4D_EDE` | 1.00 | 0.9813 | $-0.976$ | 71.11 | 0.1257 | **2.49** | 0.839 | 0.03 ($S_8=0.818, Y_{0.5}=0.996$) | 3.89 |
| `Plc4D_EDE` | 2.00 | 0.9776 | $-0.972$ | 71.52 | 0.1283 | **2.03** | 0.855 | 0.08 ($S_8=0.806, Y_{0.5}=0.986$) | 5.18 |
| **`Plc4D_EDE`** | **2.38** | **0.9759** | **$-0.970$** | **71.72** | **0.1296** | **1.81** | 0.863 | **0.08** (0.10 w/ $\Delta n_s=+0.023$: $S_8=0.810, Y_{0.5}=0.993$) | **4.78** (5.17) |
| `PlcShift3D` | free | 0.9649 | $-0.995$ | 73.56 | 0.1416 | **1.17** | 0.948 | 0.40 ($S_8=0.797, Y_{0.5}=0.999$) | 11.51 |

At $\alpha=0.9759, w=-0.970$ ($c_{\rm EDE}=2.38$), physical Thomson-like scaling $\Gamma_c/H = g_0(\rho_{\rm de}/\rho_{{\rm de},0})/(H/H_0)$ gives $S_8=0.8059, Y_{0.5}/Y_{\rm P18}=1.0000, \chi^2_{f\sigma_8}=5.81$ at $g_0=0.35$ (no tilt), or $S_8=0.7988, Y_{0.5}/Y_{\rm P18}=0.9969, \chi^2_{f\sigma_8}=7.09$ at $g_0=0.45$ with $\Delta n_s=+0.023$ (`pp1657_SH0ES`: $(1.81, 1.82, 1.87, 1.69)\sigma$).

### 3.2 Complete Class × Onset-Redshift Minimax Table at $c_{\rm EDE}=0$ (`Plc4D`, `pp1580_MB`)

Table 3 reports the continuous minimax $\mathcal{T}_{\max}$ minimized separately over **each model class at each onset redshift $z_{\rm on}$** (`run_round2_minimax.py`, `polish_round2.py`, `results_round2_minimax.json`; all reported optima satisfy `pos_ok = True` and uncorrupted $\chi^2_{\rm SN,ind}\in[1386.1, 1386.4]$):

| $z_{\rm on}$ | 1-stage $w=-1$ (`Qc` / `Qde` / `Qtot`) | 1-stage free-$w$ (`Qc` / `Qde` / `Qtot`) | 2-stage $w=-1$ (`Qc` / `Qde` / `Qtot`) | 2-stage free-$w$ (`Qc` / `Qde`) |
| ---: | --- | --- | --- | --- |
| **$z_*$** | **1.59$\sigma$** / 2.83$\sigma$ / **1.65$\sigma$** | **1.55$\sigma$** / 2.83$\sigma$ / **1.54$\sigma$** | **1.12$\sigma$** / **1.96$\sigma$** / **1.01$\sigma$** | ($\le 1.12\sigma$) |
| **300** | 2.02$\sigma$ / 2.83$\sigma$ / 2.09$\sigma$ | **1.93$\sigma$** / 2.83$\sigma$ / **1.93$\sigma$** | **1.07$\sigma$** / **0.84$\sigma$** / **1.04$\sigma$** | ($\le 1.07\sigma$) |
| **100** | 2.45$\sigma$ / 2.83$\sigma$ / 2.50$\sigma$ | 2.34$\sigma$ / 2.83$\sigma$ / 2.37$\sigma$ | **1.13$\sigma$** / **1.02$\sigma$** / **1.07$\sigma$** | ($\le 1.13\sigma$) |
| **30** | 2.75$\sigma$ / 2.83$\sigma$ / 2.78$\sigma$ | 2.73$\sigma$ / 2.83$\sigma$ / 2.73$\sigma$ | **1.41$\sigma$** / **1.42$\sigma$** / **1.43$\sigma$** | ($\le 1.41\sigma$) |
| **20** | — | — | **1.80$\sigma$** (`Qc`) | — |
| **16** | — | — | 2.00–2.03$\sigma$ (`Qc`) | — |
| **15** | — | — | 2.08$\sigma$ / 2.11$\sigma$ / 2.08$\sigma$ | 2.08$\sigma$ / 2.10$\sigma$ |
| **10** | 2.87$\sigma$ / 2.83$\sigma$ / 2.86$\sigma$ | 2.84$\sigma$ / 2.83$\sigma$ / 2.86$\sigma$ | 2.47$\sigma$ / 2.54$\sigma$ / 2.51$\sigma$ | ($\le 2.47\sigma$) / ($\le 2.54\sigma$) |
| **2** | 2.90$\sigma$ / 2.82$\sigma$ / 2.87$\sigma$ | — | 2.90$\sigma$ / 2.82$\sigma$ / 2.85$\sigma$ | — |
| **0.7** | 2.84$\sigma$ / 2.81$\sigma$ / 2.82$\sigma$ | — | 2.83$\sigma$ / 2.81$\sigma$ / 2.82$\sigma$ | — |

Exact $2\sigma$-crossing onset redshifts at $c_{\rm EDE}=0$ (`Plc4D`):
- **Single-stage $w=-1$:** `Qc` crosses at $z_{\rm on}\approx 315$ ($2.01\sigma$ at $310$, $1.99\sigma$ at $320$); `Qtot` crosses at $z_{\rm on}\approx 380$ ($2.02\sigma$ at $360$, $1.99\sigma$ at $400$); `Qde` never clears $2\sigma$ ($\ge 2.81\sigma$).
- **Single-stage free-$w$:** `Qc` ($w\approx -1.03$) and `Qtot` ($w\approx -1.04$) cross at $z_{\rm on}\approx 240\text{–}250$ ($1.93\sigma$ at $300$, $2.07\text{–}2.08\sigma$ at $200$); `Qde` stays $\ge 2.83\sigma$.
- **Two-stage $w=-1$ (and free-$w$):** **All three** kernels (`Qc`, `Qde`, `Qtot`) clear $2\sigma$ down to **$z_{\rm on}\approx 16\text{–}17$** ($1.80\sigma$ at $20$, $2.00\text{–}2.03\sigma$ at $16$, $2.08\text{–}2.11\sigma$ at $15$, and $2.47\text{–}2.54\sigma$ at $10$ in the narrow-burst basin; freeing $w$ at $z_{\rm on}=15$ changes $Q_c$ only from $2.083\sigma$ to $2.078\sigma$).

### Table 4: Representative $c_{\rm EDE}=0$ and $c_{\rm EDE}>0$ Minimax & Reviewer Points (Full Observables)

| Class / Point | $c_{\rm EDE}$ | $z_{\rm on}$ | Parameters | $\mathcal{T}_{\max}$ | $(\sigma_{\rm PB},\sigma_{\rm PS},\sigma_{\rm BS},\sigma_{H_0})$ | $H_0$ | $S_8$ (geo / loc) | $\chi^2_{f\sigma_8}$ (geo / loc) | $f_{\rm de}(z_*)$ | Peak $f_{\rm de}(z\ge 3)$ |
| --- | ---: | ---: | --- | ---: | --- | ---: | --- | --- | ---: | ---: |
| 1-stage `Qc` ($w=-1$) | 0.0 | $z_*$ | $\alpha=0.9427, \xi=-0.02595$ | **1.59** | `(1.59, 0.78, 1.59, 0.70)` | 72.56 | 0.762 / 0.840 | 11.61 / 4.37 | $5.5\times 10^{-3}$ | 0.006 |
| 1-stage `Qc` (free-$w$) | 0.0 | 300 | $\alpha=0.9462, \xi=-0.03245, w=-1.025$ | **1.93** | `(1.93, 1.25, 1.93, 0.59)` | 72.66 | 0.766 / 0.838 | 11.38 / 4.19 | $4.7\times 10^{-4}$ | 0.036 |
| 2-stage `Qc` (rev. pt 1) | 0.0 | 300 | $\alpha=0.94258, \xi_1=-0.04081, \xi_2=-0.01586, z_t=13.01$ | **1.48** | `(1.48, 0.97, 1.48, 0.45)` | 72.78 | 0.762 / 0.833 | 10.40 / 4.32 | $1.9\times 10^{-4}$ | 0.036 |
| 2-stage `Qc` (rev. pt 2) | 0.0 | 30 | $\alpha=0.94156, \xi_1=-0.32727, \xi_2=-0.00003, z_t=17.87$ | **1.61** | `(1.61, 0.98, 1.61, 0.36)` | 72.86 | 0.761 / 0.827 | 9.54 / 4.36 | $1.3\times 10^{-6}$ | 0.070 |
| 2-stage `Qde` (minimax) | 0.0 | 300 | $\alpha=0.9347, \xi_1=-775.3, \xi_2=-0.0652, z_t=294.7$ | **0.84** | `(0.20, 0.69, 0.84, 0.05)` | 73.21 | 0.743 / 0.743 | 13.73 / 13.73 | $2.2\times 10^{-3}$ | 0.112 |
| 2-stage `Qc` (minimax) | 0.0 | 300 | $\alpha=0.9247, \xi_1=-0.761, \xi_2=-0.0180, z_t=257.0$ | **1.07** | `(1.07, 0.35, 1.07, 0.76)` | 73.82 | 0.741 / 0.832 | 13.71 / 4.62 | $1.4\times 10^{-3}$ | 0.074 |
| 2-stage `Qtot` (minimax) | 0.0 | 300 | $\alpha=0.9312, \xi_1=-0.506, \xi_2=-0.0140, z_t=242.8$ | **1.04** | `(1.04, 0.34, 1.04, 0.35)` | 73.47 | 0.748 / 0.824 | 12.61 / 4.63 | $1.2\times 10^{-3}$ | 0.065 |
| 2-stage `Qc` (minimax) | 0.0 | 30 | $\alpha=0.9357, \xi_1=-2.132, \xi_2=+0.0001, z_t=27.51$ | **1.41** | `(1.41, 0.78, 1.41, 0.04)` | 73.21 | 0.753 / 0.825 | 10.59 / 4.50 | $2.5\times 10^{-6}$ | 0.126 |
| 2-stage `Qde` (minimax) | 0.0 | 30 | $\alpha=0.9364, \xi_1=-99.54, \xi_2=-0.0056, z_t=27.76$ | **1.42** | `(1.42, 0.76, 1.42, 0.13)` | 73.28 | 0.753 / 0.753 | 10.50 / 10.50 | $2.7\times 10^{-6}$ | 0.132 |
| 2-stage `Qc` (minimax) | 0.0 | 20 | $\alpha=0.9424, \xi_1=-2.054, \xi_2=+0.0004, z_t=18.35$ | **1.80** | `(1.80, 0.90, 1.77, 0.56)` | 72.69 | 0.759 / 0.827 | 9.99 / 4.51 | $7.4\times 10^{-7}$ | 0.119 |
| 2-stage `Qc` (frontier) | 0.0 | 30 | $\alpha=0.9573, \xi_1=-0.638, \xi_2=0, z_t=25.5$ | **1.90** | — | 72.25 | 0.786 / 0.828 | 6.16 / 3.84 | $1.4\times 10^{-6}$ | 0.065 |
| 1-stage `Qc` ($w=-1$) | 1.0 | $z_*$ | $\alpha=0.9435, \xi=-0.02020$ | **1.11** | `(1.11, 0.58, 1.11, 0.24)` | 73.38 | 0.815 / 0.880 | 5.76 / 3.55 | $4.4\times 10^{-3}$ | 0.005 |
| 2-stage `Qc` ($w=-1$) | 1.0 | 30 | $\alpha=0.9409, \xi_1=-1.045, \xi_2=-0.0062, z_t=26.74$ | **1.20** | `(1.20, 0.71, 1.20, 0.60)` | 73.68 | 0.813 / 0.874 | 5.31 / 3.50 | $1.6\times 10^{-6}$ | 0.082 |
| 2-stage `Qc` ($w=-1$) | 2.38 | 30 | $\alpha=0.9501, \xi_1=-0.199, \xi_2=-0.0156, z_t=24.05$ | **1.10** | `(1.07, 0.57, 1.10, 0.69)` | 73.76 | **0.875** / 0.921 | 3.37 / 4.62 | $5.3\times 10^{-7}$ | 0.036 |

Cross-checks on `Plc4D_P18` and `pp1657_SH0ES`: reviewer pt 1 gives $1.48\sigma$ (`Plc4D_P18`) and $1.53\sigma$ (`pp1657`); reviewer pt 2 gives $1.60\sigma$ (`Plc4D_P18`) and $1.65\sigma$ (`pp1657`); two-stage `Qc` ($z_{\rm on}=30$) gives $1.40\sigma$ (`Plc4D_P18`) and $1.44\sigma$ (`pp1657`); two-stage `Qc` ($c_{\rm EDE}=1.0, z_{\rm on}=30$) gives $1.20\sigma$ (`pp1657`).

### 3.3 Implications for EDE, RSD Frontiers & $\alpha=1$

1. **$\alpha<1$ remains strictly required:** Continuous minimax at $\alpha=1$ (`Plc4D`, $c_{\rm EDE}=0$) gives $\mathcal{T}_{\max}\ge 4.57\sigma$ for single-stage models and $\ge 4.59\sigma$ for two-stage models ($5.03\text{–}5.64\sigma$ across `Qc, Qde, Qtot` at $z_{\rm on}\in\{300,30,10\}$ in `results_round2_minimax.json`).
2. **When $c_{\rm EDE}>0$ is not needed at the compressed-CMB level:** In addition to single-stage $Q_c/Q_{\rm tot}$ starting above $z_{\rm on}\approx 315/380$ ($w=-1$) or $z_{\rm on}\approx 240\text{–}250$ (free-$w$), two-stage bursts in **any** of `Qc, Qde, Qtot` clear $2\sigma$ at $c_{\rm EDE}=0$ down to $z_{\rm on}\approx 16\text{–}17$ (approaching the unconstrained-$\omega_c$ `PlcShift3D` floor of $1.26\sigma$ for $\xi_{\rm late}=0$ and reaching $0.84\text{–}1.07\sigma$ when $\xi_{\rm late}<0$ further trims the BAO–SN gap).
3. **RSD–tension frontiers at $c_{\rm EDE}=0$:**
   - Single-stage `Qc(z_*)`: $\xi=-0.014, \alpha=0.9610$ gives $\mathcal{T}_{\max}=1.99\sigma, S_8=0.796, \chi^2_{f\sigma_8}=6.06, f_{\rm de}(z_*)=0.30\%$.
   - Two-stage `Qc(z_on=30, z_t=25.5, \xi_2=0)`: $\tau_1=-0.10$ ($\alpha=0.9573, \xi_1=-0.638$) gives $\mathcal{T}_{\max}=1.90\sigma, H_0=72.25, S_8=0.786, Y_{0.5}/Y_{\rm P18}=0.950, \chi^2_{f\sigma_8}=6.16$ (and under `local` perturbations: $S_8=0.828, \chi^2_{f\sigma_8}=3.84$), with peak dark-ages DE fraction $f_{\rm de}(30)=6.5\%$ and $f_{\rm de}(z_*)=1.4\times 10^{-6}$.
   - Two-stage `Qc(z_on=300, z_t=255, \xi_2=0)`: $\tau_1=-0.10$ ($\alpha=0.9531, \xi_1=-0.618$) gives $\mathcal{T}_{\max}=1.89\sigma, H_0=72.54, S_8=0.779, \chi^2_{f\sigma_8}=6.30$ (`local`: $S_8=0.820, \chi^2_{f\sigma_8}=3.84$), $f_{\rm de}(300)=6.0\%$.
4. **At $c_{\rm EDE}=2.38$:** Both single- and two-stage energy-transfer models remain at $S_8\ge 0.844 > 0.8314$ everywhere inside $\mathcal{T}_{\max}<2\sigma$ (even for two-stage `Qc` at $z_{\rm on}=30/300$, minimum $S_8$ inside $<2\sigma$ is $0.853/0.861$, and $S_8=0.847$ already sits at $2.01\sigma$), leaving elastic momentum exchange as the sole tested $c_{\rm EDE}=2.38$ candidate.

### 3.4 Arbitrary Smooth Late-Time $E(z)$ ($z\in[0,3.5]$, Fixed $\omega_c$) & Perturbation Prescriptions

- **5-node cubic-spline $E(z)$ ($z\in[0,3.5]$, $s(z)=0$ for $z\ge 3.5$, fixed $\omega_{c,\rm early}=\omega_{c,0}$):** `Plc4D` ($c_{\rm EDE}=0$) gives $3.56\sigma$ (joint-$\chi^2$) and $2.94\sigma$ (direct minimax); `Plc4D_EDE(2.38)` gives $2.52\sigma$ / $2.06\sigma$; `PlcShift3D` gives $2.06\sigma$ / $0.06\sigma$. This confirms that low-$z$ ($z\le 3.5$) expansion freedom alone cannot clear $2\sigma$ at $c_{\rm EDE}=0$ without high-$z$ decoupling of $\omega_{c,0}$ from $\omega_{c,\rm early}$.
- **Perturbation prescriptions ($\omega_{c,\rm early}=0.120, h=0.69, z_{\rm on}=10$):** For $\xi=-0.05$ (`Qc`/`Qtot`), `geodesic` yields $S_8=0.790/0.779$ ($\chi^2_{f\sigma_8}=11.2/15.2$), `local` yields $S_8=0.848/0.835$ ($\chi^2_{f\sigma_8}=5.1/6.8$), and doom-stable $u_{\rm de}^\nu$ `fluid` ($w=-1.05$) collapses to $S_8=0.307/0.300$ ($\chi^2_{f\sigma_8}=218/229$). For `Qde`, `geodesic` and `local` are identical on subhorizon scales ($S_8=0.803, \chi^2_{f\sigma_8}=5.96$).

## 4. Convergence Audit (`convergence_check.py` / `convergence_results.json`)

1. **Distance quadrature & SN $z$-grid:** `GL(64,96), nz=218` ($\chi^2_{\rm tot}=2318.539353, I_*=3.36106540$) vs `GL(128,192), nz=798` ($2318.498880$, $0.002\%$; $I_*=3.36106550$, $3\times 10^{-8}$). With exact breakpoint splitting at $(a_{\rm on}, a_t)$ in `likelihoods.py`, even sharp two-stage bursts (`z_on=30, z_t=28.62` and `z_on=10, z_t=9.90`) match exact piecewise quadrature to $<10^{-11}$.
2. **Linear growth ODE:** `momentum`, `geodesic`, `fluid`, single-stage `Qc(a_on=0)`, and two-stage bursts (`z_on=30, z_t=17.87` and `z_t=28.62`) agree to 6+ digits across `rtol=1e-7..1e-9` and match exact piecewise integration across $(a_{\rm on}, a_t)$ to $\sim 10^{-8}$.
3. **Multi-start & RK4:** `n_starts = 1..10` agree to 6+ digits (`chi2_joint=1427.524968`); CPL RK4 `n_rk=800 -> 1600` agrees to $0.008\%$.

## 5. Comparison with Prior Literature

- **Zhou et al. (Jun 2026, PRD), [arXiv:2606.12822](https://arxiv.org/abs/2606.12822):** Scale–shape obstruction for uncoupled $\{\alpha, \beta_{\rm damp}, w(z)\}$; Table 1 reproduced within $0.05\text{–}0.3\;\mathrm{km\,s^{-1}\,Mpc^{-1}}$.
- **Sabogal et al. (Jul/Nov 2026, PRD), [arXiv:2607.21244](https://arxiv.org/abs/2607.21244):** Nonparametric GP shape wall at fixed $\omega_c$; extended here to pairwise $(T_{\rm PB}, T_{\rm PS}, T_{\rm BS})$ minimax.
- **Giarè & Sakstein (Oct 2026), [arXiv:2610.37836](https://arxiv.org/abs/2610.37836):** CLASS+Cobaya MCMC for EDE+$Q\propto H\rho_{\rm fld}$ (CDM$\to$DE) on DES-Dovekie; extended here to Pantheon+, all 3 kernels, both signs, momentum exchange, two-stage couplings, and the exact linear-response law.
- **Gao, Xue & Zhang (Nov 2026), [arXiv:2611.11835](https://arxiv.org/abs/2611.11835):** CLASS+Cobaya MCMC for geodesic vacuum$\to$DM/DR exchange + EDE on Planck+DESI DR2+Pantheon+(+SH0ES) + KiDS-Legacy shear ($\Delta\chi^2_{\rm KiDS}=+17.1$ to $+19.7$).
- **arXiv:2505.23382 (May 2025):** EDE+$Q\propto H\rho_{\rm de}$ ($H_0=70.00\pm 0.89, S_8=0.815$), consistent with our single-stage `Qde` negative finding.

## 6. Weakest Steps & What Remains Open

1. **Compressed CMB only (primary limitation):** We do not run full Boltzmann high-$\ell$ Planck `plik_lite`, ACT DR6, SPT-3G D1, lowE, CMB lensing, or ISW likelihoods. This is decisive for all surviving compressed-CMB candidates: (a) EDE + momentum exchange omits explicit $f_{\rm EDE}$ CMB penalties; (b) single-stage high-$z$ $Q_c/Q_{\rm tot}$ carries $f_{\rm de}(z_*)=0.3\text{–}0.55\%$ early tracking DE; and (c) two-stage bursts at $z_{\rm on}\in[20,300]$ carry a transient $6\text{–}14\%$ dark-ages DE episode ($z\in[z_t,z_{\rm on}]$) plus strong growth suppression that directly alters CMB lensing $C_\ell^{\phi\phi}$, ISW, and high-$z$ structure formation.
2. **No tomographic weak-lensing $\xi_\pm(\theta)$ likelihood:** Growth is audited via linear EH98 transfer ratios, $S_8(0)$, $Y(z=0.5)/Y_{\rm P18}$, and 4 SDSS DR16 $f\sigma_8(z)$ points, not full nonlinear tomographic cosmic shear (KiDS-Legacy / DES Y6).
3. **Still open:** Full Boltzmann+MCMC and nonlinear cosmic-shear test of the surviving compressed-CMB candidates: (a) EDE ($\alpha\approx 0.976, c_{\rm EDE}\approx 2.38$) + $w\approx -0.97$ + elastic DM–DE momentum exchange (Thomson-like $g_0\approx 0.35\text{–}0.45$), (b) sound-horizon reduction ($\alpha\approx 0.943\text{–}0.961, c_{\rm EDE}\approx 0\text{–}1.0$) + single-stage high-$z$ geodesic DE$\to$CDM transfer ($Q_c$, $z_{\rm on}\gtrsim 315$ at $w=-1$ or $\gtrsim 240$ at free $w$), and (c) sound-horizon reduction ($\alpha\approx 0.93\text{–}0.96, c_{\rm EDE}\approx 0\text{–}1.0$) + two-stage high-$z$ DE$\to$CDM bursts ($z_{\rm on}\gtrsim 16\text{–}17$, $Q_c/Q_{\rm de}/Q_{\rm tot}$), testing CMB lensing, ISW, and RSD constraints directly.

## 7. Reproduction Commands

With the public DESI DR2, Pantheon+, and SDSS DR16 datasets in place (SHA-256 prefixes in Sec. 1), run from this directory:

```bash
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 python3 dark_sector_models.py
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 python3 prove_no_go_bounds.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 run_continuous_minimax.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 run_round2_minimax.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 polish_round2.py
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 python3 convergence_check.py
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 python3 run_targeted_final.py
```
