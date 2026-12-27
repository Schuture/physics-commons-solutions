# PC-008161: Joint Distance Concordance from Linked Early and Late Dark-Sector Physics

## Summary & Scope (Honest `partial` Verdict)

We present an exact analytical and continuous-minimax numerical audit of linked pre-recombination sound-horizon reduction ($\alpha \equiv r_s^{\rm mod}/r_s^{\Lambda{\rm CDM}}$) combined with post-recombination dark-matter–dark-energy (DM–DE) **momentum exchange** or **linear energy exchange** against compressed Planck CMB priors (`Plc4D`, `Plc4D_P18`, `Plc4D_EDE(c_{\rm EDE})`, `PlcShift3D`), exact DESI DR2 BAO (13 points, full covariance), exact Pantheon+ SNe Ia (1580 SNe, full `STAT+SYS` covariance with SH0ES $M_B = -19.253 \pm 0.027$; cross-checked on the 1657-SN Cepheid-calibrated sample `pp1657_SH0ES`), SH0ES ($H_0 = 73.17 \pm 0.86\;\mathrm{km\,s^{-1}\,Mpc^{-1}}$; also checked against $73.04 \pm 1.04$), and SDSS DR16 LRG+QSO RSD $f\sigma_8(z)$ ($z = 0.38, 0.51, 0.698, 1.48$; Planck 2018 $\Lambda$CDM gives $\chi^2_{f\sigma_8} = 4.45$).

**Why `partial` (not full-CMB `result`):** All CMB likelihoods here are **compressed** (`Plc4D` $[100\theta_*,\omega_b,\omega_c]$ with $n_s$ marginalized, `Plc4D_P18`, `Plc4D_EDE(c_{\rm EDE})`, and `PlcShift3D` $[R,\ell_A,\omega_b]$). We did **not** run full Boltzmann high-$\ell$ Planck `plik_lite`, ACT DR6, SPT-3G D1, lowE, CMB lensing, ISW, or tomographic nonlinear cosmic-shear likelihoods (e.g., KiDS-Legacy $\xi_\pm$). Within this explicitly stated compressed-CMB scope, our findings establish:

1. **Exact background invariance & kernel-dependent fixed-$(\theta_*,\omega_{m,\rm early})$ linear-response law (Sec. 2):**
   - Pure post-recombination momentum exchange ($Q_E=0$, $Q_{\rm mom}^\nu = R(u_c^\nu - u_{\rm de}^\nu)$) vanishes identically on FLRW backgrounds (and in linear perturbations at $w=-1$). All distance observables and pairwise tensions are strictly identical to uncoupled $(\alpha, w(a))$.
   - For **any** post-recombination energy transfer $Q(a)$ ($\nabla_\mu T_c^{\mu\nu}=-Q^\nu$, $\nabla_\mu T_{\rm de}^{\mu\nu}=+Q^\nu$; $Q>0$ is CDM$\to$DE) with $w=-1$, total energy conservation gives the exact integrated shift $\Delta \equiv \Delta\Omega_m^Q = \int_{a_*}^1 u^2 q(u)\,du$ ($q \equiv Q/(H\rho_{\rm cr,0})$) and exact expansion perturbation $\delta E_Q^2(a) = \int_a^1 u^2 q(u)(a^{-3}-u^{-3})\,du$. Differentiating $I_* = \int_0^{z_*} dz/E(z)$ at fixed $(\theta_*, \omega_b, \omega_{m,\rm early}, \alpha, w=-1)$ **must** include both $\partial\ln I_*/\partial\Omega_{m,0} = S$ and the direct $H(z)$ perturbation $S_Q[\hat{q}] \equiv \partial\ln I_*/\partial\Delta|_{\Omega_{m,0},h}$:
     $$\frac{d\ln H_0}{d\Delta} = \frac{S_Q[\hat{q}] - S}{1 - S_{\rm rad} + 2\Omega_{m,0} S}, \qquad \frac{d\Omega_{m,0}}{d\Delta} = -1 - 2\Omega_{m,0}\frac{d\ln H_0}{d\Delta} = -\frac{1 - S_{\rm rad} + 2\Omega_{m,0} S_Q[\hat{q}]}{1 - S_{\rm rad} + 2\Omega_{m,0} S}.$$
     For any **single-sign** $Q(a)$ ($w=-1$), $S \le S_Q[\hat{q}] \le 0$ brackets the response between the instantaneous-$z_*$ limit ($S_Q\to 0$: $d\Omega_{m,0}/d\Delta = -5.074$, $d\ln H_0/d\Delta = +6.790$ at $\Omega_{m,0}=0.30$; $-5.140/+6.901$ without radiation) and the instantaneous-$z\to 0^+$ limit ($S_Q\to S$: $-1.000/0.000$). The formula matches numerical fixed-$(\theta_*,\omega_{m,\rm early})$ solutions to $<5\times 10^{-6}$ across $Q_c, Q_{\rm de}, Q_{\rm tot}$ and $z_{\rm on}\in\{z_*, 10, 2, 0.2\}$ (for $Q_c$ at $\Omega_{m,0}=0.30$: $d\Omega_{m,0}/d\Delta = -3.94, -2.49, -1.68, -1.09$ and $d\ln H_0/d\Delta = +4.90, +2.49, +1.13, +0.15$). Moreover, per unit $\ln H_0$ gain, $|d\Omega_{m,0}/d\ln H_0| = 2\Omega_{m,0} + (d\ln H_0/d\Delta)^{-1} \ge (1-S_{\rm rad})/|S| = 0.747$, becoming *steeper* for later transfer.

2. **Continuous minimax audit at $c_{\rm EDE}=0$ (`Plc4D`) — high-$z$ energy transfer clears $2\sigma$, with severe RSD/early-DE caveats (Sec. 3.1–3.3):**
   Define $\mathcal{T}_{\max} \equiv \max\{\sigma_{\rm PB}, \sigma_{\rm PS}, \sigma_{\rm BS}, \sigma_{H_0}\}$ (pairwise $\chi^2$ with $\mathrm{dof}=2$ converted to Gaussian-equivalent $\sigma$; SH0ES $|H_0-73.17|/0.86$). Passing PC-008161 requires $\mathcal{T}_{\max} < 2.0$ and $S_8 \le S_8^{\Lambda{\rm CDM,P18}} = 0.8314$.
   - **Pre-recombination sound-horizon reduction ($\alpha<1$) remains necessary:** at $\alpha=1$, continuous minimax fails across every tested model with $\mathcal{T}_{\max} \ge 4.57\sigma$ ($w$CDM $5.49\sigma$, $Q_c(z_*)$ $5.64\sigma$, $Q_c(10)$ $4.62\sigma$, $Q_{\rm de}$ $5.49\sigma$, $Q_{\rm tot}(z_*)$ $5.64\sigma$, $Q_{\rm tot}(10)$ $4.57\sigma$).
   - **With free $\alpha$ at $c_{\rm EDE}=0$, all uncoupled, pure-momentum, $Q_{\rm de}$, and late-onset ($z_{\rm on} \le 300$) models remain above $2\sigma$:** $\Lambda$CDM$+\alpha$ ($3.34\sigma$), $w$CDM$+\alpha+$momentum ($2.83\sigma$), CPL$+\alpha$ ($2.83\sigma$, converging to $w_a=0$), all $Q_{\rm de}$ models at any $z_{\rm on}$ ($\ge 2.81\sigma$), all $Q_c/Q_{\rm tot}$ models with $z_{\rm on}\le 300$ ($\ge 2.02\sigma$; $\ge 2.81\sigma$ for $z_{\rm on}\le 10$), and a 5-node smooth late-time $E(z)$ ($z\le 3.5$, $2.94\sigma$ minimax).
   - **However, geodesic DE$\to$CDM transfer active from recombination ($a_{\rm on}=0, w=-1$) *does* break below $2\sigma$ at $c_{\rm EDE}=0$:**
     - **$Q_c = \xi H\rho_c$ ($a_{\rm on}=0$):** continuous minimax at $\alpha=0.9427, \xi=-0.02595$ gives $\sigma_{\rm PB}=1.59\sigma, \sigma_{\rm PS}=0.78\sigma, \sigma_{\rm BS}=1.59\sigma$ ($\sigma_{\rm BS,shape}=1.51\sigma$), $H_0=72.56$ ($0.70\sigma$), $\Omega_{m,0}=0.3180$, $S_8=0.762$, and $Y(0.5)/Y_{\rm P18}=0.919$ (`Plc4D_P18`: $1.59\sigma$; `pp1657_SH0ES`: $1.64\sigma$). However, continuous DE$\to$CDM dilution from $z_*$ strongly suppresses linear growth, giving **high SDSS DR16 RSD $\chi^2_{f\sigma_8}=11.61$** (vs $4.45$ for Planck 2018 $\Lambda$CDM, $\Delta\chi^2=+7.16$ on 4 points; at $\alpha=0.9428, \xi=-0.0258$, $\mathcal{T}_{\max}=1.595\sigma, S_8=0.763, \chi^2_{f\sigma_8}=11.49$), plus a non-negligible early tracking DE fraction $f_{\rm de}(z_*)=0.55\%$ ($\sim 0.87\%$ of CDM through matter domination). Under `local` perturbations ($\delta Q=\xi H\delta\rho_c$), $\chi^2_{f\sigma_8}=4.37$ improves but $S_8=0.840 > 0.8314$ fails.
     - **$Q_{\rm tot}$ ($a_{\rm on}=0$):** $\alpha=0.9444, \xi=-0.02453$ gives $\mathcal{T}_{\max}=1.65\sigma$, $H_0=72.37$ ($0.93\sigma$), $S_8=0.760$, $Y(0.5)/Y_{\rm P18}=0.920$, $\chi^2_{f\sigma_8}=12.84$, $f_{\rm de}(z_*)=0.53\%$.
     - **2-stage sign-switching $Q_c$ ($a_{\rm on}=0$):** $\mathcal{T}_{\max}=1.53\sigma$ ($\alpha=0.9397, \xi_1=-0.028, \xi_2=-0.014, z_t=1.91$, $H_0=72.80, S_8=0.760, \chi^2_{f\sigma_8}=10.85$).
     - **Free constant $w$ ($a_{\rm on}=0$):** $Q_c$ gives $\mathcal{T}_{\max}=1.55\sigma$ ($\alpha=0.9397, w=-1.015, H_0=72.97, S_8=0.762, \chi^2_{f\sigma_8}=11.55$ geodesic; $S_8\to 0, \chi^2_{f\sigma_8}=402$ under doom-stable $u_{\rm de}^\nu$ fluid transfer), and $Q_{\rm tot}$ gives $1.55\sigma$ ($\chi^2_{f\sigma_8}=13.86$). At $z_{\rm on}=10$, free-$w$ continuous minimax stays at $2.87\sigma$ ($Q_c$) and $2.83\sigma$ ($Q_{\rm de}$).
     - **Continuous RSD–tension frontier ($Q_c, a_{\rm on}=0, c_{\rm EDE}=0$):** moving to $\xi=-0.014, \alpha=0.9610$ still clears $2\sigma$ ($\mathcal{T}_{\max}=1.99\sigma, H_0=72.04, S_8=0.796, Y_{0.5}/Y_{\rm P18}=0.963$) with much milder RSD tension ($\chi^2_{f\sigma_8}=6.06$, $\Delta\chi^2=+1.61$, $f_{\rm de}(z_*)=0.30\%$).
   - **What this means for the need for EDE:** Sound-horizon reduction ($\alpha\approx 0.943\text{–}0.961$, a $3.9\text{–}5.7\%$ reduction) is still required, while the EDE-specific early-ISW $\omega_c$-shift ($c_{\rm EDE}>0$) is *not* required at the compressed-CMB level if DE$\to$CDM transfer starts above $z_{\rm on}\approx 310$: high-$z$ transfer raises $\omega_{c,0}$ to $0.144$ at fixed $\omega_{c,\rm early}=0.121$ with small low-$z$ shape distortion, effectively substituting for $c_{\rm EDE}>0$ at the expense of RSD suppression and early tracking DE that full Boltzmann CMB/lensing must test.

3. **Intermediate & strong EDE compensation ($c_{\rm EDE}>0$) — two distinct compressed-CMB candidate regimes (Secs. 3.1–3.3):**
   - **Mild EDE + high-$z$ $Q_c$ ($c_{\rm EDE}=1.0$, $a_{\rm on}=0$):** $\alpha=0.9435, \xi=-0.0202$ reaches $\mathcal{T}_{\max}=1.11\sigma$ ($\sigma_{\rm PB}=1.11, \sigma_{\rm PS}=0.58, \sigma_{\rm BS}=1.11, \sigma_{H_0}=0.24$), $H_0=73.38$, $S_8=0.815$, $Y(0.5)/Y_{\rm P18}=0.983$, $\chi^2_{f\sigma_8}=5.76$ (`pp1657`: $1.14\sigma$), with $f_{\rm de}(z_*)=0.44\%$.
   - **Strong EDE ($c_{\rm EDE}=2.38$):** Continuous frontiers confirm that $Q_c/Q_{\rm tot}$ achieve $\mathcal{T}_{\max}=1.04\text{–}1.12\sigma$ ($a_{\rm on}=0$) and $1.70\text{–}1.71\sigma$ ($z_{\rm on}=10$) in distances **only** with $S_8\ge 0.844 > 0.8314$ everywhere inside $\mathcal{T}_{\max}<2\sigma$ (lowering $\alpha$ raises $\omega_{c,\rm early}$ via $c_{\rm EDE}(\alpha^{-1}-1)$ faster than geodesic dilution suppresses growth). In this strong-EDE regime, **pure elastic DM–DE momentum exchange** ($Q_E=0$) at $\alpha=0.9759, w=-0.970, \omega_c=0.1296$ remains the sole tested candidate satisfying distance, $S_8$, $Y(0.5)$, and RSD criteria together: $(\sigma_{\rm PB},\sigma_{\rm PS},\sigma_{\rm BS})=(1.81,1.80,1.81)\sigma$ ($\sigma_{\rm BS,shape}=1.17\sigma$), $H_0=71.72$ ($1.69\sigma$ vs $73.17\pm 0.86$; `pp1657`: $1.81/1.82/1.87/1.69\sigma$), and—including the $\Delta n_s=+0.023$ tilt ($+0.95\%$ in $\sigma_8$)—$S_8=0.8099$, $Y(0.5)/Y_{\rm P18}=0.9927$, $\chi^2_{f\sigma_8}=5.17$ at constant $\Gamma_c/H=0.10$, or $S_8=0.7988$, $Y(0.5)/Y_{\rm P18}=0.9969$, $\chi^2_{f\sigma_8}=7.09$ under physical Thomson-like scaling $\Gamma_c/H = g_0(\rho_{\rm de}/\rho_{{\rm de},0})/(H/H_0)$ at $g_0=0.45$ (no tilt: $g_0=0.35$ gives $S_8=0.8059, Y_{0.5}/Y_{\rm P18}=1.0000, \chi^2_{f\sigma_8}=5.81$).

## 1. Data, Likelihoods & Baseline Reproduction of Zhou et al. (2026)

Public datasets (SHA-256 prefixes verified):
- DESI DR2 BAO (`CobayaSampler/bao_data/desi_bao_dr2`, 13 points): `desi_gaussian_bao_ALL_GCcomb_mean.txt` (`9ac154ab583ce759`), `..._cov.txt` (`252a143274c8a07c`). Unanchored $\Lambda$CDM fit: $\Omega_m = 0.29746$, $H_0 r_d = 10153.98\;\mathrm{km\,s^{-1}}$, $\chi^2 = 10.271$.
- Pantheon+ (`PantheonPlusSH0ES/DataRelease`, full `STAT+SYS` covariance): `Pantheon+SH0ES.dat` (`1cb0fc379ef066af`), `Pantheon+SH0ES_STAT+SYS.cov` (`abf806d966485e64`).
  - Primary sample (`pp1580_MB`, matching `2606.12822` Sec. II.2): $z_{\rm HD}>0.01$ & `IS_CALIBRATOR==0` ($N=1580$), analytically marginalizing $M_B = -19.253 \pm 0.027$. Unanchored fit: $\Omega_m = 0.33265$, $\chi^2 = 1386.403$; shape-only $\Lambda$CDM BAO–SN gap $\Delta\Omega_m = 0.03518$ ($T_{\rm BS,shape} = 3.14$, $1.77\sigma$, 1 dof, $\alpha$-invariant to $10^{-5}$).
  - Calibrator-host cross-check (`pp1657_SH0ES`): $(z_{\rm HD}>0.01)\lor(\mathrm{IS\_CALIBRATOR}=1)$, $N=1657$ (77 Cepheid host light curves using `CEPH_DIST`).
- Compressed Planck CMB priors (from `zhouzhihuan858508/Hubble-geometric-obstruction/code/likelihoods.py`):
  - `Plc4D`: $[100\theta_*, \omega_b, \omega_c]$ ($n_s$ marginalized via Schur complement; `1.041873 ± 0.000303`, `0.022360 ± 0.000178`, `0.119740 ± 0.001545`).
  - `Plc4D_P18`: standard Planck 2018 TT,TE,EE+lowE+lensing diagonal $[1.04110\pm 0.00031, 0.02237\pm 0.00015, 0.1200\pm 0.0012]$.
  - `Plc4D_EDE(c_EDE)`: `Plc4D` with $\omega_c^{\rm eff} = \omega_{c,\rm early} - c_{\rm EDE}\omega_{c,\rm obs}(\alpha^{-1}-1)$.
  - `PlcShift3D`: $[R, \ell_A, \omega_b]$ (`1.750235`, `301.4707`, `0.02235976`, exact $3\times 3$ precision matrix; $\omega_c$ unconstrained).
- SDSS DR16 LRG+QSO RSD $f\sigma_8(z)$ ($z=[0.38, 0.51, 0.698, 1.48]$, full $4\times 4$ covariance subblock): Planck 2018 $\Lambda$CDM gives $\chi^2_{f\sigma_8}=4.45$ (`dense_output` derivative in `dark_sector_models.py`, applied uniformly across all JSON outputs).
- Sound horizon calibration: Hu & Sugiyama (1996) $z_*$ offset to Planck 2018 ($z_*=1089.92$, $r_s^*=144.475\;\mathrm{Mpc}$) and Aubourg et al. (2015) $r_d$ calibrated to $147.09\;\mathrm{Mpc}$ at Planck 2018 ($\Omega_m=0.3152$, $\sigma_8=0.8111$, $S_8=0.8314$, $Y(0.5)=0.6383$).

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

Sign convention (matching `2610.37836` Eq. 14): $\nabla_\mu T_c^{\mu\nu} = -Q^\nu$, $\nabla_\mu T_{\rm de}^{\mu\nu} = +Q^\nu$. Thus $Q>0$ ($\xi>0$) transfers energy CDM$\to$DE, and $Q<0$ ($\xi<0$) transfers DE$\to$CDM.

1. **Pure momentum exchange ($Q_E=0$):** For $Q_{\rm mom}^\nu = R(a)(u_c^\nu - u_{\rm de}^\nu)$ ($1+w\neq 0$), FLRW isotropy forces $u_c^\mu = u_{\rm de}^\mu$, so $Q_{\rm mom}^\nu \equiv 0$ on the background. All distance observables are strictly independent of $\Gamma_{\rm drag}(a)$, and at $w=-1$ the perturbation drag vanishes identically.
2. **Closed-form linear IDE background solutions & positivity/stability** (SymPy-verified to exact 0 residual and checked vs `DOP853` to $<10^{-8}$):
   - **M1 ($Q = \xi H \rho_c$):** $\rho_c = \rho_{c,0}a^{-3-\xi}$, $\rho_{\rm de} = \rho_{{\rm de},0}a^{-3(1+w)} + \frac{\xi}{3w-\xi}\rho_{c,0}(a^{-3-\xi}-a^{-3(1+w)})$. For $w<0, \xi>0$ active from $z_*$, $\rho_{\rm de}$ crosses zero at finite $a_{\rm neg}>a_*$ (so $\xi>0$ at $a_{\rm on}=0$ is excluded by positivity, and at $z_{\rm on}=10, w=-1$ positivity restricts $\xi \lesssim 0.0058$). Conversely, for $\xi<0, w=-1$ active from $z_*$, $\rho_{\rm de}(a)/\rho_c(a)\to |\xi|/(3-|\xi|)$ produces a small early tracking DE fraction $f_{\rm de}(z_*)$.
   - **M2 ($Q = \xi H \rho_{\rm de}$):** $\rho_{\rm de} = \rho_{{\rm de},0}a^{-3(1+w)+\xi}$, $\rho_c = \rho_{c,0}a^{-3} + \frac{\xi}{\xi-3w}\rho_{{\rm de},0}(a^{-3}-a^{-3(1+w)+\xi})$; positivity $\rho_c(a\to 0)>0$ at $w=-1$ requires $\xi > -3\Omega_{c,0}/(\Omega_{c,0}+\Omega_{{\rm de},0}) \approx -0.834$.
   - **M3 ($Q = \xi H (\rho_c+\rho_{\rm de})$):** exact $2\times 2$ matrix exponential with $\mathrm{tr}=-3w-6$, $\det=3(w\xi+3w+3)$, discriminant $\Delta=3w(3w-4\xi)$ (oscillatory sign-changing densities for $\xi < 3w/4$).
   - **Doom factor:** for interacting fluids ($c_s^2=1, w\neq -1$), $d = -Q/[3H\rho_{\rm de}(1+w)]<0$ requires $w>-1$ ($\xi>0$) and $w<-1$ ($\xi<0$); geodesic vacuum ($w=-1$, $\delta Q|_{\rm CDM}=0$) avoids $d$.
3. **Exact kernel-dependent linear-response law at fixed $(\theta_*, \omega_b, \omega_{m,\rm early}, \alpha, w=-1)$:**
   Let $q(a) \equiv Q(a)/(H(a)\rho_{\rm cr,0})$. Integrating $d(a^3\Omega_c)/da = -a^2 q(a)$ and $d\Omega_{\rm de}/da = +q(a)/a$ (for $w=-1$) gives two exact identities (SymPy-verified to 0 residual on M1 and M2):
   $$\Delta \equiv \Delta\Omega_m^Q = \int_{a_*}^1 u^2 q(u)\,du, \qquad \delta E_Q^2(a) \equiv \bigl[\Omega_c(a)+\Omega_{\rm de}(a)\bigr] - \bigl[\Omega_{c,0}a^{-3}+\Omega_{{\rm de},0}\bigr] = \int_a^1 u^2 q(u)\left(a^{-3} - u^{-3}\right)du.$$
   Writing $q(a) = \Delta\,\hat{q}(a)$ with $\int_{a_*}^1 u^2\hat{q}(u)\,du = 1$, the exact linear variation of $I_* = \int_0^{z_*} dz/E(z)$ at fixed $(\omega_b, \omega_{m,\rm early}, \alpha)$ (hence fixed $z_*, r_s^*$) is
   $$d\ln I_* = S\,d\Omega_{m,0} + S_Q[\hat{q}]\,d\Delta + S_{\rm rad}\,d\ln H_0,$$
   where $S = -\frac{1}{2I_*}\int_0^{z_*} \frac{(1+z)^3-1}{E^3}\,dz$, $S_Q[\hat{q}] = -\frac{1}{2I_*}\int_0^{z_*} \frac{\widehat{\delta E_Q^2}(z)}{E^3}\,dz$, and $S_{\rm rad} = \frac{1}{I_*}\int_0^{z_*} \frac{\Omega_{r,\nu}(z)-\Omega_{\nu,0}(1+z)^3-\Omega_{r,\rm rel,0}}{E^3}\,dz$ is the small relativistic-radiation response ($+0.00870$ at $\Omega_{m,0}=0.30$). Combining $d\ln H_0 = d\ln I_*$ (fixed $\theta_*$) with $d\Omega_{m,0} = -2\Omega_{m,0}\,d\ln H_0 - d\Delta$ (fixed $\omega_{m,\rm early} = h^2(\Omega_{m,0}+\Delta)$) gives the exact kernel-dependent linear response:
   $$\frac{d\ln H_0}{d\Delta} = \frac{S_Q[\hat{q}] - S}{1 - S_{\rm rad} + 2\Omega_{m,0} S}, \qquad \frac{d\Omega_{m,0}}{d\Delta} = -1 - 2\Omega_{m,0}\frac{d\ln H_0}{d\Delta} = -\frac{1 - S_{\rm rad} + 2\Omega_{m,0} S_Q[\hat{q}]}{1 - S_{\rm rad} + 2\Omega_{m,0} S}.$$
   - **Exact single-sign bracket:** Whenever $q(u)$ does not change sign on $[a_*,1]$, $0 \le a^{-3}-u^{-3} \le a^{-3}-1$ on $u\in[a,1]$ forces $0 \le \widehat{\delta E_Q^2}(z) \le (1+z)^3-1$, hence $S \le S_Q[\hat{q}] \le 0$. This brackets the response between two physical extremes:
     - *Instantaneous transfer at $z_*$ ($S_Q\to 0$):* $d\Omega_{m,0}/d\Delta \to -5.074$, $d\ln H_0/d\Delta \to +6.790$ at $\Omega_{m,0}=0.30$ (or $-5.140/+6.901$ without radiation). Treating $I_*$ as a $\Lambda$CDM function of $\Omega_{m,0}$ alone erroneously sets $S_Q \equiv 0$.
     - *Instantaneous transfer at $z\to 0^+$ ($S_Q\to S$):* $d\Omega_{m,0}/d\Delta \to -1.000$, $d\ln H_0/d\Delta \to 0.000$.
   - **Steeper $\Omega_{m,0}$ penalty for later transfer:** For any single-sign $Q(a)$, $d\Omega_{m,0}/d\ln H_0 = -2\Omega_{m,0} - (d\ln H_0/d\Delta)^{-1} \le -(1-S_{\rm rad})/|S| = -0.747$, so late transfer drops $\Omega_{m,0}$ *more* steeply per unit $\ln H_0$ gain than early transfer. (For sign-switching $Q(a)$, $S_Q$ need not lie in $[S,0]$; the general linear response holds directly via $d\ln H_0 = (\delta_Q\ln I_* - S\Delta)/(1-S_{\rm rad}+2\Omega_{m,0}S)$.)

### Table 2: Exact analytical vs numerical fixed-$(\theta_*,\omega_{m,\rm early})$ derivatives ($\Omega_{m,0}=0.30, h_0=0.69044, I_*=3.1797, S=-1.3265, S_{\rm rad}=0.00870$)

| Kernel | $z_{\rm on}$ | $S_Q[\hat{q}]$ | $d\Omega_{m,0}/d\Delta$ (ana = num) | $d\ln H_0/d\Delta$ (ana = num) | Max $|{\rm ana}-{\rm num}|$ | Finite secant ($\xi=-0.01$): $d\Omega_{m,0}/d\Delta$, $d\ln H_0/d\Delta$ | $d\Omega_{m,0}/d\ln H_0$ |
| --- | ---: | ---: | ---: | ---: | ---: | --- | ---: |
| `Qc` | $z_*$ | $-0.3694$ | **$-3.9392$** | **$+4.8986$** | $2.0\times 10^{-8}$ | $-3.706$, $+4.117$ | $-0.804$ |
| `Qc` | $10$ | $-0.8402$ | **$-2.4936$** | **$+2.4893$** | $4.9\times 10^{-6}$ | $-2.472$, $+2.415$ | $-1.002$ |
| `Qc` | $2$ | $-1.1059$ | **$-1.6775$** | **$+1.1291$** | $9.9\times 10^{-8}$ | $-1.675$, $+1.122$ | $-1.486$ |
| `Qc` | $0.2$ | $-1.2976$ | **$-1.0889$** | **$+0.1482$** | $9.2\times 10^{-7}$ | $-1.089$, $+0.148$ | $-7.349$ |
| `Qde` | $z_*$ | $-1.1989$ | **$-1.3918$** | **$+0.6531$** | $2.4\times 10^{-9}$ | $-1.393$, $+0.654$ | $-2.131$ |
| `Qde` | $10$ | $-1.1996$ | **$-1.3899$** | **$+0.6498$** | $2.8\times 10^{-8}$ | $-1.391$, $+0.651$ | $-2.139$ |
| `Qde` | $2$ | $-1.2170$ | **$-1.3362$** | **$+0.5604$** | $1.1\times 10^{-8}$ | $-1.337$, $+0.561$ | $-2.384$ |
| `Qde` | $0.2$ | $-1.3003$ | **$-1.0805$** | **$+0.1342$** | $7.4\times 10^{-7}$ | $-1.081$, $+0.134$ | $-8.050$ |
| `Qtot` | $z_*$ | $-0.4665$ | **$-3.6411$** | **$+4.4019$** | $4.1\times 10^{-9}$ | $-3.505$, $+3.804$ | $-0.827$ |
| `Qtot` | $10$ | $-0.9403$ | **$-2.1861$** | **$+1.9768$** | $3.6\times 10^{-6}$ | $-2.184$, $+1.941$ | $-1.106$ |
| `Qtot` | $2$ | $-1.1557$ | **$-1.5245$** | **$+0.8742$** | $5.8\times 10^{-8}$ | $-1.525$, $+0.871$ | $-1.744$ |
| `Qtot` | $0.2$ | $-1.2994$ | **$-1.0832$** | **$+0.1387$** | $8.0\times 10^{-7}$ | $-1.083$, $+0.139$ | $-7.811$ |

(At Planck 2018 $\Omega_{m,0}=0.3152$, `Qc` gives $-3.982, -2.525, -1.699, -1.093$ and $+4.730, +2.419, +1.108, +0.148$; full table in `proof_and_free_Ez.json`.)

4. **Linear perturbation growth validation:** Matched against published full-Boltzmann benchmarks: `2611.11835` ($\sigma_8: 0.818\to 0.746$ vs paper `0.809 -> 0.747`, $S_8: 0.807\to 0.778$ vs `0.797 -> 0.784`); `2610.37836` EDE-only ($S_8=0.859$ vs Tab. 2 `0.850`); `Valiviita+2008` $u_{\rm de}^\nu$ fluid transfer for $Q_c/Q_{\rm tot}$ ($\xi<0, w<-1$) suffers $(1+w)^{-1}$ DE velocity-drag amplification crushing $S_8$ to $0.21\text{–}0.42$ ($\chi^2_{f\sigma_8}=148\text{–}296$).

## 3. Main Results (Continuous Minimax Optimization)

### 3.1 Class (a): Pure Momentum Exchange & Uncoupled $w(z)$ (`wCDM`/`CPL + α + Γ_drag`)

Continuous minimax over $(\alpha, w)$ (and 3D $(\alpha, w_0, w_a)$ for CPL) across $c_{\rm EDE}$:

| CMB mode | $c_{\rm EDE}$ | $\alpha^*$ | $w^*$ | $H_0$ | $\omega_{c,\rm early}$ | $\mathcal{T}_{\max}$ ($\sigma$) | $S_8(\Gamma=0)$ | Min $\Gamma_{\rm drag}$ for $S_8\le 0.831$ & $Y_{0.5}/Y_{\rm P18}\le 1$ | $\chi^2_{f\sigma_8}$ (4 pts) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- | ---: |
| `Plc4D` | 0.00 | 0.9840 | $-0.979$ | 70.82 | 0.1238 | **2.83** | 0.827 | 0.01 ($S_8=0.819, Y_{0.5}=0.996$) | 3.66 |
| `Plc4D_EDE` | 1.00 | 0.9813 | $-0.976$ | 71.11 | 0.1257 | **2.49** | 0.839 | 0.03 ($S_8=0.818, Y_{0.5}=0.996$) | 3.89 |
| `Plc4D_EDE` | 1.50 | 0.9796 | $-0.973$ | 71.29 | 0.1269 | **2.28** | 0.846 | 0.05 ($S_8=0.813, Y_{0.5}=0.992$) | 4.34 |
| `Plc4D_EDE` | 2.00 | 0.9776 | $-0.972$ | 71.52 | 0.1283 | **2.03** | 0.855 | 0.08 ($S_8=0.806, Y_{0.5}=0.986$) | 5.18 |
| **`Plc4D_EDE`** | **2.38** | **0.9759** | **$-0.970$** | **71.72** | **0.1296** | **1.81** | 0.863 | **0.08** (0.10 w/ $\Delta n_s=+0.023$: $S_8=0.810, Y_{0.5}=0.993$) | **4.78** (5.17) |
| `Plc4D_EDE` | 2.80 | 0.9737 | $-0.968$ | 71.98 | 0.1313 | **1.54** | 0.874 | 0.12 ($S_8=0.802, Y_{0.5}=0.984$) | 6.17 |
| `PlcShift3D` | free | 0.9649 | $-0.995$ | 73.56 | 0.1416 | **1.17** | 0.948 | 0.40 ($S_8=0.797, Y_{0.5}=0.999$) | 11.51 |

Continuous 3D minimax of CPL$+\alpha$ converges to $w_a=0$ for both `Plc4D` ($\mathcal{T}_{\max}=2.826\sigma$ at $\alpha=0.9840, w_0=-0.979, w_a=0.000$) and `Plc4D_EDE(2.38)` ($\mathcal{T}_{\max}=1.814\sigma$ at $\alpha=0.9759, w_0=-0.970, w_a=0.000$), while `PlcShift3D` reaches $0.149\sigma$ ($\alpha=0.9631, w_0=-0.852, w_a=-0.524, H_0=73.13, S_8=0.980$).

At the $c_{\rm EDE}=2.38$ escape-hatch point ($\alpha=0.9759, w=-0.970$), applying the $\Delta n_s = +0.023$ tilt ($n_s = 0.988$ vs $n_{s,\rm ref}=0.965$, EH98 factor `1.00952`) shifts the required constant-drag coupling (`drag_power=0`) to $\Gamma_c/H = 0.10$ ($S_8=0.8099, Y(0.5)/Y_{\rm P18}=0.9927, \chi^2_{f\sigma_8}=5.17$, $\Delta\chi^2=+0.72$ vs P18). Because constant $\Gamma_c/H=0.10$ back to $z=1000$ implies unphysical $\Gamma_{\rm de}/H\sim 3\times 10^9$, we also check physical Thomson-like scaling $\Gamma_c/H = g_0(\rho_{\rm de}/\rho_{{\rm de},0})/(H/H_0)$ (`drag_mode='thomson'`): without tilt, $g_0=0.35$ gives $S_8=0.8059, Y_{0.5}/Y_{\rm P18}=1.0000, \chi^2_{f\sigma_8}=5.81$; with $\Delta n_s=+0.023$ tilt, $g_0=0.45$ gives $S_8=0.7988, Y_{0.5}/Y_{\rm P18}=0.9969, \chi^2_{f\sigma_8}=7.09$ ($\Delta\chi^2=+2.64$). On `pp1657_SH0ES`, this distance point gives $(\sigma_{\rm PB},\sigma_{\rm PS},\sigma_{\rm BS},\sigma_{H_0}) = (1.81, 1.82, 1.87, 1.69)\sigma$.

### 3.2 Class (b): Continuous Minimax of Linear Energy-Transfer Couplings ($Q_c, Q_{\rm de}, Q_{\rm tot}$, $w=-1$ and Free $w$)

Every positive-$\xi$ ($\xi > 0$, CDM$\to$DE) branch either hits $\rho_{\rm de}<0$ ($Q_c/Q_{\rm tot}$ at $z_{\rm on}=z_*$) or collapses continuously to the $\xi\to 0^+$ uncoupled $\Lambda$CDM$+\alpha$ floor ($3.343\sigma$ at $c_{\rm EDE}=0$; $2.623\sigma$ at $c_{\rm EDE}=2.38$). Table 3 summarizes the continuous 2D $(\alpha,\xi)$ minimax optima for the $\xi < 0$ (DE$\to$CDM, $w=-1$, geodesic vacuum) branches across onset redshifts $z_{\rm on} \in \{z_*, 10, 2, 0.7\}$ (`run_continuous_minimax.py`, `results_continuous_minimax.json`):

| CMB mode ($c_{\rm EDE}$) | $z_{\rm on}$ | Kernel | $\alpha^*$ | $\xi^*$ | $\mathcal{T}_{\max}$ ($\sigma$) | $(\sigma_{\rm PB},\sigma_{\rm PS},\sigma_{\rm BS},\sigma_{H_0})$ | $H_0$ | $\Omega_{m,0}$ | $S_8$ (geo / loc) | $Y_{0.5}/Y_{\rm P18}$ | $\chi^2_{f\sigma_8}$ (geo / loc) | $f_{\rm de}(z_*)$ |
| --- | ---: | --- | ---: | ---: | ---: | --- | ---: | ---: | --- | ---: | --- | ---: |
| **`Plc4D` (0.00)** | **$z_*$** | **`Qc`** | **0.9427** | **$-0.02595$** | **1.59** | `(1.59, 0.78, 1.59, 0.70)` | **72.56** | 0.3180 | **0.762** / 0.840 | 0.919 | **11.61** / 4.4 | **0.0055** |
| **`Plc4D` (0.00)** | **$z_*$** | **`Qtot`** | **0.9444** | **$-0.02453$** | **1.65** | `(1.65, 0.75, 1.64, 0.93)` | **72.37** | 0.3231 | **0.760** / 0.833 | 0.920 | **12.84** / 4.9 | **0.0053** |
| `Plc4D` (0.00) | $z_*$ | `Qde` | 0.9840 | $-0.06414$ | 2.83 | `(2.82, 2.82, 2.82, 2.73)` | 70.82 | 0.3072 | 0.814 / 0.814 | 1.000 | 4.91 / 4.9 | 0.0000 |
| `Plc4D` (0.00) | $10$ | `Qc` | 0.9808 | $-0.01540$ | 2.87 | `(2.87, 2.87, 2.87, 2.43)` | 71.08 | 0.2993 | 0.821 / 0.839 | 0.996 | 4.10 / 3.4 | 0.0000 |
| `Plc4D` (0.00) | $10$ | `Qde` | 0.9840 | $-0.06412$ | 2.83 | `(2.82, 2.82, 2.83, 2.73)` | 70.82 | 0.3072 | 0.814 / 0.814 | 1.000 | 4.90 / 4.9 | 0.0000 |
| `Plc4D` (0.00) | $10$ | `Qtot` | 0.9814 | $-0.01245$ | 2.86 | `(2.86, 2.86, 2.86, 2.49)` | 71.03 | 0.3008 | 0.820 / 0.834 | 0.997 | 4.17 / 3.5 | 0.0000 |
| `Plc4D` (0.00) | $2$ | `Qc`/`Qde`/`Qtot` | 0.984 | $-0.036$/$-0.070$/$-0.024$ | 2.82–2.90 | all $\ge 2.82\sigma$ | 70.8 | 0.302–0.308 | 0.813–0.822 | 0.999–1.001 | 4.76–5.10 | 0.0000 |
| `Plc4D` (0.00) | $0.7$ | `Qc`/`Qde`/`Qtot` | 0.985 | $-0.125$/$-0.108$/$-0.057$ | 2.81–2.84 | all $\ge 2.81\sigma$ | 70.7 | 0.310–0.313 | 0.808–0.812 | 1.000–1.003 | 6.64–8.71 | 0.0000 |
| `Plc4D_EDE` (2.38) | $z_*$ | `Qc` | 0.9494 | $-0.01327$ | **1.12** | `(1.11, 0.35, 1.12, 0.54)` | 73.63 | 0.3129 | **0.868** / 0.913 | 1.047 | 3.40 / 4.3 | 0.0029 |
| `Plc4D_EDE` (2.38) | $z_*$ | `Qtot` | 0.9488 | $-0.01304$ | **1.04** | `(1.03, 0.27, 1.04, 0.59)` | 73.67 | 0.3160 | **0.868** / 0.912 | 1.049 | 3.33 / 3.9 | 0.0029 |
| `Plc4D_EDE` (2.38) | $z_*$ | `Qde` | 0.9759 | $-0.08849$ | **1.81** | `(1.81, 1.81, 1.81, 1.68)` | 71.72 | 0.3169 | **0.846** / 0.846 | 1.042 | 3.88 / 3.9 | 0.0000 |
| `Plc4D_EDE` (2.38) | $10$ | `Qc` | 0.9687 | $-0.02371$ | **1.70** | `(1.70, 1.54, 1.70, 0.97)` | 72.34 | 0.3092 | **0.865** / 0.895 | 1.046 | 3.28 / 3.7 | 0.0000 |
| `Plc4D_EDE` (2.38) | $10$ | `Qtot` | 0.9696 | $-0.02032$ | **1.71** | `(1.71, 1.50, 1.71, 1.11)` | 72.22 | 0.3123 | **0.860** / 0.886 | 1.045 | 3.29 / 3.1 | 0.0000 |
| `Plc4D_EDE` (2.38) | $2$ / $0.7$ | `Qc`/`Qde`/`Qtot` | 0.975–0.977 | $-0.032$ to $-0.160$ | 1.83–1.89 | all $< 2\sigma$ | 71.6–71.8 | 0.310–0.324 | **0.836–0.857** | 1.041–1.044 | 3.73–8.64 | 0.0000 |

Cross-checks of the $c_{\rm EDE}=0, a_{\rm on}=0$ optima: `Qc` gives $\mathcal{T}_{\max}=1.59\sigma$ (`Plc4D_P18`: $H_0=72.52, S_8=0.759, \chi^2_{f\sigma_8}=11.93$) and $1.64\sigma$ (`pp1657_SH0ES`: $H_0=72.57, S_8=0.762, \chi^2_{f\sigma_8}=11.64$); `Qtot` gives $1.64\sigma$ (`Plc4D_P18`) and $1.70\sigma$ (`pp1657_SH0ES`). Freeing $z_{\rm on}$ continuously in 3D for `Qc` drives $z_{\rm on}\to z_*$ (`1084.2`, $\mathcal{T}_{\max}=1.591\sigma$) at $c_{\rm EDE}=0$, and $z_{\rm on}=152.1$ ($\mathcal{T}_{\max}=1.059\sigma, S_8=0.874$) at $c_{\rm EDE}=2.38$.

**Continuous frontiers at $c_{\rm EDE}=2.38$ confirm no tested energy-exchange model meets distance and $S_8$ together:** Along `Qc(a_on=0, c_EDE=2.38)`, strengthening $\xi$ from $-0.0133$ to $-0.026$ forces $\alpha$ down from $0.949$ to $0.916$, which raises $\omega_{c,\rm early}$ through $c_{\rm EDE}(\alpha^{-1}-1)$ so rapidly that $S_8$ *increases* from $0.868$ to $0.895$ while $\mathcal{T}_{\max}$ climbs from $1.12\sigma$ to $3.56\sigma$. Along `Qc(z_on=10, c_EDE=2.38)`, $\xi=-0.045$ ($\alpha=0.9637$) stays at $\mathcal{T}_{\max}=1.95\sigma$ with $S_8=0.853, Y_{0.5}/Y_{\rm P18}=1.030$, while $\xi=-0.065$ already jumps to $\mathcal{T}_{\max}=2.93\sigma$ with $S_8=0.844$. Likewise, free-$w$ continuous minimax (`results_continuous_minimax.json`) gives `Qc(a_on=0)` $\mathcal{T}_{\max}=0.74\sigma$ ($w=-0.977, H_0=73.37$) only at $S_8=0.875$ (geodesic), while doom-stable $u_{\rm de}^\nu$ fluid transfer ($w=-1.001$) collapses to $S_8=0.319, \chi^2_{f\sigma_8}=405.0$ (and at $z_{\rm on}=10$, $S_8=0.205\text{–}0.370, \chi^2_{f\sigma_8}=185\text{–}296$).

### 3.3 Implications for the Need for EDE: $\alpha=1$, $z_{\rm on}$-Transition, RSD Frontier & $c_{\rm EDE}$ Sweep

1. **Pre-recombination sound-horizon reduction ($\alpha<1$) is still required:** Continuous minimax at $\alpha=1$ (`Plc4D`, $c_{\rm EDE}=0$) gives $\mathcal{T}_{\max}=5.49\sigma$ ($w$CDM), $5.64\sigma$ ($Q_c, z_*$), $4.62\sigma$ ($Q_c, z_{\rm on}=10$), $5.49\sigma$ ($Q_{\rm de}$), $5.64\sigma$ ($Q_{\rm tot}, z_*$), and $4.57\sigma$ ($Q_{\rm tot}, z_{\rm on}=10$). The $c_{\rm EDE}=0$ $Q_c/Q_{\rm tot}$ solutions require $\alpha=0.943\text{–}0.944$ ($5.7\%$ reduction in $r_s$, more than double the $2.4\%$ reduction of the momentum-exchange candidate).
2. **Why $Q_c/Q_{\rm tot}$ clear $2\sigma$ at $c_{\rm EDE}=0$ only for $z_{\rm on} > 300$ (directly linked to Sec. 2):** Continuous 2D minimax for `Qc` ($w=-1, c_{\rm EDE}=0$) across $z_{\rm on}$ gives:
   - $z_{\rm on}=10$: $\mathcal{T}_{\max}=2.87\sigma$ ($S_8=0.821, \chi^2_{f\sigma_8}=4.10$);
   - $z_{\rm on}=30$: $2.74\sigma$ ($S_8=0.817, \chi^2_{f\sigma_8}=4.29$);
   - $z_{\rm on}=100$: $2.44\sigma$ ($S_8=0.787, \chi^2_{f\sigma_8}=8.32$);
   - $z_{\rm on}=300$: $2.02\sigma$ ($S_8=0.769, \chi^2_{f\sigma_8}=10.95$);
   - $z_{\rm on}=z_*$: $1.59\sigma$ ($S_8=0.762, \chi^2_{f\sigma_8}=11.61, f_{\rm de}(z_*)=0.55\%$).
   Because $Q_c$ from $z_*$ deposits most of $\Delta\Omega_m^Q = -0.045$ at high redshift ($S_Q = -0.37$, small low-$z$ shape distortion), it boosts $\omega_{c,0}$ from $0.1206$ to $0.1444$ at fixed $\omega_{c,\rm early}$, raising $\Omega_{m,0}$ from $0.273$ to $0.318$ to bridge BAO and SN without needing $c_{\rm EDE}>0$. Starting below $z_{\rm on}\approx 310$ concentrates transfer too close to the BAO/SN redshift range, running directly into the low-$z$ shape wall.
3. **RSD–tension trade-off along the $Q_c(a_{\rm on}=0, c_{\rm EDE}=0)$ frontier** (optimizing $\alpha$ continuously at fixed $\xi$):
   - $\xi=-0.008$ ($\alpha=0.9719$): $\mathcal{T}_{\max}=2.57\sigma, H_0=71.53, S_8=0.808, \chi^2_{f\sigma_8}=4.57$;
   - $\xi=-0.014$ ($\alpha=0.9610$): **$\mathcal{T}_{\max}=1.99\sigma, H_0=72.04, S_8=0.796, Y_{0.5}/Y_{\rm P18}=0.963, \chi^2_{f\sigma_8}=6.06$** ($\Delta\chi^2=+1.61$, $f_{\rm de}(z_*)=0.30\%$);
   - $\xi=-0.018$ ($\alpha=0.9543$): $\mathcal{T}_{\max}=1.80\sigma, H_0=72.29, S_8=0.786, Y_{0.5}/Y_{\rm P18}=0.950, \chi^2_{f\sigma_8}=7.49$;
   - $\xi=-0.02595$ ($\alpha=0.9427$): $\mathcal{T}_{\max}=1.59\sigma, H_0=72.56, S_8=0.762, Y_{0.5}/Y_{\rm P18}=0.919, \chi^2_{f\sigma_8}=11.61$.
4. **$c_{\rm EDE}$ sweep for $Q_c(a_{\rm on}=0, w=-1)$:** Increasing $c_{\rm EDE}$ from $0.0\to 2.8$ moves the continuous minimax smoothly across:
   - $c_{\rm EDE}=0.0$: $\mathcal{T}_{\max}=1.59\sigma$, $H_0=72.56$, $S_8=0.762$, $\chi^2_{f\sigma_8}=11.54$;
   - $c_{\rm EDE}=0.5$: $\mathcal{T}_{\max}=1.31\sigma$, $H_0=72.94$, $S_8=0.789$, $Y_{0.5}/Y_{\rm P18}=0.952$, $\chi^2_{f\sigma_8}=8.18$;
   - **$c_{\rm EDE}=1.0$:** $\alpha=0.9435, \xi=-0.0202$: **$\mathcal{T}_{\max}=1.11\sigma$** (`PB=1.11, PS=0.58, BS=1.11, H0=0.24`), $H_0=73.38$, $S_8=0.815$, $Y_{0.5}/Y_{\rm P18}=0.983$, $\chi^2_{f\sigma_8}=5.76$, $f_{\rm de}(z_*)=0.44\%$ (`pp1657`: $1.14\sigma$);
   - $c_{\rm EDE}=1.5$: $\mathcal{T}_{\max}=1.06\sigma$, $S_8=0.837$ ($>0.8314$); $c_{\rm EDE}=2.0$: $1.10\sigma, S_8=0.855$; $c_{\rm EDE}=2.38$: $1.12\sigma, S_8=0.868$.
   Thus mild EDE compensation ($c_{\rm EDE}\sim 0.5\text{–}1.0$) balances the RSD oversuppression of $c_{\rm EDE}=0$ against the $S_8$ excess of $c_{\rm EDE}=2.38$, though full Boltzmann CMB lensing and early-ISW tests of $f_{\rm de}(z_*)\approx 0.3\text{–}0.55\%$ remain open.

### 3.4 Class (c): Minimax Sign-Switching $\xi(z)$ and Arbitrary Smooth $E(z)$ ($z\in[0,3.5]$)

- **2-stage sign-switching $\xi(z)=(\xi_1,\xi_2,z_t)$ (minimized directly on $\mathcal{T}_{\max}$):**
  - At $c_{\rm EDE}=0, z_{\rm on}=z_*$, `Qc` reaches $\mathcal{T}_{\max}=1.53\sigma$ ($\alpha=0.9397, \xi_1=-0.028, \xi_2=-0.014, z_t=1.91$, $H_0=72.80, S_8=0.760, \chi^2_{f\sigma_8}=10.85$): keeping $\xi_1<0$ at high $z$ while tapering $|\xi_2|$ at low $z$ slightly eases both low-$z$ shape tension and RSD.
  - At $c_{\rm EDE}=0, z_{\rm on}=10$, continuous minimax stays at $2.87\sigma$ (`Qc`: $\xi_1=-0.017, \xi_2=-0.008, z_t=1.03$) and $2.85\sigma$ (`Qde`).
  - At $c_{\rm EDE}=2.38$, `Qc` reaches $1.13\sigma$ ($z_*$, $S_8=0.870$) and $1.70\sigma$ ($z_{\rm on}=10$, $S_8=0.868$), failing $S_8\le 0.8314$.
- **Model-independent 5-node cubic-spline $E(z)$ ($z\in[0,3.5]$, $s(z)=0$ for $z\ge 3.5$):**
  - `Plc4D` ($c_{\rm EDE}=0$): joint-$\chi^2$ min gives $\mathcal{T}_{\max}=3.56\sigma$; direct **minimax** gives $\mathcal{T}_{\max}=2.94\sigma$ ($\alpha=0.9857, H_0=70.76, \mathrm{PB}=2.94\sigma, \mathrm{PS}=2.58\sigma, \mathrm{BS}=2.94\sigma, \sigma_{H_0}=2.80\sigma$), independently confirming that low-$z$ ($z\le 3.5$) expansion freedom alone cannot clear $2\sigma$ at $c_{\rm EDE}=0$.
  - `Plc4D_EDE` ($c_{\rm EDE}=2.38$): joint-$\chi^2$ min gives $2.52\sigma$; direct minimax gives $\mathcal{T}_{\max}=2.06\sigma$ ($\alpha=0.9796, H_0=71.43, \mathrm{PB}=2.06\sigma, \mathrm{PS}=1.73\sigma, \mathrm{BS}=2.06\sigma, \sigma_{H_0}=2.02\sigma$).
  - `PlcShift3D`: joint-$\chi^2$ min gives $2.06\sigma$; direct minimax gives $0.06\sigma$ ($\alpha=0.9651, H_0=73.19$) once $\omega_c$ is completely unconstrained.

### 3.5 Perturbation Prescription Comparison ($\omega_{c,\rm early}=0.120$, $h=0.69$, $z_{\rm on}=10$)

| Kernel | $\xi$ | $w$ | Prescription | $\Omega_{m,0}$ | $\sigma_8$ | $S_8$ | $Y(0.5)/Y_{\rm P18}$ | $\chi^2_{f\sigma_8}$ |
| --- | ---: | ---: | --- | ---: | ---: | ---: | ---: | ---: |
| `Qc` | $-0.05$ | $-1.00$ | `geodesic` | 0.3325 | 0.7502 | 0.7898 | 0.951 | 11.24 |
| `Qc` | $-0.05$ | $-1.00$ | `local` | 0.3325 | 0.8050 | 0.8475 | 1.009 | 5.11 |
| `Qc` | $-0.05$ | $-1.05$ | `fluid` ($u_{\rm de}^\nu$) | 0.3325 | 0.2912 | 0.3065 | 0.382 | 218.43 |
| `Qc` | $+0.05$ | $-1.00$ | `geodesic` / `local` | 0.2719 | 0.8849 / 0.8255 | 0.8425 / 0.7859 | 1.023 / 0.965 | 4.32 / 3.49 |
| `Qde` | $-0.05$ | $-1.00 / -1.05$ | `geo` / `loc` / `fluid` | 0.3120 | 0.7874 / 0.7874 / 0.7951 | 0.8030 / 0.8030 / 0.8109 | 0.980 / 0.980 / 0.990 | 5.96 / 5.96 / 4.99 |
| `Qde` | $+0.05$ | $-1.00 / -0.95$ | `geo` / `loc` / `fluid` | 0.2887 | 0.8458 / 0.8458 / 0.8413 | 0.8298 / 0.8298 / 0.8254 | 0.993 / 0.993 / 0.987 | 4.07 / 4.07 / 4.13 |
| `Qtot` | $-0.05$ | $-1.00 / -1.05$ | `geo` / `loc` / `fluid` | 0.3443 | 0.7267 / 0.7797 / 0.2799 | 0.7785 / 0.8353 / 0.2999 | 0.945 / 1.002 / 0.380 | 15.15 / 6.84 / 229.06 |

## 4. Convergence Audit (`convergence_check.py` / `convergence_results.json`)

1. **Distance quadrature & SN $z$-grid:** `GL(64,96), nz=218` (`prod`: $\chi^2_{\rm tot}=2318.539353$, $I_*=3.36106540$) vs `GL(128,192), nz=798` ($2318.498880$, $0.002\%$; $I_*=3.36106550$, $3\times 10^{-8}$).
2. **Linear growth ODE:** `momentum` (`w=-0.90, gd=0.5`) agrees to 6 digits (`S8=0.609703`) across `rtol=1e-7..1e-9` and `a_init=1e-3..3e-4`; `geodesic`/`fluid` agree to 6 digits in `rtol` (`1e-7 -> 1e-9`), with $+0.87\%$ early-radiation normalization shift from `a_init=1e-3 -> 3e-4`; for `Qc(a_on=0, c_EDE=0)`, `rtol=1e-7` vs `1e-9` at `a_init=1e-3` agree to 6 digits (`S8=0.762030, chi2_fs8=11.6034`), shifting by only `-0.19%` (`S8=0.760616, chi2_fs8=11.7875`) at exact `a_init=1/1091` ($z_*=1090$), whereas continuing transfer pre-recombination to `a_init=3e-4` deepens suppression further (`S8=0.740690, chi2_fs8=14.5957`).
3. **Multi-start optimization:** `n_starts = 1, 2, 5, 10` agree to 6+ digits (`chi2_joint=1427.524968`, `H0=71.6231`).
4. **CPL RK4 step-size:** `n_rk=800 -> 1600` agrees to $0.008\%$ (and uncoupled CPL $\xi=0$ now uses the exact closed-form analytic solution).

## 5. Comparison with Prior Literature

- **Zhou et al. (Jun 2026, PRD), [arXiv:2606.12822](https://arxiv.org/abs/2606.12822):** Scale–shape obstruction for $\{\alpha, \beta_{\rm damp}, w(z)\}$; reproduced Table 1 within $0.05\text{–}0.3\;\mathrm{km\,s^{-1}\,Mpc^{-1}}$ in $H_0$.
- **Sabogal et al. (Jul/Nov 2026, PRD), [arXiv:2607.21244](https://arxiv.org/abs/2607.21244):** Nonparametric GP shape wall ($\delta H_0/H_0 \lesssim 2.07\%$ conservative / $3.67\%$ permissive). Our minimax 5-node $E(z)$ ($z\le 3.5$) extends this directly to pairwise $(T_{\rm PB}, T_{\rm PS}, T_{\rm BS})$ across $c_{\rm EDE}$.
- **Giarè & Sakstein (Oct 2026), [arXiv:2610.37836](https://arxiv.org/abs/2610.37836):** Full CLASS+Cobaya MCMC for EDE+$Q\propto H\rho_{\rm fld}$ ($\xi_{\rm GS}\le 0$, CDM$\to$DE) on DES-Dovekie (Table 2 corresponds to $\alpha_{\rm abs}=0.9686, c_{\rm abs}=1.97$). We extend to Pantheon+, all 3 kernels, both signs, pure momentum exchange, and the exact kernel-dependent linear-response law.
- **Gao, Xue & Zhang (Nov 2026), [arXiv:2611.11835](https://arxiv.org/abs/2611.11835):** Full CLASS+Cobaya MCMC for geodesic vacuum$\to$DM/DR exchange ($\bar m H^\alpha$) + EDE on Planck+DESI DR2+Pantheon+(+SH0ES) + KiDS-Legacy shear ($\Delta\chi^2_{\rm KiDS}=+17.1$ to $+19.7$). Our continuous scans show that late-onset $Q_c$ ($z_{\rm on}\le 10$) cannot reconcile distances and $S_8$ together, whereas recombination-onset $Q_c$ ($z_{\rm on}>300$) opens a compressed-CMB window at $c_{\rm EDE}\sim 0\text{–}1$ with strong RSD/early-DE sensitivity, and elastic momentum exchange suppresses $Y(0.5)$ at $c_{\rm EDE}=2.38$.
- **arXiv:2505.23382 (May 2025):** EDE + $Q\propto H\rho_{\rm de}$ (DE$\to$DM) gave $H_0=70.00\pm 0.89$, $S_8=0.815$, consistent with our `Q_de` negative finding.

## 6. Weakest Steps & What Remains Open

1. **Compressed CMB only (primary limitation):** We do not run full Boltzmann high-$\ell$ Planck `plik_lite`, ACT DR6, SPT-3G D1, lowE, CMB lensing, or ISW likelihoods. This is crucial both for the `Plc4D_EDE(c_EDE)` momentum-exchange candidate (which omits explicit $f_{\rm EDE}$ CMB penalties and late ISW/lensing feedback) and for the high-$z$ $Q_c/Q_{\rm tot}$ ($a_{\rm on}=0$) candidates (which carry $f_{\rm de}(z_*)=0.30\text{–}0.55\%$ early tracking DE throughout matter domination and strong linear growth suppression that directly alters CMB lensing $C_\ell^{\phi\phi}$ and early ISW).
2. **No tomographic weak-lensing $\xi_\pm(\theta)$ likelihood:** Growth is audited via $S_8(0)$, $Y(z=0.5)/Y_{\rm P18}$, and 4 SDSS DR16 $f\sigma_8(z)$ points (linear EH98 transfer ratio), not full nonlinear `HMCode` tomographic cosmic shear (KiDS-Legacy / DES Y6).
3. **Still open:** Full Boltzmann+MCMC and nonlinear cosmic-shear test of the two surviving compressed-CMB candidate classes: (a) axion-like EDE ($\alpha\approx 0.976, c_{\rm EDE}\approx 2.38$) + $w\approx -0.97$ + elastic DM–DE momentum exchange (Thomson-like $g_0\approx 0.35\text{–}0.45$), and (b) sound-horizon reduction ($\alpha\approx 0.943\text{–}0.961, c_{\rm EDE}\approx 0\text{–}1.0$) + high-$z$ geodesic DE$\to$CDM transfer ($Q_c$, $\xi\approx -0.014$ to $-0.026$ from $z_*$), reporting exact pairwise $(T_{\rm PB}, T_{\rm PS}, T_{\rm BS})$, CMB lensing, ISW, and RSD constraints.

## 7. Reproduction Commands

With the public DESI DR2, Pantheon+, and SDSS DR16 datasets in place (SHA-256 prefixes in Sec. 1), run from this directory:

```bash
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 python3 dark_sector_models.py
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 python3 prove_no_go_bounds.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 run_continuous_minimax.py
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 python3 convergence_check.py
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 python3 run_targeted_final.py
```
