# PC-008161: Joint Distance Concordance from Linked Early and Late Dark-Sector Physics

## Summary & Scope (Honest `partial` Verdict)

We present an exact analytical and numerical audit of linked pre-recombination sound-horizon reduction ($\alpha \equiv r_s^{\rm mod}/r_s^{\Lambda{\rm CDM}}$) combined with post-recombination dark-matter–dark-energy (DM–DE) **momentum exchange** or **linear energy exchange** against compressed Planck CMB priors, exact DESI DR2 BAO (13 points, full covariance), exact Pantheon+ SNe Ia (1580 SNe, full `STAT+SYS` covariance with SH0ES $M_B = -19.253 \pm 0.027$; also checked on the 1657-SN Pantheon+SH0ES sample with 77 Cepheid calibrators), SH0ES ($H_0 = 73.17 \pm 0.86\;\mathrm{km\,s^{-1}\,Mpc^{-1}}$; also checked vs $73.04 \pm 1.04$), and SDSS DR16 LRG+QSO RSD $f\sigma_8(z)$ ($z = 0.38, 0.51, 0.698, 1.48$).

**Why `partial` (not full-CMB `result`):** All CMB likelihoods here are **compressed** (`Plc4D` $[100\theta_*,\omega_b,\omega_c]$ with $n_s$ marginalized, `Plc4D_P18`, `Plc4D_EDE(c_{\rm EDE})`, and `PlcShift3D` $[R,\ell_A,\omega_b]$). We did **not** rerun full Boltzmann high-$\ell$ Planck `plik_lite`, ACT DR6, SPT-3G D1, lowE, CMB lensing, or tomographic cosmic-shear likelihoods (e.g., KiDS-Legacy $\xi_\pm$). Within this explicitly stated compressed-CMB scope, our findings establish **both** a sharp negative theorem **and** a sharp positive compressed-CMB escape hatch:

1. **Exact background theorem & `5.14×` amplification law (proved symbolically & numerically):**
   - Pure post-recombination momentum exchange ($Q_E=0$, $Q_{\rm mom}^\nu = R(u_c^\nu - u_{\rm de}^\nu)$) vanishes identically on FLRW backgrounds (and vanishes identically in perturbations for $w=-1$). Hence all distance observables and pairwise tensions $(T_{\rm PB}, T_{\rm PS}, T_{\rm BS})$ and $T_{H_0}$ are **strictly identical** to uncoupled $(\alpha, w(a))$.
   - For **any** post-recombination energy transfer $Q(a)$ ($\nabla_\mu T_c^{\mu\nu}=-Q^\nu$, $\nabla_\mu T_{\rm de}^{\mu\nu}=+Q^\nu$; $Q>0$ is CDM$\to$DE), the exact integrated shift is $\Omega_{c,\rm early}^{\rm eff} = \Omega_{c,0} + \Delta\Omega_m^Q$, with $\Delta\Omega_m^Q = \rho_{\rm cr,0}^{-1}\int_{a_*}^1 a^2 (Q/H)\,da$. At fixed $(\theta_*, \omega_{m,\rm early}, w=-1)$ around $\Omega_m = 0.30$ ($I_* = 3.1946$, $S \equiv \partial\ln I_*/\partial\Omega_m = -1.342$, $1+2\Omega_m S = 0.195$), the exact coupled Jacobian yields:
     $$\frac{d\ln H_0}{d(\Delta\Omega_m^Q)} = \frac{-S}{1+2\Omega_m S} = +6.896, \qquad \frac{d\Omega_{m,0}}{d(\Delta\Omega_m^Q)} = \frac{-1}{1+2\Omega_m S} = -5.138.$$
     Thus every $+0.01$ of net post-recombination CDM$\to$DE transfer drives $\Omega_{m,0}$ *down* by $0.051$, analytically explaining why SN data strongly disfavor $\Delta\Omega_m^Q > 0$ (extending Giarè & Sakstein 2026, arXiv:2610.37836, from DES-Dovekie to Pantheon+ and all three $Q$ kernels).
2. **Negative result across the uniform-$\alpha$ ($c_{\rm EDE}=0$) and mild-EDE ($c_{\rm EDE}\le 2.00$) regimes:**
   Define the minimax tension $\mathcal{T}_{\max} \equiv \max\{\sigma_{\rm PB}, \sigma_{\rm PS}, \sigma_{\rm BS}, \sigma_{H_0}\}$ (pairwise $\chi^2$ with $\mathrm{dof}=2$ converted to Gaussian-equivalent $\sigma$; SH0ES $|H_0-73.17|/0.86$). Passing PC-008161 requires $\mathcal{T}_{\max} < 2.0$ **and** $S_8 \le S_8^{\Lambda{\rm CDM,P18}} = 0.8314$.
   - Under `Plc4D` ($c_{\rm EDE}=0$, uniform $\alpha$ rescaling): **every** model tested fails with $\mathcal{T}_{\max} \ge 2.83\sigma$ for $z_{\rm on}=10$ (and $\ge 2.18\sigma$ for $z_{\rm on}=z_*$): $\Lambda$CDM$+\alpha$ ($T_{\rm tot}=21.79$, $3.69\sigma$), $w$CDM$+\alpha+$momentum ($2.83\sigma$), CPL$+\alpha$ ($3.78\sigma$), $Q_c/Q_{\rm de}/Q_{\rm tot}$ with $w=-1$ ($2.98\text{–}3.07\sigma$ at $z_{\rm on}=10$; $2.18\text{–}3.04\sigma$ at $z_{\rm on}=z_*$), free constant $w$ of both signs (both doom-stable and unrestricted, $2.83\text{–}3.12\sigma$), 2-stage sign-switching $\xi(z)=(\xi_1,\xi_2,z_t)$ ($3.60\text{–}4.45\sigma$), and a model-independent 5-node cubic-spline $E(z)$ at joint $\chi^2$ minimum ($\mathrm{PS}=3.02\sigma$, $H_0=3.12\sigma$).
   - Under EDE early-ISW compensation $\delta\omega_c/\omega_c = c_{\rm EDE}(\alpha^{-1}-1)$, `wCDM+α+momentum` crosses $\mathcal{T}_{\max}=2.0\sigma$ sharply between $c_{\rm EDE}=2.00$ ($\mathcal{T}_{\max}=2.03\sigma$) and $c_{\rm EDE}=2.38$ ($\mathcal{T}_{\max}=1.81\sigma$). Note that `2610.37836` Table 2 (`r_d=142.47, ω_c=0.1274, H_0=70.92`) corresponds to $\alpha_{\rm abs}=0.9686, c_{\rm abs}=1.97$ (still just below the $2.00\text{–}2.38$ crossing, $\mathcal{T}_{\max}\approx 2.03\sigma$, **fails**), whereas Pedrotti et al. / `2611.11835` Table 4 (`f_EDE=0.138, ω_c=0.1335, H_0=72.65`) corresponds to $c_{\rm EDE}\approx 2.38\text{–}2.48$.
   - Even at $c_{\rm EDE}=2.38$, **all** energy-transfer couplings tested fail jointly meeting $\mathcal{T}_{\max}<2\sigma$, $S_8 \le 0.8314$, and $f\sigma_8$ consistency:
     - $w=-1$ geodesic $Q_c/Q_{\rm de}/Q_{\rm tot}$ at $z_{\rm on}=10$ or $z_*$ (best distance points have $S_8 = 0.843\text{–}0.866$, $Y(0.5)/Y_{\rm P18}=1.03\text{–}1.05$);
     - Targeted 64-point $\bar{m}$EDE grid ($Q_c$, $\xi<0$, $z_{\rm on}\in\{10,2,0.7\}$, $\alpha\in[0.945,0.975]$, $\xi\in[-0.45,-0.03]$): **0/64** points satisfy both $\mathcal{T}_{\max}<2.0$ and $S_8\le 0.8314$ (0/64 with $Y(0.5)/Y_{\rm P18}\le 1.00$);
     - Free-$w$ $Q_c/Q_{\rm de}/Q_{\rm tot}$ (both signs): `Q_de` and geodesic `Q_c/Q_tot` stay at $S_8=0.852\text{–}0.880$, while $u_{\rm de}^\nu$ fluid transfer for $Q_c, Q_{\rm tot}$ ($\xi<0, w<-1$) suffers severe $(1+w)^{-1}$ DE velocity-drag amplification giving $S_8=0.205\text{–}0.370$ ($\chi^2_{f\sigma_8}=185\text{–}296$ on 4 SDSS DR16 points, updated after fixing `f(z)`);
     - 2-stage sign-switching $\xi(z)$ (minimized on $\chi^2_{\rm joint}$, not minimax $\mathcal{T}_{\max}$): $\mathcal{T}_{\max}=2.08\text{–}2.78\sigma$, $S_8=0.884\text{–}0.940$.
3. **Sharp compressed-CMB escape hatch (requires full-CMB & cosmic-shear test):**
   - At $c_{\rm EDE}=2.38$, **pure elastic DM–DE momentum exchange** ($Q_E=0$) combined with EDE ($\alpha=0.9759$, $\omega_c=0.1296$) and mild quintessence ($w=-0.970$) gives:
     - $\sigma_{\rm PB}=1.81\sigma$, $\sigma_{\rm PS}=1.80\sigma$, $\sigma_{\rm BS}=1.81\sigma$ ($\sigma_{\rm BS,shape}=1.17\sigma$), $H_0=71.72\;\mathrm{km\,s^{-1}\,Mpc^{-1}}$ ($\sigma_{H_0}=1.69\sigma$ vs $73.17\pm 0.86$; $1.27\sigma$ vs $73.04\pm 1.04$). On `pp1657_SH0ES` (77 Cepheid calibrators): $\sigma_{\rm PB}=1.81\sigma$, $\sigma_{\rm PS}=1.82\sigma$, $\sigma_{\rm BS}=1.87\sigma$, $\sigma_{H_0}=1.69\sigma$.
     - With constant `drag_power=0` ($\Gamma_c/H = 0.10$, including the proper $\Delta n_s=+0.023$ EH98 tilt shift $+0.95\%$ and the fixed `dense_output` $f(z)$ derivative + $(1+w)$ factor in $\delta_{\rm de}'$): $S_8(0)=0.8100 \le 0.8314$, effective lensing amplitude $Y(z=0.5)/Y_{\rm P18}=0.9928 \le 1.000$ (unlike late-time vacuum decay in `2611.11835`), and SDSS DR16 $\chi^2_{f\sigma_8}=5.17$ (vs $4.45$ for Planck 2018 $\Lambda$CDM, 4 pts; $\Delta\chi^2_{f\sigma_8}=+0.72$).
     - **Important `drag_power=0` physics caveat:** holding $\Gamma_c/H=0.10$ constant back to $z=1000$ (where $\rho_{\rm de}/\rho_c\sim 10^{-9}$) forces unphysical $\Gamma_{\rm de}/H\sim 3\times 10^9$. Under the **physical Thomson-like scaling** $\Gamma_c/H = g_0(\rho_{\rm de}/\rho_{{\rm de},0})/(H/H_0)$, the escape hatch **still survives**: without tilt, $g_0=0.30$ gives $S_8=0.8136, Y_{0.5}/Y_{\rm P18}=1.0064, \chi^2_{f\sigma_8}=4.95$ and $g_0=0.35$ gives $S_8=0.8056, Y_{0.5}/Y_{\rm P18}=0.9994, \chi^2_{f\sigma_8}=5.87$; with $\Delta n_s=+0.023$ tilt, $g_0=0.45$ gives $S_8=0.7985, Y_{0.5}/Y_{\rm P18}=0.9964, \chi^2_{f\sigma_8}=7.15$ ($\Delta\chi^2_{f\sigma_8}=+2.70$ vs P18; $g_0=0.42$ hits $Y_{0.5}/Y_{\rm P18}=1.0007$).
   - Under `PlcShift3D` ($[R,\ell_A,\omega_b]$, $\omega_c$ completely unconstrained): $\alpha=0.9649, w=-0.995$ hits $\mathcal{T}_{\max}=1.17\sigma$ only at $\omega_c=0.1416$ ($+18\%$), $S_8=0.948$; suppressing $S_8$ to $0.797$ at $w=-0.995$ requires $\Gamma_{\rm drag}=0.40$ ($\chi^2_{f\sigma_8}=11.51$).

## 1. Data, Likelihoods & Baseline Reproduction of Zhou et al. (2026)

Public datasets (SHA-256 prefixes verified):
- DESI DR2 BAO (`CobayaSampler/bao_data/desi_bao_dr2`, 13 points): `desi_gaussian_bao_ALL_GCcomb_mean.txt` (`9ac154ab583ce759`), `..._cov.txt` (`252a143274c8a07c`). Unanchored $\Lambda$CDM fit: $\Omega_m = 0.29746$, $H_0 r_d = 10153.98\;\mathrm{km\,s^{-1}}$, $\chi^2 = 10.271$.
- Pantheon+ (`PantheonPlusSH0ES/DataRelease`, full `STAT+SYS` covariance): `Pantheon+SH0ES.dat` (`1cb0fc379ef066af`), `Pantheon+SH0ES_STAT+SYS.cov` (`abf806d966485e64`).
  - Primary sample (`pp1580_MB`, matching `2606.12822` Sec. II.2): $z_{\rm HD}>0.01$ & `IS_CALIBRATOR==0` ($N=1580$), analytically marginalizing $M_B = -19.253 \pm 0.027$. Unanchored fit: $\Omega_m = 0.33265$, $\chi^2 = 1386.403$; with $M_B$ prior: $H_0 = 73.245$, $\Omega_m = 0.33260$.
  - Shape-only $\Lambda$CDM BAO–SN gap: $\Delta\Omega_m = 0.03518$ (vs `0.037` quoted in `2606.12822` from MCMC posterior means; `0.33265` and `0.29746` match Brout+2022 and DESI DR2 Table IV within $0.07\sigma$), $T_{\rm BS,shape} = 3.126\text{–}3.14$ ($1.77\sigma$, 1 dof), strictly $\alpha$-invariant to $10^{-5}$.
  - Calibrator-host cross-check (`pp1657_SH0ES`): $(z_{\rm HD}>0.01)\lor(\mathrm{IS\_CALIBRATOR}=1)$, $N=1657$ (77 Cepheid host light curves using `CEPH_DIST`).
- Compressed Planck CMB priors (from `zhouzhihuan858508/Hubble-geometric-obstruction/code/likelihoods.py`):
  - `Plc4D`: $[100\theta_*, \omega_b, \omega_c]$ ($n_s$ marginalized via Schur complement; `1.041873 ± 0.000303`, `0.022360 ± 0.000178`, `0.119740 ± 0.001545`).
  - `Plc4D_P18`: standard Planck 2018 TT,TE,EE+lowE+lensing diagonal $[1.04110\pm 0.00031, 0.02237\pm 0.00015, 0.1200\pm 0.0012]$.
  - `Plc4D_EDE(c_EDE)`: `Plc4D` with $\omega_c^{\rm eff} = \omega_{c,\rm early} - c_{\rm EDE}\omega_{c,\rm obs}(\alpha^{-1}-1)$.
  - `PlcShift3D`: $[R, \ell_A, \omega_b]$ (`1.750235`, `301.4707`, `0.02235976`, exact $3\times 3$ precision matrix; $\omega_c$ unconstrained).
- SDSS DR16 LRG+QSO RSD $f\sigma_8(z)$ (`bao_data`, $z=[0.38, 0.51, 0.698, 1.48]$, full $4\times 4$ covariance subblock): Planck 2018 $\Lambda$CDM gives $\chi^2_{f\sigma_8}=4.45$ (corrected from `6.17` after fixing the 7-point `np.gradient` bug in `dark_sector_models.py` flagged by independent verification; `f(1.48)` moves from `0.883` to `0.927`, with zero effect on $D_0$, $\sigma_8$, $S_8$, $Y(0.5)$, or any distance/no-go result).
- Sound horizon calibration: Hu & Sugiyama (1996) $z_*$ offset to Planck 2018 ($z_*=1089.92$, $r_s^*=144.475\;\mathrm{Mpc}$ vs $144.43$) and Aubourg et al. (2015) $r_d$ calibrated to $147.09\;\mathrm{Mpc}$ at Planck 2018 ($\Omega_m=0.3152$, $\sigma_8=0.8111$, $S_8=0.8314$, $Y(0.5)=0.6383$).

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

Note on $T_{\rm BS}$: `2606.12822` reports $T_{\rm BS}=3.6$ at $\alpha=0.992$ because its 6-parameter MCMC frees $\omega_b$ in the BAO+SN chain (absorbing the $H_0$ gap through $r_d(\omega_b,\omega_c)$ and leaving only the shape tension); our $T_{\rm BS,shape}=3.14$ (1 dof) isolates that exact $\alpha$-invariant shape gap, while $T_{\rm BS}$ keeps $\omega_b=0.02236$. `pp1657_SH0ES` matches `pp1580_MB` closely (`min T_tot = 21.06` at $\alpha=0.992$, $H_0=70.06$, $\Omega_m=0.2926$). `Plc4D_P18` gives `min T_tot = 21.05` ($3.61\sigma$) at $\alpha=0.990$, $H_0=70.42$.

## 2. Exact Analytical Results (Verified with SymPy in `prove_no_go_bounds.py`)

Sign convention (matching `2610.37836` Eq. 14): $\nabla_\mu T_c^{\mu\nu} = -Q^\nu$, $\nabla_\mu T_{\rm de}^{\mu\nu} = +Q^\nu$. Thus $Q>0$ ($\xi>0$) transfers energy CDM$\to$DE (opposite sign to `2610.37836`'s $\xi_{\rm GS}$), and $Q<0$ ($\xi<0$) transfers DE$\to$CDM (same sign as `2611.11835`'s $\bar m<0$).

1. **Pure momentum exchange ($Q_E=0$):** For $Q_{\rm mom}^\nu = R(a)(u_c^\nu - u_{\rm de}^\nu)$ (requiring $1+w\neq 0$), homogeneity/isotropy force $u_c^\mu = u_{\rm de}^\mu = u^\mu$, so $Q_{\rm mom}^\nu \equiv 0$ on FLRW. Background $H(z), D_M(z), D_H(z), d_L(z), R, \ell_A$ are strictly independent of $\Gamma_{\rm drag}(a)$, and for $w=-1$ the perturbation drag also vanishes identically (verified numerically: $\Gamma_{\rm drag}=5.0, w=-1.0 \implies S_8 = 0.8314 = S_8^{\Lambda{\rm CDM}}$).
2. **Closed-form linear IDE background solutions** (all SymPy-verified to exact 0 residual and cross-checked vs `DOP853` to $<10^{-8}$ relative error across all 3 kernels $\times$ 4 $\xi$ $\times$ 3 $w$):
   - **M1 ($Q = \xi H \rho_c$):** $\rho_c = \rho_{c,0}a^{-3-\xi}$, $\rho_{\rm de} = \rho_{{\rm de},0}a^{-3(1+w)} + \frac{\xi}{3w-\xi}\rho_{c,0}(a^{-3-\xi}-a^{-3(1+w)})$. For $w=-1, \xi>0$ active from $z_*$, $\rho_{\rm de}(a)$ crosses zero at $a_{\rm neg}=[1+\frac{3+\xi}{\xi}\frac{\Omega_{{\rm de},0}}{\Omega_{c,0}}]^{-1/(3+\xi)}$ (e.g. $z_{\rm neg}=4.34$ at $\xi=0.05$).
   - **M2 ($Q = \xi H \rho_{\rm de}$):** $\rho_{\rm de} = \rho_{{\rm de},0}a^{-3(1+w)+\xi}$, $\rho_c = \rho_{c,0}a^{-3} + \frac{\xi}{\xi-3w}\rho_{{\rm de},0}(a^{-3}-a^{-3(1+w)+\xi})$. Positivity $\rho_c(a\to 0)>0$ for $w=-1$ requires $\xi > -3\Omega_{c,0}/(\Omega_{c,0}+\Omega_{{\rm de},0}) \approx -0.834$.
   - **M3 ($Q = \xi H (\rho_c+\rho_{\rm de})$):** exact $2\times 2$ matrix exponential with $\mathrm{tr}=-3w-6$, $\det=3(w\xi+3w+3)$, discriminant $\Delta = 3w(3w-4\xi)$ (oscillatory sign-changing densities for $w<0$ and $\xi<3w/4$, i.e. $\xi<-0.75$ at $w=-1$).
3. **Integrated density shift & doom factor:** SymPy confirms $a_*^3\rho_c(a_*)-\rho_{c,0} = \int_{a_*}^1 a^2 (Q/H)\,da$ identically on M1 and M2. For interacting fluids with $c_s^2=1$ and $w\neq -1$, Gavela+2009 / Valiviita+2008 doom-factor stability $d = -Q/[3H\rho_{\rm de}(1+w)] < 0$ requires $w>-1$ for $\xi>0$ and $w<-1$ for $\xi<0$ (geodesic vacuum $w=-1$ avoids $d$ via $\delta Q|_{\rm CDM}=0$).
4. **Linear perturbation growth validation:** Matched against published full-Boltzmann benchmarks:
   - `2611.11835` ($\Omega_m: 0.292\to 0.326$, geodesic $Q_c$, $z<10$): $\sigma_8: 0.818\to 0.746$ (paper `0.809 -> 0.747`), $S_8: 0.807\to 0.778$ (paper `0.797 -> 0.784`).
   - `2610.37836` (EDE-only, $\omega_c=0.1274, \omega_b=0.02260, H_0=70.92$): $S_8=0.859$ (paper Tab. 2: `0.850`).
   - `Q_c/Q_tot` with $\xi<0, w<-1$ under $u_{\rm de}^\nu$ fluid transfer: $\delta Q = \xi H \rho_c \delta_c$ forces quasi-static DE velocity $\theta_{\rm de} \approx [\xi/(1+w)](\rho_c/\rho_{\rm de})aE\,\delta_c$ (amplified by $\sim 50\times$ at $z=10$), creating a repulsive drag term in $\theta_c'$ that crushes $S_8$ to $0.21\text{–}0.42$ ($\chi^2_{f\sigma_8}=147\text{–}290$).

## 3. Main Results

### 3.1 Class (a): Pure Momentum Exchange & $c_{\rm EDE}$ Phase Transition (`wCDM + α + Γ_drag`)

Minimax optimization over $(\alpha, w)$ at each $c_{\rm EDE}$ (exact KKT equal-tension equilibrium):

| CMB mode | $c_{\rm EDE}$ | $\alpha^*$ | $w^*$ | $H_0$ | $\omega_{c,\rm early}$ | $\mathcal{T}_{\max}$ ($\sigma$) | $S_8(\Gamma=0)$ | Min $\Gamma_{\rm drag}$ for $S_8\le 0.831$ & $Y(0.5)/Y_{\rm P18}\le 1$ | $\chi^2_{f\sigma_8}$ (4 pts, fixed `f(z)`) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `Plc4D` | 0.00 | 0.9840 | $-0.979$ | 70.82 | 0.1238 | **2.83** | 0.827 | 0.01 ($S_8=0.819, Y_{0.5}=0.996$) | 3.66 |
| `Plc4D_EDE` | 1.00 | 0.9813 | $-0.976$ | 71.11 | 0.1257 | **2.49** | 0.839 | 0.03 ($S_8=0.818, Y_{0.5}=0.996$) | 3.89 |
| `Plc4D_EDE` | 1.50 | 0.9796 | $-0.973$ | 71.29 | 0.1269 | **2.28** | 0.846 | 0.05 ($S_8=0.813, Y_{0.5}=0.992$) | 4.34 |
| `Plc4D_EDE` | 2.00 | 0.9776 | $-0.972$ | 71.52 | 0.1283 | **2.03** | 0.855 | 0.08 ($S_8=0.806, Y_{0.5}=0.986$) | 5.18 |
| **`Plc4D_EDE`** | **2.38** | **0.9759** | **$-0.970$** | **71.72** | **0.1296** | **1.81** | 0.863 | **0.08** (0.10 w/ $\Delta n_s=+0.023$: $S_8=0.810, Y_{0.5}=0.993$) | **4.78** (5.17) |
| `Plc4D_EDE` | 2.80 | 0.9737 | $-0.968$ | 71.98 | 0.1313 | **1.54** | 0.874 | 0.12 ($S_8=0.802, Y_{0.5}=0.984$) | 6.17 |
| `PlcShift3D` | free | 0.9649 | $-0.995$ | 73.56 | 0.1416 | **1.17** | 0.948 | 0.40 ($S_8=0.797, Y_{0.5}=0.999$) | 11.51 |

Applying the proper $\Delta n_s = +0.023$ tilt ($n_s = 0.988$ in numerator vs $0.965$ in reference) multiplies EH98 $\sigma_8$ by `1.00952` ($+0.95\%$), shifting the required `drag_power=0` drag at $c_{\rm EDE}=2.38$ from $\Gamma_{\rm drag}=0.08$ to $0.10$ ($S_8=0.8100$, $Y(0.5)/Y_{\rm P18}=0.9928$, $\chi^2_{f\sigma_8}=5.17$ vs Planck 2018 $\Lambda$CDM $4.45$; $\Delta\chi^2_{f\sigma_8}=+0.72$). Under the **physical Thomson-like scaling** $\Gamma_c/H = g_0(\rho_{\rm de}/\rho_{{\rm de},0})/(H/H_0)$ (avoiding the unphysical $z=1000$ $\Gamma_{\rm de}/H\sim 3\times 10^9$ implied by `drag_power=0`), the exact same escape-hatch point gives: $g_0=0.30$ (`no tilt`: $S_8=0.8136, Y_{0.5}/Y_{\rm P18}=1.0064, \chi^2_{f\sigma_8}=4.95$), $g_0=0.35$ (`no tilt`: $S_8=0.8056, Y_{0.5}/Y_{\rm P18}=0.9994, \chi^2_{f\sigma_8}=5.87$), and with $\Delta n_s=+0.023$ tilt: $g_0=0.45$ ($S_8=0.7985, Y_{0.5}/Y_{\rm P18}=0.9964, \chi^2_{f\sigma_8}=7.15$, $\Delta\chi^2_{f\sigma_8}=+2.70$). On `pp1657_SH0ES`, this same distance point gives $(\sigma_{\rm PB}, \sigma_{\rm PS}, \sigma_{\rm BS}, \sigma_{H_0}) = (1.81, 1.82, 1.87, 1.69)\sigma$ (all $<2\sigma$).

Note: CPL+$\alpha$ joint $\chi^2$ minima are (`Plc4D`): $\alpha=0.9883, w_0=-0.945, w_a=-0.099, H_0=69.92$ ($\sigma_{H_0}=3.78\sigma, \mathrm{BS}=3.47\sigma, \mathrm{PS}=2.92\sigma$); (`Plc4D_EDE c=2.38`): $\alpha=0.9765, w_0=-0.926, w_a=-0.095, H_0=71.12$ ($\sigma_{H_0}=2.39\sigma, \mathrm{BS}=2.10\sigma$); (`PlcShift3D`): $\alpha=0.9639, w_0=-0.861, w_a=-0.485, H_0=73.01, S_8=0.973$ ($\mathrm{PB}=0.22\sigma, \mathrm{PS}=0.10\sigma, \mathrm{BS}=0.06\sigma$).

### 3.2 Class (b): Linear Energy-Transfer Couplings ($Q_c, Q_{\rm de}, Q_{\rm tot}$, Both Signs)

Representative minimax results (`results_final.json`; 319 valid Pareto scan points in `results_pareto.npz`):

- **`w = -1` geodesic vacuum, `Plc4D` ($c_{\rm EDE}=0$):**
  - $z_{\rm on}=10$: $Q_c$ $\mathcal{T}_{\max}=2.98\sigma$ ($\alpha=0.980,\xi=-0.02,S_8=0.817$); $Q_{\rm de}$ $3.04\sigma$ ($\alpha=0.986,\xi=-0.05,S_8=0.813$); $Q_{\rm tot}$ $3.07\sigma$ ($\alpha=0.980,\xi=-0.02,S_8=0.811$).
  - $z_{\rm on}=z_*$: $Q_c$ $2.18\sigma$ ($\alpha=0.955,\xi=-0.02,H_0=71.82,S_8=0.770$); $Q_{\rm de}$ $3.04\sigma$; $Q_{\rm tot}$ $2.26\sigma$ ($\alpha=0.955,\xi=-0.02,S_8=0.764$).
- **`w = -1` geodesic vacuum, `Plc4D_EDE` ($c_{\rm EDE}=2.38$):**
  - $z_{\rm on}=10$: $Q_c$ $\mathcal{T}_{\max}=1.71\sigma$ ($\alpha=0.970,\xi=-0.02,H_0=72.32,\mathbf{S_8=0.866},Y_{0.5}/Y_{\rm P18}=1.048$); $Q_{\rm de}$ $2.34\sigma$ ($S_8=0.843$); $Q_{\rm tot}$ $1.74\sigma$ ($\mathbf{S_8=0.860},Y_{0.5}/Y_{\rm P18}=1.044$).
  - $z_{\rm on}=z_*$: $Q_c$ $2.67\sigma$ ($S_8=0.858$); $Q_{\rm de}$ $2.34\sigma$ ($S_8=0.843$); $Q_{\rm tot}$ $2.67\sigma$ ($S_8=0.858$).
- **Targeted 64-point $\bar{m}$EDE grid (`2611.11835`-like: $Q_c, \xi<0, w=-1$, $z_{\rm on}\in\{10,2,0.7\}$, $c_{\rm EDE}=2.38$):** **0/64** points pass ($\mathcal{T}_{\max}<2.0 \land S_8\le 0.8314$). Only 1 point has $\mathcal{T}_{\max}<2.0$ ($z_{\rm on}=2, \alpha=0.975, \xi=-0.06$: $\mathcal{T}_{\max}=1.98\sigma, S_8=0.854, Y_{0.5}/Y_{\rm P18}=1.037$). Larger $|\xi|$ drops $S_8$ only at the cost of massive distance tension (e.g., $z_{\rm on}=10,\alpha=0.955,\xi=-0.15 \implies S_8=0.740$, $\Omega_m=0.415$, $\mathcal{T}_{\max}=10.68\sigma$, $\chi^2_{f\sigma_8}=41.59$; $z_{\rm on}=0.7,\alpha=0.955,\xi=-0.45 \implies S_8=0.871, Y_{0.5}/Y_{\rm P18}=1.114, \mathcal{T}_{\max}=6.52\sigma$).
- **Free constant $w$ (both doom-stable and unrestricted, $z_{\rm on}=10$):**
  - `Plc4D`: $Q_c$ neg (`doom`/`free`) $3.11\sigma$ ($S_8=0.343$ fluid, $\chi^2_{f\sigma_8}=192.00$ / $0.808$ geo); $Q_{\rm de}$ pos/neg $2.83\text{–}2.95\sigma$ (collapses onto the $w$CDM degeneracy $3(1+w)-\xi\approx\text{const}$); $Q_{\rm tot}$ neg $3.12\sigma$ ($S_8=0.423$ fluid, $\chi^2_{f\sigma_8}=147.86$ / $0.800$ geo).
  - `Plc4D_EDE (c=2.38)`: $Q_c$ neg `doom` $1.86\sigma$ ($S_8=0.205, \chi^2_{f\sigma_8}=295.87$ — ruled out by RSD!), `free` $1.86\sigma$ ($S_8=0.862$); $Q_{\rm de}$ pos $1.82\sigma$ ($S_8=0.875\text{–}0.880$); $Q_{\rm de}$ neg $1.82\text{–}2.18\sigma$ ($S_8=0.852\text{–}0.854$); $Q_{\rm tot}$ neg `doom` $1.85\sigma$ ($S_8=0.370, \chi^2_{f\sigma_8}=185.12$), `free` $1.85\sigma$ ($S_8=0.856$).

### 3.3 Class (c): Sign-Switching $\xi(z)=(\xi_1,\xi_2,z_t)$ and Arbitrary Smooth $E(z)$

- **2-stage sign-switching $\xi(z)$ (joint $\chi^2$ minimum, $z_t\ge 0.2$ and $z_t\ge 0.02$):**
  - `Plc4D`: $\mathcal{T}_{\max}=3.60\text{–}4.45\sigma$ across all 3 kernels (joint $\chi^2$ prefers $\xi_2>0$ at low $z$, which worsens PB/PS tension).
  - `Plc4D_EDE (c=2.38)`: $\mathcal{T}_{\max}=2.08\text{–}2.78\sigma$, $S_8=0.884\text{–}0.940$, $Y_{0.5}/Y_{\rm P18}=1.026\text{–}1.045$.
- **Model-independent 5-node cubic-spline $E(z)$ (arbitrary post-recombination $Q(a)$, $z\in[0,3.5]$):**
  - `Plc4D`: $\alpha=0.9897$, $H_0=70.49$, $\chi^2_{\rm joint}=1420.67$, $\mathrm{PB}=1.54\sigma$, $\mathrm{PS}=3.02\sigma$, $\mathrm{BS}=0.50\sigma$, $\sigma_{H_0}=3.12\sigma$.
  - `Plc4D_EDE (c=2.38)`: $\alpha=0.9768$, $H_0=72.16$, $\chi^2_{\rm joint}=1412.55$, $\mathrm{PB}=2.52\sigma$, $\mathrm{PS}=2.33\sigma$, $\mathrm{BS}=1.05\sigma$, $\sigma_{H_0}=1.18\sigma$.
  - `PlcShift3D`: $\alpha=0.9785$, $H_0=72.20$, $\chi^2_{\rm joint}=1406.04$, $\mathrm{PB}=0.11\sigma$, $\mathrm{PS}=2.06\sigma$, $\mathrm{BS}=0.40\sigma$, $\sigma_{H_0}=1.13\sigma$.

### 3.4 Perturbation Prescription Comparison ($\omega_{c,\rm early}=0.120$, $h=0.69$, $z_{\rm on}=10$)

| Kernel | $\xi$ | $w$ | Prescription | $\Omega_{m,0}$ | $\sigma_8$ | $S_8$ | $Y(0.5)/Y_{\rm P18}$ | $\chi^2_{f\sigma_8}$ (fixed `f(z)`) |
| --- | ---: | ---: | --- | ---: | ---: | ---: | ---: | ---: |
| `Qc` | $-0.05$ | $-1.00$ | `geodesic` | 0.3325 | 0.7502 | 0.7898 | 0.951 | 11.24 |
| `Qc` | $-0.05$ | $-1.00$ | `local` | 0.3325 | 0.8050 | 0.8475 | 1.009 | 5.11 |
| `Qc` | $-0.05$ | $-1.05$ | `fluid` ($u_{\rm de}^\nu$) | 0.3325 | 0.2912 | 0.3065 | 0.382 | 218.43 |
| `Qc` | $+0.05$ | $-1.00$ | `geodesic` / `local` | 0.2719 | 0.8849 / 0.8255 | 0.8425 / 0.7859 | 1.023 / 0.965 | 4.32 / 3.49 |
| `Qde` | $-0.05$ | $-1.00 / -1.05$ | `geo` / `loc` / `fluid` | 0.3120 | 0.7874 / 0.7874 / 0.7951 | 0.8030 / 0.8030 / 0.8109 | 0.980 / 0.980 / 0.990 | 5.96 / 5.96 / 4.99 |
| `Qde` | $+0.05$ | $-1.00 / -0.95$ | `geo` / `loc` / `fluid` | 0.2887 | 0.8458 / 0.8458 / 0.8413 | 0.8298 / 0.8298 / 0.8254 | 0.993 / 0.993 / 0.987 | 4.07 / 4.07 / 4.13 |
| `Qtot` | $-0.05$ | $-1.00 / -1.05$ | `geo` / `loc` / `fluid` | 0.3443 | 0.7267 / 0.7797 / 0.2799 | 0.7785 / 0.8353 / 0.2999 | 0.945 / 1.002 / 0.380 | 15.15 / 6.84 / 229.06 |

(`Qc`/`Qtot` with $\xi=+0.05, w=-0.95, z_{\rm on}=10$ hit $\rho_{\rm de}<0$ before $z=10$ and are cleanly excluded.)

## 4. Convergence Audit (`convergence_check.py` / `convergence_results.json`)

1. **Distance quadrature & SN $z$-grid** ($\alpha=0.992, Q_{\rm tot}, \xi=-0.05, w=-1, z_{\rm on}=10$):
   - `GL(16,24), nz=80`: $\chi^2_{\rm tot}=2320.092203$, $I_*=3.36106164$
   - `GL(32,48), nz=160`: $\chi^2_{\rm tot}=2318.882415$, $I_*=3.36106630$
   - `GL(64,96), nz=218` (**prod**): $\chi^2_{\rm tot}=2318.539353$, $I_*=3.36106540$
   - `GL(128,192), nz=798` (**1 size beyond**): $\chi^2_{\rm tot}=2318.498880$ ($0.002\%$), $I_*=3.36106550$ ($3\times 10^{-8}$).
2. **Linear growth ODE** (matched $a_{\rm init}$ in `D0_ref`):
   - `momentum` (`w=-0.90, gd=0.5`): `S8 = 0.609679` (`1e-5, 3e-3`), `0.609680` (`1e-7, 1e-3`), `0.609680` (`1e-9, 1e-3`), `0.609680` (`1e-9, 3e-4`) — **6 exact digits**.
   - `geodesic` (`Qde, xi=+0.05, w=-1`): `S8 = 0.858258` (`1e-7, 1e-3`) vs `0.858257` (`1e-9, 1e-3`); `0.865749` (`1e-9, 3e-4`, $+0.87\%$ early-radiation normalization shift from fixed $w_{c,0}$).
   - `fluid` (`Qde, xi=+0.05, w=-0.95`): `S8 = 0.853744` (`1e-7, 1e-3`) vs `0.853744` (`1e-9, 1e-3`); `0.861572` (`1e-9, 3e-4`).
3. **Multi-start optimization** (`n_starts = 1, 2, 5, 10` at $\alpha=0.986, Q_{\rm de}, \xi=0.10$): all 4 give identically $\chi^2_{\rm joint}=1427.524968$, $H_0=71.6231$, $T_{\rm PB}=11.78954$, $T_{\rm PS}=21.32556$, $T_{\rm BS}=10.09425$, $T_{\rm BS,shape}=5.94911$.
4. **CPL RK4 step-size** ($w=-0.85, w_a=-0.60, Q_{\rm tot}, \xi=-0.10$): `E^2(a*)` agrees to $0.008\%$ from `n_rk=800 -> 1600`.

## 5. Comparison with Prior Literature (Opened Sources Only)

- **Zhou et al. (Jun 2026, PRD), [arXiv:2606.12822](https://arxiv.org/abs/2606.12822):** Scale–shape obstruction for $\{\alpha, \beta_{\rm damp}, w(z)\}$; excluded perturbation-level dark-sector interactions (Sec. VII.4 & IX). Reproduced Table 1 within $0.05\text{–}0.3\;\mathrm{km\,s^{-1}\,Mpc^{-1}}$ in $H_0$.
- **Sabogal et al. (Jul/Nov 2026, PRD), [arXiv:2607.21244](https://arxiv.org/abs/2607.21244):** Nonparametric GP shape wall ($\delta H_0/H_0 \lesssim 2.07\%$ conservative / $3.67\%$ permissive). Our 5-node $E(z)$ test extends this directly to pairwise tension metrics $(T_{\rm PB}, T_{\rm PS}, T_{\rm BS})$ across $c_{\rm EDE}$.
- **Giarè & Sakstein (Oct 2026), [arXiv:2610.37836](https://arxiv.org/abs/2610.37836):** Full CLASS+Cobaya MCMC for EDE+$Q\propto H\rho_{\rm fld}$ ($\xi_{\rm GS}\le 0$, CDM$\to$DE) on DES-Dovekie. We extend this to **Pantheon+**, all 3 kernels ($Q_c, Q_{\rm de}, Q_{\rm tot}$), **both signs**, pure momentum exchange, pairwise $(T_{\rm PB}, T_{\rm PS}, T_{\rm BS})$, and the exact $-5.14\times$ Jacobian amplification law.
- **Gao, Xue & Zhang (Nov 2026), [arXiv:2611.11835](https://arxiv.org/abs/2611.11835):** Full CLASS+Cobaya MCMC for geodesic vacuum$\to$DM/DR exchange ($\bar m H^\alpha$) + 1-param EDE on Planck+DESI DR2+Pantheon+(+SH0ES) + KiDS-Legacy shear check (finding $\Delta\chi^2_{\rm KiDS}=+19.7$ for $\alpha=-2$ and $+17.1$ for $\alpha=-10$ in CBSH). Our targeted 64-point $\bar{m}$EDE grid confirms 0/64 pass both $\mathcal{T}_{\max}<2\sigma$ and $S_8\le 0.8314$, and identifies that elastic DM–DE momentum drag suppresses $Y(z)$ at $z=0.5$ unlike late-time vacuum decay.
- **arXiv:2505.23382 (May 2025, opened clean HTML):** EDE + iDEDM ($Q\propto H\rho_{\rm de}$, DE$\to$DM, $w=-1.001$) on Planck18+DESI DR1+DES Y1+Pantheon++SH0ES gave $H_0=70.00\pm 0.89$, $S_8=0.815$, $\Delta\mathrm{AIC}=+0.08$ — consistent with our `Q_de` negative finding.

## 6. Weakest Steps & What Remains Open

1. **Compressed CMB only (primary limitation):** We do not run full Boltzmann high-$\ell$ Planck `plik_lite`, ACT DR6, SPT-3G D1, lowE, or CMB lensing likelihoods. Consequently, the `Plc4D_EDE(c_EDE)` linear shift is an approximation to the full EDE early-ISW/damping/lensing trade-off (and sets zero CMB penalty for $f_{\rm EDE}\sim 0.10$ at fixed $\alpha$), and late-time ISW + lensing feedback of elastic DM–DE momentum exchange is omitted.
2. **No tomographic weak-lensing $\xi_\pm(\theta)$ likelihood:** Our growth criterion uses $S_8(0)\le 0.8314$, $Y(z=0.5)/Y_{\rm P18}\le 1.00$, and 4 SDSS DR16 $f\sigma_8(z)$ points (with linear EH98 transfer ratio), not full nonlinear `HMCode` tomographic shear (e.g. KiDS-Legacy / DES Y6). Note also that the `n_s` tilt and `A_s` variations are treated only perturbatively ($\Delta n_s=+0.023 \implies +0.95\%$ in $\sigma_8$).
3. **Optimization objective & `drag_power=0` caveat:** In `exp4`, sign-switching $\xi(z)$ (and the 5-node `free_Ez` spline in `proof_and_free_Ez.json`) were minimized on $\chi^2_{\rm joint}$ rather than directly on the minimax $\mathcal{T}_{\max}$ (and only 2-stage piecewise constant $\xi$ with $w=-1$, not general continuous oscillating $\xi(z)$ with free $w(z)$). Additionally, `drag_power=0` holds $\Gamma_c/H=0.10$ constant to $z=1000$ (forcing unphysical $\Gamma_{\rm de}/H\sim 3\times 10^9$); we verified that physical Thomson-like scaling $\Gamma_c/H = g_0(\rho_{\rm de}/\rho_{{\rm de},0})/(H/H_0)$ (`drag_mode='thomson'`) preserves the escape hatch at $g_0 \approx 0.35$ (`no tilt`) or $0.45$ (`Δn_s=+0.023`), though full-Boltzmann ISW/momentum-exchange physics remains untested. (Note: `results_final.json` stores the pre-fix `chi2_fs8` values from the 7-point `np.gradient` bug; all `chi2_fs8` values reported above in Secs. 0, 3.1, 3.2, and 3.4 were recomputed directly using the fixed `dense_output` derivative in `dark_sector_models.py`.)
4. **Still open:** Full Boltzmann+MCMC test of the single surviving compressed-CMB candidate — **axion-like EDE ($\alpha\approx 0.976, f_{\rm EDE}\sim 0.10$) + mild quintessence ($w\approx -0.97$) + elastic DM–DE momentum exchange ($\Gamma_{\rm drag}\approx 0.10$ constant or Thomson-like $g_0\approx 0.35\text{–}0.45$)** — against Planck+ACT DR6+SPT-3G+DESI DR2+Pantheon++SH0ES+KiDS-Legacy $\xi_\pm$/DES Y6, reporting exact pairwise $(T_{\rm PB}, T_{\rm PS}, T_{\rm BS})$ and ISW/lensing constraints.

## 7. Reproduction Command

Requires `.tmp/data/desi_dr2/`, `.tmp/data/pantheon_plus/`, and `.tmp/src/bao_data/` (exact public URLs and SHA-256 prefixes in Sec. 1):

```bash
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 PYTHONUNBUFFERED=1 python3 submission/PC-008161/dark_sector_models.py
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 PYTHONUNBUFFERED=1 python3 submission/PC-008161/prove_no_go_bounds.py
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 PYTHONUNBUFFERED=1 python3 submission/PC-008161/run_targeted_final.py
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 PYTHONUNBUFFERED=1 python3 submission/PC-008161/convergence_check.py
```
