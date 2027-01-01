# PC-007591: Is Late-Time Structure Growth Suppressed at a $\Lambda$CDM Expansion History?

**Verdict:** `result` — **No.** Under a spatially flat $\Lambda$CDM expansion history with consistent growth normalization, consistent covariances, and independent low-$z$ peculiar-velocity (PV), spectroscopic RSD/ShapeFit, CMB lensing, and galaxy weak-lensing data, the previously reported $\sim 3.5\text{--}4.2\sigma$ deviation ($\gamma \approx 0.63 \pm 0.02$) **disappears**. Our flagship joint constraint (`P-ACT-L` + `DESI DR1 ShapeFit+BAO` + `DESI DR1 PV consensus` + 168-pt `KiDS-Legacy PeeE`) yields:

- **Physical early-time normalization ($a_* = 0.01$):** $\gamma = 0.5215 \pm 0.0524$ ($-0.56\sigma$ from GR $\gamma = 0.55$, $P(\gamma \le 0.55) = 0.7139$, $\log_{10}\mathrm{BF}_{10} = -1.09$ under flat prior $U[0,2]$, favoring GR; $S_8(z=0) = 0.8249 \pm 0.0145$, $\Omega_m = 0.3030 \pm 0.0041$, $\hat{R}_{\max} = 1.0012$, $\mathrm{ESS}_\gamma = 7{,}614$).
- **Adding DES Y6 $3\times 2\mathrm{pt}$ ($S_8 = 0.789 \pm 0.012$ at $z_{\rm WL} = 0.45$, $a_* = 0.01$):** $\gamma = 0.5542 \pm 0.0526$ ($+0.05\sigma$, $P \le 0.55 = 0.4786$, $\log_{10}\mathrm{BF}_{10} = -1.17$).
- **Retaining the legacy $a = 1$ normalization (flagship data):** $\gamma = 0.6277 \pm 0.0435$ ($+1.79\sigma$, $P \le 0.55 = 0.0370$, $\log_{10}\mathrm{BF}_{10} = -0.59$, still favoring GR).

We show that the earlier $\sim 3.5\sigma$ excess ($\gamma = 0.6301 \pm 0.0230$, $\log_{10}\mathrm{BF}_{10} = +1.02$ in the official ACT DR6 `P-ACT-LB-fsig8` chain) arises from the **joint action of two distinct artifacts**:
1. **Unmodeled shared-field covariance, an internal $3.24\sigma$ $\beta$ discrepancy, inconsistent nonlinear correction, and duplicate/superseded entries** in the 20-point $f\sigma_8$ compilation (`NHW23` / `ACT DR6`), dominated by `Said+20` ($z=0.035$) and `Boruah+20` ($z=0.01/0.02$) on the same Carrick+15 2M++ reconstruction.
2. **Present-day ($a=1$) growth normalization** in `CAMB_GammaPrime_Growth` (Eqs. 3–4 of Nguyen, Huterer & Wen 2023), which fixes $P_{\rm today}(k, a=1)$ from $A_s$ via GR evolution from $z \approx 1100$ and rescales backward via $D_\gamma(a)/D_\gamma(1)$, artificially **inflating** the CMB lensing spectrum at $z\sim 2$ by $+8.6\%$ ($\Omega_m=0.30, \gamma=0.68$) and mimicking $A_L > 1$. Switching to physical matter-dominated normalization $D_\gamma(a_*) = D_{\rm GR}(a_*)$ ($a_* = 0.01$) flips the CMB lensing shift to the **opposite sign and $\sim 7\times$ smaller amplitude** ($-1.3\%$ at $L=150$).

*(Scope note: All results assume flat $\Lambda$CDM, fixed $\Sigma m_\nu = 0.06\,\mathrm{eV}$, constant scale-independent $\gamma$, unchanged GR unlensed primary CMB and late ISW, and the documented Gaussian CMB+lensing compression and weak-lensing modeling approximations detailed in Section 7.)*

---

## 1. Problem Statement & Literature Context (through Dec 2026)

In flat $\Lambda$CDM, linear subhorizon matter perturbations obey $f(a) \equiv d\ln D / d\ln a \approx \Omega_m(a)^\gamma$, with general relativity (GR) predicting $\gamma \approx 0.55$ (within $0.57\%$ in $f(z)D(z)$ for $z \le 2$ at $\Omega_m = 0.30$; Section 3.1). Prior work opened and read directly:

| Study | arXiv / Venue | Key Result & Implementation Verified |
|---|---|---|
| **Nguyen, Huterer & Wen (2023)** | PRL 131, 111001 (`2302.01331`) | `PL18`: $\gamma = 0.668^{+0.068}_{-0.067}$; `PL18+fσ8`: $0.639^{+0.024}_{-0.025}$ ($4.2\sigma$); `+DESY1+BAO`: $0.633^{+0.025}_{-0.024}$ ($3.7\sigma$, $|\log_{10}\mathrm{BF}_{01}|=1.2$). Eqs. (3)–(4) set $D(\gamma, a=1)\equiv 1$ and state normalization does not impact $\gamma$ when amplitude is inferred jointly. |
| **Calabrese et al. (2025, ACT DR6)** | `2503.14454v2` | `P-ACT`: $0.688\pm 0.071$; `P-ACT-LB`: $0.663\pm 0.052$; `P-ACT-LB-fσ8`: $0.630\pm 0.023$ ($3.5\sigma$); `P-ACT-LB_BOSS-fσ8`: $0.634\pm 0.024$; `W-ACT-LB_BOSS-fσ8`: $0.628\pm 0.022$. Notes $\chi^2$ drops $28.0\to 14.4$ (`P-ACT`) and $37.3\to 19.1$ (`W-ACT`) without $z=0.025$ & $0.035$, but explicitly does not refit. |
| **Lai et al. (2025, DESI DR1 PV MLF)** | `2512.03229v1` | 415,523 BGS redshifts ($z<0.1$, $M_r<-17.7$) + 76,616 FP/TF PVs ($0.01<z<0.1$). MLF $f\sigma_8 = 0.483^{+0.080}_{-0.043}(\mathrm{stat})\pm 0.018(\mathrm{sys})$; consensus $0.450\pm 0.055$ at $z_{\rm eff}=0.07$; DESI-only $\gamma=0.58\pm 0.11$. |
| **Turner et al. (2025, DESI DR1 PV CF)** | `2512.03230v1` | 73,822 FP (73,686 post-4$\sigma$ cut) + 6,806 TF galaxies. CF $f\sigma_8 = 0.391^{+0.080}_{-0.081}$; consensus $0.4497\pm 0.0548$ at $z_{\rm eff}=0.07$; DESI ShapeFit+PV $\gamma = 0.580\pm 0.110$. |
| **Qin et al. (2025/2026, DESI DR1 PV PS)** | `2512.03231v2` | PS $f\sigma_8 = 0.440^{+0.080}_{-0.096}$; consensus $0.450\pm 0.055$; DESI ShapeFit+BAO+PV $\gamma = 0.580\pm 0.110$ (Sec. 6.3, no CMB, no weak lensing). |
| **Crisman, Quartin & Rebouças (2026)** | `2604.06361v2` | SN Ia PV (`Pantheon+`, `DES-Y5`, `DES-Dovekie`) + `Planck PR4`: flat-$\Lambda$CDM SN-only $\sigma_8 = 0.73\pm 0.22$ (P+), $0.70^{+0.31}_{-0.38}$ (DES-Y5), $1.02^{+0.38}_{-0.45}$ (Dovekie); curved free-$\gamma$ gives $\gamma = 0.519^{+0.061}_{-0.099}$, $0.500^{+0.054}_{-0.098}$, $0.525^{+0.074}_{-0.073}$. |
| **Cortês, Medeiros & Batista (2026)** | `2611.15881` | Confirmed Sec. 2.1 uses `CAMB_GammaPrime_Growth` ($a=1$ norm) + same 20-pt $f\sigma_8$ compilation; $\gamma_\Lambda = 0.635\pm 0.024$, $\gamma_{w_0w_a} = 0.633\pm 0.024$, `PL18` $0.664\pm 0.068$, `PL18+DESI` $0.700\pm 0.057$. |
| **Wright et al. (2025, KiDS-Legacy)** | `2503.19441` | Final 1347 deg$^2$ cosmic shear: $S_8 = 0.815^{+0.016}_{-0.021}$ ($0.73\sigma$ from Planck Legacy). |
| **DES Collaboration (2026, Y6 $3\times 2\mathrm{pt}$)** | `2601.14559` | Flat $\Lambda$CDM $S_8 = 0.789\pm 0.012$, $\Omega_m = 0.333^{+0.023}_{-0.028}$ ($1.8\sigma$ full-space, $2.6\sigma$ $S_8$ from CMB). |
| **Legacy PV sources audited** | `1912.09383`, `2007.04993`, `2207.03707v2`, `1611.09862` | Boruah+20 (`2M++`), Said+20 (`2M++`, 15,894 galaxies), Turner+22 v2 ($0.358\pm 0.075$ vs v1 $0.357\pm 0.071$), Huterer+17 (`6dFGSv` + `Supercal`, $0.428^{+0.048}_{-0.045}$ at $z_{\rm eff}=0.02$). |
| **Status / review papers** | `2606.20434`, `2509.25288`, `2512.11039`, `2411.12026` | Restate late-time growth/tensions as open; KiDS-Legacy MG (`2512.11039`) and DESI DR1 MG (`2411.12026`) constrain $\mu/\Sigma$ and EFT $\alpha_i$, not the flat-$\Lambda$CDM $\gamma$ synthesis here. |

No prior study through Dec 2026 combines a full forensic + shared-2M++ covariance audit of the 20-pt compilation, a direct audit of $a=1$ vs. early-time $a_*$ growth normalization against CMB lensing, and a joint flat-$\Lambda$CDM fit uniting `Planck+ACT DR6` primary+lensing, `DESI DR1 ShapeFit+BAO` / `DESI DR2 BAO`, `DESI DR1 PV consensus` (zero redshift overlap with DESI ShapeFit BGS $z\in[0.1,0.4]$), `KiDS-Legacy PeeE` (168-pt), and `DES Y6 3x2pt`.

---

## 2. Methodology & Equations

### 2.1 Growth-Factor Normalizations

For $f(a) = \Omega_m(a)^\gamma$, the log growth factor satisfies:
$$\ln D_\gamma(a) = \int_{\ln a_{\rm lo}}^{\ln a} \Omega_m(a')^\gamma\, d\ln a'.$$

1. **Legacy present-day normalization (`a1`, `MinhMPA/CAMB_GammaPrime_Growth`):**
   We directly inspected `fortran/halofit.f90` (lines 630–661, 991, 1530) in `MinhMPA/CAMB_GammaPrime_Growth`: it enforces $D_\gamma(a=1) = 1$ with `growint_integrand = -(Om_m**gam)/a`, and `MinhMPA/cobaya/fsigma8.py` evaluates $f\sigma_8(z) = f(z)\,\sigma_8(z)\,\sqrt{P_{\rm nl}(k_{\rm ref})/P_{\rm lin}(k_{\rm ref})}$. Equivalently:
   $$\frac{D_\gamma^{\rm (a1)}(z)}{D_{\rm GR}(0)} = \exp\!\left[\int_{\ln a}^{0} -\Omega_m(a')^\gamma\, d\ln a'\right], \qquad \sigma_8(0, \gamma) = \sigma_8^{\rm GR}(0).$$
   For $\gamma > 0.55$, this forces $D_\gamma^{\rm (a1)}(z) > D_{\rm GR}(z)$ at all $z > 0$ — silently boosting the perturbation amplitude at $z \approx 2$ (CMB lensing) and at recombination whenever $A_s$ anchors $P_{\rm today}(k, a=1)$ through standard GR growth.

2. **Physical early-time matter-dominated normalization (`astar`, $a_* = 0.01, z_* = 99$):**
   Fixing $D_\gamma(a_*) = D_{\rm GR}(a_*)$ deep in matter domination (where $\Omega_m(a_*) \approx 1$ and $\Omega_m(a_*)^\gamma = \Omega_m(a_*)^{0.55} = 1$, taking $\Omega_{r,0}=0$ inside the late-time growth integral so radiation domination is not distorted by $\Omega_m^\gamma$ — note that keeping $\Omega_{r,0}>0$ inside $\Omega_m(a)^\gamma$ down to $z=1090$ would spuriously suppress $C_L^{\kappa\kappa}$ by $-6.80\%$ at $z=2, \gamma=0.68$, rather than isolating late-time growth):
   $$\frac{D_\gamma^{(a_*)}(z)}{D_{\rm GR}(0)} = \exp\!\left[\int_{\ln a_*}^{\ln a} \Omega_m(a')^\gamma\, d\ln a' - \int_{\ln a_*}^{0} \Omega_m(a')^{0.55}\, d\ln a'\right], \qquad \sigma_8(0,\gamma) = \sigma_8^{\rm GR}(0)\,\frac{D_\gamma^{(a_*)}(0)}{D_{\rm GR}(0)}.$$
   For $\gamma > 0.55$, growth is genuinely *suppressed* relative to GR from matter domination onward: $D_\gamma^{(a_*)}(z) < D_{\rm GR}(z)$, lowering $\sigma_8(0)$ by $-2.9\%$ at $\gamma=0.63$ ($-4.7\%$ at $\gamma=0.68$) while reducing $C_L^{\kappa\kappa}$ at $z\sim 2$ by only $-0.8\%$ to $-1.3\%$.

### 2.2 CMB + Lensing Compression and Jacobian Reparameterization

From the official NASA LAMBDA ACT DR6.02 `gamma_camb` chains (Calabrese et al. 2025; Section 3.1), we extract compact 7D Gaussian likelihood summaries over $\boldsymbol{\theta}_7 = (\omega_b, \omega_c, H_0, \ln(10^{10}A_s), n_s, \tau, A_L)$ by:
- Computing the CMB lensing kernel-weighted effective lensing amplitude $A_L^{\rm eff}(\Omega_m, \gamma) = \int dz\, W(z) [D_\gamma(z)/D_{\rm GR}(z)]^2 / \int dz\, W(z)$ with $W(z) = E(z)^{-1}[(1+z)(\chi_*-\chi)/\chi_*]^2 k^{0.96} T^2(k) D_{\rm GR}^2(z)$ and $k = (\ell_{\rm eff}+0.5)/\chi$ ($\ell_{\rm eff}=150$ baseline; checked at $\ell_{\rm eff}\in\{50,500\}$ and with EH98 vs. BBKS transfer functions).
- Applying the exact Jacobian weight $|dA_L^{\rm eff}/d\gamma|$ to convert the flat-in-$\gamma$ LAMBDA posterior into a flat-in-$A_L$ posterior (valid because unlensed primary CMB is invariant under $\gamma$ in this model, and $A_L$ rescales the same lensing potential $C_L^{\phi\phi}$):
  - `P_ACT` ($n=193{,}599$): $A_L = 1.0893 \pm 0.0465$, $H_0 = 68.183 \pm 0.583$, $\omega_c = 0.11804 \pm 0.00138$, $\ln(10^{10}A_s) = 3.0455 \pm 0.0134$ (closely matching Louis et al. 2025, `2503.14452v2`, `P-ACT` $A_{\rm lens} = 1.081 \pm 0.043$).
  - `P_ACT_L` (subtracting `chi2__bao.desi_2024_bao_all` from `p_actbase_l_b`): $A_L = 1.0606 \pm 0.0366$, $H_0 = 68.284 \pm 0.530$, $\omega_c = 0.11777 \pm 0.00126$, $\ln(10^{10}A_s) = 3.0420 \pm 0.0132$.
  - `P_ACT_LB`: $A_L = 1.0751 \pm 0.0344$, $H_0 = 68.634 \pm 0.401$, $\omega_c = 0.11694 \pm 0.00094$, $\ln(10^{10}A_s) = 3.0408 \pm 0.0133$.
  - `W_ACT_L` (subtracting `sdss_dr16_baoplus_lrg` and `fsigma8` from `w_actbase_l_bboss16_fsig8`; retains `planck_2018_lowl.EE_sroll2` for $\tau$, standard in ACT's `W-ACT`): $A_L = 1.0445 \pm 0.0296$, $H_0 = 68.143 \pm 0.671$ *(caveat: `w_actbase_l_bboss16_fsig8.npz` only spans $\gamma_0 \in [0.541, 0.722]$, so reweighting hard-truncates the $A_L$ tails, producing reweighting ESS = 2,367, excess kurtosis $-0.810$, and a spuriously narrow $\sigma(A_L) = 0.0296$ compared to `P-ACT-L`'s $0.0366$ and Louis et al. 2025's published `W-ACT` $A_{\rm lens} = 1.043 \pm 0.049$; treated strictly as a no-high-$\ell$-Planck cross-check)*.
- Mapping $(\omega_b, \omega_c, H_0, \ln(10^{10}A_s), n_s)$ to $(r_d, \sigma_8^{\rm GR})$ via quadratic log-space surrogates fit to half of `p_actbase_l_b` and checked out-of-sample on the remaining 303k points (`r_d` RMS = $0.00025\,\mathrm{Mpc}$, $\sigma_8^{\rm GR}$ RMS = $2\times 10^{-6}$).
- Across $\gamma \in [0, 1.5]$ at $\Omega_m = 0.30$, `AL_astar` spans $[0.9113, 1.0704]$ and `AL_a1` spans $[0.6495, 1.6023]$, so `P_ACT_L` covers the full `AL_astar` support without extrapolation.

### 2.3 LSS and Galaxy Weak-Lensing Likelihoods

- **BAO / RSD:** Official Gaussian mean+covariance likelihoods from `CobayaSampler/bao_data`: `DESI DR1` BAO, `DESI DR2` BAO, and `SDSS DR16` eBOSS LRG & QSO full BAO+RSD covariances. All include flat-$\Lambda$CDM radiation ($N_{\rm eff}^{\rm massless}=2.0328$, one massive neutrino $\Sigma m_\nu=0.06\,\mathrm{eV}$, $\omega_\nu = 0.06/93.14$).
- **DESI DR1 ShapeFit+BAO (`desi_sf/*.h5`):** Official 6 tracer bins (`BGS_BRIGHT-21.5`, `LRG` $\times 3$, `ELG_LOPnotqso`, `QSO`, `syst-rotation-hod-photo`) plus Ly$\alpha$ BAO (`z=1.8–4.2`), using Eisenstein & Hu (1998) wiggle/no-wiggle transfer functions for $(m, A_{p0})$ via a validated first-order Taylor expansion around the CMB mean (`max |dchi2| = 0.065`, RMS = $0.012$ across 100 random draws). BGS ShapeFit occupies $z \in [0.1, 0.4]$, completely disjoint from DESI DR1 PV ($z \in [0.01, 0.1]$); we also test dropping BGS entirely.
- **DESI DR1 PV consensus:** $f\sigma_8(z_{\rm eff}=0.07) = 0.4497 \pm 0.0548$ (and individually CF $0.391\pm 0.0805$, PS $0.440\pm 0.088$, MLF $0.483\pm 0.064$ combining `stat` and `sys=0.018` in quadrature).
- **KiDS-Legacy `PeeE` bandpowers (`KiDS_Legacy_bandpowers.fits`, 168 pts):** 21 tomographic bin pairs $\times$ 8 logarithmic $\ell$-bins spanning $\ell \in [100, 1500]$ with full $168\times 168$ `COVMAT` and `NZ_SOURCE` ($p(z)$ per $\Delta z=0.05$ bin). Theory uses EH98 + Takahashi et al. (2012) revised Halofit, Limber integration for GG/GI/II with NLA intrinsic alignment ($A_{\rm IA}$ marginalized over $[-3,3]$ broad, $\mathcal{N}(0.5, 1.5^2)$ Gaussian, or $A_{\rm IA}=0$) and an HMcode-calibrated baryonic suppression factor over $\log_{10}T_{\rm AGN}\in[7.3, 8.3]$ (or DMO), convolved with the exact `maricool/2pt_stats` Hann-apodized Hankel window ($\theta_{\min}=2.568050833'$, $\theta_{\max}=233.640234921'$, $\Delta x=0.5$, analytic $g_0, g_4$). For fast 7D MCMC, we interpolate the marginalized $\ln\mathcal{L}(\Omega_m, \sigma_8^{\rm GR}, \gamma)$ with a 3D cubic spline (`7x7x11`, checked against `5x5x9` and `9x9x13`).
- **DES Y6 $3\times 2\mathrm{pt}$ & KiDS-Legacy COSEBIs summaries:** Tested via $S_8(z_{\rm WL}) = \sigma_8^{\rm GR}\sqrt{\Omega_m/0.3}\,[D_\gamma(z_{\rm WL})/D_{\rm GR}(z_{\rm WL})]$ with $S_8 = 0.789 \pm 0.012$ (`DES Y6`, sweeping $z_{\rm WL}\in\{0.00, 0.30, 0.45, 0.60\}$) and $0.815 \pm 0.0185$ (`KiDS COSEBIs`, $z_{\rm WL}=0.45$).
- **MCMC & Bayes factor:** 4 independent vectorized random-walk Metropolis-Hastings chains in 7D $(\omega_b, \omega_c, H_0, \ln(10^{10}A_s), n_s, \tau, \gamma)$, pilot-adapted proposal covariance, $8\text{k}\text{--}10\text{k}$ burn-in, $40\text{k}\text{--}50\text{k}$ production per chain ($100\text{k}$ in convergence test). Flat prior $\gamma \in U[0, 2]$ (checked against $U[-0.5, 2.5]$). Two-tailed Gaussian-equivalent significance from $p_{\rm tail}=\min(P(\gamma\le 0.55), P(\gamma>0.55))$; Savage-Dickey Bayes factor $\log_{10}\mathrm{BF}_{10} = \log_{10}[p_{\rm prior}(0.55)/p_{\rm post}(0.55)]$ using Silverman KDE (negative favors GR; bandwidth checked at $0.5\times, 1\times, 2\times$).

---

## 3. Validation & Cross-Checks

### 3.1 Reproduction of Official ACT DR6 Chains, Likelihoods, and GR ODE

| Check | Result | Reference / Note |
|---|---|---|
| `p_actbase.npz` ($n=193{,}599$) | $\gamma = 0.6872 \pm 0.0709$, $S_8 = 0.8123 \pm 0.0165$ | Calabrese+25: $0.688\pm 0.071$, $0.812\pm 0.017$ |
| `p_actbase_l_b.npz` ($n=606{,}522$) | $\gamma = 0.6639 \pm 0.0519$, $S_8 = 0.7986 \pm 0.0117$ | Calabrese+25: $0.663\pm 0.052$, $0.799\pm 0.012$ |
| `p_actbase_l_b_fsig8.npz` ($n=523{,}698$) | $\gamma = 0.6301 \pm 0.0230$, $S_8 = 0.8053 \pm 0.0080$ | Calabrese+25: $0.630\pm 0.023$, $0.8050\pm 0.0081$ |
| `p_actbase_l_bboss.npz` ($n=680{,}211$) | $\gamma = 0.6354 \pm 0.0528$, $S_8 = 0.8109 \pm 0.0126$ | Baseline BOSS BAO check |
| `w_actbase_l_bboss16_fsig8.npz` ($n=748{,}398$) | $\gamma = 0.6285 \pm 0.0225$, $S_8 = 0.8124 \pm 0.0091$ | Calabrese+25: $0.628\pm 0.022$, $0.8122\pm 0.0091$ |
| `chi2__fsigma8.fsigma8` vs. `NHW23_PTS_20` (262k pts) | $\Delta\chi^2 = +0.0402 \pm 0.0105$ | Confirms exact 20-pt data vector in ACT DR6 |
| Our 7D MCMC `P-ACT-L + DR1 BAO + 20 pts [a1]` | $\gamma = 0.6308 \pm 0.0228$ ($+3.65\sigma$, $\mathrm{BF}=+1.12$) | Matches exact chain $\gamma = 0.6301 \pm 0.0230$ to $0.0007$ |
| Our 7D MCMC `W-ACT-L + eBOSS16 + 20 pts [a1]` | $\gamma = 0.6260 \pm 0.0207$ ($+3.74\sigma$, $\mathrm{BF}=+1.06$) | Matches exact chain $0.6285 \pm 0.0225$ within $0.0025$ |
| `DESI DR1 ShapeFit` Taylor vs. exact (100 draws) | $\max|\Delta\chi^2| = 0.0654$, RMS $= 0.0116$ | Negligible compared to total $\chi^2$ |
| `KiDS-Legacy PeeE` ($\Omega_m=0.30$, broad $A_{\rm IA}+T_{\rm AGN}$) | $S_8 = 0.8144 \pm 0.0141$, $\chi^2_{\min} = 162.65/168$ | Wright+25: $S_8 = 0.815^{+0.016}_{-0.021}$ |
| `KiDS-Legacy PeeE` (gauss $A_{\rm IA}+T_{\rm AGN}$ / no IA+DMO) | $0.8146 \pm 0.0141$ ($\chi^2=162.38$) / $0.8021 \pm 0.0116$ ($159.02$) | Robust to IA prior choice |
| `KiDS-Legacy` 3D spline vs. exact 7D (25 draws) | mean $-0.0133$, RMS $= 0.0650$, $\max|\Delta\ln\mathcal{L}| = 0.2613$ | Verified against `9x9x13` in Sec. 6 |
| `KiDS-Legacy` `Nz_covariance.txt` MC (20 draws) | $\sigma(\Delta z_i)\approx 0.0101\text{--}0.0109$; $\sigma(S_8)=0.0036$; $\sigma(\Delta\ln\mathcal{L}_{0.63-0.55})=0.2279$ | Subdominant for $S_8$; noted in Sec. 7 |

**Exact RK45 GR ODE vs. $\gamma=0.55$ Linder approximation** ($\Omega_m = 0.30$, `rtol=1e-10, atol=1e-12`):

| $z$ | $D_{\rm ODE}$ | $f_{\rm ODE}$ | $\Delta f/f$ (%) | $\Delta D/D$ (%) | $\Delta(fD)/(fD)$ (%) |
|---:|---:|---:|---:|---:|---:|
| 0.000 | 1.000000 | 0.512796 | $+0.5708$ | $0.0000$ | $+0.5708$ |
| 0.035 | 0.982160 | 0.533773 | $+0.4720$ | $-0.0094$ | $+0.4626$ |
| 0.070 | 0.964552 | 0.554135 | $+0.3873$ | $-0.0172$ | $+0.3700$ |
| 0.300 | 0.855993 | 0.671189 | $+0.0668$ | $-0.0410$ | $+0.0257$ |
| 0.700 | 0.701312 | 0.808081 | $-0.0643$ | $-0.0369$ | $-0.1012$ |
| 1.000 | 0.611806 | 0.869285 | $-0.0679$ | $-0.0276$ | $-0.0954$ |
| 2.000 | 0.421446 | 0.955747 | $-0.0326$ | $-0.0086$ | $-0.0413$ |

At $\Omega_m = 0.315$, $\max|\Delta(fD)/(fD)| = 0.5021\%$ (at $z=0$). This $0.5\%$ offset corresponds to $\Delta\gamma \approx +0.005$ relative to exact GR, far below the $0.052$ statistical uncertainty.

### 3.2 Direct 19/27-pt ACT+Planck DR6 $C_L^{\kappa\kappa}$ Validation of $A_L^{\rm eff}$

Using the released ACT DR6 lensing `v1.2` bandpowers, binning matrices, CMB-marginalized $27\times 27$ covariance, and fiducial `cosmo2017_10K_acc3_lenspotentialCls.dat` (fiducial best-fit $A_L = 0.9771 \pm 0.0194$, $\chi^2_{19} = 22.18$ for `ACT[2:12]+Pl[0:9]`; $A_L = 0.9782 \pm 0.0198$ for `ACT[2:12]+Pl[1:9]` 18 bins; $A_L = 0.9832 \pm 0.0192$, $\chi^2_{27}=31.94$ extended), we compare the exact multipole-dependent Limber ratio $R(L) = C_L^{\kappa\kappa}(\gamma)/C_L^{\kappa\kappa}(\mathrm{GR})$ (with EH98 $T(k)$) against the single scalar $A_L^{\rm eff}(\ell_{\rm eff}=150)$ approximation at $\Omega_m = 0.30$:

| Norm | $\gamma$ | $R(50)$ | $R(150)$ | $R(500)$ | $R(1000)$ | $\chi^2_{19}[R(L)]$ | $\chi^2_{19}[\text{scalar}]$ | $\Delta\chi^2_{19}$ | $\Delta\chi^2_{27}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `a1` | 0.45 | 0.9393 | 0.9338 | 0.9305 | 0.9296 | 25.294 | 25.748 | $-0.454$ | $-0.598$ |
| `a1` | 0.55 | 1.0000 | 1.0000 | 1.0000 | 1.0000 | 22.184 | 22.184 | $0.000$ | $0.000$ |
| `a1` | 0.63 | 1.0484 | 1.0531 | 1.0560 | 1.0568 | 36.046 | 36.092 | $-0.046$ | $+0.020$ |
| `a1` | 0.68 | 1.0786 | 1.0864 | 1.0912 | 1.0925 | 52.110 | 52.382 | $-0.272$ | $-0.190$ |
| `a1` | 0.80 | 1.1504 | 1.1661 | 1.1758 | 1.1785 | 113.767 | 115.240 | $-1.473$ | $-1.430$ |
| `astar` | 0.30 | 1.0422 | 1.0265 | 1.0171 | 1.0145 | 27.426 | 27.245 | $+0.181$ | $-0.026$ |
| `astar` | 0.45 | 1.0162 | 1.0102 | 1.0066 | 1.0057 | 23.614 | 23.702 | $-0.088$ | $-0.189$ |
| `astar` | 0.63 | 0.9877 | 0.9921 | 0.9948 | 0.9956 | 21.584 | 21.391 | $+0.192$ | $+0.286$ |
| `astar` | 0.68 | 0.9802 | 0.9873 | 0.9917 | 0.9929 | 21.430 | 21.071 | $+0.359$ | $+0.516$ |
| `astar` | 0.80 | 0.9630 | 0.9762 | 0.9843 | 0.9865 | 21.679 | 20.796 | $+0.883$ | $+1.204$ |

Across the physically relevant region $|\gamma - 0.55| \le 0.13$, scalar $A_L^{\rm eff}(150)$ agrees with full multipole-dependent $R(L)$ to $|\Delta\chi^2_{19}| \le 0.45$ (and $|\Delta\chi^2_{19}| \le 0.19$ at $\gamma=0.63$). Notice also that at *fixed* `cosmo2017` $A_s$ and $\Omega_m$, `a1` skyrockets $\chi^2_{19}$ from $22.18$ to $52.11$ at $\gamma=0.68$; the full MCMC hides that boost by dragging $\ln(10^{10}A_s)$ and $\Omega_m$ downward (Section 5.1).

---

## 4. Forensic Audit of the 20-Point $f\sigma_8$ Compilation

![Forensic Audit Ladder and Per-Point Decomposition](figures/fig1_forensic_ladder.png)

Inspection of `MinhMPA/cobaya/fsigma8/data/all_fsigma8_data_including_eBOSS.txt` and the underlying papers reveals five concrete defects:

1. **Shared 2M++ density field & $\sigma_{8,g}$ calibration (`Boruah+20` & `Said+20`):** Both adopt the exact same Carrick+15 2M++ reconstruction and $\sigma_{8,g} = 0.99 \pm 0.04$ (`(0.04/0.99)^2` accounts for **90.4%** of `Boruah+20`'s fractional variance and **25.6%** of `Said+20`'s), imposing a minimum Pearson correlation $\rho_{\min} = (0.04/0.99)^2 / [(0.017/0.400)(0.027/0.338)] = \mathbf{0.481}$ even ignoring cosmic variance overlap.
2. **Internal $3.24\sigma$ $\beta$ discrepancy on the same 2M++ field:** `Boruah+20` measures $\beta = 0.428 \pm 0.012$ (2MTF $0.483\pm 0.022$, SFI++ $0.411\pm 0.020$, A2 SNe $0.408\pm 0.025$), whereas `Said+20` measures $\beta = 0.341 \pm 0.024$ (6dFGSv $0.372\pm 0.042$, SDSS FP $0.314\pm 0.039$): $(0.428 - 0.341)/\sqrt{0.012^2 + 0.024^2} = \mathbf{3.24\sigma}$. `Boruah+20` explicitly cautions on unquantified nonlinear-bias/luminosity-weighting systematics (mock $\beta/\beta_{\rm true} = 0.96 \pm 0.04$). `Said+20` achieves $\pm 0.027$ from 15,894 galaxies (tighter than DESI DR1 PV's $\pm 0.055$ from 76,616 galaxies) because conditioning on the external 2M++ density template suppresses sample variance inside 2M++ without propagating reconstruction/bias uncertainty, whereas DESI DR1 PV fits density and velocity jointly with no external template.
3. **Inconsistent Juszkiewicz+10 nonlinear correction:** `Boruah+20` applies it ($0.428 \times 0.99 = 0.424 \to 0.400$, $-5.6\%$), while `Said+20` does **not** (applying it shifts `Said+20` from $0.338\pm 0.027$ to $0.311\pm 0.027$, $-8.0\%$).
4. **Duplicate SDSS MGS and overlapping low-$z$ footprints:** `Howlett+15` (SDSS MGS, $z=0.15$ shifted to $0.145$) duplicates `eBOSS_MGS` ($z=0.15$) in both `P-ACT-LB-fsig8` and `W-ACT-LB_BOSS-fsig8`. In addition, 6dFGS enters four points (`Huterer+17`, `Said+20`, `Turner+22`, `Beutler+12`) and SNe overlap between `Boruah+20` (A2) and `Huterer+17` (Supercal).
5. **Superseded `Turner+22` value:** The compilation retains v1 ($0.357 \pm 0.071$) instead of published v2 (`2207.03707v2`: $0.358 \pm 0.075$).

### 4.1 Per-Point $\chi^2$ Decomposition at Fiducial GR ($\Omega_m = 0.311, \sigma_8 = 0.815$)

Total $\chi^2$: **GR $= 30.12/20$**, **$\gamma = 0.63 = 16.87/20$**, net **$\Delta\chi^2 = -13.25$**.

| Point | $z$ | Obs $\pm$ Err | Pred (GR) | Pull (GR) | $\chi^2_{\rm GR}$ | Pred ($0.63$) | $\Delta\chi^2(0.63-\mathrm{GR})$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| **Said+20** | 0.035 | $0.338 \pm 0.027$ | 0.437 | **$-3.68$** | **13.55** | 0.401 | **$-8.06$ (60.9%)** |
| **Boruah+20** | 0.010 | $0.400 \pm 0.017$ | 0.431 | $-1.84$ | 3.39 | 0.394 | **$-3.25$ (24.5%)** |
| **Turner+22** | 0.025 | $0.357 \pm 0.071$ | 0.435 | $-1.10$ | 1.21 | 0.398 | $-0.87$ (6.6%) |
| Huterer+17 | 0.020 | $0.428 \pm 0.046$ | 0.434 | $-0.13$ | 0.02 | 0.397 | $+0.45$ |
| Beutler+12 | 0.067 | $0.423 \pm 0.055$ | 0.444 | $-0.39$ | 0.15 | 0.410 | $-0.10$ |
| Howlett+15 *(dup)* | 0.145 | $0.490 \pm 0.150$ | 0.458 | $+0.21$ | 0.04 | 0.429 | $+0.12$ |
| eBOSS\_MGS | 0.150 | $0.530 \pm 0.160$ | 0.459 | $+0.44$ | 0.20 | 0.430 | $+0.19$ |
| GAMA\_1 / GAMA\_2 | 0.180 / 0.380 | $0.360\pm0.090$ / $0.440\pm0.060$ | 0.463 / 0.477 | $-1.15$ / $-0.61$ | 1.32 / 0.37 | 0.436 / 0.460 | $-0.61$ / $-0.26$ |
| WiggleZ\_1 / 2 / 3 | 0.44 / 0.60 / 0.73 | $0.413\pm0.080$ / $0.390\pm0.063$ / $0.437\pm0.072$ | 0.477 / 0.471 / 0.461 | $-0.80$ / $-1.28$ / $-0.33$ | 0.63 / 1.63 / 0.11 | 0.463 / 0.463 / 0.457 | $-0.25$ / $-0.30$ / $-0.03$ |
| VIPERS\_1 / 2 | 0.60 / 0.80 | $0.550\pm0.120$ / $0.400\pm0.110$ | 0.471 / 0.454 | $+0.66$ / $-0.49$ | 0.44 / 0.24 | 0.463 / 0.452 | $+0.09$ / $-0.02$ |
| eBOSS\_LRG1 / 2 / 3 | 0.38 / 0.51 / 0.70 | $0.500\pm0.047$ / $0.455\pm0.039$ / $0.448\pm0.043$ | 0.477 / 0.475 / 0.463 | $+0.50$ / $-0.51$ / $-0.35$ | 0.25 / 0.26 / 0.13 | 0.460 / 0.464 / 0.458 | $+0.48$ / $-0.21$ / $-0.07$ |
| eBOSS\_ELG / QSO | 0.85 / 1.48 | $0.315\pm0.095$ / $0.462\pm0.045$ | 0.449 / 0.379 | $-1.41$ / $+1.85$ | 2.00 / 3.43 | 0.448 / 0.384 | $-0.04$ / $-0.44$ |
| FastSound | 1.40 | $0.494 \pm 0.123$ | 0.388 | $+0.87$ | 0.75 | 0.393 | $-0.07$ |

The three lowest-$z$ PV points (`Said+20`, `Boruah+20`, `Turner+22`) account for $\Delta\chi^2 = -12.18 / -13.25$ (**91.9%**); the remaining 17 points net only $-1.07$.

### 4.2 Forensic Importance-Sampling Ladder (Exact `P-ACT-LB` Chains, $a=1$ Norm)

| Configuration | $\gamma$ (mean $\pm$ std) | $\sigma$ from $0.55$ | $P(\gamma\le 0.55)$ | $\log_{10}\mathrm{BF}_{10}$ | ESS |
|---|---:|---:|---:|---:|---:|
| `P-ACT-LB` (exact, no $f\sigma_8$) | $0.6638 \pm 0.0518$ | $+2.21\sigma$ | 0.0135 | $-0.17$ | 202,274 |
| `P-ACT-LB-fsig8` (exact, 20 pts) | $0.6301 \pm 0.0230$ | **$+3.62\sigma$** | 0.0001 | **$+1.02$** | 175,245 |
| FWD repro: `P-ACT-LB` + 20 pts | $0.6302 \pm 0.0229$ | $+3.60\sigma$ | 0.0002 | $+1.16$ | 89,356 |
| 19 pts: drop duplicate `Howlett+15` MGS | $0.6308 \pm 0.0230$ | $+3.62\sigma$ | 0.0001 | $+1.24$ | 90,417 |
| 19 pts: drop `Howlett+15` + `Turner+22` v2 | $0.6306 \pm 0.0230$ | $+3.61\sigma$ | 0.0002 | $+1.21$ | 90,285 |
| 19 pts: drop `Said+20` only (FWD / REV) | $0.6108\pm0.0245$ / $0.6104\pm0.0245$ | $+2.51$ / $+2.55\sigma$ | 0.0060 / 0.0055 | $-0.16$ / $-0.34$ | 66,390 / 57,340 |
| 18 pts: drop `Said+20` & `Turner+22` (FWD / REV) | $0.6085\pm0.0248$ / $0.6082\pm0.0247$ | $+2.38$ / $+2.42\sigma$ | 0.0086 / 0.0077 | $-0.30$ / $-0.46$ | 63,618 / 41,931 |
| 17 pts: drop `Said`, `Turner`, `Boruah` (FWD / REV) | $0.6273\pm0.0372$ / $0.6266\pm0.0355$ | $+2.09$ / $+2.25\sigma$ | 0.0182 / 0.0122 | $-0.41$ / $-0.57$ | 123,854 / 30,296 |
| 16 pts: drop ALL 4 legacy PV (B, H, T, S) | $0.6442 \pm 0.0408$ | $+2.33\sigma$ | 0.0100 | $-0.14$ | 166,120 |
| 11 pts: clean RSD (GAMA+VIPERS+eBOSS+FS) | $0.6490 \pm 0.0445$ | $+2.23\sigma$ | 0.0128 | $-0.19$ | 179,609 |
| 20 pts + 2M++ $\mathrm{cov}(B,S)$, $\rho=0.481$ | $0.6178 \pm 0.0245$ | $+2.81\sigma$ | 0.0024 | $+0.19$ | 77,477 |
| 20 pts + 2M++ $\mathrm{cov}(B,S)$, $\rho=0.700$ | $0.6027 \pm 0.0244$ | $+2.18\sigma$ | 0.0146 | $-0.48$ | 54,494 |
| 20 pts: both raw + 2M++ cov ($\rho=0.413$) | $0.6176 \pm 0.0265$ | $+2.59\sigma$ | 0.0048 | $-0.04$ | 82,186 |
| 20 pts: both J10-lin + 2M++ cov ($\rho=0.442$) | $0.6229 \pm 0.0245$ | $+3.03\sigma$ | 0.0012 | $+0.52$ | 85,318 |
| `DESI PV` + 11 clean RSD (`P-ACT-LB`, $a=1$) | $0.6325 \pm 0.0415$ | $+1.99\sigma$ | 0.0231 | $-0.42$ | 140,720 |

Merely dropping `Said+20` collapses the Bayes factor from $\log_{10}\mathrm{BF}_{10} = +1.16$ to $-0.16$ (favoring GR!). Note why the remaining `+2.0σ` to `+2.3σ` persists across the whole bottom half of this table: **it is inherited directly from `P-ACT-LB`'s $+2.21\sigma$ under the $a=1$ normalization** (Section 5).

---

## 5. Growth-Factor Normalization Audit ($a=1$ vs. Physical $a_* = 0.01$)

![Normalization Mechanism, Binned P-ACT-LB chi2, and Normalization Flip](figures/fig2_normalization_mechanism.png)

### 5.1 Why `P-ACT-LB` Prefers $\gamma \approx 0.66$ Under $a=1$ (Exact LAMBDA Chain Breakdown)

Binning the exact `p_actbase_l_b` chain ($a=1$ norm) by $\gamma$:

| $\gamma$ bin | $\langle\chi^2_{\rm CMB}\rangle$ | $\langle\chi^2_{\rm lens}\rangle$ | $\langle\chi^2_{\rm BAO}\rangle$ | $\langle\chi^2_{\rm tot}\rangle$ | $\langle\Omega_m\rangle$ | $\langle\ln 10^{10}A_s\rangle$ | $\langle S_8\rangle$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| $[0.50, 0.57)$ | 637.22 | 20.17 | 15.14 | 6583.46 | 0.3033 | 3.0600 | 0.8169 |
| $[0.57, 0.61)$ | 636.42 | **20.13** | 14.42 | 6580.66 | 0.3011 | 3.0526 | 0.8096 |
| $[0.61, 0.65)$ | 635.93 | 20.22 | 13.94 | 6579.14 | 0.2993 | 3.0458 | 0.8035 |
| $[0.65, 0.69)$ | **635.84** | 20.48 | 13.55 | **6578.53** | 0.2973 | 3.0398 | 0.7974 |
| $[0.69, 0.73)$ | 636.02 | 20.90 | 13.32 | 6578.89 | 0.2957 | 3.0338 | 0.7920 |
| $[0.73, 0.77)$ | 636.49 | 21.42 | **13.17** | 6579.63 | 0.2939 | 3.0273 | 0.7860 |
| $[0.77, 0.85)$ | 637.31 | 22.34 | 13.20 | 6582.47 | 0.2921 | 3.0209 | 0.7801 |

The ACT+Planck CMB lensing likelihood itself **is minimized at $\gamma \approx 0.59$ (20.13) and rises steadily at higher $\gamma$** ($20.48 \to 22.34$). The `P-ACT-LB` pull to $\gamma \approx 0.66$ occurs because `a=1` normalization inflates $C_L^{\phi\phi}$ by $+8.6\%$ at $\gamma=0.68$, mimicking $A_L > 1$ in the **primary CMB** ($\Delta\chi^2_{\rm CMB} = -1.38$), and simultaneously forcing $\ln(10^{10}A_s)$ ($3.060\to 3.040$) and $\Omega_m$ ($0.303\to 0.297$) down to keep lensing near the data — which inadvertently improves pure-geometry **DESI DR1 BAO** by $\Delta\chi^2_{\rm BAO} = -1.59$ (to $-1.97$ at $\gamma\approx 0.75$).

### 5.2 Flip Without $f\sigma_8$ (7D MCMC, Both Normalizations)

| Dataset (no $f\sigma_8$) | Prior | `a1`: $\gamma$ ($\sigma$, $\mathrm{BF}_{10}$, $S_8$) | `astar`: $\gamma$ ($\sigma$, $\mathrm{BF}_{10}$, $S_8$) |
|---|---|---|---|
| `P-ACT` (primary only) | $U[0,2]$ | $0.6878\pm0.0706$ ($+1.92\sigma$, $-0.24$, $S_8=0.8121$) | $0.2599\pm0.2249$ ($-1.22\sigma$, $-0.05$, $S_8=0.9362$) |
| `P-ACT-L` (+CMB lens) | $U[0,2]$ | $0.6414\pm0.0553$ ($+1.63\sigma$, $-0.57$, $S_8=0.8082$) | $0.2691\pm0.2069$ ($-1.27\sigma$, $-0.09$, $S_8=0.9241$) |
| `P-ACT-LB DR1` | $U[0,2]$ | $0.6632\pm0.0500$ ($+2.27\sigma$, $-0.09$, $S_8=0.7988$) | $0.1985\pm0.1600$ ($-1.80\sigma$, $+0.24$, $S_8=0.9412$) |
| `P-ACT-LB DR2` | $U[0,2]$ | $0.6658\pm0.0472$ ($+2.43\sigma$, $-0.01$, $S_8=0.7974$) | $0.1755\pm0.1420$ ($-2.04\sigma$, $+0.35$, $S_8=0.9490$) |
| `P-ACT-LB DR1` | $U[-0.5,2.5]$ | — | $0.0203\pm0.2259$ ($-2.11\sigma$, $+0.33$, $S_8=1.0335$) |

This directly refutes the statement immediately following Eq. (4) of Nguyen+23 (*"the choice of $a(t)$ at which growth is normalized does not impact our $\gamma$ constraints..."*; Eq. 4 itself is the definition $P(\gamma; k; a) = P_{\rm today}(k; a=1) D^2(\gamma; a)$) when $A_s$ is anchored at recombination: `P-ACT-L` prefers $A_L = 1.061 \pm 0.037$, which under physical $a_*$ normalization pushes $\gamma$ **below** $0.55$ (toward the $\gamma=0$ wall, driving $S_8(0) \to 0.92\text{--}0.95$), rather than above it. Adding low-$z$ growth and galaxy weak lensing then pins $\gamma$ cleanly back onto $0.55$.

---

## 6. Main Joint 7D MCMC Constraints & Sensitivity Suite

![Joint Constraints on gamma under Both Normalizations](figures/fig3_joint_constraints.png)

### 6.1 Joint Constraints (4 $\times$ 40k–50k 7D MCMC, Both Normalizations, $\hat{R}_{\max} \le 1.0020$, $\mathrm{ESS}_\gamma \ge 4{,}192$)

| Dataset Combination | `a1`: $\gamma$ ($\sigma$, $\mathrm{BF}_{10}$, $S_8$) | `astar`: $\gamma$ ($\sigma$, $\mathrm{BF}_{10}$, $S_8$) |
|---|---|---|
| `P-ACT-L + DR1 BAO + 20 pts` (repro) | $0.6308\pm0.0228$ ($+3.65\sigma$, $+1.12$, $0.8049$) | $0.6095\pm0.0226$ ($+2.71\sigma$, $+0.04$, $0.7998$) |
| `P-ACT-L + DR2 BAO + 20 pts` | $0.6309\pm0.0231$ ($+3.43\sigma$, $+0.96$, $0.8029$) | $0.6043\pm0.0219$ ($+2.59\sigma$, $-0.16$, $0.7965$) |
| `P-ACT-L + DR2 BAO + 17 pts` (no S,T,B) | $0.6311\pm0.0364$ ($+2.25\sigma$, $-0.28$, $0.8030$) | $0.5614\pm0.0408$ ($+0.26\sigma$, $-1.28$, $0.8087$) |
| `P-ACT-L + DR2 BAO + DESI PV` | $0.6456\pm0.0448$ ($+2.15\sigma$, $-0.27$, $0.8006$) | $0.4833\pm0.0786$ ($-0.87\sigma$, $-0.80$, $0.8325$) |
| `P-ACT-L + DR2 BAO + DESI PV + KiDS-L` | $0.6482\pm0.0439$ ($+2.22\sigma$, $-0.18$, $0.8009$) | $0.5095\pm0.0626$ ($-0.67\sigma$, $-0.99$, $0.8236$) |
| `P-ACT-L + DR1 SF+BAO + DESI PV` | $0.6239\pm0.0442$ ($+1.67\sigma$, $-0.68$, $0.8083$) | $0.4998\pm0.0585$ ($-0.86\sigma$, $-0.95$, $0.8333$) |
| `P-ACT-L + DR1 SF+BAO(no BGS) + DESI PV` | $0.6159\pm0.0460$ ($+1.43\sigma$, $-0.81$, $0.8106$) | $0.4720\pm0.0600$ ($-1.29\sigma$, $-0.74$, $0.8427$) |
| **`FLAGSHIP: DR1 SF+BAO + DESI PV + KiDS-L`** | **$0.6277\pm0.0435$ ($+1.79\sigma$, $-0.59$, $0.8073$)** | **$0.5215\pm0.0524$ ($-0.56\sigma$, $-1.09$, $0.8249$)** |
| `DR1 SF+BAO(no BGS) + DESI PV + KiDS-L` | $0.6193\pm0.0449$ ($+1.54\sigma$, $-0.73$, $0.8092$) | $0.5042\pm0.0537$ ($-0.85\sigma$, $-0.99$, $0.8299$) |
| `DR2 BAO + DESI PV + GAMA/WZ/VIP/FS + KiDS-L` | $0.6589\pm0.0421$ ($+2.57\sigma$, $+0.19$, $0.7992$) | $0.5679\pm0.0547$ ($+0.30\sigma$, $-1.16$, $0.8080$) |
| `eBOSS16(LRG+QSO) + DESI PV + KiDS-L` | $0.6190\pm0.0438$ ($+1.57\sigma$, $-0.74$, $0.8115$) | $0.5216\pm0.0515$ ($-0.57\sigma$, $-1.10$, $0.8283$) |
| **`FLAGSHIP + DES Y6 3x2pt` ($z_{\rm WL}=0.45$)** | $0.6232\pm0.0438$ ($+1.66\sigma$, $-0.66$, $0.8004$) | **$0.5542\pm0.0526$ ($+0.05\sigma$, $-1.17$, $0.8099$)** |
| `DR2 BAO + DESI PV + KiDS-L + DES Y6` | $0.6407\pm0.0447$ ($+2.05\sigma$, $-0.40$, $0.7962$) | $0.5580\pm0.0614$ ($+0.09\sigma$, $-1.11$, $0.8063$) |
| `DR1 SF+BAO + DESI PV + DES Y6` (no KiDS) | $0.6204\pm0.0446$ ($+1.58\sigma$, $-0.74$, $0.7993$) | $0.5573\pm0.0565$ ($+0.10\sigma$, $-1.15$, $0.8083$) |
| `DR1 SF+BAO + DESI PV + KiDS COSEBIs` | $0.6243\pm0.0442$ ($+1.68\sigma$, $-0.68$, $0.8077$) | $0.5075\pm0.0561$ ($-0.78\sigma$, $-1.00$, $0.8295$) |
| `FLAGSHIP + Boruah+20 raw` ($0.424\pm0.021$) | $0.5888\pm0.0297$ ($+1.33\sigma$, $-1.08$, $0.8134$) | $0.5454\pm0.0292$ ($-0.17\sigma$, $-1.41$, $0.8185$) |
| `FLAGSHIP + Boruah+20 lin` ($0.400\pm0.017$) | $0.6114\pm0.0268$ ($+2.34\sigma$, $-0.35$, $0.8099$) | $0.5791\pm0.0267$ ($+1.10\sigma$, $-1.23$, $0.8101$) |
| `FLAGSHIP + Said+20` ($0.338\pm0.027$) | $0.6683\pm0.0343$ ($+3.56\sigma$, $+1.31$, $0.8009$) | $0.6313\pm0.0381$ ($+2.25\sigma$, $-0.30$, $0.7978$) |

Three concrete takeaways emerge from Table 6.1:
- **Under legacy `a1` normalization**, replacing the 20-pt compilation with `DESI DR1 ShapeFit+BAO + DESI DR1 PV + KiDS-Legacy` (`FLAGSHIP`) drops significance from $+3.65\sigma$ ($\log_{10}\mathrm{BF}_{10} = +1.12$) to $+1.79\sigma$ ($\log_{10}\mathrm{BF}_{10} = -0.59$); across all 13 independent (non-2M++) combinations under `a1`, $\gamma$ remains $+1.43\sigma$ to $+2.57\sigma$ above $0.55$ ($\log_{10}\mathrm{BF}_{10} \in [-0.81, +0.19]$), reflecting the `P-ACT-LB` $a=1$ pull.
- **Under physical `astar` normalization without legacy 2M++ PV**, all 13 independent combinations in Table 6.1 lie within **$-1.29\sigma$ to $+0.30\sigma$** of GR $\gamma = 0.55$ ($\log_{10}\mathrm{BF}_{10} \in [-1.28, -0.74]$, all favoring GR), with the largest negative offset in `P-ACT-L + DR1 SF+BAO(no BGS) + DESI PV` without KiDS ($0.4720 \pm 0.0600$, $-1.29\sigma$, $\log_{10}\mathrm{BF}_{10} = -0.74$). Restricting to the 10 independent combinations that include galaxy weak lensing (`KiDS-Legacy` or `DES Y6`), the range narrows to **$-0.85\sigma$ (`no BGS + KiDS-L`) to $+0.30\sigma$** ($\log_{10}\mathrm{BF}_{10} \in [-1.17, -0.99]$).
- **Re-introducing legacy 2M++ PV data under `astar` normalization** confirms that changing normalization alone does not erase the positive pull of `Said+20` or the full 20-pt compilation: retaining the unedited 20-pt compilation under `astar` still leaves **$+2.71\sigma$** with `DR1 BAO` ($0.6095 \pm 0.0226$, $\log_{10}\mathrm{BF}_{10} = +0.04$) and **$+2.59\sigma$** with `DR2 BAO` ($0.6043 \pm 0.0219$, $\log_{10}\mathrm{BF}_{10} = -0.16$). Adding individual 2M++ points to `FLAGSHIP` (`astar`) gives $-0.17\sigma$ (`+ Boruah+20 raw`, $\log_{10}\mathrm{BF}_{10} = -1.41$), $+1.10\sigma$ (`+ Boruah+20 lin`, $\log_{10}\mathrm{BF}_{10} = -1.23$), and **$+2.25\sigma$** (`+ Said+20`: $0.6313 \pm 0.0381$, where $\log_{10}\mathrm{BF}_{10} = -0.30$ still mildly favors GR under $U[0,2]$ despite the $+2.25\sigma$ tail offset). By contrast, hierarchically marginalizing over the shared 2M++ calibration $\sigma_{8,g}=0.99\pm0.04$ with raw `Boruah+20` + `Said+20` (Table 6.2) gives $0.5662 \pm 0.0291$ ($+0.54\sigma$, $\log_{10}\mathrm{BF}_{10} = -1.36$).

### 6.2 Sensitivity Suite (`astar` Norm, Unless Noted) & Convergence Tables

![Sensitivity Suite and Convergence](figures/fig4_sensitivity_and_convergence.png)

| Sensitivity Variant (`FLAGSHIP` base, `astar`) | $\gamma$ | $\sigma$ from $0.55$ | $\log_{10}\mathrm{BF}_{10}$ | $S_8(0)$ | $\hat{R}_{\max}$ |
|---|---:|---:|---:|---:|---:|
| DESI PV: CF (`Turner+25`, $0.391\pm0.0805$) | $0.5369 \pm 0.0580$ | $-0.25\sigma$ | $-1.11$ | 0.8208 | 1.0007 |
| DESI PV: PS (`Qin+25`, $0.440\pm0.088$) | $0.5207 \pm 0.0581$ | $-0.53\sigma$ | $-1.07$ | 0.8250 | 1.0011 |
| DESI PV: MLF (`Lai+25`, $0.483\pm0.064$) | $0.5044 \pm 0.0539$ | $-0.85\sigma$ | $-0.99$ | 0.8293 | 1.0007 |
| `+ DES Y6` at $z_{\rm WL} = 0.00 / 0.30 / 0.45 / 0.60$ | $0.5921 / 0.5697 / 0.5550 / 0.5427$ | $+1.02 / +0.37 / +0.07 / -0.17\sigma$ | $-1.08 / -1.17 / -1.18 / -1.18$ | $0.803\text{--}0.813$ | $\le 1.0015$ |
| `+ Pantheon+ SN PV` (`2604.06361`, $\sigma_8=0.73\pm0.22$) | $0.5240 \pm 0.0527$ | $-0.52\sigma$ | $-1.12$ | 0.8243 | 1.0024 |
| `+ 2M++` hierarchical (`B_raw, S_raw`, $\sigma_{8,g}=0.99\pm0.04$) | $0.5662 \pm 0.0291$ | $+0.54\sigma$ | $-1.36$ | 0.8132 | 1.0007 |
| KiDS `gauss A_IA + T_AGN` / `no IA + DMO` | $0.5226\pm0.0523$ / $0.5550\pm0.0516$ | $-0.54$ / $+0.07\sigma$ | $-1.12$ / $-1.20$ | 0.8247 / 0.8122 | $\le 1.0012$ |
| Wide prior $U[-0.5, 2.5]$ | $0.5214 \pm 0.0522$ | $-0.57\sigma$ | $-1.27$ | 0.8250 | 1.0009 |
| `W-ACT-L` (no high-$\ell$ Planck)* + SF+BAO + DESI PV + KiDS-L (`astar`) | $0.5149 \pm 0.0517$ | $-0.69\sigma$ | $-1.08$ | 0.8276 | 1.0010 |
| `W-ACT-L` (no high-$\ell$ Planck)* + SF+BAO + DESI PV + KiDS-L (`a1`) | $0.6220 \pm 0.0337$ | $+2.10\sigma$ | $-0.37$ | 0.8076 | 1.0009 |

Across all 13 `FLAGSHIP` sensitivity variants under $a_* = 0.01$ in Table 6.2, $\gamma$ lies within **$-0.85\sigma$** (`DESI PV MLF`) to **$+1.02\sigma$** (`+ DES Y6` at $z_{\rm WL}=0.00$) of GR $0.55$, with $\log_{10}\mathrm{BF}_{10} \in [-1.36, -0.99]$.

*\*Note: `W-ACT-L` retains `planck_2018_lowl.EE_sroll2` for $\tau$ (standard in ACT's `W-ACT`), and its Gaussian compression is extracted from `w_actbase_l_bboss16_fsig8.npz` ($\gamma_0 \in [0.541, 0.722]$), which hard-truncates the $A_L$ tails (reweighting ESS = 2,367, excess kurtosis $-0.810$), giving a spuriously narrow $\sigma(A_L) = 0.0296$ (vs. published `W-ACT` $1.043 \pm 0.049$ in `2503.14452v2`) that also shrinks `W-ACT-L (a1)` to $\pm 0.0337$. Included strictly as a secondary no-high-$\ell$-Planck cross-check.*

**Savage-Dickey KDE bandwidth sensitivity** ($0.5\times / 1.0\times / 2.0\times$ Silverman):
- `P-ACT-LB DR1 + 20 pts [a1]`: $\log_{10}\mathrm{BF}_{10} = +1.34 / +1.22 / +0.98$.
- `FLAGSHIP [a1]`: $-0.62 / -0.61 / -0.62$.
- `FLAGSHIP [astar]`: $-1.10 / -1.09 / -1.09$.
- `FLAGSHIP + DES Y6 [astar]`: $-1.18 / -1.17 / -1.16$.

**Numerical & MCMC Convergence Table (tested one resolution beyond relied-on settings):**

| Axis | Settings Tested | Output Values | Drift (relied-on $\to$ finest) |
|---|---|---|---|
| Growth `n_grid` ($\Omega_m=0.30, \gamma=0.63$) | 200 / **600** / 1200 / 2400 | $D(0)/D_{\rm GR}(0) = 0.97059027 / \mathbf{0.97059120} / 0.97059128 / 0.97059131$ | $1.1\times 10^{-7}$ |
| Growth `a_star` ($z_*$) | 0.05 / 0.02 / **0.01** / 0.005 / 0.002 | $D(0)/D_{\rm GR}(0) = 0.97059879 / 0.97059171 / \mathbf{0.97059128} / 0.97059122 / 0.97059120$ | $8.3\times 10^{-8}$ |
| KiDS quadrature $(n_\ell, n_\theta, n_z, n_k)$ | (400,1200,40,140) / **(800,2400,60,220)** / (800,2400,120,220) / (1600,4800,120,360) | $\Delta\ln\mathcal{L}_{0.63-0.55} = -0.9878 / \mathbf{-1.0350} / -1.0283 / -1.0282$ | $0.0068$ ($\ln\mathcal{L}_{0.55}: -81.5065\to -81.5874$) |
| KiDS 3D spline $(\Omega_m,\sigma_8,\gamma)$ | `5x5x9` / **`7x7x11`** / `9x9x13` | $\gamma = 0.51994\pm0.05336$ / $\mathbf{0.52219\pm0.05263}$ / $0.52120\pm0.05254$ ($\mathrm{BF}=-1.099$) | $-0.0010$ |
| `A_L^eff` $(\ell_{\rm eff}, T(k))$ (`FLAGSHIP [astar]`) | `BBKS L50` / **`BBKS L150`** / `BBKS L500` / `EH98 L150` | $\gamma = 0.5101 / \mathbf{0.5231} / 0.5309 / 0.5254$ (`P-ACT-L[a1]`: $0.6536/\mathbf{0.6418}/0.6351/0.6398$) | $+0.0023$ vs EH98; $\pm 0.013$ across $L\in[50,500]$ |
| MCMC length (4 chains $\times N_{\rm prod}$) | 10k / 30k / **50k** / 100k | $\gamma = 0.51967 / 0.52021 / \mathbf{0.52115} / 0.52150\pm0.05244$; $\hat{R}=1.0055/1.0012/\mathbf{1.0008}/1.0005$; $\mathrm{ESS}=1542/5970/\mathbf{8018}/14914$ | $+0.00035$ |

*(Note: `50k` in the convergence table uses seed 500, matching the independent seed-208 Flagship run $\gamma=0.5215\pm0.0524$ to $0.0003$.)*

---

## 7. Honest Limitations & Weakest Step

The **weakest step** of this analysis is replacing a full Boltzmann-code MCMC (recomputing primary CMB, late ISW, and $C_L^{\phi\phi}(L)$ with modified growth self-consistently at every sample) by a 7D Gaussian summary of `P-ACT-L` in $(\omega_b, \omega_c, H_0, \ln 10^{10}A_s, n_s, \tau, A_L)$ coupled to a single scalar $A_L^{\rm eff}(\Omega_m, \gamma)$. Although validated directly against the released ACT+Planck DR6 $C_L^{\kappa\kappa}$ bandpowers ($|\Delta\chi^2_{19}| \le 0.45$ for $|\gamma-0.55|\le 0.13$) and across $\ell_{\rm eff}\in[50,500]$ and EH98 vs. BBKS, a full Boltzmann rerun would capture any residual non-Gaussianity, multipole-dependent lensing shape, and late-ISW coupling (primarily low-$\ell$ TT, which has large cosmic variance).

Additional explicit limitations and open questions:
1. **Model scope:** Flat $\Lambda$CDM background, fixed $\Sigma m_\nu = 0.06\,\mathrm{eV}$, constant scale-independent $\gamma$ ($\gamma_1 = 0$), and GR unlensed primary CMB/ISW. Dynamical dark energy ($w_0w_a$CDM), free curvature $\Omega_k$, free $\Sigma m_\nu$, and scale-dependent modified gravity are not fitted here.
2. **Weak-lensing approximations:** `KiDS-Legacy PeeE` uses NLA IA + approximate HMcode-like baryon suppression and fixed fiducial $n(z)$ inside the 3D spline (our `Nz_covariance.txt` MC gives $\sigma(S_8)=0.0036$ and $\sigma(\Delta\ln\mathcal{L}_{0.63-0.55})=0.228$; full mass-dependent IA and `HMcode2020` `log_T_agn` are not re-emulated). `DES Y6 3x2pt` is included as a published $S_8(z_{\rm WL})$ summary rather than a full Y6 3×2pt data vector.
3. **2M++ root cause:** We diagnose the $3.24\sigma$ $\beta$ discrepancy between `Boruah+20` and `Said+20`, their shared $\sigma_{8,g}=0.99\pm0.04$ ($\rho_{\min}=0.481$), and inconsistent Juszkiewicz+10 linearization, but do not re-reduce raw 2M++/6dFGSv/SDSS FP catalogs from scratch.
4. **Prior dependence of Bayes factors:** $\log_{10}\mathrm{BF}_{10}$ scales with prior width ($\log_{10}\mathrm{BF}_{10} = -1.09$ for $U[0,2]$ vs. $-1.27$ for $U[-0.5,2.5]$); posterior $\gamma$ intervals are unaffected (`0.5215` vs `0.5214`).
5. **`W-ACT-L` compression truncation:** `w_actbase_l_bboss16_fsig8.npz` only spans $\gamma_0 \in [0.541, 0.722]$ and retains `planck_2018_lowl.EE_sroll2` for $\tau$ (standard in ACT's `W-ACT`), so reweighting to remove `eBOSS LRG` and `fsigma8` hard-truncates the $A_L$ tails (ESS = 2,367, excess kurtosis $-0.810$), yielding a spuriously narrow $\sigma(A_L) = 0.0296$ (vs. `P-ACT-L` $0.0366$ and Louis et al. 2025 `W-ACT` $1.043 \pm 0.049$) that also shrinks `W-ACT-L (a1)` to $\pm 0.0337$; `W-ACT-L` rows are secondary no-high-$\ell$-Planck cross-checks only.

---

## 8. Files & Reproduction Command

All paths below are relative to the submission folder:

- `cosmo_lib.py` — growth integrators (`a1`, `astar`, RK45 GR ODE), BAO distances, `A_L^eff`, EH98 transfer, Takahashi+12 Halofit, exact `2pt_stats` `KiDS-Legacy PeeE`, `DESI DR1 ShapeFit`, `GaussianBAO`.
- `download_data.py` — downloads and SHA-256-verifies `data/KiDS_Legacy_bandpowers.fits`, `data/kids_nz_cov.txt`, and all seven `data/desi_sf/*.h5` files from their official public release URLs (`https://kids.strw.leidenuniv.nl/sci_data/KiDS_Legacy_cosmic_shear_data_release.tar.gz` and `https://data.desi.lbl.gov/public/dr1/vac/dr1/full-shape-bao-clustering/v1.0/data/likelihood/`); optional `--with-lambda` also downloads and parses the public NASA LAMBDA ACT DR6.02 `gamma_camb` chains (`https://lambda.gsfc.nasa.gov/data/act/chains/gamma/`) into the cache directory.
- `extract_act_inputs.py` — extracts compact 7D Gaussian summaries & surrogates from NASA LAMBDA ACT DR6 chains (already run; outputs in `data/`).
- `analyze_gamma.py` — master 1-core analysis producing `results_summary.json` (~73 min from scratch with cached KiDS splines; missing `kids_spline_*.npz` auto-rebuild in `$TMPDIR/PC-007591` if `TMPDIR` is set or `.cache/` inside the folder, adding a few minutes; Section 2 reads optional LAMBDA `.npz` chains in that cache directory and skips cleanly if absent).
- `extra_checks.py` — 1-core follow-up verification producing `extra_checks.json` (~8 min; Section 5 reads optional `p_actbase_l_b.npz` in the cache directory and skips cleanly if absent).
- `make_figures.py` — produces `figures/fig{1..4}_*.png` (~3 s, offline, reads only `results_summary.json`, `extra_checks.json`, and `data/AL_eff_tables.npz`).
- `data/` (~1.3 MB self-contained, verified by `python3 download_data.py --verify`):
  - `data/KiDS_Legacy_bandpowers.fits`, `data/kids_nz_cov.txt`
  - `data/desi_sf/` (all 7 HDF5 files):
    - `likelihood_bao_syst_Lya_GCcomb_z1.8-4.2.h5`
    - `likelihood_shapefit_spectrum-poles-rotated+bao-recon_syst-rotation-hod-photo_BGS_BRIGHT-21.5_GCcomb_z0.1-0.4_thetacut0.05.h5`
    - `likelihood_shapefit_spectrum-poles-rotated+bao-recon_syst-rotation-hod-photo_ELG_LOPnotqso_GCcomb_z1.1-1.6_thetacut0.05.h5`
    - `likelihood_shapefit_spectrum-poles-rotated+bao-recon_syst-rotation-hod-photo_LRG_GCcomb_z0.4-0.6_thetacut0.05.h5`
    - `likelihood_shapefit_spectrum-poles-rotated+bao-recon_syst-rotation-hod-photo_LRG_GCcomb_z0.6-0.8_thetacut0.05.h5`
    - `likelihood_shapefit_spectrum-poles-rotated+bao-recon_syst-rotation-hod-photo_LRG_GCcomb_z0.8-1.1_thetacut0.05.h5`
    - `likelihood_shapefit_spectrum-poles-rotated+bao-recon_syst-rotation-hod-photo_QSO_GCcomb_z0.8-2.1_thetacut0.05.h5`
  - `data/bao_data/` (8 files), `data/fsigma8_nhw23_20pts.txt`, `data/act_lens_27pt.npz`, `data/AL_eff_tables.npz`, `data/camb_surrogates.npz`, `data/gauss_{P_ACT,P_ACT_L,P_ACT_LB,W_ACT_L,W_ACT_LB_BOSS}.npz`.
- `results_summary.json`, `extra_checks.json`, `figures/fig{1_forensic_ladder,2_normalization_mechanism,3_joint_constraints,4_sensitivity_and_convergence}.png`.

**Reproduce (from inside the submission folder; 1 CPU core, <3 GB RAM):**

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
python3 download_data.py --verify   # or omit --verify to fetch any missing data files
python3 -u analyze_gamma.py && \
python3 -u extra_checks.py && \
python3 make_figures.py
```

*(By default all required inputs in `data/` are bundled and `analyze_gamma.py`, `extra_checks.py`, and `make_figures.py` run offline; cache files are stored in `$TMPDIR/PC-007591` when `TMPDIR` is set, or `.cache/` otherwise. To also reproduce the optional LAMBDA chain sections—`extract_act_inputs.py`, Section 2 of `analyze_gamma.py`, and Section 5 of `extra_checks.py`—first run `python3 download_data.py --with-lambda`. The included `results_summary.json`, `extra_checks.json`, and 4 PNGs were generated from the full run including the LAMBDA chains.)*
