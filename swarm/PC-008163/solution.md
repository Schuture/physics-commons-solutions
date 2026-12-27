# PC-008163: What Powers the Rest-Optical Light of JWST Little Red Dots?
## A Coupled Radiative-Transfer, Kinematic, X-Ray, and Cosmological Population Test of Gas-Enshrouded Black Holes (BH*) versus Pre-Collapse Supermassive Stars (SMSs)

---

## 1. Executive Summary & Exact Scoped Claim

**Verdict:** `result` (resolving the `still_open` population-level and diagnostic-degeneracy questions within stated physical and observational scope).

**Question addressed (`still_open`):** *"Can both routes [dense-gas-enshrouded accreting black holes (BH*) vs pre-collapse supermassive stars (SMSs)] contribute to the population, and can the observed ranges of continuum shapes, Balmer features and X-ray limits distinguish their contributions?"*

**Main Quantitative Results:**
1. **Can both routes contribute to the observed LRD population? Yes, but only asymmetrically—dense-gas-enshrouded accreting black holes (`BH*`) must power the bulk of spectroscopically confirmed broad-line LRDs, while pre-collapse SMSs are restricted to a subdominant minority at low dust-free thermal luminosities ($L_{\rm BB} \lesssim 1.7\times 10^{44}\,\mathrm{erg\,s^{-1}}$) and narrow/moderate line widths ($\mathrm{FWHM} \lesssim 1500\,\mathrm{km\,s^{-1}}$):**
   - **Rapidly accreting metal-free Pop III SMSs (`SMS-Acc`; Hosokawa/Nandal & Loeb 2025, `arXiv:2507.12618`)** are capped at **$f_{\rm SMS\text{-}Acc}^{\max} \le 0.011$** globally (fiducial local SMBH density cap $n_{\rm SMBH,0} \le 3\times 10^{-2}\,\mathrm{cMpc}^{-3}$; $\le 0.036$ at $10^{-1}\,\mathrm{cMpc}^{-3}$) by Soltan-type remnant overproduction ($n_{\rm dead} = 2.246\,\mathrm{cMpc}^{-3}$, $\rho_{\rm BH} = 1.36\times 10^6\,M_\odot\,\mathrm{cMpc}^{-3}$ if 100% of sub-GR LRDs were `SMS-Acc`), dropping to $f_{\rm SMS\text{-}Acc}^{\max} = 0$ above $L_{\rm BB} = 1.48\times 10^{44}\,\mathrm{erg\,s^{-1}}$, and are bounded to **$f_{\rm SMS\text{-}Acc} \le 0.054$** (fiducial) to **$\le 0.080$** (optimistic) at 95% credibility across our compiled, deduplicated sample of $N = 62$ unique individual broad-line LRDs (`Spec62`; $\ln\mathrm{BF}_{\rm BH^*/SMS} = +506$ to $+538$).
   - **Thermally relaxed, metal-enriched Fe-inflated H-burning SMSs (`SMS-Fe`; Lu 2026, `arXiv:2609.22507`)** avoid cosmological remnant overproduction below the GR-instability ceiling ($n_{\rm dead} = 6.21\times 10^{-2}\,\mathrm{cMpc}^{-3}$, $\rho_{\rm BH} = 1.53\times 10^4\,M_\odot\,\mathrm{cMpc}^{-3}$ at $\eta = \eta_{\max}/2$, $\tau_{\rm SMS} = 1.2\,$Myr $\implies$ demographic cap $f_{\rm SMS\text{-}Fe}^{\max} \le 0.40$ at $n_{\rm SMBH,0} \le 3\times 10^{-2}\,\mathrm{cMpc}^{-3}$ or $\le 0.83$ at $10^{-1}\,\mathrm{cMpc}^{-3}$). However, confronted directly with the $N = 62$ real spectroscopic broad-line LRDs (`Spec62`: Yue+24 $N=17$, Taylor+24 LRDs $N=21$, Taylor+26 $z>7$ LRDs $N=20$, Lyon+26 $N=4$):
     - Using **dust-free $L_{\rm BB} + \mathrm{FWHM}$ only** (without continuum $T_{\rm eff}$ or $L_{\rm H\alpha}/L_{\rm BB}$): hierarchical mixture inference bounds **$f_{\rm SMS\text{-}Fe} \le 0.073$ (95% CI, fiducial $7000\,$K, $0.80\,v_{\rm esc}$, rigid GR; $\ln\mathrm{BF} = +187.3$)**, **$\le 0.132$ (optimistic NLTE-cooled $5700\,$K, $1.15\,v_{\rm esc}$, diff-rot GR; $\ln\mathrm{BF} = +107.8$)**, and **$\le 0.313$ (optimistic hot $7000\,$K, $1.15\,v_{\rm esc}$, diff-rot GR—the upper kinematic-only ceiling when $T_{\rm eff}$ is unmeasured; $f_{\rm med}=0.092$, $\ln\mathrm{BF}=+84.0$)**. Under non-circular SMS-calibrated luminosity inference ($L_{\rm H\alpha}/L_{\rm BB} = 0.020\text{–}0.035$), pure `SMS-Fe` is rejected even more strongly ($\ln\mathrm{BF} = +105$ to $+404$; $f_{95} = 0.118\text{–}0.167$ fiducial, $0.295\text{–}0.366$ hot optimistic).
     - Using a **100-seed parametric moment-matched ensemble (`Pop146`)** reproducing de Graaff+26's 146-LRD published distributions of $(L_{\rm BB}, T_{\rm eff}, D_B, L_{\rm H\alpha}/L_{\rm BB}, \mathrm{FWHM}, L_X, \mathrm{O\,I}\,\lambda 8446)$ (the individual PRISM table is Zenodo-gated): adding $T_{\rm eff} \approx 4700\,$K and $L_{\rm H\alpha}/L_{\rm BB} \approx 6.6\%$ immediately collapses the hot $7000\,$K optimistic ceiling from $0.313$ down to **$f_{95} = 0.023$ (16th–84th pct $[0.021, 0.027]$, $\ln\mathrm{BF}=+2123$)** and bounds the NLTE-cooled $5700\,$K optimistic case to **$f_{95} = 0.047$ ($[0.036, 0.064]$) with $\mathrm{O\,I}\,\lambda 8446$** and **$0.059$ ($[0.043, 0.077]$) without $\mathrm{O\,I}\,\lambda 8446$** (fiducial: **$0.020$** $[0.020, 0.021]$).
2. **Which observables leave BH\* vs SMS degenerate, and which cleanly break the degeneracy?**
   - **Degenerate observables (cannot distinguish BH\* from SMS):**
     - *Balmer break strength alone ($D_B$)*: Mutual Information $\mathrm{MI} = 0.039$ bits, $\mathrm{AUC} = 0.616$, **99.4% ambiguous**—exact Feautrier radiative transfer shows all three routes (`BH*`, `SMS-Fe`, `SMS-Acc`) span the full observed break range $D_B(4050/3550) \in [1, 13+]$ once Ly$\alpha$-trapped $n=2$ overpopulation ($b_2 \gtrsim 10$) or dense-gas reprocessing operates.
     - *Chandra X-ray upper limits alone*: $\mathrm{MI} = 0.038$ bits, tie-aware $\mathrm{AUC} = 0.539$, **96.0% ambiguous** ($D_B + L_X$: $0.077$ bits, **95.5% ambiguous**). Exact 3D spherical Monte Carlo Compton+photoelectric transfer shows that the **same** dense BH\* envelope column ($N_H \sim n_H R_{\rm phot} \gtrsim 10^{25.2}\text{–}10^{26.5}\,\mathrm{cm}^{-2}$, $\tau_T \sim 11\text{–}232$) required to thermalize the $T_{\rm eff} \approx 4700\,$K optical continuum automatically suppresses rest-frame $2\text{–}14\,$keV X-rays by $1.36$ to $>5\,$dex even at $Z = 0.01\text{–}0.1\,Z_\odot$, matching the 390 Ms Sacchi+25 CDFS stack ($N=55, z\approx 6$) just like an intrinsically X-ray-silent SMS. Only **X-ray detections** (e.g., XMMLSS-AGN-1 in Lyon+26, Cappelluti+26) immediately exclude pure SMSs.
     - *Dust-free luminosity $L_{\rm BB}$ alone* (photometric surveys without spectroscopy, using matched pre-GR luminosity priors): bounds `SMS-Fe` only weakly ($f_{95} \le 0.511$ in Kocevski+24 $N=341$ and $\le 0.201$ in Akins+24 $N=434$ at $T=5000\,$K), while *continuum $\{T_{\rm eff}, D_B\}$* remains **70–88% ambiguous** ($\mathrm{MI} = 0.187\text{–}0.362$ bits) against Hayashi/NLTE-cooled SMSs (though LTE `SMS-Fe` at $T_{\rm eff} \approx 7000\,$K, optical color $T_{\rm BB} \approx 8900\,$K, already separates cleanly at $0.946$ bits).
   - **Degeneracy-breaking observables:**
     1. **The $T_{\rm eff}$–$L_{\rm H\alpha}/L_{\rm BB}$–$v_{\rm esc}$ Catch-22 (central quantitative bottleneck):** Exact Bose–Einstein quadrature establishes that a cool passive stellar photosphere at $T_{\rm eff} = 4662\text{–}5000\,$K (Sun+26/de Graaff+26 typical LRD) has Lyman-continuum fraction $f_{\rm LyC} = 10^{-11}\text{–}10^{-10}$ and—even converting 100% of *all* Balmer-continuum photons ($h\nu > 3.40\,$eV) from Ly$\alpha$-trapped $n=2$ into H$\alpha$—cannot exceed $L_{\rm H\alpha}/L_{\rm bol} = 0.63\text{–}0.91\%$ (Case B) or $1.39\text{–}2.02\%$ (absolute 100%-photon thermodynamic ceiling), **3.3–10.5× below** the observed $L_{\rm H\alpha}/L_{\rm BB} = 6.6\%$ ($3.9\text{–}11.2\%$, de Graaff+26 eq. 4). Raising $T_{\rm eff}$ to $7000\,$K (`SMS-Fe`) lifts the Balmer-continuum ceiling to $3.51\%$ (Case B) / $7.76\%$ (100% max) and raises $v_{\rm esc}$ by $1.4\times$, **but** simultaneously makes the continuum $\sim 2200\,$K hotter than observed stacks AND still leaves the Ly$\beta$ ($12.09\,$eV) fraction at $2.86\times 10^{-6}$—**$\sim 450\times$ too low** to Bowen-pump the $\mathrm{O\,I}\,\lambda 8446$ emission ($L_{\rm OI}/L_{\rm BB} \sim 1.3\times 10^{-3}$) detected in 60% of LRDs.
     2. **Dust-free $L_{\rm BB}$ + Broad Balmer $\mathrm{FWHM}$ + $L_{\rm H\alpha}/L_{\rm BB}$ + $\mathrm{O\,I}\,\lambda 8446$ ($\mathcal{S}_7$):** For any Eddington-limited SMS, $v_{\rm esc}(R_{\rm phot}) = (\kappa_T / c)^{1/2}(L_{\rm BB}\sigma_{\rm SB}/\pi)^{1/4} T_{\rm eff} \approx 750\text{–}1650\,\mathrm{km\,s^{-1}}$; **$91.9\%$ ($57/62$)** of `Spec62` exceed $v_{\rm esc}(5000\,\mathrm{K})$ and **$88.7\%$ ($55/62$)** exceed $v_{\rm esc}(7000\,\mathrm{K})$, while $24\%$ of all 775 photometric LRDs and $33.9\%$ of `Spec62` exceed the moderately rotating GR ceiling $L_{\rm GR}(\eta_{\max}/2) = 1.74\times 10^{44}\,\mathrm{erg\,s^{-1}}$ ($3.5\text{–}9.7\%$ exceed rigid mass-shedding $4.48\times 10^{44}\,\mathrm{erg\,s^{-1}}$). Jointly, full JWST optical spectroscopy + $\mathrm{O\,I}\,\lambda 8446$ ($\mathcal{S}_7$) achieves **$\mathrm{MI} = 0.990$ bits ($\mathrm{AUC} = 1.000$)** fiducially and **$\mathrm{MI} = 0.673$ bits ($\mathrm{AUC} = 0.967$)** even under maximally optimistic SMS relaxations.
     3. **Kudritzki Flux-Weighted Surface Gravity Consistency Check:** Extending Sun+26's (`2609.09274` §3.1–3.2) $\log g \to L_{\rm bol}/L_{\rm Edd} \sim 5\text{–}50$ inference to a mass- and luminosity-independent SMS hydrostatic floor $g_{\rm Edd}(T_{\rm eff}) = \kappa_T \sigma_{\rm SB} T_{\rm eff}^4 / c$, all four Sun+26 117-LRD stacks ($\log g_{\rm obs} = -1.9$ to $-2.5$ at $T_{\rm eff} = 4233\text{–}4757\,$K) lie **1.4–2.0 dex below** $\log g_{\rm Edd} = -0.69$ to $-0.48$ ($f_{\rm Edd} = 25\text{–}104$, $8.4\sigma$ Median / $20.2\sigma$ Luminous if hydrostatic, subject to Sun+26's outflow dynamical-support caveat $g_{\rm dyn} \neq 0$).

---

## 2. Compiled Public Observational Datasets

All datasets reside in `submission/PC-008163/data/` and were extracted directly from primary public repositories and opened 2024–2026 arXiv papers:

| Dataset File | Primary Source | Sample Size & Redshift | Key Observables Used & Deduplication Notes |
| :--- | :--- | :--- | :--- |
| `kocevski24_lrds.csv` | Kocevski+24 (`2404.03576`, `Kocevski24.Table3.dat`) | $N = 341$, $z = 2.44\text{–}11.92$ | $z$, $m_{444}$, $\beta_{\rm UV}$, $\beta_{\rm opt}$, $M_{\rm UV}$ $\to$ dust-free $L_{\rm BB}$ |
| `akins24_lrds.csv`, `akins24_bol_lf.csv` | Akins+24 (`2406.10341`, `akins24_cw`) | $N = 434$ + 14-bin LF ($z = 5\text{–}9$) | $m_{444}$, $z_{\rm qso}$, dust-corrected $L_{\rm bol}$, bolometric LF |
| `yue24_xray_lrds.csv` | Yue+24 (`2404.13290`, `all_lrds_final.fits` + Table 3) | $N = 19$ raw ($17$ unique in `Spec62`; + 34-LRD stack), $z = 4.1\text{–}6.9$ | $L_{\rm H\alpha}$, $\mathrm{FWHM}_{\rm H\alpha}$, Chandra 2–10 keV upper limits. `CEERS_00672` & `CEERS_00746` deduplicated against `Taylor+24` (`sep < 0.06"`), eliminating Harikane+23's $+1.31/+1.46\,$dex dust-corrected $L_{\rm H\alpha}$ inflation while retaining their Chandra limits. |
| `taylor24_blagn.csv` | Taylor+24 (`2409.06772`, Table 1) | $N = 63$ ($21$ LRD-flagged + $42$ non-LRD), $z = 3.5\text{–}6.0$ | Observed dust-free $F_{\rm H\alpha,tot}$, $F_{\rm H\alpha,broad}$, $\mathrm{FWHM}_{\rm H\alpha}$, $M_{\rm BH,vir}$ |
| `taylor26_z7_lrds.csv` | Taylor+26 (`2610.37564`, Table 1) | $N = 20$ (100% LRDs, demagnified), $z = 7.04\text{–}9.3$ | $F_{\rm H\beta,broad}$, $\mathrm{FWHM}_{\rm H\beta}$, $\mathrm{EW}_{\rm H\beta}$, $\mu$ (`J001419.16-302405.6` = A2744-QSO1, $\mu=6.94$) |
| `lyon26_z2_lrds.csv` | Lyon+26 (`2611.26710`, Tables 1, 2, 4, 5, 6) | $N = 4$ Cosmic Noon LRDs (+ 2 AGN), $z = 2.1\text{–}2.4$ | Exponential $\mathrm{FWHM}_{\rm H\alpha}$, $L_{\rm H\alpha,tot} = 1.10\,L_{\rm H\alpha,broad}$ (per Table 2 narrow-to-broad $\sim 10\%$ ratio), $\mathrm{H\alpha/H\beta}$, Chandra $L_X$ |
| `sun26_stacks.csv` | Sun, Naidu+26 (`2609.09274`, Table 2) | 4 host-subtracted stacks ($N = 117$ LRDs, $z_{\rm med}=4.54$) | $L_{5500}$, $T_{\rm eff}$, $\log g$, $R_{\rm phot}$, $L_{\rm bol}$, $v_{\rm blue,95\%}$ |
| `benchmarks_and_stacks.json` | Naidu+26 (`2503.16596`), de Graaff+25/26 (`2503.16600`, `2511.21820`), Sacchi+25 (`2505.09669`), Juodžbalis+26 (`2508.21748`), Zou+26 (`2611.37914`) | MoM-BH\*-1, The Cliff, A2744-QSO1; Sacchi+25 390 Ms stack ($N=55$); de Graaff+26 ($N=146$) | Exact $D_B$, $T_{\rm eff}$, $L_{\rm BB}$, $\mathrm{FWHM}$, $L_{\rm H\alpha}$–$L_{\rm BB}$ eq. (4), $\mathrm{O\,I}\,\lambda 8446$, 390 Ms Chandra limits |

Cross-matching all coordinates across `Yue+24`, `Taylor+24_LRD`, `Taylor+26`, and `Lyon+26` confirms **zero** remaining duplicates (`sep < 2"`) in `Spec62` ($17 + 21 + 20 + 4 = 62$ unique broad-line LRDs).

---

## 3. Module 1: First-Principles Photospheric & Reprocessing Radiative Transfer (`rt_atmosphere.py`)

### 3.1 Physical Equations & Solver
We solve 1D plane-parallel hydrostatic atmospheres ($dP_{\rm gas}/d\tau_R = g_{\rm eff}/\kappa_R$, with radiative-pressure correction $g_{\rm eff} = \max(g - \kappa_R \sigma_{\rm SB} T_{\rm eff}^4/c,\, 0.02\,g)$; note the $0.02\,g$ numerical hydrostatic floor suppresses super-Eddington density inversions in deep layers) on an exact Hopf–Eddington temperature profile $T^4(\tau_R) = \frac{3}{4} T_{\rm eff}^4[\tau_R + q(\tau_R)]$. At every depth point, exact charge-neutral Saha–Boltzmann ionization equilibrium is solved for H, He, H$^-$, and low-IP metal electron donors ($Z/Z_\odot$), including an explicit NLTE H($n=2$) departure coefficient $b_2 \ge 1$ for Ly$\alpha$ resonance trapping. Monochromatic continuum opacity combines H$^-$ bound-free and free-free (John 1988), H I bound-free ($n=1\ldots 5$ with Menzel–Pekeris Gaunt factors), H I free-free, and coherent Thomson scattering ($\kappa_{\rm es} = n_e \sigma_T/\rho$). At each wavelength, the exact scattering transfer equation
$$\mu^2 \frac{\partial^2 u_\nu}{\partial \tau_\nu^2} = u_\nu - S_\nu, \qquad S_\nu = (1-\omega_\nu) B_\nu(T) + \omega_\nu J_\nu$$
is solved via Accelerated Lambda Iteration (ALI) with an exact second-order Feautrier tridiagonal solver (Thomas algorithm, `@njit`) and $N_\mu$-point Gauss–Legendre angular quadrature on $\mu \in [0,1]$, converged to relative residual $<10^{-9}$. *Continuum-only modeling note:* the plane-parallel stellar atmosphere solver tracks bound-free continuum edges without high-order Balmer-line Stark confluence (hence we evaluate both exact continuum $D_B(4050/3550)$ and PRISM $R=50$ LSF-convolved $D_B^{\rm PRISM}(4050/3670)$), whereas Inglis–Teller Balmer-line confluence ($n_{\max}$ from $n_e$) is included explicitly in our parallel BH\* external dense-gas reprocessing slab ($N_H \in [10^{24}, 10^{26}]\,\mathrm{cm}^{-2}$, $n_H \in [10^9, 10^{11}]\,\mathrm{cm}^{-3}$, $T_{\rm gas} \in [6500, 10000]\,$K).

### 3.2 Benchmark & Convergence Table (Module 1)
Limiting-case checks: grey Hopf pure-absorption passes to $2\times 10^{-6}$, Chandrasekhar isotropic scattering ($\omega=0.5$) passes to $1.6\times 10^{-4}$, and a standard A0 V LTE atmosphere ($T_{\rm eff} = 9500\,$K, $\log g = 4.0$, $Z = Z_\odot$) yields $D_B(4050/3550) = 3.321$, $D_B(\text{edge}) = 3.498$, and $F_{\rm bol}/(\sigma_{\rm SB} T_{\rm eff}^4) = 0.975$. Grid convergence (running one step beyond fiducial $N_\tau = 240, N_\mu = 8, N_\lambda = 220$):

| Grid | $N_\tau$ | $N_\mu$ | $N_\lambda$ | SMS-7000 LTE $D_B(4050/3550)$ | SMS-7000 PRISM $D_B(4050/3670)$ | SMS-7000 $T_{\rm BB}$ (K) | $F_{\rm bol}/\sigma T_{\rm eff}^4$ | NLTE-5000 ($b_2=100$) $D_B(4050/3550)$ | NLTE-5000 $T_{\rm BB}$ (K) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| Coarse | 60 | 4 | 100 | 5.31083 | 1.29158 | 9064.0 | 0.99172 | 12.4734 | 5728.9 |
| Medium | 120 | 6 | 150 | 5.34864 | 1.29137 | 8989.2 | 0.99158 | 12.5028 | 5693.5 |
| **Fiducial** | **240** | **8** | **220** | **5.36389** | **1.29122** | **8919.5** | **0.99074** | **12.5136** | **5649.4** |
| **Refined (+1)** | **480** | **16** | **360** | **5.36808** | **1.29120** | **8898.1** | **0.99082** | **12.5184** | **5642.5** |

Changes between Fiducial and Refined (+1) are $\le 0.08\%$ in $D_B$, $\le 0.24\%$ in $T_{\rm BB}$, and $\le 0.01\%$ in $F_{\rm bol}$.

### 3.3 Key Results from Module 1
1. **Balmer-break degeneracy:** Across our 153-model atmosphere grid, `BH*` photospheres produce $D_B(4050/3550) \in [0.95, 5.82]$ (LTE) and $[1.62, 20.34]$ (NLTE $b_2 \ge 100$), while external dense-gas reprocessing slabs reach $[1.69, 36.06]$. Simultaneously, `SMS-Fe` produces $[0.90, 5.96]$ (LTE) and $[2.08, 13.05]$ (NLTE), and `SMS-Acc` produces $[0.72, 5.87]$ (LTE) and $[0.64, 13.67]$ (NLTE). Thus **Balmer break strength alone does not separate BH\* from SMS**.
2. **Optical color temperature separation for LTE `SMS-Fe`:** Because low-gravity $T_{\rm eff} = 6000\text{–}8000\,$K atmospheres have an opacity minimum between the Balmer ($3646\,$\AA) and Paschen ($8204\,$\AA) edges, optical continuum photons emerge from deeper, hotter layers: `SMS-Fe` LTE atmospheres yield $T_{\rm BB}(0.4\text{–}1.0\,\mu\mathrm{m}) \in [7129, 11098]\,$K ($8920\,$K at $T_{\rm eff}=7000\,$K), systematically hotter by $\sim 2500\text{–}4000\,$K than the de Graaff+26 typical LRD ($T \sim 5000\,$K, cool tail to $2000\,$K) and Sun+26 117-LRD stacks ($T_{\rm eff} = 4233\text{–}4757\,$K). By contrast, `BH*` photospheres span $T_{\rm BB} \in [3103, 11880]\,$K.
3. **Kudritzki Flux-Weighted Surface Gravity Consistency Check on Sun+26 (117-LRD stacks):** Sun, Naidu et al. (`2609.09274` §3.1–3.2) already inferred super-Eddington $L_{\rm bol}/L_{\rm Edd} \sim 5\text{–}50$ and $M_{\rm BH*} \sim 10^{4\text{–}5}\,M_\odot$ from their fitted $\log g$ and $R_{\rm phot}$. Casting this via the mass- and luminosity-independent Eddington gravity floor for *any* hydrostatic Eddington-limited SMS ($L_\star = f_{\rm Edd} L_{\rm Edd,T}$, $f_{\rm Edd} \le 1$, $\kappa_T = 0.34\,\mathrm{cm^2\,g^{-1}}$):
   $$g_{\rm Edd}(T_{\rm eff}) = \frac{G M_\star}{R_{\rm phot}^2}\bigg|_{f_{\rm Edd}=1} = \frac{\kappa_T \sigma_{\rm SB} T_{\rm eff}^4}{c}.$$
   Since hydrogen recombination lowers $\kappa_{\rm phot} \ll \kappa_T$ at $T_{\rm eff} < 7000\,$K, a hydrostatic SMS must satisfy $\log g \ge \log g_{\rm Edd}(T_{\rm eff})$:

| Sun+26 Stack ($N$) | $T_{\rm eff}$ (K) | $\log L_{\rm bol}$ | $\log g_{\rm obs}$ | $\log g_{\rm Edd,SMS}^{\min}$ | Implied $f_{\rm Edd}$ (hydrostatic) | Hydrostatic Tension ($\sigma$) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| Median BH\* ($N=117$) | $4662^{+27}_{-15}$ | $43.8\pm 0.1$ | $-2.2\pm 0.2$ | $-0.52$ | $48.1$ | $8.4\sigma$ |
| Luminous BH\* ($N=17$) | $4757^{+37}_{-20}$ | $44.5\pm 0.1$ | $-2.5\pm 0.1$ | $-0.48$ | $104.1$ | $20.2\sigma$ |
| Inter. BH\* ($N=85$) | $4716^{+38}_{-40}$ | $43.8\pm 0.1$ | $-1.9^{+0.9}_{-0.4}$ | $-0.50$ | $25.3$ | $1.6\sigma$ |
| Faint BH\* ($N=15$) | $4233^{+23}_{-21}$ | $43.5\pm 0.1$ | $-2.5\pm 0.3$ | $-0.69$ | $65.3$ | $6.0\sigma$ |

*Scope caveat:* As Sun+26 (§3.1) emphasize, atmosphere fits constrain net gravity $g_{\rm net} = g_{\rm grav} - g_{\rm dyn}$; strong eruptive mass loss ($g_{\rm dyn} \to g_{\rm grav}$) could reduce $g_{\rm net}$, but sustained super-Eddington outflows on Myr timescales are characteristic of super-Eddington BH\*s rather than hydrostatic H-burning SMSs.

---

## 4. Module 2: Broad Balmer Energetics, $\mathrm{O\,I}\,\lambda 8446$, Escape Velocity & Electron Scattering (`balmer_kinematics.py`)

### 4.1 The Photospheric $T_{\rm eff}$–$L_{\rm H\alpha}/L_{\rm BB}$ Catch-22
Across 146 LRDs, de Graaff+26 (`2511.21820`, eq. 4) measure $L_{\rm H\alpha} = 10^{42.82\pm 0.04}(L_{\rm BB}/10^{44})^{0.94\pm 0.08}$ ($0.23\,$dex scatter)—i.e., $L_{\rm H\alpha}/L_{\rm BB} = 0.066^{+0.046}_{-0.027}$ (broad component $\sim 70\%$, so $L_{\rm H\alpha,broad}/L_{\rm BB} \approx 4.6\%$), plus $\mathrm{O\,I}\,\lambda 8446$ detected in 60% of LRDs at $L_{\rm OI}/L_{\rm H\alpha} \sim 0.02$ ($L_{\rm OI}/L_{\rm BB} \sim 1.3\times 10^{-3}$).

Using mapped Gauss–Legendre quadrature (converged to $10^{-15}$ vs `scipy.quad` across $n_q \in \{100, 400, 800, 1600\}$), we compute exact blackbody photon-energy ceilings for a passive cool SMS photosphere with no central hard-UV engine:

| $T_{\rm eff}$ (K) | $f_{\rm LyC}$ ($>13.6\,$eV) | $f_{\rm Ly\beta}$ ($>12.09\,$eV) | $(L_{\rm H\alpha}/L_{\rm bol})_{\rm BalC}^{\rm Case\,B}$ | $(L_{\rm H\alpha}/L_{\rm bol})_{\rm BalC}^{\rm 100\%\,max}$ | Deficit vs Obs. $6.6\%$ (Case B / Max) |
| :---: | :---: | :---: | :---: | :---: | :---: |
| 4233 (Sun+26 Faint) | $5.59\times 10^{-13}$ | $2.49\times 10^{-11}$ | $0.0035$ | $0.0077$ | $19.0\times$ / $8.6\times$ |
| 4662 (Sun+26 Median) | $1.30\times 10^{-11}$ | $3.98\times 10^{-10}$ | $0.0063$ | $0.0139$ | $10.5\times$ / $4.7\times$ |
| 5000 (de Graaff+26 typ.) | $1.05\times 10^{-10}$ | $2.48\times 10^{-9}$ | $0.0091$ | $0.0202$ | $7.3\times$ / $3.3\times$ |
| 6000 | $1.19\times 10^{-8}$ | $1.58\times 10^{-7}$ | $0.0207$ | $0.0458$ | $3.2\times$ / $1.4\times$ |
| 7000 (Lu 2026 `SMS-Fe`) | $3.27\times 10^{-7}$ | $2.86\times 10^{-6}$ | $0.0351$ | $0.0776$ | $1.9\times$ / $0.85\times$ |
| 8000 | $3.75\times 10^{-6}$ | $2.40\times 10^{-5}$ | $0.0499$ | $0.1105$ | $1.3\times$ / $0.60\times$ |
| 10000 | $1.03\times 10^{-4}$ | $4.29\times 10^{-4}$ | $0.0757$ | $0.1675$ | $0.87\times$ / $0.39\times$ |

**Physical implication (the $T_{\rm eff}$–H$\alpha$ Catch-22):**
- Lowering `SMS-Fe` $T_{\rm eff}$ from $7000\,$K to $4662\text{–}5000\,$K (to match observed LRD continua via NLTE opacity) collapses the Balmer-continuum photon budget by $4\text{–}6\times$, leaving H$\alpha$ underpowered by **$3.3\text{–}10.5\times$** even at 100% Balmer-continuum conversion.
- Keeping `SMS-Fe` at $T_{\rm eff} = 7000\,$K allows Balmer-continuum reprocessing to approach $L_{\rm H\alpha}/L_{\rm BB} \sim 3.5\text{–}7.8\%$, **but** (i) the continuum is $\sim 2200\,$K hotter than Sun+26/de Graaff+26 stacks, (ii) consuming nearly 100% of photons shortward of $3646\,$\AA\ forces extreme Balmer breaks tightly coupled to H$\alpha$ EW (contrary to de Graaff+26 Fig. 8), and (iii) $f_{\rm Ly\beta} = 2.86\times 10^{-6}$ remains **$\sim 450\times$ too weak** to Bowen-pump $\mathrm{O\,I}\,\lambda 8446$ ($L_{\rm OI}/L_{\rm BB} \approx 1.3\times 10^{-3}$).
- For `SMS-Acc`, accretion-shock power $L_{\rm acc}/L_{\rm Edd} = \frac{1}{2}\dot{M} v_{\rm esc}^2 / L_{\rm Edd}$ reaches only $4\times 10^{-4}$ at $\dot{M} = 0.1\,M_\odot\,\mathrm{yr}^{-1}$ ($M_\star = 3\times 10^5\,M_\odot, T_{\rm eff}=5000\,$K) and requires $\dot{M} \gtrsim 100\,M_\odot\,\mathrm{yr}^{-1}$ ($\tau_{\rm acc} \lesssim 10^4\,$yr) to supply $1\%$ of $L_{\rm Edd}$ into H$\alpha$, while metal-free Pop III stars have zero oxygen for $\mathrm{O\,I}\,\lambda 8446$.
- By contrast, a **BH\*** central accretion engine emits $f_{\rm ion} = 0.15\text{–}0.40$ above $13.6\,$eV, naturally powering $L_{\rm H\alpha}/L_{\rm BB} \approx 0.03\text{–}0.12$ and Ly$\beta$ Bowen fluorescence while its optically thick envelope reprocesses the continuum to $T_{\rm eff} \approx 4700\,$K.

### 4.2 Escape Velocity & 3D Monte Carlo Thermal Thomson-Scattering Kinematics
For any Eddington-limited SMS ($L_{\rm BB} = f_{\rm Edd} L_{\rm Edd,T}$), the exact photospheric escape velocity is:
$$v_{\rm esc}(L_{\rm BB}, T_{\rm eff}, f_{\rm Edd}) = \left(\frac{\kappa_T}{c\,f_{\rm Edd}}\right)^{1/2} \left(\frac{L_{\rm BB}\,\sigma_{\rm SB}}{\pi}\right)^{1/4} T_{\rm eff}.$$
At $L_{\rm BB} = 10^{44}\,\mathrm{erg\,s^{-1}}$, $v_{\rm esc} = 1097\,\mathrm{km\,s^{-1}}$ ($T_{\rm eff} = 5000\,$K) and $1536\,\mathrm{km\,s^{-1}}$ ($T_{\rm eff} = 7000\,$K). Across **`Spec62`** ($N = 62$ unique broad-line LRDs; median $\mathrm{FWHM} = 2155\,\mathrm{km\,s^{-1}}$, 16th–84th pct $[1484, 3019]\,\mathrm{km\,s^{-1}}$, range $[951, 6279]\,\mathrm{km\,s^{-1}}$):
- **$91.9\%$ ($57/62$)** have $\mathrm{FWHM} > v_{\rm esc}(5000\,\mathrm{K})$ (**$88.7\%$** exceed $1.5\,v_{\rm esc}(5000\,\mathrm{K})$);
- **$88.7\%$ ($55/62$)** have $\mathrm{FWHM} > v_{\rm esc}(7000\,\mathrm{K})$ (**$46.8\%$** exceed $1.5\,v_{\rm esc}(7000\,\mathrm{K})$);
- **$64.5\%$ ($40/62$)** have $\mathrm{FWHM} > 2000\,\mathrm{km\,s^{-1}}$;
- **$62.9\%$ / $33.9\%$ / $9.7\%$** exceed $L_{\rm GR}(\eta=0)$ / $L_{\rm GR}(\eta_{\max}/2)$ / $L_{\rm GR}(\eta_{\max})$.

Our 3D Monte Carlo Thomson-scattering solver (exact Rayleigh dipole phase function & 3D Maxwellian $v_e$; converged across $N_{\rm ph} = 2\times 10^4 \to 10^5 \to 5\times 10^5$: backlit $\tau_e=2, T_e=10^4\,$K gives $\mathrm{FWHM} = 1787 \to 1850 \to 1859\,\mathrm{km\,s^{-1}}$ and $w_{\rm exp} = 1302 \to 1318 \to 1328\,\mathrm{km\,s^{-1}}$, $\le 0.7\%$ change at $+1$ refinement) confirms Modelevsky, Sari & Quataert (`2612.09829`): at $T_e = 5000\,$K, optically thick reflection saturates at $\mathrm{FWHM} = 1072\,\mathrm{km\,s^{-1}}$ (and photospheric ionization $x_e \sim 10^{-4}\text{–}10^{-2}$ prevents reaching $\tau_e \ge 2$ without an external $T_e \gtrsim 10^4\,$K ionized shell), whereas a BH\*'s inner ionized layer ($T_e = 1\text{–}2\times 10^4\,$K) and virial BLR naturally span $950\text{–}6300\,\mathrm{km\,s^{-1}}$.

---

## 5. Module 3: Self-Consistent 3D Monte Carlo X-Ray Transfer (`xray_transfer.py`)

We simulate exact 3D spherical Compton recoil + edge-resolved photoelectric absorption (primordial H+He + C, N, O, Ne, Fe-L, Mg, Si, S, Ar, Ca, Fe-K edges calibrated to Wilms, Allen & McCray 2000 / Verner+96 within $\le 15\%$ across $1\text{–}10\,$keV and $<8\%$ across $5\text{–}10\,$keV at $Z = Z_\odot$, while keeping primordial H+He exact in the $Z \to 0$ limit) for a $\Gamma = 1.9$ X-ray corona ($0.8\text{–}150\,$keV) inside a BH\* envelope of radial column $N_H \in [10^{22}, 10^{26.5}]\,\mathrm{cm}^{-2}$.

### 5.1 MC Convergence & Sacchi+25 (390 Ms CDFS Stack) Verification
At $\log N_H = 25.0, Z = 0.1\,Z_\odot$ (optically-thin check exact; zero photons hit the 8000-step cap):

| $N_{\rm photons}$ | $T_X(2\text{–}10\,\mathrm{keV})$ | $T_{\rm soft}(z=6;\,2.1\text{–}14\,\mathrm{keV})$ | $T_{\rm hard}(z=6;\,14\text{–}49\,\mathrm{keV})$ | $T_X(2\text{–}10\,\mathrm{keV};\,\log N_H = 25.5)$ |
| :---: | :---: | :---: | :---: | :---: |
| $1\times 10^4$ | $0.03043$ | $0.08412$ | $0.30501$ | $0.0$ |
| $5\times 10^4$ | $0.02511$ | $0.08962$ | $0.32242$ | $2.17\times 10^{-4}$ |
| **$2\times 10^5$ (Fiducial)** | **$0.02540$** | **$0.08860$** | **$0.31510$** | **$2.48\times 10^{-4}$** |
| **$5\times 10^5$ (+1)** | **$0.02526$** | **$0.08798$** | **$0.31725$** | **$2.13\times 10^{-4}$** |

Converged to $\le 0.7\%$ across all $\log N_H = 25.0$ bands between $2\times 10^5$ and $5\times 10^5$ photons.

### 5.2 Coupling Module 1 Envelope Density to Module 3 X-Ray Silence
Testing directly against **Sacchi+25 (`2505.09669`, 55 CDFS LRDs, 390 Ms, mean $z=6$)**: $L_X(2.1\text{–}14\,\mathrm{keV}) < 1.96\times 10^{42}\,\mathrm{erg\,s^{-1}}$ ($\log L_X < 42.29$) and $L_X(14\text{–}49\,\mathrm{keV}) < 5.41\times 10^{42}\,\mathrm{erg\,s^{-1}}$ ($\log L_X < 42.73$):
- At dust-free thermal $L_{\rm BB} = 10^{43.9}\,\mathrm{erg\,s^{-1}}$ (canonical Duras+20 $L_X(2\text{–}10) = 10^{42.83}$), Sacchi+25 requires $0.62\,$dex soft suppression, satisfied at $\log N_H \ge 25.0$ ($Z=0.01\text{–}0.1\,Z_\odot$) or $\ge 24.5$ ($Z=Z_\odot$).
- At dust-corrected $L_{\rm bol} = 5\times 10^{44}\,\mathrm{erg\,s^{-1}}$, Sacchi+25 requires $1.34\,$dex soft and $0.79\,$dex hard suppression (ruling out unobscured super-Eddington models with $\le 0.8\,$dex suppression, matching Sacchi+25), satisfied by a spherical BH\* envelope at $\log N_H \ge 25.3$ ($Z = 0.01\text{–}1.0\,Z_\odot$).
- **Self-consistent envelope column from Module 1 & Sun+26:** A BH\* pseudo-photosphere of radius $R_{\rm phot} = 941\text{–}1989\,$AU ($1.4\text{–}3.0\times 10^{16}\,$cm) and photospheric/Balmer-shell density $n_H = 3\times 10^9\text{–}10^{10}\,\mathrm{cm}^{-3}$ has radial column $N_H \sim n_H R_{\rm phot} = 10^{25.63}\text{–}10^{26.47}\,\mathrm{cm}^{-2}$ ($\tau_T = 33\text{–}232$), giving $>5.0\,$dex soft and hard X-ray attenuation (0 of $10^5$ photons escape) even at $Z = 0.1\,Z_\odot$. Even a thin Balmer-absorbing shell ($\Delta R = 0.1 R_{\rm phot}$, $\log N_H = 25.15$, $\tau_T = 11.0$) produces $1.36\,$dex soft and $0.97\,$dex hard attenuation.
- Across Yue+24's individual broad-H$\alpha$ LRDs, evaluated at dust-free thermal $L_{\rm BB}$, individual Chandra exposures have median deficit $-0.55\,$dex (cannot exclude canonical AGN individually). **Consequently, X-ray non-detections are fully compatible with both Compton-thick BH\*s and pre-collapse SMSs ($\mathrm{MI} = 0.038$ bits).**

---

## 6. Module 4: Cosmological GR-Instability & Soltan Remnant Bounds $f_{\rm SMS}^{\max}(L_{\rm BB}, z)$ (`population_bounds.py`)

### 6.1 Dust-Free Thermal Luminosity Reconstruction Across 775 Photometric LRDs
We reconstruct **dust-free rest-optical thermal blackbody luminosities $L_{\rm BB}$** directly from observed NIRCam F444W photometry using Planck18 cosmology and exact blackbody bolometric corrections ($\lambda_{\rm rest} \approx 0.5\text{–}0.8\,\mu$m lies near the $4500\text{–}7000\,$K peak, so $L_{\rm BB}$ varies by $\le 0.05\,$dex between $T_{\rm col} = 5000\,$K and $7000\,$K):

| Catalog ($N$) | Median $\log L_{\rm BB}$ | 16th–84th pct | $> L_{\rm GR}(\eta=0)$ ($43.67$) | $> L_{\rm GR}(\eta_{\max}/2)$ ($44.24$) | $> L_{\rm GR}(\eta_{\max})$ ($44.65$) | $> L_{\rm GR,diff}$ ($44.95$) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| Kocevski+24 ($N=341$, $T=5000\,$K) | $43.89$ | $[43.47, 44.36]$ | $69.2\%$ | $24.0\%$ | $3.5\%$ | $0.6\%$ |
| Kocevski+24 ($N=341$, $T=7000\,$K) | $43.88$ | $[43.46, 44.31]$ | $67.7\%$ | $19.4\%$ | $3.5\%$ | $0.6\%$ |
| Akins+24 ($N=434$, thermal $5000\,$K) | $43.93$ | $[43.67, 44.41]$ | $80.0\%$ | $23.7\%$ | $6.7\%$ | $1.4\%$ |
| Akins+24 ($N=434$, thermal $7000\,$K) | $43.88$ | $[43.63, 44.37]$ | $77.2\%$ | $22.4\%$ | $6.0\%$ | $1.4\%$ |
| `Spec62` ($N=62$ unique broad-line LRDs) | $43.97$ | $[43.43, 44.54]$ | $62.9\%$ | $33.9\%$ | $9.7\%$ | $1.6\%$ |
| Akins+24 (dust-corrected $L_{\rm bol}$) | $45.94$ | $[45.49, 46.42]$ | $100\%$ | $100\%$ | $100\%$ | $100\%$ |

Four independent surveys agree on the dust-free thermal LRD median $\log L_{\rm BB} \approx 43.8\text{–}44.0$, while Akins+24's dust-corrected AGN $L_{\rm bol}$ is systematically shifted by $+1.993\,$dex.

### 6.2 Cosmological Remnant Density Integration, Convergence & Sensitivity
Integrating $\Phi_{\rm LRD}(L_{\rm BB}, z)$ over $z \in [2, 10]$ with exact Planck18 $|dt/dz|$:

**Quadrature Convergence Table (running +1 step beyond fiducial $N_z=200, N_L=120$):**

| Grid | $N_z$ | $N_L$ | `SMS-Fe` ($\eta_{\max}/2$) $n_{\rm dead}$ ($\mathrm{cMpc}^{-3}$) | `SMS-Fe` $\rho_{\rm BH,dead}$ ($M_\odot\,\mathrm{cMpc}^{-3}$) | `SMS-Acc` $n_{\rm dead}$ ($\mathrm{cMpc}^{-3}$) | `SMS-Acc` $\rho_{\rm BH,dead}$ ($M_\odot\,\mathrm{cMpc}^{-3}$) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| Coarse | 50 | 40 | $0.062154$ | $15261.6$ | $2.25768$ | $1.3747\times 10^6$ |
| Medium | 100 | 80 | $0.062141$ | $15261.9$ | $2.24778$ | $1.3643\times 10^6$ |
| **Fiducial** | **200** | **120** | **$0.062139$** | **$15262.2$** | **$2.24597$** | **$1.3624\times 10^6$** |
| **Refined (+1)** | **400** | **240** | **$0.062138$** | **$15262.1$** | **$2.24488$** | **$1.3613\times 10^6$** |

Converged to $\le 0.08\%$ across all quantities.

**Global Cosmological Upper Bounds & 2D $f_{\rm SMS}^{\max}(L_{\rm BB}, z)$ Map:**
- **`SMS-Fe` ($\tau = 1.2\,$Myr, $f_{\rm ret} = 0.85$):** $n_{\rm dead}(100\%\text{ sub-GR}) = 4.32\times 10^{-2}$ ($\eta=0$) to $7.03\times 10^{-2}\,\mathrm{cMpc}^{-3}$ ($\eta=\eta_{\max}$), matching Lu (2026, eq. 61) within $1.6\times$. Demographics alone bound $f_{\rm SMS\text{-}Fe}^{\max} \le 0.40$ ($n_{\rm SMBH,0} \le 3\times 10^{-2}\,\mathrm{cMpc}^{-3}$) or $\le 0.57\text{–}0.94$ ($10^{-1}$ cap, set by GR ceiling). Bolometric-correction sensitivity ($\pm 0.3\,$dex) spans $[0.35, 0.48]$.
- **`SMS-Acc` (Nandal & Loeb 2025 $t_{\rm det}(L)$):** Produces $n_{\rm dead} = 2.246\,\mathrm{cMpc}^{-3}$ and $\rho_{\rm BH} = 1.36\times 10^6\,M_\odot\,\mathrm{cMpc}^{-3}$ ($22\text{–}75\times$ local SMBH number density, $2.5\times$ total local BH mass density), imposing **$f_{\rm SMS\text{-}Acc}^{\max} \le 0.011$ (fiducial) to $\le 0.036$ (conservative)**.
- **Explicit $(L_{\rm BB}, z)$ upper-bound map** (uniform rigid rotation $\eta \sim U(0, \eta_{\max})$ for `SMS-Fe`; fiducial cap):

| $\log L_{\rm BB}$ | $M_{\rm SMS}$ ($M_\odot$) | $f_{\rm SMS\text{-}Fe}^{\max}$ (unif. rot, $z=3\text{–}9$) | $f_{\rm SMS\text{-}Fe}^{\max}$ ($\eta=\eta_{\max}/2$) | $f_{\rm SMS\text{-}Acc}^{\max}$ ($z=5$) | $f_{\rm SMS\text{-}Acc}^{\max}$ ($z=7$) | $f_{\rm SMS\text{-}Acc}^{\max}$ ($z=9$) |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 43.2 | $1.08\times 10^5$ | $1.000$ | $1.000$ | $0.836$ | $1.000$ | $1.000$ |
| 43.6 | $2.71\times 10^5$ | $1.000$ | $1.000$ | $0.270$ | $0.665$ | $1.000$ |
| 44.0 | $6.80\times 10^5$ | $0.726$ | $1.000$ | $0.055$ | $0.136$ | $0.460$ |
| 44.2 | $1.08\times 10^6$ | $0.540$ | $1.000$ | $0.000$ | $0.000$ | $0.000$ |
| 44.4 | $1.71\times 10^6$ | $0.328$ | $0.000$ | $0.000$ | $0.000$ | $0.000$ |
| 44.6 | $2.71\times 10^6$ | $0.076$ | $0.000$ | $0.000$ | $0.000$ | $0.000$ |
| 45.0 | $6.80\times 10^6$ | $0.000$ | $0.000$ | $0.000$ | $0.000$ | $0.000$ |

---

## 7. Module 5: Joint Multi-Observable Degeneracy Map & Hierarchical Population Mixture Posteriors (`joint_degeneracy.py`)

### 7.1 Self-Calibration & Convergence Table (MC Draws & Mixture Grid)
Both `sample_model_observables()` and `eval_log_density_exact()` share exact 1-to-1 analytical/CDF densities (with proper 9–11 point quadrature marginalization over omitted conditioning variables) and matched pre-GR luminosity base $N(43.95, 0.48)$ for `BH*` and `SMS-Fe`. Built-in calibration verifies $\mathbb{E}[P(\mathrm{SMS}\mid \mathbf{x})] \in [0.498, 0.502]$ and plug-in vs proper log-loss MI agreement within $\le 0.0038$ bits on 22/24 checks (max $0.0080$ bits at $N_{\rm MC}=20{,}000$; $\le 0.0034$ bits at $N_{\rm MC}=80{,}000$). Running +1 refinement step beyond fiducial ($N_{\rm MC} = 20{,}000 \to 80{,}000$; $N_{{\rm grid},f} = 400 \to 1600$):

| $N_{\rm MC}$ | $\mathcal{S}_1$ MI (bits) | $\mathcal{S}_6$ fid MI (bits) | $\mathcal{S}_6$ opt MI (bits) | $\mathcal{S}_6$ opt $\mathbb{E}[p_{\rm SMS}]$ | $N_{{\rm grid},f}$ | `Spec62` fid $f_{95}$ | `Spec62` opt cool $f_{95}$ | `Spec62` opt hot $f_{95}$ |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 4,000 | 0.9456 | 0.9864 | 0.5979 | 0.4999 | 100 | 0.0735 | 0.1322 | 0.3134 |
| **20,000 (Fid)** | **0.9448** | **0.9873** | **0.6018** | **0.5019** | **400 (Fid)** | **0.0731** | **0.1321** | **0.3133** |
| **80,000 (+1)** | **0.9452** | **0.9868** | **0.5966** | **0.4982** | **1600 (+1)** | **0.0731** | **0.1320** | **0.3133** |

All quantities are converged to $\le 0.005$ bits in MI and $\le 10^{-4}$ in $f_{95}$.

### 7.2 Quantitative Observable Degeneracy Map ($\mathcal{S}_1 \ldots \mathcal{S}_7$)
Mutual Information $I(M; \mathcal{S}_k)$ (max $= 1.000$ bit), tie-aware Bayes ROC AUC, and Degenerate/Ambiguous Fraction ($0.10 < P(\mathrm{SMS}\mid \mathbf{x}) < 0.90$ at 50/50 prior), with exact censored likelihoods for X-ray upper limits and exact Module-2 Balmer-continuum photon budgets:

| Observable Subset | `BH*` vs `SMS-Fe` (Fiducial) MI / AUC / Deg. | `BH*` vs `SMS-Fe` (Optimistic\*) MI / AUC / Deg. | `BH*` vs `SMS-Acc` (Pop III) MI / AUC / Deg. | Physical Diagnostic Verdict |
| :--- | :---: | :---: | :---: | :--- |
| $D_B$ only | 0.039 / 0.616 / 0.994 | — | — | **Fully degenerate** |
| X-ray limits only | 0.038 / 0.539 / 0.960 | — | — | **Fully degenerate** (non-det.) |
| $D_B$ + X-ray limits | 0.077 / 0.652 / 0.955 | — | — | **Fully degenerate** |
| $\mathcal{S}_1$: $\{T_{\rm eff}, D_B\}$ | 0.946 / 0.999 / 0.040 | 0.362 / 0.869 / 0.695 | 0.187 / 0.765 / 0.881 | Separates LTE `SMS-Fe`, **degenerate** vs cooled/Hayashi SMS |
| $\mathcal{S}_2$: $\{T_{\rm eff}, D_B, L_X\}$ | 0.946 / 0.999 / 0.042 | 0.387 / 0.883 / 0.665 | 0.219 / 0.783 / 0.845 | X-ray limits add $\le 0.032$ bits |
| $\mathcal{S}_3$: $\{L_{\rm BB}, T_{\rm eff}, D_B\}$ | 0.946 / 0.999 / 0.041 | 0.387 / 0.881 / 0.669 | 0.774 / 0.983 / 0.197 | GR + $t_{\rm det}(L)$ breaks `SMS-Acc` |
| $\mathcal{S}_4$: $\mathcal{S}_3 + \mathrm{FWHM}$ | 0.967 / 1.000 / 0.024 | 0.517 / 0.932 / 0.499 | 0.927 / 0.998 / 0.056 | Escape velocity sharply separates |
| $\mathcal{S}_5$: $\mathcal{S}_3 + L_{\rm H\alpha}/L_{\rm BB}$ | 0.978 / 1.000 / 0.016 | 0.482 / 0.916 / 0.556 | 0.968 / 1.000 / 0.023 | $T_{\rm eff}$–H$\alpha$ Catch-22 breaks degeneracy |
| $\mathcal{S}_6$: Full Opt. Spec. + X-ray | **0.987 / 1.000 / 0.009** | **0.596 / 0.949 / 0.413** | **0.988 / 1.000 / 0.008** | **Strongly separable** |
| $\mathcal{S}_7$: $\mathcal{S}_6 + \mathrm{O\,I}\,\lambda 8446$ | **0.990 / 1.000 / 0.007** | **0.673 / 0.967 / 0.313** | **0.992 / 1.000 / 0.006** | **Decisive separation** |

*\*Optimistic `SMS-Fe` relaxes four constraints simultaneously: NLTE cooling to $T_{\rm eff} = 5700\pm 650\,$K, differential-rotation GR boost ($+0.25\,$dex), super-escape broadening centered at $1.15\,v_{\rm esc}$ ($\sigma=0.18\,$dex), and $+0.30\,$dex extra mechanical H$\alpha$ heating above the 100% Balmer-continuum thermodynamic ceiling.*

### 7.3 Hierarchical Population Mixture Posteriors on Real Catalogs & 100-Seed Parametric Ensemble

| Observed Sample (Direct Catalog vs Parametric Ensemble) | Model / Observables | $f_{\rm SMS}$ Median | $f_{\rm SMS}$ 95% Upper Bound | $\ln\mathrm{BF}(\text{pure BH}^*/\text{pure SMS})$ |
| :--- | :--- | :---: | :---: | :---: |
| **`Spec62` ($N=62$ real unique broad-line LRDs)** | `SMS-Fe` fiducial $7000\,$K ($L_{\rm BB}$ only) | $0.126$ | **$0.379$** | $+90.1$ |
| **`Spec62` ($N=62$ real unique broad-line LRDs)** | `SMS-Fe` fiducial $7000\,$K ($L_{\rm BB} + \mathrm{FWHM}$) | $0.017$ | **$0.073$** | $+187.3$ |
| **`Spec62` ($N=62$ real unique broad-line LRDs)** | `SMS-Fe` fiducial $7000\,$K ($L_{\rm BB} + \mathrm{FWHM} + L_X$) | $0.018$ | **$0.077$** | $+182.2$ |
| **`Spec62` ($N=62$, Case B $\mathrm{H\alpha/H\beta}=2.86$ sens.)** | `SMS-Fe` fiducial $7000\,$K ($L_{\rm BB} + \mathrm{FWHM}$) | $0.017$ | **$0.072$** | $+154.8$ |
| **`Spec62` ($N=62$ real unique broad-line LRDs)** | `SMS-Fe` opt. cooled $5700\,$K ($L_{\rm BB} + \mathrm{FWHM}$) | $0.032$ | **$0.132$** | $+107.8$ |
| **`Spec62` ($N=62$ real unique broad-line LRDs)** | `SMS-Fe` opt. **hot $7000\,$K** ($L_{\rm BB} + \mathrm{FWHM}$ only) | $0.092$ | **$0.313$** | $+84.0$ |
| **`Spec62` (non-circular $L_{\rm H\alpha}/L_{\rm BB}=0.020$)** | `SMS-Fe` fiducial / opt. hot $7000\,$K ($L_{\rm H\alpha} + \mathrm{FWHM}$) | $0.061$ / $0.148$ | **$0.167$ / $0.295$** | $+403.6$ / $+188.3$ |
| **`Spec62` (non-circular $L_{\rm H\alpha}/L_{\rm BB}=0.035$)** | `SMS-Fe` fiducial / opt. hot $7000\,$K ($L_{\rm H\alpha} + \mathrm{FWHM}$) | $0.032$ / $0.174$ | **$0.118$ / $0.366$** | $+215.3$ / $+105.5$ |
| **`Spec62` ($N=62$ real unique broad-line LRDs)** | `SMS-Acc` fiducial / opt. ($L_{\rm BB} + \mathrm{FWHM}$) | $0.013$ / $0.020$ | **$0.054$ / $0.080$** | $+537.7$ / $+506.1$ |
| **Kocevski+24 ($N=341$ real phot. LRDs)** | `SMS-Fe` matched base (shifted base sens.), $L_{\rm BB,5000}$ | $0.333$ ($0.137$) | **$0.511$** ($0.249$) | $+109.3$ ($+207.1$) |
| **Akins+24 ($N=434$ real phot. LRDs)** | `SMS-Fe` matched base (shifted base sens.), $L_{\rm BB,5000}$ | $0.067$ ($0.010$) | **$0.201$** ($0.041$) | $+374.3$ ($+549.5$) |
| **Kocevski+24 / Akins+24 ($L_{\rm BB,5000}$ only)** | `SMS-Acc` ($t_{\rm det}$-weighted) | $0.018$ / $0.002$ | **$0.047$ / $0.008$** | $+1620$ / $+2904$ |
| *`Pop146` 100-seed param. ensemble (de Graaff+26)* | `SMS-Fe` fiducial (with / without $\mathrm{O\,I}$) | $0.005$ / $0.005$ | **$0.020$** $[0.020, 0.021]$ | $+5732$ / $+5485$ |
| *`Pop146` 100-seed param. ensemble (de Graaff+26)* | `SMS-Fe` opt. cooled $5700\,$K (with / without $\mathrm{O\,I}$) | $0.013$ / $0.017$ | **$0.047$** $[0.036,0.064]$ / **$0.059$** $[0.043,0.077]$ | $+1307$ / $+1196$ |
| *`Pop146` 100-seed param. ensemble (de Graaff+26)* | `SMS-Fe` opt. **hot $7000\,$K** (with / without $\mathrm{O\,I}$) | $0.005$ / $0.005$ | **$0.023$** $[0.021,0.027]$ / **$0.023$** $[0.022,0.031]$ | $+2123$ / $+2012$ |
| *`Pop146` 100-seed param. ensemble (de Graaff+26)* | `SMS-Acc` fiducial / opt. (with $\mathrm{O\,I}$) | $0.005$ / $0.006$ | **$0.020$** / **$0.025$** $[0.022,0.030]$ | $+7271$ / $+5391$ |

Notice the crisp physical lesson across the two optimistic `SMS-Fe` rows: on `Spec62` ($L_{\rm BB}+\mathrm{FWHM}$ alone, unmeasured $T_{\rm eff}$), keeping `SMS-Fe` hot ($7000\,$K) maximizes $v_{\rm esc}$ and permits $f_{95} = 0.313$; however, once the observed $T_{\rm eff} \approx 4700\,$K continuum and $L_{\rm H\alpha}/L_{\rm BB}$ are enforced (`Pop146` 100-seed ensemble), that hot $7000\,$K branch collapses to $f_{95} = 0.023$, while cooling to $5700\,$K shrinks $v_{\rm esc}$ and the Balmer-continuum budget, bounding $f_{95} = 0.047\text{–}0.059$ (and $0.132$ on `Spec62` kinematics alone). Adding Chandra X-ray upper limits shifts `Spec62` fiducial $f_{95}$ negligibly ($0.073 \to 0.077$).

### 7.4 Benchmark Individual LRD Scorecards

| Benchmark LRD | $z$ | $D_B$ | $T_{\rm eff}$ (K) | $\log L_{\rm BB}$ | $\mathrm{FWHM}$ ($\mathrm{km\,s^{-1}}$) | $v_{\rm esc}^{\rm SMS}(T_{\rm eff}/7000)$ | $L_{\rm H\alpha}/L_{\rm BB}$ vs BalC Max($T_{\rm eff}$) | SMS Verdict |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| **MoM-BH\*-1** (`2503.16596`) | 7.757 | $7.7^{+2.3}_{-1.4}$ | 4800 | 44.3 | 3036 (H$\beta$) | 1252 / 1826 | $0.066$ vs $0.0163$ | **Ruled out as SMS** (fails $\eta_{\max}/2$ GR, $v_{\rm esc}$, BalC budget, and 56-d $30\%$ variability) |
| **The Cliff** (`2503.16600`) | 3.548 | $6.9^{+2.8}_{-1.5}$ | 5000 | 44.3 | 1533 (H$\alpha$) | 1304 / 1826 | $0.0374$ vs $0.0202$ | **Strongly disfavored as SMS** (passes kinematics & $\eta_{\max}$ GR, but fails $\eta_{\max}/2$ GR & BalC budget at $5000\,$K; $\mathrm{O\,I}$ non-det.) |
| **A2744-QSO1** (`2508.21748`, `2611.37914`) | 7.040 | 3.5 | 5000 | 43.9 | 2436 (H$\alpha$ wide) | 1036 / 1451 | $0.066$ vs $0.0202$ | **Ruled out as SMS** (direct dynamical $M_{\rm BH} = 10^{7.7\pm 0.3}\,M_\odot$, fails $v_{\rm esc}$ & BalC budget) |

---

## 8. Scope, Caveats, Weakest Step, and Closest Prior Result

- **Closest prior result & novelty:** Lu (2026, `arXiv:2609.22507`) computed 1D metal-enriched inflated SMS models ($T_{\rm eff} \sim 7000\,$K, GR ceilings, Myr remnant density) without frequency-dependent radiative transfer, Balmer-line energetics/kinematics, or head-to-head BH\* population mixture inference; de Graaff+26 (`2511.21820`) and Sun+26 (`2609.09274`) characterized 146/117 LRD continua and line relations (with Sun+26 inferring $L_{\rm bol}/L_{\rm Edd}\sim 5\text{–}50$ from $\log g$) while leaving SMSs open; Sacchi+25 (`2505.09669`) and Yue+24 (`2404.13290`) analyzed X-ray limits against AGN models alone. **What is new here:** the first coupled five-pillar (Feautrier RT + Balmer photon/kinematic/Thomson MC + spherical X-ray MC + cosmological Soltan/GR + calibrated hierarchical mixture & MI/AUC degeneracy map) head-to-head test of BH\* vs both `SMS-Fe` and `SMS-Acc` on the same compiled multi-survey JWST + Chandra LRD population ($N = 775$ photometric + $62$ deduplicated spectroscopic + $117$-LRD stacks + 390 Ms CDFS stack + 3 benchmarks).
- **Exact scope:** Applies to JWST-selected compact V-shaped broad-line LRDs at $2 < z < 10$ under dust-free thermal rest-optical continuum interpretation, comparing spherical/1D hydrostatic BH\* envelopes against pre-collapse H-burning (`SMS-Fe`) and rapidly accreting (`SMS-Acc`) SMSs. Does not exclude *post-collapse* heavy-seed BHs that formed *from* earlier SMSs (which naturally explain enhanced N/O ratios in `2612.08195` while subsequently shining as BH\*s).
- **Weakest step:** Two physical uncertainties could widen the residual `SMS-Fe` minority window: (i) non-radiative mechanical/magnetic/pulsational heating in a 3D radiation-hydrodynamic SMS envelope depositing $\gtrsim 5\text{–}10\%$ of $L_{\rm Edd}$ optically thin into broad Balmer + Ly$\beta$-pumped $\mathrm{O\,I}\,\lambda 8446$ emission at $T_{\rm eff} \approx 4700\,$K without unbinding the star, or (ii) differential core rotation raising $M_{\rm GR}$ above rigid mass-shedding while a separate external $T_e \gtrsim 10^4\,$K ionized shell produces $\mathrm{FWHM} > 2000\,\mathrm{km\,s^{-1}}$ Thomson scattering. Additionally, de Graaff+26's individual 146-object PRISM table is Zenodo-gated (HTTP 403), so our full 7-observable `Pop146` test uses a 100-seed parametric moment-matched ensemble rather than individual PRISM spectra (while our `Spec62`, `Kocevski+24`, `Akins+24`, `Sun+26`, `Yue+24`, `Sacchi+25`, and 3 benchmark tests use direct published data).

---

## 9. Reproducibility

Run the entire 5-module calculation from the repository root with strict 1-thread execution (~2.3 minutes total wall time, <400 MB RAM):

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 \
  python3 submission/PC-008163/run_all.py
```

All structured outputs and convergence tables are regenerated deterministically inside `submission/PC-008163/outputs/`:
- `rt_atmosphere_results.json`
- `balmer_kinematics_results.json`, `spec_lrd_kinematics.csv`
- `xray_transfer_results.json`
- `population_bounds_results.json`, `kocevski24_with_LBB.csv`, `akins24_with_LBB.csv`
- `joint_degeneracy_results.json`

## 10. References (All Opened & Verified Directly)
1. de Graaff et al. (2026), MNRAS `10.1093/mnras/stag1567` (`arXiv:2511.21820`) — 146 LRDs, HR locus, $L_{\rm H\alpha}$–$L_{\rm BB}$, $\mathrm{O\,I}\,\lambda 8446$.
2. Sun, Naidu et al. (2026), `arXiv:2609.09274` — 117 host-subtracted LRD BH\* stacks ($T_{\rm eff}, \log g, R_{\rm phot}, L_{\rm bol}, L_{\rm bol}/L_{\rm Edd}\sim 5\text{–}50$).
3. Lu (2026), `arXiv:2609.22507` — 1D metal-enriched inflated SMS models, GR instability eqs. (51)–(57), remnant demographics.
4. Nandal & Loeb (2025), `arXiv:2507.12618` — Rapidly accreting $10^6\,M_\odot$ Pop III SMS models and luminosity-selected $t_{\rm det}$.
5. Nandal, Whalen & Latif (2026), `arXiv:2612.08195` — N/O enhancement in 4 LRDs from SMS ($>500\,M_\odot$) chemical yields.
6. Prole et al. (2026), `arXiv:2606.27427` — SEEDZ cosmological simulations of high-inflow heavy-seed/SMS formation sites.
7. Naidu et al. (2026), Nature `10.1038/s41586-026-10846-4` (`arXiv:2503.16596`) — MoM-BH\*-1 ($z=7.757$).
8. de Graaff et al. (2025/2026), `arXiv:2503.16600` — The Cliff ($z=3.548$).
9. Juodžbalis et al. (2026), Nature `10.1038/s41586-026-10579-4` (`arXiv:2508.21748`) & Zou et al. (2026), `arXiv:2611.37914` — A2744-QSO1 dynamical $M_{\rm BH}$ and virial+scattering broad Balmer profiles.
10. Inayoshi & Ho (2026), Nat. Astron. `10.1038/s41550-026-02934-2` (`arXiv:2512.03130`) — Multiwavelength review of LRD physics.
11. Kocevski et al. (2024), `arXiv:2404.03576` — 341 LRDs (`dalekocevski/Kocevski24`).
12. Akins et al. (2024), `arXiv:2406.10341` — 434 COSMOS-Web LRDs & bolometric LF (`hollisakins/akins24_cw`).
13. Yue et al. (2024), `arXiv:2404.13290` — 19 individual + 34 stacked Chandra X-ray LRD limits (`cosmicdawn-mit/xray_lrd`).
14. Sacchi et al. (2025), `arXiv:2505.09669` — 390 Ms Chandra CDFS stack of 55 LRDs.
15. Taylor et al. (2024), `arXiv:2409.06772` & Taylor et al. (2026), `arXiv:2610.37564` — Broad-line LRD samples at $3.5<z<6$ and $7<z<9.5$.
16. Lyon et al. (2026), `arXiv:2611.26710` — Cosmic Noon ($2<z<3$) spectroscopic LRDs & Chandra limits.
17. Modelevsky, Sari & Quataert (2026), `arXiv:2612.09829` — Electron-scattering line-broadening geometries in LRDs.
18. Hassan, Perna & Begelman (2026), `arXiv:2611.03819`; Begelman & Dexter (2025), `arXiv:2507.09085`; Gentile et al. (2026), `arXiv:2606.06575` — Quasi-star evolutionary & NLTE/Cloudy models.
19. Inayoshi & Maiolino (2025), `arXiv:2409.07805` — Non-stellar dense-gas Balmer break physics.
20. Madau, Maiolino & Ji (2026), `arXiv:2611.22316`; Wang & Inayoshi (2026), `arXiv:2610.20709`; Whalen, Latif & Topalakis (2026), `arXiv:2609.12049`; Cappelluti et al. (2026), `arXiv:2612.02625`.
