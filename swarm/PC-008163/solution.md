# PC-008163: What Powers the Rest-Optical Light of JWST Little Red Dots?
## A Coupled Radiative-Transfer, Kinematic, X-Ray, and Cosmological Population Test of Gas-Enshrouded Black Holes (BH*) versus Pre-Collapse Supermassive Stars (SMSs)

---

## 1. Executive Summary & Exact Scoped Claim

**Verdict:** `partial result` (resolving the `still_open` population-level and diagnostic-degeneracy questions within stated 1D/spherical physical models, explicit structural/empirical priors, and currently public JWST+Chandra catalogs).

**Question addressed (`still_open`):** *"Can both routes [dense-gas-enshrouded accreting black holes (BH*) vs pre-collapse supermassive stars (SMSs)] contribute to the population, and can the observed ranges of continuum shapes, Balmer features and X-ray limits distinguish their contributions?"*

**Main Quantitative Results (conditional on the adopted dust-free thermal continuum interpretation, 1D/spherical physics modules, and the explicit structural/empirical priors listed in §7.1):**
1. **Can both routes contribute to the observed LRD population? Yes, but asymmetrically—pure radiative pre-collapse SMS populations are decisively ruled out across every tested radiative model ($\ln\mathrm{BF} = +29$ to $+497$ on real spectroscopic broad-line LRDs: $+70$ to $+497$ under empirical $L_{\rm BB}$, $+29$ to $+89$ under strictly non-circular radiative Case-B $(L_{\rm H\alpha}, \mathrm{FWHM})$ inference, and $+6.4$ to $+18.4$ at the 100%-photon thermodynamic ceiling), while the allowed minority fraction depends sharply on which SMS branch and which observables are available:**
   - **Rapidly accreting metal-free Pop III SMSs (`SMS-Acc`; Hosokawa+13; Nandal & Loeb 2025, `arXiv:2507.12618`)** are capped at **$f_{\rm SMS\text{-}Acc}^{\max} \le 0.011$** globally (fiducial local SMBH density cap $n_{\rm SMBH,0} \le 3\times 10^{-2}\,\mathrm{cMpc}^{-3}$; $\le 0.036$ at $10^{-1}\,\mathrm{cMpc}^{-3}$) by Soltan-type remnant overproduction ($n_{\rm dead} = 2.246\,\mathrm{cMpc}^{-3}$, $\rho_{\rm BH} = 1.36\times 10^6\,M_\odot\,\mathrm{cMpc}^{-3}$ if 100% of sub-GR LRDs were `SMS-Acc`), dropping to $f_{\rm SMS\text{-}Acc}^{\max} = 0$ above $L_{\rm BB} = 1.48\times 10^{44}\,\mathrm{erg\,s^{-1}}$. Across our compiled, strictly deduplicated sample of $N = 62$ unique broad-line LRDs (`Spec62`), hierarchical mixture inference gives 95% upper bounds of **$f_{\rm SMS\text{-}Acc} \le 0.061\text{–}0.078$** under dynamical broadening ($\alpha_v = 0.8\text{–}1.0$) with self-consistent Module 1+2 photospheric scattering, widening to **$\le 0.189$** if an external $\tau_e = 2$ electron-scattering shell operates (bounded by the width-independent $L_{\rm BB}$-only limit of $0.198$; $\ln\mathrm{BF} = +444$ to $+497$).
   - **Thermally relaxed, metal-enriched Fe-inflated H-burning SMSs (`SMS-Fe`; Lu 2026, `arXiv:2609.22507`)** avoid cosmological remnant overproduction below the GR-instability ceiling ($n_{\rm dead} = 6.21\times 10^{-2}\,\mathrm{cMpc}^{-3}$, $\rho_{\rm BH} = 1.53\times 10^4\,M_\odot\,\mathrm{cMpc}^{-3}$ at $\eta = \eta_{\max}/2$, $\tau_{\rm SMS} = 1.2\,$Myr $\implies$ demographic cap $f_{\rm SMS\text{-}Fe}^{\max} \le 0.40$ at $n_{\rm SMBH,0} \le 3\times 10^{-2}\,\mathrm{cMpc}^{-3}$, or $\le 0.57\text{–}0.94$ at $10^{-1}\,\mathrm{cMpc}^{-3}$). Confronted directly with the $N = 62$ real spectroscopic broad-line LRDs (`Spec62`: Yue+24 $N=17$, Taylor+24 LRDs $N=21$, Taylor+26 $z>7$ LRDs $N=20$, Lyon+26 $N=4$) using **dust-free $L_{\rm BB} + \mathrm{FWHM}$ only** (without object-by-object $T_{\rm BB}$, $L_{\rm H\alpha}/L_{\rm BB}$, or $\mathrm{O\,I}\,\lambda 8446$), the 95% upper limit on `SMS-Fe` is strongly model-dependent and spans a **range** (matched width scatter $\sigma_f = 0.22$; §7.3):
     - **Hydrostatic photospheric scattering ($\tau_{e,\rm phot}(T_{\rm eff}) = 0.03\text{–}0.20$ from Module 1, exact FFT-convolved in Module 2; rigid GR, $7000\,$K, empirical $L_{\rm BB}$):** **$f_{95} = 0.101\text{–}0.363$** across physically plausible dynamical line-width scales $\alpha_v = \mathrm{FWHM}/v_{\rm esc} \in [0.8, 1.5]$ (**$0.169$** at the midpoint $\alpha_v = 1.0$, $\ln\mathrm{BF} = +107.2$; pure no-scattering gives $0.090\text{–}0.353$ at matched $\sigma_f = 0.22$, or $0.073, 0.143, 0.357, 0.583$ at $\alpha_v = 0.8, 1.0, 1.2, 1.5$ with narrower SMS dispersion $\sigma_f = 0.15$).
     - **External ionized electron-scattering envelope ($\tau_e = 1\text{–}3$ backlit or optically thick reflection from Module 2, testing Lu 2026's scattering hypothesis; $\alpha_v = 1.0$, matched $\sigma_f = 0.22$):** **$f_{95} = 0.315\text{–}0.398$** (rigid GR, $7000\,$K; $\ln\mathrm{BF} = +90.8$ to $+93.6$), widening to **$0.464\text{–}0.502$** with a $+0.25\,$dex differential-rotation GR boost ($\ln\mathrm{BF} = +70.0$ to $+73.0$), saturating at the width-independent luminosity-only GR bounds ($0.379$ rigid / $0.485$ diff-rot). First-principles spherical wind modeling (§4.3) shows that while a $\tau_e = 1\text{–}2$ wind is energetically viable at $7000\,$K (confirming Lu 2026) and optically thin to true optical absorption ($\tau_{\rm eff,5500} \le 0.025$, leaving $T_{\rm BB}$ uncooled), wind mass-loss evaporation shortens lifetime to $\tau_{\rm evap} = 0.460\,$Myr at $10^6\,M_\odot$ ($0.340\,$Myr at $3\times 10^5\,M_\odot$), tightening the fiducial Soltan remnant cap from $0.40 \to 0.153$ ($0.113$ at $3\times 10^5\,M_\odot$), whereas at cool $4662\text{–}5000\,$K temperatures low ionization collapses $\tau_{\rm evap} = 0.039\text{–}0.138\,$Myr (fiducial Soltan cap $f^{\max} \le 0.013\text{–}0.046$).
     - **Non-circular SMS Balmer-continuum luminosity inference & free-`BH*` profile checks** (avoiding applying the empirical LRD $L_{\rm H\alpha}\text{–}L_{\rm BB}$ relation to stars and removing fixed `BH*` population parameters; matched $\sigma_f = 0.22$): fixed-ratio Jacobian-matched calibrations ($L_{\rm H\alpha}/L_{\rm BB} = 0.035$ [$7000\,$K Case B] or $0.020$ [$5000\,$K 100%-max]) give **$f_{95} = 0.157\text{–}0.322$** (rigid GR) and **$0.282\text{–}0.339$** (diff-rot GR + $\tau_e = 2$, $\ln\mathrm{BF} = +110$ to $+391$), and strictly non-circular observable-space $(L_{\rm H\alpha}, \mathrm{FWHM})$ likelihoods marginalized over latent $(L_{\rm BB}, T_{\rm eff})$ yield **$f_{95} = 0.151\text{–}0.296$** (rigid GR) to **$0.336$** (diff-rot GR + $\tau_e = 2$; $\ln\mathrm{BF} = +28.9$ to $+89.2$) under radiative Case-B H$\alpha$ production (and $0.055\text{–}0.088$ for `SMS-Acc`, $\ln\mathrm{BF} = +161$ to $+287$). Optimizing all four `BH*` population parameters freely via profile likelihood (§7.3 Table D) yields **$0.110\text{–}0.350$** (empirical $L_{\rm BB}+\mathrm{FWHM}$, $\ln\mathrm{BF}=+83.2$ to $+139.8$) and **$0.178\text{–}0.380$** (strictly non-circular radiative Case-B $(L_{\rm H\alpha}, \mathrm{FWHM})$, $\ln\mathrm{BF}=+35.8$ to $+96.0$; Jeffreys $\mathrm{Beta}(0.5,0.5)$ prior gives $0.063\text{–}0.394$), confirming these bounds are not artifacts of fixed `BH*` Gaussian parameters or a flat prior. Under the absolute 100%-photon thermodynamic ceiling + $\tau_e = 2$, marginalized $(L_{\rm H\alpha}, \mathrm{FWHM})$ widens to $0.410\text{–}0.640$ ($0.531$ free-`BH*`, $\ln\mathrm{BF} = +6.4$ to $+18.4$), and only loses discriminating power ($f_{95} = 0.932$, $\ln\mathrm{BF} = -0.2$) if non-radiative mechanical heating ($+0.30\,$dex above the 100% Balmer-continuum ceiling), external $\tau_e = 2$ scattering, and differential rotation are invoked simultaneously.
     - Adding real per-object Chandra upper limits for the 21 Chandra-observed sources in `Spec62` leaves every bound unchanged ($\Delta f_{95} \le 0.0001$).
     - *Note on synthetic ensembles:* We do **not** report synthetic $N=146$ mock-ensemble numbers as observational limits on the real star fraction; a clearly separated injection-recovery check (§7.5) is included solely as a self-consistency test of the mixture estimator (confirming the analytical zero-SMS flat-prior floor $1 - 0.05^{1/147} = 0.0202$ and unbiased recovery at $f_{\rm true} = 0.10, 0.25$).

2. **Which observables leave BH\* vs SMS degenerate, and which cleanly break the degeneracy?**
   All 7 likelihoods in Module 5 (`joint_degeneracy.py`) are derived directly from Modules 1–4 (conditional on the structural/empirical priors explicitly tabulated in §7.1):
   - **Degenerate observables (cannot distinguish BH\* from `SMS-Fe` alone):**
     - *Chandra X-ray upper limits alone (derived directly from Module 3 spherical MC transfer):* For strictly 1D spherical dense BH\* envelopes ($f_{\rm cov}=1.0$, $\log_{10}(f_{\rm shell} n_H) \in [9.0, 10.2]$ coupled to $R_{\rm phot}(L_{\rm BB}, T_{\rm eff})$), Module 3 predicts only $p_{\rm det}^{\rm BH*} = 0.52\%$ detectable above $\Delta\log L_X = -1.2$ (vs $0.10\%$ host-galaxy XRB contamination for SMS), yielding **$\mathrm{MI} = 0.002$ bits ($\mathrm{AUC} = 0.502$, $99.8\%$ ambiguous)**. Allowing thinner spherical shells down to $\log_{10}(f_{\rm shell} n_H) = 8.3$ gives $p_{\rm det}^{\rm BH*} = 13.7\%$ ($\mathrm{MI} = 0.069$ bits, $93.1\%$ ambiguous), while adding an external non-spherical uncovered polar sightline fraction $1 - f_{\rm cov} = 5\text{–}8\%$ yields $\mathrm{MI} = 0.027\text{–}0.042$ bits ($95.6\text{–}97.0\%$ ambiguous)—demonstrating explicitly that any $\sim 0.03\text{–}0.04$ bit X-ray separation comes from an assumed uncovered geometric fraction rather than spherical Compton transfer. Only individual **X-ray detections** immediately exclude pure SMSs.
     - *Balmer break strength alone ($D_B$, derived directly from Module 1 Feautrier RT):* $\mathrm{MI} = 0.144$ bits ($\mathrm{AUC} = 0.727$, **$93.7\%$ ambiguous**) against $7000\,$K `SMS-Fe` and $\mathrm{MI} = 0.070$ bits (**$100\%$ ambiguous**) against cooled $5700\,$K `SMS-Fe` ($D_B + \text{spherical X-ray}$: $0.148$ bits, $93.1\%$ ambiguous).
     - *Photometric dust-free luminosity $L_{\rm BB}$ alone:* $\mathrm{MI} = 0.058$ bits ($96.7\%$ ambiguous); on real photometric catalogs with matched pre-GR base, bounds `SMS-Fe` only weakly ($f_{95} \le 0.511$ in Kocevski+24 $N=341$ and $\le 0.201$ in Akins+24 $N=434$ at $T=5000\,$K).
     - *Broad Balmer $\mathrm{FWHM}$ alone if external $\tau_e = 2$ electron scattering operates:* $\mathrm{MI} = 0.002$ bits ($100\%$ ambiguous; vs $0.082$ bits, $98.8\%$ ambiguous under photospheric scattering alone at $\alpha_v = 1.0$).
   - **Degeneracy-breaking observables:**
     1. **The $T_{\rm eff}$–$L_{\rm H\alpha}/L_{\rm BB}$–$\mathrm{O\,I}\,\lambda 8446$ Catch-22 (central quantitative bottleneck):** Exact Bose–Einstein quadrature (Module 2) shows that a cool passive stellar photosphere at $T_{\rm eff} = 4662\text{–}5000\,$K (Sun+26/de Graaff+26 typical LRD) has $f_{\rm LyC} = 10^{-11}\text{–}10^{-10}$ and—even converting 100% of *all* Balmer-continuum photons ($h\nu > 3.40\,$eV) into H$\alpha$—cannot exceed $L_{\rm H\alpha}/L_{\rm bol} = 0.63\text{–}0.91\%$ (Case B) or $1.39\text{–}2.02\%$ (100%-photon thermodynamic ceiling), **$3.3\text{–}10.5\times$ below** the observed $L_{\rm H\alpha}/L_{\rm BB} = 6.6\%$ ($3.9\text{–}11.2\%$, de Graaff+26 eq. 4). Raising $T_{\rm eff}$ to $7000\,$K (`SMS-Fe`) lifts the Balmer-continuum ceiling to $3.51\%$ (Case B) / $7.76\%$ (100% max), **but** (i) Module 1 Feautrier RT predicts an optical $0.4\text{–}1.0\,\mu\mathrm{m}$ blackbody color temperature $T_{\rm BB}^{\rm RT} = 9008\text{–}9776\,$K (vs $3100\text{–}5900\,$K for `BH*` at $T_{\rm eff} = 3500\text{–}5000\,$K; $T_{\rm BB}$ alone gives $\mathrm{MI} = 0.981$ bits fiducially, or $0.509$ bits even if cooled to $5700\,$K), and (ii) the exact Ly$\beta$ Bowen-fluorescence photon ceiling $(L_{\rm OI}/L_{\rm bol})_{\rm Bowen}^{\max} = 3.30\times 10^{-7}$ at $7000\,$K ($4.67\times 10^{-11}$ at $4662\,$K) is **$3940\times$ below** ($2.8\times 10^7\times$ below at $4662\,$K) the observed $L_{\rm OI}/L_{\rm BB} \sim 1.3\times 10^{-3}$ detected in 60% of LRDs ($\mathrm{O\,I}\,\lambda 8446$ alone: $\mathrm{MI} = 0.378$ bits fiducial, $0.213$ bits with an optimistic 10% mechanical-excitation allowance).
     2. **Full 7-observable JWST optical spectroscopy + X-ray + $\mathrm{O\,I}\,\lambda 8446$ ($\mathcal{S}_7$):** Conditional on the Module 1–4 forward models and stated priors, full spectroscopy + X-ray ($\mathcal{S}_6$) achieves **$\mathrm{MI} = 0.995$ bits ($\mathrm{AUC} = 1.000$)** fiducially and **$\mathrm{MI} = 0.612$ bits ($\mathrm{AUC} = 0.954$)** under maximally optimistic `SMS-Fe` relaxations (including NLTE cooling to $5700\,$K, $+0.25\,$dex diff-rot GR, Module 2 external $\tau_e = 2$ electron scattering, and $+0.30\,$dex extra mechanical H$\alpha$ heating); adding $\mathrm{O\,I}\,\lambda 8446$ ($\mathcal{S}_7$) gives **$\mathrm{MI} = 0.997$ bits ($\mathrm{AUC} = 1.000$)** fiducially and **$\mathrm{MI} = 0.682$ bits ($\mathrm{AUC} = 0.970$)** optimistically.
     3. **Kudritzki Flux-Weighted Surface Gravity Consistency Check:** Extending Sun+26's (`2609.09274` §3.1–3.2) $\log g \to L_{\rm bol}/L_{\rm Edd} \sim 5\text{–}50$ inference to a mass- and luminosity-independent hydrostatic SMS floor $g_{\rm Edd}(T_{\rm eff}) = \kappa_T \sigma_{\rm SB} T_{\rm eff}^4 / c$, all four Sun+26 117-LRD stacks ($\log g_{\rm obs} = -1.9$ to $-2.5$ at $T_{\rm eff} = 4233\text{–}4757\,$K) lie **1.4–2.0 dex below** $\log g_{\rm Edd} = -0.69$ to $-0.48$ ($f_{\rm Edd} = 25\text{–}104$, $8.4\sigma$ Median / $20.2\sigma$ Luminous if hydrostatic, subject to Sun+26's outflow dynamical-support caveat $g_{\rm dyn} \neq 0$).

---

## 2. Compiled Public Observational Datasets

All datasets reside in `data/` and were extracted directly from primary public repositories and 2024–2026 arXiv papers:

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

Cross-matching all coordinates across `Yue+24`, `Taylor+24_LRD`, `Taylor+26`, and `Lyon+26` confirms **zero** remaining duplicates (`sep < 2"`) in `Spec62` ($17 + 21 + 20 + 4 = 62$ unique broad-line LRDs, of which 21 have individual Chandra X-ray upper limits).

---

## 3. Module 1: First-Principles Photospheric & Reprocessing Radiative Transfer (`rt_atmosphere.py`)

### 3.1 Physical Equations & Solver
We solve 1D plane-parallel hydrostatic atmospheres ($dP_{\rm gas}/d\tau_R = g_{\rm eff}/\kappa_R$, with radiative-pressure correction $g_{\rm eff} = \max(g - \kappa_R \sigma_{\rm SB} T_{\rm eff}^4/c,\, 0.02\,g)$; the $0.02\,g$ numerical hydrostatic floor suppresses super-Eddington density inversions in deep layers) on an exact Hopf–Eddington temperature profile $T^4(\tau_R) = \frac{3}{4} T_{\rm eff}^4[\tau_R + q(\tau_R)]$. At every depth point, exact charge-neutral Saha–Boltzmann ionization equilibrium is solved for H, He, H$^-$, and low-IP metal electron donors ($Z/Z_\odot$), including an explicit NLTE H($n=2$) departure coefficient $b_2 \ge 1$ for Ly$\alpha$ resonance trapping. Monochromatic continuum opacity combines H$^-$ bound-free and free-free (John 1988), H I bound-free ($n=1\ldots 5$ with Menzel–Pekeris Gaunt factors), H I free-free, and coherent Thomson scattering ($\kappa_{\rm es} = n_e \sigma_T/\rho$). At each wavelength, the exact scattering transfer equation
$$\mu^2 \frac{\partial^2 u_\nu}{\partial \tau_\nu^2} = u_\nu - S_\nu, \qquad S_\nu = (1-\omega_\nu) B_\nu(T) + \omega_\nu J_\nu$$
is solved via Accelerated Lambda Iteration (ALI) with an exact second-order Feautrier tridiagonal solver (Thomas algorithm, `@njit`) and $N_\mu$-point Gauss–Legendre angular quadrature on $\mu \in [0,1]$, converged to relative residual $<10^{-9}$. At the photosphere ($\tau_R = 2/3$), we integrate the exact electron-scattering optical depth $\tau_{e,\rm phot} = \int_0^{2/3} (\kappa_{\rm es}/\kappa_R)\,d\tau_R$ and H$\alpha$-continuum scattering albedo $\omega_{6563}$. *Continuum-only modeling note:* the plane-parallel stellar atmosphere solver tracks bound-free continuum edges without high-order Balmer-line Stark confluence (hence we evaluate both exact continuum $D_B(4050/3550)$ and PRISM $R=50$ LSF-convolved $D_B^{\rm PRISM}(4050/3670)$), whereas Inglis–Teller Balmer-line confluence ($n_{\max}$ from $n_e$) is included explicitly in our parallel BH\* external dense-gas reprocessing slab ($N_H \in [10^{24}, 10^{26}]\,\mathrm{cm}^{-2}$, $n_H \in [10^9, 10^{11}]\,\mathrm{cm}^{-3}$, $T_{\rm gas} \in [6500, 10000]\,$K).

### 3.2 Benchmark & Convergence Table (Module 1)
Limiting-case checks: grey Hopf pure-absorption passes to $2\times 10^{-6}$, Chandrasekhar isotropic scattering ($\omega=0.5$) passes to $1.6\times 10^{-4}$, and a standard A0 V LTE atmosphere ($T_{\rm eff} = 9500\,$K, $\log g = 4.0$, $Z = Z_\odot$) yields $D_B(4050/3550) = 3.321$, $D_B(\text{edge}) = 3.498$, and $F_{\rm bol}/(\sigma_{\rm SB} T_{\rm eff}^4) = 0.975$. Grid convergence (running one step beyond fiducial $N_\tau = 240, N_\mu = 8, N_\lambda = 220$):

| Grid | $N_\tau$ | $N_\mu$ | $N_\lambda$ | SMS-7000 LTE $D_B(4050/3550)$ | SMS-7000 PRISM $D_B(4050/3670)$ | SMS-7000 $T_{\rm BB}$ (K) | $F_{\rm bol}/\sigma T_{\rm eff}^4$ | NLTE-5000 ($b_2=100$) $D_B(4050/3550)$ | NLTE-5000 $T_{\rm BB}$ (K) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| Coarse | 60 | 4 | 100 | 5.31083 | 1.29158 | 9064.0 | 0.99172 | 12.4734 | 5728.9 |
| Medium | 120 | 6 | 150 | 5.34864 | 1.29137 | 8989.2 | 0.99158 | 12.5028 | 5693.5 |
| **Fiducial** | **240** | **8** | **220** | **5.36389** | **1.29122** | **8919.5** | **0.99074** | **12.5136** | **5649.4** |
| **Refined (+1)** | **480** | **16** | **360** | **5.36808** | **1.29120** | **8898.1** | **0.99082** | **12.5184** | **5642.5** |

Changes between Fiducial and Refined (+1) are $\le 0.08\%$ in $D_B$, $\le 0.24\%$ in $T_{\rm BB}$, and $\le 0.01\%$ in $F_{\rm bol}$.

### 3.3 Key Results & Coupled Forward RT Tables (`coupled_rt_lut`)
1. **Balmer-break degeneracy:** Across our 153-model atmosphere grid, `BH*` photospheres produce $D_B(4050/3550) \in [0.95, 5.82]$ (LTE) and $[1.62, 20.34]$ (NLTE $b_2 \ge 100$), while external dense-gas reprocessing slabs reach $[1.69, 36.06]$. Simultaneously, `SMS-Fe` produces $[0.90, 5.96]$ (LTE) and $[2.08, 13.05]$ (NLTE), and `SMS-Acc` produces $[0.72, 5.87]$ (LTE) and $[0.64, 13.67]$ (NLTE). Thus **Balmer break strength alone does not separate BH\* from SMS**.
2. **Coupled RT forward lookup tables at exact physical gravities (`coupled_rt_lut`, feeding Module 5 directly):** To derive Module 5's temperature, Balmer-break, and photospheric scattering likelihoods directly from Feautrier RT, we evaluate regular $(T_{\rm eff}, \log_{10} b_2 \in \{0, 1, 2\})$ grids at the exact physical gravity of each class (`BH*`: $\log g = -2.0$, $Z = 0.1\,Z_\odot$, $T_{\rm eff} = 3000\text{–}5400\,$K; `SMS-Fe`: exact Eddington gravity $\log g_{\rm Edd}(T_{\rm eff}) = \log_{10}(\kappa_T \sigma_{\rm SB} T_{\rm eff}^4/c)$, $Z = 0.7\,Z_\odot$, $T_{\rm eff} = 4500\text{–}8500\,$K; `SMS-Acc`: exact $\log g_{\rm Edd}(T_{\rm eff})$, $Z = 0$, $T_{\rm eff} = 4500\text{–}10000\,$K):
   - **Optical color temperature separation:** Because low-gravity $T_{\rm eff} = 6000\text{–}8000\,$K atmospheres have an opacity minimum between the Balmer ($3646\,$\AA) and Paschen ($8204\,$\AA) edges, optical continuum photons emerge from deeper, hotter layers: at $\log g_{\rm Edd}(7000\,\mathrm{K}) = +0.189$, `SMS-Fe` yields $T_{\rm BB}(0.4\text{–}1.0\,\mu\mathrm{m}) = 9008\text{–}9776\,$K ($b_2 = 1\text{–}100$), and even NLTE-cooled to $T_{\rm eff} = 5700\,$K ($\log g_{\rm Edd} = -0.168$) yields $T_{\rm BB} = 6670\text{–}6892\,$K—hotter than `BH*` photospheres ($T_{\rm BB} = 2501\text{–}5870\,$K across $T_{\rm eff} = 3000\text{–}5000\,$K, $5230\text{–}5310\,$K at $T_{\rm eff} = 4700\,$K).
   - **Small photospheric Thomson scattering depth in hydrostatic SMS atmospheres:** At exact Eddington gravity $\log g_{\rm Edd}(T_{\rm eff})$, H$^-$ opacity dominates over electron scattering at $T_{\rm eff} \le 7000\,$K, keeping the photospheric Thomson optical depth small: $\tau_{e,\rm phot}(\tau_R=2/3) = 0.029$ at $5000\,$K ($x_e = 2.5\times 10^{-4}$), $0.046$ at $5700\,$K ($x_e = 2.1\times 10^{-3}$), and $0.190\text{–}0.196$ at $7000\,$K ($x_e = 8.9\text{–}9.3\times 10^{-2}$, $\omega_{6563} = 0.16\text{–}0.17$), rising to $0.428$ only at $8000\,$K. Thus achieving $\tau_e \ge 1\text{–}2$ electron-scattering broadening on an SMS requires an **external ionized wind or envelope** above the hydrostatic photosphere.
3. **Kudritzki Flux-Weighted Surface Gravity Consistency Check on Sun+26 (117-LRD stacks):** Sun, Naidu et al. (`2609.09274` §3.1–3.2) inferred super-Eddington $L_{\rm bol}/L_{\rm Edd} \sim 5\text{–}50$ and $M_{\rm BH*} \sim 10^{4\text{–}5}\,M_\odot$ from their fitted $\log g$ and $R_{\rm phot}$. Casting this via the mass- and luminosity-independent Eddington gravity floor for *any* hydrostatic Eddington-limited SMS ($L_\star = f_{\rm Edd} L_{\rm Edd,T}$, $f_{\rm Edd} \le 1$, $\kappa_T = 0.34\,\mathrm{cm^2\,g^{-1}}$):
   $$g_{\rm Edd}(T_{\rm eff}) = \frac{G M_\star}{R_{\rm phot}^2}\bigg|_{f_{\rm Edd}=1} = \frac{\kappa_T \sigma_{\rm SB} T_{\rm eff}^4}{c}.$$
   Since hydrogen recombination lowers $\kappa_{\rm phot} \ll \kappa_T$ at $T_{\rm eff} < 7000\,$K, a hydrostatic SMS must satisfy $\log g \ge \log g_{\rm Edd}(T_{\rm eff})$:

| Sun+26 Stack ($N$) | $T_{\rm eff}$ (K) | $\log L_{\rm bol}$ | $\log g_{\rm obs}$ | $\log g_{\rm Edd,SMS}^{\min}$ | Implied $f_{\rm Edd}$ (hydrostatic) | Hydrostatic Tension ($\sigma$) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| Median BH\* ($N=117$) | $4662^{+27}_{-15}$ | $43.8\pm 0.1$ | $-2.2\pm 0.2$ | $-0.52$ | $48.1$ | $8.4\sigma$ |
| Luminous BH\* ($N=17$) | $4757^{+37}_{-20}$ | $44.5\pm 0.1$ | $-2.5\pm 0.1$ | $-0.48$ | $104.1$ | $20.2\sigma$ |
| Inter. BH\* ($N=85$) | $4716^{+38}_{-40}$ | $43.8\pm 0.1$ | $-1.9^{+0.9}_{-0.4}$ | $-0.50$ | $25.3$ | $1.6\sigma$ |
| Faint BH\* ($N=15$) | $4233^{+23}_{-21}$ | $43.5\pm 0.1$ | $-2.5\pm 0.3$ | $-0.69$ | $65.3$ | $6.0\sigma$ |

*Scope caveat:* As Sun+26 (§3.1) emphasize, atmosphere fits constrain net gravity $g_{\rm net} = g_{\rm grav} - g_{\rm dyn}$; strong eruptive mass loss ($g_{\rm dyn} \to g_{\rm grav}$) could reduce $g_{\rm net}$, though sustained super-Eddington outflows on Myr timescales are characteristic of super-Eddington BH\*s rather than hydrostatic H-burning SMSs.

---

## 4. Module 2: Broad Balmer Energetics, $\mathrm{O\,I}\,\lambda 8446$ Bowen Ceiling, Escape Velocity & Electron Scattering (`balmer_kinematics.py`)

### 4.1 The Photospheric $T_{\rm eff}$–$L_{\rm H\alpha}/L_{\rm BB}$–$\mathrm{O\,I}\,\lambda 8446$ Catch-22
Across 146 LRDs, de Graaff+26 (`2511.21820`, eq. 4) measure $L_{\rm H\alpha} = 10^{42.82\pm 0.04}(L_{\rm BB}/10^{44})^{0.94\pm 0.08}$ ($0.23\,$dex scatter)—i.e., $L_{\rm H\alpha}/L_{\rm BB} = 0.066^{+0.046}_{-0.027}$ (broad component $\sim 70\%$, so $L_{\rm H\alpha,broad}/L_{\rm BB} \approx 4.6\%$), plus $\mathrm{O\,I}\,\lambda 8446$ detected in 60% of LRDs at $L_{\rm OI}/L_{\rm H\alpha} \sim 0.02$ ($L_{\rm OI}/L_{\rm BB} \sim 1.3\times 10^{-3}$).

Using mapped Gauss–Legendre quadrature (converged to $10^{-15}$ vs `scipy.quad` across $n_q \in \{100, 400, 800, 1600\}$), we compute exact blackbody photon-energy ceilings for a passive cool SMS photosphere with no central hard-UV engine—including the exact quantum-cascade ceiling for Ly$\beta$-pumped ($12.0875\,$eV) $\mathrm{O\,I}\,\lambda 8446$ ($1.468\,$eV) Bowen fluorescence, $(L_{\rm OI}/L_{\rm bol})_{\rm Bowen}^{\max}(T_{\rm eff}) = \frac{E_{8446}}{k_B T_{\rm eff}} \frac{\int_{x_{\rm Ly\beta}}^\infty x^2(e^x-1)^{-1}dx}{\pi^4/15}$:

| $T_{\rm eff}$ (K) | $f_{\rm LyC}$ ($>13.6\,$eV) | $f_{\rm Ly\beta}$ ($>12.09\,$eV) | $(L_{\rm OI}/L_{\rm bol})_{\rm Bowen}^{\max}$ | $(L_{\rm H\alpha}/L_{\rm bol})_{\rm BalC}^{\rm Case\,B}$ | $(L_{\rm H\alpha}/L_{\rm bol})_{\rm BalC}^{\rm 100\%\,max}$ | H$\alpha$ Deficit vs $6.6\%$ (Case B / Max) |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 4233 (Sun+26 Faint) | $5.59\times 10^{-13}$ | $2.49\times 10^{-11}$ | $2.94\times 10^{-12}$ | $0.0035$ | $0.0077$ | $19.0\times$ / $8.6\times$ |
| 4662 (Sun+26 Median) | $1.30\times 10^{-11}$ | $3.98\times 10^{-10}$ | $4.67\times 10^{-11}$ | $0.0063$ | $0.0139$ | $10.5\times$ / $4.7\times$ |
| 5000 (de Graaff+26 typ.) | $1.05\times 10^{-10}$ | $2.48\times 10^{-9}$ | $2.90\times 10^{-10}$ | $0.0091$ | $0.0202$ | $7.3\times$ / $3.3\times$ |
| 6000 | $1.19\times 10^{-8}$ | $1.58\times 10^{-7}$ | $1.83\times 10^{-8}$ | $0.0207$ | $0.0458$ | $3.2\times$ / $1.4\times$ |
| 7000 (Lu 2026 `SMS-Fe`) | $3.27\times 10^{-7}$ | $2.86\times 10^{-6}$ | $3.30\times 10^{-7}$ | $0.0351$ | $0.0776$ | $1.9\times$ / $0.85\times$ |
| 8000 | $3.75\times 10^{-6}$ | $2.40\times 10^{-5}$ | $2.74\times 10^{-6}$ | $0.0499$ | $0.1105$ | $1.3\times$ / $0.60\times$ |
| 10000 | $1.03\times 10^{-4}$ | $4.29\times 10^{-4}$ | $4.82\times 10^{-5}$ | $0.0757$ | $0.1675$ | $0.87\times$ / $0.39\times$ |

**Physical implication (the $T_{\rm eff}$–H$\alpha$–$\mathrm{O\,I}$ Catch-22):**
- Lowering `SMS-Fe` $T_{\rm eff}$ from $7000\,$K to $4662\text{–}5000\,$K (to match observed LRD continua) collapses the Balmer-continuum photon budget by $4\text{–}6\times$, leaving H$\alpha$ underpowered by **$3.3\text{–}10.5\times$** even at 100% Balmer-continuum conversion, and leaves radiative Bowen $\mathrm{O\,I}\,\lambda 8446$ underpowered by **$4.5\times 10^6\text{–}2.8\times 10^7\times$**.
- Keeping `SMS-Fe` at $T_{\rm eff} = 7000\,$K allows Balmer-continuum reprocessing to approach $L_{\rm H\alpha}/L_{\rm BB} \sim 3.5\text{–}7.8\%$, **but** (i) Module 1 RT predicts optical color temperature $T_{\rm BB}^{\rm RT} \approx 9008\text{–}9776\,$K ($\sim 4000\,$K hotter than observed stacks), (ii) consuming nearly 100% of photons shortward of $3646\,$\AA\ forces extreme Balmer breaks tightly coupled to H$\alpha$ EW (contrary to de Graaff+26 Fig. 8), and (iii) $(L_{\rm OI}/L_{\rm bol})_{\rm Bowen}^{\max} = 3.30\times 10^{-7}$ remains **$3940\times$ too weak** to Bowen-pump the observed $\mathrm{O\,I}\,\lambda 8446$ ($L_{\rm OI}/L_{\rm BB} \approx 1.3\times 10^{-3}$; even $910\times$ below a $3\times 10^{-4}$ JWST detection threshold).
- For `SMS-Acc`, accretion-shock power $L_{\rm acc}/L_{\rm Edd} = \frac{1}{2}\dot{M} v_{\rm esc}^2 / L_{\rm Edd}$ reaches only $5.7\times 10^{-4}$ at $\dot{M} = 0.1\,M_\odot\,\mathrm{yr}^{-1}$ ($M_\star = 3\times 10^5\,M_\odot, T_{\rm eff}=5000\,$K) and requires $\dot{M} \gtrsim 100\,M_\odot\,\mathrm{yr}^{-1}$ ($\tau_{\rm acc} \lesssim 3\times 10^3\,$yr) to supply $>1\%$ of $L_{\rm Edd}$ into H$\alpha$, while metal-free Pop III stars have zero oxygen for $\mathrm{O\,I}\,\lambda 8446$.
- By contrast, a **BH\*** central accretion engine emits $f_{\rm ion} = 0.15\text{–}0.40$ above $13.6\,$eV, naturally powering $L_{\rm H\alpha}/L_{\rm BB} \approx 0.03\text{–}0.12$ and Ly$\beta$ Bowen fluorescence while its optically thick envelope reprocesses the continuum to $T_{\rm eff} \approx 4700\,$K.

### 4.2 Escape Velocity, Dynamical Broadening Range & Coupled 3D MC Thomson-Scattering Convolution
For any Eddington-limited SMS ($L_{\rm BB} = f_{\rm Edd} L_{\rm Edd,T}$), the exact photospheric escape velocity is:
$$v_{\rm esc}(L_{\rm BB}, T_{\rm eff}, f_{\rm Edd}) = \left(\frac{\kappa_T}{c\,f_{\rm Edd}}\right)^{1/2} \left(\frac{L_{\rm BB}\,\sigma_{\rm SB}}{\pi}\right)^{1/4} T_{\rm eff}.$$
At $L_{\rm BB} = 10^{44}\,\mathrm{erg\,s^{-1}}$, $v_{\rm esc} = 1097\,\mathrm{km\,s^{-1}}$ ($T_{\rm eff} = 5000\,$K) and $1536\,\mathrm{km\,s^{-1}}$ ($T_{\rm eff} = 7000\,$K). Across **`Spec62`** ($N = 62$ unique broad-line LRDs; median $\mathrm{FWHM} = 2155\,\mathrm{km\,s^{-1}}$, 16th–84th pct $[1484, 3019]\,\mathrm{km\,s^{-1}}$, range $[951, 6279]\,\mathrm{km\,s^{-1}}$):
- **$91.9\%$ ($57/62$)** have $\mathrm{FWHM} > v_{\rm esc}(5000\,\mathrm{K})$ (**$88.7\%$** exceed $1.5\,v_{\rm esc}(5000\,\mathrm{K})$);
- **$88.7\%$ ($55/62$)** have $\mathrm{FWHM} > v_{\rm esc}(7000\,\mathrm{K})$ (**$46.8\%$** exceed $1.5\,v_{\rm esc}(7000\,\mathrm{K})$);
- **$64.5\%$ ($40/62$)** have $\mathrm{FWHM} > 2000\,\mathrm{km\,s^{-1}}$;
- **$62.9\%$ / $33.9\%$ / $9.7\%$** exceed $L_{\rm GR}(\eta=0)$ / $L_{\rm GR}(\eta_{\max}/2)$ / $L_{\rm GR}(\eta_{\max})$.

**Physical justification of dynamical width scaling $\alpha_v = \mathrm{FWHM}/v_{\rm esc}$ and direct coupling of electron scattering:**
1. *Dynamical broadening scale:* Bound Keplerian/critical rotation gives $v_{\rm rot} \le v_{\rm esc}/\sqrt{2} = 0.707\,v_{\rm esc}$ ($\mathrm{FWHM}_{\rm rot} \sim 0.55\text{–}1.0\,v_{\rm esc}$ after inclination averaging), whereas continuum-/radiation-driven stellar winds from near-Eddington supergiants reach terminal speeds $v_\infty \sim (0.5\text{–}1.5)\,v_{\rm esc}$ (Lamers & Cassinelli 1999), giving $\mathrm{FWHM}_{\rm wind} \sim (0.8\text{–}1.5)\,v_{\rm esc}$. Thus no single value such as $\alpha_v = 0.8$ is uniquely selected; we adopt the midpoint $\alpha_v = 1.0$ as fiducial and evaluate the full physical range $\alpha_v \in [0.8, 1.5]$.
2. *Exact FFT convolution of dynamical widths with Module 2 3D MC Thomson scattering (`convolved_scattering_lut`):* Our 3D MC Thomson-scattering solver (exact Rayleigh dipole phase function & 3D Maxwellian $v_e$; converged across $N_{\rm ph} = 2\times 10^4 \to 10^5 \to 5\times 10^5$: backlit $\tau_e=2, T_e=10^4\,$K gives $\mathrm{FWHM} = 1787 \to 1850 \to 1859\,\mathrm{km\,s^{-1}}$, $\le 0.5\%$ change at $+1$ refinement) uses exact non-relativistic thermal scaling $v(T_e) = v(T_{\rm ref})\sqrt{T_e/T_{\rm ref}}$ to build a universal 2D FFT-convolved lookup table $\mathrm{FWHM}_{\rm tot}(\mathrm{FWHM}_{\rm dyn}, T_e, \tau_e)$ fed directly into Module 5:
   - **Self-consistent hydrostatic photospheric scattering (Module 1 $\tau_{e,\rm phot} = 0.03\text{–}0.20$):** Because only $9\text{–}30\%$ of photons scatter, exact convolution of a $1200\,\mathrm{km\,s^{-1}}$ dynamical core at $T_e = 7000\,$K yields $\mathrm{FWHM}_{\rm tot} = 1181\text{–}1243\,\mathrm{km\,s^{-1}}$—changing the line FWHM by $\le 4\%$.
   - **External ionized scattering envelope ($\tau_e = 1\text{–}3$ backlit or optically thick reflection, testing Lu 2026's scattering note & Modelevsky, Sari & Quataert `2612.09829`):** Convolving the same $1200\,\mathrm{km\,s^{-1}}$ core at $T_e = 7000\,$K through $\tau_e = 1, 2, 3$ or thick reflection yields $\mathrm{FWHM}_{\rm tot} = 1621, 2227, 2957$, and $2183\,\mathrm{km\,s^{-1}}$ (at $T_e = 5000\,$K thick reflection gives $1887\,\mathrm{km\,s^{-1}}$, pure scattered component $1072\,\mathrm{km\,s^{-1}}$). Thus an external $\tau_e \sim 1\text{–}2$ scattering envelope **can** reach the observed `Spec62` velocity scale ($\sim 2155\,\mathrm{km\,s^{-1}}$), which we explicitly propagate into both the $\mathcal{S}_1\ldots\mathcal{S}_7$ degeneracy map and the `Spec62` mixture range in §7.

### 4.3 Physical Feasibility, Continuum Transparency, & Soltan Remnant Feedback of an External $\tau_e = 1\text{–}2$ SMS Scattering Wind
Because Module 1 shows hydrostatic SMS photospheres have $\tau_{e,\rm phot} = 0.029\text{–}0.196 \ll 1$, reaching $\tau_e = 1\text{–}2$ requires an external ionized wind $\rho(r) = \dot{M}_w / (4\pi r^2 v_w)$ above $R_{\rm phot}$ (a gravitationally bound static halo with $v_w < v_{\rm esc}$ would collapse onto the star on the free-fall timescale $t_{\rm ff} \sim 1.4\,$yr unless sustained by continuous pulsational/eruptive mass loss). Solving exact radial Saha ionization equilibrium $x_e(r)$ and Module 1 continuum opacities across $r \in [R_{\rm phot}, 100 R_{\rm phot}]$ at $v_w = v_{\rm esc}$ ($Z = 0.7\,Z_\odot$) reveals three coupled physical constraints:

| $M_\star$ ($M_\odot$) | $T_{\rm eff} / T_w$ (K) | $\tau_e$ | $x_e(R_{\rm phot})$ | $\dot{M}_w$ ($M_\odot\,\mathrm{yr}^{-1}$) | $\tau_{\rm eff}(5500\,\text{\AA})$ | $L_{\rm kin}/L_{\rm Edd}$ | $L_{\rm BalC,req}/L_{\rm Edd}$ | $\tau_{\rm evap}$ (Myr) | Wind Soltan Cap $f^{\max}$ (Fid. / Cons.) |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $10^6$ | 4662 / 4662 | 2.0 | 0.0361 | 25.580 | 0.0146 | 6.96% | 9.61% | 0.0391 | **0.0130 / 0.0434** |
| $10^6$ | 5000 / 5000 | 2.0 | 0.1852 | 7.270 | 0.0175 | 2.28% | 4.36% | 0.1375 | **0.0458 / 0.1525** |
| $10^6$ | 5700 / 5700 | 2.0 | 0.8358 | 2.850 | 0.0215 | 1.16% | 2.35% | 0.3508 | **0.1167 / 0.3890** |
| $10^6$ | 7000 / 7000 | 2.0 | 0.9987 | 2.175 | 0.0182 | 1.33% | 1.33% | 0.4598 | **0.1530 / 0.5099** |
| $10^6$ | 5000 / 10000 | 2.0 | 1.0888 | 2.790 | 0.0069 | 0.87% | 2.00% | 0.3585 | **0.1193 / 0.3975** |
| $10^6$ | 7000 / 7000 | 1.0 | 0.9994 | 1.087 | 0.0064 | 0.67% | 0.33% | 0.9201 | **0.3061 / 0.8269** |
| $3\times 10^5$ | 5000 / 5000 | 2.0 | 0.1245 | 3.838 | 0.0217 | 2.19% | 9.03% | 0.0782 | **0.0260 / 0.0867** |
| $3\times 10^5$ | 7000 / 7000 | 2.0 | 0.9975 | 0.882 | 0.0246 | 0.99% | 2.43% | 0.3401 | **0.1132 / 0.3772** |

1. **Confirmation & Soltan feedback at $7000\,$K (Lu 2026 regime):** A $7000\,$K wind is nearly fully ionized ($x_e = 0.999$) and energetically modest ($L_{\rm kin}/L_{\rm Edd} = 1.33\%$, $L_{\rm BalC,req}/L_{\rm Edd} = 1.33\%$), confirming Lu (2026)'s physical viability. However, $\dot{M}_w = 2.175\,M_\odot\,\mathrm{yr}^{-1}$ evaporates a $10^6\,M_\odot$ star in $\tau_{\rm evap} = 0.460\,$Myr ($0.340\,$Myr at $3\times 10^5\,M_\odot$), shortening its visible lifetime by $2.6\text{–}3.5\times$ below $\tau_{\rm nuc} = 1.2\,$Myr and tightening Module 4's fiducial Soltan remnant cap ($n_{\rm SMBH,0} \le 3\times 10^{-2}\,\mathrm{cMpc}^{-3}$) from **$0.40 \to 0.153$** ($0.113$ at $3\times 10^5\,M_\odot$; conservative $10^{-1}$ cap: $0.510 / 0.377$; at $\tau_e = 1.0$, $\tau_{\rm evap} = 0.920\,$Myr $\implies 0.306 / 0.827$).
2. **Severe evaporation & ionizing bottleneck at cool LRD temperatures ($4662\text{–}5000\,$K):** Because $x_e = 0.036\text{–}0.185$, sustaining $\tau_e = 2$ requires $\dot{M}_w = 7.3\text{–}25.6\,M_\odot\,\mathrm{yr}^{-1}$, evaporating a $10^6\,M_\odot$ star in $\tau_{\rm evap} = 0.039\text{–}0.138\,$Myr (boosting dead-remnant density to $n_{\rm dead} = 0.54\text{–}1.91\,\mathrm{cMpc}^{-3}$ and collapsing the fiducial Soltan cap to **$f^{\max} \le 0.013\text{–}0.046$**, conservative $0.043\text{–}0.153$) while requiring Balmer-continuum recombination power $L_{\rm BalC,req}/L_{\rm Edd} = 4.4\text{–}9.6\%$ that exceeds the photosphere's total Balmer-continuum output ($2.8\text{–}4.2\%$). Even an externally heated $T_w = 10^4\,$K wind over a $5000\,$K star requires $L_{\rm LyC,req} = 8.0\%$ of $L_{\rm Edd}$ (where the star supplies $10^{-10}$) and evaporates in $0.359\,$Myr ($f^{\max} \le 0.119$).
3. **Optical continuum transparency:** Across every row, true optical continuum absorption is tiny ($\tau_{\rm abs,5500} \le 4\times 10^{-4}$, effective thermalization depth $\tau_{\rm eff,5500} \le 0.025 \ll 1$), confirming that a $\tau_e = 2$ electron-scattering wind does **not** shift the thermalization photosphere outward or cool the emergent optical continuum temperature $T_{\rm BB}$ of a $7000\,$K SMS.

### 4.4 `Spec62` Empirical $(L_{\rm BB}, \mathrm{FWHM})$ Slope, `Taylor+24` Non-LRD Control, & Surviving Candidate Census
Independent non-parametric diagnostics on `Spec62` ($N=62$) reinforce the mixture constraints:
- **Shallow FWHM–$L_{\rm BB}$ scaling:** `Spec62` exhibits a weak positive correlation (Spearman $\rho = +0.381, p = 2.27\times 10^{-3}$), with OLS slope $d\log\mathrm{FWHM}/d\log L_{\rm BB} = +0.079 \pm 0.036$ (2000-draw bootstrap SE)—**$4.71\sigma$ shallower** than the dynamical SMS escape-velocity scaling $v_{\rm esc} \propto L_{\rm BB}^{1/4}$ ($+0.250$) at fixed $T_{\rm eff}$. Per-survey medians: `Yue+24` ($N=17$, $\log L_{\rm BB}=43.53$, $\mathrm{FWHM}=2160\,\mathrm{km\,s^{-1}}$), `Taylor+24_LRD` ($N=21$, $43.73$, $2021\,\mathrm{km\,s^{-1}}$), `Taylor+26` ($N=20$, $44.36$, $2785\,\mathrm{km\,s^{-1}}$), and `Lyon+26` ($N=4$, $44.55$, $1097\,\mathrm{km\,s^{-1}}$).
- **Same-survey non-LRD control (`Taylor+24`):** Within the identical JWST/NIRSpec `Taylor+24` catalog, broad-line LRDs ($N=21$, median $\mathrm{FWHM} = 2021\,\mathrm{km\,s^{-1}}$) have systematically **broader** H$\alpha$ lines than non-LRD broad-line AGN ($N=42$, median $1460.5\,\mathrm{km\,s^{-1}}$; two-sample KS $D = 0.429, p = 9.80\times 10^{-3}$), opposite to the expectation of a population dominated by low-$v_{\rm esc}$ stars.
- **Individual surviving `SMS-Fe` candidate census:** Requiring simultaneously $L_{\rm BB} \le L_{\rm GR}(\eta_{\max}/2)$ and dynamical broadening at $7000\,$K leaves **$0/62$** objects at $\mathrm{FWHM} \le 1.0\,v_{\rm esc}$ and only **$4/62$ ($6.5\%$)** at $\mathrm{FWHM} \le 1.2\,v_{\rm esc}$ (`CEERS_01665`, `M23_77652`, `RUBIES-EGS-37124`, `J021729.37-050657.3`), rising to $16/62$ ($25.8\%$) at $\le 1.5\,v_{\rm esc}$ ($27/62$ at $\eta_{\max}$)—directly delineating the minority targets where future $\mathrm{O\,I}\,\lambda 8446$, $T_{\rm BB}$, and Ca II triplet spectroscopy is most informative.

---

## 5. Module 3: Self-Consistent 3D Monte Carlo X-Ray Transfer (`xray_transfer.py`)

We simulate exact 3D spherical Compton recoil + edge-resolved photoelectric absorption (primordial H+He + C, N, O, Ne, Fe-L, Mg, Si, S, Ar, Ca, Fe-K edges calibrated to Wilms, Allen & McCray 2000 / Verner+96 within $\le 15\%$ across $1\text{–}10\,$keV and $<8\%$ across $5\text{–}10\,$keV at $Z = Z_\odot$, keeping primordial H+He exact in the $Z \to 0$ limit) for a $\Gamma = 1.9$ X-ray corona ($0.8\text{–}150\,$keV) inside a BH\* envelope of radial column $N_H \in [10^{22}, 10^{26.5}]\,\mathrm{cm}^{-2}$ (14 refined $\log N_H$ grid points across $22.0\text{–}26.5$ exported directly to Module 5).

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
- At dust-free thermal $L_{\rm BB} = 10^{43.9}\,\mathrm{erg\,s^{-1}}$ (canonical Duras+20 $L_X(2\text{–}10) = 10^{42.83}$), Sacchi+25 requires $0.62\,$dex soft suppression, satisfied on our refined grid at $\log N_H \ge 25.0$ ($Z=0.01\,Z_\odot$), $\ge 24.75$ ($Z=0.1\,Z_\odot$), or $\ge 24.5$ ($Z=Z_\odot$).
- At dust-corrected $L_{\rm bol} = 5\times 10^{44}\,\mathrm{erg\,s^{-1}}$, Sacchi+25 requires $1.34\,$dex soft and $0.79\,$dex hard suppression (ruling out unobscured super-Eddington models with $\le 0.8\,$dex suppression, matching Sacchi+25), satisfied by a spherical BH\* envelope at $\log N_H \ge 25.3$ ($Z = 0.01\,Z_\odot$) or $\ge 25.2$ ($Z = 0.1\text{–}1.0\,Z_\odot$).
- **Self-consistent envelope column from Module 1 & Sun+26:** A BH\* pseudo-photosphere of radius $R_{\rm phot} = 941\text{–}1989\,$AU ($1.4\text{–}3.0\times 10^{16}\,$cm) and photospheric/Balmer-shell density $n_H = 3\times 10^9\text{–}10^{10}\,\mathrm{cm}^{-3}$ has radial column $N_H \sim n_H R_{\rm phot} = 10^{25.63}\text{–}10^{26.47}\,\mathrm{cm}^{-2}$ ($\tau_T = 32.9\text{–}231.6$), giving $>5.0\,$dex soft and hard X-ray attenuation (0 of $10^5$ photons escape) even at $Z = 0.1\,Z_\odot$. Even a thin Balmer-absorbing shell ($\Delta R = 0.1 R_{\rm phot}$, $\log N_H = 25.15$, $\tau_T = 11.0$) produces $1.36\,$dex soft and $0.97\,$dex hard attenuation.
- Across Yue+24's individual broad-H$\alpha$ LRDs, evaluated at dust-free thermal $L_{\rm BB}$, individual Chandra exposures have median deficit $-0.55\,$dex (i.e., upper limits lie *above* canonical AGN expectations). **Propagating Module 3's exact $T_{2\text{–}10}(\log N_H, Z=0.1)$ curve into Module 5 (§7.2) yields $\mathrm{MI} = 0.002$ bits for strictly spherical BH\* envelopes ($f_{\rm cov}=1.0$, $99.8\%$ degenerate), confirming directly from Compton transfer that X-ray non-detections cannot separate spherical BH\*s from SMSs.**

---

## 6. Module 4: Cosmological GR-Instability & Soltan Remnant Bounds $f_{\rm SMS}^{\max}(L_{\rm BB}, z)$ (`population_bounds.py`)

### 6.1 Dust-Free Thermal Luminosity Reconstruction Across 775 Photometric LRDs
We reconstruct **dust-free rest-optical thermal blackbody luminosities $L_{\rm BB}$** directly from observed NIRCam F444W photometry using Planck18 flat-$\Lambda$CDM cosmology (with an exact pure-SciPy massive-neutrino fallback matching `astropy.cosmology.Planck18` to $<10^{-7}\,$dex) and exact blackbody bolometric corrections ($\lambda_{\rm rest} \approx 0.5\text{–}0.8\,\mu$m lies near the $4500\text{–}7000\,$K peak, so $L_{\rm BB}$ varies by $\le 0.05\,$dex between $T_{\rm col} = 5000\,$K and $7000\,$K):

| Catalog ($N$) | Median $\log L_{\rm BB}$ | 16th–84th pct | $> L_{\rm GR}(\eta=0)$ ($43.67$) | $> L_{\rm GR}(\eta_{\max}/2)$ ($44.24$) | $> L_{\rm GR}(\eta_{\max})$ ($44.65$) | $> L_{\rm GR,diff}$ ($44.95$) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| Kocevski+24 ($N=341$, $T=5000\,$K) | $43.89$ | $[43.43, 44.33]$ | $69.5\%$ | $23.8\%$ | $4.1\%$ | $1.2\%$ |
| Kocevski+24 ($N=341$, $T=7000\,$K) | $43.88$ | $[43.41, 44.31]$ | $67.7\%$ | $19.1\%$ | $4.4\%$ | $0.6\%$ |
| Akins+24 ($N=434$, thermal $5000\,$K) | $43.93$ | $[43.63, 44.38]$ | $80.4\%$ | $23.7\%$ | $7.1\%$ | $2.5\%$ |
| Akins+24 ($N=434$, thermal $7000\,$K) | $43.88$ | $[43.61, 44.33]$ | $77.0\%$ | $22.1\%$ | $6.0\%$ | $2.3\%$ |
| `Spec62` ($N=62$ unique broad-line LRDs) | $44.00$ | $[43.24, 44.57]$ | $62.9\%$ | $33.9\%$ | $9.7\%$ | $4.8\%$ |
| Akins+24 (dust-corrected $L_{\rm bol}$) | $45.94$ | $[45.56, 46.34]$ | $100\%$ | $100\%$ | $100\%$ | $99.5\%$ |

Four independent surveys agree on the dust-free thermal LRD median $\log L_{\rm BB} \approx 43.88\text{–}44.00$, while Akins+24's dust-corrected AGN $L_{\rm bol}$ is systematically shifted by $+1.993\,$dex.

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
- **`SMS-Fe` ($\tau = 1.2\,$Myr, $f_{\rm ret} = 0.85$):** $n_{\rm dead}(100\%\text{ sub-GR}) = 4.31\times 10^{-2}$ ($\eta=0$) to $7.03\times 10^{-2}\,\mathrm{cMpc}^{-3}$ ($\eta=\eta_{\max}$), matching Lu (2026, eq. 61) within $1.6\times$. Demographics alone bound $f_{\rm SMS\text{-}Fe}^{\max} \le 0.40$ ($n_{\rm SMBH,0} \le 3\times 10^{-2}\,\mathrm{cMpc}^{-3}$) or $\le 0.57\text{–}0.94$ ($10^{-1}$ cap, set by GR ceiling). Bolometric-correction sensitivity ($\pm 0.3\,$dex) spans $[0.23, 0.60]$ at the fiducial cap.
- **`SMS-Acc` (Nandal & Loeb 2025 $t_{\rm det}(L)$):** Produces $n_{\rm dead} = 2.246\,\mathrm{cMpc}^{-3}$ and $\rho_{\rm BH} = 1.36\times 10^6\,M_\odot\,\mathrm{cMpc}^{-3}$ ($22\text{–}75\times$ local SMBH number density, $2.5\times$ total local BH mass density), imposing **$f_{\rm SMS\text{-}Acc}^{\max} \le 0.011$ (fiducial) to $\le 0.036$ (conservative)** ($[0.008, 0.015]$ under $\pm 0.3\,$dex BC shift).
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

## 7. Module 5: Physics-Coupled Multi-Observable Degeneracy Map & Hierarchical Population Mixture Posteriors (`joint_degeneracy.py`)

### 7.1 Direct Physics Coupling, Complete Assumptions & Sources Table, and Calibration/Convergence
Every observable likelihood in `joint_degeneracy.py` is directly coupled to the physical forward models in Modules 1–4, while every remaining empirical or structural input prior is tabulated explicitly below. Both `sample_model_observables()` and `eval_log_density_exact()` share the **exact same discrete latent quadrature** over $(T_{\rm eff}, \log_{10} b_2, \log_{10}(f_{\rm shell} n_H))$, guaranteeing 1-to-1 mathematical equivalence on every subset $\mathcal{S} \subseteq \{0\ldots 6\}$.

| Observable / Parameter | Physics Derivation (Modules 1–4) | External Empirical / Structural Prior & Source |
| :--- | :--- | :--- |
| **0: $\log L_{\rm BB}$** | **Module 4:** Lu (2026) Table 1 rigid-rotation GR survival $P_{\rm GR}(L)$ (`SMS-Fe`; $+0.25\,$dex diff-rot opt.); Nandal & Loeb (2025) $t_{\rm det}(L)$ cut at $10^6\,M_\odot$ (`SMS-Acc`); $0.12\,$dex meas. scatter. | `BH*` & `SMS-Fe` pre-GR base $\mathcal{N}(43.95, 0.48)$ (Kocevski+24, Akins+24, `Spec62`, de Graaff+26). |
| **1: $T_{\rm BB,opt}$ (kK)** | **Module 1 (`coupled_rt_lut`):** Exact 2D bilinear interpolation of Feautrier RT $0.4\text{–}1.0\,\mu\mathrm{m}$ blackbody fit at $\log g=-2.0$ (`BH*`) and $\log g_{\rm Edd}(T_{\rm eff})$ (`SMS`), $+\,\sigma_T=0.30\,$kK obs. error. | Latent $T_{\rm eff}$: `BH*` $0.82\,\mathcal{N}(4.65,0.40)+0.18\,\mathcal{N}(3.45,0.35)\,$kK $[3.0,5.4]$ (Sun+26, de Graaff+26); `SMS-Fe` $\mathcal{N}(7.00,0.45)$ fid. (Lu 2026) / $\mathcal{N}(5.70,0.55)$ opt.; `SMS-Acc` Hayashi $5.2\,$kK rising above $43.4$ (Nandal & Loeb 2025). Latent $\log_{10} b_2 \sim \mathcal{U}(0, 2)$. |
| **2: $\log_{10} D_B$** | **Module 1 (`coupled_rt_lut`):** Exact Feautrier RT monochromatic $D_B(4050/3550)$ over latent $(T_{\rm eff}, \log_{10} b_2)$, $+\,\sigma_{D_B}=0.15\,$dex obs./host-UV scatter. | Shared latent $(T_{\rm eff}, \log_{10} b_2)$ priors above (no separate ad-hoc $D_B$ Gaussians). |
| **3: $\log_{10}(L_{\rm H\alpha}/L_{\rm BB})$** | **Module 2:** Exact Bose–Einstein Balmer-continuum ceiling for SMS (fid.: Case B $-0.15\,$dex trapping; opt.: 100% thermo max $+0.30\,$dex mechanical allowance for `SMS-Fe`, $+0.20\,$dex for `SMS-Acc`; $\sigma=0.25\,$dex). | `BH*`: empirical $\mathcal{N}(-1.18, 0.25)$ from de Graaff+26 (`2511.21820` eq. 4: $L_{\rm H\alpha}/L_{\rm BB}=0.066$, scatter $0.23\,$dex; enabled by AGN $f_{\rm ion}=0.15\text{–}0.40$). |
| **4: $\log_{10}(\mathrm{FWHM})$** | **Modules 1 & 2:** Dynamical $\alpha_v v_{\rm esc}(L_{\rm BB}, T_{\rm eff})$ exact-FFT-convolved with Module 2 3D MC Thomson scattering (`convolved_scattering_lut`) at Module 1's photospheric $\tau_{e,\rm phot}(T_{\rm eff}, b_2)$ (fid., $\alpha_v=1.0$, matched $\sigma_f=0.22$) or external $\tau_e=2.0$ backlit (opt., testing Lu 2026); full sweep $\alpha_v \in [0.8, 1.5]$, $\tau_e \in \{1, 2, 3, \text{refl}\}$, $\sigma_f \in \{0.15, 0.22\}$ on `Spec62`. | `BH*`: empirical $\mathcal{N}(3.30, 0.22)$ matching `Spec62` ($\mathrm{median}=2155\,\mathrm{km\,s^{-1}}$). Dynamical $\alpha_v \in [0.8, 1.5]$ spans Keplerian rotation & radiation-driven winds (Lamers & Cassinelli 1999). |
| **5: $\Delta\log L_X$** | **Module 3 (`transmission_grid`, $Z=0.1\,Z_\odot$):** Exact 3D spherical MC $T_{2\text{–}10}(\log N_H)$ on coupled BH\* column $\log N_H = \log_{10}(f_{\rm shell} n_H) + \log_{10} R_{\rm phot}(L_{\rm BB}, T_{\rm eff})$, $+\,\mathcal{N}(0,0.30)$ coronal scatter (Duras+20). Fiducial: strictly spherical $f_{\rm cov}=1.0$, $\log_{10}(f_{\rm shell} n_H)\sim\mathcal{U}(9.0, 10.2)$. Sensitivity: thin-to-full $\mathcal{U}(8.3, 10.2)$ and external partial covering $f_{\rm cov}=0.95, 0.92$. | SMS intrinsically silent ($L_{X,\star}=0$) + host-galaxy XRB background $p_{\rm XRB}=10^{-3}$ above $10^{42}\,\mathrm{erg\,s^{-1}}$ for $M_\star \le 10^{8.5}\,M_\odot$ (Lehmer+16/21). Censor threshold $\Delta\log L_X = -1.2\,$dex in MI map; **actual per-object Chandra limits** used on `Spec62`. |
| **6: $\mathrm{O\,I}\,\lambda 8446$** | **Module 2:** Exact Ly$\beta$ Bowen-fluorescence ceiling $(L_{\rm OI}/L_{\rm bol})_{\rm Bowen}^{\max}(T_{\rm eff})$ vs JWST threshold $3\times 10^{-4}\,L_{\rm BB}$ ($\sigma=0.50\,$dex) + floor $p_{\rm floor}=0.005$ (`SMS-Acc`: $Z=0 \implies$ strictly $p_{\rm floor}$). | `BH*`: empirical $0.60$ detection rate (de Graaff+26 `2511.21820`). Optimistic `SMS-Fe`: assumed non-radiative mechanical excitation allowance $p_{\rm mech}=0.10$ ($\mathcal{S}_6$ without $\mathrm{O\,I}$ always reported alongside $\mathcal{S}_7$). |

**Calibration & Convergence Verification (running +1 step beyond fiducial $N_{\rm MC} = 20{,}000 \to 80{,}000$; $N_{{\rm grid},f} = 400 \to 1600$):**
Across all 43 stored subset/baseline/X-ray checks (and 88 total tracked MI evaluations including the $T_{\rm eff}$ Catch-22 sweep), $\mathbb{E}[P(\mathrm{SMS}\mid \mathbf{x})] \in [0.4972, 0.5035]$ and plug-in vs proper log-loss MI agree to $\le 0.0095$ bits at $N_{\rm MC} = 20{,}000$ and $\le 0.0017$ bits at $N_{\rm MC} = 80{,}000$:

| $N_{\rm MC}$ | $\mathcal{S}_1$ MI (bits) | $\mathcal{S}_6$ fid MI (bits) | $\mathcal{S}_6$ opt MI (bits) | $\mathcal{S}_6$ opt $\mathbb{E}[p_{\rm SMS}]$ | $N_{{\rm grid},f}$ | `Spec62` $\alpha_v=1.0$ $f_{95}$ | `Spec62` $\alpha_v=0.8$ $f_{95}$ | `Spec62` $\tau_e=2$ $f_{95}$ |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 4,000 | 0.9778 | 0.9926 | 0.6023 | 0.4977 | 100 | 0.1688 | 0.1007 | 0.3810 |
| **20,000 (Fid)** | **0.9807** | **0.9952** | **0.6102** | **0.4999** | **400 (Fid)** | **0.1685** | **0.1006** | **0.3808** |
| **80,000 (+1)** | **0.9808** | **0.9948** | **0.6101** | **0.5000** | **1600 (+1)** | **0.1685** | **0.1006** | **0.3808** |

### 7.2 Quantitative Observable Degeneracy Map (Single-Feature Baselines & $\mathcal{S}_1 \ldots \mathcal{S}_7$)
Mutual Information $I(M; \mathcal{S}_k)$ (max $= 1.000$ bit), tie-aware Bayes ROC AUC, and Degenerate/Ambiguous Fraction ($0.10 < P(\mathrm{SMS}\mid \mathbf{x}) < 0.90$ at 50/50 prior):

**Single-Feature Physics-Derived Baselines (`BH*` vs `SMS-Fe`):**

| Single Observable (Source Module & Assumptions) | MI (bits) | ROC AUC | Deg. Frac. | Key Physical Interpretation |
| :--- | :---: | :---: | :---: | :--- |
| X-ray only — **Module 3 spherical dense ($f_{\rm cov}=1.0$)** | **0.002** | 0.502 | **0.998** | $p_{\rm det}^{\rm BH*}=0.52\%$ vs $0.10\%$ XRB: completely degenerate |
| X-ray only — Module 3 spherical thin-to-full ($f_{\rm cov}=1.0$) | 0.069 | 0.568 | 0.931 | $p_{\rm det}^{\rm BH*}=13.7\%$ from $\log N_H \lesssim 24.8$ tail |
| X-ray only — External partial covering ($f_{\rm cov}=0.95 / 0.92$) | 0.027 / 0.042 | 0.529 / 0.543 | 0.970 / 0.956 | $p_{\rm det}^{\rm BH*}=5.9\% / 8.8\%$: reflects assumed uncovered fraction |
| $D_B$ only — **Module 1 RT** ($7000\,$K / cooled $5700\,$K) | **0.144 / 0.070** | 0.727 / 0.671 | **0.937 / 1.000** | Overwhelmingly degenerate across both models |
| $D_B$ + spherical X-ray (Modules 1 & 3) | 0.148 | 0.740 | 0.931 | Still overwhelmingly degenerate |
| $L_{\rm BB}$ only (Module 4 GR ceiling, matched base) | 0.058 | 0.620 | 0.967 | High-$L$ tail separates, bulk overlaps |
| $\mathrm{FWHM}$ only — Modules 1+2 phot-ES ($\alpha_v=1.0$) / **ext-ES $\tau_e=2$** | 0.082 / **0.002** | 0.688 / 0.522 | 0.988 / **1.000** | External $\tau_e=2$ scattering erases 1D FWHM separation |
| $L_{\rm H\alpha}/L_{\rm BB}$ only — Module 2 BalC ($7000\,$K / opt. $5700\,$K+$0.3\,$dex) | 0.379 / 0.019 | 0.881 / 0.581 | 0.668 / 0.999 | Breaks degeneracy unless $+0.3\,$dex mechanical heating added |
| $\mathrm{O\,I}\,\lambda 8446$ only — Module 2 Bowen fid. / opt. 10% mech. | 0.378 / 0.213 | 0.799 / 0.753 | 0.696 / 1.000 | Detections exclude pure radiative SMS; non-det. ambiguous |
| $T_{\rm BB}$ only — **Module 1 RT** ($7000\,$K / cooled $5700\,$K) | **0.981 / 0.509** | 1.000 / 0.925 | **0.012 / 0.543** | Strongest single continuum separator ($T_{\rm BB}^{\rm RT} \approx 9\text{–}9.8\,$kK at $7\,$kK) |

**Robustness checks on Module 1–3 likelihoods (metallicity, X-ray depth, and Fe line blanketing):**
- *X-ray metallicity & threshold sensitivity (Module 3 spherical dense BH\*, $f_{\rm cov}=1.0$):* Across two orders of magnitude in metallicity ($Z = 0.01, 0.10, 1.0\,Z_\odot$) and both deep ($\Delta\log L_X = -1.2$) and shallower ($-0.6$) Chandra thresholds, spherical dense BH\* envelopes remain $>98\%$ degenerate with SMSs: $p_{\rm det}^{\rm BH*} = 3.85\%$ ($\mathrm{MI}=0.018$ bits) at $Z=0.01, -1.2\,$dex; $0.46\%$ ($0.002$ bits) at $Z=0.01, -0.6\,$dex; $0.49\%$ ($0.002$ bits) at $Z=0.1, -1.2\,$dex; $0.03\%$ ($0.0003$ bits) at $Z=0.1, -0.6\,$dex; and $0.00\%$ ($\le 0.0005$ bits) at $Z=1.0\,Z_\odot$.
- *Fe line-blanketing sensitivity on Module 1 continuum-only $T_{\rm BB}^{\rm RT}$:* Replacing Module 1's continuum-only optical color temperature $T_{\rm BB}^{\rm RT}$ with bolometric $T_{\rm eff}$ (representing maximal Fe-group UV/optical line blanketing eliminating the Balmer–Paschen opacity trough) changes MI by $\le 0.023$ bits across all subsets: $T$-only shifts $0.980 \to 0.966$ (fiducial) and $0.506 \to 0.505$ (optimistic cooled $5700\,$K); $\mathcal{S}_1$ shifts $0.981 \to 0.968$ (fid.) and $0.551 \to 0.534$ (opt.); $\mathcal{S}_6$ shifts $0.995 \to 0.989$ (fid.) and $0.605 \to 0.582$ (opt.); $\mathcal{S}_7$ shifts $0.997 \to 0.993$ (fid.) and $0.684 \to 0.666$ (opt.).
- *Stochastic host-UV V-shape dilution on Module 1 $D_B$:* Adding object-to-object host UV continuum dilution ($f_{\rm UV,host} \sim \mathcal{U}(0, 0.05)$, $\mathcal{U}(0, 0.15)$, and $\mathrm{Log}\mathcal{U}(0.005, 0.25)$) shifts median $D_B$ downward (`BH*` $4.76 \to 3.76\text{–}4.36$, `SMS-Fe` $8.11 \to 5.28\text{–}6.88$) and degrades $D_B$-only MI monotonically from $0.148 \to 0.146 \to 0.133 \to 0.122$ bits (fiducial $7000\,$K) and $0.073 \to 0.072 \to 0.067 \to 0.062$ bits (cooled $5700\,$K), reinforcing Balmer-break degeneracy.

**Joint Observable Hierarchy ($\mathcal{S}_1 \ldots \mathcal{S}_7$, Modules 1–4 coupled):**

| Observable Subset | `BH*` vs `SMS-Fe` (Fiducial) MI / AUC / Deg. | `BH*` vs `SMS-Fe` (Optimistic + ext. $\tau_e=2$\*) MI / AUC / Deg. | `BH*` vs `SMS-Acc` (Pop III) MI / AUC / Deg. | Physical Diagnostic Verdict |
| :--- | :---: | :---: | :---: | :--- |
| $\mathcal{S}_1$: $\{T_{\rm BB}^{\rm RT}, D_B^{\rm RT}\}$ | 0.980 / 1.000 / 0.013 | 0.541 / 0.935 / 0.477 | 0.323 / 0.842 / 0.739 | Separates $7000\,$K `SMS-Fe`, partial overlap vs cooled/Hayashi |
| $\mathcal{S}_2$: $\{T_{\rm BB}^{\rm RT}, D_B^{\rm RT}, L_X\}$ | 0.980 / 1.000 / 0.013 | 0.542 / 0.937 / 0.477 | 0.325 / 0.849 / 0.737 | Spherical X-ray limits add $\le 0.002$ bits |
| $\mathcal{S}_3$: $\{L_{\rm BB}, T_{\rm BB}^{\rm RT}, D_B^{\rm RT}\}$ | 0.981 / 1.000 / 0.012 | 0.550 / 0.939 / 0.466 | 0.803 / 0.986 / 0.168 | GR + $t_{\rm det}(L)$ breaks `SMS-Acc` |
| $\mathcal{S}_4$: $\mathcal{S}_3 + \mathrm{FWHM}$ | 0.984 / 1.000 / 0.010 | 0.563 / 0.944 / 0.451 | 0.896 / 0.996 / 0.089 | External $\tau_e=2$ scattering mutes $\Delta\mathrm{MI}$ ($+0.013$ bits) |
| $\mathcal{S}_5$: $\mathcal{S}_3 + L_{\rm H\alpha}/L_{\rm BB}$ | 0.993 / 1.000 / 0.005 | 0.604 / 0.954 / 0.398 | 0.977 / 1.000 / 0.017 | Coupled $T_{\rm BB}$–H$\alpha$ Catch-22 breaks degeneracy |
| $\mathcal{S}_6$: Full Opt. Spec. + X-ray | **0.995 / 1.000 / 0.003** | **0.612 / 0.954 / 0.389** | **0.987 / 1.000 / 0.010** | **Strongly separable** |
| $\mathcal{S}_7$: $\mathcal{S}_6 + \mathrm{O\,I}\,\lambda 8446$ | **0.997 / 1.000 / 0.002** | **0.682 / 0.970 / 0.310** | **0.991 / 1.000 / 0.007** | **Decisive separation** |

*\*Optimistic `SMS-Fe` relaxes five constraints simultaneously: NLTE cooling to $T_{\rm eff} = 5700\pm 550\,$K, differential-rotation GR boost ($+0.25\,$dex), Module 2 external ionized electron-scattering shell ($\tau_e = 2.0$ backlit at $T_e = T_{\rm eff}$ convolved with $\alpha_v = 1.0\,v_{\rm esc}$), $+0.30\,$dex extra mechanical H$\alpha$ heating above the 100% Balmer-continuum thermodynamic ceiling, and an assumed $10\%$ non-radiative mechanical $\mathrm{O\,I}\,\lambda 8446$ rate.*

**Continuous $T_{\rm eff}$ Catch-22 Trade-Off Curve (`BH*` vs `SMS-Fe`, $N_{\rm MC} = 20{,}000$ — No Radiative Temperature Sweet Spot):**
To test whether cooling `SMS-Fe` to an arbitrary photospheric temperature $\mu_{T_{\rm eff}} \in [4.7, 7.0]\,$kK can simultaneously evade continuum and line diagnostics, we sweep $\mu_{T_{\rm eff}}$ across all three Balmer-line heating regimes:

| `SMS-Fe` $\mu_{T_{\rm eff}}$ (kK) | $T_{\rm BB}$ MI (bits) | $L_{\rm H\alpha}/L_{\rm BB}$ MI (Case B) | $\mathrm{FWHM}$ MI (phot-ES) | Radiative Case B + phot-ES ($\mathcal{S}_6 / \mathcal{S}_7$) | 100% Thermo Max + diff-rot GR + ext $\tau_e=2$ + 10% $\mathrm{O\,I}$ ($\mathcal{S}_6 / \mathcal{S}_7$) | Mech $+0.30\,$dex + diff-rot GR + ext $\tau_e=2$ + 10% $\mathrm{O\,I}$ ($\mathcal{S}_6 / \mathcal{S}_7$) |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **7.0** | 0.979 | 0.382 | 0.080 | **0.995 / 0.997** | **0.976 / 0.980** | **0.975 / 0.978** |
| **6.2** | 0.811 | 0.587 | 0.151 | **0.969 / 0.980** | **0.854 / 0.881** | **0.811 / 0.842** |
| **5.7** | 0.549 | 0.719 | 0.202 | **0.950 / 0.967** | **0.740 / 0.789** | **0.613 / 0.691** |
| **5.0** | 0.177 | 0.876 | 0.284 | **0.949 / 0.966** | **0.660 / 0.731** | **0.430 / 0.541** |
| **4.7** | 0.149 | 0.919 | 0.311 | **0.960 / 0.975** | **0.698 / 0.758** | **0.446 / 0.555** |

Cooling `SMS-Fe` from $7.0 \to 4.7\,$kK erases $T_{\rm BB}$ separation ($0.979 \to 0.149$ bits) **only** at the cost of driving $L_{\rm H\alpha}/L_{\rm BB}$ separation up from $0.382 \to 0.919$ bits (and FWHM from $0.080 \to 0.311$ bits). Thus no radiative temperature sweet spot exists ($\mathcal{S}_6 \ge 0.949, \mathcal{S}_7 \ge 0.966$ under Case B; $\mathcal{S}_6 \ge 0.660, \mathcal{S}_7 \ge 0.731$ even at the 100%-photon thermodynamic ceiling + diff-rot GR + external $\tau_e=2$ scattering + 10% $\mathrm{O\,I}$, where moreover §4.3 shows a $5.0\,$kK $\tau_e=2$ wind evaporates in $0.138\,$Myr). Only invoking $+0.30\,$dex non-radiative mechanical heating *on top of* cool $5.0\,$kK photospheres, external $\tau_e=2$ scattering, and differential rotation lowers $\mathcal{S}_6 / \mathcal{S}_7$ to $0.430 / 0.541$ bits.

### 7.3 Real-Catalog Hierarchical Mixture Posteriors & Complete `Spec62` Sensitivity Matrix
All posteriors below are evaluated strictly on **real published JWST + Chandra LRD catalogs** (no synthetic mocks). On `Spec62`, we report BOTH BH\*-matched width scatter ($\sigma_f = 0.22$, primary—preventing an artificial peak-density bonus over `BH*`'s $\sigma_f = 0.22$) and narrow SMS width scatter ($\sigma_f = 0.15$, sensitivity):

**Table A — Real-Catalog Headline Mixture Bounds (Matched $\sigma_f = 0.22$, Coupled Modules 1–4):**

| Real Observed Catalog | Model / Observables | $f_{\rm SMS}$ Median | $f_{\rm SMS}$ 95% Upper Bound | $\ln\mathrm{BF}(\text{pure BH}^*/\text{pure SMS})$ |
| :--- | :--- | :---: | :---: | :---: |
| **`Spec62` ($N=62$ unique broad-line LRDs)** | `SMS-Fe` $7000\,$K rigid GR ($L_{\rm BB}$ only) | $0.126$ | **$0.379$** | $+90.1$ |
| **`Spec62` ($N=62$)** | `SMS-Fe` $7000\,$K diff-rot GR ($L_{\rm BB}$ only) | $0.156$ | **$0.485$** | $+70.7$ |
| **`Spec62` ($N=62$)** | `SMS-Fe` $7000\,$K rigid GR, phot-ES, $\alpha_v = 0.8$ ($L_{\rm BB}+\mathrm{FWHM}$) | $0.024$ | **$0.101$** | $+129.6$ |
| **`Spec62` ($N=62$)** | `SMS-Fe` $7000\,$K rigid GR, phot-ES, **$\alpha_v = 1.0$** ($L_{\rm BB}+\mathrm{FWHM}$ [+ 21 Chandra]) | $0.043$ | **$0.169$** ($0.169$) | $+107.2$ |
| **`Spec62` ($N=62$)** | `SMS-Fe` $7000\,$K rigid GR, phot-ES, $\alpha_v = 1.2 / 1.5$ ($L_{\rm BB}+\mathrm{FWHM}$) | $0.077 / 0.124$ | **$0.269 / 0.363$** | $+97.2 / +94.9$ |
| **`Spec62` ($N=62$, Case B $\mathrm{H\alpha/H\beta}=2.86$)** | `SMS-Fe` $7000\,$K rigid GR, phot-ES, $\alpha_v = 1.0$ | $0.053$ | **$0.206$** | $+49.1$ |
| **`Spec62` ($N=62$)** | `SMS-Fe` $7000\,$K rigid GR, **ext-ES $\tau_e=2$ / thick refl.** ($\alpha_v=1.0$) | $0.131 / 0.141$ | **$0.381 / 0.398$** | $+92.4 / +90.8$ |
| **`Spec62` ($N=62$)** | `SMS-Fe` cooled $5700\,$K diff-rot GR, phot-ES / **ext-ES $\tau_e=2$** ($\alpha_v=1.0$) | $0.025 / 0.178$ | **$0.103 / 0.502$** | $+113.7 / +70.0$ |
| **`Spec62` ($N=62$)** | `SMS-Fe` hot $7000\,$K diff-rot GR, **ext-ES $\tau_e=2$** ($\alpha_v=1.0$) | $0.160$ | **$0.464$** | $+73.0$ |
| **`Spec62` ($N=62$)** | `SMS-Acc` ($L_{\rm BB}$ only) | $0.092$ | **$0.198$** | $+444.0$ |
| **`Spec62` ($N=62$)** | `SMS-Acc` phot-ES ($\alpha_v=0.8 / 1.0$) / **ext-ES $\tau_e=2$** | $0.015 / 0.019 / 0.084$ | **$0.061 / 0.078 / 0.189$** | $+497.4 / +480.1 / +460.3$ |
| **Kocevski+24 ($N=341$ real phot. LRDs)** | `SMS-Fe` matched base (shifted base sens.), $L_{\rm BB,5000}$ | $0.333$ ($0.137$) | **$0.511$** ($0.249$) | $+109.3$ ($+207.1$) |
| **Akins+24 ($N=434$ real phot. LRDs)** | `SMS-Fe` matched base (shifted base sens.), $L_{\rm BB,5000}$ | $0.067$ ($0.010$) | **$0.201$** ($0.041$) | $+374.3$ ($+549.5$) |
| **Kocevski+24 / Akins+24 ($L_{\rm BB,5000}$ only)** | `SMS-Acc` ($t_{\rm det}$-weighted) | $0.018 / 0.002$ | **$0.047 / 0.008$** | $+1620 / +2904$ |

**Table B — Full `Spec62` `SMS-Fe` Sensitivity Matrix (Line Width, Module 2 Scattering, Scatter Match & Non-Circular Luminosity Calibration):**

| `Spec62` `SMS-Fe` Scenario (Luminosity Calibration \| Model \| Line Broadening) | Matched $\sigma_f = 0.22$: $f_{\rm med}$ / **$f_{95}$** ($\ln\mathrm{BF}$) | Narrow $\sigma_f = 0.15$: $f_{\rm med}$ / **$f_{95}$** ($\ln\mathrm{BF}$) |
| :--- | :---: | :---: |
| Emp. $L_{\rm BB}$ \| $7000\,$K rigid \| no-ES, $\alpha_v = 0.8 / 1.0 / 1.2 / 1.5$ | 0.021–0.119 / **0.090, 0.146, 0.238, 0.353** (+138 to +95) | 0.017–0.364 / **0.073, 0.143, 0.357, 0.583** (+187 to +96) |
| Emp. $L_{\rm BB}$ \| $7000\,$K rigid \| phot-ES ($\tau_{e,\rm phot}$), $\alpha_v = 0.8 / 1.0 / 1.2 / 1.5$ | 0.024–0.124 / **0.101, 0.169, 0.269, 0.363** (+130 to +95) | 0.020–0.374 / **0.084, 0.186, 0.431, 0.592** (+167 to +96) |
| Emp. $L_{\rm BB}$ \| $7000\,$K rigid \| ext-ES $\tau_e = 1 / 2 / 3$ ($\alpha_v=1.0$) | 0.098, 0.131, 0.051 / **0.315, 0.381, 0.189** (+94, +92, +112) | 0.282, 0.348, 0.046 / **0.515, 0.584, 0.171** (+93, +91, +132) |
| Emp. $L_{\rm BB}$ \| $7000\,$K rigid \| thick refl. / ext-ES $\tau_e=2$ ($10^4\,$K) | 0.141 / 0.112 / **0.398 / 0.345** (+91 / +96) | 0.378 / 0.257 / **0.610 / 0.507** (+87 / +98) |
| Emp. $L_{\rm BB}$ \| $5700\,$K / $7000\,$K diff-rot GR \| ext-ES $\tau_e = 2$ ($\alpha_v=1.0$) | 0.178 / 0.160 / **0.502 / 0.464** (+70 / +73) | 0.516 / 0.454 / **0.738 / 0.689** (+65 / +72) |
| **Non-circular $L_{\rm H\alpha}/L_{\rm BB}=0.035$** \| $7000\,$K rigid \| phot-ES $\alpha_v = 0.8\text{–}1.5$ | 0.046–0.151 / **0.157, 0.245, 0.304, 0.322** (+184 to +166) | 0.043–0.222 / **0.147, 0.299, 0.392, 0.388** (+202 to +165) |
| **Non-circular $L_{\rm H\alpha}/L_{\rm BB}=0.035$** \| $7000\,$K rigid / diffGR \| ext-ES $\tau_e=2$ | 0.141 / 0.148 / **0.309 / 0.339** (+170 / +110) | 0.169 / 0.200 / **0.343 / 0.400** (+174 / +114) |
| **Non-circular $L_{\rm H\alpha}/L_{\rm BB}=0.020$** \| $7000\,$K rigid \| phot-ES $\alpha_v = 0.8\text{–}1.2$ | 0.070–0.122 / **0.184, 0.234, 0.256** (+388 to +381) | 0.079–0.152 / **0.192, 0.267, 0.288** (+395 to +380) |
| **Non-circular $L_{\rm H\alpha}/L_{\rm BB}=0.020$** \| rigid $7\,$kK / diffGR $5.7\,$kK \| ext-ES $\tau_e=2$ | 0.109 / 0.136 / **0.236 / 0.282** (+391 / +189) | 0.100 / 0.164 / **0.224 / 0.316** (+402 / +188) |

*Key physical lessons from Table B:* (1) With narrow SMS scatter ($\sigma_f = 0.15 < 0.22$), once the SMS mean FWHM approaches the observed `Spec62` median ($2155\,\mathrm{km\,s^{-1}}$, e.g. at $\alpha_v \ge 1.2$ or external $\tau_e = 2$), `SMS-Fe` receives a spurious narrower-Gaussian peak bonus over `BH*`, pushing $f_{95}$ ($0.58\text{–}0.74$) above the luminosity-only GR limit ($0.379\text{–}0.485$). Matching $\sigma_f = 0.22$ removes that artifact, cleanly bounding all kinematic/scattering models by the GR luminosity ceiling ($0.36\text{–}0.40$ rigid GR, $0.46\text{–}0.50$ diff-rot GR). (2) Under fixed-ratio non-circular SMS Balmer-continuum luminosity calibrations ($L_{\rm H\alpha}/L_{\rm BB} = 0.035$ or $0.020$), `Spec62` bounds `SMS-Fe` to **$f_{95} = 0.16\text{–}0.34$** (matched $\sigma_f = 0.22$; $0.15\text{–}0.40$ at $\sigma_f = 0.15$) *even with* $\alpha_v = 1.5$ or external $\tau_e = 2$ electron scattering, because lower stellar H$\alpha$ efficiency demands higher $L_{\rm BB}$ and drives more sources above the GR ceiling ($\ln\mathrm{BF} = +110$ to $+402$).

**Table C — Strictly Non-Circular Marginalized Observable-Space $(\log L_{\rm H\alpha}, \log\mathrm{FWHM})$ Inference on `Spec62` ($N=62$) & H$\alpha$-Only Subsample `Ha42` ($N=42$, Excluding Taylor+26 H$\beta$):**
Integrating out latent $(\log L_{\rm BB}, T_{\rm eff})$ directly under each model's own Balmer-continuum physics (zero circularity—never applying the observed LRD $L_{\rm H\alpha}\text{–}L_{\rm BB}$ relation to stars; matched $\sigma_f = 0.22$):

| Observable-Space $(L_{\rm H\alpha}, \mathrm{FWHM})$ Model | `Spec62` ($N=62$): $f_{\rm med}$ / **$f_{95}$** ($\ln\mathrm{BF}$) | `Ha42` (H$\alpha$-only, $N=42$): $f_{\rm med}$ / **$f_{95}$** ($\ln\mathrm{BF}$) |
| :--- | :---: | :---: |
| `SMS-Fe` $7000\,$K rigid \| Case B $-0.15\,$dex \| phot-ES $\alpha_v = 0.8 / 1.0 / 1.5$ | 0.044–0.097 / **0.151, 0.212, 0.251** (+89, +74, +74) | 0.147–0.302 / **0.355, 0.496, 0.533** (+31, +22, +25) |
| `SMS-Fe` $7000\,$K rigid \| Case B $-0.15\,$dex \| ext-ES $\tau_e = 2$ ($\alpha_v=1.0$) | 0.087 / **0.234** (+75.0) | 0.266 / **0.496** (+27.0) |
| `SMS-Fe` $7000\,$K rigid \| Case B 100% \| phot-ES / ext-ES $\tau_e = 2$ | 0.074 / 0.113 / **0.227 / 0.296** (+48.9 / +45.0) | 0.282 / 0.343 / **0.553 / 0.603** (+12.7 / +13.8) |
| `SMS-Fe` $7000\,$K diff-rot GR \| Case B 100% \| ext-ES $\tau_e = 2$ | 0.125 / **0.336** (+28.9) | 0.342 / **0.629** (+9.1) |
| `SMS-Fe` $5700\,$K diffGR / $7000\,$K rigid \| 100% thermo max \| ext-ES $\tau_e = 2$ | 0.168 / 0.261 / **0.410 / 0.640** (+18.4 / +6.4) | 0.460 / 0.386 / **0.759 / 0.818** (+2.3 / +2.1) |
| `SMS-Fe` $5700\,$K diffGR \| thermo max $+0.30\,$dex mech. \| ext-ES $\tau_e = 2$ | 0.523 / **0.932** ($-0.2$) | 0.566 / **0.949** ($-0.7$) |
| `SMS-Acc` Pop III \| Case B $-0.15$ phot-ES / thermo max ext-ES $\tau_e=2$ | 0.013 / 0.025 / **0.055 / 0.088** (+287 / +161) | 0.021 / 0.049 / **0.085 / 0.153** (+160 / +88) |

Under radiative Case-B Balmer-continuum physics, strictly non-circular $(L_{\rm H\alpha}, \mathrm{FWHM})$ inference bounds `SMS-Fe` to **$f_{95} = 0.151\text{–}0.336$** on `Spec62` ($\ln\mathrm{BF} = +28.9$ to $+89.2$; $0.355\text{–}0.629$ on the narrower-luminosity H$\alpha$-only `Ha42` subsample, $\ln\mathrm{BF} = +9.1$ to $+30.8$) and `SMS-Acc` to **$0.055\text{–}0.088$**. Only when non-radiative mechanical heating ($+0.30\,$dex above the 100% thermodynamic Balmer-continuum ceiling), external $\tau_e = 2$ scattering, and differential rotation are assumed simultaneously does $(L_{\rm H\alpha}, \mathrm{FWHM})$ alone cease to separate `SMS-Fe` from `BH*` ($f_{95} = 0.932, \ln\mathrm{BF} = -0.2$), demonstrating why multi-observable $T_{\rm BB}$ + $L_{\rm H\alpha}/L_{\rm BB}$ + $\mathrm{O\,I}\,\lambda 8446$ spectra are essential.

**Table D — Free-`BH*` 4-Parameter Profile Likelihood (Zero Fixed `BH*` Parameters) & Jeffreys Prior Sensitivity on `Spec62`:**
To test whether `Spec62` upper bounds depend on the fixed `BH*` Gaussian parameters $(\mu_L, \sigma_L, \mu_F, \sigma_F)$ or the flat prior on $f_{\rm SMS}$, we optimize all four `BH*` parameters freely at every $f_{\rm SMS}$ (verified identical to $10^{-4}$ across Nelder–Mead and Powell) and also evaluate a Jeffreys $\mathrm{Beta}(0.5, 0.5)$ prior and empirical-moment `BH*`:

| `Spec62` `SMS-Fe` Scenario (Matched $\sigma_f = 0.22$) | Fixed `BH*` (Flat): $f_{\rm med}$ / **$f_{95}$** | Fixed `BH*` (Jeffreys): $f_{\rm med}$ / **$f_{95}$** | Emp.-Moment `BH*`: $f_{\rm med}$ / **$f_{95}$** | **Free 4-Param `BH*` Profile**: $f_{\rm med}$ / **$f_{95}$** ($\ln\mathrm{BF}_{\rm prof}$) |
| :--- | :---: | :---: | :---: | :---: |
| Emp. $L_{\rm BB}$ \| phot-ES $\alpha_v = 0.8$ (rigid) | 0.024 / **0.101** | 0.006 / **0.063** | 0.026 / **0.105** | 0.027 / **0.110** ($+139.8$) |
| Emp. $L_{\rm BB}$ \| phot-ES $\alpha_v = 1.0$ (rigid) | 0.043 / **0.169** | 0.012 / **0.113** | 0.040 / **0.157** | 0.043 / **0.171** ($+117.4$) |
| Emp. $L_{\rm BB}$ \| phot-ES $\alpha_v = 1.5$ (rigid) | 0.124 / **0.363** | 0.052 / **0.299** | 0.081 / **0.270** | 0.095 / **0.322** ($+105.1$) |
| Emp. $L_{\rm BB}$ \| ext-ES $\tau_e = 2$ (rigid) | 0.131 / **0.381** | 0.055 / **0.316** | 0.081 / **0.274** | 0.097 / **0.332** ($+102.6$) |
| Emp. $L_{\rm BB}$ \| ext-ES $\tau_e = 2$ (diff-rot GR) | 0.160 / **0.464** | 0.069 / **0.394** | 0.090 / **0.306** | 0.102 / **0.350** ($+83.2$) |
| Non-circ. $(L_{\rm H\alpha}, \mathrm{FWHM})$ \| Case B $-0.15$ \| phot-ES $\alpha_v = 0.8$ | 0.044 / **0.151** | — | — | 0.052 / **0.178** ($+96.0$) |
| Non-circ. $(L_{\rm H\alpha}, \mathrm{FWHM})$ \| Case B $-0.15$ \| phot-ES $\alpha_v = 1.0$ | 0.075 / **0.212** | — | — | 0.098 / **0.269** ($+81.0$) |
| Non-circ. $(L_{\rm H\alpha}, \mathrm{FWHM})$ \| Case B $-0.15$ \| ext-ES $\tau_e = 2$ | 0.087 / **0.234** | — | — | 0.116 / **0.302** ($+81.8$) |
| Non-circ. $(L_{\rm H\alpha}, \mathrm{FWHM})$ \| Case B 100% \| diff-rot GR + $\tau_e = 2$ | 0.125 / **0.336** | — | — | 0.137 / **0.380** ($+35.8$) |
| Non-circ. $(L_{\rm H\alpha}, \mathrm{FWHM})$ \| Thermo max \| rigid + $\tau_e = 2$ | 0.261 / **0.640** | — | — | 0.166 / **0.531** ($+13.3$) |

Freeing all four `BH*` parameters confirms every bound: empirical $L_{\rm BB}+\mathrm{FWHM}$ tightens at high $\alpha_v/\tau_e$ from $0.36\text{–}0.46$ down to **$0.322\text{–}0.350$** (overall $0.110\text{–}0.350$), and strictly non-circular radiative Case-B $(L_{\rm H\alpha}, \mathrm{FWHM})$ gives **$0.178\text{–}0.380$** ($\ln\mathrm{BF} = +35.8$ to $+96.0$). Jeffreys $\mathrm{Beta}(0.5, 0.5)$ tightens all bounds further ($0.063\text{–}0.394$).

**Leave-One-Survey-Out Jackknife, 2D Energy-Distance PPC, & Bootstrap Uncertainty on `Spec62`:**
Dropping each of the four surveys in turn confirms that pure `SMS-Fe` is rejected decisively across every subset (matched $\sigma_f = 0.22$, rigid GR $7000\,$K): dropping `Lyon+26` ($N=58$) gives $f_{95} = 0.197$ ($\ln\mathrm{BF}=+101.8$, phot-ES $\alpha_v=1.0$) / $0.529$ ($+82.2$, ext-ES $\tau_e=2$); dropping `Taylor+24_LRD` ($N=41$) gives $0.165$ ($+93.4$) / $0.356$ ($+80.1$); dropping `Yue+24` ($N=45$) gives $0.193$ ($+99.4$) / $0.268$ ($+97.4$); and dropping the high-luminosity $z>7$ `Taylor+26` H$\beta$ sample ($N=42$) relaxes $f_{95}$ to $0.368$ ($\ln\mathrm{BF}=+27.1$) / $0.679$ ($+17.6$), showing transparently that `Taylor+26` carries the sharpest high-$L$ GR leverage while the remaining H$\alpha$-only surveys still rule out pure `SMS-Fe`. Two-sample KS posterior predictive checks against `Spec62` pass cleanly for pure `BH*` ($\log L_{\rm BB}$: $D=0.133, p=0.202$; $\log\mathrm{FWHM}$: $D=0.154, p=0.097$), whereas pure `SMS-Fe` fails both marginals ($\log L_{\rm BB}$: $D=0.252, p=5.74\times 10^{-4}$; $\log\mathrm{FWHM}$: $D=0.417, p=2.84\times 10^{-10}$ phot-ES and $D=0.188, p=0.0213$ ext-ES $\tau_e=2$). A non-parametric 2D bivariate energy-distance test (Székely & Rizzo 2013, 400 null draws) likewise rejects every pure `SMS-Fe` model ($E_{\rm 2D} = 0.659, p < 0.0025$ phot-ES $\alpha_v=1.0$; $E_{\rm 2D} = 0.159, p = 0.0025$ ext-ES $\tau_e=2$ rigid GR; $E_{\rm 2D} = 0.124, p < 0.0025$ ext-ES $\tau_e=2$ diff-rot GR; vs $E_{\rm 2D} = 0.068, p = 0.030$ for uncorrelated diagonal pure `BH*`). Finite-sample 500-draw bootstrap resamples of `Spec62` confirm unbiased point estimates and quantify sample variance: `phot-ES a=0.8` $0.100\,[0.089, 0.113]$, `phot-ES a=1.0` $0.166\,[0.137, 0.213]$, `phot-ES a=1.5` $0.365\,[0.265, 0.508]$, `ext-ES tau=2` (rigid) $0.381\,[0.281, 0.527]$, and `ext-ES tau=2` (diff-rot GR) $0.461\,[0.343, 0.657]$.

**Table E — Self-Consistent Dust-Reddened `SMS-Fe` ($7000\,$K) Catch-22 Check (Testing the Dust-Free $A_V = 0$ Assumption):**
To test whether modest dust reddening can rescue hot $7000\,$K `SMS-Fe` (intrinsic Module 1 optical color $T_{\rm BB}^{\rm RT} = 8926.5\,$K at $b_2=1$) by reddening its continuum down to observed LRD temperatures ($4500\text{–}5100\,$K), we apply exact SMC ($R_V = 2.74$) and Calzetti ($R_V = 4.05$) extinction curves directly to Module 1's emergent `SMS-Fe` spectrum and propagate the corresponding H$\alpha$ dereddening boost $\Delta\log L = +0.4\,A(6563\,\text{\AA})$ into `Spec62`:

| Dust Law & $A_V$ (mag) | Reddened $T_{\rm BB}^{\rm obs}$ (K) | Reddened $D_B^{\rm obs}$ | $\Delta\log L_{\rm H\alpha}$ (dex) | Case-B $\mathrm{H\alpha/H\beta}$ | `Spec62` $>L_{\rm GR}(\eta_{\max}/2)$ / $>L_{\rm GR}(\eta_{\max})$ | `phot-ES` $\alpha_v=1.0$ $f_{95}$ ($\ln\mathrm{BF}$) | `diff-rot GR + ext-ES` $\tau_e=2$ $f_{95}$ ($\ln\mathrm{BF}$) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| Dust-free ($A_V = 0.0$) | $8926.5$ | $5.75$ | $+0.000$ | $2.86$ | $33.9\%$ / $9.7\%$ | $0.169$ ($+107.2$) | **$0.464$** ($+73.0$) |
| SMC ($R_V=2.74$), $A_V = 1.0$ | $6313.8$ | $7.22$ | $+0.324$ | $3.95$ | $51.6\%$ / $29.0\%$ | $0.238$ ($+267.2$) | **$0.305$** ($+109.5$) |
| SMC ($R_V=2.74$), $A_V = 2.0$ | $4942.6$ | $9.06$ | $+0.647$ | $5.46$ | $67.7\%$ / $50.0\%$ | $0.279$ ($+718.8$) | **$0.237$** ($+304.5$) |
| SMC ($R_V=2.74$), $A_V = 2.5$ | $4468.0$ | $10.16$ | $+0.809$ | $6.41$ | $79.0\%$ / $53.2\%$ | $0.281$ ($+990.2$) | **$0.216$** ($+489.8$) |
| Calzetti ($R_V=4.05$), $A_V = 1.0$ | $6435.4$ | $6.65$ | $+0.328$ | $3.82$ | $51.6\%$ / $29.0\%$ | $0.239$ ($+268.6$) | **$0.304$** ($+110.5$) |
| Calzetti ($R_V=4.05$), $A_V = 2.0$ | $5086.5$ | $7.69$ | $+0.657$ | $5.10$ | $67.7\%$ / $50.0\%$ | $0.279$ ($+767.4$) | **$0.236$** ($+308.7$) |
| Calzetti ($R_V=4.05$), $A_V = 2.5$ | $4613.3$ | $8.28$ | $+0.821$ | $5.90$ | $79.0\%$ / $54.8\%$ | $0.281$ ($+998.5$) | **$0.215$** ($+500.0$) |

Reddening a $7000\,$K `SMS-Fe` spectrum to observed LRD colors ($4500\text{–}5100\,$K) requires $A_V = 2.0\text{–}2.5\,$mag under either law, boosting intrinsic luminosities by $+0.65\text{–}0.82\,$dex, driving **$50.0\text{–}54.8\%$** of `Spec62` above the rigid mass-shedding GR limit ($4.48\times 10^{44}\,\mathrm{erg\,s^{-1}}$), and tightening the diff-rot GR + external $\tau_e=2$ upper bound monotonically from **$0.464 \to 0.215\text{–}0.237$** ($\ln\mathrm{BF} = +305$ to $+500$; phot-ES $\ln\mathrm{BF} = +719$ to $+999$). Thus the dust-free ($A_V = 0$) baseline is **conservative** (most favorable to the `SMS-Fe` upper ceiling), and dust reddening cannot rescue hot `SMS-Fe`.

### 7.4 Benchmark Individual LRD Scorecards

| Benchmark LRD | $z$ | $D_B$ | $T_{\rm eff}$ (K) | $\log L_{\rm BB}$ | $\mathrm{FWHM}$ ($\mathrm{km\,s^{-1}}$) | $v_{\rm esc}^{\rm SMS}(T_{\rm eff}/7000)$ | $L_{\rm H\alpha}/L_{\rm BB}$ vs BalC Max($T_{\rm eff}$) | SMS Verdict |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| **MoM-BH\*-1** (`2503.16596`) | 7.757 | $7.7^{+2.3}_{-1.4}$ | 4800 | 44.3 | 3036 (H$\beta$) | 1252 / 1826 | $0.066$ vs $0.0163$ | **Ruled out as SMS** (fails $\eta_{\max}/2$ GR, $v_{\rm esc}$, BalC budget, and 56-d $30\%$ variability) |
| **The Cliff** (`2503.16600`) | 3.548 | $6.9^{+2.8}_{-1.5}$ | 5000 | 44.3 | 1533 (H$\alpha$) | 1304 / 1826 | $0.0374$ vs $0.0202$ | **Strongly disfavored as SMS** (passes kinematics & $\eta_{\max}$ GR, but fails $\eta_{\max}/2$ GR & BalC budget at $5000\,$K; $\mathrm{O\,I}$ non-det.) |
| **A2744-QSO1** (`2508.21748`, `2611.37914`) | 7.040 | 3.5 | 5000 | 43.9 | 2436 (H$\alpha$ wide) | 1036 / 1451 | $0.066$ vs $0.0202$ | **Ruled out as SMS** (direct dynamical $M_{\rm BH} = 10^{7.7\pm 0.3}\,M_\odot$, fails $v_{\rm esc}$ & BalC budget) |

### 7.5 Synthetic Injection-Recovery Self-Consistency Test (Not an Observational Limit)
Because de Graaff+26's individual 146-object PRISM table is not publicly retrievable, we do **not** treat synthetic mock draws as observational limits on the real LRD star fraction. Instead, we run a 40-seed synthetic injection-recovery test at $N = 146$ drawing directly from the Module 5 mixture $(1 - f_{\rm true})\,\mathrm{BH}^* + f_{\rm true}\,\mathrm{SMS\text{-}Fe}$ strictly as a statistical self-consistency check:

| Model & Subset (Synthetic $N=146$, 40 seeds) | Injected $f_{\rm true} = 0.00$: $f_{\rm med}$ / $f_{95}$ | Injected $f_{\rm true} = 0.10$: $f_{\rm med}$ $[p_{16}, p_{84}]$ | Injected $f_{\rm true} = 0.25$: $f_{\rm med}$ $[p_{16}, p_{84}]$ |
| :--- | :---: | :---: | :---: |
| `SMS-Fe` fiducial ($\mathcal{S}_7$) | $0.0048$ / $0.0202^\dagger$ | $0.106$ $[0.106, 0.108]$ | $0.249$ $[0.248, 0.249]$ |
| `SMS-Fe` optimistic + ext. $\tau_e=2$ ($\mathcal{S}_7$) | $0.0100$ / $0.0379$ | $0.103$ $[0.089, 0.119]$ | $0.242$ $[0.221, 0.267]$ |
| `SMS-Fe` optimistic + ext. $\tau_e=2$ ($\mathcal{S}_6$, no $\mathrm{O\,I}$) | $0.0105$ / $0.0414$ | $0.099$ $[0.082, 0.120]$ | $0.235$ $[0.220, 0.271]$ |

*$^\dagger$For $N=146$ pure-BH\* synthetic draws with near-complete separation, a flat prior on $f \in [0, 1]$ yields the exact analytical statistical floor $1 - 0.05^{1/147} = 0.0202$. Unbiased recovery at $f_{\rm true} = 0.10$ and $0.25$ verifies the estimator's statistical consistency when future public 7-observable catalogs become available.*

---

## 8. Scope, Caveats, Weakest Step, and Closest Prior Result

- **Closest prior result & novelty:** Lu (2026, `arXiv:2609.22507`) computed 1D metal-enriched inflated SMS models ($T_{\rm eff} \sim 7000\,$K, GR ceilings, Myr remnant density) without frequency-dependent radiative transfer, Balmer-line photon budgets, or head-to-head BH\* population mixture inference; de Graaff+26 (`2511.21820`) and Sun+26 (`2609.09274`) characterized 146/117 LRD continua and line relations (with Sun+26 inferring $L_{\rm bol}/L_{\rm Edd}\sim 5\text{–}50$ from $\log g$) while leaving SMSs open; Sacchi+25 (`2505.09669`) and Yue+24 (`2404.13290`) analyzed X-ray limits against AGN models alone. **What is new here:** a coupled five-pillar (Feautrier scattering RT + exact Balmer/Bowen photon budgets & FFT-convolved 3D MC Thomson scattering + 3D spherical MC photoelectric/Compton X-ray transfer + Planck18 Soltan/GR bounds + physics-coupled calibrated hierarchical mixture and MI/AUC degeneracy map) head-to-head test of BH\* vs both `SMS-Fe` and `SMS-Acc` on the compiled multi-survey JWST + Chandra LRD catalogs ($N = 775$ photometric + $62$ deduplicated spectroscopic + $117$-LRD stacks + 390 Ms CDFS stack + 3 benchmarks).
- **Exact scope:** Applies to JWST-selected compact V-shaped broad-line LRDs at $2 < z < 10$ under dust-free thermal rest-optical continuum interpretation (with §7.3 Table E confirming that relaxing to $A_V = 0.5\text{–}2.5\,$mag tightens the diff-rot GR + external $\tau_e=2$ ceiling monotonically from $0.464 \to 0.215\text{–}0.237$, so $A_V = 0$ is conservative for `SMS-Fe`), comparing 1D/spherical BH\* envelopes against pre-collapse H-burning (`SMS-Fe`) and rapidly accreting (`SMS-Acc`) SMSs under the explicit priors tabulated in §7.1. Does not exclude *post-collapse* heavy-seed BHs that formed *from* earlier SMSs (which naturally explain enhanced N/O ratios in `2612.08195` while subsequently shining as BH\*s).
- **Weakest step:** Three uncertainties govern the residual `SMS-Fe` minority window: (1) on `Spec62` ($L_{\rm BB} + \mathrm{FWHM}$ alone), the allowed `SMS-Fe` fraction depends strongly on whether an external $\tau_e \sim 1\text{–}2$ electron-scattering shell operates and on the assumed dynamical width scale $\alpha_v$ and luminosity calibration ($f_{95}$ spanning $0.10\text{–}0.50$ under matched $\sigma_f = 0.22$, or $0.16\text{–}0.34$ under non-circular SMS luminosity calibrations); (2) non-radiative mechanical/magnetic/pulsational heating in a 3D radiation-hydrodynamic SMS envelope depositing $\gtrsim 5\text{–}10\%$ of $L_{\rm Edd}$ optically thin into broad Balmer + $\mathrm{O\,I}\,\lambda 8446$ emission while keeping $T_{\rm eff} \approx 4700\,$K without unbinding the star cannot be ruled out by 1D hydrostatic models; and (3) because de Graaff+26's individual 146-object PRISM table is not publicly accessible, the full 7-observable constraint on the population is currently tested via population stacks (`Sun+26`, `de Graaff+26` scaling relations) and 3 individual benchmarks rather than an object-by-object 7-observable likelihood over $N=146$ spectra.

---

## 9. Reproducibility

Run the entire 5-module calculation from this directory with strict 1-thread execution (~4.6 minutes [273.3 s] total wall time, <400 MB RAM, no `astropy` required):

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 \
  python3 run_all.py
```

All structured outputs and convergence tables are regenerated deterministically inside `outputs/`:
- `rt_atmosphere_results.json`
- `balmer_kinematics_results.json`, `spec_lrd_kinematics.csv`
- `xray_transfer_results.json`
- `population_bounds_results.json`, `kocevski24_with_LBB.csv`, `akins24_with_LBB.csv`
- `joint_degeneracy_results.json`

## 10. References
1. de Graaff et al. (2026), MNRAS `10.1093/mnras/stag1567` (`arXiv:2511.21820`) — 146 LRDs, HR locus, $L_{\rm H\alpha}$–$L_{\rm BB}$, $\mathrm{O\,I}\,\lambda 8446$.
2. Sun, Naidu et al. (2026), `arXiv:2609.09274` — 117 host-subtracted LRD BH\* stacks ($T_{\rm eff}, \log g, R_{\rm phot}, L_{\rm bol}, L_{\rm bol}/L_{\rm Edd}\sim 5\text{–}50$).
3. Lu (2026), `arXiv:2609.22507` — 1D metal-enriched inflated SMS models, GR instability eqs. (51)–(57), remnant demographics, electron-scattering note.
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
21. John (1988), A&A 193, 189; Wilms, Allen & McCray (2000), ApJ 542, 914; Osterbrock & Ferland (2006), *Astrophysics of Gaseous Nebulae and Active Galactic Nuclei*; Lamers & Cassinelli (1999), *Introduction to Stellar Winds*; Duras et al. (2020), A&A 636, A73; Lehmer et al. (2016), ApJ 825, 7 / Lehmer et al. (2021), ApJ 907, 17.
