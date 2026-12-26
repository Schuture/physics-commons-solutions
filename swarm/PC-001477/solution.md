# Quantitative Role of Sub-Kelvin Inhomogeneity and Cooling-Induced Disorder in the Heat Transport of $\beta'\text{-EtMe}_3\text{Sb[Pd(dmit)}_2]_2$ (PC-001477)

## 1. Executive Summary and Exact Scoped Answer

**Answer to the open question:** Within our three-module coupled theoretical and computational framework — (1) exact Zolotarev inverse-Laplace inversion of sub-kelvin $^{13}\text{C}$-NMR stretched-exponential relaxation ($\beta \approx 0.6$) paired with exact-diagonalization local density of states (LDOS) calibration on the $t'/t = 0.907$ triangular lattice, (2) exact Recursive Green's Function (RGF) Landauer–Büttiker transport and MacKinnon–Kramer localization scaling for both U(1) spinon Fermi surface (SFS) and $C_6$-symmetric staggered $(0,\pi)$-flux Dirac spin liquids, and (3) converged spectral Callaway/Boltzmann phonon transport anchored to first-principles phonon dispersions (`arXiv:2512.16137`) and all six experimental transport/structural datasets — **microscopic (atomic/dimer-scale) spatial inhomogeneity and macroscopic cooling-induced disorder play sharply distinct, quantitatively separable roles in the sub-kelvin heat transport of $\beta'\text{-EtMe}_3\text{Sb[Pd(dmit)}_2]_2$:**

1. **Disappearance of $\kappa_0/T$ — Microscopic Inhomogeneity (NMR $\beta \approx 0.6$) YES; Macroscopic Cooling Scatterers NO:**
   - **Macroscopic cooling-induced scatterers** spaced by $\xi_d \sim 1\text{–}15\,\mu\text{m}$ (as proposed in `arXiv:2002.11838` and `arXiv:2205.10039` to explain why high-$T$ resistivity, 5 K XRD, and 5 K NMR remain invariant under rapid cooling) **cannot remove a putative clean SFS residual term** ($\kappa_0/T \approx 1.93\text{ mW K}^{-2}\text{cm}^{-1}$, $\ell_s^{(0)} \approx 100\text{ nm}$). Exact RGF Landauer transmission ($M = 24 \to 96$) across planar exchange/potential domain walls shows $T_{\mathrm{wall}} \in [0.840, 0.979]$ for physically realistic modulations ($|\delta t/t| \le 30\%$, $V \le 0.5\,t_s$, $w \le 4\,a_0$), suppressing $\kappa_0/T$ by **$< 0.4\%$** at $\xi_d = 5\,\mu\text{m}$ ($< 1.9\%$ at $\xi_d = 1\,\mu\text{m}$); even a half-severed bond plane ($|\delta t/t| = 50\%, V = t_s$) yields $T_{\mathrm{wall}} = 0.586$ ($1.4\%$ reduction at $\xi_d = 5\,\mu\text{m}$). Suppressing $\kappa_0/T$ below Sherbrooke's ($0.02$) or Fudan's ($0.004\text{ mW K}^{-2}\text{cm}^{-1}$) upper bounds via $\xi_d = 5\,\mu\text{m}$ walls requires $T_{\mathrm{wall}} \le 2.09 \times 10^{-4}$ or $4.15 \times 10^{-5}$ (an almost severed microcrack, $|\delta t/t| \gtrsim 90\%$), which is ruled out by room-temperature resistivity invariance upon thermal cycling (`2205.10039`), SEM, and XRD (`1904.10402`, `2201.07073`). Likewise, walls at $\xi_d = 1\text{–}10\,\mu\text{m}$ affect volume fraction $f_{\mathrm{wall}} \le 3.6 \times 10^{-3}$ and produce NMR stretching exponent $\beta_{\mathrm{eff}} \ge 0.9943$ even at $10\times$ local rate contrast — quantitatively proving that NMR $\beta \approx 0.6$ must originate from **bulk microscopic (dimer-scale)** inhomogeneity, not macroscopic cooling boundaries.
   - **Microscopic sub-kelvin inhomogeneity constrained by NMR $\beta = 0.60$ IS strong enough to Anderson-localize 2D spinons and eliminate $\kappa_0/T$:** Exact Zolotarev inversion of $e^{-(t/T_1^*)^{0.60}}$ proves that local relaxation rates $W_i = 1/T_{1,i}$ span an interquartile ratio $W_{75}/W_{25} = 6.65$, a 90/10 decile ratio $W_{90}/W_{10} = 47.52$, a 95/5 ratio of $186.7$, and exact log-rate standard deviation $\sigma_{\ln W} = 1.710$. Mapping local Korringa rates $W_i \propto [\rho_i(E_F)]^2$ on $L \times L$ anisotropic triangular lattices ($t'/t = 0.907$, converged $L = 12 \to 40$) calibrates $\beta_{\mathrm{eff}} = 0.60$ to onsite disorder $W_{\mathrm{site}}/t_s = 5.16$ (SFS) / $4.99$ ($C_6$ staggered $\pi$-flux Dirac) or pure bond disorder $W_{\mathrm{bond}} = 0.95$ (SFS) / $0.80$ (Dirac). Using the exact triangular-lattice strip aspect ratio ($L_{\mathrm{phys}}/W_{\mathrm{phys}} = \frac{\sqrt{3}}{2}$, slice step $d_{\mathrm{slice}} = \frac{\sqrt{3}}{2}a_0 = 0.6262\text{ nm}$), 2D orthogonal-class Landauer conductance at these NMR-calibrated disorder strengths already falls to $\kappa_0^{\mathrm{typ}}(L=64)/T = 0.0047\text{–}0.0120\text{ mW K}^{-2}\text{cm}^{-1}$ ($g_{2D} \in [0.45, 1.17]$) at $L_{\mathrm{phys}} = 40.1\text{ nm}$, and 2D MacKinnon–Kramer Anderson-localization scaling ($\xi_{2D} \approx 38\text{–}326\text{ nm}$) drives $\kappa_0(\ell_\phi = 0.5\,\mu\text{m})/T$ down to **$5.14 \times 10^{-7}\text{ mW K}^{-2}\text{cm}^{-1}$ (SFS onsite $W=5$), $1.78 \times 10^{-3} \to 2.11 \times 10^{-5}$ (SFS bond $W_b = 0.90\text{–}1.00$), $1.74 \times 10^{-13}$ ($C_6$ Dirac onsite $W=5$), and $2.56 \times 10^{-3} \to 1.02 \times 10^{-4}$ ($C_6$ Dirac bond $W_b = 0.70\text{–}0.90$)** — strictly below both Sherbrooke ($0.02$) and Fudan ($0.004\text{ mW K}^{-2}\text{cm}^{-1}$) bounds.
   - **Independent $C_6$ Dirac-node ceiling + 10 T magnetic-field discriminator:** Even at *zero* disorder, exact analytical Durst–Lee and converged numerical Kubo ($N_k = 640$, $0.02\%$ agreement, exact $C_6$ isotropy at $t'=1$ to $<10^{-12}$) establish a bare universal ceiling for the canonical $C_6$-symmetric staggered $(0,\pi)$-flux triangular Dirac spin liquid ($N_D = 4$ cones) of **$\kappa_{0,\mathrm{univ}}^{\mathrm{Dirac}}/T = 0.00678\text{ mW K}^{-2}\text{cm}^{-1}$ ($\parallel a$) and $0.00637\text{ mW K}^{-2}\text{cm}^{-1}$ ($\parallel b$)** ($0.00656$ isotropic, mild $1.065\times$ anisotropy consistent with experiment) — already $285\text{–}303\times$ below Kyoto 2010 (`1.93`). However, a *clean* or weakly disordered ($W \le 3$) Dirac spin liquid is **ruled out** by the $<5\%$ magnetic-field insensitivity of $C(T)$ and $\kappa(T)$ up to $10\text{ T}$ ($g\mu_B H / k_B = 13.43\text{ K}$): Zeeman Fermi pockets boost clean Dirac $C(10\text{ T})/C(0)$ at $0.3\text{ K}$ by **$+580.9\%$** (weakly disordered $W=1\text{–}3$: $+61\%$ to $+115\%$ at $t_s=125\text{ K}$, $+5.1\%$ to $+9.9\%$ at $t_s=441\text{ K}$) and drop $\kappa_{\mathrm{ph}}$ by **$-95.3\%$ to $-99.8\%$**. Adding the NMR-calibrated microscopic disorder ($W_{\mathrm{site}}/t_s \approx 5.0$) fills the Dirac node into a finite zero-energy impurity band (twisted-BC bulk $\rho(0)$ jumps $17\times$ from $0.0014 \to 0.0242$, naturally supplying a linear specific-heat term $\gamma T$) and suppresses the $10\text{ T}$ DOS shift to **$+1.82\%$ ($t_s=125\text{ K}$) / $-0.08\%$ ($t_s=441\text{ K}$)** — passing the $<5\%$ field constraint simultaneously with disordered SFS ($+2.91\%$ / $+0.28\%$). By contrast, exact 4-level Boltzmann-weighted $S=0 \leftrightarrow S=1$ random-singlet pairs ($P(\Delta) \propto \Delta^{-\alpha_s}$, exact $\Delta\kappa(H\to 0) = 0$) are **quantitatively ruled out** at $10\text{ T}, 0.3\text{ K}$: $C(10\text{ T})$ drops by $-15.2\%$ ($\alpha_s=0$) to $-61.9\%$ ($\alpha_s=0.3$), while resonant phonon $\kappa_{\mathrm{ph}}(10\text{ T})$ jumps by $+1917.8\%$ (no spin-flip) or $+26.2\%$ ($\alpha_s=0$) to $+151.6\%$ ($\alpha_s=0.3$) and $+279.9\%$ ($\alpha_s=0.5$) even with spin-orbit-allowed level crossings.
   - **Extrapolation-bias resolution of Yamashita's slow-cooled Crystal #1 (`2002.11838`, `2205.10039`):** On 300-DPI digitized Crystal #1 (`-0.4 K/h`) data over $[0.21, 0.65]\text{ K}$, a strictly zero-intercept sublinear power law $\kappa/T = 1.577\,T^{0.726}$ ($a \equiv 0$, matching Sherbrooke's $c = 0.70\text{–}0.75$) achieves **$2.0\times$ smaller RMS residual** (`0.0041` vs `0.0081`) than Yamashita's linear fit ($a = 0.214\text{ mW K}^{-2}\text{cm}^{-1}$), and a pure-phonon BTE curve ($a \equiv 0$) generates a **spurious linear intercept $a_{\mathrm{app}} = 0.199\text{ mW K}^{-2}\text{cm}^{-1}$** ($93\%$ of Crystal #1's reported intercept). Rapid cooling (`-150 K/h`) lowers the overall phonon scale by $6.0\times$, proportionally shrinking this spurious intercept into the noise floor. Conversely, Crystal #2 ($c = 0.398$) and Kyoto 2010 Samples A–B ($1.1\text{–}1.9\text{ mW K}^{-2}\text{cm}^{-1}, c = 2.0$ down to $0.1\text{ K}$) cannot be explained by either sublinear extrapolation bias or macroscopic domain walls.

2. **Decomposition of the $\sim 10\text{–}20\times$ Phonon Conductivity Suppression (Intrinsic Magnetic/Microscopic vs. Extrinsic Cooling Disorder):**
   - **Dislocations are quantitatively excluded by XRD:** To suppress $\kappa_{\mathrm{ph}}/T(0.3\text{ K})$ to Sherbrooke F1 ($0.111\text{ mW K}^{-2}\text{cm}^{-1}$) via Klemens strain-field scattering ($\Gamma_{\mathrm{disl}} = 0.06\,\gamma_G^2 b^2 n_{\mathrm{disl}}\omega$) requires $n_{\mathrm{disl}} = 7.23 \times 10^{15}\text{ m}^{-2}$ (at $\gamma_G = 3, V_{\mathrm{Debye}} = 1390\text{ m/s}$) or $8.93 \times 10^{15}\text{ m}^{-2}$ (at `2512.16137` velocity $V_{\mathrm{Fujiyama}} = 1104\text{ m/s}$) — **$16{,}466\times$ to $20{,}347\times$ above** the Gay–Hirsch–Kelly upper bound $n_{\mathrm{disl}}^{\max} = 4.39 \times 10^{11}\text{ m}^{-2}$ set by the measured $0.05^\circ$ (008) XRD rocking-curve FWHM (`1904.10395` Fig. 1c; implied FWHM $= 6.4^\circ\text{–}7.1^\circ$). XRD-allowed dislocations explain at most **$0.10\%\text{–}0.15\%$** of the observed suppression (and predict $c \approx 1.10$, not $0.56\text{–}0.75$).
   - **Pure boundary/domain-wall scattering fails the spectral exponent:** Constant boundary scattering ($\Gamma_B = v/L_{\mathrm{eff}}$) forces $c = 2.00$ (`rms = 1.356` on Sherbrooke C1 over $0.08\text{–}5\text{ K}$), contradicting both Sherbrooke/Fudan ($c = 0.56\text{–}0.92$) and Yamashita's own $\ell_{\mathrm{ph}}(T) \propto T^{-1.1\text{ to }-1.5}$ (`2205.10039` Fig. 4). Pure $T^2$ nodal-spinon scattering (`2512.16137` above $1\text{ K}$) alone gives $c = 0.27\text{–}0.33$ (`rms = 0.67–0.73`).
   - **Joint microscopic scattering mechanism unifying $0.08\text{–}5\text{ K}$:** Because the NMR-constrained spinon elastic mean free path $\ell_s \sim 1\text{–}2\text{ nm}$ is far shorter than the sub-kelvin thermal phonon wavelength $\lambda_{\mathrm{th}}(0.3\text{ K}) \approx 58\text{ nm}$ ($q_{\mathrm{th}}\ell_s \ll 1$), acoustic phonons scatter off disordered spinons in the **Pippard dirty regime** ($\Gamma_{\mathrm{Pippard}}(\omega) \propto \omega \frac{q\ell_s}{1 + q\ell_s}$, scaling as $\omega^2$ below $\omega_c = v_s/\ell_s$ and bridging smoothly to `2512.16137`'s $\Gamma_{\mathrm{add}} \propto T^2$ at $1\text{–}5\text{ K}$) combined with non-magnetic glassy two-level systems (TLS, from 50%-disordered $\mathrm{EtMe_3Sb}^+$ cations and/or $S=0\leftrightarrow S=0$ valence-bond rearrangements, $C_1 = 6.75 \times 10^{-4}$ in the universal glass range $10^{-4}\text{–}10^{-3}$). This joint model reduces the two-decade Sherbrooke C1 residual from `1.356` (boundary-only) to **`0.077` (`c = 0.82`; soft-TLS `rms = 0.083–0.087`, `c = 0.78`)**. Profile-likelihood scanning over fixed $\ell_s$ yields a broad shallow trough across **$\ell_s \lesssim 3\text{ nm}$** (minimum `rms = 0.0767–0.0768` at $\ell_s \approx 1.0\text{–}1.5\text{ nm}$; `0.0827` at $3\text{ nm}$), ruling out ballistic spinon mean free paths $\ell_s \gtrsim 10\text{ nm}$ (`rms = 0.111` at $10\text{ nm}$, `0.192` at $50\text{ nm}$) in independent consistency with Modules 1–2.
   - **Two-tier quantitative attribution of phonon suppression at $T = 0.3\text{ K}$ (invariant across $V_{\mathrm{Debye}} = 1390\text{ m/s}$ and $V_{\mathrm{Fujiyama}} = 1104\text{ m/s}$):**
     - *Conservative lower bound on intrinsic magnetic + microscopic-disorder scattering* (anchored to Yamashita's slowest-cooled Crystal #1, $-0.4\text{ K/h}$, $\kappa/T = 0.68\text{ mW K}^{-2}\text{cm}^{-1}$): already produces a **$3.3\text{–}4.2\times$ suppression** below clean boundary-limited phonons ($\Gamma_{\mathrm{intr}}^{\min} = 2.95\text{–}3.41 \times 10^7\text{ s}^{-1}$), representing **$12\%\text{–}19\%$** of the total extra scattering rate in Sherbrooke/Fudan/rapid-#1, while cooling/mounting stress in Yamashita's thermal-cycling setup contributes up to the remaining **$81\%\text{–}88\%$** (an additional $6.0\times$ drop in same-crystal `#1` at $-150\text{ K/h}$, $\Gamma_{\mathrm{extra}}$ jumping $7.6\text{–}8.2\times$, and up to $27\text{–}30\times$ in `#3`).
     - *Unstressed-crystal upper bound on intrinsic magnetic + microscopic-disorder scattering* (anchored to Sherbrooke C1–G1 and Fudan #1–#3, 11 crystals from 8 batches cooled slowly with zero observed cooling-rate dependence, $0.05^\circ$ XRD FWHM, and no SEM cracks): accounts for **$75\%\text{–}100\%$** of the $10\text{–}20\times$ suppression below nonmagnetic $\mathrm{Et_2Me_2Sb}$ ($\Gamma_{\mathrm{intr}} = 1.59\text{–}2.69 \times 10^8\text{ s}^{-1}$, total suppression $15.4\text{–}33.0\times$ vs individual Casimir boundaries), with extrinsic cooling/lead-stress scatterers adding an extra $2\text{–}5\times$ suppression specifically in rapidly cycled or lead-stressed crystals (`Yamashita #3, #4` and `#1` after thermal cycling, consistent with Kato et al. `2201.07073` reporting crystals fracturing upon lead removal).

**Exact scope:** All numerical bounds are derived and converged within non-interacting effective fermionic spinon Hamiltonians on the $t'/t = 0.907$ triangular lattice (class AI orthogonal symmetry, neglecting dynamic U(1) gauge-field vertex corrections beyond effective mass/broadening), independent 4-level spin-pair thermodynamics for the random-singlet 10 T test, Klemens/Callaway isotropic spectral phonon transport anchored to `2512.16137`, and digitized published curves for Yamashita `#1–#4` alongside exact published fit formulas for Sherbrooke `C1–G1`. Open limitations are stated explicitly in Section 6.

---

## 2. Opened Literature Context and What Is New Here

Only directly opened papers (and experimental facts documented within them) are cited:

- **Bourgeois-Hope et al., *Phys. Rev. X* 9, 041051 (2019) [`arXiv:1904.10402`]:** Measures 8 crystals (`C1–G1`, 5 batches, 3 contact types, cooled slowly $<10\text{ K/h}$, no cooling-rate dependence observed, SEM crack-free, XRD $R=2\text{–}4\%$) down to $75\text{ mK}$, finding $\kappa/T = a + b T^c$ below $0.55\text{ K}$ with $a \approx 0$ ($\kappa_0/T < 0.02\text{ mW K}^{-2}\text{cm}^{-1}$), sublinear $c = 0.56\text{–}0.75$, $\kappa_{\mathrm{ph}}$ suppressed $\sim 10\text{–}30\times$ below boundary limit, and $|\Delta\kappa(10\text{ T})/\kappa(0)| < 5\%$ below $4\text{ K}$ (consistent with $<5\%$ field dependence of specific heat $\gamma \approx 20\text{ mJ K}^{-2}\text{mol}^{-1}$). Contrasts sharply with Kyoto 2010 Samples A–B (`Table I`: $1.928 + 57.5 T^2$ and $1.095 + 31.5 T^2\text{ mW K}^{-2}\text{cm}^{-1}$).
- **Ni et al., *Phys. Rev. Lett.* 123, 247204 (2019) [`arXiv:1904.10395`]:** Measures 3 crystals (`#1–#3`, cooled slowly over 2 days; `#2` dimensions $2.00 \times 1.17 \times 0.05\text{ mm}^3 \implies L_C = 273\,\mu\text{m}$; XRD (008) rocking-curve FWHM $= 0.05^\circ$) and specific heat ($\gamma = 14.9 \pm 0.5\text{ mJ K}^{-2}\text{mol}^{-1}$, $\beta = 17.1 \pm 0.2\text{ mJ K}^{-4}\text{mol}^{-1}$; scaling by $1.36$ for mass uncertainty reproduces prior $\gamma = 20, \beta = 23.3$), finding $\kappa_0/T = 0.004 \pm 0.005\text{ mW K}^{-2}\text{cm}^{-1}$, negligible $6\text{ T}$ field change, $\kappa_{\mathrm{ph}}$ $10\times$ below nonmagnetic $\mathrm{Et_2Me_2Sb}$, and explicitly poses the open question of how sub-kelvin NMR inhomogeneity ($\beta \approx 0.6$ below $1\text{ K}$, citing Itou et al. *Nat. Phys.* 2010 / *PRB* 2011) affects heat transport.
- **Yamashita et al., *Phys. Rev. B* 101, 140407 (2020) [`arXiv:2002.11838`] and *arXiv:2205.10039* (2022):** Reports cooling-rate sensitivity across `-0.4, -1.5, -13, -85 K/h` and same-sample thermal cycling (`#1`: `-0.4` $\to$ `-150 K/h`), observing finite linear-extrapolated $\kappa_0/T$ after slow cooling and suppression of both $\kappa_{\mathrm{ph}}$ and $\kappa_0/T$ after rapid cooling while $>40\text{ K}$ resistivity ($\Delta \approx 240\text{ K}$) and room-$T$ $\rho$ remain unchanged. Infers macroscopic ($\ell_{\mathrm{ph}} \sim 1\text{–}30\,\mu\text{m}$) cooling-induced scatterers (Fig. 4 of `2205.10039` shows $\ell_{\mathrm{ph}}(T)$ scaling as $T^{-1.1\text{ to }-1.5}$ on cooling).
- **Kato, Uebe, Fujiyama, and Cui, *Crystals* 12, 102 (2022) [`arXiv:2201.07073`]:** Refines the 5 K crystal structure ($C2/c$, $a = 14.342, b = 6.315, c = 37.07\text{ \AA}, \beta = 97.64^\circ, V = 3328\text{ \AA}^3$, $Z = 4$, 50% orientational disorder of $\mathrm{EtMe_3Sb}^+$ on the 2-fold axis) and measures resistivity (`-0.6` to `-150 K/h`) and 5 K $^{13}\text{C}$-NMR spectra/relaxation (`-0.6` vs `-40 K/h`), finding zero cooling-rate effect. Points out that Kyoto 2010 A–D were cooled at `-10 K/h` (similar to Yamashita `#3` which gave $\kappa_0/T = 0$) and notes that crystals in the thermal-conductivity setup often fractured when paste/leads were removed, implicating mounting/contact stress.
- **Fujiyama, Ueda, and Otsuka (2025) [`arXiv:2512.16137`]:** First-principles PBEsol + ALAMODE harmonic/3-phonon calculation for $X[\mathrm{Pd(dmit)}_2]_2$ ($t'/t = 0.907$ for $\mathrm{EtMe_3Sb}$), obtaining soft acoustic velocities ($\langle v \rangle = 680\text{–}760\text{ m/s}$; $v_X=780, v_Y=830, v_Z=1600\text{ m/s}$), low-lying optical modes $<10\text{ cm}^{-1}$ restricting Debye behavior to $T \lesssim 2\text{ K}$, $C_{\mathrm{ph}}^{\mathrm{calc}} \approx 2 C_{\mathrm{ph}}^{\mathrm{exp}}$ (attributed to $\sim 20\%$ velocity underestimate), and an additional scattering rate $\Gamma_{\mathrm{add}}(T) \propto T^2$ over $1\text{–}5\text{ K}$ relative to Sherbrooke C1. Does not model the sub-kelvin ($0.07\text{–}0.55\text{ K}$) sublinear regime, NMR $\beta \approx 0.6$ inhomogeneity, spinon localization, or cooling-rate scatterers.
- **Theoretical baselines opened:** Serbyn and Lee, *Phys. Rev. B* 87, 174424 (2013) [`arXiv:1303.0772`] (spinon–phonon ultrasound attenuation in Dirac vs SFS spin liquids, noting gauge screening and $(T/\omega_D)^2$ suppression for clean $\pi$-flux Dirac nodes) and Kimchi, Nahum, and Senthil, *Phys. Rev. X* 8, 031028 (2018) [`arXiv:1710.06860`] (random-singlet / valence-bond-glass TLS phonon scattering $\kappa \propto T^2$ and magnetic-field scaling $C(T, H)$).

**What is new here:** No prior work (i) performs the exact Zolotarev inverse-Laplace + microscopic ED calibration of NMR $\beta = 0.60$ on the $t'/t = 0.907$ triangular lattice, (ii) proves via exact RGF Landauer transmission and MacKinnon–Kramer localization scaling the sharp dichotomy between macroscopic cooling walls (which fail to remove $\kappa_0/T$ by $>10^3\times$) and microscopic NMR-level disorder (which Anderson-localizes both SFS and $C_6$ Dirac spinons), (iii) eliminates dislocations ($>16{,}000\times$ above XRD FWHM bound), pure $S=0\leftrightarrow 1$ random singlets, and clean/weakly-disordered Dirac spinons via explicit $10\text{ T}$ and XRD bounds, (iv) establishes the dirty-spinon Pippard upper bound $\ell_s \lesssim 3\text{ nm}$ across $0.08\text{–}5\text{ K}$ directly consistent with the NMR disorder scale, or (v) audits the sublinear linear-extrapolation artifact in Yamashita's slow-cooled data.

---

## 3. Theoretical and Computational Methods

### 3.1 Exact NMR Stretched-Exponential Inversion and Microscopic LDOS Calibration (`nmr_inhomogeneity.py`)

A stretched-exponential nuclear magnetization recovery $R(t) = e^{-(t/T_1^*)^\beta} = \int_0^\infty P_\beta(s)\,e^{-s(t/T_1^*)}\,ds$ ($0 < \beta < 1$) uniquely defines the one-sided Lévy $\alpha$-stable rate distribution $P_\beta(s)$ ($s = W T_1^*$). We evaluate $P_\beta(s)$ and its exact CDF $F_\beta(s)$ via Zolotarev's strictly positive, non-oscillatory integral representation on $(0, \pi)$:
$$P_\beta(s) = \frac{\beta}{\pi(1-\beta)s}\int_0^\pi v_\beta(s,\phi)\,e^{-v_\beta(s,\phi)}\,d\phi, \qquad F_\beta(s) = \frac{1}{\pi}\int_0^\pi e^{-v_\beta(s,\phi)}\,d\phi,$$
$$v_\beta(s,\phi) = s^{-\frac{\beta}{1-\beta}}\,\frac{[\sin(\beta\phi)]^{\frac{\beta}{1-\beta}}\sin((1-\beta)\phi)}{[\sin\phi]^{\frac{1}{1-\beta}}},$$
using cached Gauss–Legendre quadrature ($N_\phi = 100 \to 3200$) and verifying against the exact analytical $\beta = 1/2$ Lévy–Smirnov density $P_{1/2}(s) = \frac{1}{2\sqrt{\pi}} s^{-3/2} e^{-1/(4s)}$, direct Laplace-transform reconstruction, and the exact Mellin-transform log-rate variance identity $\sigma_{\ln W}^2 = \frac{\pi^2}{6}(\beta^{-2}-1)$.

To connect $\beta_{\mathrm{eff}}$ to microscopic spinon disorder, we diagonalize the $L \times L$ periodic anisotropic triangular-lattice tight-binding spinon Hamiltonian with primitive vectors $\mathbf{a}_1 = a_0(1, 0)$ and $\mathbf{a}_2 = a_0(-\frac{1}{2}, \frac{\sqrt{3}}{2})$ (so $\mathbf{a}_1 + \mathbf{a}_2 = a_0(\frac{1}{2}, \frac{\sqrt{3}}{2})$ has exact equilateral length $a_0 = 7.23\,\text{\AA}$; $d_\perp = c\sin\beta/2 = 18.37\,\text{\AA}$). Hoppings are $t_a = 1$ along $\mathbf{a}_1$, $t_b = 1$ (SFS) or $(-1)^x$ ($C_6$-symmetric staggered $(0,\pi)$-flux Dirac) along $\mathbf{a}_2$, and $t_d = t'/t = 0.907$ (SFS) or $(-1)^x t'/t$ (Dirac) along $\mathbf{a}_1 + \mathbf{a}_2$, with onsite potential disorder $V_i \sim U(-W_{\mathrm{site}}/2, W_{\mathrm{site}}/2)$ or bond randomness $t_{ij} \to t_{ij}(1 + \delta_{ij}),\,\delta_{ij} \sim U(-W_{\mathrm{bond}}, W_{\mathrm{bond}})$. At half-filling, the thermal-broadened LDOS $\rho_i(E_F) = \sum_n |\psi_n(i)|^2 \frac{1}{4\eta\cosh^2((E_n - E_F)/(2\eta))}$ ($\eta/t_s = 0.08$, tested over $[0.04, 0.16]$ and $L = 12 \to 40$) yields local Korringa relaxation rates $W_i \propto \rho_i(E_F)^2$, ensemble recovery $R(t) = \langle e^{-W_i t}\rangle$, and fitted $\beta_{\mathrm{eff}}(W)$.

### 3.2 Exact RGF Landauer Transport, Domain Walls, and MacKinnon–Kramer Localization (`spinon_localization.py`)

Using Sancho–Rubio decimation for semi-infinite clean leads and an unconditionally stable Recursive Green's Function (RGF) engine on periodic width-$M$ strips of the $t'/t = 0.907$ triangular lattice:
- **Exact triangular-lattice strip geometry and Landauer–Büttiker conductivity:** Each slice runs along $\mathbf{a}_2$ with physical width $W_{\mathrm{phys}} = M a_0$, while adjacent slices step perpendicular to $\mathbf{a}_2$ by $d_{\mathrm{slice}} = \frac{\sqrt{3}}{2}a_0 = 0.6262\text{ nm}$ ($L_{\mathrm{phys}} = \frac{\sqrt{3}}{2} L a_0$). For $L = M$, the physical aspect ratio is $L_{\mathrm{phys}}/W_{\mathrm{phys}} = \frac{\sqrt{3}}{2}$, giving exact 2D sheet conductance $g_{2D}(L) = \frac{\sqrt{3}}{2}\,G_{\mathrm{spinless}}(L)$ and thermal conductivity:
  $$\frac{\kappa_0(L)}{T} = \frac{\sqrt{3}}{2}\,\frac{G_Q^{\mathrm{th}}}{T}\,G_{\mathrm{spinless}}(L) = g_{2D}(L)\,\frac{G_Q^{\mathrm{th}}}{T}, \qquad \frac{G_Q^{\mathrm{th}}}{T} = \frac{2\pi^2 k_B^2}{3 h d_\perp} = 0.010304\text{ mW K}^{-2}\text{cm}^{-1},$$
  where $G_{\mathrm{spinless}} = \mathrm{Tr}[\Gamma_L G_{1L}^R \Gamma_R G_{1L}^{R\dagger}]$.
- **Exact $C_6$ Dirac universal Kubo conductivity:** In the 2-site magnetic unit cell, the canonical staggered $(0,\pi)$-flux triangular Dirac Hamiltonian is $H(\mathbf{k}) = (-2\cos k_1)\sigma_x + 2t'\sin(k_1+k_2)\sigma_y - 2\cos k_2\,\sigma_z$ ($k_1 = q_X$, $k_2 = -\frac{1}{2}q_X + \frac{\sqrt{3}}{2}q_Y$), possessing two exact Dirac cones in the magnetic BZ at $(k_1, k_2) = (\pi/2, \pm\pi/2)$ for all $t'>0$ ($N_D = 4$ cones including spin). Linearizing $\mathbf{h}(\mathbf{q}) = J_\nu\delta\mathbf{q}$ ($3\times 2$ Jacobian, metric $M_\nu = J_\nu^T J_\nu$) gives the exact bare universal Durst–Lee/Kubo conductivity tensor
  $$\frac{\kappa_{0,\mathrm{univ}}^{\alpha\beta}}{T} = \frac{k_B^2}{6\hbar d_\perp}\sum_{\nu=\pm 1} 2\,\frac{(M_\nu)_{\alpha\beta}}{\sqrt{\det M_\nu}},$$
  which recovers exact $C_6$ isotropy at $t'=1$ ($\kappa_{xx} = \kappa_{yy} = \frac{2}{3}\frac{k_B^2}{\hbar d_\perp} = 0.006560\text{ mW K}^{-2}\text{cm}^{-1}$, verified to $<10^{-12}$) and matches direct momentum-space Kubo summation ($N_k = 120 \to 640$) at $t'=0.907$ to $0.02\%$.
- **Planar domain walls:** A wall of width $w \in [2, 4]\,a_0$ with exchange modulation $\delta t/t$ and potential $V_{\mathrm{wall}}$ yields exact transmission per open channel $T_{\mathrm{wall}} = G_{\mathrm{wall}}/G_{\mathrm{clean}}$ ($M = 24 \to 96$) and series-barrier effective spinon mean free path $\ell_s^{\mathrm{eff}} = [(\ell_s^{(0)})^{-1} + (1 - T_{\mathrm{wall}})/(\xi_d T_{\mathrm{wall}})]^{-1}$.
- **MacKinnon–Kramer localization lengths and 2D scaling:** Because both SFS and staggered $(0,\pi)$-flux Hamiltonians are real symmetric (orthogonal class AI), real `float64` RGF evaluates $\lambda_{\mathrm{slices}}^{-1} = -\lim_{L\to\infty} L^{-1}\ln\|G_{1L}^{(L)}\|_F$ over $L_{\mathrm{steps}} = 2000\text{–}6000$ slices across $M = 12, 20, 32, 48, 64$ with physical localization length $\lambda_M = \frac{\sqrt{3}}{2}a_0\lambda_{\mathrm{slices}}$ and dimensionless ratio $\Lambda_M = \lambda_M / (M a_0) = \frac{\sqrt{3}}{2}\lambda_{\mathrm{slices}}/M$. Combining $g_{2D}(64)$ at $L_{\mathrm{ref}} = 64 d_{\mathrm{slice}} = 40.08\text{ nm}$ with 2D orthogonal-class weak-localization scaling ($dg_{2D}/d\ln L = -1/\pi$ to $g_{2D} = 0.5$ at $\xi_{2D} = L_{\mathrm{ref}} e^{\pi(g_{2D}(64)-0.5)}$, then $e^{-2(L-\xi_{2D})/\xi_{2D}}$; or direct $e^{-2(L-L_{\mathrm{ref}})/\lambda_{64}}$ when $g_{2D}(64) \le 0.5$) projects $\kappa_0(\ell_\phi)/T$ to the sub-kelvin phase-coherence scale $\ell_\phi = 500\text{ nm}$ ($0.5\,\mu\text{m}$).
- **Bulk 10 T DOS audit:** To eliminate finite-size zero-mode spikes at $(k_1, k_2) = (\pi/2, \pm\pi/2)$ on periodic lattices, the disordered bulk DOS $\rho(E)$ at $E = E_F$ and $E_F \pm \frac{1}{2}g\mu_B H$ ($H = 10\text{ T}$, $g\mu_B H / k_B = 13.434\text{ K}$) is averaged over a uniform $4\times 4$ boundary-twist grid $(\phi_x, \phi_y)$ on $20 \times 20$ disordered supercells for both $t_s = 125\text{ K}$ ($J/2$) and $t_s = 440.9\text{ K}$ ($\gamma = 18\text{ mJ K}^{-2}\text{mol}^{-1}$).

### 3.3 Spectral Callaway/BTE Phonon Conductivity and Bounds (`phonon_transport_bte.py`)

We evaluate the exact spectral Callaway/Boltzmann conductivity (in $\text{mW K}^{-2}\text{cm}^{-1}$, using $1\text{ W K}^{-2}\text{m}^{-1} = 10\text{ mW K}^{-2}\text{cm}^{-1}$):
$$\frac{\kappa_{\mathrm{ph}}(T)}{T} = 10\,\frac{k_B^4 T^2}{2\pi^2\hbar^3 v_s}\int_0^{\min(\Theta_{\mathrm{ac}}/T, 35)} \frac{x^4}{4\sinh^2(x/2)}\,\frac{dx}{\Gamma_{\mathrm{tot}}(x k_B T/\hbar, T)},$$
using Gauss–Legendre quadrature clustered near $x = 0$ ($N_{\mathrm{quad}} = 50 \to 1600$, $\Theta_{\mathrm{ac}} = 38\text{ K}$). To eliminate velocity-convention ambiguity, all phonon bounds and attributions are computed under **both**:
1. **Thermodynamically consistent Debye baseline:** $v_s = V_{\mathrm{Debye}} = 1390.4\text{ m/s}$ determined directly from $\beta_{\mathrm{ph}} = 22.8\text{ mJ K}^{-4}\text{mol}^{-1}$ ($V_{\mathrm{mol}} = 501.0\text{ cm}^3/\text{mol} \implies \beta_V = 45.51\text{ J K}^{-4}\text{m}^{-3}$) with boundary rate $v_s/L_C$.
2. **Fujiyama-2025 (`2512.16137`) sensitivity baseline:** $v_s = V_{\mathrm{Fujiyama}} = V_{\mathrm{Debye}}/2^{1/3} = 1103.5\text{ m/s}$ ($20.6\%$ lower velocity reproducing `2512.16137` p. 3's $C_{\mathrm{ph}}^{\mathrm{calc}} = 2 C_{\mathrm{ph}}^{\mathrm{exp}}$ exactly) with `2512.16137` Eq. (2)'s $2v_s/L_C$ boundary rate.

In both conventions, the intrinsic 3-phonon (Umklapp + low-lying $<10\text{ cm}^{-1}$ optical-acoustic) rate $\Gamma_{3\mathrm{ph}}(\omega, T) = B_{3\mathrm{ph}}\omega^2 T e^{-\Theta_{\mathrm{opt}}/T}$ is calibrated to `2512.16137` Fig. 5a ($L = \infty$ at $2, 5, 10, 15\text{ K}$: $1.70, 0.22, 0.055, 0.025\text{ mW K}^{-2}\text{cm}^{-1}$), yielding $\Theta_{\mathrm{opt}} = 4.09\text{ K}$ and clean $L = 100\,\mu\text{m}$ conductivity $\kappa/T(0.3\text{ K}) = 1.90\text{ mW K}^{-2}\text{cm}^{-1}$ ($1.51$ for Fujiyama convention), directly matching nonmagnetic $\mathrm{Et_2Me_2Sb}$ ($\approx 1.80\text{ mW K}^{-2}\text{cm}^{-1}$, `1904.10395` Fig. 4). For the $10\text{ T}$ random-singlet phonon test, we use the exact 4-level Boltzmann-weighted resonant transition sum over all 3 triplet branches ($|S\rangle \leftrightarrow |T_0\rangle$ at $\Delta = E_{\mathrm{ph}}$, $|S\rangle \leftrightarrow |T_-\rangle$ at $\Delta = E_{\mathrm{ph}} - h$ for $E_{\mathrm{ph}} > h$, and $|S\rangle \leftrightarrow |T_+\rangle$ at $\Delta = h \pm E_{\mathrm{ph}}$) with consistent $P(\Delta) \propto \Delta^{-\alpha_s}$ at both $H=0$ and $H=10\text{ T}$ (verified exact $|\Delta\kappa(H\to 0)| < 10^{-9}$).

---

## 4. Quantitative Results

### 4.1 NMR Stretched-Exponential Inversion ($\beta \approx 0.6$) and Microscopic vs. Macroscopic Disorder

#### Table 4.1a — Exact One-Sided Lévy Stable Rate Distribution $P_\beta(s)$ (`nmr_inhomogeneity.py`)

| Stretching $\beta$ | Mode $s_{\mathrm{mode}}$ | $s_{10}$ | Median $s_{50}$ | $s_{90}$ | IQR $s_{75}/s_{25}$ | Decile $s_{90}/s_{10}$ | $s_{95}/s_{05}$ | Exact $\sigma_{\ln W}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $0.50$ | $0.167$ | $0.185$ | $1.099$ | $31.66$ | $13.03$ | $171.34$ | $976.9$ | $2.221$ |
| $0.55$ | $0.229$ | $0.228$ | $1.030$ | $19.72$ | $9.11$ | $86.42$ | $403.4$ | $1.948$ |
| **$0.60$ (exp.)** | **$0.296$** | **$0.275$** | **$0.979$** | **$13.08$** | **$6.65$** | **$47.52$** | **$186.7$** | **$1.710$** |
| $0.65$ | $0.365$ | $0.326$ | $0.940$ | $9.08$ | $5.02$ | $27.82$ | $94.0$ | $1.499$ |
| $0.70$ | $0.435$ | $0.382$ | $0.911$ | $6.52$ | $3.88$ | $17.05$ | $50.2$ | $1.308$ |
| $0.90$ | $0.741$ | $0.687$ | $0.887$ | $1.97$ | $1.56$ | $2.86$ | $5.0$ | $0.621$ |

- **Macroscopic domain-wall control test:** Even at $\xi_d = 1.0\,\mu\text{m}$ with wide walls $w = 5\,a_0 = 3.6\text{ nm}$ ($f_{\mathrm{wall}} = 3.61 \times 10^{-3}$) and a $10\times$ local relaxation-rate contrast, the bulk magnetization recovery gives $\beta_{\mathrm{eff}} = \mathbf{0.9943}$ ($\beta_{\mathrm{eff}} = 0.9989$ at $\xi_d = 5\,\mu\text{m}$). Hence macroscopic cooling walls cannot generate $\beta \approx 0.60$, directly explaining Kato et al.'s (`2201.07073`) observation that 5 K $^{13}\text{C}$-NMR is cooling-rate independent.
- **Microscopic LDOS calibration ($L = 24, \eta/t_s = 0.08$):** Matching $\beta_{\mathrm{eff}} = 0.60$ requires:
  - **SFS onsite:** $W_{\mathrm{site}}/t_s = \mathbf{5.16}$ ($\beta = 0.684$ at $W=4$, $0.611$ at $W=5$, $0.540$ at $W=6$).
  - **SFS bond:** $W_{\mathrm{bond}} = \mathbf{0.95}$ ($\beta = 0.693$ at $W_b = 0.70$, $0.610$ at $W_b = 0.90$, $0.589$ at $W_b = 1.00$).
  - **$C_6$ staggered $\pi$-flux Dirac onsite:** $W_{\mathrm{site}}/t_s = \mathbf{4.99}$ ($\beta = 0.766$ at $W=4$, $0.599$ at $W=5$, $0.502$ at $W=6$).
  - **$C_6$ staggered $\pi$-flux Dirac bond:** $W_{\mathrm{bond}} = \mathbf{0.80}$ ($\beta = 0.651$ at $W_b = 0.70$, $0.546$ at $W_b = 0.90$, $0.487$ at $W_b = 1.00$).
  - *(Thermal broadening $\eta/t_s \in [0.04, 0.16]$ shifts SFS $W=5$ $\beta_{\mathrm{eff}}$ modestly over $0.541\text{–}0.648$. Random-singlet activated gap distributions $P(\Delta)\propto\Delta^{-\alpha_s}$ reach $\beta_{\mathrm{eff}} = 0.68$ at $\Delta_{\max}/T = 4$ and $0.50\text{–}0.52$ at $\Delta_{\max}/T = 6$.)*

### 4.2 Spinon Thermal Transport: Macroscopic Domain Walls vs. Microscopic 2D Localization

#### Table 4.2a — Exact Landauer Transmission Across Macroscopic Planar Domain Walls ($M = 48$, SFS, Clean $\kappa_0/T = 1.93\text{ mW K}^{-2}\text{cm}^{-1}, \ell_s^{(0)} = 0.10\,\mu\text{m}$)

| Planar Wall Model ($w$ in $a_0$) | Exact $T_{\mathrm{wall}}$ | $\kappa_0/T$ ($\xi_d = 1\,\mu\text{m}$) | $\kappa_0/T$ ($\xi_d = 5\,\mu\text{m}$) | $\kappa_0/T$ ($\xi_d = 15\,\mu\text{m}$) | Consistent with $\rho(300\text{ K})$, XRD, SEM? |
|---|---:|---:|---:|---:|---|
| Cation wall ($\delta t = -10\%, V=0, w=2$) | $0.9787$ | $1.926$ | $1.929$ | $1.930$ | Yes (fails to suppress $\kappa_0/T$) |
| Strong exchange wall ($\delta t = -15\%, V=0.15, w=3$) | $0.9773$ | $1.926$ | $1.929$ | $1.930$ | Yes (fails to suppress $\kappa_0/T$) |
| Severe strain wall ($\delta t = -30\%, V=0.5, w=4$) | $0.8395$ | $1.894$ | $1.923$ | $1.928$ | Yes (fails to suppress $\kappa_0/T$) |
| Half-severed plane ($\delta t = -50\%, V=1.0, w=3$) | $0.5859$ | $1.803$ | $1.903$ | $1.921$ | Marginal (still only $-1.4\%$ drop) |
| Extreme 80%-cut ($\delta t = -80\%, V=2.0, w=3$) | $0.00102$ | $0.020$ | $0.094$ | $0.257$ | **No** (near-crack barrier) |
| Near-crack 95%-cut ($\delta t = -95\%, V=4.0, w=3$) | $<10^{-5}$ | $<10^{-3}$ | $<10^{-3}$ | $<10^{-3}$ | **No** (excluded by $\rho$ invariance & SEM) |

Required single-wall transmission to reach experimental upper bounds at $\xi_d = 5\,\mu\text{m}$: **$T_{\mathrm{wall}} \le 2.09 \times 10^{-4}$** (Sherbrooke $0.02$) and **$T_{\mathrm{wall}} \le 4.15 \times 10^{-5}$** (Fudan $0.004\text{ mW K}^{-2}\text{cm}^{-1}$). Likewise, any purely geometric crack/percolation constriction reducing effective cross-section by $f_{\mathrm{geom}}$ reduces $\kappa_0/T$, $\kappa_{\mathrm{ph}}$, and $1/\rho(300\text{ K})$ by the identical factor $f_{\mathrm{geom}}$; room-temperature resistivity invariance (`2205.10039`, `2201.07073`) forces $f_{\mathrm{geom}} \ge 0.90$, ruling out geometric cracks by $>100\times$.

#### Table 4.2b — Microscopic 2D Landauer $\kappa_0^{\mathrm{typ}}(L)/T$ and 2D Anderson Localization Scaling to $\ell_\phi = 0.5\,\mu\text{m}$ (`spinon_localization.py`, Exact `GEOM_SQ = sqrt(3)/2` & `d_slice = 0.6262 nm`)

| Model & Disorder | $L=16$ | $L=32$ | $L=48$ | $L=64$ ($40.1\text{ nm}$) | $g_{2D}(64)$ | $\lambda_{64}$ ($a_0$ / nm) | $\xi_{2D}^{\mathrm{est}}$ (nm) | $\kappa_0(0.5\,\mu\text{m})/T$ ($\text{mW K}^{-2}\text{cm}^{-1}$) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| SFS onsite $W=2.0$ | $0.0569$ | $0.0730$ | $0.0817$ | $0.0825$ | $8.01$ | — | $>10^7$ | $7.43 \times 10^{-2}$ |
| SFS onsite $W=4.0$ | $0.0174$ | $0.0175$ | $0.0179$ | $0.0175$ | $1.69$ | $96.0 \pm 20.5\,a_0$ ($69.4\text{ nm}$) | $1706$ | $9.18 \times 10^{-3}$ |
| **SFS onsite $W=5.0$ ($\beta \approx 0.61$)** | $0.0104$ | $0.0088$ | $0.0077$ | **$0.0078$** | **$0.75$** | $118.7 \pm 40.8\,a_0$ ($85.8\text{ nm}$) | **$89.2$** | **$5.14 \times 10^{-7}$** |
| **SFS onsite $W=6.0$ ($\beta \approx 0.54$)** | $0.0058$ | $0.0052$ | $0.0039$ | **$0.0040$** | **$0.39$** | **$42.2 \pm 5.8\,a_0$ ($30.5\text{ nm}$)** | **$30.5$** | **$3.19 \times 10^{-16}$** |
| SFS onsite $W=8.0$ | $0.0024$ | $0.0005$ | $0.0002$ | $0.00004$ | $0.004$ | $13.8 \pm 1.5\,a_0$ ($10.0\text{ nm}$) | $10.0$ | $3.19 \times 10^{-45}$ |
| SFS bond $W_b=0.70$ | $0.0217$ | $0.0241$ | $0.0227$ | $0.0223$ | $2.17$ | $217.3 \pm 94.9\,a_0$ ($157\text{ nm}$) | $7495$ | $1.40 \times 10^{-2}$ |
| **SFS bond $W_b=0.90$ ($\beta \approx 0.61$)** | $0.0152$ | $0.0104$ | $0.0122$ | **$0.0120$** | **$1.17$** | $136.8 \pm 83.7\,a_0$ ($98.9\text{ nm}$) | **$326.3$** | **$1.78 \times 10^{-3}$** |
| **SFS bond $W_b=1.00$ ($\beta \approx 0.59$)** | $0.0123$ | $0.0098$ | $0.0079$ | **$0.0091$** | **$0.88$** | **$78.4 \pm 23.5\,a_0$ ($56.7\text{ nm}$)** | **$133.4$** | **$2.11 \times 10^{-5}$** |
| $C_6$ Dirac onsite $W=0.0$* | $0.0178$ | $0.0178$ | $0.0178$ | $0.0178$ | $1.73$ | — | $\infty$ | $1.78 \times 10^{-2}$ (Kubo: $0.0064\text{–}0.0068$) |
| $C_6$ Dirac onsite $W=3.0$ | $0.0145$ | $0.0144$ | $0.0140$ | $0.0151$ | $1.46$ | — | $825.8$ | $6.80 \times 10^{-3}$ |
| $C_6$ Dirac onsite $W=4.0$ | $0.0113$ | $0.0112$ | $0.0110$ | $0.0101$ | $0.98$ | $280 \pm 243\,a_0$ ($203\text{ nm}$) | $183.5$ | $1.64 \times 10^{-4}$ |
| **$C_6$ Dirac onsite $W=5.0$ ($\beta \approx 0.60$)** | $0.0072$ | $0.0054$ | $0.0055$ | **$0.0047$** | **$0.45$** | **$53.0 \pm 9.2\,a_0$ ($38.3\text{ nm}$)** | **$38.3$** | **$1.74 \times 10^{-13}$** |
| $C_6$ Dirac onsite $W=6.0$ | $0.0030$ | $0.0018$ | $0.0031$ | $0.0016$ | $0.16$ | $31.2 \pm 3.4\,a_0$ ($22.6\text{ nm}$) | $22.6$ | $3.41 \times 10^{-21}$ |
| **$C_6$ Dirac bond $W_b=0.70$ ($\beta \approx 0.65$)** | $0.0132$ | $0.0133$ | $0.0122$ | **$0.0124$** | **$1.21$** | $150.8 \pm 87.4\,a_0$ ($109\text{ nm}$) | **$370.6$** | **$2.56 \times 10^{-3}$** |
| **$C_6$ Dirac bond $W_b=0.90$ ($\beta \approx 0.55$)** | $0.0090$ | $0.0074$ | $0.0081$ | **$0.0099$** | **$0.96$** | **$88.8 \pm 13.9\,a_0$ ($64.2\text{ nm}$)** | **$168.8$** | **$1.02 \times 10^{-4}$** |
| $C_6$ Dirac bond $W_b=1.00$ | $0.0071$ | $0.0051$ | $0.0039$ | $0.0042$ | $0.41$ | $61.5 \pm 10.8\,a_0$ ($44.5\text{ nm}$) | $44.5$ | $4.40 \times 10^{-12}$ |

*\*Note on clean $C_6$ Dirac ballistic Landauer ($W=0$): the exact scale-invariant value $G_{\mathrm{spinless}} = 2.000$ ($\kappa_0/T = 0.01785\text{ mW K}^{-2}\text{cm}^{-1}$) on $L = 16, 24, 32, 48, 64$ arises from the two exact $k_2 = \pm\pi/2$ quantized propagating Dirac zero modes present under periodic transverse BCs whenever $M \equiv 0 \pmod 4$ (for $M \not\equiv 0 \pmod 4$, e.g. $M = 18, 26, 34$, $G_{\mathrm{spinless}}$ is purely evanescent $\sim 0.09\text{–}0.13$); the bulk thermodynamic diffusive limit is the exact Kubo value $0.00637\text{–}0.00678\text{ mW K}^{-2}\text{cm}^{-1}$.*

### 4.3 $H = 10\text{ T}$ Magnetic-Field Elimination Test ($g\mu_B H / k_B = 13.43\text{ K}$ at $T = 0.3\text{ K}$)

| Candidate Low-Energy Excitation Model | $\Delta C_{\mathrm{mag}}(10\text{ T})/C(0)$ or Twisted-BC $\Delta\rho/\rho$ | $\Delta\kappa_{\mathrm{ph}}(10\text{ T})/\kappa_{\mathrm{ph}}(0)$ | Experimental Bound (`1904.10402`, `1904.10395`) | Verdict |
|---|---:|---:|---:|---|
| Clean 2D $C_6$ Dirac spinons | **$+580.9\%$** | **$-95.3\%$ to $-99.8\%$** | $< 5\%$ | **Ruled out** |
| Weakly disordered $C_6$ Dirac ($W=1\text{–}3$, $t_s=125\text{ / }441\text{ K}$) | $+61.1\%$ to $+114.8\%$ / $+5.1\%$ to $+9.9\%$ | Large negative | $< 5\%$ | **Ruled out** |
| Random singlets $S=0\leftrightarrow 1$ (no spin-flip, $\alpha_s=0$) | $-15.2\%$ | **$+1917.8\%$** | $< 5\%$ | **Ruled out** |
| Random singlets $S=0\leftrightarrow 1$ + SOC ($\alpha_s = 0.5$) | **$-77.9\%$** | **$+279.9\%$** | $< 5\%$ | **Ruled out** |
| Random singlets $S=0\leftrightarrow 1$ + SOC ($\alpha_s = 0.3$) | **$-61.9\%$** | **$+151.6\%$** | $< 5\%$ | **Ruled out** |
| Random singlets $S=0\leftrightarrow 1$ + SOC ($\alpha_s = 0.0$) | **$-15.2\%$** | **$+26.2\%$** | $< 5\%$ | **Ruled out** |
| **NMR-disordered $C_6$ Dirac ($W=5.0$, $t_s=125\text{ / }441\text{ K}$)** | **$+1.82\%$ / $-0.08\%$** | **$< 2\%$** | $< 5\%$ | **PASS** |
| **NMR-disordered SFS ($W=5.0$, $t_s=125\text{ / }441\text{ K}$)** | **$+2.91\%$ / $+0.28\%$** | **$< 3\%$** | $< 5\%$ | **PASS** |
| **Non-magnetic TLS (cation / $S=0\leftrightarrow 0$ VB flips)** | **$0.0\%$** | **$0.0\%$** | $< 5\%$ | **PASS** |

### 4.4 Spectral Phonon Decomposition, XRD Dislocation Exclusion, and Extrapolation Audit

1. **XRD Dislocation Exclusion Bound (`1904.10395` Fig. 1c, FWHM $= 0.05^\circ$, $b = 6.315\,\text{\AA}$):**
   - Gay–Hirsch–Kelly upper bound: $n_{\mathrm{disl}}^{\max} = (\Delta\theta_{\mathrm{FWHM}})^2/(4.35\,b^2) = 4.39 \times 10^{11}\text{ m}^{-2}$.
   - Required Klemens dislocation density to match Sherbrooke F1 ($0.111\text{ mW K}^{-2}\text{cm}^{-1}$ at $0.3\text{ K}$):
     - $\gamma_G = 2$: $1.63 \times 10^{16}\text{ m}^{-2}$ ($37{,}049\times$ above XRD bound; implied FWHM $= 9.62^\circ$).
     - $\gamma_G = 3$: **$7.23 \times 10^{15}\text{ m}^{-2}$** ($16{,}466\times$ above bound; implied FWHM $= 6.42^\circ$; Fujiyama $v=1104\text{ m/s}$: $8.93 \times 10^{15}\text{ m}^{-2}$, $20{,}347\times$ above bound, FWHM $= 7.13^\circ$).
     - Even extreme $\gamma_G = 5$: $2.60 \times 10^{15}\text{ m}^{-2}$ ($5{,}928\times$ above bound; implied FWHM $= 3.85^\circ$).
   - Maximum suppression of $\kappa_{\mathrm{ph}}(0.3\text{ K})$ allowed by XRD-consistent dislocations ($\gamma_G = 3$): **$0.151\%$** (Debye) / **$0.095\%$** (Fujiyama).

2. **Two-Decade Spectral Fit to Sherbrooke C1 ($0.08\text{–}5.0\text{ K}$, $L_C = 171\,\mu\text{m}$):**

| Scattering Model Added to $v/L_C + \Gamma_{3\mathrm{ph}}$ | RMS Rel. Err. ($V_{\mathrm{Debye}}$) | Sub-K $c_{\mathrm{eff}}$ ($V_{\mathrm{Debye}}$) | RMS Rel. Err. ($V_{\mathrm{Fujiyama}}$) | Sub-K $c_{\mathrm{eff}}$ ($V_{\mathrm{Fujiyama}}$) | Physical Diagnostic |
|---|---:|---:|---:|---:|---|
| Boundary-only ($v/L_{\mathrm{eff}}$) | $1.356$ | $2.000$ | $1.356$ | $2.000$ | Fails sub-K curvature & peak |
| Pure $T^2$ nodal spinon ($A_2 T^2$) | $0.725$ | $0.270$ | $0.668$ | $0.333$ | Too flat below $0.5\text{ K}$ |
| Pure standard TLS ($C_1 \omega\tanh(\frac{\hbar\omega}{2k_B T})$) | $0.365$ | $1.118$ | $0.375$ | $1.136$ | Too steep below $0.5\text{ K}$ |
| Standard TLS + $A_2 T^2$ | $0.162$ | $0.977$ | $0.168$ | $0.994$ | Good global, misses $c<0.85$ |
| Rough domains + $\omega^2$ thin sheets | $0.154$ | $0.954$ | $0.154$ | $0.954$ | Needs extreme cooling scatterers |
| **Non-magnetic TLS + Pippard dirty spinon** | **$0.077$** | **$0.824$** | **$0.077$** | **$0.825$** | **Profile bound $\ell_s \lesssim 3\text{ nm}$ (trough $1.0\text{–}1.5\text{ nm}$)** |
| **Soft-potential TLS ($\omega^{1+\mu}$) + $A_2 T^2$** | **$0.087$** | **$0.776$** | **$0.083$** | **$0.788$** | **Matches Sherbrooke C1 $c = 0.75$** |

- **Pippard $\ell_s$ profile likelihood on Sherbrooke C1 ($V_{\mathrm{Debye}}$ / $V_{\mathrm{Fujiyama}}$):** Fixing $\ell_s = v_s/\omega_c$ at $\{0.1, 0.5, 1.0, 1.5, 3.0, 10.0, 50.0\}\text{ nm}$ gives `rms_rel_err` $= \{0.0866, 0.0794, 0.0767, 0.0768, 0.0827, 0.1111, 0.1918\}$ ($V_{\mathrm{Debye}}$) and $\{0.0890, 0.0801, 0.0772, 0.0778, 0.0852, 0.1160, 0.2189\}$ ($V_{\mathrm{Fujiyama}}$), establishing an **upper bound $\ell_s \lesssim 3\text{ nm}$** (with shallow minimum around $1.0\text{–}1.5\text{ nm}$, cleanly ruling out ballistic spinon mean free paths $\ell_s \gtrsim 10\text{ nm}$).

3. **Quantitative Intrinsic vs. Cooling Attribution Across All Datasets at $T = 0.3\text{ K}$:**

| Dataset | $L_C$ ($\mu\text{m}$) | $\kappa/T(0.3\text{ K})$ ($\text{mW K}^{-2}\text{cm}^{-1}$) | Suppression vs. Clean ($V_D$ / $V_F$) | $\ell_{\mathrm{eff}}(0.3\text{ K})$ ($\mu\text{m}$, $V_D$ / $V_F$) | $\Gamma_{\mathrm{extra}}(0.3\text{ K})$ ($\text{s}^{-1}$, $V_D$ / $V_F$) | Sub-K $c_{\mathrm{eff}}$ |
|---|---:|---:|---:|---:|---:|---:|
| $\mathrm{Et_2Me_2Sb}$ (nonmagnetic) | $100$ | $1.80$ | $1.1\times$ / $1.0\times$ | $94.8$ / $49.9$ | $\le 7.7 \times 10^5$ | $1.95$ |
| Yamashita `#1` slow ($-0.4\text{ K/h}$) | $150$ | $0.680$ | **$4.2\times$ / $3.3\times$** | $35.9$ / $22.6$ | **$2.95 \times 10^7$ / $3.41 \times 10^7$** | $1.13$ |
| Sherbrooke `C1` (slow, unstressed) | $171$ | $0.158$ | **$20.5\times$ / $16.2\times$** | $8.3$ / $5.3$ | **$1.59 \times 10^8$ / $1.96 \times 10^8$** | $0.75$ ($0.82$ Pippard) |
| Fudan `#2` (slow, FWHM $0.05^\circ$) | $273$ | $0.157$ | **$33.0\times$ / $26.2\times$** | $8.3$ / $5.2$ | **$1.63 \times 10^8$ / $2.03 \times 10^8$** | $0.92$ |
| Sherbrooke `F1` (slow, unstressed) | $118$ | $0.115$ | **$19.5\times$ / $15.4\times$** | $6.1$ / $3.8$ | **$2.18 \times 10^8$ / $2.69 \times 10^8$** | $0.74$ |
| Yamashita `#1` rapid ($-150\text{ K/h}$) | $150$ | $0.113$ | **$25.1\times$ / $19.9\times$** | $6.0$ / $3.8$ | **$2.24 \times 10^8$ / $2.78 \times 10^8$** | $0.50$ |
| Yamashita `#4` ($-85\text{ K/h}$) | $150$ | $0.070$ | $40.8\times$ / $32.3\times$ | $3.7$ / $2.3$ | $3.69 \times 10^8$ / $4.61 \times 10^8$ | $0.95$ |
| Yamashita `#3` ($-13\text{ K/h}$) | $150$ | $0.032$ | $89.2\times$ / $70.8\times$ | $1.7$ / $1.1$ | $8.18 \times 10^8$ / $1.03 \times 10^9$ | $1.00$ |

4. **Linear-Extrapolation Bias Audit (`2002.11838` Fig. 2, 300-DPI Digitized, $T \in [0.20, 0.65]\text{ K}$):**
   - Synthetic pure-phonon sublinear power law $\kappa/T = b T^c$ ($a \equiv 0$, normalized to $1.15\text{ mW K}^{-2}\text{cm}^{-1}$ at $0.65\text{ K}$) linearly fitted on $[0.20, 0.65]\text{ K}$ produces apparent intercepts $a_{\mathrm{app}} = 0.376$ ($c=0.56$), $0.286$ ($c=0.65$), $0.239$ ($c=0.70$), $0.194$ ($c=0.75$), and $0.000$ ($c=1.00$).
   - **Yamashita Crystal #1 ($-0.4\text{ K/h}$):** Linear fit gives $a = 0.214\text{ mW K}^{-2}\text{cm}^{-1}$ (`rms = 0.0081`); a zero-intercept power law gives $b = 1.577, c = 0.726$ (`rms = 0.0041`, **$2.0\times$ smaller RMS**); and a pure-phonon BTE ($a \equiv 0$) yields a spurious linear intercept of **$0.199\text{ mW K}^{-2}\text{cm}^{-1}$** ($93\%$ of reported intercept).
   - **Yamashita Crystal #2 ($-1.5\text{ K/h}$):** Linear fit gives $a = 0.123$ (`rms = 0.0016`) vs zero-intercept power law $c = 0.398$ (`rms = 0.0025`) — honestly showing that `#2` (like Kyoto 2010 A–B with $c = 2.0$) is *not* explained by sublinear extrapolation bias.

---

## 5. Verification: Limiting Cases and Strict Convergence Tables (+1 Step Beyond Baseline)

### 5.1 Limiting-Case Benchmarks

| Limiting Check | Analytical / Known Value | Computed Value | Error |
|---|---:|---:|---:|
| Zolotarev $P_{0.5}(s)$ vs. exact Lévy–Smirnov (40 pts) | Exact closed form | Max rel. err. | **$2.32 \times 10^{-14}$** |
| Direct Laplace transform $\int P_{0.6}(s)e^{-sx}ds = e^{-x^{0.6}}$ | Exact identity | Max abs. err. | **$1.22 \times 10^{-15}$** |
| Clean SFS Landauer conductance ($M = 24, 48, 72, 96$) | Exact integers $21, 41, 61, 81$ | $21.000000, \dots, 80.999999$ | **$< 10^{-6}$** |
| $C_6$ Dirac universal Kubo isotropy at $t'=1$ | $\kappa_{xx} = \kappa_{yy} = 0.006560$ | $0.006560, 0.006560$ | **$< 10^{-12}$** |
| $C_6$ Dirac Kubo ($N_k = 640$) vs. analytical at $t'=0.907$ | $0.006779, 0.006366$ | $0.006779, 0.006365$ | **$0.02\%$** |
| Spectral BTE Debye boundary limit ($L = 120\,\mu\text{m}$) | $\frac{1}{3}\beta_V V_D L T^2$ | Max rel. err. | **$4.09 \times 10^{-11}$** |
| Spectral BTE pure TLS / pure $T^2$ rate slopes $c$ | $1.000000$ / $0.000000$ | $1.000000$ / $0.000000$ | **$< 10^{-6}$** |
| 4-level Boltzmann random-singlet $H \to 0$ limit ($\alpha_s = 0, 0.3, 0.5$) | $\Delta\kappa(H\to 0) = 0$ | Max rel. err. | **$< 10^{-9}$** |

### 5.2 Convergence Tables (Each Including One Resolution/Size Step Beyond Reported Baseline)

#### Table 5.2a — Module 1 Quadrature ($N_\phi = 1600 \to \mathbf{3200}$) and Lattice-Size ($L = 32 \to \mathbf{40}$) Convergence

| $N_\phi$ | $P_{0.6}(1)$ | $s_{90}/s_{10}$ | $\quad$ | $L$ | SFS ($W=4$) $\beta_{\mathrm{eff}}$ | $C_6$ Dirac ($W=2.5$) $\beta_{\mathrm{eff}}$ |
|---:|---:|---:|---|---:|---:|---:|
| $100$ | $0.289941260009$ | $47.51531630$ | | $12$ | $0.645$ | $0.895$ |
| $400$ | $0.289941260009$ | $47.51531632$ | | $16$ | $0.677$ | $0.908$ |
| $1600$ (baseline) | $0.289941260009$ | $47.51531632$ | | $24$ | $0.681$ | $0.923$ |
| **$3200$ (+1 beyond)** | **$0.289941260009$** | **$47.51531632$** | | $32$ (baseline) | $0.692$ | $0.941$ |
| | | | | **$40$ (+1 beyond)** | **$0.688$** | **$0.922$** |

#### Table 5.2b — Module 2 Kubo Mesh ($N_k = 480 \to \mathbf{640}$), Wall Width ($M = 72 \to \mathbf{96}$), and MacKinnon–Kramer Strip Width ($M = 48 \to \mathbf{64}$, Physical $\Lambda_M = \lambda_M / (M a_0)$)

| $N_k$ | $\kappa_{xx}^{\mathrm{Dirac}}/T$ | $\kappa_{yy}^{\mathrm{Dirac}}/T$ | $\quad$ | $M_{\mathrm{wall}}$ | $T_{\mathrm{wall}}$ ($\delta t=-20\%, V=0.2$) | $\quad$ | $M_{\mathrm{MK}}$ | SFS $W=8$ $\Lambda_M$ ($\lambda_M/a_0$) | $C_6$ Dirac $W=5$ $\Lambda_M$ ($\lambda_M/a_0$) | $C_6$ Dirac $W_b=1$ $\Lambda_M$ ($\lambda_M/a_0$) |
|---:|---:|---:|---|---:|---:|---|---:|---:|---:|---:|
| $120$ | $0.008917$ | $0.008374$ | | $24$ | $0.9477$ | | $12$ | $0.570$ ($6.8 \pm 0.2$) | $2.137$ ($25.6 \pm 2.0$) | $1.864$ ($22.4 \pm 1.7$) |
| $240$ | $0.006826$ | $0.006410$ | | $48$ | $0.9593$ | | $20$ | $0.453$ ($9.1 \pm 0.4$) | $1.678$ ($33.6 \pm 3.0$) | $1.618$ ($32.4 \pm 3.3$) |
| $360$ | $0.006780$ | $0.006366$ | | $72$ (base) | $0.9625$ | | $32$ | $0.367$ ($11.7 \pm 0.9$) | $1.031$ ($33.0 \pm 3.5$) | $1.211$ ($38.7 \pm 3.1$) |
| $480$ (base) | $0.006779$ | $0.006365$ | | **$96$ (+1)** | **$0.9640$** | | $48$ (base) | $0.288$ ($13.8 \pm 1.1$) | $0.987$ ($47.4 \pm 6.2$) | $1.155$ ($55.4 \pm 11.1$) |
| **$640$ (+1)** | **$0.006779$** | **$0.006365$** | | | | | **$64$ (+1)** | **$0.216$ ($13.8 \pm 1.5$)** | **$0.828$ ($53.0 \pm 9.2$)** | **$0.961$ ($61.5 \pm 10.8$)** |

#### Table 5.2c — Module 3 Spectral BTE Quadrature Convergence ($N_{\mathrm{quad}} = 800 \to \mathbf{1600}$, Mixed Rate)

| $N_{\mathrm{quad}}$ | $\kappa/T(0.1\text{ K})$ | $\kappa/T(0.3\text{ K})$ | $\kappa/T(1.5\text{ K})$ | Max Rel. Change vs. Previous |
|---:|---:|---:|---:|---:|
| $50$ | $0.044011688883$ | $0.096650342562$ | $0.149064357075$ | — |
| $200$ | $0.044011688883$ | $0.096650342562$ | $0.149064357075$ | $9.8 \times 10^{-15}$ |
| $800$ (baseline) | $0.044011688883$ | $0.096650342562$ | $0.149064357075$ | $3.1 \times 10^{-14}$ |
| **$1600$ (+1 beyond)** | **$0.044011688883$** | **$0.096650342562$** | **$0.149064357075$** | **$9.40 \times 10^{-14}$** |

---

## 6. Weakest Step and What Remains Open

- **Weakest steps:**
  1. *Non-interacting spinon localization approximation:* Our RGF localization lengths treat spinons as non-interacting fermions in orthogonal class AI, neglecting dynamic U(1) gauge-field fluctuations (which act as an inelastic dephasing/interaction bath cutting off weak localization at $\ell_\phi(T)$ and modifying spinon–phonon vertex screening as in `1303.0772`) and spin-spin interaction effects in the localized regime (where strong disorder can drive a crossover to a disordered valence-bond/random-singlet or spin-glass phase rather than non-interacting Anderson localization). Our $\kappa_0(\ell_\phi)/T$ projection therefore depends on $\ell_\phi(0.1\text{ K}) \gtrsim 0.3\text{–}0.5\,\mu\text{m}$ (though at $W_{\mathrm{site}} \ge 5\text{–}6$, $\kappa_0/T$ is already below Sherbrooke's bound at $L_{\mathrm{phys}} = 40\text{ nm}$ even before macroscopic localization).
  2. *Microscopic origin of the 2–8× cooling/setup variation:* Our attribution cleanly bounds the cooling/mounting-stress contribution to phonon scattering ($12\%\text{–}88\%$ of $\Gamma_{\mathrm{extra}}$ depending on whether Yamashita `#1` slow or Sherbrooke/Fudan unstressed crystals set the intrinsic baseline) and rules out dislocations ($>16{,}000\times$ above XRD FWHM) and open microcracks (excluded by $\rho$ invariance), but does not microscopically compute the exact elastic strain-field distribution produced by thermal-contraction lead clamping (`2201.07073`) or why Kyoto 2010 Samples A–B exhibited $\kappa_0/T = 1.1\text{–}1.9\text{ mW K}^{-2}\text{cm}^{-1}$ with clean $c = 2.0$ boundary-limited phonons at `-10 K/h`.
  3. *Phenomenological Korringa NMR mapping:* Relating local NMR relaxation strictly via $W_i \propto [\rho_i(E_F)]^2$ neglects spatial fluctuations of antiferromagnetic spin-susceptibility enhancements $\chi''(\mathbf{q}, \omega_0)$ and hyperfine form-factor anisotropy across the 4 inequivalent $^{13}\text{C}$ sites (`2201.07073` notes $\le 10\%$ static hyperfine spread, far too small to cause $\beta = 0.60$, where $W_{90}/W_{10} = 47.5$).
- **What remains open:** Measuring thermal conductivity **below $70\text{ mK}$** and **sub-kelvin $^{13}\text{C}$-NMR ($\beta(T)$)** on the *same* stress-free single crystal (with non-clamping contacts) under controlled cooling rates (`-0.4` vs `-150 K/h`) and uniaxial strain, directly testing whether $\beta(T)$ changes between "high-$\kappa$" and "low-$\kappa$" crystals and distinguishing dirty-spinon Pippard scattering ($\ell_s \lesssim 3\text{ nm}$) from non-magnetic cation/singlet-singlet TLS via low-frequency ($0.1\text{–}10\text{ GHz}$) ultrasound attenuation.

---

## 7. Reproduction Command and File Manifest

All code and data reside in `submission/PC-001477/`:
- `nmr_inhomogeneity.py` — Zolotarev Lévy stable inversion, ED LDOS $\to \beta_{\mathrm{eff}}(W)$ calibration (SFS and $C_6$ staggered $(0,\pi)$-flux Dirac), macroscopic domain-wall control, and random-singlet NMR test.
- `spinon_localization.py` — Clean SFS and $C_6$ Dirac benchmarks (analytic + Kubo), RGF planar domain-wall transmission, MacKinnon–Kramer localization lengths, Landauer $\kappa_0(L)/T$ (`GEOM_SQ = sqrt(3)/2`, `d_slice = 0.6262 nm`), 2D scaling extrapolation, and twisted-BC $10\text{ T}$ DOS/specific-heat audit.
- `phonon_transport_bte.py` — Converged spectral Callaway/BTE solver, dual-velocity (`V_DEBYE` and `V_FUJIYAMA`) 3-phonon calibration, XRD dislocation exclusion bound, exact 4-level Boltzmann $10\text{ T}$ phonon-scattering tests, Pippard $\ell_s$ profile likelihood, dataset attribution, and 300-DPI linear-extrapolation bias audit.
- `run_all.py` — Master single-command reproduction script asserting all limiting cases and writing `summary_results.json`.

**Exact reproduction command** (single-threaded, $< 300\text{ MB}$ RAM, $\sim 75\text{ s}$ wall time):
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
    python3 submission/PC-001477/run_all.py
```
