# PC-015779: Do Solar and Terrestrial Records Exclude a Recent Step in Newton's Constant?

**Verdict: `result`** — Under a **universal** recent step in Newton's constant $G$ (with fixed non-gravitational constants and no local screening), self-consistent 1D modeling of **(1) the Sun** (Henyey relaxation with Iglesias & Rogers 1996 OPAL Type-1 + Ferguson 2005 opacities, Debye–Hückel + degeneracy EOS, exact H/HeI/HeII Saha outer envelope, gravothermal $-T\,ds/dt$, and full $(Y_0, \alpha_{\rm MLT})$ recalibration), **(2) the Earth–Moon system** (PREM elastic and nonlinear Birch–Murnaghan compressible self-gravitating fluid Earth $I(G)$, coupled spin–orbit angular-momentum conservation, tidal dissipation with 2-bin free non-negative ocean efficiency, and `SI-yr` vs `405-kyr` cyclostratigraphic clock distinction), and **(3) Phanerozoic paleoclimate** (1D diffusive Budyko–Sellers EBM calibrated to the 85-stage PhanDA reconstruction, Judd et al. 2024) excludes **all four** literature benchmarks:

| Benchmark | Fiducial Joint (1-dof) | Recal. Sun Joint (Method B) | Ultra-Conservative Bound | 95% / 3σ / 5σ Upper Limit on $+\Delta G/G_0$ (Fid. \| Ultra-Cons.) |
|---|---:|---:|---:|---|
| **EGSM** (+4%, 73 Myr) | **10.62σ** ($\Delta\chi^2=112.79$) | 27.63σ ($\Delta\chi^2=763.31$) | **4.33σ** ($\Delta\chi^2=18.71$) | 1.06% / 1.57% / 2.51% \| 1.98% / 2.87% / 4.55% |
| **Banik min** (+5%, 130 Myr) | **14.88σ** ($\Delta\chi^2=221.56$) | 32.35σ ($\Delta\chi^2=1046.37$) | **5.61σ** ($\Delta\chi^2=31.51$) | 1.05% / 1.55% / 2.48% \| 1.96% / 2.84% / 4.37% |
| **PR25** (+5%, 150 Myr) | **14.82σ** ($\Delta\chi^2=219.72$) | 32.36σ ($\Delta\chi^2=1047.37$) | **5.65σ** ($\Delta\chi^2=31.93$) | 1.04% / 1.53% / 2.47% \| 1.95% / 2.82% / 4.18% |
| **OGSM** (+11%, 130 Myr) | **37.22σ** ($\Delta\chi^2=1385.46$) | 71.96σ ($\Delta\chi^2=5178.04$) | **14.75σ** ($\Delta\chi^2=217.43$) | (same $t_{\rm step}=130$ Myr row) |

Even **individually**: the recalibrated 1D OPAL Sun alone (using only surface helium shift $\Delta Y_s$ and helioseismic $r_{02}$ age with a 0.30 Gyr systematic floor — *without* the convection-zone base shift $\Delta r_{\rm cz}$) excludes EGSM at **5.66σ**, +5% at **7.15–7.21σ**, and OGSM at **23.36σ**; maximally temporally correlated ($N_{\rm eff}=1$) PhanDA paleoclimate alone excludes them at **7.34–27.07σ** under OPAL $\gamma_L=6.642$ (**3.59–11.95σ** even under $G^4$ and classic $B=2.09\text{ W m}^{-2}\text{ K}^{-1}$); and Earth rotation with `SI-yr` radioisotopic anchor and 2-bin free $Q$ (PDG-scaled by $\chi^2_{\rm null}/{\rm dof}=9.17$) yields **2.39σ / 4.13σ / 4.13σ / 23.79σ** (while pure `405-kyr` eccentricity-anchored precession + $t_{\rm dw}=72$ Ma gives a genuine Earth-only blind spot at +4–5%, **0.00σ**, still **3.87σ** at OGSM +11%).

> **Scope statement.** These exclusions apply strictly to a *universal* step in the dimensionless gravitational coupling (at fixed $\alpha_{\rm em}, m_e, m_p, \hbar, c$, nuclear reaction rates, and fixed terrestrial elastic Love number $k_2$) affecting solar, planetary, and orbital gravity equally over the past ~20–300 Myr without screening or concurrent fine-tuned non-gravitational shifts. External red-dwarf (Sakstein & Desmond 2026) and CMB+BAO+BBN (Lamine et al. 2025) bounds are cited as **context only** and are *not* included in our $\chi^2$.

---

## 1. Literature Context & Audit of Prior Disputed Claims

Four primary papers define the dispute (all primary LaTeX/PDF/XML sources opened and read in full where noted):

1. **Banik, Desmond & Samaras (2025, MNRAS 539, 1553–1561; `arXiv:2411.15301`)**: Read `GSR.tex` + `GSR.bbl`. Evaluates a minimum plausible 5% drop in $G$ at ~130 Myr ago. Crucially, they explicitly use **$L_\odot \propto G^{5.6}$** (`GSR.tex:257`, citing Degl'Innocenti et al. 1996, *as cited in* Banik et al. 2025 — we do not quote Degl'Innocenti's Appendix A directly since the archived PS yielded no extractable text) and note $T_\oplus \propto G^{1.9}$ (not Teller's $G^{9/4}$ from $L\propto G^7$). They explicitly flag two caveats: (1) they did not recalibrate a solar evolution model with varying $G$, and (2) they performed no formal goodness-of-fit/hypothesis test on paleoclimate or geochronometry. Both caveats are resolved here.
2. **Perivolaropoulos & Ruchika (2025; PRD 113, 023501, 2026; `arXiv:2508.04395`)**: Read `GSM_article.tex` + `GSM_article.bbl`. Re-examines a ~4–5% step at ~130–150 Myr and concludes GSM remains viable. Our line-by-line audit identifies six concrete quantitative errors in `GSM_article.tex`:
   - **(a) Misattribution of $G^7$**: Line 243 asserts Banik et al. used $L_\odot \propto G^7$, whereas `2411.15301` explicitly used $G^{5.6}$.
   - **(b) Gas-sphere Earth approximation**: Line 252 argues Earth 150 Myr ago behaved as a "fluid-like body" preserving days/year ($R\propto G^{-1}, I\propto G^{-2}, T_{\rm day}\propto G^{-2}$). We prove via PREM elastostatics and nonlinear Birch–Murnaghan hydrostatics (Section 3) that even a **zero-rigidity fluid** silicate/iron Earth has $\alpha_R = -0.060, \alpha_I = -0.168$ (~12× smaller than an ideal $\gamma=5/3$ gas polytrope!) because Earth's effective compressibility exponent is $\gamma_{\rm eff}=K_S/P\approx 3.9\text{–}7.4$, not $5/3$.
   - **(c) Tidal stress scaling algebra error**: Lines 559–561 write $\sigma_{\rm tidal}\propto F_{\rm tidal}/R_\oplus^2 \propto G^5$ for *both* fluid and rigid-Earth ($R_\oplus\propto G^0$) limits. Exact scaling is $\sigma_{\rm tidal} \propto G/(a^3 R_\oplus) \propto G^{4-\alpha_R}$, giving $G^5$ only for the gas-sphere ($\alpha_R=-1$), **$G^4$ for rigid Earth ($\alpha_R=0$)**, and **$G^{4.060}$ for fluid BM3 Earth**.
   - **(d) Blackbody temperature exponent & gradual-trend conflation**: Lines 461–473 write $T_\oplus \propto G^{5/4}$ under $L\propto G^4$, yielding $G_2/G_1 = (283.15/305.35)^{4/5} = 0.9414$ from a supposed $32.2\to 10^\circ\text{C}$ drop over 100 Myr. Correcting for $r\propto G^{-1}$ ($S\propto L/r^2 \propto G^{\gamma_L+2}$) gives $T_{\rm bb}\propto G^{1.50}$ for $G^4$ ($G_2/G_1=0.9509$), $G^{1.90}$ for $G^{5.6}$ ($0.9611$), and $G^{2.16}$ for our OPAL $\gamma_L=6.642$ ($0.9657$). Worse, PhanDA shows Earth *warmed* by $+4.04^\circ\text{C}$ from 135.2 Ma ($28.25^\circ\text{C}$) to 52.0 Ma ($32.28^\circ\text{C}$), and the $-18.29^\circ\text{C}$ cooling occurred 52→0 Ma tracking $\ln\text{CO}_2$ ($1183\to 276$ ppm; $r=0.8938$ vs $0.1346$ for a 130 Myr step).
   - **(e) Helioseismic age inconsistency**: Line 419 itself computes $\text{Age}_{\rm helio}^{\rm GSM} = 4.567(1+0.22\times 0.997) = 5.57\pm 0.12$ Gyr even under $G^4$ (already ~8σ above Dziembowski et al. 1999's $4.66\pm 0.11$ Gyr and well above Bétrisey et al. 2024's $5.12$ Gyr ceiling), yet declines to exclude it. Lines 385 and 408 also inconsistently quote Bonanno & Fröhlich (2015) as $4.58\pm 0.06$ vs $4.58\pm 0.006$ Gyr.
   - **(f) CMB+BAO citation choice**: Lines 279–283 and 354 quote Lamine et al. (2025, `arXiv:2407.15553`, Table 1 `tab:lambdaG`) row `P20 TTTEEE + BAO DESI` ($\lambda_G=1.010\pm 0.011$, $G/G_0=1.020\pm 0.022$) rather than the baseline row `P20 TTTEEE + BAO DESI + BBN` ($\lambda_G=1.0056\pm 0.0091$, $G/G_0=1.0112\pm 0.0183$, 95% C.L. $[0.975, 1.048]$; `main.tex:209-210,231`).
3. **Sakstein & Desmond (2026, `arXiv:2610.04048`, Zenodo `23093223`)**: Read `main_v4.tex`. Defines **OGSM** (+11%, 130 Myr) and **EGSM** (+4%, 73 Myr) and excludes them from 8 detached eclipsing red dwarfs at 4.0σ and 3.1σ (1.90σ / 2.45σ without J2343+29). Does not redo solar, Earth–Moon, or paleoclimate modeling.
4. **Cai & Wang (2026, `arXiv:2606.20434`, RAA 26, 084011)**: Searched G-step passages; treats solar/terrestrial viability as open.
5. **Later work search (up to Dec 2026)**: Searched arXiv, CrossRef, EuropePMC, OpenAlex, Semantic Scholar, and GitHub for follow-ups to `2411.15301`, `2508.04395`, `2610.04048`, `2407.15553`, and `de Winter+2020`/`Huang+2024`. Only Hu et al. (`arXiv:2612.12937`, 8 Dec 2026; Pantheon+ $M_B$ step tests, unrelated to solar/terrestrial physics) appeared in late 2026. No prior unified 1D OPAL solar + compressible PREM + PhanDA EBM statistical study was found.

**Additional observational inputs opened & verified**:
- **Connelly et al. (2012)** (*Science* 338, 651–655): CAI Pb–Pb age $4567.30 \pm 0.16$ Myr.
- **Dziembowski et al. (1999)** (A&A 343, 990; `astro-ph/9809361`): $t_{\rm seis}=4.66\pm 0.11$ Gyr.
- **Bétrisey et al. (2024)** (A&A 688, L17; `arXiv:2407.15655`): 26.5 yr BiSON/GOLF solar cycles 23–24 show 168–319 Myr (3.5–6.5%) activity swings, ~0.30 Gyr surface-effect offset, ages ~4.72–5.06 Gyr (all $<5.12$ Gyr).
- **Farhat et al. (2022)** (A&A 665, L1; `arXiv:2207.00438` Tables 1–2): cyclostratigraphy `p_arcsec_yr` (`Walvis Ridge 55 Ma`, `Lucaogou(b) 270 Ma`, `Yangtze 445 Ma`, `Alum shale 493 Ma`, `Luoyixi 500 Ma`, plus Proterozoic `Xiamaling 1400 Ma`, `Joffre 2460 Ma`) and `smo/yr` tidal rhythmites (`Mansfield 310 Ma`, `Elatina 620 Ma`). `Lucaogou(a)` (268 Ma) is omitted in the primary fit to avoid double-counting the same formation with `Lucaogou(b)` (which is tighter).
- **Huang et al. (2024)** (PNAS 121, e2317051121; EuropePMC `PMC11331090`): 245 Ma $p = 56.7 \pm 2.26$ arcsec/yr, LOD $= 22.6^{+0.46}_{-0.45}$ hr.
- **de Winter et al. (2020)** (*PaPa* 35, e2019PA003723; OA PDF): Late Campanian ($83.6\pm 0.5$ to $72.1\pm 0.2$ Ma) *Torreites sanchezi* rudist bivalve, Samhan Fm., Oman. Verbatim quotes (`p. 11–12`): chemical layer counting `373 ± 12`, 92%-preservation-corrected cycle length `376 ± 3.6` (raw `346 ± 3.3`), visual `367 ± 22` (raw `338 ± 20`), composite **`372 ± 8.4` days/yr**.
- **Judd et al. (2024)** (*Science*, `PhanDA_GMSTandCO2_percentiles.csv` from `EJJudd/PhanDA`): 85 Phanerozoic stages (0.00585–481.965 Ma) with GMST and $\text{CO}_2$ 5/16/50/84/95 percentiles.

---

## 2. Module 1: 1D Self-Consistent Solar Structure, Evolution & Helioseismology (`solar_model.py`)

### 2.1 Equations & Microphysics
We solve the four coupled 1D Lagrangian stellar-structure ODEs on a non-uniform mesh $q = m/M_\odot \in [10^{-6}, 0.9999]$ (midpoint-centered, exact spherical-shell volume $r_{j+1}^3 - r_j^3 = 3\,\Delta m/(4\pi \bar\rho)$) via a 12-color banded Henyey Newton–Raphson solver (`kl=ku=5`, zero overlap):
$$\frac{dr}{dm}=\frac{1}{4\pi r^2\rho},\quad \frac{dP}{dm}=-\frac{G(t)m}{4\pi r^4},\quad \frac{dL}{dm}=\epsilon_{\rm pp}+\epsilon_{\rm CNO}-T\frac{ds}{dt},\quad \frac{dT}{dm}=-\frac{G(t)mT}{4\pi r^4 P}\nabla,$$
with Kippenhahn–Weigert mixing-length theory ($\alpha_{\rm MLT}$) smoothly blended with $\nabla_{\rm rad}$, implicit backward-Euler gravothermal energy $-T\,ds/dt$ resolving the post-step Kelvin–Helmholtz transient on log-spaced Myr substeps (`0.05 Myr` to `t_step`), and predictor–corrector hydrogen depletion ($Q_{\rm pp}=6.30\times 10^{18}$, $Q_{\rm CNO}=6.00\times 10^{18}\text{ erg/g}$; Adelberger et al. 2011 / Kippenhahn & Weigert Ch. 18 pp-I/II/III + CNO rates, giving $1.0023\,L_\odot$ integrated on Model S).

- **Interior EOS**: Ideal gas + radiation + weak Fermi–Dirac electron degeneracy (`f_deg = 1 + 0.1768 dp/(1+0.15 dp)`) + Debye–Hückel Coulomb pressure correction $P_{\rm DH} = -\frac{e^3}{3}\sqrt{\frac{\pi}{k_B T}}(\rho\zeta/m_u)^{3/2}$ (round-trip inversion error `1.89e-16`), with $\beta = (P_{\rm gas}+P_{\rm deg,extra}+P_{\rm DH})/P_{\rm tot}$ so $\Gamma_1 = 1.666$ in the fully ionized core.
- **Outer envelope ($q\in [0.9999, 1.0]$)**: Coupled via inward $\ln P$ RK2 integration from the Eddington gray photosphere ($\tau=2/3$) using an **exact H (13.6 eV), He I (24.6 eV), He II (54.4 eV) Saha ionization EOS** + OPAL/Ferguson + MLT. Accelerated during Newton steps with a cached $11\times 11$ bilinear table over $R\in[0.65,1.45]R_\odot, L\in[0.35,4.50]L_\odot$ and verified against the exact envelope ODE (`rel_err(R_surf) = 7.64e-4`).
- **Opacity**: Real **Iglesias & Rogers (1996) OPAL Type-1** (`GS98hz`, `GN93hz`) smoothly blended below $\log_{10} T=4.2$ with **Ferguson et al. (2005)** (`data/opal_ferg_solar.npz`, unscaled `f_kappa=1.0`). Validated against Christensen-Dalsgaard et al. (1996) **Model S** (`0.01 < r/R < 0.995`): `opal_GN93` RMS = **0.0178 dex** (4.19%, max 0.0521 dex), `opal_GS98` RMS = **0.0216 dex** (vs `kramers_es` 0.609 dex).

### 2.2 Calibration vs Model S & Opacity-Law Scaling $\gamma_L = d\ln L/d\ln G$
With fixed Model S composition $X(m)$ (`opal_gn93`, $Z_0=0.0196$, $\alpha_{\rm MLT}=1.85$, $N=120$), the solver converges in 5 iterations (`err = 7.37e-9`) with interior sound-speed RMS **0.13%** ($<0.70R$), **0.14%** ($<0.90R$), **0.20%** ($<0.95R$), $T_c=15.59$ MK, $\rho_c=151.2\text{ g cm}^{-3}$, and $r_{\rm cz}/R=0.7141$. At $\alpha_{\rm MLT}=1.80$ across $N=120\to 240\to 480$ (`opal_gn93`, $Z_0=0.0196$), the static Model S $X(m)$ convergence check gives `err=9.66e-9`, $r_{\rm cz}/R=0.7169\to 0.7154\to 0.7189$, and fixed-composition $\gamma_L=6.635\to 6.597\to 6.586$ ($<0.8\%$ drift, as independently checked during review).

Calibrating $(Y_0, \alpha_{\rm MLT})$ at constant $G_0$ and $Z_0=0.0196$ (`opal_gs98`, $N=120$, no gravitational settling/diffusion) to $t_\odot = 4.56730$ Gyr yields:
- $Y_0 = 0.2876$, $\alpha_{\rm MLT}=1.788$, $L=1.00061\,L_\odot$, $R=0.99971\,R_\odot$, $T_c=15.79$ MK, $\rho_c=156.4\text{ g cm}^{-3}$, $X_c=0.3127$, $r_{\rm cz}/R=0.7383$, $\Delta\nu_0=142.44\ \mu\text{Hz}$, $\delta\nu_{02}=8.30\ \mu\text{Hz}$, $r_{02}=\delta\nu_{02}/\Delta\nu_0=0.05825$.
- vs Model S (`0.02 < r/R < 0.95`): **RMS($\delta c_s/c_s$) = 0.37%**, RMS($\delta T/T$) = 1.25%, RMS($\delta\ln\rho$) = 8.00% (Model S asymptotic values: $\Delta\nu_0=139.15\ \mu\text{Hz}$, $\delta\nu_{02}=9.95\ \mu\text{Hz}$, $r_{02}=0.07150$).
- Constant-$G$ helioseismic clock around 4.567 Gyr ($3.5\text{–}6.5$ Gyr): $dr_{02}/dt = -0.02210\text{ Gyr}^{-1}$, $dX_c/dt = -0.0848\text{ Gyr}^{-1}$.

| Opacity Mode | $f_\kappa$ | $\gamma_L$ (ZAMS) | $\gamma_L$ (fixed $X(m)$) | $\gamma_L$ (evolved 4.57 Gyr) | $T_c$ (MK) | $r_{\rm cz}/R$ |
|---|---:|---:|---:|---:|---:|---:|
| **`opal_gs98` (fiducial)** | 1.00 | **6.855** | **6.642** | **9.690** | 15.79 | 0.7383 |
| `opal_gn93` | 1.00 | 6.859 | 6.651 | 9.699 | 15.73 | 0.7385 |
| `opal_gs98`, low-$Z$ (0.015) | 1.00 | — | **6.673** | — | — | 0.7543 |
| `kramers_es` (toy, fixed $Y_0,\alpha$) | 0.16 | 7.563 | **7.419** | 11.898 | 15.79 | 0.9143 |
| `thomson` (toy, fixed $Y_0,\alpha$) | 9.00 | **4.002** | **3.966** | 5.195 | 17.93 | 0.9129 |

*Cross-check:* Pure Thomson scattering reproduces Adams (2008) $L\propto G^4$ to **0.05%** at ZAMS (`4.002`) and **0.85%** at fixed $X(m)$ (`3.966`); Kramers+es approaches the classic Teller limit (`7.419` vs pure Kramers analytic `7.77`, lowered slightly by electron scattering). Real OPAL radiative-interior derivatives on Model S ($r/R=0.05\text{–}0.50$: $\alpha=\partial\ln\kappa/\partial\ln\rho\approx 0.39\text{–}0.44$, $\beta=\partial\ln\kappa/\partial\ln T\approx -1.93\text{ to }-3.26$) plug into exact homology $\gamma_L=(4-\beta)-(3\alpha+\beta)(4-\beta-\nu)/(\nu+3+3\alpha+\beta)$ ($\nu=4.5$) to give $6.09\text{–}8.34$, dead-center on our full 1D Henyey value **6.642** (and steeper than Banik et al.'s 5.6!).

### 2.3 Benchmark Solar Results (Method A Fixed & Method B Fully Recalibrated)
We evaluate both **Method A** (fixed constant-$G$ calibrated $Y_0,\alpha_{\rm MLT}$) and **Method B** (full 2D Newton recalibration of $Y_0,\alpha_{\rm MLT}$ to match $L(t_\odot)=1.000\pm 0.0006\,L_\odot$ and $R(t_\odot)=1.000\pm 0.0009\,R_\odot$, closing Banik+2025 Caveat #1!). All differential helioseismic shifts ($\Delta Y_s$, $\Delta r_{\rm cz}$) are computed relative to our own calibrated SSM so the shared missing-settling offset ($r_{\rm cz}: 0.738$ vs $0.713$; $Y_s: 0.288$ vs $0.249$) cancels. Note: had gravitational settling been included, EGSM Method B's $Y_s$ shift ($-0.0130$) would drop $Y_s$ from $0.2485$ to $\approx 0.2355$, **below primordial BBN $Y_p\approx 0.245$** (and OGSM to $\approx 0.2077$!).

| Benchmark | Method A: $X_c$ | $t_{r02}$ / $t_{X_c}$ (Gyr) | $L_{\rm pre}\!\to\!L_{\min}$ (@Myr) $\!\to\!L_{\rm end}$ | Method B: $Y_0$ ($\Delta Y_s$) | $\Delta r_{\rm cz}$ | $t_{r02}$ (Gyr) | $\Delta\chi^2$ ($Y_s$+age30 \| +$r_{\rm cz}$) | $L_{\rm pre}\!\to\!L_{\min}$ |
|---|---:|---:|---|---:|---:|---:|---:|---|
| Null (const $G$) | 0.313 | 4.57 / 4.57 | 1.001 $\to$ 1.001 $\to$ 1.001 | 0.2876 (+0.0000) | +0.0000 | 4.57 | 0.0 \| 0.0 | 1.001 $\to$ 1.001 |
| **EGSM** (+4%, 73 Myr) | 0.176 | 6.76 / 6.20 | 1.447 $\to$ 1.074 (@0.71) $\to$ 1.131 | 0.2746 ($-0.0130$) | $-0.0259$ | **5.85** | **32.0 (5.66σ)** \| 703.7 (26.53σ) | 1.285 $\to$ 0.972 |
| **Banik min** (+5%, 130 Myr) | 0.133 | 7.72 / 6.71 | 1.581 $\to$ 1.085 (@0.87) $\to$ 1.174 | 0.2713 ($-0.0163$) | $-0.0297$ | **6.22** | **51.9 (7.21σ)** \| 935.3 (30.58σ) | 1.360 $\to$ 0.961 |
| **PR25** (+5%, 150 Myr) | 0.135 | 7.67 / 6.69 | 1.577 $\to$ 1.083 (@0.92) $\to$ 1.173 | 0.2714 ($-0.0162$) | $-0.0297$ | **6.20** | **51.1 (7.15σ)** \| 934.6 (30.57σ) | 1.358 $\to$ 0.958 |
| **OGSM** (+11%, 130 Myr) | **0.000** | 7.37* / 8.28 | 2.983 $\to$ 1.359 (@0.87) $\to$ 1.668 | 0.2468 ($-0.0408$) | $-0.0577$ | **10.64** | **545.6 (23.36σ)** \| 3879.7 (62.29σ) | 1.880 $\to$ 0.937 |

*\*At $\Delta G/G_0 \ge +9\%$ in Method A, the Sun completely exhausts core hydrogen ($X_c=0.000$), entering shell burning so the asymptotic $r_{02}$ reverses direction (Fig. 1, right panel). Our 2D joint likelihood therefore uses the strictly monotonic, recalibrated **Method B** $\Delta t_{\rm seis}(r_{02})$.*

**New dynamical finding (gravothermal dip):** Resolving $-T\,ds/dt$ across the step reveals that adiabatic expansion on dropping $G$ abruptly quenches core fusion ($T_c$ drops by $\approx -2\Delta G/G$), driving solar luminosity to a **deep minimum $L_{\min}$ at $0.71\text{–}0.92$ Myr post-step** ($-26\%$ for EGSM, $-31\%$ for +5%, $-54\%$ for OGSM relative to $L_{\rm pre}$) that overshoots *below* $L_{\rm end}$ by 5–18%, before recovering on a $\sim 15$ Myr Kelvin–Helmholtz timescale (Fig. 1, middle).

**Solar age error bars cross-check:**
- Against Dziembowski et al. (1999) ($\sigma=0.11$ Gyr): Method A gives **19.89σ / 28.67σ / 28.20σ / 25.46σ**.
- Against Bétrisey et al. (2024) conservative $\sigma=0.30$ Gyr systematic floor: Method A gives **7.29σ / 10.51σ / 10.34σ / 9.33σ**; Method B gives **4.27σ / 5.50σ / 5.44σ / 20.24σ**.
- Excess above Bétrisey's *maximum* BiSON/GOLF snapshot ($5.12$ Gyr): Method B exceeds $5.12$ Gyr by **+0.73 / +1.10 / +1.08 / +5.52 Gyr** (Method A by **+1.64 / +2.60 / +2.55 / +2.25 Gyr**). Even the ultra-conservative Thomson $G^4$ shift minus a 0.05 Gyr CAI gap gives $\Delta t = 0.726 / 0.934 / 0.934 / 2.316$ Gyr (**2.42σ / 3.11σ / 3.11σ / 7.72σ** at $\sigma=0.30$ Gyr).

---

## 3. Module 2: PREM Compressible Earth–Moon System & Rotation (`earth_moon_model.py`)

### 3.1 Compressibility & Moment-of-Inertia Scaling $I_\oplus(G)$
Using PREM (Dziewonski & Anderson 1981; `data/prem.dat`; baseline $N=435$: $M=5.97317\times 10^{24}$ kg, $R=6371.000$ km, $I/(MR^2)=0.33080$, $P_c=364.09$ GPa, $\bar\rho=5514.3\text{ kg m}^{-3}$), we solve:
- **E1 (PREM elastic solid mantle + fluid outer core)** and **E2a (linear zero-shear fluid, $\mu_S=0$)** via radial elastostatic/hydrostatic perturbation ODEs (uniform-sphere analytic check: $\alpha_R = -\rho g R/(15K)$ exact to `4.38e-5` rel. err., strictly independent of $\mu$; $\alpha_I$ to `4.52e-5`).
- **E2b (nonlinear 3rd-order Birch–Murnaghan hydrostatic fluid Earth)** across $G/G_0\in [0.95, 1.15]$ ($K'_m=4.0, K'_c=4.7$; uncompressed solid $\rho_0=4355.8\text{ kg m}^{-3}$, total $4352.0\text{ kg m}^{-3}$ — higher than Hughes 2006's $4050$ because high-$P$ bridgmanite/iron zero-$P$ extrapolation neglects low-$P$ phase transitions).
- **E2c (softened molten-Earth lower bound, $0.90 K_S, \mu=0$)** and **E3 ($n=3/2, \gamma=5/3$ Lane–Emden ideal-gas polytrope)**.

| Earth Model | $\alpha_R = d\ln R/d\ln G$ | $\alpha_I = d\ln I/d\ln G$ | $\alpha_{I,\rm mantle}$ | $\alpha_{I,\rm core}$ | $\gamma_{\rm eff}=K_S/P$ |
|---|---:|---:|---:|---:|---|
| E1: PREM elastic (solid mantle + fluid OC) | $-0.06363$ | $-0.15954$ | $-0.15390$ | $-0.20341$ | center 3.91, CMB 4.83, $5000$ km 7.35 |
| E2a: Linear zero-shear fluid ($\mu_S=0$) | $-0.05902$ | $-0.16583$ | $-0.15839$ | $-0.22376$ | — |
| **E2b: Nonlinear BM3 fluid ($K'_m=4.0, K'_c=4.7$)** | **$-0.05995$** | **$-0.16797$** | — | — | ($R_{1.05}/R_1=0.99708$, $I_{1.05}/I_1=0.99184$) |
| E2c: Softened molten ($0.90 K_S, \mu_S=0$) | $-0.06809$ | $-0.19182$ | $-0.18309$ | $-0.25986$ | — |
| E3: $n=3/2$ ideal-gas polytrope ($\gamma=5/3$) | $-1.00000$ | $-2.00000$ | — | — | 1.667 ($\xi_1=3.65375$, $C=0.20460$) |

**$K'$ sensitivity** across $(K'_m, K'_c)\in [(3.0,3.5)\text{ to }(5.0,5.5)]$: $\alpha_R\in[-0.06042, -0.05974]$ and $\alpha_I\in[-0.16951, -0.16741]$ (**<1% spread!**). Thus even zero-rigidity fluid rock/iron differs from PR25's implicit gas-sphere assumption by a factor of **11.9×** in $\alpha_I$!

### 3.2 Conservation Laws, Cyclostratigraphic Clock Distinction & Tidal Torque
Conserving Earth spin angular momentum ($I\omega = \text{const}$), Earth–Sun orbital angular momentum ($a_E\propto G^{-1}, n_E\propto G^2, \text{LOY}\propto G^{-2}$), and Earth–Moon orbital angular momentum ($a_M\propto G^{-1}, n_M\propto G^2$):
- **Solar days per year**: $N_{\rm dy} = \omega/n_E - 1 \propto G^{-2-\alpha_I}$ (forward jump pre$\to$post for BM3: **+7.472%** EGSM, **+9.378%** +5%, **+21.139%** OGSM; elastic E1: **+7.507% / +9.423% / +21.246%**; softened E2c: **+7.371% / +9.251% / +20.837%**; gas polytrope: 0.000%).
- **Sidereal months per year** (`smo/yr`, Mansfield/Elatina tidal rhythmites): $n_M/n_E \propto G^2/G^2 = 1$ (strictly $G$-invariant).
- **Tidal stress & spindown rate** (at **fixed elastic Love number $k_2$**): $\sigma_{\rm tidal}\propto G^{4-\alpha_R}$ ($G^{4.060}$ BM3; $G^4$ rigid); torque $\Gamma_{\rm constQ}\propto G^{7+5\alpha_R}$; spin-down rate $|dN_{\rm dy}/dt| = (\Gamma/I)/n_E \propto G^{5+5\alpha_R-\alpha_I}$ (const-$Q$) or $G^{5+5\alpha_R-2\alpha_I}$ (CTL, fixed $k_2$).
- **Crucial clock distinction (absent from both `2411.15301` and `2508.04395`!)**: Axial precession frequency in rad/s (radioisotopic U-Pb/Ar-Ar **SI-yr anchor**) scales with hydrostatic $H_d\propto \omega^2 R^3/G$ as $p_{\rm SI}\propto \omega R^3 a_E^{-3} \propto G^{3+3\alpha_R-\alpha_I} = G^{2.988}$ (BM3). However, when precession cycles are counted against the **405-kyr planetary eccentricity metronome** ($g_2-g_5 \propto G^2$, since all $a_i/a_j$ are $G$-invariant and $n_i\propto G^2$) *or* Earth orbital years, $p_{\rm ecc} = p_{\rm SI}/(g_2-g_5) \propto G^{1+3\alpha_R-\alpha_I} = G^{0.988}$ — **a $G^2$ cancellation!**
- **Backward tidal ODE**: Coupled RK4 integration anchored to LLR $\dot a_M = 38.2\text{ mm yr}^{-1}$ and $19\%$ solar torque fraction. Constant present-day $Q$ yields $\chi^2_{\rm null}=1130.80$ (known Phanerozoic ocean-resonance effect, Farhat+2022). Introducing **2 completely free non-negative tidal-efficiency bins** ($q_{\rm late}\ge 0$ on $[0,250]$ Ma, $q_{\rm early}\ge 0$ on $[250,520]$ Ma) drops the null fit to **$\chi^2_{\rm null}=45.86$** (`dof=5`, $q_{\rm late}=0.60, q_{\rm early}=0.50$; PDG variance scale $=45.86/5=9.17$).

| Benchmark | $\Delta N_{\rm dy}$ (BM3) | `SI_constQ` $\Delta\chi^2$ | `SI_2binQ` $\Delta\chi^2$ (PDG σ) | `ecc_2binQ` $\Delta\chi^2$ (`dw75` \| `dw72`) | `deWinter` alone (`75 Ma` \| `72 Ma` \| `78 Ma` \| `all3`) |
|---|---:|---:|---:|---:|---:|
| EGSM (+4%, 73 Myr) | +7.472% | +10288.65 | **+52.44 (2.39σ)** | +10.85 \| **$-1.27$** | +8.51 \| 0.00 \| +8.22 \| +67.53 |
| Banik min (+5%, 130 Myr) | +9.378% | +13726.99 | **+156.42 (4.13σ)** | $-5.22$ \| **$-5.22$** | 0.00 \| 0.00 \| 0.00 \| 0.00 |
| PR25 (+5%, 150 Myr) | +9.378% | +13157.23 | **+156.42 (4.13σ)** | $-4.51$ \| **$-4.51$** | 0.00 \| 0.00 \| 0.00 \| 0.00 |
| OGSM (+11%, 130 Myr) | +21.139% | +78157.86 | **+5189.54 (23.79σ)** | +14.96 \| **+14.95 (3.87σ)** | 0.00 \| 0.00 \| 0.00 \| 0.00 |

*Key insight:* Under the pure `405-kyr` anchor with 2 free $Q$ bins, a +5% step at 130–150 Myr can hide inside the 100–200 Ma observational gap ($q_{\rm late}=0.15, q_{\rm early}=0.50$, $\Delta\chi^2=-5.22$), whereas `SI-yr` yields `+156.42` even at $q_{\rm late}=q_{\rm early}=0$. For EGSM (73 Myr), lowering $q_{\rm late}\to 0$ to absorb `Walvis Ridge (55 Ma)` *worsens* `de Winter+2020` from `+8.51` (at $q_{\rm late}=1$) to **`+14.00`** (`SI_2binQ - SI_2binQ_dw72`) if the fossil is older than 73 Ma (72.1–83.6 Ma window; at 72.1–72.9 Ma it is post-step and contributes `0.00`).
- **Supplementary impulse check (not in $\chi^2$)**: Only a literal sub-year step ($<1$ yr) pumps planetary eccentricities to $e\approx |\Delta G/G|=0.04\text{–}0.11$, exceeding Venus ($0.0068$) and Earth ($0.0167$); transitions slower than $T_{\rm orb}=1$ yr are orbitally adiabatic.

---

## 4. Module 3: 1D Budyko–Sellers Paleoclimate EBM & PhanDA Fit (`paleoclimate_ebm.py`)

We solve the steady-state 1D diffusive EBM $-D\,\frac{d}{dx}[(1-x^2)\frac{dT}{dx}] + A - \Delta F_{\rm CO_2}(t) + B T = Q(t)s(x)[1-\alpha(T)]$ (`tridiagonal banded Newton`, $x=\sin\phi\in[0,1]$, $s(x)=1-0.477 P_2(x)$, $\Delta F_{\rm CO_2}=5.35\ln(\text{CO}_2/280)$, smooth $\tanh$ ice albedo $\alpha_o=0.30, \alpha_i=0.62, T_{\rm ice}=-10^\circ\text{C}, \Delta T_{\rm ice}=5^\circ\text{C}$, $D=0.44$, faint young Sun $L_{\rm std}(t)/L_0 = (1+0.38 t/t_\odot)^{-1}$).
- **Analytic North (1975) check** ($A=203.3, B=2.09, D=0.44$): $S_{\rm crit}/S_0 = 0.8958$, $x_{s,\rm crit}=0.495$; numerical hard-step ($\Delta T_{\rm ice}=0.25^\circ\text{C}, N_x=256$) gives $S_{\rm snowball}=0.8800$, $S_{\rm melt}=1.2800$.
- **PhanDA calibration (85 stages, Holocene pinned at $14.0\pm 0.4^\circ\text{C}$)**: $A=208.20\text{ W m}^{-2}$, $B=1.550\text{ W m}^{-2}\text{ K}^{-1}$, $T_{280}=16.34^\circ\text{C}$, $\text{ECS}_{2\times\rm CO_2}=5.14^\circ\text{C}$, RMS $=8.18^\circ\text{C}$, empirical unmodeled variance floor $\sigma_{\rm sys,emp}=7.65^\circ\text{C}$, $\chi^2_{\rm null,all}=79.17$ (85 stages, $\chi^2_{\rm red}=0.93$), $\chi^2_{\rm null,200}=20.92$. Calibrated hysteresis: $S_{\rm crit}=0.760$ (280 ppm), $0.735$ (850 ppm); classic $B=2.09$ (850 ppm): $S_{\rm crit}=0.840, S_{\rm melt}=1.425$.

### Two Distinct Insolation Normalizations
- **Regime 1 (Physically consistent present-day calibrated Sun $L(0)=1\,L_\odot$, $\gamma_L=6.642$)**: Pre-step insolation scales as $S_{\rm pre}/S_{\rm std}=(1+\Delta G/G_0)^{\gamma_L+2}$, yielding $1.403\text{–}2.464\,S_{\rm std}$ — **far above** the Kopparapu et al. (2013) moist/runaway greenhouse threshold ($\sim 1.015\text{–}1.10\,S_0$). Applying a smooth $285\text{ W m}^{-2}$ Simpson–Nakajima OLR cap flags runaway (`runaway_flag=True`; Newton halts at iteration-limited `1609–1620°C`, *not* a finite equilibrium — excluded from our $\chi^2$). In our joint score we use the **maximally temporally correlated $N_{\rm eff}=1$ linear-OLR jump** $\Delta T_{\rm jump}/\bar\sigma_{\rm stage}$ (single dof, assuming 100% correlated bias across all pre-step stages!).
- **Regime 2 (Counterfactual pre-step-normalized Sun, Banik+2025 framing)**: Stepping down from $S_{\rm pre}=1.0$ to $S_{\rm post}=(1+\Delta G/G_0)^{-(\gamma_L+2)}$ along the cooling branch (15-step continuation + $-5^\circ\text{C}$ perturbation stability check) with PhanDA $\text{CO}_2(t_{\rm step})$ and a carbonate-silicate weathering loop ($\tau_{\rm cs}=1$ Myr) pushes **all four benchmarks into 100% ice-covered Snowball Earth** (`dur >= 5.00 Myr`, capped at integration end `5.00 Myr`), even under $B=2.09$ and $G^4$.

| Benchmark | R1 ($\gamma_L=6.642$): $S_{\rm pre}/S_{\rm std}$ | $T_{\rm pre}$ (°C) | $\text{CO}_2^{\rm cancel}$ (ppm) | R1 $N_{\rm eff}=1$ ($\Delta T$ \| σ) | R1 $B=2.09, G^4$ $N_{\rm eff}=1$ | R2 ($B=2.09, \gamma_L$): $S_{\rm post}/S_{\rm pre}$, $T_{\rm imm}$ (sb?) |
|---|---:|---:|---:|---:|---:|---|
| **EGSM** (+4%, 73 Myr) | 1.403 | 84.2 | $1.54\times 10^{-5}$ | $61.3^\circ\text{C}$ \| **7.34σ** | $29.9^\circ\text{C}$ \| **3.59σ** | 0.713, $-50.1^\circ\text{C}$ (True) |
| **Banik min** (+5%, 130 Myr) | 1.524 | 101.1 | $6.10\times 10^{-8}$ | $79.5^\circ\text{C}$ \| **9.69σ** | $38.2^\circ\text{C}$ \| **4.67σ** | 0.656, $-54.0^\circ\text{C}$ (True) |
| **PR25** (+5%, 150 Myr) | 1.524 | 100.5 | $5.59\times 10^{-8}$ | $79.4^\circ\text{C}$ \| **9.79σ** | $38.2^\circ\text{C}$ \| **4.72σ** | 0.656, $-54.1^\circ\text{C}$ (True) |
| **OGSM** (+11%, 130 Myr) | 2.464 | 243.9 | $4.14\times 10^{-26}$ | $221.9^\circ\text{C}$ \| **27.07σ** | $97.9^\circ\text{C}$ \| **11.95σ** | 0.406, $-69.4^\circ\text{C}$ (True) |

*Regime 2 guaranteed cooling-branch Snowball thresholds ($\Delta G/G_0$):* For $\gamma_L=6.642$: **0.0375 / 0.0415 / 0.0430** (calibrated EBM, $\text{CO}_2=280/850/1200$ ppm) and **0.0395 / 0.0430 / 0.0440** (classic $B=2.09$). For $G^4$: **0.0545 / 0.0605 / 0.0620** (calibrated) and **0.0575 / 0.0620 / 0.0640** ($B=2.09$). Note: EGSM under $B=2.09, G^4$ ($S_{\rm post}=0.790$) sits inside the **bistable hysteresis band** ($<S_{\rm melt}=1.425$), so a $-5^\circ\text{C}$ cold perturbation tips it into Snowball ($T_{\rm imm}=-45.3^\circ\text{C}$, `sb=True`), whereas **0.0620** is the unperturbed bifurcation threshold.

*Unmodeled-variance note:* Uncorrelated 0–200 Ma $\Delta\chi^2$ (`dchi2_200`: `936.5 / 1048.5 / 823.2 / 8583.4` for $\gamma_L=6.642$; `114.8 / 179.7 / 148.4 / 1507.9` for $B=2.09, G^4$) are vastly larger; we report them only for reference and use **$N_{\rm eff}=1$** in the joint scores. Also note **Method B** solar $L_{\rm pre}/L_0$ (`1.285 / 1.360 / 1.358 / 1.880`) agrees closely with fixed-composition $\gamma_L=6.642$ (`1.298 / 1.383 / 1.383 / 2.000`, within 1–6%).

---

## 5. Joint Likelihood Synthesis & 2D $(\Delta G/G_0, t_{\rm step})$ Exclusion Bounds (`joint_likelihood.py`)

We combine the three independent observational sectors (Sun, Earth–Moon, Paleoclimate) under three tiers:
1. **Fiducial self-consistent**: Solar Method A ($\sigma=0.30$ Gyr Bétrisey floor) + Earth `SI_2binQ` (PDG-scaled by `9.17`) + PhanDA EBM $N_{\rm eff}=1$ ($\gamma_L=6.642$, calibrated $B=1.550$).
2. **Recalibrated Sun (Method B)**: Solar Method B ($\Delta Y_s + \Delta r_{\rm cz} + r_{02}\text{ age at }0.30\text{ Gyr}$) + Earth `SI_2binQ` (PDG-scaled) + PhanDA EBM $N_{\rm eff}=1$.
3. **Ultra-conservative adversarial lower bound**: Solar Thomson $G^4$ minus $0.05$ Gyr CAI gap ($\sigma=0.30$ Gyr) + Earth `405-kyr` `ecc_2binQ` with `de Winter` at `72 Ma` (unscaled, gives `0.00σ` for EGSM/+5%!) + PhanDA EBM $N_{\rm eff}=1$ with $G^4$ and classic $B=2.09$.

The 2D scan (`14 × 19` grid: $t_{\rm step}\in[20,300]$ Myr, $\Delta G/G_0\in[-0.04, +0.14]$) uses the **exact same `2-bin Q` Earth model** (coarse grid + `L-BFGS-B` polish; null check `45.84 / 45.85` vs `45.86` exact) and strictly monotonic **Method B** solar $\Delta t_{\rm seis}(r_{02})$ (Fig. 4). Note a minor visual loop at $\Delta G/G_0=-2\%, t_{\rm step}=250$ Myr caused by the 2-bin dissipation split boundary at `250 Ma`.

- **Negative $\Delta G/G_0 < 0$ (2σ lower bounds)**: Fiducial **$-1.90\%$** (73 Myr), **$-2.44\%$** (130 & 150 Myr); Ultra-conservative **$-3.46\%$** (73, 130, 150 Myr; reaches $2.29\sigma$ at $-4\%$).
- **Positive $\Delta G/G_0 > 0$ (2σ / 3σ / 5σ upper bounds)**: See summary table at top. At 130 Myr, even the ultra-conservative 5σ bound (**$+4.37\%$**) lies below Banik min (+5%) and far below OGSM (+11%), and the 3σ bound (**$+2.84\%$**, fiducial **$+1.55\%$**) excludes EGSM, +5%, and OGSM.
- **External context (not in $\chi^2$)**: Lamine et al. (2025) `P20 TTTEEE + BAO DESI + BBN` gives $\Delta G/G_0 \in [-2.5\%, +4.8\%]$ at 95% C.L. (consistent with our far tighter bounds, and directly excluding OGSM +11% as well); Sakstein & Desmond (2026) red dwarfs independently exclude EGSM at 3.1σ and OGSM at 4.0σ.

Figures: [fig1_solar_gstep.png](file://fig1_solar_gstep.png), [fig2_earth_prem_rotation.png](file://fig2_earth_prem_rotation.png), [fig3_paleoclimate_ebm.png](file://fig3_paleoclimate_ebm.png), [fig4_joint_exclusion_plane.png](file://fig4_joint_exclusion_plane.png).

---

## 6. Grid Convergence Tables

**Solar 1D Henyey (`+5%`, 130 Myr, Method A)** — *Mesh convergence (`N_time=30`)*:
| $N_{\rm shells}$ | $L_{\rm pre}/L_\odot$ | $L_{\rm end}/L_\odot$ | $R_{\rm end}/R_\odot$ | $X_c$ | $r_{\rm cz}/R$ | $r_{02}$ | $\Delta\nu_0$ ($\mu$Hz) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 80 | 1.63627 | 1.21758 | 1.06661 | 0.11470 | 0.74557 | $-0.02161$ | 129.86 |
| **120 (used)** | **1.58071** | **1.17386** | **1.06979** | **0.13340** | **0.73721** | **$-0.01292$** | **129.10** |
| 240 | 1.54682 | 1.14858 | 1.07225 | 0.14442 | 0.73196 | $-0.00762$ | 128.56 |

*Solar time-step convergence (`N_shells=120`)*: $N_{\rm time}=20 \to 40 \to 80$ gives $L_{\rm end}=1.17390 \to 1.17384 \to 1.17380$ (**0.005%**), $L_{\rm pre}=1.58077 \to 1.58068 \to 1.58063$ (**0.008%**), $X_c=0.13338 \to 0.13342 \to 0.13345$ (**0.05%**). The 2.1% mesh drift between $N=120$ and $N=240$ shifts $\Delta t_{\rm seis}$ by $\sim 0.2$ Gyr (small compared to the 1.28–6.07 Gyr signal).

**PREM Earth structure & BM3 hydrostatics**:
| Scale | $N_{\rm nodes}$ | $I/(MR^2)$ | $P_c$ (GPa) | $\alpha_R^{\rm el}$ | $\alpha_I^{\rm el}$ | $\alpha_R^{\rm BM3}$ | $\alpha_I^{\rm BM3}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.25 | 130 | 0.3308008 | 364.0759 | $-0.0636338$ | $-0.1595275$ | $-0.0599418$ | $-0.1679493$ |
| 0.50 | 227 | 0.3307998 | 364.0865 | $-0.0636344$ | $-0.1595351$ | $-0.0599481$ | $-0.1679680$ |
| **1.00 (used)** | **435** | **0.3307996** | **364.0891** | **$-0.0636346$** | **$-0.1595370$** | **$-0.0599496$** | **$-0.1679727$** |
| 2.00 | 857 | 0.3307995 | 364.0898 | $-0.0636346$ | $-0.1595375$ | $-0.0599500$ | $-0.1679739$ |
| 4.00 | 1701 | 0.3307995 | 364.0899 | $-0.0636346$ | $-0.1595376$ | $-0.0599501$ | $-0.1679742$ |

**Tidal RK4 ODE (`+5%`, 130 Myr)**: $N_{\rm sub}=200\to 500\to 1000\to 2000\to 4000$ gives $p_{245}=68.07912\to 68.07908\to 68.07907\to 68.07907\to 68.07907$ and $p_{500}=85.57237\to 85.57225\to 85.57223\to 85.57223\to 85.57223$ (**6+ significant digits!**).

**1D Budyko–Sellers EBM**: $N_x=32\to 64\to \mathbf{128}\to 256\to 512$ gives $T_{\rm now}=16.31365\to 16.33188\to \mathbf{16.33619}\to 16.33724\to 16.33751^\circ\text{C}$, $T_{850}=23.05857\to 23.04787\to \mathbf{23.04517}\to 23.04449\to 23.04432^\circ\text{C}$, $S_{\rm crit,280}=0.7550\to 0.8000\to \mathbf{0.7600}\to 0.7600\to 0.7600$ (exact stability across 128, 256, 512!).

---

## 7. Limitations, Weakest Step & Open Escape Hatches

- **Weakest step**: The **1D solar model omits element diffusion/gravitational settling**, shifting absolute $r_{\rm cz}/R$ (`0.7383` vs `0.713`) and $Y_s$ (`0.2876` vs `0.2485`) and leaving a `2.1%` mesh drift between $N=120$ and $N=240$ in $L_{\rm pre}$ (`1.581` vs `1.547`); additionally, the **1D EBM omits 3D ocean heat transport, clouds, and water-vapor radiative runaway physics** (quantified via $N_{\rm eff}=1$, classic $B=2.09$, and `OLR_max=285 W/m^2` flagging). None of these weaken the $\ge 4.33\sigma$ ultra-conservative exclusion (which uses Thomson $G^4$ and $B=2.09$ directly without relying on our `r_cz` or `gamma_L=6.642`).
- **Additional modeling assumptions**: (i) Fixed elastic Love number $k_2$ in tidal torque; (ii) fixed non-gravitational constants and nuclear rates; (iii) step transition assumed instantaneous on Myr timescales (a smoother ramp over $\gg 10$ Myr would alter the transient $L_{\min}$ dip and planetary eccentricity impulse, though not the cumulative 4.5 Gyr solar fuel burn or net $I_\oplus, a_E, N_{\rm dy}$ jump).
- **Still open**: Non-universal / screened modified gravity models (e.g., chameleon, symmetron, or Solar-System-screened $G_{\rm eff}$ that decouples `G_Sun`/`G_Earth` from Hubble-flow SNe Ia), full 3D GCM + spectral line-by-line radiative transfer across $\Delta G/G_0 \sim 1\text{–}4\%$ moist-greenhouse onset, and a full MESA/GYRE solar calibration including gravitational settling, rotational mixing, and individual low-degree $p$-mode frequency ratios (expected to tighten the solar-only bound further).

---

## 8. Reproducibility

All code and compact data files live in `submission/PC-015779/` (`data/` = 394 KB; no downloads required). Single-core command (`<3 GB RAM`, ~21 min total: `solar_model.py` ~18 min, `earth_moon_model.py` ~20 s, `paleoclimate_ebm.py` ~42 s, `joint_likelihood.py` ~100 s):

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 TMPDIR=$PWD/.tmp/PC-015779 \
  bash -c 'python3 -u submission/PC-015779/solar_model.py && \
           python3 -u submission/PC-015779/earth_moon_model.py && \
           python3 -u submission/PC-015779/paleoclimate_ebm.py && \
           python3 -u submission/PC-015779/joint_likelihood.py'
```

Outputs: `submission/PC-015779/outputs/{solar_results,earth_moon_results,paleoclimate_results,joint_results}.json` and `submission/PC-015779/fig{1_solar_gstep,2_earth_prem_rotation,3_paleoclimate_ebm,4_joint_exclusion_plane}.png`.
