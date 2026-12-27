# PC-015779: Do Solar and Terrestrial Records Exclude a Recent Step in Newton's Constant?

**Verdict: `result`** — Under a **universal** recent step in Newton's constant $G$ (at fixed non-gravitational constants, nuclear rates, and elastic Love number $k_2$, with no local screening), a joint statistical likelihood combining **(1) 1D calibrated solar models** that reproduce today's solar luminosity and radius to $\le 0.1\%$ (Method B: Henyey relaxation with Iglesias & Rogers 1996 OPAL Type-1 + Ferguson 2005 opacities, Debye–Hückel + degeneracy EOS, exact H/HeI/HeII Saha outer envelope, gravothermal $-T\,ds/dt$, full $(Y_0,\alpha_{\rm MLT})$ recalibration, and smooth turning-point separation ratio $r_{02}(r \ge 0.05\,R_\odot)$ calibrated against an $(L_\odot, R_\odot)$-recalibrated constant-$G$ age clock with Bétrisey et al. 2024's $\sigma = 0.30$ Gyr systematic floor) and **(2) the Earth–Moon system** (PREM elastic and nonlinear Birch–Murnaghan compressible fluid Earth $I(G)$, coupled spin–orbit angular-momentum conservation, 2-bin free non-negative tidal dissipation PDG-scaled by $\chi^2_{\rm null}/{\rm dof} = 9.17$, and the justified **eccentricity clock $p_{\rm ecc}$** for all six cyclostratigraphic records plus de Winter et al. 2020 direct days/yr counting) yields the following Gaussian-equivalent exclusions (**with paleoclimate excluded from the Gaussian $\Delta\chi^2$**, see Section 4):

| Benchmark | Fiducial Joint (1-dof) | Method B $Y_s + r_{02}$ Joint | Low-$Z$ ($Z=0.015$) Cons. | Phenom. $G^4$ Floor* | 95% / 3σ / 5σ Upper Limit on $+\Delta G/G_0$ (Fid. \| $G^4$ Floor) |
|---|---:|---:|---:|---:|---|
| **EGSM** (+4%, 73 Myr) | **5.17σ** ($\Delta\chi^2=26.69$) | 6.37σ ($\Delta\chi^2=40.56$) | **4.82σ** ($\Delta\chi^2=23.20$) | **2.38σ** ($\Delta\chi^2=5.65$) | +1.66% / +2.45% / +3.90% \| +3.43% / +4.91% / +7.58% |
| **Banik min** (+5%, 130 Myr) | **6.33σ** ($\Delta\chi^2=40.11$) | 7.87σ ($\Delta\chi^2=61.86$) | **6.03σ** ($\Delta\chi^2=36.34$) | **3.02σ** ($\Delta\chi^2=9.13$) | +1.68% / +2.48% / +4.01% \| +3.43% / +4.97% / +7.78% |
| **PR25** (+5%, 150 Myr) | **6.31σ** ($\Delta\chi^2=39.79$) | 7.83σ ($\Delta\chi^2=61.34$) | **6.00σ** ($\Delta\chi^2=36.05$) | **3.01σ** ($\Delta\chi^2=9.04$) | +1.69% / +2.49% / +4.01% \| +3.42% / +4.99% / +7.81% |
| **OGSM** (+11%, 130 Myr) | **15.42σ** ($\Delta\chi^2=237.79$) | 19.34σ ($\Delta\chi^2=373.86$) | **14.50σ** ($\Delta\chi^2=210.25$) | **7.60σ** ($\Delta\chi^2=57.82$) | (same $t_{\rm step}=130$ Myr row) |

*\*The phenomenological $G^4$ floor is a parametric fuel-burn sensitivity bound $(t_\odot - t_{\rm step})[(1+\Delta G/G)^4 - 1] - 0.05\text{ Gyr}$ at $\sigma = 0.30$ Gyr plus eccentricity-clock rotation (`dw72`), not a calibrated 1D solar structure model (pure Thomson scattering cannot reproduce today's solar radius, yielding $R = 0.775\,R_\odot$). Under this parametric floor without climate in $\Delta\chi^2$, EGSM (+4%) is disfavoured only at **2.38σ** (below 3σ), while +5% reaches **3.01–3.02σ** and OGSM reaches **7.60σ**.*

**Sector breakdown:**
- **Calibrated 1D OPAL Sun (Method B, reproducing $L_\odot, R_\odot$ to $\le 0.1\%$)** supplies nearly all of the Gaussian statistical exclusion: **5.05σ / 6.33σ / 6.31σ / 15.37σ** from turning-point $r_{02}(r \ge 0.05\,R_\odot)$ alone (**4.82σ / 6.03σ / 6.00σ / 14.44σ** at low metallicity $Z_0 = 0.015$, and **6.27σ / 7.87σ / 7.83σ / 19.29σ** adding differential surface helium $\Delta Y_s = -0.0130\text{ to }-0.0408$, still without using $r_{\rm cz}$).
- **Earth–Moon rotation on the justified eccentricity clock (`p_ecc`)**: All six Phanerozoic cyclostratigraphic records infer precession via TimeOptMCMC or 405-kyr eccentricity tuning without an independent SI-yr radioisotopic time base for $p$, so the $G^2$ cancellation applies. With 2-bin free non-negative tidal dissipation (PDG-scaled by `9.17`), rotation yields **0.00σ** for the +5% benchmarks (130–150 Myr), **1.09σ** for EGSM (+4%, 73 Myr) if de Winter et al. (2020) is placed at 75 Ma (**0.00σ** at 72 Ma, within its 72.1–83.6 Ma Campanian bracket; shifting fiducial EGSM from `5.17σ` to `5.05σ`), and **1.28σ** PDG-scaled (**3.87σ** unscaled) for OGSM (+11%, 130 Myr).
- **Phanerozoic paleoclimate (separate physical and empirical audit — NOT in Gaussian $\Delta\chi^2$)**: Using the calibrated Method B solar luminosities, pre-step insolation reaches $S_{\rm pre}/S_{\rm std} = 1.390, 1.500, 1.498, 2.316$ (still $1.265\text{–}1.870$ even under $G^4$), exceeding both 1D (Kopparapu et al. 2013, $1.015\text{–}1.06\,S_0$) and 3D GCM (Leconte et al. 2013, $1.10\,S_0$) moist/runaway greenhouse limits by $\Delta\text{ASR} = +93\text{ to }+313\text{ W m}^{-2}$. Because our 1D linear-OLR EBM cannot solve equilibria in this runaway regime, we exclude climate from the quoted Gaussian $\sigma$ values and instead report an actual-PhanDA-data residual step test ($\Delta T_{\rm step}^{\rm obs} = +4.0 \pm 6.7^\circ\text{C}$ at 73 Ma, $-0.4 \pm 7.5^\circ\text{C}$ at 130 Ma, $-1.7 \pm 8.3^\circ\text{C}$ at 150 Ma with AR(1) autocorrelation), the valid non-runaway EBM band ($|\Delta G/G_0| \le 1\%$), and counterfactual Regime 2 Snowball Earth hysteresis.

> **Scope statement.** These exclusions apply strictly to a *universal* step in the dimensionless gravitational coupling (at fixed $\alpha_{\rm em}, m_e, m_p, \hbar, c$, nuclear reaction rates, and fixed terrestrial elastic Love number $k_2$) affecting solar, planetary, and orbital gravity equally over the past ~20–300 Myr without screening or concurrent fine-tuned non-gravitational shifts. External red-dwarf (Sakstein & Desmond 2026) and CMB+BAO+BBN (Lamine et al. 2025) bounds are cited as **context only** and are *not* included in our $\chi^2$.

---

## 1. Literature Context & Audit of Prior Disputed Claims

Four primary papers define the dispute (all primary LaTeX/PDF/XML sources opened and read in full where noted):

1. **Banik, Desmond & Samaras (2025, MNRAS 539, 1553–1561; `arXiv:2411.15301`)**: Evaluates a minimum plausible 5% drop in $G$ at ~130 Myr ago, using **$L_\odot \propto G^{5.6}$** (citing Degl'Innocenti et al. 1996, *as cited in* Banik et al. 2025) and $T_\oplus \propto G^{1.9}$. They flag two caveats: (1) they did not recalibrate a solar evolution model with varying $G$, and (2) they performed no formal goodness-of-fit/hypothesis test on paleoclimate or geochronometry. Both caveats are addressed here.
2. **Perivolaropoulos & Ruchika (2025; PRD 113, 023501, 2026; `arXiv:2508.04395`)**: Re-examines a ~4–5% step at ~130–150 Myr and concludes GSM remains viable. Our line-by-line audit identifies six concrete quantitative errors:
   - **(a) Misattribution of $G^7$**: Asserts Banik et al. used $L_\odot \propto G^7$, whereas `2411.15301` explicitly used $G^{5.6}$.
   - **(b) Gas-sphere Earth approximation**: Argues Earth 150 Myr ago behaved as a "fluid-like body" preserving days/year ($R\propto G^{-1}, I\propto G^{-2}, T_{\rm day}\propto G^{-2}$). We prove via PREM elastostatics and nonlinear Birch–Murnaghan hydrostatics (Section 3) that even a **zero-rigidity fluid** silicate/iron Earth has $\alpha_R = -0.060, \alpha_I = -0.168$ (~11.9× smaller than an ideal $\gamma=5/3$ gas polytrope) because Earth's effective compressibility exponent is $\gamma_{\rm eff}=K_S/P\approx 3.9\text{–}7.4$, not $5/3$.
   - **(c) Tidal stress scaling algebra error**: Writes $\sigma_{\rm tidal}\propto F_{\rm tidal}/R_\oplus^2 \propto G^5$ for *both* fluid and rigid-Earth ($R_\oplus\propto G^0$) limits. Exact scaling is $\sigma_{\rm tidal} \propto G/(a^3 R_\oplus) \propto G^{4-\alpha_R}$, giving $G^5$ only for the gas-sphere ($\alpha_R=-1$), **$G^4$ for rigid Earth ($\alpha_R=0$)**, and **$G^{4.060}$ for fluid BM3 Earth**.
   - **(d) Blackbody temperature exponent & gradual-trend conflation**: Writes $T_\oplus \propto G^{5/4}$ under $L\propto G^4$, yielding $G_2/G_1 = (283.15/305.35)^{4/5} = 0.9414$ from a $32.2\to 10^\circ\text{C}$ drop over 100 Myr. Correcting for $r\propto G^{-1}$ ($S\propto L/r^2 \propto G^{\gamma_L+2}$) gives $T_{\rm bb}\propto G^{1.50}$ for $G^4$ ($G_2/G_1=0.9509$), $G^{1.90}$ for $G^{5.6}$ ($0.9611$), and $G^{2.16}$ for our OPAL $\gamma_L=6.642$ ($0.9657$). Moreover, PhanDA shows Earth *warmed* by $+4.04^\circ\text{C}$ from 135.2 Ma ($28.25^\circ\text{C}$) to 52.0 Ma ($32.28^\circ\text{C}$), and the $-18.29^\circ\text{C}$ cooling occurred 52→0 Ma tracking $\ln\text{CO}_2$ ($1183\to 276$ ppm; $r=0.8938$ vs $0.1346$ for a 130 Myr step).
   - **(e) Helioseismic age inconsistency**: Computes $\text{Age}_{\rm helio}^{\rm GSM} = 4.567(1+0.22\times 0.997) = 5.57\pm 0.12$ Gyr even under $G^4$ (already above Dziembowski et al. 1999's $4.66\pm 0.11$ Gyr and Bétrisey et al. 2024's $5.12$ Gyr ceiling), yet declines to exclude it, and inconsistently quotes Bonanno & Fröhlich (2015) as $4.58\pm 0.06$ vs $4.58\pm 0.006$ Gyr.
   - **(f) CMB+BAO citation choice**: Quotes Lamine et al. (2025, `arXiv:2407.15553`, Table 1) row `P20 TTTEEE + BAO DESI` ($\lambda_G=1.010\pm 0.011$, $G/G_0=1.020\pm 0.022$) rather than the baseline row `P20 TTTEEE + BAO DESI + BBN` ($\lambda_G=1.0056\pm 0.0091$, $G/G_0=1.0112\pm 0.0183$, 95% C.L. $[0.975, 1.048]$).
3. **Sakstein & Desmond (2026, `arXiv:2610.04048`)**: Defines **OGSM** (+11%, 130 Myr) and **EGSM** (+4%, 73 Myr) and excludes them from 8 detached eclipsing red dwarfs at 4.0σ and 3.1σ (1.90σ / 2.45σ without J2343+29).
4. **Cai & Wang (2026, `arXiv:2606.20434`, RAA 26, 084011)**: Treats solar/terrestrial viability as open.

**Observational inputs verified from primary sources**:
- **Connelly et al. (2012)** (*Science* 338, 651–655): CAI Pb–Pb age $4567.30 \pm 0.16$ Myr.
- **Dziembowski et al. (1999)** (A&A 343, 990; `astro-ph/9809361`): $t_{\rm seis}=4.66\pm 0.11$ Gyr.
- **Bétrisey et al. (2024)** (A&A 688, L17; `arXiv:2407.15655`): 26.5 yr BiSON/GOLF cycles 23–24 show 168–319 Myr (3.5–6.5%) activity swings, ~0.30 Gyr surface-effect offset, ages ~4.72–5.06 Gyr (all $<5.12$ Gyr).
- **Farhat et al. (2022)** (A&A 665, L1; `arXiv:2207.00438` Tables 1–2): cyclostratigraphy `p_arcsec_yr` (`Walvis Ridge 55 Ma`, `Lucaogou(b) 270 Ma`, `Yangtze Block 445 Ma`, `Alum shale 493 Ma`, `Luoyixi 500 Ma`; plus Proterozoic `Xiamaling 1400 Ma`, `Joffre 2460 Ma`) and `smo/yr` tidal rhythmites (`Mansfield 310 Ma`, `Elatina 620 Ma`). `Lucaogou(a)` (268 Ma) is omitted in the primary fit to avoid double-counting the same formation with `Lucaogou(b)`.
- **Huang et al. (2024)** (PNAS 121, e2317051121; `PMC11331090`): 245 Ma Guandao TimeOptMCMC $p = 56.7 \pm 2.26$ arcsec/yr, LOD $= 22.6^{+0.46}_{-0.45}$ hr.
- **de Winter et al. (2020)** (*PaPa* 35, e2019PA003723): Late Campanian ($83.6\pm 0.5$ to $72.1\pm 0.2$ Ma) *Torreites sanchezi* rudist bivalve, Samhan Fm., Oman: composite **`372 ± 8.4` days/yr** (chemical `373 ± 12`, preservation-corrected cycle length `376 ± 3.6`, visual `367 ± 22`).
- **Judd et al. (2024)** (*Science*, `PhanDA_GMSTandCO2_percentiles.csv`): 85 Phanerozoic stages (0.00585–481.965 Ma) with GMST and $\text{CO}_2$ 5/16/50/84/95 percentiles.

---

## 2. Module 1: 1D Self-Consistent Solar Structure, Evolution & Helioseismology (`solar_model.py`)

### 2.1 Equations, Microphysics & Calibration vs Model S
We solve the four coupled 1D Lagrangian stellar-structure ODEs on a non-uniform mesh $q = m/M_\odot \in [10^{-6}, 0.9999]$ (midpoint-centered, exact spherical-shell volume $r_{j+1}^3 - r_j^3 = 3\,\Delta m/(4\pi \bar\rho)$) via a 12-color banded Henyey Newton–Raphson solver (`kl=ku=5`):
$$\frac{dr}{dm}=\frac{1}{4\pi r^2\rho},\quad \frac{dP}{dm}=-\frac{G(t)m}{4\pi r^4},\quad \frac{dL}{dm}=\epsilon_{\rm pp}+\epsilon_{\rm CNO}-T\frac{ds}{dt},\quad \frac{dT}{dm}=-\frac{G(t)mT}{4\pi r^4 P}\nabla,$$
with Kippenhahn–Weigert mixing-length theory ($\alpha_{\rm MLT}$), implicit backward-Euler gravothermal energy $-T\,ds/dt$ resolving the post-step Kelvin–Helmholtz transient on log-spaced Myr substeps (`0.05 Myr` to `t_step`), predictor–corrector hydrogen depletion (Adelberger et al. 2011 / Kippenhahn & Weigert pp-I/II/III + CNO), ideal + radiation + weak electron degeneracy + Debye–Hückel interior EOS, an exact H/HeI/HeII Saha ionization outer envelope ($q\in[0.9999,1.0]$; verified against exact ODE integration to `rel_err(R_surf) = 7.64e-4`), and unscaled Iglesias & Rogers (1996) OPAL Type-1 (`GS98hz`, `GN93hz`) blended below $\log_{10} T = 4.2$ with Ferguson et al. (2005) (`data/opal_ferg_solar.npz`; Model S validation RMS `0.0178 dex` for GN93, `0.0216 dex` for GS98, vs `0.609 dex` for Kramers+es).

Calibrating $(Y_0, \alpha_{\rm MLT})$ at constant $G_0$ and $Z_0=0.0196$ (`opal_gs98`, $N=120$, without gravitational settling) to $t_\odot = 4.56730$ Gyr yields:
- $Y_0 = 0.2876$, $\alpha_{\rm MLT}=1.788$, $L=1.00061\,L_\odot$, $R=0.99971\,R_\odot$, $T_c=15.79$ MK, $\rho_c=156.4\text{ g cm}^{-3}$, $X_c=0.3127$, $r_{\rm cz}/R=0.7383$, $\Delta\nu_0=142.44\ \mu\text{Hz}$, $\delta\nu_{02}=8.30\ \mu\text{Hz}$, $r_{02}=0.05825$, $r_{02}(r\ge 0.05\,R_\odot)=0.08026$.
- vs Christensen-Dalsgaard et al. (1996) **Model S** (`0.02 < r/R < 0.95`): **RMS($\delta c_s/c_s$) = 0.37%**, RMS($\delta T/T$) = 1.25%, RMS($\delta\ln\rho$) = 8.00%.

### 2.2 Opacity-Law Scaling $\gamma_L = d\ln L/d\ln G$ & Failure of Pure Thomson to Match $R_\odot$
| Opacity Mode | $f_\kappa$ | $\gamma_L$ (ZAMS) | $\gamma_L$ (fixed $X(m)$) | $\gamma_L$ (evolved 4.57 Gyr) | $T_c$ (MK) | $r_{\rm cz}/R$ |
|---|---:|---:|---:|---:|---:|---:|
| **`opal_gs98` (fiducial)** | 1.00 | **6.855** | **6.642** | **9.690** | 15.79 | 0.7383 |
| `opal_gn93` | 1.00 | 6.859 | 6.651 | 9.699 | 15.73 | 0.7385 |
| `opal_gs98`, low-$Z$ (0.015) | 1.00 | — | **6.672** | — | — | 0.7542 |
| `kramers_es` (toy, fixed $Y_0,\alpha$) | 0.16 | 7.563 | **7.419** | 11.898 | 15.79 | 0.9143 |
| `thomson` (toy, fixed $Y_0,\alpha$) | 9.00 | **4.002** | **3.966** | 5.195 | 17.93 | 0.9129 |

Attempting to calibrate a pure Thomson ($L\propto G^4$) model to today's Sun hits $L = 1.0001\,L_\odot$ at $Y_0=0.2344$ but fails to reproduce today's solar radius ($R = 0.7752\,R_\odot$ even at $\alpha_{\rm MLT}=0.40$) because pure electron scattering lacks the outer H⁻ opacity peak and deep convective envelope. Consequently, $L\propto G^4$ cannot represent a calibrated solar structure model and is retained only as an explicit phenomenological sensitivity floor.

### 2.3 Headline Calibrated Solar Models (Method B) & $(L_\odot, R_\odot)$-Recalibrated Age Clock
Uncalibrated **Method A** models (holding constant-$G$ $Y_0,\alpha_{\rm MLT}$ fixed) yield present-day luminosities of $1.131, 1.174, 1.173, 1.668\,L_\odot$ and radii of $1.053, 1.070, 1.070, 1.281\,R_\odot$ for EGSM, Banik +5%, PR25 +5%, and OGSM, and exhaust core hydrogen ($X_c = 0$) by $\Delta G/G_0 \ge +9\%$. Because they do not reproduce today's Sun, **Method A models are excluded from all quoted significances and upper limits**.

Instead, **every headline solar model (Method B)** — across all four benchmarks, the 1D/2D $\Delta G/G_0$ scan, the low-$Z$ ($Z_0 = 0.015$) suite, and the constant-$G$ age calibration sequence — is fully recalibrated in $(Y_0, \alpha_{\rm MLT})$ by 2D Newton iteration to match today's $L = 1.000 \pm 0.001\,L_\odot$ and $R = 1.000 \pm 0.001\,R_\odot$ at $t_\odot = 4.5673$ Gyr (closing Banik+2025 Caveat #1).

**Two key helioseismic refinements:**
1. **$(L_\odot, R_\odot)$-recalibrated constant-$G$ age clock**: Calibrating $(Y_0, \alpha_{\rm MLT})$ to $(L_\odot, R_\odot)$ at each trial constant-$G$ age $t \in [3.5, 9.0]$ Gyr (matching real helioseismic solar-age inversions) gives $dr_{02}/dt|_{\rm cal} = -0.01466\text{ Gyr}^{-1}$ and $dX_c/dt|_{\rm cal} = -0.05044\text{ Gyr}^{-1}$ (substantially shallower than an uncalibrated fixed-$Y_0$ clock's $-0.02209\text{ Gyr}^{-1}$, which lets $L$ exceed $L_\odot$ at $t > 4.57$ Gyr).
2. **Smooth turning-point separation ratio $r_{02}(r \ge 0.05\,R_\odot)$**: First-order Tassoul asymptotics $\int_0^R (dc_s/dr)/r\,dr$ integrates down to $r=0$, causing it to turn unphysically negative (`-0.077`) near core exhaustion (OGSM +11%), whereas actual $3.1\text{ mHz}$ $l=2$ solar $p$-modes have their inner Lamb turning point at $r_t = \sqrt{6}\,c_s/(2\pi\nu) \approx 0.05\text{–}0.09\,R_\odot$. Integrating $r_{02}(r \ge 0.05\,R_\odot)$ via `CubicSpline` stays strictly positive even at OGSM (`+0.0508`), gives a smooth calibrated slope $dr_{02,05}/dt|_{\rm cal} = -0.006400\text{ Gyr}^{-1}$ ($-0.006359\text{ Gyr}^{-1}$ at $Z_0=0.015$, agreeing to `0.6%`), and tracks calibrated core-hydrogen age $t_{\rm cal}(X_c)$ closely across the full $+4\%$ to $+11\%$ range. Using the **linearized observable shift** $\Delta t_{\rm lin} = \Delta r_{02,05} / (dr_{02,05}/dt|_{\rm cal,4.57})$ divided by $\sigma_t = 0.30$ Gyr (Bétrisey et al. 2024 systematic floor) avoids nonlinear extrapolation blow-up and is strictly more conservative than nonlinearly inverted $t_{\rm cal}(r_{02,05})$, $t_{\rm cal}(X_c)$, and full-radius $r_{02}$.

| Benchmark (Method B, $Z=0.0196$) | $L/L_\odot$, $R/R_\odot$ | $Y_0$ ($\Delta Y_s$) | $X_c$ | $\Delta t_{r02,05}^{\rm lin}$ (σ @0.30 Gyr) | $\Delta t_{r02,05}^{\rm nl}$ \| $\Delta t_{X_c}^{\rm nl}$ (Gyr) | Low-$Z$ ($0.015$) $\Delta t_{r02,05}^{\rm lin}$ (σ) | $L_{\rm pre}\!\to\!L_{\min}$ (@Myr) |
|---|---:|---:|---:|---:|---:|---:|---|
| Null (const $G$) | 1.0006, 0.9997 | 0.2876 (+0.0000) | 0.3127 | 0.000 Gyr (0.00σ) | 0.00 \| 0.00 | 0.000 Gyr (0.00σ) | 1.001 $\to$ 1.001 |
| **EGSM** (+4%, 73 Myr) | 0.9995, 0.9989 | 0.2746 ($-0.0130$) | 0.2368 | **+1.515 Gyr (5.05σ)** | +1.69 \| +1.73 | **+1.445 Gyr (4.82σ)** | 1.285 $\to$ 0.955 (@1.37) |
| **Banik min** (+5%, 130 Myr) | 0.9997, 1.0008 | 0.2713 ($-0.0163$) | 0.2171 | **+1.900 Gyr (6.33σ)** | +2.18 \| +2.26 | **+1.809 Gyr (6.03σ)** | 1.360 $\to$ 0.948 (@0.87) |
| **PR25** (+5%, 150 Myr) | 0.9999, 0.9998 | 0.2714 ($-0.0162$) | 0.2177 | **+1.892 Gyr (6.31σ)** | +2.17 \| +2.24 | **+1.801 Gyr (6.00σ)** | 1.358 $\to$ 0.948 (@0.92) |
| **OGSM** (+11%, 130 Myr) | 0.9997, 0.9998 | 0.2468 ($-0.0408$) | 0.0677 | **+4.610 Gyr (15.37σ)** | +6.54 \| +7.53 | **+4.333 Gyr (14.44σ)** | 1.879 $\to$ 0.904 (@1.78) |

- **Surface helium & BBN cross-check:** Lowering $Y_0$ to match $L_\odot$ shifts surface helium identically at $Z_0 = 0.0196$ and $Z_0 = 0.015$ ($\Delta Y_s = -0.0130, -0.0163, -0.0162, -0.0408$; $3.7\text{–}11.7\sigma$ at Basu & Antia 2004's $\sigma_{Y_s}=0.0035$). With gravitational settling ($\Delta Y_{\rm settle} \approx -0.03$), all four benchmarks push present-day $Y_s$ from $0.2485$ to $\approx 0.2355\text{–}0.2077$, **below primordial BBN $Y_p \approx 0.245$**. Adding $\Delta Y_s$ to $r_{02,05}$ age (still without $r_{\rm cz}$, which shows 24% mesh/settling sensitivity) gives **6.27σ / 7.87σ / 7.83σ / 19.29σ** solar-only.
- **Additional age cross-checks & exact 4th-order non-asymptotic $p$-mode validation (`helioseismic_modes.py`):** To verify that our asymptotic turning-point proxy $r_{02}(r \ge 0.05\,R_\odot)$ introduces no bias, we solve the exact 2nd-order radial ($l=0$) and full 4th-order Dziembowski (1971) non-radial ($l=2$, including gravitational potential perturbation $\Phi'$) linear adiabatic pulsation ODEs across 2.2–3.6 mHz (10–11 solar $p$-mode orders) with our interior mesh stitched continuously to the exact Saha+OPAL photospheric envelope. Benchmarked on Christensen-Dalsgaard Model S, the solver reproduces $\Delta\nu_0 = 135.18\ \mu\text{Hz}$, $\delta\nu_{02} = 9.35\ \mu\text{Hz}$, and $\langle r_{02}\rangle = 0.06916$ ($n=11$). On our $(L_\odot, R_\odot)$-recalibrated constant-$G$ clock ($3.5\text{–}9.0$ Gyr), it gives $\langle r_{02}\rangle_{\rm null} = 0.06706$ ($\Delta\nu_0 = 136.23\ \mu\text{Hz}$, $\delta\nu_{02} = 9.14\ \mu\text{Hz}$) and $dr_{02}/dt|_{\rm 4th} = -0.00635\text{ Gyr}^{-1}$ (matching our turning-point slope $-0.00640\text{ Gyr}^{-1}$ to **0.8%**). Across all four Method B benchmarks, exact 4th-order non-asymptotic $p$-modes yield $\Delta t_{\rm 4th}^{\rm lin} = +1.503, +1.920, +1.899, +4.469\text{ Gyr}$ (**5.01σ, 6.40σ, 6.33σ, 14.90σ** at $\sigma=0.30$ Gyr; nonlinear interpolation: **4.92σ, 6.15σ, 6.09σ, 16.20σ**), agreeing with our headline turning-point $r_{02}(r \ge 0.05\,R_\odot)$ to **0.4–3.1%**! Against Dziembowski et al. (1999) ($\sigma=0.11$ Gyr), Method B $r_{02,05}$ gives **13.77σ / 17.27σ / 17.20σ / 41.91σ**, and Method B ages ($6.08\text{–}9.18$ Gyr linearized) exceed Bétrisey et al. (2024)'s maximum BiSON/GOLF snapshot ($5.12$ Gyr) by **+0.96 to +4.06 Gyr**.
- **Gravothermal luminosity dip:** Resolving $-T\,ds/dt$ across the step in Method B reveals that adiabatic expansion abruptly quenches core fusion, driving solar luminosity to a post-step minimum $L_{\min} = 0.955, 0.948, 0.948, 0.904\,L_\odot$ at $0.87\text{–}1.78$ Myr post-step ($-26\%$ to $-52\%$ below $L_{\rm pre}$, undershooting today's $L_\odot$ by $4.5\text{–}9.6\%$) before recovering on a $\sim 15$ Myr Kelvin–Helmholtz timescale (Fig. 1, middle).

---

## 3. Module 2: PREM Compressible Earth–Moon System & Rotation (`earth_moon_model.py`)

### 3.1 Compressibility & Moment-of-Inertia Scaling $I_\oplus(G)$
Using PREM (Dziewonski & Anderson 1981; `data/prem.dat`; baseline $N=435$: $M=5.97317\times 10^{24}$ kg, $R=6371.000$ km, $I/(MR^2)=0.33080$, $P_c=364.09$ GPa, $\bar\rho=5514.3\text{ kg m}^{-3}$), we solve E1 (PREM elastic solid mantle + fluid outer core), E2a (linear zero-shear fluid $\mu_S=0$), E2b (nonlinear 3rd-order Birch–Murnaghan hydrostatic fluid Earth, $K'_m=4.0, K'_c=4.7$), E2c (softened $0.90 K_S, \mu_S=0$), and E3 ($n=3/2, \gamma=5/3$ Lane–Emden gas polytrope):

| Earth Model | $\alpha_R = d\ln R/d\ln G$ | $\alpha_I = d\ln I/d\ln G$ | $\alpha_{I,\rm mantle}$ | $\alpha_{I,\rm core}$ | $\gamma_{\rm eff}=K_S/P$ |
|---|---:|---:|---:|---:|---|
| E1: PREM elastic (solid mantle + fluid OC) | $-0.06363$ | $-0.15954$ | $-0.15390$ | $-0.20341$ | center 3.91, CMB 4.83, $5000$ km 7.35 |
| E2a: Linear zero-shear fluid ($\mu_S=0$) | $-0.05902$ | $-0.16583$ | $-0.15839$ | $-0.22376$ | — |
| **E2b: Nonlinear BM3 fluid ($K'_m=4.0, K'_c=4.7$)** | **$-0.05995$** | **$-0.16797$** | — | — | ($R_{1.05}/R_1=0.99708$, $I_{1.05}/I_1=0.99184$) |
| E2c: Softened molten ($0.90 K_S, \mu_S=0$) | $-0.06809$ | $-0.19182$ | $-0.18309$ | $-0.25986$ | — |
| E3: $n=3/2$ ideal-gas polytrope ($\gamma=5/3$) | $-1.00000$ | $-2.00000$ | — | — | 1.667 ($\xi_1=3.65375$, $C=0.20460$) |

Across $(K'_m, K'_c)\in [(3.0,3.5)\text{ to }(5.0,5.5)]$, $\alpha_R\in[-0.06042, -0.05974]$ and $\alpha_I\in[-0.16951, -0.16741]$ (`<1%` spread). Even zero-rigidity fluid rock/iron differs from PR25's implicit gas-sphere assumption by **11.9×** in $\alpha_I$, yielding forward days/year jumps of **+7.472%** (EGSM), **+9.378%** (+5%), and **+21.139%** (OGSM) for BM3 fluid Earth.

### 3.2 Time-Base Audit of Every Cyclostratigraphic Record & Fiducial Eccentricity Clock
Conserving Earth spin ($I\omega = \text{const}$), Earth–Sun orbit ($a_E\propto G^{-1}, n_E\propto G^2, \text{LOY}\propto G^{-2}$), and Earth–Moon orbit ($a_M\propto G^{-1}, n_M\propto G^2$):
- **Solar days per year**: $N_{\rm dy} = \omega/n_E - 1 \propto G^{-2-\alpha_I} = G^{-1.832}$ (BM3).
- **Sidereal months per year** (`smo/yr`): $n_M/n_E \propto G^2/G^2 = 1$ (strictly $G$-invariant).
- **Precession clock scaling**: In SI seconds (requiring an independent radioisotopic sedimentation-rate anchor), $p_{\rm SI} \propto \omega R^3 a_E^{-3} \propto G^{3+3\alpha_R-\alpha_I} = G^{2.988}$. However, when precession is extracted relative to the secular planetary frequencies $g_i$ (e.g., TimeOptMCMC), the 405-kyr eccentricity cycle ($g_2 - g_5 \propto G^2$), or annual orbital varves ($n_E \propto G^2$), the $G^2$ orbital scaling cancels identically: $p_{\rm ecc} = p_{\rm SI}/G^2 \propto G^{1+3\alpha_R-\alpha_I} = G^{0.988}$.

A record-by-record audit of all six Phanerozoic (and two Proterozoic) cyclostratigraphic records confirms that **none uses an independent radioisotopic SI-yr sedimentation rate to determine $p$**:

| Record | Reference | How $p$ (or $N_{\rm dy}$) Is Calibrated | Indep. SI-yr Anchor for $p$? | Clock Used |
|---|---|---|---|---|
| **Walvis Ridge (55 Ma)** | Meyers & Malinverno (2018) | TimeOptMCMC jointly inferring sedimentation rate, $g_1$–$g_5$, and $k$ | No | **`p_ecc`** |
| **Triassic_H24 (245 Ma)** | Huang et al. (2024) | TimeOptMCMC on Guandao GR (bio/magnetostratigraphic SR prior), jointly inferring SR, $g_1$–$g_5$, $k$ | No | **`p_ecc`** |
| **Lucaogou(a/b) (268–270 Ma)** | Huang et al. (2020) | (a) TimeOptMCMC; (b) obliquity/precession counting tuned to 405-kyr eccentricity (and varve orbital yrs $\propto G^{-2}$) | No | **`p_ecc`** |
| **Yangtze Block (445 Ma)** | Zhong et al. (2020) | Floating astrochronology calibrated to 405-kyr eccentricity (TimeOpt); obliquity $33.8$ kyr $\to k$ | No | **`p_ecc`** |
| **Alum shale (493 Ma)** | Sørensen et al. (2020) | Floating 8.7 Myr timescale tuned to 405-kyr eccentricity (U-Pb/Re-Os anchors epoch age only) | No | **`p_ecc`** |
| **Luoyixi (500 Ma)** | Fang et al. (2020) | Floating 1.4 Myr timescale tuned to 405-kyr eccentricity; obliquity $30.7$ kyr $\to k$ | No | **`p_ecc`** |
| *(Xiamaling 1400 / Joffre 2460 Ma)* | Meyers+18 / Lantink+22 | TimeOptMCMC / precession-to-405-kyr cycle ratio | No | **`p_ecc`** |
| **Torreites (72.1–83.6 Ma)** | de Winter et al. (2020) | Direct biological daily growth laminae per annual seasonal cycle ($372 \pm 8.4$ days/yr) | Direct ratio | **`N_dy`** |

Consequently, our **fiducial rotation likelihood uses the eccentricity clock (`p_ecc`)** for all six Phanerozoic cyclostratigraphic records together with de Winter et al. (2020) (`N_dy`), with **2 free non-negative tidal-efficiency bins** ($q_{\rm late}\ge 0$ on $[0,250]$ Ma, $q_{\rm early}\ge 0$ on $[250,520]$ Ma; null $\chi^2 = 45.86$, $\text{dof}=5$, PDG scale $= 9.17$). (Hypothetical `SI-yr` results are listed only as a non-fiducial diagnostic showing what an independent SI-yr anchor would yield.)

| Benchmark | $\Delta N_{\rm dy}$ (BM3) | **Fiducial `ecc_2binQ` $\Delta\chi^2$ (raw \| PDG σ)** | **`ecc_2binQ_dw72` (raw \| PDG σ)** | `ecc_2binQ_nodw` (raw) | *Hypothetical `SI_2binQ` (diag. only)* |
|---|---:|---:|---:|---:|---:|
| EGSM (+4%, 73 Myr) | +7.472% | **+10.85 \| 1.09σ** ($q=0.35,0.30$) | **$-1.27$ \| 0.00σ** | $-1.44$ | *+52.44 (2.39σ)* |
| Banik min (+5%, 130 Myr) | +9.378% | **$-5.22$ \| 0.00σ** ($q=0.15,0.50$) | **$-5.22$ \| 0.00σ** | $-5.60$ | *+156.42 (4.13σ)* |
| PR25 (+5%, 150 Myr) | +9.378% | **$-4.51$ \| 0.00σ** ($q=0.15,0.50$) | **$-4.51$ \| 0.00σ** | $-4.89$ | *+156.42 (4.13σ)* |
| OGSM (+11%, 130 Myr) | +21.139% | **+14.96 \| 1.28σ** ($q=0.00,0.15$) | **+14.95 \| 1.28σ** | $+14.37$ | *+5189.54 (23.79σ)* |

*Key physical conclusion:* On the justified eccentricity clock with free ocean tidal dissipation, **Earth rotation alone imposes no tension ($\Delta\chi^2 = 0$, 0.00σ) on +5% steps at 130–150 Myr**, because the $+4.9\%$ jump in $p_{\rm ecc}$ can hide inside the 100–200 Ma observational gap by lowering $q_{\rm late}$ from $0.60$ to $0.15$. For EGSM (73 Myr), tension arises solely from `de Winter+2020` if the fossil is older than 73 Ma (`+10.85` raw, `1.09σ` PDG-scaled at 75 Ma; `0.00σ` at 72 Ma). Only OGSM (+11%) produces positive cyclostratigraphic tension even at $q_{\rm late}=0$ (`+14.96` raw / `3.87σ` unscaled / `1.28σ` PDG-scaled). *(Context only, not in $\chi^2$: direct U-Pb-calibrated tests of the 405-kyr eccentricity period itself—such as the Late Triassic Newark–Chinle record at 201–215 Ma, Kent et al. 2018—probe the $g_2-g_5 \propto G^2$ scaling that cancels inside pure cyclostratigraphy, and a sub-year transition would pump planetary eccentricities to $e\approx|\Delta G/G|=0.04\text{–}0.11$, exceeding Venus $0.0068$ and Earth $0.0167$.)*

---

## 4. Module 3: 1D Budyko–Sellers Paleoclimate EBM & PhanDA Audit (`paleoclimate_ebm.py`)

We solve the steady-state 1D diffusive EBM $-D\,\frac{d}{dx}[(1-x^2)\frac{dT}{dx}] + A - \Delta F_{\rm CO_2}(t) + B T = Q(t)s(x)[1-\alpha(T)]$ (`tridiagonal banded Newton`, $N_x=128$, analytic North 1975 check $S_{\rm crit}/S_0 = 0.8958$, hard-step numerical $S_{\rm snowball}=0.8800, S_{\rm melt}=1.2800$). Calibrating to the 85-stage PhanDA reconstruction (Judd et al. 2024, Holocene pinned at $14.0\pm 0.4^\circ\text{C}$) gives $A=208.20\text{ W m}^{-2}$, $B=1.550\text{ W m}^{-2}\text{ K}^{-1}$, $T_{280}=16.34^\circ\text{C}$, $\text{ECS}_{2\times\rm CO_2}=5.14^\circ\text{C}$, RMS $=8.18^\circ\text{C}$, and empirical unmodeled variance floor $\sigma_{\rm sys,emp}=7.65^\circ\text{C}$ ($\chi^2_{\rm null,all}=79.17$, $\chi^2_{\rm null,200}=20.92$).

### Why Paleoclimate Is Excluded from the Quoted Gaussian $\Delta\chi^2$ Significances
1. **Runaway-greenhouse breakdown of linear OLR**: Evaluating Regime 1 (present-day calibrated Method B Sun, $L(0)=1\,L_\odot$) gives pre-step insolations $S_{\rm pre}/S_{\rm std} = L_{\rm pre}^{\rm Method B}(1+\Delta G/G_0)^2 = \mathbf{1.390, 1.500, 1.498, 2.316}$ for EGSM, Banik +5%, PR25 +5%, and OGSM (and still $\mathbf{1.265, 1.340, 1.340, 1.870}$ even under $G^4$). Every single benchmark lies far above the 1D moist/runaway greenhouse threshold ($1.015\text{–}1.06\,S_0$, Kopparapu et al. 2013), the 3D GCM runaway threshold ($1.10\,S_0$, Leconte et al. 2013), and the $285\text{ W m}^{-2}$ Simpson–Nakajima OLR asymptote of our capped EBM ($S/S_0 \approx 1.20$ at $\alpha_p = 0.30$). A linearly extrapolated EBM temperature jump in this runaway regime is physically invalid and **must not be converted into a Gaussian $\sigma$**.
2. **Actual-PhanDA-data empirical residual step test (`T_obs - T_EBM_null`)**: Using the loaded PhanDA `GMST_50` and `CO2_50` directly over 0–200 Ma ($N=44$, lag-1 residual autocorrelation $\rho_1 = 0.764$, AR(1) SE inflation $2.73\times$), the observed unexplained temperature step across each benchmark epoch is consistent with zero:
   - **73 Ma**: $\Delta T_{\rm step}^{\rm obs} = +4.00 \pm 6.67^\circ\text{C}$ (AR1; $\pm 2.44^\circ\text{C}$ uncorr., $\pm 11.44^\circ\text{C}$ $N_{\rm eff}=1$; $\Delta F_{\rm obs} = +6.2 \pm 10.3\text{ W m}^{-2}$ at calibrated $B$)
   - **130 Ma**: $\Delta T_{\rm step}^{\rm obs} = -0.36 \pm 7.53^\circ\text{C}$ (AR1; $\pm 2.75^\circ\text{C}$ uncorr., $\pm 11.48^\circ\text{C}$ $N_{\rm eff}=1$; $\Delta F_{\rm obs} = -0.6 \pm 11.7\text{ W m}^{-2}$)
   - **150 Ma**: $\Delta T_{\rm step}^{\rm obs} = -1.67 \pm 8.27^\circ\text{C}$ (AR1; $\pm 3.03^\circ\text{C}$ uncorr., $\pm 11.44^\circ\text{C}$ $N_{\rm eff}=1$; $\Delta F_{\rm obs} = -2.6 \pm 12.8\text{ W m}^{-2}$)
   *(Across all 85 stages 0–482 Ma, $\rho_1 = 0.691$: $+5.94 \pm 4.55^\circ\text{C}$ at 73 Ma, $+3.80 \pm 4.26^\circ\text{C}$ at 130 Ma, $+3.60 \pm 4.21^\circ\text{C}$ at 150 Ma.)*
3. **Valid non-runaway EBM domain check ($|\Delta G/G_0| \le 1\%$)** and **physical forcing / Snowball audit**: Within the valid non-runaway regime ($S_{\rm pre}/S_{\rm std} \le 1.10$, i.e. $|\Delta G/G_0| \le 1\%$, Fig. 3 right), $+1\%$ already shifts insolation to $1.090\,S_{\rm std}$ ($\Delta\text{ASR} = +21.4\text{ W m}^{-2}$, $T_{\rm pre} = 35.1^\circ\text{C}$, uncorrelated 0–200 Ma $\Delta\chi^2 = +18.8$). For all four benchmarks, the absorbed solar forcing jump at fixed $\alpha_p = 0.30$ is $+92.8$ to $+313.4\text{ W m}^{-2}$ (still $+63.2$ to $+207.3\text{ W m}^{-2}$ under $G^4$), vastly exceeding total physically available $\text{CO}_2$ drawdown ($-23.8\text{ W m}^{-2}$ from 850 to 10 ppm) and driving pre-step climates into runaway greenhouse, while under the counterfactual Regime 2 pre-step normalization (Banik+2025 framing), all four benchmarks drop into 100% ice-covered Snowball Earth (`dur >= 5.00 Myr`):

| Benchmark | R1 Method B: $S_{\rm pre}/S_{\rm std}$ | $\Delta\text{ASR}$ ($\text{W m}^{-2}$) | R1 $G^4$: $S_{\rm pre}/S_{\rm std}$ ($\Delta\text{ASR}$) | Runaway ($>1.10\,S_0$)? | Actual PhanDA $\Delta T_{\rm obs}$ (0–200 Ma, AR1) | R2 Method B ($B=2.09$): $S_{\rm post}/S_{\rm pre}$, $T_{\rm imm}$ (sb?) |
|---|---:|---:|---:|:---:|---:|---|
| **EGSM** (+4%, 73 Myr) | 1.390 | $+92.8$ | 1.265 ($+63.2$) | **Yes** | $+4.0 \pm 6.7^\circ\text{C}$ | 0.720, $-49.6^\circ\text{C}$ (True) |
| **Banik min** (+5%, 130 Myr) | 1.500 | $+119.0$ | 1.340 ($+81.0$) | **Yes** | $-0.4 \pm 7.5^\circ\text{C}$ | 0.667, $-53.3^\circ\text{C}$ (True) |
| **PR25** (+5%, 150 Myr) | 1.498 | $+118.5$ | 1.340 ($+81.0$) | **Yes** | $-1.7 \pm 8.3^\circ\text{C}$ | 0.668, $-53.4^\circ\text{C}$ (True) |
| **OGSM** (+11%, 130 Myr) | 2.316 | $+313.4$ | 1.870 ($+207.3$) | **Yes** | $-0.4 \pm 7.5^\circ\text{C}$ | 0.432, $-67.8^\circ\text{C}$ (True) |

*Regime 2 unperturbed cooling-branch Snowball thresholds ($\Delta G/G_0$):* For $\gamma_L=6.642$: **0.0375 / 0.0415 / 0.0430** (calibrated, $\text{CO}_2=280/850/1200$ ppm) and **0.0395 / 0.0430 / 0.0440** ($B=2.09$). For $G^4$: **0.0545 / 0.0605 / 0.0620** (calibrated) and **0.0575 / 0.0620 / 0.0640** ($B=2.09$).

---

## 5. Joint Likelihood Synthesis & 2D $(\Delta G/G_0, t_{\rm step})$ Exclusion Bounds (`joint_likelihood.py`)

We combine the two sectors with valid Gaussian likelihoods — **Calibrated Sun (Method B)** and **Earth–Moon Rotation (`p_ecc` 2-bin-$Q$, PDG-scaled)** — with **zero climate contribution in $\Delta\chi^2$**, using the **exact same models** for both the benchmark table and the 2D scan / upper limits (verified to agree within **0.11–0.39%** at all four benchmarks):

1. **Fiducial Joint (headline)**: Solar Method B (`opal_gs98`, $Z_0 = 0.0196$, reproducing $L_\odot, R_\odot$; turning-point $r_{02}(r \ge 0.05\,R_\odot)$ linearized on the $(L_\odot, R_\odot)$-recalibrated constant-$G$ clock, $\sigma=0.30$ Gyr) + Earth `ecc_2binQ` (`dw75`, PDG-scaled by `9.17`). Setting `de Winter` to 72 Ma (`dw72`) changes only EGSM, from `5.17σ` to `5.05σ` (and its 5σ upper limit from `+3.90%` to `+3.98%`).
2. **Extended Helioseismic Joint (`Method B Y_s + r02`)**: Adds differential surface helium $\Delta Y_s$ ($\sigma_{Y_s}=0.0035$, still without $r_{\rm cz}$ and without climate), tightening 95% / 3σ / 5σ limits at 130 Myr to **`+1.36% / +2.02% / +3.28%`**.
3. **Conservative Model-Based Bound (`Low-Z OPAL Method B`)**: Uses AGSS09/AAG21-like $Z_0 = 0.015$ (still reproducing $L_\odot, R_\odot$) + `ecc_2binQ_dw72` (PDG-scaled), giving **4.82σ / 6.03σ / 6.00σ / 14.50σ**.
4. **Phenomenological $L \propto G^4$ Sensitivity Floor**: Parametric fuel-burn scaling $(t_\odot - t_{\rm step})[(1+\Delta G/G)^4 - 1] - 0.05\text{ Gyr}$ ($\sigma=0.30$ Gyr) + `ecc_2binQ_dw72` (PDG-scaled), giving **2.38σ / 3.02σ / 3.01σ / 7.60σ** and 95% / 3σ / 5σ limits at 130 Myr of **`+3.43% / +4.97% / +7.78%`**.

- **Negative $\Delta G/G_0 < 0$ (2σ lower limits)**: Fiducial **$-1.77\%$** (73 Myr), **$-1.79\%$** (130 Myr), **$-1.80\%$** (150 Myr); Phenomenological $G^4$ floor **$-3.52\%$** (73 Myr), **$-3.57\%$** (130 Myr), **$-3.58\%$** (150 Myr).
- **External context (not in $\chi^2$)**: Lamine et al. (2025) `P20 TTTEEE + BAO DESI + BBN` gives $\Delta G/G_0 \in [-2.5\%, +4.8\%]$ at 95% C.L. (independently excluding OGSM +11%); Sakstein & Desmond (2026) red dwarfs independently exclude EGSM at 3.1σ and OGSM at 4.0σ.

Figures: [fig1_solar_gstep.png](file://fig1_solar_gstep.png), [fig2_earth_prem_rotation.png](file://fig2_earth_prem_rotation.png), [fig3_paleoclimate_ebm.png](file://fig3_paleoclimate_ebm.png), [fig4_joint_exclusion_plane.png](file://fig4_joint_exclusion_plane.png).

---

## 6. Grid Convergence Tables

**Solar 1D Henyey — Recalibrated Method B (`+5%`, 130 Myr, recalibrated at each $N$ to $L_\odot, R_\odot$):**
| $N_{\rm shells}$ | $Y_0^{\rm null}$ | $r_{02,05}^{\rm null}$ | $L_{\rm pre}/L_\odot$ | $X_c$ | $\Delta Y_s$ | $\Delta r_{02,05}$ | $\Delta r_{02}^{\rm full}$ | $\Delta r_{\rm cz}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 80 | 0.28452 | 0.08027 | 1.36457 | 0.21816 | $-0.01626$ | $-0.01220$ | $-0.03736$ | $-0.02759$ |
| **120 (used)** | **0.28762** | **0.08026** | **1.36037** | **0.21717** | **$-0.01633$** | **$-0.01217$** | **$-0.03761$** | **$-0.02992$** |
| 240 | 0.28927 | 0.08030 | 1.35548 | 0.21736 | $-0.01631$ | $-0.01210$ | $-0.03717$ | $-0.02191$ |

*Method B mesh & time-step convergence:* Between $N=120$ and $N=240$, our headline differential observables drift by only **0.6%** in $\Delta r_{02,05}$, **0.1%** in $\Delta Y_s$, **0.09%** in $X_c$, and **0.36%** in $L_{\rm pre}$ (while $\Delta r_{\rm cz}$ drifts by 27%, confirming why $r_{\rm cz}$ is omitted from all quoted significances). Across $N_{\rm time}=20 \to 40 \to 80$ (`N=120`), $r_{02,05} = 0.068109 \to 0.068109 \to 0.068110$ (**0.001%**) and $L_{\rm pre} = 1.36031 \to 1.36025 \to 1.36021$ (**0.007%**).

**PREM Earth structure & BM3 hydrostatics:**
| Scale | $N_{\rm nodes}$ | $I/(MR^2)$ | $P_c$ (GPa) | $\alpha_R^{\rm el}$ | $\alpha_I^{\rm el}$ | $\alpha_R^{\rm BM3}$ | $\alpha_I^{\rm BM3}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.25 | 130 | 0.3308008 | 364.0759 | $-0.0636338$ | $-0.1595275$ | $-0.0599418$ | $-0.1679493$ |
| 0.50 | 227 | 0.3307998 | 364.0865 | $-0.0636344$ | $-0.1595351$ | $-0.0599481$ | $-0.1679680$ |
| **1.00 (used)** | **435** | **0.3307996** | **364.0891** | **$-0.0636346$** | **$-0.1595370$** | **$-0.0599496$** | **$-0.1679727$** |
| 2.00 | 857 | 0.3307995 | 364.0898 | $-0.0636346$ | $-0.1595375$ | $-0.0599500$ | $-0.1679739$ |
| 4.00 | 1701 | 0.3307995 | 364.0899 | $-0.0636346$ | $-0.1595376$ | $-0.0599501$ | $-0.1679742$ |

**Tidal RK4 ODE (`+5%`, 130 Myr):** $N_{\rm sub}=200\to 500\to 1000\to 2000\to 4000$ gives $p_{245}=68.07912\to 68.07908\to 68.07907\to 68.07907\to 68.07907$ and $p_{500}=85.57237\to 85.57225\to 85.57223\to 85.57223\to 85.57223$ (**6+ significant digits**).

**1D Budyko–Sellers EBM:** $N_x=32\to 64\to \mathbf{128}\to 256\to 512$ gives $T_{\rm now}=16.31365\to 16.33188\to \mathbf{16.33619}\to 16.33724\to 16.33751^\circ\text{C}$, $T_{850}=23.05857\to 23.04787\to \mathbf{23.04517}\to 23.04449\to 23.04432^\circ\text{C}$, $S_{\rm crit,280}=0.7550\to 0.8000\to \mathbf{0.7600}\to 0.7600\to 0.7600$.

---

## 7. Limitations, Weakest Step & Open Escape Hatches

- **Weakest step**: Because climate is removed from the Gaussian $\Delta\chi^2$ and eccentricity-clock rotation imposes no tension on +5% steps at 130–150 Myr, the headline statistical exclusions rest primarily on the **1D OPAL solar evolution model**, which omits helium/heavy-element gravitational settling and rotational mixing (though non-asymptotic 4th-order $l=0,2$ adiabatic $p$-mode eigenfrequencies independently confirm our turning-point $r_{02}(r \ge 0.05\,R_\odot)$ age offsets to **0.4–3.1%**). We mitigate the missing settling via differential calibration against our own $(L_\odot, R_\odot)$-matched constant-$G$ clock (canceling the baseline offset to first order), low-$Z$ ($Z_0 = 0.015$) sensitivity testing (`4.82–14.50σ`), mesh/time convergence (`0.6%` drift), and an explicit phenomenological $G^4$ floor (`2.38–7.60σ`).
- **Additional modeling assumptions**: (i) Fixed elastic Love number $k_2$ in tidal torque; (ii) fixed non-gravitational constants and nuclear rates; (iii) instantaneous step on Myr timescales (a smoother ramp over $\gg 10$ Myr alters the transient $L_{\min}$ dip and orbital eccentricity impulse, though not the cumulative 4.5 Gyr solar fuel burn or net $I_\oplus, a_E, N_{\rm dy}$ jump).
- **Still open**: Non-universal or screened modified-gravity models (e.g., chameleon/symmetron mechanisms decoupling local solar/terrestrial $G$ from Hubble-flow SNe Ia), 3D spectral GCM radiative-transfer simulations of the moist/runaway greenhouse regime ($S_{\rm pre}/S_0 \sim 1.06\text{–}2.3$), full MESA/GYRE solar calibration with gravitational settling, rotational mixing, and individual non-adiabatic surface-corrected $p$-mode inversions, a time-dependent Love number $k_2(G,\omega)$, and direct U-Pb-calibrated tests of the 405-kyr planetary eccentricity period itself (e.g., Kent et al. 2018).

---

## 8. Reproducibility

All code and compact data files live in this folder (`data/` = 394 KB; no network downloads required). Single-core command (`<3 GB RAM`, ~35 min total: `solar_model.py` ~27 min, `helioseismic_modes.py` ~5 min, `earth_moon_model.py` ~2 min, `paleoclimate_ebm.py` ~1 min, `joint_likelihood.py` ~1 min):

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 \
  bash -c 'python3 -u solar_model.py && \
           python3 -u helioseismic_modes.py && \
           python3 -u earth_moon_model.py && \
           python3 -u paleoclimate_ebm.py && \
           python3 -u joint_likelihood.py'
```

Outputs: `outputs/{solar_results,helioseismic_modes_results,earth_moon_results,paleoclimate_results,joint_results}.json` and `fig{1_solar_gstep,2_earth_prem_rotation,3_paleoclimate_ebm,4_joint_exclusion_plane}.png`.
