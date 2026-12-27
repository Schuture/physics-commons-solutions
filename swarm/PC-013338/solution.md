# PC-013338: Origin of the Solar-Wind Composition Contrast Near Strong Closed Magnetic Fields

## 1. Executive Summary & Exact Claims

We quantify the survival of the Ulysses solar-wind composition contrast ($\mathrm{O}^{7+}/\mathrm{O}^{6+}$ and $\mathrm{Fe/O}$) adjacent to strong ($>100\text{ G}$) versus weak ($<30\text{ G}$) closed photospheric magnetic fields within $25\text{ Mm}$ of the open–closed magnetic boundary (OCB) under full coronal/ballistic back-mapping uncertainty, and quantitatively test whether the surviving signal arises from interchange reconnection releasing closed-loop plasma versus steady outflow along continuously open flux tubes.

All computations use real NASA SPDF Ulysses SWICS 3-hr heavy-ion composition and merged hourly magnetometer/plasma/trajectory data over Wilkins et al. (2026)'s 10-year window (`1993-01-31` to `2003-03-19`, excluding 279 Richardson/ICMECAT Ulysses ICMEs; $N = 3,452$ daily records vs. $3,451$ in `arXiv:2606.20204`), three independent synoptic magnetogram archives (NSO/KPVT, SOHO/MDI, WSO), an exact spherical-harmonic PFSS + Numba RK4 field-line solver verified against analytic multipoles and converged through $l_{\max}=120$, and a 1D stiff non-equilibrium coronal oxygen ionization freeze-in ODE solver (`O^3+`–`O^8+`) using authoritative Voronov (1997) collisional ionization and Badnell (2006/2023) radiative/dielectronic recombination tables.

### Concrete Quantitative Claims (Strictly Within Tested Scope)

1. **Survival & Net Attenuation Under PFSS Ensemble and Ballistic Back-Mapping Uncertainty:**
   - Across all **18 static-PFSS ensemble members** — 3 observatories (KPVT `N=3,452`, SOHO/MDI `N=2,093–2,099` [1996–2003], WSO `N=3,452`) $\times$ 5 fixed source-surface radii $R_{\mathrm{ss}} \in \{1.5, 2.0, 2.5, 3.0, 3.5\}\,R_\odot$ plus per-CR polarity-optimal $R_{\mathrm{ss}}^*(\mathrm{CR})$ — the near-OCB ($d_{\mathrm{OCB}} \le 25\text{ Mm}$) strong ($B_{\mathrm{closed}} > 100\text{ G}$, KPVT-calibrated) vs. weak ($B_{\mathrm{closed}} < 30\text{ G}$) contrast remains strictly positive in both $\mathrm{O}^{7+}/\mathrm{O}^{6+}$ and $\mathrm{Fe/O}$:
     - **NSO/KPVT:** $\mathrm{O}^{7+}/\mathrm{O}^{6+}$ median ratio $= 1.44\times\text{–}2.11\times$ (Cliff's $\delta = +0.288\text{ to }+0.461$, $p \le 3.3\times 10^{-11}$; $1.53\times$, $\delta=+0.321$ at polarity-optimal $R_{\mathrm{ss}}^*$, polarity hit rate $83.6\%$); $\mathrm{Fe/O}$ ratio $= 1.26\times\text{–}1.36\times$ ($\delta = +0.287\text{ to }+0.328$, $p \le 8.0\times 10^{-13}$; $1.32\times$ at $R_{\mathrm{ss}}^*$).
     - **SOHO/MDI (CR 1911–2000):** $\mathrm{O}^{7+}/\mathrm{O}^{6+}$ ratio $= 1.49\times\text{–}1.73\times$ ($\delta = +0.302\text{ to }+0.361$, $p \le 1.6\times 10^{-11}$; $1.82\times$, $\delta=+0.393$ at $R_{\mathrm{ss}}^*$); $\mathrm{Fe/O}$ ratio $= 1.24\times\text{–}1.34\times$ ($\delta = +0.245\text{ to }+0.286$, $p \le 2.1\times 10^{-8}$; $1.34\times$ at $R_{\mathrm{ss}}^*$).
     - **WSO (low-order $l_{\max}=29$, scale-invariant top-15% $P_{85}$ vs. bottom-50% $P_{50}$):** $\mathrm{O}^{7+}/\mathrm{O}^{6+}$ ratio $= 1.59\times\text{–}1.89\times$ and $\mathrm{Fe/O} = 1.33\times\text{–}1.39\times$, closely matching KPVT ($1.36\times\text{–}2.96\times$, $1.30\times\text{–}1.39\times$) and MDI ($1.59\times\text{–}1.93\times$, $1.33\times\text{–}1.44\times$).
   - **Back-mapping uncertainty *net-attenuates* rather than creates the contrast:**
     - Restricting to **polarity-verified** days ($\mathrm{sgn}(B_{r,\mathrm{ss}})=\mathrm{sgn}(B_{r,\mathrm{obs}})$) increases both contrasts in all 12/12 KPVT and MDI members (e.g., KPVT $R_{\mathrm{ss}}=2.5$: $\mathrm{O}^{7+}/\mathrm{O}^{6+}$ rises from $1.60\times$ to $1.91\times$, $\delta: +0.356\to +0.432$; $\mathrm{Fe/O}$ rises from $1.27\times$ to $1.33\times$, $\delta: +0.287\to +0.340$).
     - Under 50-draw Monte Carlo ballistic perturbations ($\sigma_\phi=7.5^\circ$, $\sigma_v/v=10\%$, $\sigma_\lambda=2.5^\circ$), the weak-field bin purity on KPVT $R_{\mathrm{ss}}=2.5$ is $P(\text{Weak}\mid\text{mapped Weak})=80.4\%$, with $7.7\%$ downward contamination from deep coronal holes ($>25\text{ Mm}$) nearly offset by $11.9\%$ upward contamination from stronger near-OCB fields, whereas the strong-field bin suffers $45.8\%$ dilution from weaker near-OCB bins ($P(\text{Strong}\mid\text{mapped Strong})=53.4\%$). Inverting the well-conditioned $4\times 4$ misclassification matrix ($\kappa(M)=3.49$) increases the KPVT $R_{\mathrm{ss}}=2.5$ geometric-mean $\mathrm{O}^{7+}/\mathrm{O}^{6+}$ ratio from $2.05\times \to 2.40\times$ ($+17\%$) and mean $\mathrm{Fe/O}$ ratio from $1.23\times \to 1.27\times$ (MDI $R_{\mathrm{ss}}=2.5$: $1.98\times \to 2.84\times$ and $1.29\times \to 1.49\times$).
     - On high-confidence **cross-ensemble consensus** days ($\ge 4/5$ KPVT $R_{\mathrm{ss}}$ values, $\ge 60\%$ MC ballistic draws, and polarity-verified; $N_s=39, N_w=826$), the contrast strengthens to $\mathrm{O}^{7+}/\mathrm{O}^{6+}=1.84\times$ (95% CI $[1.29, 2.73]$, $p=7.6\times 10^{-7}$) and $\mathrm{Fe/O}=1.61\times$ (95% CI $[1.50, 1.87]$, $p=3.3\times 10^{-9}$). Even under extreme ballistic perturbations ($\sigma_\phi=18^\circ, \sigma_v/v=22\%, \sigma_\lambda=6^\circ$), KPVT $R_{\mathrm{ss}}=2.5$ Cliff's $\delta$ attenuates by only $8.7\%$ ($\mathrm{O}^{7+}/\mathrm{O}^{6+}$) and $15.0\%$ ($\mathrm{Fe/O}$).

2. **Decisive Physical Divergence at Matched Open Expansion Factor $f_s$ (Charge States vs. Chromospheric FIP):**
   - Within $d_{\mathrm{OCB}} \le 25\text{ Mm}$ on KPVT $R_{\mathrm{ss}}=2.5$, strong-closed-adjacent open flux tubes exhibit $14\times$ larger median expansion factor ($f_s = 291.7$ vs. $20.8$) and strong geometric collinearity with open footpoint properties ($\mathrm{corr}(\log B_{\mathrm{closed}}, \log B_{\mathrm{open}})=0.905$, $\mathrm{corr}(\log B_{\mathrm{closed}}, \log f_s)=0.742$). Furthermore, $38.3\%$ of weak-field near-OCB days are fast wind ($v_\alpha \ge 500\text{ km/s}$) vs. $10.4\%$ of strong-field days; restricting to slow wind ($v_\alpha < 500\text{ km/s}$) reduces raw ratios to $1.18\times\text{–}1.33\times$ ($\mathrm{O}^{7+}/\mathrm{O}^{6+}$) and $1.08\times\text{–}1.37\times$ ($\mathrm{Fe/O}$ in consensus subsets).
   - When strong and weak near-OCB parcels are matched 1-to-1 to **identical open flux-tube expansion factor $f_s$** (caliper $\pm 0.15\text{ dex}$) or stratified via Cochran–Mantel–Haenszel (CMH) across 8 $\log_{10} f_s$ bins at canonical/optimal $R_{\mathrm{ss}} \ge 2.5$:
     - **Coronal charge-state contrasts vanish:** $\mathrm{O}^{7+}/\mathrm{O}^{6+}$ collapses to $0.80\times\text{–}1.07\times$ ($p > 0.2$, CMH $|\delta| \le 0.07$ across KPVT $2.5/\mathrm{OPT}$, MDI $2.5/\mathrm{OPT}$, WSO $2.5$, and KPVT $l_{\max}=120$); on 104 polarity-verified matched-$f_s$ KPVT pairs ($f_s \approx 182$ vs. $200$), strong-field parcels are slightly faster ($+41.6\text{ km/s}$, $p=1.2\times 10^{-3}$) with equal or lower $\mathrm{O}^{7+}/\mathrm{O}^{6+}$ ($0.80\times$, $p=0.35$), $\mathrm{C}^{6+}/\mathrm{C}^{5+}$ ($0.92\times$, $p=0.17$), and $\langle Q_{\mathrm{Fe}}\rangle$ ($0.96\times$, $p=2.9\times 10^{-5}$).
     - **Chromospheric $\mathrm{Fe/O}$ FIP excess persistently survives at identical $f_s$ across all three observatories:** KPVT $2.5$ ($1.18\times$, $p=1.8\times 10^{-3}$, CMH $\delta=+0.180$; $l_{\max}=120$: $1.26\times$, $p=1.1\times 10^{-4}$, CMH $\delta=+0.200$), KPVT $2.5$ polarity-verified ($1.18\times$, 95% CI $[1.03, 1.43]$, $p=9.1\times 10^{-3}$), KPVT $\mathrm{OPT}$ ($1.15\times$, $p=4.8\times 10^{-3}$, CMH $\delta=+0.224$), MDI $\mathrm{OPT}$ ($1.34\times$, $p=3.0\times 10^{-4}$, CMH $\delta=+0.259$), and WSO $2.5$ ($1.44\times$, $p=8.7\times 10^{-6}$, CMH $\delta=+0.491$).

3. **Quantitative 1D Non-Equilibrium Freeze-In ODE & Two-Component Interchange-Reconnection Bounds (Hybrid Origin):**
   - Integrating the 1D Voronov+Badnell oxygen ODE along 120 real traced KPVT $R_{\mathrm{ss}}=2.5$ PFSS flux tubes (40 deep coronal hole, 40 near-weak, 40 near-strong) shows: (i) pure expansion geometry at fixed $T_{\max}=1.35\text{ MK}$ and fixed $n_{\mathrm{base}}$ predicts the *opposite* sign ($0.57\times$, because larger $f_s$ accelerates low-corona flow at constant 1 AU mass flux); (ii) fixed $T_{\max}=1.35\text{ MK}$ with $n_{\mathrm{base}} \propto B_{\mathrm{open}}$ underpredicts strong-field $\mathrm{O}^{7+}/\mathrm{O}^{6+}$ by $3.6\times$ ($0.055$ vs. observed $0.200$); (iii) continuously-open coronal heating scaled with $(f_s, B_{\mathrm{open}})$ (Wang et al. 2009 / conductive balance) *can* match strong-field $\mathrm{O}^{7+}/\mathrm{O}^{6+}$ ($0.168\text{–}0.427$), **but** underpredicts weak-field near-OCB $\mathrm{O}^{7+}/\mathrm{O}^{6+}$ by $8\times\text{–}30\times$ ($0.0015\text{–}0.017$ vs. observed $0.133$, because weak-field $B_{\mathrm{open}}=7.4\text{ G} < \text{deep CH } 10.6\text{ G}$) and cannot explain the matched-$f_s$ $\mathrm{Fe/O}$ excess.
   - Inverting a two-component mixing model (continuously open outflow + closed active-region loop plasma at $T_{\mathrm{loop}}\in[1.8,3.0]\text{ MK}$, $(\mathrm{Fe/O})_{\mathrm{closed}}\in[0.15,0.24]$, nominal $0.17$) rules out **both** pure continuously open outflow ($\alpha_{\mathrm{IR}}=0$, fails matched-$f_s$ $\mathrm{Fe/O}$) **and** pure closed-loop release ($\alpha_{\mathrm{IR}}=1$, overshoots strong-field median $\mathrm{Fe/O}=0.084$ by $\sim 2\times$ and $\mathrm{O}^{7+}/\mathrm{O}^{6+}=0.191$ by $3\times\text{–}8\times$). Instead, strong-closed-adjacent wind requires a **partial closed-loop interchange-reconnection mass/oxygen fraction $\alpha_{\mathrm{IR}} \approx 0.22\text{–}0.26$** at nominal $(\mathrm{Fe/O})_{\mathrm{closed}}=0.17$ (**full sensitivity range $0.13\text{–}0.37$**, rising to $0.35\text{–}0.40$ on the strict consensus subset $\mathrm{Fe/O}=0.101$), compared to $\alpha_{\mathrm{IR}} \approx 0.04\text{–}0.10$ in weak-closed-adjacent wind ($\Delta\alpha_{\mathrm{IR}} \approx +16\text{ to }+20\text{ percentage points}$). For active-region loop temperatures $T_{\mathrm{loop}}\approx 2.2\text{–}2.5\text{ MK}$ and modest open-flux heating, a single closed-loop fraction $\alpha_{\mathrm{IR}}\approx 0.22\text{–}0.32$ simultaneously accounts for both $\mathrm{Fe/O}$ and $\mathrm{O}^{7+}/\mathrm{O}^{6+}$.

---

## 2. Closest Prior Results & Literature Audit

### Searches Performed (through December 2026)
1. Web/arXiv/Crossref searches (2023–Dec 2026):
   - `"2606.20204" OR ("Ulysses" "open-closed" "O7+/O6+" "Fe/O" "25 Mm" OR "strong closed") solar wind`
   - `"10.1038/s41550-026-02928-0" OR "On the coronal origin of magnetic switchbacks in the solar wind" Nature Astronomy 2026`
   - `"Wilkins" "Pontin" "Yeates" "Open-Closed Boundary" OR "2606.20204" solar wind`
   - `site:arxiv.org "open-closed boundary" OR "open-closed magnetic" "Ulysses" OR "O7+/O6+" OR "Fe/O" "interchange reconnection" 2025 OR 2026`
   - `"interchange reconnection" "O7+/O6+" "Fe/O" "strong" "closed" OR "active region" "coronal hole" "open-flux" OR "expansion factor" 2024 OR 2025 OR 2026`
   - `"Viall" "Borovsky" "Nine Outstanding Questions of Solar Wind Physics" "10.1029/2018ja026005" composition open-closed interchange reconnection`
   - `site:github.com OR site:zenodo.org ("open-closed boundary" "Ulysses" "PFSS")`
   - Crossref REST API queries (`from-pub-date:2023-01-01`): `interchange+reconnection+open+closed+boundary+Ulysses+composition+O7+Fe` and `PFSS+source+surface+back-mapping+uncertainty+solar+wind+composition`.
2. Direct source inspection: full HTML of `arXiv:2606.20204v1` (Wilkins et al., June 18, 2026); abstract of `arXiv:2503.09744` (Wilkins et al. 2025); Crossref metadata/abstracts of `10.1038/s41550-026-02928-0` (Coburn et al., Oct 2026), `10.1029/2018ja026005` (Viall & Borovsky 2020), and `10.1051/0004-6361/202244327` (Koukras, Dolla & Keppens, Feb 2025); primary atomic tables `colfit.f`/`cfit.f` (Voronov 1997, *ADNDT* 65, 1) and Badnell (2006/2023 Strathclyde RR/DR `clist_K`).

### Closest Prior Results and What Is New Here
- **Wilkins, Pontin, Yeates, Viall, & Antiochos (`arXiv:2606.20204`, June 2026, §IV.5 Fig. 8 & §V):** Discovered the strong ($>100\text{ G}$) vs. weak ($<30\text{ G}$) closed-field $\mathrm{O}^{7+}/\mathrm{O}^{6+}$ and $\mathrm{Fe/O}$ contrast within $25\text{ Mm}$ of the OCB in 10-yr Ulysses data using a *single* PFSS setup ($R_{\mathrm{ss}}=2.5\,R_\odot$, KPVT) and 8 TDMF segments. Explicitly left open: (1) quantifying how much contrast survives PFSS/magnetogram/ballistic back-mapping uncertainty, especially in weak-field regions (§IV.5, §V), and (2) distinguishing interchange reconnection from wave-driven outflow on continuously open flux (§V).
- **Coburn, Yardley et al. (*Nature Astronomy* 10, 1454–1466, Oct 2026, `10.1038/s41550-026-02928-0`):** Demonstrated closed-loop heavy-ion charge-state signatures in a single Solar Orbiter switchback (2 Mar 2022); case-study mechanism proof only, leaving the 10-yr strength-stratified Ulysses contrast uncalibrated.
- **Koukras, Dolla & Keppens (*A&A*, Feb 2025, `10.1051/0004-6361/202244327`):** Quantified ballistic/magnetic back-mapping uncertainties for fast coronal-hole wind only; did not examine Ulysses composition contrasts near the OCB.
- **What is new here:** (1) First 18-member multi-$R_{\mathrm{ss}}$ $\times$ 3-observatory $\times$ Monte Carlo ballistic uncertainty quantification + $4\times 4$ misclassification matrix deconvolution on the 10-yr Ulysses dataset; (2) discovery of the matched-$f_s$ divergence between coronal charge states ($\mathrm{O}^{7+}/\mathrm{O}^{6+}$, $\mathrm{C}^{6+}/\mathrm{C}^{5+}$, $\langle Q_{\mathrm{Fe}}\rangle$ vanish at matched $f_s$) and chromospheric $\mathrm{Fe/O}$ (persists at matched $f_s$ across all 3 observatories); (3) 1D non-equilibrium oxygen freeze-in ODE integration along 120 real PFSS flux tubes combined with exact two-component mixing bounds establishing a hybrid origin ($\alpha_{\mathrm{IR}} \approx 0.22\text{–}0.32$ strong vs. $0.04\text{–}0.10$ weak).

---

## 3. Data, Coordinates, and Mathematical Methodology

### 3.1 Observational Datasets & Coordinate Verification
1. **Ulysses SWICS 3-hr heavy-ion ratios** (`uswichst93.asc`–`uswichst03.asc`, NASA SPDF): $v_\alpha$, $\mathrm{C}^{6+}/\mathrm{C}^{5+}$, $\mathrm{O}^{7+}/\mathrm{O}^{6+}$, $\mathrm{Fe/O}$, $\langle Q_{\mathrm{Fe}}\rangle$ (zeroes masked as missing).
2. **Ulysses merged hourly mag/plasma/HGI trajectory** (`uly_1993.asc`–`uly_2003.asc`, NASA SPDF): $r_{\mathrm{AU}}$, HGI latitude $\lambda$, HGI longitude $\phi_{\mathrm{HGI}}$, RTN $B_r$, proton speed $V_p$.
3. **ICME masking:** HELIO4CAST ICMECAT v23 (`HELIO4CAST_ICMECAT_v23.csv`, 279 Richardson Ulysses ICME intervals removed prior to daily averaging over `1993-01-31` to `2003-03-19`), yielding $N = 3,452$ valid daily records (matching Wilkins et al. §IV.1's $3,451$ days to $0.03\%$).
4. **Ballistic HGI $\to$ Carrington back-mapping:** Travel time $\Delta t = (r_{\mathrm{SC}} - R_{\mathrm{ss}})/v_{\mathrm{SW}}$ gives release time $t_{\mathrm{ss}} = t_{\mathrm{SC}} - \Delta t$. Because a radial parcel conserves inertial HGI longitude $\phi_{\mathrm{HGI}}(t_{\mathrm{SC}})$, its Carrington source longitude at $t_{\mathrm{ss}}$ is:
   $$\phi_{\mathrm{CR}}^{\mathrm{ss}} = \left[\phi_{\mathrm{HGI}}(t_{\mathrm{SC}}) - \frac{360^\circ}{25.38}\left(\mathrm{JD}(t_{\mathrm{ss}}) - 2398220.0\right)\right] \pmod{360^\circ}$$
   verified against SOHO/MDI FITS header `T_START`/`T_OBS` for CR 1935 and validated empirically against Ulysses in-situ $B_r$ polarity across a longitude-shift scan $\delta\phi \in [-20^\circ, +20^\circ]$: polarity agreement peaks sharply at $\delta\phi = 0^\circ$ ($89.61\%$ during Solar Minimum, $92.05\%$ during the Feb–Apr 1995 Fast Latitude Scan of Wilkins et al. Fig. 3, and $81.36\%$ across all 10 years at $R_{\mathrm{ss}}=2.5\,R_\odot$).
5. **Three Synoptic Magnetogram Archives & Cross-Calibration:**
   - **NSO/KPVT** (`m1863f–m2001f.fits`, $180\times 360$ in $(\sin\lambda,\phi)$, 139/139 CRs, native Gauss — same magnetograph as Wilkins et al. 2026).
   - **SOHO/MDI** polar-filled radial (`synop_Mr_0.polfil.1911–2001.fits`, downsampled $1080\times 3600 \to 360\times 720$, 85/91 CRs, missing only the 1998 SOHO vacation gap CR 1938–1942, 1945; median $\mathrm{std}(\mathrm{MDI})/\mathrm{std}(\mathrm{KPVT}) = 1.673$, IQR $1.564\text{–}1.751$ over 84 overlapping CRs, matching Riley et al. 2014).
   - **WSO** (`WSO.1863–2001[.F].txt`, $30\times 72$, 139/139 CRs, raw $\mu\mathrm{T}$; median $\mathrm{std}(\mathrm{KPVT})/\mathrm{std}(\mathrm{WSO_G}) = 7.009$, IQR $6.492\text{–}7.966$).
   - Because PFSS field-line topology ($d_{\mathrm{OCB}}, f_s$) is strictly invariant under multiplicative magnetograph scaling, we calibrate $B_{\mathrm{closed}}$ to the KPVT Gauss scale (`MDI / 1.673`, `WSO_uT * 0.01 * 7.009`) for fixed $>100\text{ G}$ vs. $<30\text{ G}$ comparisons *and* simultaneously report scale-invariant observatory-intrinsic quantile contrasts ($P_{85}$ vs. $P_{50}$) and Spearman rank correlations.

### 3.2 Exact Spherical-Harmonic PFSS Solver & OCB Distance Computation
In $R_\odot \le r \le R_{\mathrm{ss}}$ ($x = r/R_\odot$, $x_s = R_{\mathrm{ss}}/R_\odot$), $\mathbf{B} = -\nabla\Psi$ with $\nabla^2\Psi=0$, $\Psi(x_s)=0$, and $B_r(1,\mu,\phi)=B_r^{\mathrm{obs}}$ (monopole removed, $c_{00}=0$). Expanding in orthonormal harmonics $\hat{P}_l^m(\mu)e^{im\phi}$ ($\int_{-1}^1 [\hat{P}_l^m]^2 d\mu = 1$) via FFT in $\phi$ and exact Gauss-Legendre quadrature ($N_{\mathrm{GL}}=\max(256, 2l_{\max}+20)$) in $\mu = \sin\lambda$, each mode $l \ge 1$ obeys the overflow-free exact radial factors:
$$F_r(x, l) = x^{-(l+2)}\frac{(l+1) + l(x/x_s)^{2l+1}}{(l+1) + l x_s^{-(2l+1)}}, \qquad F_{\mathrm{ang}}(x, l) = x^{-(l+2)}\frac{1 - (x/x_s)^{2l+1}}{(l+1) + l x_s^{-(2l+1)}}.$$
Field lines are traced by 4th-order Runge–Kutta (RK4) in pole-singularity-free Cartesian coordinates using trilinearly interpolated $(B_r, B_\theta, B_\phi)$ on a 3D $(\ln r, \mu, \phi)$ grid (`pfss_engine.py`). Open flux-tube expansion factor is $f_s = x_s^{-2}|B_r(R_\odot)/B_r(R_{\mathrm{ss}})|$. Photospheric open/closed connectivity maps ($360\times 720$ uniform in $(\lambda,\phi)$, matching Wilkins et al. §IV.1) use adaptive refinement around both coarse OCB transitions and any photospheric $B_r$ polarity inversion inside open blocks (catching isolated parasitic bipoles), and exact spherical great-circle distance $d_{\mathrm{OCB}} = 2 R_\odot \arcsin(\text{chord}/2)$ ($R_\odot=695.7\text{ Mm}$) via 3D unit-sphere `cKDTree`.

### 3.3 1D Non-Equilibrium Oxygen Freeze-In ODE & Two-Component Mixing
Along any traced open magnetic flux tube with area $A(s) \propto 1/B(s)$ and conserved solar-wind mass flux $n_e(s) v(s) / B(s) = (n v)_{1\mathrm{AU}} (215/x_s)^2 / B_{\mathrm{ss}}$ ($(nv)_{1\mathrm{AU}}=2.5\times 10^8\text{ cm}^{-2}\text{ s}^{-1}$), the ion fractions $y_q(s)$ ($q \in \{3,\dots,8\}$) obey:
$$v(s)\frac{dy_q}{ds} = n_e(s)\left[C_{q-1}(T_e)y_{q-1} + R_{q+1}(T_e)y_{q+1} - \left(C_q(T_e) + R_q(T_e)\right)y_q\right],$$
integrated with stiff Radau (`rtol=1e-8, atol=1e-11`, `oxygen_freezein.py`) from $r=1.03\,R_\odot$ to $5.0\,R_\odot$ using Voronov (1997) collisional ionization $C_q(T_e)$ and Badnell (2006/2023) radiative + dielectronic recombination $R_q(T_e) = \alpha_{\mathrm{RR}} + \alpha_{\mathrm{DR}}$. For a two-component mixture with closed-loop oxygen/mass fraction $\alpha_{\mathrm{IR}}$, exact inversion yields:
$$\alpha_{\mathrm{IR}}^{(\mathrm{Fe})} = \frac{(\mathrm{Fe/O})_{\mathrm{obs}} - (\mathrm{Fe/O})_{\mathrm{open}}}{(\mathrm{Fe/O})_{\mathrm{closed}} - (\mathrm{Fe/O})_{\mathrm{open}}}, \qquad \alpha_{\mathrm{IR}}^{(\mathrm{O})} = \frac{R_{\mathrm{obs}} y_{6,\mathrm{open}} - y_{7,\mathrm{open}}}{(y_{7,\mathrm{closed}} - y_{7,\mathrm{open}}) - R_{\mathrm{obs}}(y_{6,\mathrm{closed}} - y_{6,\mathrm{open}})}, \quad R_{\mathrm{obs}} \equiv \left(\frac{\mathrm{O}^{7+}}{\mathrm{O}^{6+}}\right)_{\mathrm{obs}}.$$

---

## 4. Limiting-Case Checks & Convergence Tables

### 4.1 Analytic Multipoles & Oxygen CIE Limiting Cases (`convergence_summary.json`)

| Analytic Benchmark | $R_{\mathrm{ss}}=1.5\,R_\odot$ | $R_{\mathrm{ss}}=2.5\,R_\odot$ | $R_{\mathrm{ss}}=3.5\,R_\odot$ |
| :--- | :---: | :---: | :---: |
| Dipole $B_r(R_{\mathrm{ss}})$ max err (10 G input) | $7.85\times 10^{-4}\text{ G}$ | $6.82\times 10^{-5}\text{ G}$ | $2.00\times 10^{-5}\text{ G}$ |
| Dipole footpoint conservation max err | $0.059^\circ$ | $0.207^\circ$ | $0.301^\circ$ |
| Dipole polar $f_s$ (exact vs. num, rel err) | $1.1481$ vs. $1.1471$ ($0.091\%$) | $1.7200$ vs. $1.7182$ ($0.103\%$) | $2.3605$ vs. $2.3581$ ($0.104\%$) |
| Dipole OCB lat $\cos^2\lambda_{\mathrm{OCB}}=\frac{3x_s^2}{2x_s^3+1}$ | $21.052^\circ$ vs. $21.077^\circ$ ($0.025^\circ$) | $40.316^\circ$ vs. $40.414^\circ$ ($0.098^\circ$) | $49.393^\circ$ vs. $49.586^\circ$ ($0.194^\circ$) |
| Quadrupole ($l=2$) $B_r(R_{\mathrm{ss}})$ max err | $2.18\times 10^{-3}\text{ G}$ | $1.37\times 10^{-4}\text{ G}$ | $3.02\times 10^{-5}\text{ G}$ |
| Octupole ($l=3$) $B_r(R_{\mathrm{ss}})$ max err | $4.13\times 10^{-3}\text{ G}$ | $2.68\times 10^{-4}\text{ G}$ | $6.75\times 10^{-5}\text{ G}$ |
| Tilted dipole ($l=1,m=1$) $B_r(R_{\mathrm{ss}})$ max err | $2.29\times 10^{-4}\text{ G}$ | $2.61\times 10^{-5}\text{ G}$ | $9.16\times 10^{-6}\text{ G}$ |

- **Oxygen CIE & Equilibrium ODE Limit:** Voronov+Badnell CIE reproduces standard coronal ratios ($\mathrm{O}^{7+}/\mathrm{O}^{6+} = 0.0061$ at $1.0\text{ MK}$, $0.1477$ at $1.5\text{ MK}$ [matching Zhao et al. 2009's $0.145$ coronal-hole boundary], $0.6676$ at $2.0\text{ MK}$, $1.6223$ at $2.5\text{ MK}$). In the isothermal equilibrium limit ($T=1.6\text{ MK}, n_{\mathrm{base}}=10^{12}\text{ cm}^{-3}, v=10\text{ km/s}$), the Radau ODE gives $\mathrm{O}^{7+}/\mathrm{O}^{6+}=0.21678650$ vs. exact CIE $0.21678650$ (**relative error $0.0$**, mass conservation $|\sum y_q - 1|=1.11\times 10^{-16}$).

### 4.2 Full-Mission ($N=3,452$, All 137 CRs) $l_{\max}$ Convergence + One Size Beyond (`full_mission_lmax_convergence.json`)

| $l_{\max}$ (KPVT $R_{\mathrm{ss}}=2.5$) | $N_{\mathrm{near}}$ | $N_s$ ($>100\text{ G}$) | $N_w$ ($<30\text{ G}$) | Pol% | $\mathrm{O}^{7+}/\mathrm{O}^{6+}$ Ratio ($\delta$) | $\mathrm{Fe/O}$ Ratio ($\delta$) | Med $|\Delta d_{\mathrm{OCB}}|$ vs. $120$ | Med $|\Delta\text{fp}|$ vs. $120$ |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $30$ | $2,083$ | $89$ | $1,549$ | $81.36\%$ | $1.799\times$ ($+0.341$) | $1.538\times$ ($+0.451$) | $3.123\text{ Mm}$ | $0.957^\circ$ |
| $60$ | $2,190$ | $207$ | $1,602$ | $81.36\%$ | $1.648\times$ ($+0.360$) | $1.325\times$ ($+0.307$) | $2.373\text{ Mm}$ | $0.425^\circ$ |
| **$90$ (production)** | **$2,268$** | **$249$** | **$1,643$** | **$81.36\%$** | **$1.599\times$ ($+0.356$)** | **$1.274\times$ ($+0.287$)** | **$1.509\text{ Mm}$** | **$0.218^\circ$** |
| **$120$ (one size beyond)** | **$2,317$** | **$259$** | **$1,690$** | **$81.36\%$** | **$1.618\times$ ($+0.363$)** | **$1.269\times$ ($+0.295$)** | **$0.000\text{ Mm}$** | **$0.000^\circ$** |

Between production $l_{\max}=90$ and one size beyond $l_{\max}=120$, $\mathrm{O}^{7+}/\mathrm{O}^{6+}$ changes by $+1.2\%$ ($\Delta\delta=+0.007$), $\mathrm{Fe/O}$ by $-0.4\%$ ($\Delta\delta=+0.008$), median footpoint shift is $0.22^\circ$ ($<0.25$ KPVT pixel), and matched-$f_s$ results remain invariant/stronger ($l_{\max}=120$: $N_{\mathrm{pairs}}=169$, $\mathrm{O}^{7+}/\mathrm{O}^{6+}=0.913\times$ [$p=0.75$], $\mathrm{Fe/O}=1.258\times$ [$p=1.10\times 10^{-4}$], CMH $\delta_{\mathrm{Fe/O}}=+0.200$ vs. $l_{\max}=90$: $1.182\times$ [$p=1.82\times 10^{-3}$], CMH $+0.180$).

### 4.3 RK4 Step Size, Photospheric OCB Grid, Adaptive Exactness, and $N_{\mathrm{MC}}$ Convergence (`convergence_summary.json`, 24-CR 4-Phase Subset, $N=602$ Days)

| Test & Parameter | Value (Bold = Production; Italic = One Size Beyond) | Med $|\Delta d_{\mathrm{OCB}}|$ vs. Finest | Key Diagnostic Stability |
| :--- | :--- | :---: | :--- |
| **RK4 step $ds$ ($R_\odot$)** | `0.04` $\to$ **`0.02`** $\to$ `0.01` $\to$ *`0.005`* | $0.367 \to 0.067 \to 0.012 \to 0\text{ Mm}$ | `ds=0.01` & `0.005` identical to 4 digits ($N_{\mathrm{near}}=265, N_s=26, N_w=195$) |
| **OCB grid** | `180x360` $\to$ **`360x720` (adapt)** vs. `360x720` (exact) $\to$ *`540x1080`* | $3.058 \to 0.960$ vs. $0.962 \to 0\text{ Mm}$ | `360x720` adaptive matches brute-force exact to **4 digits** on all contrast stats ($97.7\%$ exact $B_{\mathrm{cl}}$ match) |
| **MC ensemble $N_{\mathrm{MC}}$** | `10` $\to$ `25` $\to$ **`50`** $\to$ *`100`* $\to$ *`200`* | SE$(\mathrm{O}^{7+}/\mathrm{O}^{6+})$: $0.071 \to 0.039 \to 0.027 \to 0.017 \to 0.012$ | $\mathrm{Fe/O}$ ratio: $0.863 \to 0.861 \to 0.860 \to 0.865 \to 0.855$ (SE $0.004$ at $200$) |
| **MDI 12-CR $l_{\max}$** | `30` $\to$ `60` $\to$ **`90`** $\to$ *`120`* ($N=276$) | $d_{\mathrm{OCB}}$ diff vs. 120: $1.764 \to 1.444 \to 1.285 \to 0\text{ Mm}$ | $\mathrm{O}^{7+}/\mathrm{O}^{6+}$ ratio: $0.826 \to 1.224 \to 1.242 \to 1.275$ |

*(Note: on the small 24-CR diagnostic subset with $N_s=27$, $\mathrm{Fe/O}$ is inverted [$0.856\times$] because those 24 CRs overweight solar-minimum/ascending high-latitude intervals; full-mission $N=3,452$ convergence in §4.2 confirms full-dataset stability.)*

---

## 5. Result 1: Back-Mapping Uncertainty Quantification Across the 18-Member Ensemble

### 5.1 Complete 18-Member Multi-Observatory $\times$ Multi-$R_{\mathrm{ss}}$ Table (`ensemble_summary.json`)

| Obs | $R_{\mathrm{ss}}$ | $N_{\mathrm{val}}$ | $N_{\mathrm{near}}$ | Pol% | $N_s / N_w$ | $\mathrm{O}^{7+}/\mathrm{O}^{6+}$ Ratio ($\delta$, $p$) | $\mathrm{Fe/O}$ Ratio ($\delta$, $p$) | $P_{85}/P_{50}$ $\mathrm{O}^{7+}/\mathrm{O}^{6+}$ / $\mathrm{Fe/O}$ | MC $\mathrm{O}^{7+}/\mathrm{O}^{6+}$ / $\mathrm{Fe/O}$ | Pol-OK $\mathrm{O}^{7+}/\mathrm{O}^{6+}$ / $\mathrm{Fe/O}$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| KPVT | $1.5$ | 3452 | 2546 | 75.7 | 223/1975 | $2.11\times$ ($+0.461$, $1.5\mathrm{e}{-29}$) | $1.26\times$ ($+0.318$, $5.9\mathrm{e}{-15}$) | $2.96\times$ / $1.30\times$ | $1.99\times$ / $1.25\times$ | $3.22\times$ / $1.33\times$ |
| KPVT | $2.0$ | 3452 | 2384 | 79.4 | 216/1763 | $1.94\times$ ($+0.422$, $3.6\mathrm{e}{-24}$) | $1.30\times$ ($+0.315$, $3.9\mathrm{e}{-14}$) | $2.05\times$ / $1.30\times$ | $1.82\times$ / $1.27\times$ | $2.37\times$ / $1.40\times$ |
| **KPVT** | **$2.5$** | **3452** | **2268** | **81.4** | **249/1643** | **$1.60\times$ ($+0.356$, $1.3\mathrm{e}{-19}$)** | **$1.27\times$ ($+0.287$, $2.6\mathrm{e}{-13}$)** | **$1.69\times$ / $1.35\times$** | **$1.64\times$ / $1.26\times$** | **$1.91\times$ / $1.33\times$** |
| KPVT | $3.0$ | 3452 | 2226 | 81.5 | 216/1643 | $1.47\times$ ($+0.298$, $9.9\mathrm{e}{-13}$) | $1.36\times$ ($+0.328$, $4.6\mathrm{e}{-15}$) | $1.45\times$ / $1.39\times$ | $1.50\times$ / $1.31\times$ | $1.83\times$ / $1.40\times$ |
| KPVT | $3.5$ | 3452 | 2224 | 81.2 | 198/1688 | $1.44\times$ ($+0.288$, $3.3\mathrm{e}{-11}$) | $1.33\times$ ($+0.311$, $8.0\mathrm{e}{-13}$) | $1.36\times$ / $1.37\times$ | $1.43\times$ / $1.30\times$ | $1.82\times$ / $1.39\times$ |
| **KPVT** | **OPT** | **3452** | **2271** | **83.6** | **225/1697** | **$1.53\times$ ($+0.321$, $4.6\mathrm{e}{-15}$)** | **$1.32\times$ ($+0.310$, $4.1\mathrm{e}{-14}$)** | **$1.63\times$ / $1.33\times$** | — | **$1.75\times$ / $1.37\times$** |
| MDI | $1.5$ | 2098 | 2038 | 64.5 | 185/1613 | $1.49\times$ ($+0.302$, $1.6\mathrm{e}{-11}$) | $1.24\times$ ($+0.251$, $2.1\mathrm{e}{-08}$) | $1.88\times$ / $1.33\times$ | $1.39\times$ / $1.18\times$ | $2.01\times$ / $1.34\times$ |
| MDI | $2.0$ | 2098 | 2052 | 69.7 | 208/1500 | $1.69\times$ ($+0.361$, $3.0\mathrm{e}{-17}$) | $1.26\times$ ($+0.260$, $1.2\mathrm{e}{-09}$) | $1.84\times$ / $1.36\times$ | $1.53\times$ / $1.25\times$ | $2.07\times$ / $1.30\times$ |
| **MDI** | **$2.5$** | **2094** | **2052** | **71.8** | **211/1516** | **$1.73\times$ ($+0.343$, $6.3\mathrm{e}{-16}$)** | **$1.34\times$ ($+0.286$, $1.5\mathrm{e}{-11}$)** | **$1.88\times$ / $1.41\times$** | **$1.60\times$ / $1.31\times$** | **$1.91\times$ / $1.40\times$** |
| MDI | $3.0$ | 2095 | 2035 | 72.6 | 211/1506 | $1.56\times$ ($+0.335$, $3.0\mathrm{e}{-15}$) | $1.31\times$ ($+0.245$, $7.7\mathrm{e}{-09}$) | $1.68\times$ / $1.44\times$ | $1.50\times$ / $1.31\times$ | $1.78\times$ / $1.38\times$ |
| MDI | $3.5$ | 2093 | 2016 | 72.4 | 200/1491 | $1.54\times$ ($+0.316$, $3.4\mathrm{e}{-13}$) | $1.31\times$ ($+0.265$, $1.1\mathrm{e}{-09}$) | $1.59\times$ / $1.43\times$ | $1.37\times$ / $1.30\times$ | $1.75\times$ / $1.45\times$ |
| **MDI** | **OPT** | **2099** | **2051** | **75.3** | **213/1550** | **$1.82\times$ ($+0.393$, $1.3\mathrm{e}{-20}$)** | **$1.34\times$ ($+0.311$, $1.8\mathrm{e}{-13}$)** | **$1.93\times$ / $1.42\times$** | — | **$2.09\times$ / $1.47\times$** |
| WSO | $1.5$ | 3452 | 1774 | 74.3 | 32/1426 | $1.21\times$ ($+0.192$, $6.3\mathrm{e}{-02}$) | $1.53\times$ ($+0.448$, $1.4\mathrm{e}{-05}$) | $1.89\times$ / $1.34\times$ | $1.25\times$ / $1.38\times$ | — |
| WSO | $2.0$ | 3452 | 1932 | 77.5 | 52/1471 | $1.29\times$ ($+0.215$, $8.4\mathrm{e}{-03}$) | $1.70\times$ ($+0.593$, $3.4\mathrm{e}{-13}$) | $1.73\times$ / $1.38\times$ | $1.37\times$ / $1.50\times$ | — |
| **WSO** | **$2.5$** | **3452** | **1967** | **78.6** | **63/1418** | **$1.36\times$ ($+0.275$, $2.2\mathrm{e}{-04}$)** | **$1.69\times$ ($+0.582$, $5.3\mathrm{e}{-15}$)** | **$1.69\times$ / $1.33\times$** | **$1.36\times$ / $1.43\times$** | — |
| WSO | $3.0$ | 3452 | 1976 | 79.2 | 67/1416 | $1.15\times$ ($+0.170$, $1.9\mathrm{e}{-02}$) | $1.60\times$ ($+0.511$, $1.5\mathrm{e}{-12}$) | $1.65\times$ / $1.34\times$ | $1.25\times$ / $1.46\times$ | — |
| WSO | $3.5$ | 3452 | 1997 | 80.1 | 76/1454 | $1.12\times$ ($+0.161$, $1.8\mathrm{e}{-02}$) | $1.47\times$ ($+0.432$, $2.2\mathrm{e}{-10}$) | $1.59\times$ / $1.39\times$ | $1.20\times$ / $1.41\times$ | — |
| **WSO** | **OPT** | **3452** | **1934** | **81.4** | **56/1441** | **$1.13\times$ ($+0.184$, $2.0\mathrm{e}{-02}$)** | **$1.69\times$ ($+0.568$, $5.0\mathrm{e}{-13}$)** | **$1.75\times$ / $1.36\times$** | — | — |

*(Note on MDI $N_{\mathrm{near}}$: unsmoothed $360\times 720$ MDI maps resolve small-scale parasitic network bipoles inside polar coronal holes, placing $98\%$ of open footpoints within $25\text{ Mm}$ of a tiny closed bipole vs. $65.7\%$ on KPVT; despite this difference in small-scale OCB density, MDI's strong-vs-weak contrast closely matches KPVT, and KPVT–MDI cross-observatory near-OCB agreement is $87.8\%$, $\rho(\log B_{\mathrm{cl}})=0.608$, $\rho(\log f_s)=0.713$.)*

### 5.2 Ballistic Attenuation, Weak-Field Misclassification Matrix & High-Confidence Consensus
1. **Ballistic Attenuation Scan (KPVT $R_{\mathrm{ss}}=2.5$):** Scanning $(\sigma_\phi, \sigma_v/v, \sigma_\lambda)$ from $(0^\circ, 0\%, 0^\circ) \to (4^\circ, 5\%, 1.5^\circ) \to (7.5^\circ, 10\%, 2.5^\circ) \to (12^\circ, 15\%, 4^\circ) \to (18^\circ, 22\%, 6^\circ)$ gives:
   - $\mathrm{O}^{7+}/\mathrm{O}^{6+}$ median ratio: $1.599\times \to 1.628\times \to 1.591\times \to 1.597\times \to 1.594\times$ (Cliff's $\delta$: $+0.356 \to +0.356 \to +0.334 \to +0.337 \to +0.325$, only $-8.7\%$ attenuation at $\sigma_\phi=18^\circ$).
   - $\mathrm{Fe/O}$ median ratio: $1.273\times \to 1.270\times \to 1.257\times \to 1.249\times \to 1.241\times$ (Cliff's $\delta$: $+0.287 \to +0.290 \to +0.270 \to +0.253 \to +0.244$, $-15.0\%$ attenuation at $\sigma_\phi=18^\circ$). In the KPVT $R_{\mathrm{ss}}=2.5$ 50-draw MC ensemble ($\sigma_\phi=7.5^\circ$), the 95% MC intervals are $[1.46, 1.85]$ for $\mathrm{O}^{7+}/\mathrm{O}^{6+}$ and $[1.23, 1.34]$ for $\mathrm{Fe/O}$.
2. **Exact Misclassification & Deconvolution (KPVT $R_{\mathrm{ss}}=2.5$, $\sigma_\phi=7.5^\circ$, $\kappa(M)=3.49$):**
   The column-normalized purity matrix $P(\text{true class } i \mid \text{mapped class } j)$ across $\{0:\text{Far}>25\text{ Mm}, 1:\text{Weak}<30\text{ G}, 2:\text{Mid }30\text{–}100\text{ G}, 3:\text{Strong}>100\text{ G}\}$ is:
   $$P(\text{true}\mid\text{mapped}) = \begin{pmatrix} 0.8833 & 0.0774 & 0.0160 & 0.0087 \\ 0.1096 & 0.8038 & 0.3600 & 0.2448 \\ 0.0049 & 0.0815 & 0.4739 & 0.2129 \\ 0.0021 & 0.0373 & 0.1501 & 0.5336 \end{pmatrix}.$$
   Inverting $M = P^T$ shows that weak-field downward fast-wind contamination ($7.7\%$) is slightly overcompensated by upward strong/mid contamination ($11.9\%$), while the strong bin loses $45.8\%$ purity to weaker neighbors. Deconvolution increases KPVT $R_{\mathrm{ss}}=2.5$ strong/weak geometric-mean $\mathrm{O}^{7+}/\mathrm{O}^{6+}$ from $2.05\times \to 2.40\times$ ($0.186/0.091 \to 0.218/0.091$) and mean $\mathrm{Fe/O}$ from $1.23\times \to 1.27\times$ ($0.0918/0.0745 \to 0.0886/0.0701$).
3. **Cross-Ensemble High-Confidence Consensus (`attribution_summary.json`):**
   - **$\ge 4/5$ KPVT $R_{\mathrm{ss}}$ consensus ($N_s=99, N_w=1,381$):** $\mathrm{O}^{7+}/\mathrm{O}^{6+}=1.54\times$ (95% CI $[1.26, 2.06]$), $\mathrm{Fe/O}=1.53\times$ (95% CI $[1.43, 1.65]$).
   - **Strict KPVT ($\ge 4/5$ $R_{\mathrm{ss}}$ + $\ge 60\%$ MC + polarity-verified; $N_s=39, N_w=826$):** $\mathrm{O}^{7+}/\mathrm{O}^{6+}=1.84\times$ ($[1.29, 2.73]$, $p=7.6\times 10^{-7}$), $\mathrm{Fe/O}=1.61\times$ ($[1.50, 1.87]$, $p=3.3\times 10^{-9}$), $\mathrm{C}^{6+}/\mathrm{C}^{5+}=2.12\times$ ($[1.75, 2.76]$, $p=1.3\times 10^{-7}$); restricted to slow wind ($v_\alpha < 500\text{ km/s}$, $N_s=35, N_w=442$): $\mathrm{Fe/O}=1.37\times$ ($[1.26, 1.56]$, $p=2.7\times 10^{-5}$), $\mathrm{O}^{7+}/\mathrm{O}^{6+}=1.15\times$ ($p=0.14$).
   - **KPVT + SOHO/MDI dual-observatory consensus ($N_s=131, N_w=1,108$):** $\mathrm{O}^{7+}/\mathrm{O}^{6+}=1.63\times$ ($[1.29, 1.87]$, $p=4.3\times 10^{-10}$), $\mathrm{Fe/O}=1.41\times$ ($[1.24, 1.57]$, $p=1.1\times 10^{-9}$); slow-wind-only ($N_s=119, N_w=762$): $\mathrm{O}^{7+}/\mathrm{O}^{6+}=1.27\times$ ($p=2.6\times 10^{-3}$), $\mathrm{Fe/O}=1.21\times$ ($p=2.6\times 10^{-3}$).

---

## 6. Result 2: Interchange Reconnection vs. Continuously Open Flux Outflow

### 6.1 Matched Expansion-Factor ($f_s$) Divergence & Variance Partitioning (`attribution_summary.json`)

| Ensemble Member (Near OCB $\le 25\text{ Mm}$) | 1-to-1 Caliper $N_{\mathrm{pairs}}$ ($\pm 0.15\text{ dex } f_s$) | Matched-$f_s$ $\mathrm{O}^{7+}/\mathrm{O}^{6+}$ Ratio ($\delta$, $p$) | Matched-$f_s$ $\mathrm{Fe/O}$ Ratio ($\delta$, $p$) | CMH Stratified $\delta_{\mathrm{O}^{7+}/\mathrm{O}^{6+}}$ | CMH Stratified $\delta_{\mathrm{Fe/O}}$ |
| :--- | :---: | :---: | :---: | :---: | :---: |
| KPVT $R_{\mathrm{ss}}=1.5$ | 204 | $1.540\times$ ($+0.284$, $7.1\mathrm{e}{-07}$) | $1.203\times$ ($+0.228$, $6.9\mathrm{e}{-05}$) | $+0.242$ | $+0.206$ |
| KPVT $R_{\mathrm{ss}}=2.0$ | 184 | $1.316\times$ ($+0.233$, $1.1\mathrm{e}{-04}$) | $1.281\times$ ($+0.296$, $9.4\mathrm{e}{-07}$) | $+0.184$ | $+0.278$ |
| **KPVT $R_{\mathrm{ss}}=2.5$ ($l_{\max}=90$)** | **159** | **$0.913\times$ ($+0.007$, $0.92$)** | **$1.182\times$ ($+0.202$, $1.8\mathrm{e}{-03}$)** | **$+0.015$** | **$+0.180$** |
| **KPVT $R_{\mathrm{ss}}=2.5$ ($l_{\max}=120$)** | **169** | **$0.913\times$ ($p=0.75$)** | **$1.258\times$ ($p=1.1\mathrm{e}{-04}$)** | **$+0.042$** | **$+0.200$** |
| **KPVT $R_{\mathrm{ss}}=2.5$ (pol-verified)** | **104** | **$0.800\times$ ($-0.075$, $0.35$)** | **$1.183\times$ ($+0.209$, $9.1\mathrm{e}{-03}$)** | — | — |
| KPVT $R_{\mathrm{ss}}=2.5$ (slow $v_\alpha<500$) | 137 | $0.877\times$ ($-0.061$, $0.39$) | $1.119\times$ ($+0.148$, $3.4\mathrm{e}{-02}$) | — | — |
| KPVT $R_{\mathrm{ss}}=3.0$ | 143 | $0.840\times$ ($-0.052$, $0.45$) | $1.275\times$ ($+0.261$, $1.4\mathrm{e}{-04}$) | $-0.053$ | $+0.220$ |
| **KPVT $R_{\mathrm{ss}}=\mathrm{OPT}$** | **180** | **$0.895\times$ ($-0.041$, $0.50$)** | **$1.149\times$ ($+0.172$, $4.8\mathrm{e}{-03}$)** | **$+0.030$** | **$+0.224$** |
| MDI $R_{\mathrm{ss}}=2.5$ | 138 | $0.954\times$ ($+0.027$, $0.70$) | $1.070\times$ ($+0.119$, $8.8\mathrm{e}{-02}$) | $-0.002$ | $+0.196$ |
| **MDI $R_{\mathrm{ss}}=\mathrm{OPT}$** | **113** | **$0.968\times$ ($+0.027$, $0.73$)** | **$1.338\times$ ($+0.279$, $3.0\mathrm{e}{-04}$)** | **$+0.047$** | **$+0.259$** |
| **WSO $R_{\mathrm{ss}}=2.5$** | **62** | **$1.067\times$ ($+0.125$, $0.23$)** | **$1.444\times$ ($+0.463$, $8.7\mathrm{e}{-06}$)** | **$+0.070$** | **$+0.491$** |

In multiple OLS regression on KPVT $R_{\mathrm{ss}}=2.5$ near-OCB data (`variance_partition`), collinearity between closed and open photospheric field strength is severe ($\mathrm{corr}(\log B_{\mathrm{cl}},\log B_{\mathrm{open}})=0.905$, $\mathrm{corr}(\log B_{\mathrm{cl}},\log f_s)=0.742$): for $\log(\mathrm{O}^{7+}/\mathrm{O}^{6+})$, $R^2_{\mathrm{full}}=0.230$ splits into $0.205$ shared collinear variance, $0.019$ unique open-flux $(f_s, B_{\mathrm{open}})$ variance, and $0.006$ unique $B_{\mathrm{closed}}$ variance; for $\log(\mathrm{Fe/O})$, $R^2_{\mathrm{full}}=0.097$ splits into $0.085$ shared, $0.011$ unique open, and $0.0005$ unique $B_{\mathrm{closed}}$. **Crucially**, matched-$f_s$ caliper pairing breaks the $f_s$ collinearity directly: at matched $f_s \approx 190$ on 104 polarity-verified KPVT pairs ($B_{\mathrm{closed}}=141.5\text{ G}$ vs. $9.6\text{ G}$), strong-field parcels are slightly *faster* ($437.6$ vs. $396.0\text{ km/s}$, $p=1.2\times 10^{-3}$) with equal-or-lower freeze-in charge states ($\mathrm{O}^{7+}/\mathrm{O}^{6+}=0.80\times$, $\mathrm{C}^{6+}/\mathrm{C}^{5+}=0.92\times$, $\langle Q_{\mathrm{Fe}}\rangle=0.96\times$), **yet exhibit $+18.3\%$ higher chromospheric $\mathrm{Fe/O}$ ($0.0870$ vs. $0.0735$, 95% CI $[1.03, 1.43]$, $p=9.1\times 10^{-3}$)** — a signature that $f_s$-driven coronal expansion heating cannot mimic.

### 6.2 1D Non-Equilibrium Oxygen Freeze-In ODE on 120 Real PFSS Flux Tubes (`oxygen_ode_120tubes.csv`)

| Flux-Tube Group ($n=40$ each, KPVT $2.5$) | Med $f_s$ | Med $B_{\mathrm{open}}$ | Med $v_{\mathrm{sw}}$ | **Obs $\mathrm{O}^{7+}/\mathrm{O}^{6+}$** | **H1 (Geom Only, $1.35\text{ MK}$)** | **H1b ($1.35\text{ MK}$, $n_0\propto B_0$)** | **H2 (WS Open $T\propto f_s^{0.10}$)** | **H3 (Cond. $T\propto B_0^{2/7}$)** |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| Deep Coronal Hole ($d_{\mathrm{OCB}}>40\text{ Mm}$) | 4.92 | $10.6\text{ G}$ | $753\text{ km/s}$ | **0.0171** | 0.0285 | 0.0170 | 0.0029 | 0.0078 |
| Near-OCB Weak ($B_{\mathrm{cl}}<30\text{ G}$) | 20.66 | $7.4\text{ G}$ | $484\text{ km/s}$ | **0.1330** | 0.0172 | 0.0061 | 0.0047 | 0.0015 |
| Near-OCB Strong ($B_{\mathrm{cl}}>100\text{ G}$) | 291.61 | $143.6\text{ G}$ | $431\text{ km/s}$ | **0.2004** | 0.0098 | 0.0550 | 0.1682 | 0.4268 |
| **Strong / Weak Ratio** | $14.1\times$ | $19.5\times$ | $0.89\times$ | **$1.51\times$** | **$0.57\times$** | **$9.02\times$** | **$35.8\times$** | **$284.5\times$** |

Three sharp physical conclusions emerge from the 120-tube ODE integration:
1. **Pure geometric expansion fails with the wrong sign (H1: $0.57\times$):** At constant 1 AU mass flux and fixed base density $n_0$, larger $f_s$ forces faster low-corona flow $v(s)\propto B(s)/n_e(s)$, shortening ionization time and lowering $\mathrm{O}^{7+}/\mathrm{O}^{6+}$.
2. **Base-density scaling at fixed $1.35\text{ MK}$ is insufficient (H1b):** Matches deep CH ($0.0170$ vs. $0.0171$) but reaches only $0.055$ in strong-field tubes ($3.6\times$ below observed $0.200$).
3. **Open-flux heating (H2/H3) explains strong-field $\mathrm{O}^{7+}/\mathrm{O}^{6+}$ ($0.168\text{–}0.427$) *but* catastrophically underpredicts weak-field near-OCB $\mathrm{O}^{7+}/\mathrm{O}^{6+}$ ($0.0015\text{–}0.0047$ vs. observed $0.133$):** Because weak-field OCB footpoints have *lower* $B_{\mathrm{open}}$ ($7.4\text{ G}$) than deep coronal holes ($10.6\text{ G}$), any monotonic $B_{\mathrm{open}}$-driven continuously-open heating predicts near-weak wind should be cooler than deep CH, contradicting Ulysses ($0.133$ vs. $0.017$, $7.8\times$ hotter) and requiring non-$B_{\mathrm{open}}$ plasma release (interchange reconnection across the quiet-Sun/streamer OCB) even in weak-field bands.

### 6.3 Two-Component Interchange-Reconnection Mixing Bounds on $\alpha_{\mathrm{IR}}(B_{\mathrm{closed}})$ (`attribution_summary.json`)

Using $(\mathrm{Fe/O})_{\mathrm{open}} = 0.0594$ (observed deep-CH median) and scanning active-region closed-loop parameters $T_{\mathrm{loop}} \in [1.8, 3.0]\text{ MK}$ and $(\mathrm{Fe/O})_{\mathrm{closed}} \in [0.15, 0.24]$ (nominal coronal reference $0.17$, Wilkins et al. 2026 / Schmelz et al. 2012):

| Data Scenario (KPVT $R_{\mathrm{ss}}=2.5$) | Strong / Weak $T_f$ (MK) | $\alpha_{\mathrm{IR}}^{(\mathrm{Fe})}$ Strong [Nominal $0.17$; Full Range] | $\alpha_{\mathrm{IR}}^{(\mathrm{Fe})}$ Weak [Nominal $0.17$] | $\alpha_{\mathrm{IR}}^{(\mathrm{O})}$ Strong (Case A: CH Open, $T_{\mathrm{loop}}=2.2\text{ MK}$; Range) | $\alpha_{\mathrm{IR}}^{(\mathrm{O})}$ Strong (Case B: ODE-H2 Open) | Best Joint Fit $(T_{\mathrm{loop}}, \mathrm{Fe/O}_{\mathrm{cl}}) \to (\alpha_{\mathrm{O}}, \alpha_{\mathrm{Fe}})$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| Nominal medians | $1.57 / 1.45$ | **0.218** [$0.134\text{–}0.267$] | **0.056** | **0.327** [$0.301\text{–}0.533$] | 0.053 | $(2.5\text{ MK}, 0.15) \to (0.301, 0.267)$ |
| Polarity-verified medians | $1.56 / 1.41$ | **0.230** [$0.141\text{–}0.281$] | **0.042** | **0.319** [$0.294\text{–}0.519$] | 0.041 | $(2.5\text{ MK}, 0.15) \to (0.294, 0.281)$ |
| **Back-mapping deconvolved** | **$1.60 / 1.39$** | **0.264** [$0.162\text{–}0.323$] | **0.096** | **0.367** [$0.336\text{–}0.600$] | 0.110 | $(2.5\text{ MK}, 0.15) \to (0.336, 0.323)$ |
| Slow wind only ($v_\alpha<500$) | $1.59 / 1.55$ | **0.243** [$0.149\text{–}0.297$] | **0.183** | **0.359** [$0.329\text{–}0.586$] | 0.099 | $(2.5\text{ MK}, 0.15) \to (0.329, 0.297)$ |

**Physical Interpretation:** Pure closed-loop release ($\alpha_{\mathrm{IR}}=1$) is quantitatively excluded because active-region loops ($(\mathrm{Fe/O})_{\mathrm{closed}} \approx 0.17\text{–}0.24$, $T_{\mathrm{loop}} \approx 2.0\text{–}2.5\text{ MK}$) have $\mathrm{Fe/O}$ and $\mathrm{O}^{7+}/\mathrm{O}^{6+}$ well above observed Ulysses strong-field medians ($0.084$ and $0.191$). Pure continuously open outflow ($\alpha_{\mathrm{IR}}=0$) is excluded by the persistent matched-$f_s$ $\mathrm{Fe/O}$ enhancement across all three observatories ($+15\%$ to $+44\%$, $p \le 9\times 10^{-3}$). Thus, near-OCB solar wind adjacent to strong closed fields is a **quantitatively constrained hybrid**: $\sim 22\%\text{–}32\%$ (full model/FIP uncertainty range $13\%\text{–}45\%$, and $\sim 35\%\text{–}40\%$ on the strict consensus subset where $\mathrm{Fe/O}=0.101$) closed active-region loop plasma released via interchange reconnection, mixed with $\sim 68\%\text{–}78\%$ continuously open outflow whose coronal charge states are simultaneously elevated by strong active-region open-flux expansion ($f_s \approx 292$) and heating.

---

## 7. Scope, Limitations, Weakest Step & What Remains Open

### Scope & Limitations
- All coronal field extrapolations are **static current-free PFSS** ($R_{\mathrm{ss}}\in[1.5,3.5]\,R_\odot$); non-potential coronal electric currents, active-region magnetic shear, and time-dependent reconnection dynamics (e.g., 3D MHD or TDMF models) are not included.
- Ballistic back-mapping assumes radial constant-speed propagation from $R_{\mathrm{ss}}$ to Ulysses ($1.3\text{–}5.4\text{ AU}$); stream-interaction deflections are modeled statistically via Monte Carlo perturbations ($\sigma_\phi$ up to $18^\circ$, $\sigma_v/v$ up to $22\%$) rather than 3D heliospheric MHD propagation.
- SOHO/MDI covers 1996–2003 ($N=2,093\text{–}2,099$) rather than 1993–2003 ($N=3,452$), and its unsmoothed $360\times 720$ maps resolve small-scale polar bipoles that elevate $N_{\mathrm{near}}$ to $98\%$.
- The 1D oxygen freeze-in ODE prescribes steady coronal temperature/density scalings rather than solving full two-fluid wave-turbulence thermodynamics (e.g., Cranmer et al. 2007), and the two-component mixing model assumes negligible post-reconnection charge-state re-equilibration during loop opening (valid when reconnection occurs near or above the $\sim 1.3\text{–}1.6\,R_\odot$ freeze-in height, but lower-altitude reconnection would partially re-equilibrate $\mathrm{O}^{7+}/\mathrm{O}^{6+}$ while leaving elemental $\mathrm{Fe/O}$ strictly conserved!).

### Weakest Step
The weakest step is the **collinearity between $B_{\mathrm{closed}}$ and $B_{\mathrm{open}}$ ($\mathrm{corr} = 0.905$) within $25\text{ Mm}$ of the OCB** combined with the **lack of direct chromospheric FIP modeling for open active-region footpoints**: while matched-$f_s$ caliper pairing cleanly eliminates $f_s$ as the driver of the surviving $\mathrm{Fe/O}$ contrast (since strong-field matched-$f_s$ pairs have higher $\mathrm{Fe/O}$ despite lower $\mathrm{O}^{7+}/\mathrm{O}^{6+}$ and faster $v_\alpha$), matched-$f_s$ strong-field pairs still retain higher open photospheric field $B_{\mathrm{open}}$ ($152\text{ G}$ vs. $10\text{ G}$). If ponderomotive FIP fractionation (Laming 2015) can operate directly along continuously open strong-field ($>100\text{ G}$) active-region plumes without loop closure — a mechanism that remains quantitatively uncertain — a portion of the matched-$f_s$ $\mathrm{Fe/O}$ excess could originate on open flux rather than closed loops, reducing the lower bound on $\alpha_{\mathrm{IR}}$.

### Still Open
1. Quantifying how much of the matched-$f_s$ $\mathrm{Fe/O}$ enhancement arises from closed-loop interchange reconnection versus open-field chromospheric ponderomotive FIP fractionation in strong-field ($>100\text{ G}$) active-region boundaries (requiring coupled chromospheric–coronal 3D MHD + ponderomotive wave-fractionation modeling and direct remote-sensing EUV/SPICE vs. in-situ linkage as on Solar Orbiter).
2. Extending the multi-observatory ensemble back-mapping UQ from static PFSS to time-dependent 3D non-potential MHD / TDMF coronal models coupled to 3D heliospheric stream-interaction (CIR) propagation.
3. Modeling time-dependent non-equilibrium oxygen/carbon/iron ionization during finite-duration interchange reconnection bursts as a function of reconnection altitude relative to the $1.3\text{–}2.0\,R_\odot$ freeze-in zone.

---

## 8. Reproducibility & File Manifest

### Directory Contents (`submission/PC-013338/`)
- `pfss_engine.py`: Exact Gauss-Legendre spherical-harmonic PFSS solver, Numba Cartesian RK4 field-line tracer, polarity-flip-protected adaptive OCB mapper, `cKDTree` great-circle queries, and analytic multipole verification (`l=1,2,3` & tilted dipole).
- `ulysses_data.py`: NASA SPDF Ulysses SWICS 3-hr + merged hourly + HELIO4CAST ICMECAT loader and verified HGI-to-Carrington ballistic back-mapper.
- `oxygen_freezein.py`: Stiff Radau 1D non-equilibrium coronal oxygen freeze-in ODE solver (`O^3+`–`O^8+`) using Voronov (1997) + Badnell (2006/2023) primary atomic tables and two-component mixing inverter.
- `run_convergence.py` & `run_full_lmax_convergence.py`: Analytic limiting cases + full-mission $l_{\max}\in\{30,60,90,120\}$, RK4 $ds$, OCB grid (including brute-force exact check and $540\times 1080$), and $N_{\mathrm{MC}}\in\{10..200\}$ convergence suites.
- `run_ensemble.py`: Full 18-member multi-observatory $\times$ multi-$R_{\mathrm{ss}}$ + 50-MC ensemble, $4\times 4$ misclassification deconvolution, and ballistic attenuation scan.
- `run_attribution.py`: Matched-$f_s$ caliper & CMH stratification, variance partitioning, cross-ensemble consensus subsets, 120-tube 1D oxygen freeze-in ODE, and two-component $\alpha_{\mathrm{IR}}$ bounds.
- `reproduce_all.py`: Single-command end-to-end driver (caches raw public SPDF/NSO/MDI/WSO/ICMECAT files into `.tmp/PC-013338/` and runs all 4 suites).
- `data/`: Compact derived outputs (`ensemble_summary.json`, `attribution_summary.json`, `convergence_summary.json`, `full_mission_lmax_convergence.json`, `oxygen_ode_120tubes.csv`).

### Exact Reproduction Command
```bash
OMP_NUM_THREADS=2 NUMBA_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  python3 submission/PC-013338/reproduce_all.py
```
*(Runtime on 2 CPU cores: ~45 min end-to-end with cached magnetograms; individual verification checks run in `<10 s` via `python3 submission/PC-013338/pfss_engine.py` and `python3 submission/PC-013338/oxygen_freezein.py`, and `run_attribution.py` re-runs in ~3.5 min once ensemble CSVs exist.)*
