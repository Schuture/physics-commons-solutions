# PC-000097: Kinematically Coherent Satellite Planes Around the Milky Way and Andromeda — Dec 2026 Gaia DR4 M31 Reassessment, Direct FIRE-2 Cosmological Potential-vs-Error Decomposition, and LMC-Conditioned Milky Way VPOS Audit

## 1. Executive Summary & Exact Scope

The origin, persistence, and $\Lambda$CDM compatibility of kinematically coherent satellite galaxy planes around the Milky Way (the Vast Polar Structure, VPOS) and Andromeda (the Great Plane of Andromeda, GPoA; Ibata et al. 2013, arXiv:1301.0446; Pawlowski 2018, arXiv:1802.02579) remain active questions even after large-volume TNG50 plane-incidence censuses (Gámez-Marín et al. 2025, arXiv:2509.13622; 2026, arXiv:2605.05972; Zhao et al. 2026, arXiv:2510.02518; Sawala 2025, arXiv:2510.01318). Rather than repeating cosmological plane-frequency statistics on a small halo sample, this study resolves **three sharp, open, directly testable observational and dynamical sub-questions** using the latest Dec 2026 Gaia DR4 M31/M33 astrometry (Sawala, Häkkinen & Kivekäs 2026, arXiv:2612.07969; Wu, Huang & Zhang 2026, arXiv:2612.10982), the Local Volume Database (LVDB v1.1.3; Pace 2024/2025), and all 14 public FIRE-2 hydrodynamical MW/M31 hosts plus 7 matched dark-matter-only (DMO) twins (Samuel et al. 2021, arXiv:2010.08571; Wetzel et al. 2023):

1. **Part 1 — Dec 2026 Gaia DR4 M31 Systemic Proper-Motion Audit & Independent Satellite-Kinematics Resolution of the DR4 Tension:**
   - Two December 2026 analyses of Gaia DR4 M31 astrometry disagree by $\Delta\mu_\delta \approx -43\;\mu\mathrm{as\,yr}^{-1}$ ($\sim 160\;\mathrm{km\,s^{-1}}$): **Wu, Huang & Zhang (arXiv:2612.10982; `GaiaDR4_WHZ26`)** apply quasar zero-point and Milky Way foreground cleaning to obtain $(\mu_{\alpha^*},\mu_\delta) = (+36.57\pm 2.15, -24.93\pm 2.29)\;\mu\mathrm{as\,yr}^{-1}$ ($V_{\rm tan,GC} = 18.1\;[10.6, 26.1]\;\mathrm{km\,s^{-1}}$ at $d_{\rm M31}=776.2\;\mathrm{kpc}$), whereas **Sawala, Häkkinen & Kivekäs (arXiv:2612.07969; `GaiaDR4_fid_Sawala26`)** adopt the Gaia Collaboration DR4 fiducial value $(+19^{+2,+1}_{-7,-2}, -68^{+2,+5}_{-17,-4})\;\mu\mathrm{as\,yr}^{-1}$ ($V_{\rm tan,GC} = 195.4\;[170.2, 251.3]\;\mathrm{km\,s^{-1}}$).
   - **Independent dynamical test using 8 zero-point-independent HST/VLBA M31 dwarfs (LVDB v1.1.3) + M33 (both Gaia DR4 Wu+26 and independent VLBA Brunthaler et al. 2005, astro-ph/0503058):**
     - Under **`GaiaDR4_WHZ26`**, M31's 8 independent HST/VLBA dwarfs form a cleanly virialized, bound satellite system: median speed $v_{8,\rm med} = 201.6\;\mathrm{km\,s^{-1}}$, 3D RMS speed $223.7\;[204.4, 246.3]\;\mathrm{km\,s^{-1}}$, 3D bulk-velocity offset $|\langle\mathbf{v}_{\rm sat}-\mathbf{v}_{\rm M31}\rangle| = 95.4\;[72.1, 119.5]\;\mathrm{km\,s^{-1}}$, mean bound count $7.57/8$ at $M_{200}=1.5\times 10^{12}\,M_\odot$ ($7.82/8$ at $2.0\times 10^{12}\,M_\odot$, requiring $M_{200} = 1.45\times 10^{12}\,M_\odot$ to bind $7.5/8$), and M33 is bound at $P_{\rm bnd} = 1.000$ (Gaia DR4) and $0.993$ (independent VLBA).
     - Simultaneously, **`GaiaDR4_WHZ26` more than doubles the 6D GPoA orbital-pole alignment** relative to Gaia DR3 (`Salomon+21`): the joint probability that all three PM-measured GPoA dwarfs (And III, NGC 147, NGC 185) co-orbit within $36.87^\circ$ rises from **$13.2\% \to 30.0\%$** ($36.1\% \to 58.5\%$ within $45^\circ$), tightening NGC 147 to $\theta = 11.7^\circ\;[4.0^\circ, 24.8^\circ]$ ($95.8\%$ co-orbiting) and NGC 185 to $17.3^\circ\;[5.6^\circ, 33.4^\circ]$ ($88.6\%$), while And III remains modestly tilted at $41.2^\circ\;[31.1^\circ, 56.3^\circ]$ ($35.1\%$). Off-plane LGS 3 ($r=292\;\mathrm{kpc}$) also aligns closely with the GPoA pole ($\theta = 20.2^\circ$, $93.4\%$). Against identically mock-observed 15-of-27 planes in 14 FIRE-2 hydro halos (`mean P(all 3 < 37 deg) = 2.0%`, median $\Delta_{\rm sph,3} = 57.3^\circ$), M31's 3-member GPoA alignment ($\Delta_{\rm sph,3} = 24.0^\circ$, $P=30.0\%$) remains a genuine $\sim 15\times$ kinematic excess.
     - By contrast, **`GaiaDR4_fid_Sawala26` is dynamically ruled out by M31's own independent HST/VLBA satellite population**: its $-43\;\mu\mathrm{as\,yr}^{-1}$ southward offset injects a spurious $\sim 160\;\mathrm{km\,s^{-1}}$ northward bulk drift that (i) **artificially halves** the apparent 3-member GPoA pole dispersion ($24.0^\circ \to 13.1^\circ$, boosting $P(\text{all 3} < 37^\circ)$ to $61.2\%$), while simultaneously (ii) inflating $v_{8,\rm med}$ to **$291.7\;\mathrm{km\,s^{-1}}$**, driving the 3D bulk-velocity offset to **$241.0\;[203.3, 300.5]\;\mathrm{km\,s^{-1}}$** (exceeding the 99th percentile $148.0\;\mathrm{km\,s^{-1}}$ of all 840 scaled FIRE-2 mock realizations: empirical $p < 0.0012$), collapsing the bound dwarf fraction to **$4.57/8$** at $1.5\times 10^{12}\,M_\odot$ ($p = 0.0012$; requiring an unphysical $M_{200} \ge 3.05\times 10^{12}\,M_\odot$ for $7/8$ and $3.75\times 10^{12}\,M_\odot$ for $7.5/8$), and unbinding M33 even with independent VLBA maser astrometry ($v=357.5\;\mathrm{km\,s^{-1}}$, $P_{\rm bnd,1.5}=0.120$; $0.000$ with DR4 M33).

2. **Part 2 — Direct Multi-Snapshot Cosmological Test of Kumar et al. (2025, arXiv:2506.01459 Sec. 4) Across 14 FIRE-2 Hydro + 7 Matched DMO Halos:**
   - Kumar et al. (2025, arXiv:2506.01459) showed on idealized static-potential toy planes that observational errors ($\epsilon_\mu \ge 0.04\;\mathrm{mas\,yr}^{-1}$, $\epsilon_d = 5\%$) artificially thicken backward-integrated planes, but explicitly noted in Sec. 4 that time-evolving halo mass growth, halo triaxiality, LMC-mass perturbers, and dynamical friction were omitted.
   - Extracting full multi-snapshot trajectories ($t_{\rm lb}=0\text{–}4.60\;\mathrm{Gyr}$, 21 snapshots; converged against 41 snapshots at $\Delta t \approx 0.11\;\mathrm{Gyr}$ on `m12i/m12f/m12b`) across all 14 FIRE-2 hydro hosts directly **inverts** the dominant error source on real cosmological halos:
     - Across all 14 hosts, static spherical $z=0$ NFW backward integration (`M1`, zero observational error) diverges from true cosmological trajectories (`M0`) by a median **$18.0,\;72.6,\;113.3\;\mathrm{kpc}$** (and **$3.1^\circ,\;5.4^\circ,\;8.0^\circ$** in orbital pole) at $t_{\rm lb}=1,2,3\;\mathrm{Gyr}$, systematically **inflating** satellite-system RMS thickness $r_\perp$ by **$+10.1\%,\;+15.9\%,\;+14.3\%$** ($+33.3\%$ at $3\;\mathrm{Gyr}$ in the 5 LMC-analog hosts, where orbital-pole drift doubles to $10.8^\circ$ at $2\;\mathrm{Gyr}$). Adding exact LVDB v1.1.3 Gaia DR3+HST classical-11 errors (`M3`) changes $r_\perp$ by only **$+0.4\%$** at $2\;\mathrm{Gyr}$.
     - Across all **10 independent cosmological thin-plane episodes** ($c/a_0 \le 0.32$, median $c/a_0 = 0.269$, $\Delta_{\rm sph,7} = 34.5^\circ$), our **6-rung error ladder** directly bridges real LVDB DR3+HST statistical errors (`med 3.1 km/s, 2.5% dist`), the Gaia DR3 `0.017 mas/yr` systematic floor (Lindegren+21 / Battaglia+22), and Kumar+25's smallest non-zero benchmark (`BI-02`: `0.040 mas/yr + 5% dist`): at $2\;\mathrm{Gyr}$ lookback, **static-potential model error (`|M1 - M0| = 0.067` in $c/a$, `12.9 kpc` in $r_\perp$) dominates observational error (`|M3 - M1|`) by $22\times$ ($26\times$ in $r_\perp$) for LVDB DR3+HST statistical errors (`0.003`, `0.5 kpc`), by $10\times$ ($5\times$ in $r_\perp$) even with the `0.017 mas/yr` Gaia DR3 systematic floor (`0.007`, `2.6 kpc`), and STILL exceeds Kumar+25's `0.040 mas/yr + 5%` benchmark (`0.034`, `9.5 kpc`) by $2.0\times$ ($1.4\times$ in $r_\perp$)!**
     - **Smoking-gun case (`m12c`, $t_0=0$, LMC-analog host):** a genuinely long-lived cosmological plane ($c/a_0=0.271$, true fixed-member lifetime $\tau_{0.35} = 2.10\;\mathrm{Gyr}$, matching Sawala 2025's persistent fixed-progenitor regime) is **artificially destroyed $4.5\times$ faster ($\tau_{0.35} = 0.47\;\mathrm{Gyr}$)** by static-potential error alone (`M1`, zero observational error!), with zero additional shortening from Gaia DR3+HST statistical or `0.017 mas/yr` systematic errors.
     - **Hydro vs. matched DMO (`7 res7100` pairs) & baryonic selection (`14 hydro hosts`):** Across all 14 hydro hosts, ranking top-11 satellites by baryonic `star.mass` produces flatter $z=0$ spatial planes than `M_peak` in **10/14 hosts** (median $c/a = 0.401$ vs $0.449$). In the 7 matched isolated `res7100` Hydro–DMO pairs, **6/7 hosts** follow the monotonic orbital-pole ordering `Hydro(star.mass) < Hydro(M_peak) < DMO(M_peak)` (median $\Delta_{\rm sph,7} = 27.9^\circ < 39.9^\circ < 42.1^\circ$), while static-NFW orbital divergence at $2\;\mathrm{Gyr}$ is $\sim 2\times$ larger in hydro hosts than in their DMO twins (5/7 pairs) due to baryonic contraction and central disk torques.

3. **Part 3 — LVDB v1.1.3 6D Milky Way VPOS Audit Conditioned on the LMC Group + Live MW+LMC Backward Lifetimes:**
   - Auditing all **55 confirmed 6D MW dwarfs** within $350\;\mathrm{kpc}$ reveals a sharp **luminosity–LMC dichotomy**:
     - Removing the dynamically confirmed 10-galaxy LMC-core (or 14-galaxy LMC-extended) group from the **faint MW population ($M_V > -8$)** reduces `Faint_41` ($\Delta_{\rm sph,26} = 44.3^\circ, p=6.7\times 10^{-4}$; $15/41$ co-rotating, $p=5.0\times 10^{-6}$) to **statistically insignificant orbital-pole clustering**: `Faint_NonLMC_core_33` gives $\Delta_{\rm sph,21} = 55.0^\circ$ ($p = 0.275$), in-plane $10/33$ ($p = 0.107$), and `Faint_NonLMC_ext_29` gives $\Delta_{\rm sph,19} = 53.1^\circ$ ($p = 0.137$), co-rotating $6/29$ ($p = 0.064$), in-plane $8/29$ ($p = 0.210$), with the tightest pole axis drifting $49^\circ\text{–}72^\circ$ off the classical VPOS pole! (Residual spatial flattening $c/a = 0.419, p=0.006$ reflects southern DES/DELVE survey-footprint anisotropy rather than 6D orbital coherence.)
     - Conversely, removing LMC+SMC from the **classical 11** (`Classical_9_noLMCSMC`) **preserves** a significant non-LMC dynamical core ($c/a = 0.156, p = 0.0113$; $\Delta_{\rm sph,6} = 28.1^\circ, p = 0.0107$; $4/9$ co-rotating, $p = 8.3\times 10^{-3}$).
   - **Direct Milky Way confirmation of Part 2's potential-vs-error hierarchy:** Integrating the Classical-11 VPOS backward to $-4.0\;\mathrm{Gyr}$, a static spherical MW potential (`Sawala+23`-like) drives $c/a$ above $0.35$ in $\tau_{0.35} = 0.6\;\mathrm{Gyr}$ ($c/a = 0.364$ at $-1\;\mathrm{Gyr}$), whereas turning on a **coupled live MW+LMC+dynamical-friction potential** (`live_MW_LMC15`, `live_MW_LMC20`, `live_oblate_q08_LMC15`) keeps $c/a \le 0.35$ across the entire $4.0\;\mathrm{Gyr}$ lookback ($\tau_{0.35} \ge 4.0\;\mathrm{Gyr}$; $c/a = 0.295, 0.268, 0.188, 0.186$ at $1\text{–}4\;\mathrm{Gyr}$, although $r_\perp$ still expands from $19.0 \to 33.9\text{–}38.0\;\mathrm{kpc}$ and $\Delta_{\rm sph,7}$ rises to $29.8^\circ$ at $-1\;\mathrm{Gyr}$). Adding 200-draw Gaia DR3+HST observational errors shifts median $c/a$ by only $0.001\text{–}0.020$, leaving $\tau_{0.35} \ge 4.0\;\mathrm{Gyr}$ completely unchanged.

**Scope statement:** This analysis resolves these three specific observational, cosmological-modeling, and LMC-conditioning sub-questions on the MW and M31 satellite planes; it does *not* claim to resolve the broader $\Lambda$CDM incidence rate of MW/M31-like planes across large cosmological volumes (already quantified across $\sim 190$ TNG50 hosts by Gámez-Marín+25/26 and Zhao+26, where $N=14$ FIRE-2 hosts lack the statistical volume for $<1\%$ tail-rate estimates).

---

## 2. Data Provenance, Coordinate Conventions & Physical Verification

All bundled compact datasets in `submission/PC-000097/data/` (total `< 1.4 MB`) allow 100% offline, deterministic reproduction from any working directory:

- **Observational catalogs:** LVDB v1.1.3 (`dwarf_mw_lvdb_v1.1.3.csv`: 55 confirmed 6D MW dwarfs within $350\;\mathrm{kpc}$; `dwarf_m31_lvdb_v1.1.3.csv`: 42 confirmed M31 dwarfs, including all 15 Ibata+13 GPoA members and all 8 M31 dwarfs with HST/VLBA proper motions: And III [Casetti-Dinescu+24], And V & VI [Casetti-Dinescu+25], And VII [Warfield+23], IC 10 [Brunthaler+07 VLBA], LGS 3 [Bennet+25], NGC 147 & NGC 185 [Sohn+20]). M33 is evaluated independently with both Gaia DR4 (`Wu, Huang & Zhang 2026`, arXiv:2612.10982) and VLBA water-maser astrometry (`Brunthaler et al. 2005`, astro-ph/0503058: $\mu_{\alpha^*} = +23.2\pm 6.8$, $\mu_\delta = +7.5\pm 8.8\;\mu\mathrm{as\,yr}^{-1}$).
- **Galactocentric 6D transform (`plane_metrics.py`):** Exact ICRS $\to$ Galactic rotation matrix with $R_\odot = 8.122\;\mathrm{kpc}$, $z_\odot = 0.0208\;\mathrm{kpc}$, and $\mathbf{v}_\odot = (12.9, 245.6, 7.78)\;\mathrm{km\,s^{-1}}$ (Gravity Collaboration / Astropy v4.0 standard). Reproduces `GaiaDR4_WHZ26` M31 $(v_{\rm rad}, v_{\rm tan}) = (-114.7, 18.1)\;\mathrm{km\,s^{-1}}$ (vs $19.4\pm 7.8\;\mathrm{km\,s^{-1}}$ in 2612.10982) and `GaiaDR4_fid_Sawala26` $(-115.8, 195.4)\;\mathrm{km\,s^{-1}}$ (matching Table 1 Disc-frame median $-114, 195\;\mathrm{km\,s^{-1}}$ in 2612.07969 to $1\;\mathrm{km\,s^{-1}}$).
- **FIRE-2 multi-snapshot extraction (`extract_fire2_data.py`):** Stream-extracted from the public Flatiron Institute FIRE-2 Core & DM-only Rockstar HDF5 catalogs across all 14 hydro hosts (8 isolated `m12b/c/f/i/m/r/w/z` + 6 paired Local-Group ELVIS `Romeo/Juliet/Romulus/Remus/Thelma/Louise`) over 21 snapshots (`snap 600` to `400`, $t_{\rm lb}=0\text{–}4.60\;\mathrm{Gyr}$, $\Delta t \approx 0.23\;\mathrm{Gyr}$), plus 41 fine-cadence snapshots ($\Delta t \approx 0.11\;\mathrm{Gyr}$) on `m12i/m12f/m12b`, and all 7 matched isolated `res7100` DM-only twins (`m12b/c/f/i/m/r/w_dmo`; Flatiron only hosts `halo_600.hdf5` for `dm_only/m12z_res4200`, so `m12z_dmo` is cleanly excluded).
  - **Direct unit & Hubble-flow verification:** FIRE-2 Rockstar `position` is stored in comoving kpc ($h$-free; `box.length = 85470.09` constant across $z$), `radius` in physical kpc, and `velocity` in peculiar physical $\mathrm{km\,s^{-1}}$. Physical host-centric coordinates are $\mathbf{r}_{\rm phys} = a(z)(\mathbf{x}_{\rm com,sat} - \mathbf{x}_{\rm com,host})$ and $\mathbf{v}_{\rm phys} = (\mathbf{v}_{\rm pec,sat} - \mathbf{v}_{\rm pec,host}) + H(z)\mathbf{r}_{\rm phys}$. Verified directly by midpoint kinematic residuals $|\Delta \mathbf{r}_{\rm phys} - \frac{1}{2}(\mathbf{v}_k+\mathbf{v}_{k+1})\Delta t|$ across all 14 hydro hosts: including $H(z)\mathbf{r}_{\rm phys}$ reduces the median residual by **$2.1\text{–}8.4\times$** from $2.74\text{–}4.59\;\mathrm{kpc}$ (`v_pec`) to **$0.41\text{–}1.58\;\mathrm{kpc}$** (`v_phys`, and **$0.47\text{–}0.76\;\mathrm{kpc}$** at 41-snap cadence). Subtree-constrained Consistent-Trees + NFW-midpoint 6D tracking achieves **$90.9\%\text{–}100.0\%$** top-11 completeness across all 14 hydro hosts (median 1-step residual $1.1\text{–}3.1\;\mathrm{kpc}$).
- **Orbit integrator self-test (`plane_metrics.py`):** 4th-order Runge-Kutta (`dt = 2 Myr` fiducial) in spherical NFW conserves specific energy over $5\;\mathrm{Gyr}$ to $|\Delta E/E| = 3.3\times 10^{-12}$ (`4 Myr`), $1.9\times 10^{-13}$ (`2 Myr`), and $4.2\times 10^{-15}$ (`0.5 Myr`), confirming exact $O(\Delta t^4)$ convergence.

---

## 3. Part 1: Dec 2026 Gaia DR4 M31 Systemic Proper-Motion Audit & Independent Satellite Test

### 3.1 GPoA Spatial Geometry & Four M31 Proper-Motion Frames

Fitting all 15 Ibata et al. (2013) GPoA dwarfs in LVDB v1.1.3 at $d_{\rm M31} = 776.2\;\mathrm{kpc}$ yields an origin-centered RMS thickness $r_\perp = 13.45\;\mathrm{kpc}$, axis ratio $c/a = 0.1304$ ($r_\perp = 13.42\;\mathrm{kpc}, c/a = 0.1303$ centroid-centered), an edge-on viewing angle of $87.3^\circ$ to the line of sight, and a co-rotating normal vector at Galactic $(l,b) = (205.7^\circ, +7.9^\circ)$. We propagate full 6D measurement uncertainties (M31 PM, distance, $v_{\rm los}$ + satellite PM, distance, $v_{\rm los}$, with asymmetric split-Gaussian sampling for `GaiaDR4_fid_Sawala26`) over $N_{\rm MC} = 20{,}000$ realizations across four M31 systemic PM frames (**Table 1A**).

**Table 1A: Collective 6D GPoA Alignment & Independent 8-Dwarf Halo Energetics Across M31 PM Frames ($d_{\rm M31} = 776.2\pm 22\;\mathrm{kpc}$, $N_{\rm MC} = 20{,}000$)**

| M31 PM Frame | $(\mu_{\alpha^*},\mu_\delta)$ [$\mu\mathrm{as\,yr}^{-1}$] | $V_{\rm tan,GC}$ [$\mathrm{km\,s^{-1}}$] | $\Delta_{\rm sph,3GPoA}$ [deg] | $P(\text{all 3}<37^\circ)$ | $P(\text{all 3}<45^\circ)$ | $v_{8,\rm med}$ [$\mathrm{km\,s^{-1}}$] | $v_{8,\rm rms}$ [$\mathrm{km\,s^{-1}}$] | $|\langle\mathbf{v}_{\rm sat}-\mathbf{v}_{\rm M31}\rangle|$ [$\mathrm{km\,s^{-1}}$] | $\langle N_{\rm bnd}\rangle$ ($1.5 / 2.0\times 10^{12}$) | $M_{200,\rm req}$ ($7 / 7.5$ of 8) [$10^{12}\,M_\odot$] |
|---|---|---|---|---|---|---|---|---|---|---|
| `HST_vdM12` (1205.6864) | $(+34.3\pm 8.4,\,-20.2\pm 7.8)$ | $37.2\,[18.5,60.6]$ | $24.4\,[17.2,34.6]$ | $0.2670$ | $0.5292$ | $194.2$ | $220.5\,[196.8,246.2]$ | $82.9\,[49.1,118.6]$ | $7.52 / 7.78$ | $1.15 / 1.50$ |
| `GaiaDR3_Salomon21` | $(+45.9\pm 8.1,\,-20.5\pm 6.6)$ | $39.8\,[20.0,65.4]$ | $29.2\,[21.5,39.4]$ | $0.1317$ | $0.3612$ | $210.6$ | $233.7\,[210.2,259.2]$ | $112.8\,[77.7,149.2]$ | $7.42 / 7.80$ | $1.30 / 1.60$ |
| **`GaiaDR4_WHZ26` (2612.10982)** | **$(+36.57\pm 2.15,\,-24.93\pm 2.29)$** | **$18.1\,[10.6,26.1]$** | **$24.0\,[17.8,33.1]$** | **$0.2999$** | **$0.5849$** | **$201.6$** | **$223.7\,[204.4,246.3]$** | **$95.4\,[72.1,119.5]$** | **$7.57 / 7.82$** | **$1.20 / 1.45$** |
| **`GaiaDR4_fid_Sawala26` (2612.07969)** | **$(+19^{+2,+1}_{-7,-2},\,-68^{+2,+5}_{-17,-4})$** | **$195.4\,[170.2,251.3]$** | **$13.1\,[9.2,20.5]$** | **$0.6117$** | **$0.7795$** | **$291.7$** | **$316.0\,[284.8,364.3]$** | **$241.0\,[203.3,300.5]$** | **$4.57 / 5.55$** | **$3.05 / 3.75$** |

### 3.2 Individual Satellite 6D Kinematics: `GaiaDR4_WHZ26` vs. `GaiaDR4_fid_Sawala26`

Because every one of the 8 LVDB M31 dwarfs relies exclusively on extragalactic-anchored HST or VLBA proper motions (zero dependence on Gaia DR4 astrometry or quasar zero-points), **Table 1B** provides a completely independent dynamical test of the two Dec 2026 Gaia DR4 M31 frames, corroborated further by M33's independent VLBA water-maser PM (`Brunthaler+05`).

**Table 1B: Individual 3D Speeds, GPoA Pole Angles ($\theta_{\rm GPoA}$), and Binding Probabilities ($M_{200}=1.5\times 10^{12}\,M_\odot, c=10$)**

| Galaxy (GPoA?) | $r_{\rm M31}$ [kpc] | `WHZ26` $v_{\rm M31}$ [$\mathrm{km\,s^{-1}}$] | `WHZ26` $\theta_{\rm GPoA}$ [deg] | `WHZ26` $P(<37^\circ)$ | `WHZ26` $P_{\rm bnd,1.5}$ | `DR4_fid` $v_{\rm M31}$ [$\mathrm{km\,s^{-1}}$] | `DR4_fid` $\theta_{\rm GPoA}$ [deg] | `DR4_fid` $P(<37^\circ)$ | `DR4_fid` $P_{\rm bnd,1.5}$ |
|---|---|---|---|---|---|---|---|---|---|
| **Andromeda III** [GPoA] | $85.1$ | $328.6\,[285.5,371.5]$ | $41.2\,[31.1,56.3]$ | $0.351$ | $0.910$ | $465.8\,[410.9,531.4]$ | $27.9\,[20.1,43.7]$ | $0.745$ | **$0.104$** |
| **NGC 147** [GPoA] | $106.4$ | $228.1\,[187.1,272.4]$ | **$11.7\,[4.0,24.8]$** | **$0.958$** | $0.998$ | $384.8\,[327.5,452.9]$ | $25.8\,[13.8,41.2]$ | $0.776$ | **$0.403$** |
| **NGC 185** [GPoA] | $154.9$ | $147.9\,[122.9,180.7]$ | **$17.3\,[5.6,33.4]$** | **$0.886$** | $1.000$ | $277.6\,[227.1,339.4]$ | $14.6\,[5.6,24.4]$ | $0.985$ | $0.821$ |
| Andromeda V | $108.9$ | $240.9\,[181.2,304.9]$ | $130.3\,[111.8,138.2]$ | $0.000$ | $0.972$ | $125.1\,[89.6,179.7]$ | $125.8\,[109.2,135.2]$ | $0.001$ | $1.000$ |
| Andromeda VI | $281.4$ | $132.0\,[93.3,175.2]$ | $60.2\,[50.4,69.6]$ | $0.000$ | $0.999$ | $188.9\,[146.1,247.1]$ | $68.6\,[57.4,78.7]$ | $0.000$ | $0.933$ |
| Andromeda VII | $229.9$ | $216.9\,[111.3,343.4]$ | $67.1\,[42.9,83.8]$ | $0.053$ | $0.745$ | $306.7\,[183.4,440.7]$ | $81.0\,[68.0,91.1]$ | $0.009$ | **$0.472$** |
| IC 10 (VLBA) | $246.6$ | $142.9\,[113.8,172.5]$ | $106.4\,[100.4,115.3]$ | $0.000$ | $1.000$ | $235.9\,[193.1,293.9]$ | $104.3\,[49.3,150.6]$ | $0.115$ | $0.833$ |
| **LGS 3** (off-plane) | $292.0$ | $228.5\,[199.1,257.9]$ | **$20.2\,[8.7,31.6]$** | **$0.934$** | $0.945$ | $376.2\,[333.5,436.4]$ | $13.3\,[6.0,21.2]$ | $0.997$ | **$0.006$** |
| M33 (Gaia DR4 Wu+26) | $217.3$ | $225.9\,[213.8,238.3]$ | $117.9\,[112.0,123.1]$ | $0.000$ | $1.000$ | $395.3\,[367.3,450.5]$ | $108.3\,[101.5,114.2]$ | $0.000$ | **$0.000$** |
| M33 (VLBA Brunthaler+05) | $217.3$ | $220.7\,[188.3,254.2]$ | $138.9\,[132.0,143.0]$ | $0.000$ | **$0.993$** | $357.5\,[310.8,416.9]$ | $118.7\,[109.7,126.4]$ | $0.000$ | **$0.120$** |

**Key physical mechanism:** Because M31's GPoA runs nearly North–South on the sky, the $-43\;\mu\mathrm{as\,yr}^{-1}$ southward offset of `GaiaDR4_fid_Sawala26` relative to `GaiaDR4_WHZ26` adds a uniform $\sim +160\;\mathrm{km\,s^{-1}}$ northward velocity vector to every satellite in M31's rest frame. This simultaneously produces a **spurious boost in apparent GPoA pole alignment** (And III's $\theta$ drops from $41.2^\circ \to 27.9^\circ$; $\Delta_{\rm sph,3}$ drops from $24.0^\circ \to 13.1^\circ$) AND **catastrophically unbinds M31's halo**: And III ($P_{\rm bnd}=10.4\%$), LGS 3 ($0.6\%$), NGC 147 ($40.3\%$), And VII ($47.2\%$), and M33 under both Gaia DR4 ($0.0\%$) and independent VLBA ($12.0\%$) exceed M31's escape speed, with $P(\text{all 8 bound at }1.5\times 10^{12}) = 0.0006$ (vs $0.6223$ under `WHZ26`).

### 3.3 FIRE-2 14-Host Mock-Observed M31 Benchmark, Distance Sensitivity & MC Convergence

Selecting the top 27 luminous satellites ($30\le r\le 300\;\mathrm{kpc}$) in all 14 FIRE-2 hydro hosts, finding the thinnest 15-member origin-centered plane, and mock-observing 60 draws per host (840 realizations total) of 3 on-plane + 5 off-plane satellites with exact LVDB HST/VLBA PM errors + 2.5% distance scatter yields the following benchmark:

- **Spatial 15-of-27 thickness:** FIRE-2 median $r_{\perp,15} = 18.72\;\mathrm{kpc}$ (minimum $10.38\;\mathrm{kpc}$ in `Thelma`, $12.72\;\mathrm{kpc}$ in `Juliet`; paired ELVIS median $16.39\;\mathrm{kpc}$ vs isolated $19.64\;\mathrm{kpc}$), median $c/a_{15} = 0.1418$. M31's GPoA ($13.45\;\mathrm{kpc}$, $c/a = 0.1304$) is thin but bracketed within the FIRE-2 distribution.
- **3-member 6D orbital-pole alignment:** Across 840 mock draws, FIRE-2 planes exhibit median $\Delta_{\rm sph,3}^{\rm true} = 57.3^\circ$ ($\Delta_{\rm sph,3}^{\rm WHZ26} = 57.3^\circ$, $\Delta_{\rm sph,3}^{\rm DR3} = 58.7^\circ$) and mean $P(\text{all 3} < 37^\circ) = 0.0429$ true, **$0.0202$ under `WHZ26` errors**, and $0.0214$ under `DR3` errors (and only $0.0179$ when injecting the `DR4_fid` systematic bias vector as a fixed $(65, 160)\;\mathrm{km\,s^{-1}}$ offset in the mock sky-plane basis $(\hat{n}_{\rm plane}, \hat{u}_{\rm los}\times\hat{n}_{\rm plane})$). M31's observed $P(\text{all 3} < 37^\circ) = 0.300$ and $\Delta_{\rm sph,3} = 24.0^\circ$ under `GaiaDR4_WHZ26` remain $\sim 15\times$ more frequent than typical FIRE-2 15-of-27 planes, though individual paired/massive hosts reach $P_{\rm obs,WHZ26} = 0.083$ (`Juliet`, max across all 14 hosts) and $0.067$ (`m12f`).
- **Empirical $\Lambda$CDM rejection of `GaiaDR4_fid_Sawala26`:** Scaling all 14 FIRE-2 hosts self-similarly to $M_{200} = 1.5\times 10^{12}\,M_\odot$ (and $2.0\times 10^{12}\,M_\odot$) with exact LVDB HST/VLBA errors gives:
  - At $M_{200} = 1.5\times 10^{12}\,M_\odot$: mock 8-satellite median speed $v_{8,\rm med}$ has $[50, 95, 99]\text{th}$ percentiles **$[181.5, 231.8, 258.2]\;\mathrm{km\,s^{-1}}$**, bulk 3D speed $|\langle\mathbf{v}\rangle|$ has percentiles **$[65.0, 119.5, 148.0]\;\mathrm{km\,s^{-1}}$**, and mean bound count is **$7.75/8$**. Thus `GaiaDR4_WHZ26` ($201.6\;\mathrm{km\,s^{-1}}$, $95.4\;\mathrm{km\,s^{-1}}$, $7.57/8$) lies cleanly inside the 95% $\Lambda$CDM band, whereas `GaiaDR4_fid_Sawala26` ($291.7\;\mathrm{km\,s^{-1}}$, $241.0\;\mathrm{km\,s^{-1}}$, $4.57/8$) yields **$p(v_{8,\rm med}\ge 291.7) = 0.0012$**, **$p(N_{\rm bnd}\le 5) = 0.0012$**, and **$p(|\langle\mathbf{v}\rangle|\ge 241.0) < 0.0012$ ($0/840$ draws)**.
  - Even at $M_{200} = 2.0\times 10^{12}\,M_\odot$: mock $[50, 95, 99]\text{th}$ percentiles are $[196.6, 250.0, 278.2]\;\mathrm{km\,s^{-1}}$, still excluding `GaiaDR4_fid_Sawala26` at $p(v_{8,\rm med}\ge 291.7) = 0.0048$ and $p(N_{\rm bnd}\le 6) = 0.0119$.
- **Distance-scale sensitivity & MC convergence:** Adopting $d_{\rm M31} = 784.0\pm 13\;\mathrm{kpc}$ (as in `Wu+26`) shifts `WHZ26` to $P(\text{all 3}<37^\circ) = 0.374$, $v_{8,\rm med}=202.2\;\mathrm{km\,s^{-1}}$, $\langle N_{\rm bnd,1.5}\rangle = 7.56/8$, and `DR4_fid` to $P = 0.759$, $v_{8,\rm med}=294.0\;\mathrm{km\,s^{-1}}$, $\langle N_{\rm bnd,1.5}\rangle = 4.47/8$ (all conclusions strengthened). Across $N_{\rm MC} = 5{,}000 \to 20{,}000 \to 50{,}000$: `WHZ26` $P(\text{all 3}<37^\circ) = 0.3010 \to 0.2984 \to 0.2978$, $\langle N_{\rm bnd}\rangle = 7.56 \to 7.57 \to 7.57$, $v_{8,\rm med} = 202.1 \to 201.5 \to 201.6\;\mathrm{km\,s^{-1}}$; `DR4_fid` $P = 0.6064 \to 0.6096 \to 0.6099$, $\langle N_{\rm bnd}\rangle = 4.55 \to 4.58 \to 4.58$ (converged to $\le 0.003$ and $\le 0.5\;\mathrm{km\,s^{-1}}$).

---

## 4. Part 2: Direct Multi-Snapshot Cosmological Test of Kumar et al. (2025, arXiv:2506.01459) on 14 FIRE-2 Hydro & 7 Matched DMO Hosts

### 4.1 Full 14-Host Cosmological Evolution vs. Static Potentials vs. Observational Errors

For each of the 14 FIRE-2 hydro hosts, we track the top-11 luminous satellites (`star.mass`-ranked, $15\le r_0\le 300\;\mathrm{kpc}$, $\ge 75\%$ snapshot completeness) across $t_{\rm lb} = 0\text{–}4.60\;\mathrm{Gyr}$ (`M0`: exact cosmological evolution) and compare against:
- **`M1` (Static spherical $z=0$ NFW, zero obs error):** isolates pure potential-model error (omitted halo mass growth, triaxiality, massive perturbers, reflex motion).
- **`M2` (Static axisymmetric disk+bulge+NFW, zero obs error):** tests whether adding a static $5\times 10^{10}\,M_\odot$ Miyamoto-Nagai disk + $0.5\times 10^{10}\,M_\odot$ Hernquist bulge (conserving $M_{\rm vir}(z=0)$) fixes the error.
- **`M3` / `M3b` (Static spherical NFW + radially matched LVDB v1.1.3 MW classical-11 Gaia DR3+HST errors, $1\times$ and $2\times$, $N_{\rm MC}=100$):** empirical classical-11 errors have median $\sigma_d/d = 0.025$ and median PM-only tangential error $\sigma_{v,\rm tan,PM} = 3.1\;\mathrm{km\,s^{-1}}$ (max $8.9\;\mathrm{km\,s^{-1}}$), applied with a random Solar-circle observer at $8.122\;\mathrm{kpc}$ including the exact $\epsilon_d$-coupled scaling of heliocentric tangential velocity.

**Table 2A: All 14 FIRE-2 Hydro Hosts — True Cosmological (`M0`) vs. Static Spherical (`M1`), Static Disk (`M2`), and Static+MW Errors (`M3`)**

| Host | LG / LMC | $M_{\rm vir}(0)$ [$10^{12}\,M_\odot$] | $c/a_{\rm halo}$ | $M_0/M_{4.6}$ | $c/a(0)$ | $\Delta_{\rm sph,7}(0)$ [deg] | $\mathrm{med}\,\Delta r_{\rm M1}(1,2,3\,\mathrm{Gyr})$ [kpc] | $\mathrm{med}\,\Delta\theta_L(1,2,3\,\mathrm{Gyr})$ [deg] | $r_\perp(2\,\mathrm{Gyr})$ `M0 / M1 / M2 / M3` [kpc] |
|---|---|---|---|---|---|---|---|---|---|
| `Juliet` | Pair / No | $0.853$ | $0.614$ | $1.196$ | $0.433$ | $46.4$ | $28.7 / 58.2 / 88.3$ | $4.3 / 6.2 / 7.1$ | $45.1 / 44.9 / 43.7 / 45.1$ |
| `Louise` | Pair / No | $0.846$ | $0.692$ | $1.378$ | $0.383$ | $42.1$ | $14.1 / 80.7 / 115.0$ | $2.9 / 5.3 / 8.0$ | $64.8 / 96.6 / 87.3 / 95.7$ |
| `Remus` | Pair / No | $0.967$ | $0.696$ | $1.210$ | $0.520$ | $46.5$ | $17.0 / 45.1 / 69.5$ | $3.3 / 5.5 / 9.2$ | $46.5 / 52.9 / 50.2 / 52.8$ |
| `Romeo` | Pair / No | $1.029$ | $0.788$ | $1.143$ | $0.543$ | $54.8$ | $21.3 / 96.8 / 86.0$ | $3.8 / 6.9 / 9.0$ | $63.3 / 82.0 / 79.7 / 82.3$ |
| `Romulus` | Pair / No | $1.535$ | $0.846$ | $1.171$ | $0.361$ | $40.5$ | $16.4 / 87.4 / 160.1$ | $2.4 / 3.7 / 6.1$ | $73.8 / 94.4 / 94.3 / 93.3$ |
| `Thelma` | Pair / No | $1.079$ | $0.924$ | $1.326$ | $0.369$ | $53.1$ | $24.4 / 94.5 / 141.1$ | $2.9 / 4.4 / 7.9$ | $67.9 / 83.4 / 83.2 / 84.8$ |
| `m12b` | Iso / No | $1.088$ | $0.818$ | $1.064$ | $0.310$ | $22.0$ | $11.6 / 64.5 / 111.5$ | $1.1 / 3.0 / 7.9$ | $75.7 / 58.6 / 61.8 / 60.0$ |
| **`m12c`** | **Iso / LMC** | $1.061$ | $0.635$ | $1.753$ | **$0.271$** | **$30.1$** | **$43.6 / 155.9 / 209.5$** | **$10.0 / 16.2 / 13.9$** | **$53.9 / 81.5 / 79.2 / 82.3$** |
| **`m12f`** | Iso / No | $1.274$ | $0.747$ | $1.340$ | **$0.298$** | **$23.4$** | $18.9 / 109.8 / 161.3$ | $2.5 / 7.3 / 13.0$ | $41.9 / 55.5 / 53.8 / 56.5$ |
| `m12i` | Iso / No | $0.904$ | $0.735$ | $1.281$ | $0.613$ | $27.9$ | $10.5 / 56.5 / 97.8$ | $1.2 / 3.3 / 8.0$ | $79.3 / 91.4 / 90.6 / 90.9$ |
| **`m12m`** | **Iso / LMC** | $1.157$ | $0.658$ | $1.295$ | **$0.267$** | **$19.4$** | $24.0 / 102.7 / 145.1$ | $2.4 / 4.4 / 7.3$ | $60.8 / 62.8 / 63.2 / 62.8$ |
| `m12r` | Iso / LMC | $0.895$ | $0.865$ | $2.748$ | $0.632$ | $62.7$ | $28.4 / 49.3 / 122.0$ | **$32.2 / 21.9 / 46.8$** | $73.7 / 80.8 / 86.7 / 80.7$ |
| `m12w` | Iso / LMC | $0.830$ | $0.840$ | $1.115$ | $0.599$ | $44.4$ | $15.3 / 50.8 / 97.9$ | $3.3 / 2.5 / 5.9$ | $59.3 / 69.2 / 68.6 / 69.9$ |
| `m12z` | Iso / LMC | $0.696$ | $0.741$ | $1.404$ | $0.419$ | $47.8$ | $16.2 / 59.3 / 78.6$ | $4.8 / 10.8 / 17.1$ | $36.1 / 28.6 / 24.8 / 29.6$ |

**Table 2B: 14-Host & Subgroup Aggregates — Static-Potential Inflation (`M1/M0`) vs. Observational-Error Inflation (`M3/M1`)**

| Subgroup ($N$) | $\mathrm{med}\,c/a(0)$ | $\mathrm{med}\,\Delta_{\rm sph,7}(0)$ | $\mathrm{med}\,\Delta r_{\rm M1}(1,2,3\,\mathrm{Gyr})$ [kpc] | $\mathrm{med}\,\Delta\theta_L(2\,\mathrm{Gyr})$ [deg] | $\mathrm{med}\,[r_\perp(\mathrm{M1})/r_\perp(\mathrm{M0})]$ at $1,2,3\,\mathrm{Gyr}$ | $\mathrm{med}\,[r_\perp(\mathrm{M3})/r_\perp(\mathrm{M1})]$ at $1,2,3\,\mathrm{Gyr}$ |
|---|---|---|---|---|---|---|
| **All 14 Hydro** | $0.401$ | $43.2^\circ$ | $18.0 / 72.6 / 113.3$ | $5.4^\circ$ | **$1.101 / 1.159 / 1.143$** | **$0.999 / 1.004 / 1.013$** |
| LMC-analog ($N=5$) | $0.418$ | $44.4^\circ$ | $24.0 / 59.3 / 122.0$ | **$10.8^\circ$** | $1.096 / 1.096 / \mathbf{1.333}$ | $1.000 / 1.010 / 1.017$ |
| Non-LMC ($N=9$) | $0.383$ | $42.1^\circ$ | $17.0 / 80.7 / 111.5$ | $5.3^\circ$ | $1.119 / 1.229 / 1.040$ | $0.994 / 1.004 / 1.010$ |
| ELVIS Paired ($N=6$) | $0.408$ | $46.4^\circ$ | $19.2 / 84.1 / 101.7$ | $5.4^\circ$ | $1.147 / 1.254 / 0.986$ | $0.992 / 1.001 / 1.018$ |
| Isolated ($N=8$) | $0.364$ | $29.0^\circ$ | $17.6 / 61.9 / 116.8$ | $5.8^\circ$ | $1.072 / 1.124 / 1.289$ | $1.004 / 1.010 / 1.002$ |

Note why static-potential integration systematically *inflates* past thickness (`+15.9%` at $2\;\mathrm{Gyr}$ across all 14 hosts, `+10.1%` at $1\;\mathrm{Gyr}$, with static disk `M2` giving nearly identical `73.9 kpc` vs `75.0 kpc` for `M1` against `62.0 kpc` true): every FIRE-2 host grew by $1.06\text{–}2.75\times$ over the past $4.6\;\mathrm{Gyr}$, so integrating backward inside the heavier $z=0$ static halo applies excessive inward gravity, accelerates orbital phase-mixing, and ignores triaxial/LMC torques ($\Delta\theta_L$ reaches $10.8^\circ$ at $2\;\mathrm{Gyr}$ in LMC hosts and $46.8^\circ$ at $3\;\mathrm{Gyr}$ in `m12r`).

### 4.2 Direct 6-Rung Kumar+2025 Error Ladder on Real Cosmological Thin-Plane Episodes

Scanning all 14 FIRE-2 hydro hosts across $t_{\rm lb} \le 2.3\;\mathrm{Gyr}$ (so $\ge 2.0\;\mathrm{Gyr}$ of true prior cosmological history is available) yields **10 independent thin-plane episodes** ($c/a_0 \le 0.32$, separated by $\ge 0.8\;\mathrm{Gyr}$; median $c/a_0 = 0.269$, median $\Delta_{\rm sph,7} = 34.5^\circ$). To confront Kumar et al. (2025, arXiv:2506.01459) on strictly apples-to-apples footing — recalling that their smallest non-zero error grid point `BI-02` used $\epsilon_\mu = 0.040\;\mathrm{mas\,yr}^{-1}$ and $\epsilon_d = 5\%$, whereas real LVDB v1.1.3 classical-11 statistical errors have median $\sigma_{v,\rm tan,PM} = 3.1\;\mathrm{km\,s^{-1}}$ ($\sim 0.009\;\mathrm{mas\,yr}^{-1}$) and $\sigma_d/d = 2.5\%$ — we evaluate a **6-rung ladder** (`M0_true`, `M1_static`, `M3_DR3stat`, `M3_2xstat`, `M3c_DR3sys17` adding a $0.017\;\mathrm{mas\,yr}^{-1}$ Gaia DR3 systematic floor in quadrature, and `M3d_Kumar040_5pct` matching Kumar+25's exact `BI-02` model) over $N_{\rm MC}=80$ draws per episode (**Table 2C**).

**Table 2C: 6-Rung Potential-vs-Observational Error Decomposition Across All 10 Independent FIRE-2 Thin-Plane Episodes**

| Error Ladder Rung | Physical / Error Content | $\mathrm{med}\,c/a$ ($1 / 2\,\mathrm{Gyr}$) | $\mathrm{med}\,r_\perp$ ($1 / 2\,\mathrm{Gyr}$) [kpc] | $\mathrm{med}\,\Delta_{\rm sph,7}$ ($1 / 2\,\mathrm{Gyr}$) [deg] | $\mathrm{med}\,|\Delta(c/a)|$ vs ref ($1 / 2\,\mathrm{Gyr}$) | $\mathrm{med}\,|\Delta r_\perp|$ ($2\,\mathrm{Gyr}$) [kpc] | $\mathrm{med}\,\tau_{0.35}$ [Gyr] | Frac. shortened |
|---|---|---|---|---|---|---|---|---|
| `M0_true` | True cosmological FIRE-2 evolution | $0.355 / 0.293$ | $51.8 / 50.7$ | $35.9 / 37.2$ | — | — | **$0.93$** | — |
| **`M1_static` (vs `M0`)** | **Static $z=0$ NFW, ZERO obs error** | **$0.386 / 0.320$** | **$61.5 / 58.6$** | $34.5 / 34.5$ | **$0.028 / 0.067$** | **$12.9$** | **$0.81$** | **$20\%$** (`m12c,m12f`) |
| `M3_DR3stat` (vs `M1`) | LVDB v1.1.3 Gaia DR3+HST stat ($3.1\;\mathrm{km\,s^{-1}}, 2.5\%$) | $0.385 / 0.317$ | $61.5 / 58.9$ | $34.6 / 34.6$ | $0.001 / 0.003$ ($22\times$ smaller) | $0.5$ ($26\times$ smaller) | $0.81$ | $0\%$ |
| `M3_2xstat` (vs `M1`) | $2\times$ LVDB statistical errors | $0.384 / 0.318$ | $61.3 / 60.3$ | $35.2 / 35.2$ | $0.004 / 0.008$ ($8\times$ smaller) | $1.6$ ($8\times$ smaller) | $0.81$ | $0\%$ |
| `M3c_DR3sys17` (vs `M1`) | LVDB stat + $0.017\;\mathrm{mas\,yr}^{-1}$ Gaia DR3 sys floor | $0.391 / 0.326$ | $61.9 / 61.5$ | $37.2 / 37.2$ | $0.004 / 0.007$ ($10\times$ smaller) | $2.6$ ($5\times$ smaller) | $0.81$ | $0\%$ |
| `M3d_Kumar040` (vs `M1`) | Kumar+25 `BI-02` ($0.040\;\mathrm{mas\,yr}^{-1} + 5\%$ dist) | $0.393 / 0.348$ | $65.0 / 73.3$ | $40.6 / 40.6$ | $0.010 / 0.034$ ($2.0\times$ smaller) | $9.5$ ($1.4\times$ smaller) | $0.70$ | $20\%$ (`m12f,m12m`) |

**Key per-episode highlights:**
- **`m12c` ($t_0=0.00$, LMC-analog):** starts at $c/a_0 = 0.271, r_{\perp,0}=29.8\;\mathrm{kpc}, \Delta_{\rm sph,7}=30.1^\circ$ and remains genuinely thin for **$\tau_{0.35} = 2.10\;\mathrm{Gyr}$** in `M0` ($c/a(1\,\mathrm{Gyr})=0.320$, $r_\perp(2\,\mathrm{Gyr})=53.9\;\mathrm{kpc}$). Static spherical integration (`M1`, ZERO obs error) inflates $c/a(1\,\mathrm{Gyr}) \to 0.407$ and $r_\perp(2\,\mathrm{Gyr}) \to 81.5\;\mathrm{kpc}$, **collapsing $\tau_{0.35}$ by $4.5\times$ to $0.47\;\mathrm{Gyr}$**, whereas all four observational-error rungs remain flat at $\tau_{0.35} = 0.47\;\mathrm{Gyr}$!
- **`m12f` ($t_0=1.86$):** long-lived true plane ($\tau_{0.35}=2.22\;\mathrm{Gyr}$) survives `M1`, `M3_DR3stat`, `M3_2xstat`, and `M3c_DR3sys17` at $\tau_{0.35}=2.22\;\mathrm{Gyr}$ (despite `M1` inflating $r_\perp(2\,\mathrm{Gyr})$ from $39.5 \to 72.3\;\mathrm{kpc}$), and is only broken down to $0.72\;\mathrm{Gyr}$ when observational noise reaches Kumar+25's inflated $0.040\;\mathrm{mas\,yr}^{-1}+5\%$ floor!
- **Synthesis resolving Kumar+25 Sec. 4:** For modern Gaia DR3+HST classical MW dwarfs — even including a $0.017\;\mathrm{mas\,yr}^{-1}$ Gaia DR3 systematic floor — **static-potential modeling error (`|M1 - M0|`) outweighs observational uncertainty (`|M3 - M1|`) by $5\text{–}26\times$**. Observational noise only approaches potential-model error once PM errors reach $\gtrsim 0.04\;\mathrm{mas\,yr}^{-1}$ (relevant for faint ultra-faint dwarfs or Gaia DR2 systematics, not bright classical dwarfs).

### 4.3 Matched Hydro vs. DM-Only Pairs (7 `res7100` Hosts) & Baryonic Selection Audit

**Table 2D: 7 Matched Isolated `res7100` Hydro–DMO Pairs ($z=0$ Plane Metrics & $2\;\mathrm{Gyr}$ Static-NFW Divergence)**

| Host | `Hydro(star)` $c/a$ | `Hydro(Mpeak)` $c/a$ | `DMO(Mpeak)` $c/a$ | `Hydro(star)` $\Delta_{\rm sph,7}$ | `Hydro(Mpeak)` $\Delta_{\rm sph,7}$ | `DMO(Mpeak)` $\Delta_{\rm sph,7}$ | `Hydro` $\Delta r_{\rm M1}(2\,\mathrm{Gyr})$ [kpc] | `DMO` $\Delta r_{\rm M1}(2\,\mathrm{Gyr})$ [kpc] |
|---|---|---|---|---|---|---|---|---|
| `m12b` | $0.310$ | $0.380$ | $0.267$ | $22.0^\circ$ | $35.0^\circ$ | $41.3^\circ$ | $64.5$ | $38.4$ |
| `m12c` | $0.271$ | $0.267$ | $0.348$ | $30.1^\circ$ | $43.4^\circ$ | $60.6^\circ$ | $155.9$ | $75.6$ |
| `m12f` | $0.298$ | $0.420$ | $0.340$ | $23.4^\circ$ | $39.9^\circ$ | $47.1^\circ$ | $109.8$ | $73.1$ |
| `m12i` | $0.613$ | $0.625$ | $0.475$ | $27.9^\circ$ | $34.6^\circ$ | $40.7^\circ$ | $56.5$ | $23.9$ |
| `m12m` | $0.267$ | $0.278$ | $0.463$ | $19.4^\circ$ | $24.3^\circ$ | $31.4^\circ$ | $102.7$ | $32.1$ |
| `m12r` | $0.632$ | $0.617$ | $0.406$ | $62.7^\circ$ | $62.1^\circ$ | $42.1^\circ$ | $49.3$ | $71.8$ |
| `m12w` | $0.599$ | $0.296$ | $0.523$ | $44.4^\circ$ | $45.8^\circ$ | $54.1^\circ$ | $50.8$ | $64.1$ |
| **7-Pair Median** | **$0.310$** | **$0.380$** | **$0.406$** | **$27.9^\circ$** | **$39.9^\circ$** | **$42.1^\circ$** | **$64.5$** | **$64.1$** |

Across the 7 matched isolated `res7100` pairs, **6/7 hosts** (`m12b/c/f/i/m/w`) display strictly tighter orbital-pole coherence under baryonic `star.mass` ranking than under `M_peak` in the *exact same hydro halo*, and tighter `Hydro(M_peak)` than `DMO(M_peak)` (`27.9° < 39.9° < 42.1°`); moreover, **5/7 hydro hosts** show $1.5\text{–}3.2\times$ larger static-NFW orbital divergence $\Delta r_{\rm M1}(2\,\mathrm{Gyr})$ than their DMO twin (`m12m`: $102.7$ vs $32.1\;\mathrm{kpc}$; `m12i`: $56.5$ vs $23.9\;\mathrm{kpc}$; `m12c`: $155.9$ vs $75.6\;\mathrm{kpc}$). Extending the `star.mass` vs `M_peak` selection audit to **all 14 hydro hosts** (including the 6 paired ELVIS hosts) confirms flatter spatial $c/a$ under `star.mass` in **10/14 hosts** (median $0.401$ vs $0.449$), whereas full-14 median $\Delta_{\rm sph,7}$ is comparable ($43.2^\circ$ vs $42.6^\circ$, 8/14 tighter), demonstrating that baryonic stellar-mass selection systematically sharpens spatial planes and isolated-host pole coherence, though sample variance remains sizable at $N=7\text{–}14$.

### 4.4 Convergence & Robustness Verification (Part 2)

**Table 2E: Numerical & Sample Convergence Across Snapshot Cadence, RK4 Timestep, MC Draws, and $N_{\rm sat}$**

| Convergence Axis | Test Grid | Key Diagnostics | Max Drift |
|---|---|---|---|
| **Snapshot cadence** (`21` vs `41` snaps, matched $N=11$ at $2\;\mathrm{Gyr}$) | `m12i / m12f / m12b` ($\Delta t = 0.23 \to 0.11\;\mathrm{Gyr}$) | $\Delta_{\rm sph,7}$: `28.58->28.42`, `21.05->21.09`, `21.91->21.97` deg; $c/a$: `0.477->0.471`, `0.289->0.266`, `0.514->0.485`; $\min(c/a)$: `0.358->0.364`, `0.205->0.205`, `0.207->0.196` | $\le 0.16^\circ$ ($\Delta_{\rm sph,7}$), $\le 0.011$ ($\min c/a$) |
| **RK4 timestep** (`m12i`, $2\;\mathrm{Gyr}$) | $\Delta t = 4.0 \to 2.0 \to 0.5\;\mathrm{Myr}$ | $c/a$: `0.5120 -> 0.5120 -> 0.5120`; $r_\perp$: `91.36 -> 91.36 -> 91.36` kpc; $\Delta r_{\rm M1}$: `56.5 -> 56.5 -> 56.5` kpc | $0.0000$ (exact to 4 sig. figs) |
| **MC error draws** (`m12f`, `M3` at $2\;\mathrm{Gyr}$) | $N_{\rm MC} = 50 \to 100 \to 250$ | $c/a$: `0.3199 -> 0.3211 -> 0.3199`; $r_\perp$: `57.12 -> 56.49 -> 56.43` kpc; $\Delta_{\rm sph,7}$: `23.26 -> 23.25 -> 23.32` deg | $\le 0.0012$, $\le 0.06\;\mathrm{kpc}$, $\le 0.07^\circ$ |
| **Satellite count** (`5 hosts` at $2\;\mathrm{Gyr}$) | $N_{\rm sat} = 11 \to 15$ | $\Delta r_{\rm M1}$: `96.8 -> 83.9` kpc; $\Delta\theta_L$: `6.2 -> 6.9` deg; $r_\perp(\mathrm{M1})/r_\perp(\mathrm{M0})$: `1.034 -> 1.034`; $r_\perp(\mathrm{M3})/r_\perp(\mathrm{M1})$: `0.996 -> 1.016` | Hierarchy invariant |

---

## 5. Part 3: Updated LVDB v1.1.3 6D Milky Way VPOS Audit & Live MW+LMC Lifetimes

### 5.1 LMC-Conditioned 6D VPOS Decomposition ($N=55$ Confirmed 6D MW Dwarfs)

Using the Classical-11 $k=7$ tightest orbital-pole axis as the canonical VPOS reference — Galactic $(l,b) = (181.7^\circ, -11.3^\circ)$, $\Delta_{\rm sph,7} = 21.42^\circ$ — we audit all 55 confirmed 6D MW dwarfs within $350\;\mathrm{kpc}$ conditioned on the dynamically confirmed 10-galaxy LMC-core group (`lmc, smc, carina_2, carina_3, hydrus_1, pictor_2, phoenix_2, horologium_1, reticulum_2, delve_2`) and 14-galaxy extended LMC group (`+ tucana_4, grus_2, tucana_5, reticulum_3`), evaluating exact isotropic-radius null $p$-values for $c/a$ ($3{,}000$ draws), exact isotropic-pole $p$-values for $\Delta_{\rm sph,k}$ ($1{,}500$ draws), and exact binomial $p$-values for co-rotation within $36.87^\circ$ ($p_0 = (1-\cos 36.87^\circ)/2 = 0.10$) and in-plane alignment ($p_0 = 0.20$) (**Table 3A**).

**Table 3A: LVDB v1.1.3 6D Milky Way VPOS Spatial & Orbital-Pole Significance Conditioned on Luminosity and LMC Membership**

| Subset ($N$) | $c/a_{\rm cent}$ ($p_{\rm iso}$) | $r_\perp$ [kpc] | $k$ | $\Delta_{\rm sph,k}$ [deg] ($p_{\rm iso}$) | Pole $(l,b)$ [deg] | Co-rot $<37^\circ$ ($p_{\rm binom}$) | In-plane $<37^\circ$ ($p_{\rm binom}$) |
|---|---|---|---|---|---|---|---|
| `Classical_11` ($11$) | $0.183$ ($0.0093$) | $19.0$ | $7$ | $21.42$ ($0.0020$) | $(181.7,-11.3)$ | $6/11$ ($54.5\%,\;3.0\times 10^{-4}$) | $7/11$ ($63.6\%,\;2.0\times 10^{-3}$) |
| **`Classical_9_noLMCSMC`** ($9$) | **$0.156$ ($0.0113$)** | **$17.2$** | $6$ | **$28.11$ ($0.0107$)** | $(195.7,-27.2)$ | **$4/9$ ($44.4\%,\;8.3\times 10^{-3}$)** | **$5/9$ ($55.6\%,\;2.0\times 10^{-2}$)** |
| `Bright_14_MVle-8` ($14$) | $0.259$ ($0.0127$) | $26.5$ | $9$ | $21.09$ ($0.0007$) | $(179.8,-7.0)$ | $8/14$ ($57.1\%,\;1.7\times 10^{-5}$) | $9/14$ ($64.3\%,\;3.8\times 10^{-4}$) |
| `Full_55_6D` ($55$) | $0.375$ ($0.0003$) | $31.9$ | $35$ | $36.12$ ($0.0007$) | $(174.4,-12.7)$ | $23/55$ ($41.8\%,\;7.5\times 10^{-10}$) | $26/55$ ($47.3\%,\;5.0\times 10^{-6}$) |
| `NonLMC_core_45` ($45$) | $0.378$ ($0.0003$) | $34.6$ | $29$ | $48.76$ ($0.0040$) | $(168.7,-17.2)$ | $14/45$ ($31.1\%,\;8.2\times 10^{-5}$) | $17/45$ ($37.8\%,\;4.4\times 10^{-3}$) |
| `NonLMC_ext_41` ($41$) | $0.378$ ($0.0003$) | $35.5$ | $26$ | $48.39$ ($0.0107$) | $(164.1,-18.5)$ | $12/41$ ($29.3\%,\;4.9\times 10^{-4}$) | $15/41$ ($36.6\%,\;1.0\times 10^{-2}$) |
| `Faint_41_MVgt-8` ($41$) | $0.426$ ($0.0007$) | $32.5$ | $26$ | $44.33$ ($0.0007$) | $(164.7,-6.7)$ | $15/41$ ($36.6\%,\;5.0\times 10^{-6}$) | $17/41$ ($41.5\%,\;1.4\times 10^{-3}$) |
| **`Faint_NonLMC_core_33`** ($33$) | $0.426$ ($0.0033$) | $35.5$ | $21$ | **$54.96$ ($0.2752$)** | **$(131.1,-15.1)$** | $8/33$ ($24.2\%,\;1.4\times 10^{-2}$) | **$10/33$ ($30.3\%,\;0.107$)** |
| **`Faint_NonLMC_ext_29`** ($29$) | $0.419$ ($0.0060$) | $36.7$ | $19$ | **$53.13$ ($0.1366$)** | **$(108.9,-3.3)$** | **$6/29$ ($20.7\%,\;0.064$)** | **$8/29$ ($27.6\%,\;0.210$)** |

**Physical interpretation:** The apparent VPOS orbital-pole signal in the faint Milky Way dwarf population ($M_V > -8$) is **overwhelmingly driven by the infalling LMC group**: excising the 8–12 faint LMC-group members eliminates statistical significance in $\Delta_{\rm sph,k}$ ($p = 0.137\text{–}0.275$), in-plane fraction ($p = 0.107\text{–}0.210$), and extended-excised co-rotation ($p = 0.064$), shifting the best-fit pole $49^\circ\text{–}72^\circ$ away from the VPOS ($49.3^\circ$ for `Faint_NonLMC_core_33`, $72.5^\circ$ for `Faint_NonLMC_ext_29`)! Meanwhile, the non-LMC **classical** satellite core (`Classical_9_noLMCSMC`) remains genuinely flattened ($c/a = 0.156, p=0.011$) and pole-clustered ($\Delta_{\rm sph,6}=28.1^\circ, p=0.011$; $4/9$ co-rotating, $p=8.3\times 10^{-3}$), showing that the Milky Way's VPOS is a **two-component phenomenon**: a luminous non-LMC classical core superposed with a recently infalling LMC group that supplies the majority of the faint-end kinematic alignment.

### 5.2 Classical-11 Backward VPOS Lifetimes: Static vs. Oblate vs. Coupled Live MW+LMC+DF vs. Gaia Errors

Integrating the Classical-11 satellites backward for $4.0\;\mathrm{Gyr}$ (`dt = 2 Myr`, inertial frame with exact MW reflex acceleration and Hashimoto+03 Chandrasekhar dynamical friction on the LMC; $M_{\rm MW} = 1.0\times 10^{12}\,M_\odot$, $M_{\rm LMC} = 1.5\text{ and }2.0\times 10^{11}\,M_\odot$) yields **Table 3B**:

**Table 3B: Classical-11 Backward VPOS Evolution ($t_{\rm lb} = 0, 1, 2, 3, 4\;\mathrm{Gyr}$)**

| Potential / Error Model | $c/a$ at $(0, 1, 2, 3, 4\,\mathrm{Gyr})$ | $r_\perp$ [kpc] at $(0, 1, 2, 3, 4\,\mathrm{Gyr})$ | $\Delta_{\rm sph,7}$ [deg] at $(0, 1, 2, 3, 4\,\mathrm{Gyr})$ | $\tau_{0.30} / \tau_{0.35}$ [Gyr] | LMC $d(0,1,2,3,4)$ [kpc] |
|---|---|---|---|---|---|
| `static_spherical_MW` | $[0.183, 0.364, 0.300, 0.237, 0.194]$ | $[19.0, 42.8, 34.4, 32.4, 42.2]$ | $[21.4, 21.4, 21.4, 21.4, 21.4]$ | $0.4 / \mathbf{0.6}$ | — |
| `static_axisym_MW` | $[0.183, 0.324, 0.328, 0.214, 0.190]$ | $[19.0, 36.7, 34.8, 29.8, 39.5]$ | $[21.4, 21.4, 21.4, 21.4, 21.4]$ | $0.5 / 1.4$ | — |
| `static_oblate_MW_q08` | $[0.183, 0.354, 0.382, 0.215, 0.205]$ | $[19.0, 39.5, 42.1, 29.2, 41.0]$ | $[21.4, 21.0, 16.7, 16.7, 19.9]$ | $0.5 / 0.8$ | — |
| **`live_MW_LMC15`** | **$[0.183, 0.295, 0.268, 0.188, 0.186]$** | $[19.0, 33.9, 38.0, 30.5, 34.7]$ | $[21.4, 29.8, 23.5, 28.5, 24.8]$ | $0.5 / \mathbf{4.0}$ | $[49.1, 197.8, 313.4, 387.1, 429.8]$ |
| **`live_MW_LMC20`** | **$[0.183, 0.283, 0.268, 0.239, 0.151]$** | $[19.0, 32.5, 37.6, 38.1, 27.2]$ | $[21.4, 30.1, 23.3, 28.7, 24.8]$ | $0.5 / \mathbf{4.0}$ | $[49.1, 192.3, 298.9, 360.7, 387.8]$ |
| **`live_oblate_q08_LMC15`** | **$[0.183, 0.332, 0.304, 0.231, 0.176]$** | $[19.0, 37.3, 43.3, 38.7, 34.7]$ | $[21.4, 27.6, 19.2, 19.3, 20.2]$ | $0.5 / \mathbf{4.0}$ | $[49.1, 196.6, 324.3, 414.6, 477.8]$ |
| `static_axisym_MW_MC` ($200$) | $[0.183, 0.333, 0.309, 0.208, 0.208]$ | $[19.0, 37.9, 34.0, 29.5, 43.1]$ | $[21.3, 21.3, 21.3, 21.3, 21.3]$ | — | — |
| `live_MW_LMC15_MC` ($200$) | $[0.182, 0.315, 0.269, 0.203, 0.186]$ | $[19.0, 35.9, 36.7, 34.3, 33.9]$ | $[21.4, 29.6, 24.7, 27.2, 26.7]$ | — | — |

**Direct bridge between Parts 2 & 3:** On the real Milky Way, turning on the live MW+LMC+DF reflex potential lowers $c/a$ at $-1\;\mathrm{Gyr}$ from $0.364$ (`static_spherical_MW`) to $0.295\text{–}0.283$ and extends $\tau_{0.35}$ from $0.6\;\mathrm{Gyr}$ to $\ge 4.0\;\mathrm{Gyr}$ — while propagating 200 draws of actual LVDB v1.1.3 Gaia DR3+HST errors alters median $c/a$ by only $0.001\text{–}0.020$ ($r_\perp$ by $0.8\text{–}3.6\;\mathrm{kpc}$). Notice the nuanced physical caveat: while $c/a$ stays flat ($\le 0.30$) in `live_MW_LMC15` and re-flattens to $0.186$ at $-4\;\mathrm{Gyr}$, absolute thickness $r_\perp$ still widens from $19.0 \to 33.9\text{–}38.0\;\mathrm{kpc}$ as the receding LMC/SMC/Leo I expand the major axis $a$, and $\Delta_{\rm sph,7}$ widens temporarily to $29.8^\circ$ at $-1\;\mathrm{Gyr}$. Thus, just as in FIRE-2 Part 2, **potential-model fidelity (specifically live LMC+MW reflex and mass evolution) dominates over modern Gaia DR3+HST statistical uncertainties when inferring MW VPOS persistence**.

---

## 6. Limitations & Weakest Steps

1. **FIRE-2 sample size ($N=14$ hydro, $7$ matched DMO):** While $N=14$ FIRE-2 hydro hosts (6 paired ELVIS + 8 isolated) cleanly resolve the order-of-magnitude hierarchy between static-potential error and Gaia DR3+HST observational error (holding across 10/10 thin-plane episodes and 14/14 hosts), 14 hosts cannot precisely constrain $<1\%$ $\Lambda$CDM plane-incidence tails (already measured in $\sim 190$ TNG50 hosts by Gámez-Marín+25/26 and Zhao+26).
2. **M31 6D PM sample size ($N=8$ dwarfs, 3 on-plane):** Only 3 of the 15 Ibata+13 GPoA dwarfs currently have published proper motions (`And III, NGC 147, NGC 185`). While all 8 HST/VLBA dwarfs + VLBA M33 cleanly reject `GaiaDR4_fid_Sawala26` on halo-binding and 3D bulk-velocity grounds ($p \le 0.0012$), definitive confirmation of full-GPoA co-rotation awaits JWST/HST proper motions for the remaining 12 GPoA dwarfs.
3. **Analytic MW+LMC model in Part 3:** Our live MW+LMC+DF integrator captures exact MW reflex motion, LMC Hernquist gravity, halo oblateness ($q_z=0.80$), and Chandrasekhar dynamical friction, but omits cosmological MW halo mass growth ($M_{\rm MW}(t)$), live DM wake deformation, and M31 tides — meaning Part 3's $t_{\rm lb} > 2\;\mathrm{Gyr}$ MW orbits carry residual potential-evolution uncertainty of the exact kind quantified in Part 2.
4. **Selection footprint in faint MW spatial $c/a$:** Part 3's isotropic spatial null test (`p_c_over_a = 0.006` for `Faint_NonLMC_ext_29`) uses full-sky isotropic directions rather than a survey-selection mask (DES/SDSS/DELVE), which is why our physical conclusion for faint non-LMC dwarfs rests on the footprint-insensitive 6D orbital-pole metrics ($\Delta_{\rm sph,k}$, co-rotation, in-plane fraction, and pole-axis drift).

---

## 7. Standalone Offline Reproduction

All calculations reproduce bit-for-bit deterministically offline from **any** working directory on $\le 2$ CPU cores in $\sim 5\;\mathrm{min}$:
```bash
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 NUMBA_NUM_THREADS=2 \
  python3 submission/PC-000097/code/run_all.py
```
Outputs written to `submission/PC-000097/results/{part1_m31_dr4_gpoa,part2_fire2_lifetimes,part3_mw_vpos_lmc}.json`. (The raw FIRE-2 snapshot extractor `extract_fire2_data.py` is also bundled for full provenance, though not invoked by `run_all.py` since the compact `.npz` extracts are included in `data/`.)

---

## 8. Verified Primary References (All Directly Opened & Audited)

1. **Brunthaler, A., Reid, M. J., Falcke, H., Greenhill, L. J., & Henkel, C. (2005)**, *Science* 307, 1440 (`astro-ph/0503058`): *The Geometric Distance and Proper Motion of the Triangulum Galaxy (M33)*.
2. **van der Marel, R. P., Fardal, M., Besla, G., et al. (2012)**, *ApJ* 753, 8 (`arXiv:1205.6864`): *The M31 Velocity Vector. II. Radial Orbit Towards the Milky Way and Implied Local Group Mass*.
3. **Ibata, R. A., Lewis, G. F., Conn, A. R., et al. (2013)**, *Nature* 493, 62 (`arXiv:1301.0446`): *A Vast Thin Plane of Co-rotating Dwarf Galaxies Orbiting the Andromeda Galaxy*.
4. **Pawlowski, M. S. (2018)**, *Mod. Phys. Lett. A* 33, 1830004 (`arXiv:1802.02579`): *The Planes of Satellite Galaxies Problem, Suggested Solutions, and Open Questions*.
5. **van der Marel, R. P., Fardal, M. A., Sohn, S. T., et al. (2019)**, *ApJ* 872, 24 (`arXiv:1805.04079`): *First Gaia Dynamics of the Andromeda System*.
6. **Riley, A. H., & Strigari, L. E. (2020)**, *MNRAS* 494, 983 (`arXiv:2001.11564`): *The Milky Way's stellar streams and globular clusters do not align in a Vast Polar Structure*.
7. **Samuel, J., Wetzel, A., Chapman, S., et al. (2021)**, *MNRAS* 504, 1379 (`arXiv:2010.08571`): *Planes of satellites around Milky Way/M31-mass galaxies in the FIRE simulations*.
8. **Sawala, T., Cautun, M., Frenk, C., et al. (2023)**, *Nature Astronomy* 7, 481 (`arXiv:2205.02860`): *The Milky Way's plane of satellites: consistent with $\Lambda$CDM*.
9. **Kumar, P., Pawlowski, M. S., Kanehisa, K. J., Li, P., Júlio, M. P., & Taibi, S. (2025)**, *A&A* (`arXiv:2506.01459`): *The effect of measurement uncertainties on the inferred stability of planes of satellite galaxies*.
10. **Gámez-Marín, M., Domínguez-Tenreiro, R., Santos-Santos, I., & Pedrosa, S. E. (2025)** (`arXiv:2509.13622`): *A statistical look on kinematic planes of satellite galaxies I: frequency and properties in TNG50 MW/M31-like hosts*.
11. **Sawala, T. (2025)** (`arXiv:2510.01318`): *Planes of satellites, at once transient and persistent*.
12. **Zhao, X., Tang, G., Gonzalez, P., Mathews, G. J., & Phillips, L. A. (2026)** (`arXiv:2510.02518`): *Analysis of the plane of satellites around Milky Way-mass galaxies in the IllustrisTNG simulation*.
13. **Pilipenko, S. V., & Arakelyan, N. R. (2025)** (`arXiv:2512.05801`): *Stability of the Milky Way Satellite Galaxy Plane under the Influence of Neighbors*.
14. **Gámez-Marín, M., Domínguez-Tenreiro, R., Santos-Santos, I., Sotillo-Ramos, D., & Knebe, A. (2026)** (`arXiv:2605.05972`): *A statistical look on kinematic planes of satellite galaxies II: The physics behind their early formation in TNG50*.
15. **Sawala, T., Häkkinen, J., & Kivekäs, K. (Dec 7, 2026)** (`arXiv:2612.07969`): *Implications of Gaia DR4 proper motions for the dynamics of the Local Group* (including Gaia DR3 Salomon+21 comparison quoted therein).
16. **Wu, H., Huang, Y., & Zhang, H. (Dec 8, 2026)** (`arXiv:2612.10982`): *Proper Motions of M31 and M33 from Gaia DR4: Tighter Constraints on a Milky Way–Andromeda Merger*.
17. **Pace, A. B. (2024/2025)**, *Local Volume Database (LVDB v1.1.3)* (`dwarf_mw.csv`, `dwarf_m31.csv`, GitHub `apace7/local_volume_database`); **Wetzel, A., et al. (2023)**, *FIRE-2 Core Public Data Release* (Flatiron Institute).
