# Resolution of PC-009033: Statistical Re-analysis of Proposed Preferred Orbital Planes in the Galactic Center Central Arcsecond

## Executive Summary & Exact Claim

**Exact Claim (within stated catalog scope).** Across the published Galactic Center S-star orbital catalogs — Gillessen et al. (2017, ApJ 837, 30, $N=40$), Ali et al. (2020, ApJ 896, 100, $N=39$ orbits plus $N=73$ linear trajectories), von Fellenberg et al. (2022, ApJL 932, L6, $N=36$), and an updated consensus catalog incorporating GRAVITY Collaboration (2022, A&A 657, L12) and Peißker et al. (2020, 2022) short-period stars ($N=33$ non-CWD consensus stars; $N=40$ including S62 and S4711–S4716) — **there is no statistically significant concentration of stellar orbital planes at the two nearly edge-on orthogonal orientations reported by Ali et al. (2020), nor at any other pair of planes on $\mathbb{RP}^2$, once the known clockwise stellar disk (CWD) boundary stars are excluded.** Specifically:

1. **Mathematical flaws in Ali et al. (2020)'s circular tests.** Ali et al. duplicated their $N=39$ axial sky-projected position angles $(\Phi_k, \Phi_k + 180^\circ)$ into $2N=78$ antipodal angles. We prove identically that Rao's spacing statistic satisfies $U_{2N}(\{\Phi_k,\Phi_k+180^\circ\}) \equiv U_N(\{2\Phi_k \bmod 360^\circ\}) = 154.30^\circ$ (published $154.12^\circ$). Comparing this statistic against the *independent* $N=78$ uniform null artificially yields $p = 0.0121$ ($\mathrm{crit}_{99}=155.02^\circ$), whereas the exact axial $N=39$ null yields $p = 0.0486$ ($\mathrm{crit}_{99}=163.98^\circ$). Furthermore, for any antipodal dataset the exact Hodges–Ajne minimum semicircle count is identically $m = N = 39$ ($p = 1.0000$, never $p = 0$); we show that Ali et al.'s reported $p = 0$ is an exact artifact of the single-term Berens (2009) / Zar (1999) $n>50$ truncation $p \approx \frac{\sqrt{2\pi}}{A}e^{-\pi^2/(8A^2)}$, which vanishes as $A = \frac{\pi\sqrt{n}}{2(n-2m)} \to \infty$ at $m=n/2$.
2. **Clockwise-disk contamination & blind 73-star check.** All 7 known CWD stars (`S66, S67, S83, S87, S91, S96, S97`) were included inside Ali et al.'s 20-star "Red Disk" (35% of it), accounting for its larger spatial extent and lower eccentricity. Removing them reduces Ali's exact axial Rao $p$ from $0.0486$ to $0.1522$ ($U=146.18^\circ$; true line-of-nodes $\Omega$ gives $p=0.1518$, $m=4$ Rayleigh $p=0.4511$), and drops the 3D axial Bingham test in Gillessen et al. (2017) from $p=0.0200$ ($N=40$) to $p=0.4021$ ($N=32$). Independently, the 73 central linear-trajectory stars tabulated in Ali et al. Tables 6–7 show complete uniformity (axial Rao $p=0.6435$, exact Hodges–Ajne $p=0.6041$, $m=4$ Rayleigh $p=0.4915$, $\langle\cos 4\Phi\rangle = -0.099$, $z=-1.19$).
3. **Unified 3D axial ($\mathbb{RP}^2$) tests & decoupling edge-on inclinations from azimuthal planes.** In the updated consensus non-CWD sample (`Consensus22_noCWD8`, $N=33$, incorporating 2021–2022 pericenter orbits for `S29`, `S42`, `S55`), every global and targeted test is consistent with isotropy: Bingham $l=2$ $p=0.5818$, hexadecapole $l=4$ $p=0.8561$, targeted Ali two-Watson LRT $p=0.1098$ (free-weight $p=0.2278$), free-angle edge-on LRT $p=0.1325$, and look-elsewhere-corrected axial KDE peaks $p_{D_1}=0.8906$, $p_{D_{2\perp}}=0.7268$ (likewise, scanning Ali et al.'s $25^\circ$-tilted pole geometry yields $\max\Lambda=2.704$, uncorrected $p=0.0962$). For the inner S-stars wholly within the central arcsecond ($a < 0.5''$, $N=19$), $\langle|\cos i|\rangle = 0.491$ ($z=+0.13$) and $p_{\rm AliEq} = 1.0000$ ($\hat{f}=0$); adding Peißker et al.'s 7 short-period stars (`S62, S4711–S4716`, $N=26$ with $a<0.5''$) gives $\langle|\cos i|\rangle = 0.502$ ($z=-0.04$) and $p_{\rm AliEq} = 1.0000$. Crucially, conditioning on the observed inclinations $\{i_k\}$ while randomizing $\Omega_k \sim U[0,2\pi)$ proves that the nominal $p \sim 0.004\text{--}0.03$ targeted 3D LRT values seen in older (`G17`, `Ali20`) or outer ($a\ge 0.5''$ / late-type) subsets arise purely from an equatorial-girdle inclination offset ($\langle|\cos i|\rangle < 0.5$), *not* azimuthal plane clustering ($p_{\rm AliEq}^{\rm cond} = 0.145$ for `Ali20_noCWD7`, $0.456$ for `G17_noCWD8`, $0.598$ for `Consensus22_noCWD8`, $0.226$ for $a\ge 0.5''$, $0.209$ for late-type stars).
4. **Selection-bias & $z$-sign degeneracy origin of the outer-star edge-on trend.** Forward-modeled 3D isotropic Keplerian selection (projected FOV + 20-yr $\ge 8\sigma$ acceleration threshold) predicts $\langle|\cos i|\rangle \approx 0.501$ at $a < 0.5''$ (matching observations) and a moderate edge-on bias at $a \ge 0.5''$ for shallower late-type cusps. Matched to the exact $(a_k, e_k)$ of the 13 bound outer non-CWD stars ($a \ge 0.5''$, median $R_{\rm proj}(2008)=0.51''$), pure projected-FOV conditioning predicts $\langle|\cos i|\rangle = 0.355\text{--}0.368$ ($p_{\rm edge}=0.199\text{--}0.245$), while adding the $\ge 8\sigma$ astrometric acceleration cut ($\sigma_{\rm pos}=0.5$ mas, $T=20$ yr) partially offsets the large-$z$ bias to predict $\langle|\cos i|\rangle = 0.401\text{--}0.446$ ($p_{\rm edge}=0.026\text{--}0.087$; $0.411$, $p=0.076$ for per-star $R_{\rm proj}\le R_{2008}$). Additionally, $8/10$ ($p=0.0547$; $8/9$ excluding near-$z=0$ `S145`, $p=0.0195$; range $7/10\text{--}9/10$ across $t_{\rm ref}=2002\text{--}2014$) single-RV / 2nd-order-astrometry (`z_sign`) stars in Gillessen et al. (2017) have their published orbit on the more edge-on (lower-$e$) branch of the exact $z \leftrightarrow -z$ degeneracy. Together, FOV+acceleration selection and `z_sign` branch preference reduce the outer edge-on offset to a mild $\sim 1.5\sigma$ fluctuation, with zero azimuthal two-plane clustering regardless of inclination.
5. **Exact quantitative upper bounds & robustness to all $2^K$ degeneracies.** Using exact Monte Carlo Neyman/Cowan profile-likelihood calibration (with $>96\%$ power at $p<0.01$ to detect $f \ge 0.5$ at $\Delta\theta_{\rm RMS} \le 20^\circ$), the 95% CL upper bound on the fraction of non-CWD S-stars residing in Ali's two orthogonal planes in `Consensus22_noCWD8` ($N=33$) is **$f_{95} \le 0.194, 0.265, 0.356, 0.451, 0.598$** for disk half-thicknesses $\Delta\theta_{\rm RMS} = 10^\circ, 15^\circ, 20^\circ, 25^\circ, 30^\circ$ (for early-type stars alone, $N=23$: $\hat{f}=0$ and $f_{95} \le 0.147, 0.169, 0.225, 0.303, 0.433$; with Peißker's 7 short-period stars, $N=40$: $f_{95} \le 0.141, 0.199, 0.279, 0.390, 0.510$). Propagating $1\times$ and $2\times$ Gaussian uncertainties and exhaustively enumerating all $2^{11}=2048$ exact discrete (`no_rv` + `z_sign`) degeneracy branches of `Consensus22_noCWD8` yields *zero* branches with a significant Ali alignment ($\min p_{\rm AliEq} = 0.1159$, median $0.1856$; $\min p_{\rm Bing} = 0.2111$; $\min p_{C_4} = 0.4439$).
6. **Independent check of Peißker et al. (2024)'s 13 dusty objects.** In contrast to the main-sequence S-stars, Peißker et al. (2024, Table 5) dusty G/D/X sources *do* show a broad single-plane axial anisotropy (Bingham $p=0.0011$, Woodcock prolate $K=1.58$, principal normal $(i=100.0^\circ,\Omega=68.2^\circ)$, $23.9^\circ$ from Ali's Red plane; conditional-on-inclination Bingham $p=0.0231$, $\Omega$ $m=2$ $p=0.0217$), but no two-plane structure ($p_{C_4}=0.7620$, $p_{\rm AliEq}^{\rm cond}=0.7047$), along with strong edge-on inclinations ($\langle|\cos i|\rangle=0.284$, 10/13 with $a>0.7''$). Furthermore, comparing Table 5's published `PA` against the East-of-North Thiele-Innes projection ($\text{PA}_{\rm TI}$, median discrepancy $29.2^\circ$) vs. the West-of-North mirrored angle $180^\circ - \text{PA}_{\rm TI}$ (median discrepancy drops to **$8.5^\circ$**, and $8.8^\circ$ vs. $180^\circ - \Omega$) reveals an inconsistent handedness/East-left convention in Table 5 (while 5–6 objects still mix conventions or diverge by $25^\circ\text{--}90^\circ$).

**Scope Limitations.** This analysis evaluates all comprehensive multi-star orbital-element catalogs published through December 2026 (`1611.09144`, `2006.11399`, `2008.04764`, `2112.07478`, `2205.07595`, `2207.02142`, `2406.09916`). Subsequent narrow updates — GRAVITY Collaboration (2024, `2409.12261`, minor refinements to `S2, S29, S38, S55`), Peißker et al. (2025, `2511.22761`, ERIS follow-up of dusty sources), and GRAVITY Collaboration (2026, `2607.12664`, single faint star `S301`) — do not alter any conclusion (explicitly adding either `no_rv` branch of `S301` to `Consensus22_noCWD8` yields $\Lambda_{\rm AliEq}=2.37\text{--}2.44$, $p=0.116\text{--}0.121$, $\langle|\cos i|\rangle=0.414$). This work does **not** include the 20 additional candidate orbits drafted in Chapter 5 of Basel Ali's University of Cologne PhD thesis (`kups.ub.uni-koeln.de/71489/1/PhD_Thesis.pdf`, unreachable from this environment and not published as a peer-reviewed catalog on arXiv), nor raw epoch-by-epoch astrometric/RV time series for full joint orbit refitting.

---

## Reproducibility & Files

All parsed catalogs (`submission/PC-009033/data/*.csv`) and analysis scripts reside in `submission/PC-009033/`:

- `build_catalogs.py` — Parses the original arXiv LaTeX tables directly into `data/*.csv` (`gillessen2017_orbits.csv`, `ali2020_orbits.csv`, `ali2020_linear.csv`, `vonfellenberg2022_orbits.csv`, `peissker_short_orbits.csv`, `peissker2024_dusty.csv`, `consensus2022_orbits.csv`).
- `orbit_geom.py` — Exact Keplerian coordinate geometry, Thiele-Innes sky projection, exact `no_rv` and `z_sign` degeneracy maps, exact finite-sample Hodges–Ajne & Rao circular statistics, 3D axial ($\mathbb{RP}^2$) statistics (with exact boundary-checked concave optimization for two-Watson LRTs), Watson distribution sampler, and 11 machine-precision unit tests.
- `run_analysis.py` — Runs Modules 1–6 and convergence checks; saves `results_summary.json`.
- `deep_diagnostics.py` — Runs Diagnostics A–F (inclination-conditioned azimuthal tests, `PA_maj` vs $\Omega$, `z_sign` branch autopsy + epoch sensitivity + matched-$(a,e)$ FOV/acceleration selection, dusty-object girdle/plane & handedness decomposition, Hodges–Ajne single-term bug verification, Module 4 calibration convergence, and GRAVITY+2026 `S301` + $25^\circ$-tilted-pole checks); saves `deep_diagnostics.json`.

**Exact reproduction command** (runs cleanly in ~5.5 min on 1 CPU core, `<1 GB` RAM, using only `numpy` and `scipy`):
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 submission/PC-009033/orbit_geom.py && \
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 submission/PC-009033/run_analysis.py && \
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 submission/PC-009033/deep_diagnostics.py
```

---

## 1. Coordinate Conventions, Benchmark Verification & Projection Audit

We adopt the standard Galactic Center right-handed coordinate frame (Gillessen et al. 2009, 2017; von Fellenberg et al. 2022): $+X = \text{North}$ ($+\Delta\delta$), $+Y = \text{East}$ ($+\Delta\alpha$), $+Z = \text{away from observer}$ (receding $v_z > 0$), with $\Omega$ measured East of North and $i \in [0^\circ, 180^\circ]$ ($i < 90^\circ$ counter-clockwise on the sky, $i > 90^\circ$ clockwise). The unit ascending-node vector $\hat{\mathbf{p}} = (\cos\Omega, \sin\Omega, 0)$ and quadrature vector $\hat{\mathbf{q}} = (-\sin\Omega\cos i, \cos\Omega\cos i, \sin i)$ define the directed unit angular momentum vector
$$\hat{\mathbf{L}} = \hat{\mathbf{p}} \times \hat{\mathbf{q}} = (\sin i \sin\Omega,\; -\sin i \cos\Omega,\; \cos i).$$
Because Ali et al. (2020)'s proposed planes permit both prograde and retrograde motion within each plane, an orbital plane corresponds to the unoriented axis $\pm\hat{\mathbf{L}} \in \mathbb{RP}^2 = S^2/\{\pm 1\}$.

**Unit tests & literature benchmarks (`orbit_geom.py` & Module 1):**
- All 11 algebraic/geometric/statistical unit tests pass to machine precision (orthonormality of $(\hat{\mathbf{P}}, \hat{\mathbf{Q}}, \hat{\mathbf{L}})$, identity between $\hat{\mathbf{L}}$ and $\mathbf{r}\times\mathbf{v}/|\mathbf{r}\times\mathbf{v}|$, exact sky invariance of $(\Omega,\omega)\mapsto(\Omega+\pi,\omega+\pi)$, exact $(x,y,v_x,v_y,v_z,a_x,a_y)$ invariance of single-epoch $z\mapsto -z$, exact Rao antipodal identity, exact $O(N)$ vs $O(N^2)$ $l=4$ spherical-harmonic addition theorem, Watson sampler validation, exact finite-sample Ajne 1968 identities, and strict two-Watson LRT nesting $\Lambda_{\rm FW} \ge \Lambda_{\rm Eq}$ plus boundary optimality).
- **Clockwise-disk benchmark:** For the 8 CWD stars in Gillessen et al. (2017) (`S66, S67, S83, S87, S91, S96, S97, R44`), the mean angular distance from the reference CWD axis $(\Omega=104^\circ, i=126^\circ)$ is **$12.03^\circ \pm 3.80^\circ$**, reproducing Gillessen et al. (2017, Sec. 5) ($12.0^\circ \pm 3.8^\circ$) to $0.03^\circ$.
- **Exact Galactic plane orientation:** From J2000 spherical trigonometry at Sgr A* ($\alpha_0 = 266.41684^\circ, \delta_0 = -29.00781^\circ$; NGP $\alpha_G = 192.85948^\circ, \delta_G = +27.12825^\circ$), $\text{PA}_{\rm NGP} = -58.604^\circ$ and $\text{PA}_{\rm GP} = 31.396^\circ$ East of North. Hence exact $\pm 45^\circ$ from the Galactic plane lies at sky position angles **$166.40^\circ$ and $76.40^\circ$** E of N, whereas Ali et al. (2020) Fig. 8 defines the Black (North–South) and Red (East–West) disks at **$0^\circ$ and $90^\circ$** (rotated by $13.6^\circ$). We test *both* fixed reference pairs as well as free orthogonal edge-on pairs.
- **Table convention & projection audit of Ali et al. (2020):** Ali et al. Tables 2–3 list $(\omega, \Omega)$ in reversed column order relative to Gillessen et al. (2017) Table 3 (`col 8 = \omega`, `col 10 = \Omega`). Computing the exact Thiele-Innes sky-projected ellipse major-axis position angle $\text{PA}_{\rm maj}$ from Ali et al. Tables 2–3 matches their published $\Phi$ in Tables 4–5 to a **median residual of $2.06^\circ$** (mean $5.17^\circ$). However, Ali et al.'s assignment of stars to the Black ($|\Phi| < 45^\circ$ or $>135^\circ$) vs Red ($45^\circ < |\Phi| < 135^\circ$) disks is strictly a sharp sky-PA quadrant cut, *not* a 3D orbital-plane cut:
  - It places **8 nearly face-on stars** ($|i - 90^\circ| > 40^\circ$, including `S38` at $i_{\rm Ali}=157.8^\circ$ [$i_{\rm GRAVITY}=166.7^\circ$], `S55` at $i_{\rm Ali}=141.7^\circ$ [$i_{\rm GRAVITY}=158.5^\circ$], `S13` at $24.7^\circ$, `S12` at $33.1^\circ$, `S2` at $137.5^\circ$, `S60` at $130.8^\circ$, `S23` at $47.3^\circ$, `S67` at $131.9^\circ$) into purportedly edge-on disks.
  - For eccentric non-edge-on orbits, $\text{PA}_{\rm maj}$ depends heavily on $\omega$ rather than the orbital plane: e.g., `S2` (assigned to the Black N–S disk via $\Phi=175.6^\circ$) has its true 3D orbital normal at **$61.71^\circ$** from the Black plane normal and **$58.01^\circ$** from the Red plane normal!
  - Across all 39 stars, the mean 3D axial separation from their assigned Ali plane is **$38.94^\circ$ (Black)** and **$32.62^\circ$ (Red, inflated toward the plane by the 7 CWD stars)**, compared to the isotropic expectation of **$42.03^\circ$** for the nearest of two orthogonal planes.

---

## 2. Exact Mathematical Audit of Ali et al. (2020)'s Circular Statistics & Blind 73-Star Test

### 2.1 Theorem on Rao's Spacing Test with Antipodal Duplication

**Theorem 1.** Let $\{\theta_k\}_{k=1}^N \subset [0, 180^\circ)$ be $N$ axial position angles, and form the $2N$-element antipodally duplicated dataset $\mathcal{A}_{2N} = \{\theta_k, \theta_k + 180^\circ\}_{k=1}^N \subset [0, 360^\circ)$. Then Rao's spacing statistic satisfies identically:
$$U_{2N}(\mathcal{A}_{2N}) = U_N(\{2\theta_k \bmod 360^\circ\}).$$

*Proof.* Order $0 \le \theta_{(1)} \le \dots \le \theta_{(N)} < 180^\circ$ with circular gaps $\Delta_k = \theta_{(k+1)} - \theta_{(k)}$ (and $\Delta_N = \theta_{(1)} + 180^\circ - \theta_{(N)}$) summing to $180^\circ$. In $\mathcal{A}_{2N}$, the $2N$ ordered gaps on $[0, 360^\circ)$ consist of two identical copies of $\{\Delta_1, \dots, \Delta_N\}$, with mean spacing $\lambda_{2N} = 360^\circ/(2N) = 180^\circ/N$. Hence
$$U_{2N}(\mathcal{A}_{2N}) = \frac{1}{2} \sum_{j=1}^{2N} \left| T_j - \frac{180^\circ}{N} \right| = \sum_{k=1}^N \left|\Delta_k - \frac{180^\circ}{N}\right| = \frac{1}{2}\sum_{k=1}^N \left|2\Delta_k - \frac{360^\circ}{N}\right| = U_N(\{2\theta_k \bmod 360^\circ\}).\quad\square$$

Because $U_M$ under $M$ independent uniform angles has $\mathrm{Var}(U_M) \propto 1/M$, comparing $U_N(2\theta)$ against the critical value of $2N$ independent points shrinks the null dispersion by $\sim\sqrt{2}$ and falsely inflates statistical significance. Table 1 verifies this numerically on Ali et al.'s exact angles (with MC convergence verified up to $N_{\rm MC}=250{,}000$).

**Table 1: Rao's Spacing Test Audit & Monte Carlo Convergence ($N_{\rm MC} = 10^4 \to 2.5\times 10^5$)**

| Dataset & Null Model | $N_{\rm null}$ | $U$ [$^\circ$] | $\mathrm{crit}_{95}$ [$^\circ$] | $\mathrm{crit}_{99}$ [$^\circ$] | $p$ ($10^4$) | $p$ ($5\times 10^4$) | $p$ ($10^5$) | $p$ ($2.5\times 10^5$) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Ali 39 PAs, **buggy $N=78$ indep. null** | 78 | 154.30 | 148.05 | 155.02 | 0.0112 | 0.0124 | 0.0121 | **0.0121** |
| Ali 39 PAs, **exact axial $N=39$ null** | 39 | 154.30 | 154.10 | 163.98 | 0.0474 | 0.0481 | 0.0488 | **0.0486** |
| Ali 32 non-CWD PAs, exact axial null | 32 | 146.18 | 156.35 | 167.12 | 0.1491 | 0.1499 | 0.1523 | **0.1522** |
| Ali 32 non-CWD $\Omega$, exact axial null | 32 | 146.21 | 156.35 | 167.12 | 0.1487 | 0.1493 | 0.1519 | **0.1518** |
| Ali **73 linear stars** PAs, axial null | 73 | 127.65 | 148.55 | 155.88 | 0.6404 | 0.6419 | 0.6426 | **0.6435** |
| Ali **73 linear stars** PAs, directed null | 73 | 127.86 | 148.55 | 155.88 | 0.6331 | 0.6344 | 0.6351 | **0.6360** |

*(Note: Ali et al. reported $U = 154.12^\circ$, $\mathrm{crit}_{99}=152.46^\circ$, $p=0.01$ on 78 angles; our $154.30^\circ$ matches to $0.18^\circ$ from table rounding and reproduces their $p \approx 0.01$ exclusively under the invalid $N=78$ independent null.)*

### 2.2 Theorem & Software-Bug Diagnosis for Hodges–Ajne $p = 0$

**Theorem 2.** For any antipodal set $\mathcal{A}_{2N} = \{\theta_k, \theta_k + \pi\}_{k=1}^N$ with distinct axial angles, every open semicircle contains exactly $N$ points (one from each pair). Therefore the Hodges–Ajne minimum semicircle count is identically $m = N$ (maximal uniformity), and the exact null $p$-value is **$p = 1.0000$**, never $p = 0$.

*Diagnosis of Ali et al.'s reported $p = 0$.* Standard implementations of the Hodges–Ajne omnibus test (e.g., Berens 2009 `CircStat`/`circ_otest.m`, Zar 1999, `pycircstat.tests.omnibus`) switch for $n > 50$ ($2N = 78 > 50$) to the **single-term** truncation of Ajne's (1968) Jacobi theta series:
$$A = \frac{\pi\sqrt{n}}{2(n - 2m)}, \qquad p_{\rm single} = \frac{\sqrt{2\pi}}{A}\exp\!\left(-\frac{\pi^2}{8A^2}\right), \qquad p_{\rm exact} = \frac{\sqrt{2\pi}}{A}\sum_{k=0}^\infty \exp\!\left(-\frac{(2k+1)^2\pi^2}{8A^2}\right).$$
As $m \to n/2$, $n-2m \to 0^+$ and $A \to +\infty$: the full theta series cancels $1/A$ to give $p_{\rm exact} \to 1$, whereas the single-term truncation collapses to **$p_{\rm single} \to 0$** (e.g., at $n=78$: $m=35 \Rightarrow p_{\rm single}=0.959$ vs $p_{\rm exact}=0.995$; $m=37 \Rightarrow 0.652$ vs $1.000$; $m=38 \Rightarrow 0.352$ vs $1.000$; $m=39 \Rightarrow \mathbf{0.000000}$ vs $\mathbf{1.000000}$). Applying the exact finite-sample Ajne (1968, Biometrika 55, 343, Eq. 5) binomial reflection formula $P(M\le m)=2^{1-n}(n-2m)\sum_{j=0}^{\lfloor m/(n-2m)\rfloor}\binom{n}{m-j(n-2m)}$ to the properly doubled axial angles $\{2\Phi_k\}$ gives $m=15, p=0.8233$ ($N=39$), $m=12, p=0.8413$ ($N=32$ non-CWD), and $m=29, p=0.6041$ ($N=73$ linear stars).

### 2.3 Independent Blind Check on Ali et al. (2020)'s 73 Linear-Trajectory Stars

If central-arcsecond stars preferentially orbited in two edge-on orthogonal planes at $\Phi = 0^\circ$ and $90^\circ$, their sky proper-motion position angles would also cluster at $0^\circ$ and $90^\circ$ (yielding $\langle\cos 4\Phi\rangle > 0$). Across the **73 additional central stars** with linear proper-motion PAs in Ali et al. Tables 6–7, we find **complete isotropy**: Rayleigh $m=1$ $p=0.403$, $m=2$ $p=0.371$, $m=4$ $p=0.492$, axial Rao $p=0.644$, exact Hodges–Ajne $p=0.604$, and signed alignment $\langle\cos 4\Phi\rangle = -0.099$ ($z = -1.19$ relative to Ali $0^\circ/90^\circ$; $-0.064$, $z = -0.77$ relative to exact $\text{GP}\pm 45^\circ$).

---

## 3. Unified 3D Axial ($\mathbb{RP}^2$) Test Battery & Inclination-Conditioned Decomposition

We evaluate every catalog and sub-stratum in full 3D axial space $\mathbb{RP}^2$ using exact Monte Carlo null calibration ($N_{\rm MC}=100{,}000$ for Bingham $S$, hexadecapole $C_4$, and $\langle|\cos i|\rangle$; $N_{\rm MC}=10{,}000$ for two-Watson LRTs and blind Fibonacci-hemisphere KDE peaks, with $N=33$ convergence verified to $250{,}000$ / $50{,}000$):

- **Bingham $S$ ($l=2$):** $S = \frac{15N}{2}\sum_{k=1}^3 (\lambda_k - 1/3)^2$ where $\lambda_k$ are eigenvalues of $T = \frac{1}{N}\sum \hat{\mathbf{L}}_i \hat{\mathbf{L}}_i^T$. Sensitive to both single planes (prolate) and edge-on girdles (oblate).
- **Hexadecapole $C_4$ ($l=4$):** $C_4 = \frac{1}{N^2}\sum_{i,j} P_4(\hat{\mathbf{L}}_i\cdot\hat{\mathbf{L}}_j)$, the lowest SO(3)-invariant axial multipole that distinguishes **two orthogonal planes** ($C_4 = 11/16 = 0.6875$) from an axisymmetric edge-on girdle ($C_4 = 9/64 = 0.1406$) and isotropy ($\mathbb{E}[C_4]=1/N$).
- **Targeted Two-Watson Mixture LRT ($\Lambda_{\rm AliEq}, \Lambda_{\rm AliFW}, \Lambda_{\rm GP45}$):** Maximizes $2[\ell(f,w,\kappa)-\ell(0)]$ over $f\in[0,1]$, $\kappa \in [1, 35]$ ($\Delta\theta_{\rm RMS}\in[9.7^\circ, 48^\circ]$) for isotropic + two axial Watson components at Ali's $(0^\circ, 90^\circ)$ planes (equal weight $w=0.5$ and free $w\in[0,1]$) and exact $\text{GP}\pm 45^\circ$ $(166.4^\circ, 76.4^\circ)$, plus **free-angle edge-on orthogonal LRT** ($\Lambda_{\rm EdFr}$, maximizing over $\Phi_0 \in [0^\circ, 90^\circ)$ with exact look-elsewhere correction).
- **Blind Axial KDE Peaks ($D_1, D_{2\perp}, D_{2,\rm sep}$):** Watson-kernel density ($\Delta\theta_{\rm RMS}=20^\circ$, $\kappa=9.25$; sensitivity tested at $15^\circ\text{--}30^\circ$) on a $M=400$ (and $M=800$) Fibonacci hemisphere grid, maximizing single-peak density $D_1$, orthogonal pair sum $D_{2\perp}$, and $\ge 45^\circ$-separated pair sum $D_{2,\rm sep}$ with exact MC look-elsewhere correction.

**Table 2: Full 3D Axial ($\mathbb{RP}^2$) Test Results Across Published Catalogs & Strata**

| Sample | $N$ | $p_{\rm Bing}$ ($l=2$) | $p_{C_4}$ ($l=4$) | $p_{\rm AliEq}$ (3D) | $p_{\rm AliFW}$ (3D) | $p_{\rm GP45}$ (3D) | $p_{\rm EdFr}$ | $p_{D_1}$ | $p_{D_{2\perp}}$ | $\langle|\cos i|\rangle$ ($z$) | $\Omega\;m=4\;p$ ($\phi_4$) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `Ali20_ALL` (incl. 7 CWD) | 39 | **0.0162** | 0.2931 | **0.0098** | **0.0159** | **0.0122** | 0.0447 | 0.0218 | 0.0234 | 0.406 (+2.03) | 0.398 (84.5°) |
| `Ali20_noCWD7` | 32 | 0.2906 | 0.5611 | **0.0087**\* | 0.0249\* | **0.0043**\* | 0.0237\* | 0.4501 | 0.3014 | 0.379 (+2.37) | 0.451 (73.5°) |
| `G17_ALL` (incl. 8 CWD) | 40 | **0.0200** | 0.3309 | 0.0354 | 0.0369 | 0.0306 | 0.1280 | 0.0106 | 0.1323 | 0.415 (+1.87) | 0.480 (80.3°) |
| `G17_noCWD8` | 32 | 0.4021 | 0.7238 | 0.0287\* | 0.0707 | **0.0073**\* | 0.0306\* | 0.5878 | 0.4003 | 0.378 (+2.39) | 0.219 (67.4°) |
| `G17_noCWD8_early` | 22 | 0.5872 | 0.8473 | 0.1193 | 0.2504 | 0.0576 | 0.1296 | 0.4654 | 0.8918 | 0.404 (+1.55) | 0.172 (62.2°) |
| `G17_noCWD8_late` | 8 | 0.1928 | 0.3068 | 0.0176\* | 0.0315\* | 0.0320\* | 0.0486\* | 0.3492 | 0.6602 | 0.290 (+2.05) | 0.367 (2.5°) |
| `G17_noCWD8_a<0.5` | 18 | 0.7590 | 0.0277 | 0.5012 | 0.4882 | 0.1071 | 0.0753 | 0.1519 | 0.1405 | 0.441 (+0.86) | 0.020 (62.7°) |
| `G17_noCWD8_a>=0.5` | 14 | 0.0843 | 0.6703 | **0.0022**\* | **0.0047**\* | **0.0059**\* | 0.0107\* | 0.5197 | 0.3695 | 0.297 (+2.63) | 0.580 (4.4°) |
| `vF22_ALL_young` | 36 | **0.0001** | **0.0011** | 0.3691 | 0.0535 | 0.4048 | 0.6739 | <0.0001 | <0.0001 | 0.487 (+0.26) | 0.605 (23.2°) |
| `vF22_noCWD_young` | 22 | 0.5772 | 0.6951 | 0.3061 | 0.5390 | 0.2047 | 0.2312 | 0.4695 | 0.7588 | 0.437 (+1.02) | 0.076 (56.8°) |
| `Consensus22_ALL` | 41 | **0.0083** | 0.3736 | 0.1425 | 0.0761 | 0.1271 | 0.3825 | 0.0052 | 0.1954 | 0.439 (+1.35) | 0.905 (82.5°) |
| **`Consensus22_noCWD8`** | **33** | **0.5818** | **0.8561** | **0.1098** | **0.2278** | **0.0438**\* | **0.1325** | **0.8906** | **0.7268** | **0.410 (+1.80)** | **0.327 (61.9°)** |
| `Consensus22_noCWD8_bound` | 32 | 0.6241 | 0.8987 | 0.1317 | 0.2655 | 0.0613 | 0.1944 | 0.8571 | 0.8733 | 0.416 (+1.65) | 0.412 (63.6°) |
| `Consensus22_noCWD8_noS5` | 32 | 0.6918 | 0.8395 | 0.1145 | 0.2374 | 0.0402\* | 0.1113 | 0.9090 | 0.7169 | 0.409 (+1.79) | 0.299 (64.3°) |
| `Consensus22_noCWD8_early` | 23 | 0.6713 | 0.7709 | 0.3042 | 0.5167 | 0.2299 | 0.3666 | 0.4502 | 0.7640 | 0.446 (+0.89) | 0.152 (58.9°) |
| `Consensus22_noCWD8_late` | 8 | 0.1769 | 0.3470 | 0.0175\* | 0.0313\* | 0.0320\* | 0.0486\* | 0.3492 | 0.6739 | 0.289 (+2.07) | 0.485 (4.6°) |
| **`Consensus22_noCWD8_a<0.5`** | **19** | **0.7740** | **0.2733** | **1.0000** | **0.7664** | **0.2292** | **0.2187** | **0.4830** | **0.4507** | **0.491 (+0.13)** | **0.070 (59.0°)** |
| `Consensus22_noCWD8_a>=0.5` | 14 | 0.0889 | 0.7701 | **0.0037**\* | **0.0062**\* | **0.0070**\* | 0.0180\* | 0.4479 | 0.7180 | 0.299 (+2.60) | 0.825 (2.0°) |
| `Consensus22_noCWD8_a<1.0` | 26 | 0.7563 | 0.6887 | 0.3521 | 0.4381 | 0.1207 | 0.2792 | 0.5840 | 0.8394 | 0.444 (+0.98) | 0.224 (62.3°) |
| `Consensus22+PShort_noCWD` | 40 | 0.6212 | 0.9837 | 0.1434 | 0.3003 | 0.1056 | 0.3243 | 0.9003 | 0.9598 | 0.431 (+1.51) | 0.633 (59.6°) |
| `Consensus22+PShort_a<0.5` | 26 | 0.6313 | 0.8474 | **1.0000** | 0.6471 | 0.4238 | 0.4352 | 0.8102 | 0.9296 | **0.502 (-0.04)** | 0.314 (56.3°) |
| `Peissker24_Dusty_ALL` | 13 | **0.0011** | 0.7620 | 0.0219\* | **0.0073**\* | 0.0272\* | 0.0180\* | 0.2720 | 0.4640 | 0.284 (+2.70) | 0.686 (37.4°) |

*\*All starred 3D two-Watson LRT $p<0.05$ values vanish completely under inclination-conditioned azimuthal testing (Table 3), demonstrating they are purely edge-on inclination offsets rather than azimuthal two-plane clustering.*

### 3.1 Crucial Decomposition: Edge-On Inclinations vs. Azimuthal Two-Plane Clustering (Diagnostic A)

Why do `Ali20_noCWD7` ($p_{\rm AliEq}=0.0087$) and `Consensus22_noCWD8_a>=0.5` ($p_{\rm AliEq}=0.0037$) yield low 3D two-Watson LRT $p$-values while their azimuthal $\Omega$ $m=4$ tests are completely uniform ($p=0.451$ and $p=0.825$) and $p_{C_4} = 0.561, 0.770$? Because for any two orthogonal edge-on normals $\hat{\mathbf{u}}_1, \hat{\mathbf{u}}_2$ in the sky plane,
$$(\hat{\mathbf{L}}\cdot\hat{\mathbf{u}}_1)^2 + (\hat{\mathbf{L}}\cdot\hat{\mathbf{u}}_2)^2 = \sin^2 i = 1 - \cos^2 i.$$
Thus **any** sample with more edge-on inclinations ($\langle\sin^2 i\rangle > 2/3$, i.e., $\langle|\cos i|\rangle < 0.5$) — *even with completely uniform $\Omega \sim U[0,2\pi)$ (an equatorial girdle, not two planes)* — receives a systematic boost in the 3D two-Watson likelihood relative to a 3D isotropic null!

To isolate genuine azimuthal concentration at Ali's planes from the inclination distribution, we hold every star's observed inclination $i_k$ fixed and randomize only $\Omega_k \sim U[0, 2\pi)$ across $N_{\rm MC}=20{,}000$ realizations (Table 3).

**Table 3: Inclination-Conditioned Azimuthal Null Tests (Fixed $\{i_k\}$, Random $\Omega_k \sim U[0, 2\pi)$)**

| Sample | $N$ | $p_{\rm AliEq}$ (3D $\to$ cond.) | $p_{\rm AliFW}$ (3D $\to$ cond.) | $p_{\rm GP45}$ (3D $\to$ cond.) | $p_{\rm Bing}^{\rm cond}$ | $p_{C_4}^{\rm cond}$ | $p_{\rm Red1}^{\rm cond}$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| `Ali20_noCWD7` | 32 | 0.0081 $\to$ **0.1449** | 0.0234 $\to$ **0.3166** | 0.0043 $\to$ **0.0707** | 0.9188 | 0.5323 | 0.4629 |
| `G17_noCWD8` | 32 | 0.0299 $\to$ **0.4556** | 0.0736 $\to$ **0.6669** | 0.0085 $\to$ **0.1315** | 0.9793 | 0.8132 | 0.4678 |
| `G17_noCWD8_a>=0.5` | 14 | 0.0023 $\to$ **0.1343** | 0.0044 $\to$ **0.2003** | 0.0070 $\to$ **0.3762** | 0.6512 | 0.6339 | 0.1561 |
| **`Consensus22_noCWD8`** | **33** | 0.1176 $\to$ **0.5977** | 0.2381 $\to$ **0.7672** | 0.0472 $\to$ **0.2303** | **0.8583** | **0.9020** | **0.3905** |
| `Consensus22_noCWD8_early` | 23 | 0.3227 $\to$ **0.8503** | 0.5299 $\to$ **0.9376** | 0.2447 $\to$ **0.3988** | 0.7584 | 0.7428 | 0.4306 |
| `Consensus22_noCWD8_late` | 8 | 0.0169 $\to$ **0.2087** | 0.0323 $\to$ **0.2812** | 0.0329 $\to$ **0.3119** | 0.2404 | 0.7716 | 0.2670 |
| `Consensus22_noCWD8_a<0.5` | 19 | 1.0000 $\to$ **1.0000** | 0.7773 $\to$ **0.8586** | 0.2373 $\to$ **0.2391** | 0.6268 | 0.2439 | 1.0000 |
| `Consensus22_noCWD8_a>=0.5` | 14 | 0.0036 $\to$ **0.2261** | 0.0055 $\to$ **0.2273** | 0.0082 $\to$ **0.4038** | 0.6542 | 0.7416 | 0.1080 |
| `Consensus22+PShort_noCWD` | 40 | 0.1499 $\to$ **0.5599** | 0.3106 $\to$ **0.8242** | 0.1125 $\to$ **0.3796** | 0.8482 | 0.9840 | 0.4442 |
| `Peissker24_Dusty_ALL` | 13 | 0.0205 $\to$ **0.7047** | 0.0060 $\to$ **0.2897** | 0.0302 $\to$ **0.7614** | **0.0231** | 0.7292 | **0.0370** |

**Every single non-CWD S-star sample and stratum shows zero statistically significant azimuthal alignment at Ali's two planes** once inclinations are conditioned on ($p_{\rm AliEq}^{\rm cond} \in [0.134, 1.000]$, $p_{\rm GP45}^{\rm cond} \in [0.071, 0.404]$, $p_{C_4}^{\rm cond} \in [0.244, 0.984]$).

### 3.2 Resolution of Residual Subset Signals & Independent Audit of Dusty Objects

- **Inner $a < 0.5''$ transient $m=4$ fluctuation:** In Gillessen et al. (2017) (`G17_noCWD8_a<0.5`, $N=18$), $\Omega$ showed an unadjusted $m=4$ Rayleigh $p=0.020$ ($p_{C_4}=0.028$), but at phase $\phi_4 = 62.7^\circ$ ($27^\circ$ away from Ali's $0^\circ/90^\circ$ axes, giving $p_{\rm AliEq}^{\rm cond} = 0.845$). Updating `S29`, `S42`, and `S55` with 2021–2022 pericenter orbits (`Consensus22_noCWD8_a<0.5`, $N=19$) weakens $p_{C_4}$ to $0.273$ ($\Omega\;m=4$ $p=0.070$ at $\phi_4=59.0^\circ$, $p_{\rm AliEq}=1.000$), and adding Peißker et al.'s 7 inner stars ($N=26$) erases it completely ($p_{C_4}=0.847$, $\Omega\;m=4$ $p=0.314$).
- **Projected `PA_maj` vs orbital-plane $\Omega$ (Diagnostic B):** For bound non-CWD orbits in `Consensus22_noCWD8` ($N=32$), neither Thiele-Innes `PA_maj` (Rao $p=0.355$, $m=4$ $p=0.147$) nor $\Omega$ (Rao $p=0.432$, $m=4$ $p=0.412$, $\sin^2 i$-weighted $p=0.473$) shows any clustering; with Peißker's 7 short-period stars ($N=39$), `PA_maj` $m=4$ $p=0.357$ and $\Omega$ $m=4$ $p=0.738$ ($\sin^2 i$-weighted $p=0.889$).
- **Peißker et al. (2024)'s 13 dusty objects (Diagnostic D):** The 13 dusty G/D/X sources exhibit a genuine **single-plane** prolate orientation preference: orientation-tensor eigenvalues are $[0.098, 0.209, 0.694]$ (Woodcock shape $K = \ln(\lambda_3/\lambda_2)/\ln(\lambda_2/\lambda_1) = 1.58 > 1$, Bingham $p=0.0011$, conditional-on-inclination $p_{\rm Bing}^{\rm cond} = 0.0231$; $\Omega$ $m=2$ Rayleigh $R=0.533, p=0.0217$ at phase $65.2^\circ$; single-plane Red LRT $p_{\rm Red1}^{\rm cond}=0.0370$). Its principal normal points to $(i=100.0^\circ, \Omega=68.2^\circ)$ — $23.9^\circ$ away from Ali's Red plane and $41.6^\circ$ from the CWD — with mean 3D spread $31.8^\circ$ ($37.8^\circ$ from Red). It shows **no** two-plane structure ($p_{C_4}=0.762$, $p_{\rm AliEq}^{\rm cond}=0.705$). Moreover, 10/13 dusty objects have $a > 0.7''$ (including `D5` at $74.1''$, `X7.1` at $4.3''$, `X7` at $3.7''$) with strong edge-on inclinations ($\langle|\cos i|\rangle=0.284$, deficit axis $10.5^\circ$ from LOS). Auditing Peißker et al. Table 5's published `PA` values against the East-of-North Thiele-Innes major-axis projection yields a large median discrepancy of $29.2^\circ$ (`D2`: `129.9°` vs `41.6°`; `X7.1`: `117.7°` vs `61.2°`), whereas mirroring to **West of North** ($180^\circ - \text{PA}_{\rm TI}$) drops the median discrepancy from $29.2^\circ$ to **$8.5^\circ$** ($8.8^\circ$ vs. $180^\circ - \Omega$; e.g., `D5`: `103.1°` vs `103.5°`, `X8`: `146.6°` vs `147.3°`, `X7.1`: `117.7°` vs `118.8°`, `D3`: `147.6°` vs `152.3°`, `OS1`: `93.4°` vs `89.7°`), demonstrating an inconsistent East-left/West-of-North handedness convention in Table 5 (while 5–6 objects — `D3.1, G1, D23, D9, G2/DSO, X7` — still mix conventions or diverge by $25^\circ\text{--}90^\circ$). Thus, while the dusty subpopulation has a marginal single-plane preference distinct from the CWD, it does not support a two-plane architecture for main-sequence S-stars.

### 3.3 Convergence Tables for Module 3

**Table 4: Monte Carlo & Grid/Bandwidth Convergence (`Consensus22_noCWD8`, $N=33$)**

| Convergence Axis | Sequence Tested (including one step beyond baseline) | Key Metrics |
|---|---|---|
| Fast MC $N_{\rm MC}$ (Bingham, $C_4$) | $10\text{k} \to 50\text{k} \to \mathbf{100\text{k}} \to 250\text{k}$ | $p_{\rm Bing}$: $0.5884 \to 0.5873 \to 0.5858 \to 0.5836$; $p_{C_4}$: $0.8520 \to 0.8541 \to 0.8542 \to 0.8553$ |
| Targeted LRT MC $N_{\rm MC}$ | $5\text{k} \to 10\text{k} \to \mathbf{20\text{k}} \to 50\text{k}$ | $p_{\rm AliEq}$: $0.1178 \to 0.1198 \to 0.1216 \to 0.1183$ |
| KDE Fibonacci grid ($20^\circ$ RMS) | $M = \mathbf{400} \to 800$ | $p_{D_1}: 0.8889 \to 0.8901$; $p_{D_{2\perp}}: 0.7172 \to 0.7496$; $p_{D_{2,\rm sep}}: 0.8083 \to 0.8151$ |
| KDE bandwidth $\Delta\theta_{\rm RMS}$ | $15^\circ, 20^\circ, 25^\circ, 30^\circ$ ($\kappa=15.5, 9.25, 6.40, 4.73$) | $p_{D_1} \in [0.804, 0.920]$; $p_{D_{2\perp}} \in [0.470, 0.881]$; $p_{D_{2,\rm sep}} \in [0.629, 0.860]$ |

---

## 4. Quantitative Upper Bounds & Detection Power on Coherent Two-Plane Fraction

To avoid overclaiming "strict isotropy ($f=0$)", we invert the exact Monte Carlo profile-likelihood ratio $q(f) = 2[\ell(\hat{f}) - \ell(f)]\mathbb{I}(\hat{f} \le f)$ (Cowan et al. 2011 one-sided upper-limit statistic, calibrated via $n_{\rm cal}=2{,}000$ synthetic realizations per $f \in \{0, 0.05, \dots, 1\}$; convergence verified at $n_{\rm cal}=500, 2{,}000, 6{,}000$ giving $f_{95}(20^\circ) = 0.3533, 0.3500, 0.3535$).

**Table 5: Exact Frequentist 90% and 95% CL Upper Bounds on Two-Plane Fraction $f_{\rm plane}(\Delta\theta_{\rm RMS})$**

| $\Delta\theta_{\rm RMS}$ ($\kappa$) | `G17_noCWD8` ($N=32$) $\hat{f}$ / $f_{90}$ / $f_{95}$ (Ali) | **`Consensus22_noCWD8` ($N=33$)** $\hat{f}$ / $f_{90}$ / **$f_{95}$** (Ali) | `Consensus22` $f_{95}$ ($\text{GP}\pm45^\circ$) | `Cons22_early` ($N=23$) $\hat{f}$ / $f_{95}$ (Ali) | `Cons22+PShort` ($N=40$) $\hat{f}$ / **$f_{95}$** (Ali) |
|---:|---:|---:|---:|---:|---:|
| $10^\circ$ ($33.70$) | 0.050 / 0.167 / 0.193 | 0.050 / 0.148 / **0.194** | 0.243 | 0.000 / **0.147** | 0.025 / **0.141** |
| $15^\circ$ ($15.52$) | 0.125 / 0.260 / 0.300 | 0.100 / 0.229 / **0.265** | 0.318 | 0.000 / **0.169** | 0.050 / **0.199** |
| $20^\circ$ ($9.25$) | 0.200 / 0.383 / 0.432 | 0.125 / 0.300 / **0.356** | 0.438 | 0.000 / **0.225** | 0.075 / **0.279** |
| $25^\circ$ ($6.40$) | 0.300 / 0.521 / 0.594 | 0.200 / 0.408 / **0.451** | 0.556 | 0.000 / **0.303** | 0.125 / **0.390** |
| $30^\circ$ ($4.73$) | 0.425 / 0.684 / 0.753 | 0.275 / 0.541 / **0.598** | 0.694 | 0.000 / **0.433** | 0.200 / **0.510** |

**Statistical Power ($N=33$, targeted Ali LRT):** For a coherent two-plane population with $\Delta\theta_{\rm RMS} = 15^\circ$ ($20^\circ$, $25^\circ$), the detection probability at $p<0.01$ ($p<0.05$) is:
- $f = 0.3$: $83.2\%$ ($92.9\%$) at $15^\circ$; $59.6\%$ ($80.7\%$) at $20^\circ$; $38.2\%$ ($63.1\%$) at $25^\circ$.
- $f = 0.5$: $99.7\%$ ($99.9\%$) at $15^\circ$; $96.1\%$ ($98.9\%$) at $20^\circ$; $85.1\%$ ($94.5\%$) at $25^\circ$.
- $f \ge 0.7$: **$100.0\%$** at $15^\circ\text{--}20^\circ$; **$98.7\%$ ($99.6\%$)** at $25^\circ$.

Hence a dominant two-plane organization ($f \gtrsim 0.5$ with half-thickness $\le 25^\circ$, as claimed by Ali et al.) is decisively excluded at $>95\%$ CL, whereas a sub-dominant ($f \lesssim 0.25$) or very thick ($\Delta\theta_{\rm RMS} \ge 30^\circ$) component cannot be excluded with $N=33\text{--}40$ orbits.

---

## 5. Forward-Modeled Isotropic Selection & $z$-Sign Degeneracy Origin of the Outer Edge-On Trend

Why does the outer non-CWD subsample ($a \ge 0.5''$, $N=14$, and the 8 late-type stars) exhibit $\langle|\cos i|\rangle \approx 0.29\text{--}0.30$ while the inner S-stars ($a < 0.5''$, $N=19$) have $\langle|\cos i|\rangle = 0.491$ ($N=26$ with Peißker short-period stars: $0.502$)? Two independent, quantifiable mechanisms jointly reduce this trend to a mild $\sim 1.5\sigma$ fluctuation (while azimuthal two-plane clustering is absent regardless of inclination):

### 5.1 Forward-Modeled 3D Keplerian Selection Simulation (Module 5)

We simulate $N_{\rm sim}=200{,}000$ isotropic 3D Keplerian orbits around Sgr A* ($M_\bullet=4.297\times 10^6\,M_\odot$, $R_0=8.277$ kpc) across $a\in[0.1'', 5'']$ for steep early-type ($\gamma=2.8$, $dN/da\propto a^{-0.8}$) and shallow late-type ($\gamma=1.2$, $dN/da\propto a^{+0.8}$) cusps, propagating sky coordinates over $T_{\rm obs}=20$ yr ($\Delta t = 1$ yr, $\sigma_{\rm pos}=0.5$ mas) and imposing projected FOV ($R_{\rm proj} < R_{\rm FOV}$) and $\ge 8\sigma$ quadratic astrometric acceleration significance (Gillessen et al. 2017 Sec. 4). Convergence in $N_{\rm sim}$ is confirmed at $50\text{k} \to 200\text{k} \to 500\text{k}$ ($\langle|\cos i|\rangle_{\rm all} = 0.4760, 0.4741, 0.4694$; $\langle|\cos i|\rangle_{a\ge 0.5''} = 0.4674, 0.4704, 0.4651$).

- **Zero azimuthal bias:** By sky symmetry, $\Omega$ remains strictly uniform ($\Omega\;m=4$ $p=0.776$ early, $0.876$ late).
- **Radial & cusp-slope dependence of $\langle|\cos i|\rangle_{\rm sel}$:** At $a < 0.5''$, $\langle|\cos i|\rangle_{\rm sel} = 0.501\text{--}0.502$ across *all* parameter variations ($R_{\rm FOV} \in [0.5'', 1.5'']$, $\text{SNR} \in [5, 12]$, $T_{\rm obs} \in [15, 25]$ yr, $\sigma_{\rm pos} \in [0.3, 1.0]$ mas, thermal/super-thermal/uniform $e$), matching the observed `Consensus22_noCWD8_a<0.5` ($0.491$, 2-sided $p=0.873$, KS $p=0.785$) and `Consensus22_noCWD8_early` ($0.446$ vs $0.493$, 2-sided $p=0.438$, KS $p=0.584$).
- **Matched-$(a_k,e_k)$ FOV + acceleration selection test (Diagnostic C):** In the baseline $R_{\rm FOV}=1.0''$ broad-cusp run, selection lowers $\langle|\cos i|\rangle$ moderately to $0.465$ at $a\ge 0.5''$ (and down to $0.388$ at $R_{\rm FOV}=0.5''$ for $\gamma=1.2$). For the actual 13 bound outer non-CWD stars ($a\ge 0.5''$, up to $a=4.60''$ for `S85`), the **median exact projected radius at $t=2008.0$ is $R_{\rm proj}(2008) = 0.51''$** (e.g., `S1`: $0.30''$, `S54`: $0.17''$, `S22`: $0.38''$, `S6`: $0.51''$, `S24`: $0.51''$, `S71`: $0.86''$, `S85`: $0.94''$; 6/13 sit outside $0.6''$ at $0.63''\text{--}2.33''$). Because projected acceleration $a_\perp = GM R_{\rm proj}/(R_{\rm proj}^2+z^2)^{3/2}$ suppresses large-$z$ edge-on projections, requiring $\text{SNR}_{\rm acc}\ge 8$ partially offsets the pure-FOV edge-on bias. Drawing strictly isotropic orbits with each star's exact $(a_k, e_k)$ yields:
  - **Pure projected-FOV conditioning (no acceleration cut):** $R_{\rm FOV}=0.6'' \Rightarrow \langle|\cos i|\rangle = 0.355$ ($p_{\rm edge}=0.2452$); per-star $R_{\rm proj} \le R_{2008} \Rightarrow 0.368$ ($p_{\rm edge}=0.1986$); $R_{\rm FOV}=0.8'' \Rightarrow 0.400$ ($p_{\rm edge}=0.1016$); $R_{\rm FOV}=1.0'' \Rightarrow 0.431$ ($p_{\rm edge}=0.0450$).
  - **Full FOV + $\text{SNR}_{\rm acc} \ge 8$ ($T=20$ yr, $\sigma_{\rm pos}=0.5$ mas):** $R_{\rm FOV}=0.6'' \Rightarrow \mathbf{0.401}$ ($p_{\rm edge}=0.0866$); per-star $R_{\rm proj} \le R_{2008} \Rightarrow \mathbf{0.411}$ ($p_{\rm edge}=0.0764$; sensitivity $0.397\text{--}0.436$ for $\sigma_{\rm pos}=0.3\text{--}1.0$ mas, $p=0.109\text{--}0.031$); $R_{\rm FOV}=0.8'' \Rightarrow \mathbf{0.446}$ ($p_{\rm edge}=0.0260$).

### 5.2 Systematic Edge-On Branch Preference in $z \leftrightarrow -z$ Degeneracy (Diagnostic C)

For the 10 non-CWD stars in Gillessen et al. (2017) with only 2nd-order astrometric acceleration and a single constant RV (`S6, S22, S23, S42, S71, S85, S89, S111, S145, R34`), flipping $z \to -z$ at reference epoch $t_{\rm ref}$ preserves $(x,y,v_x,v_y,v_z,a_x,a_y)$ and $a$ identically while changing $|\mathbf{L}|^2 = r^2 v^2 - (x v_x + y v_y \pm |z| v_z)^2$ — yielding two branches with different $(i, e)$ (the larger-$|\mathbf{L}|$ branch is systematically *more edge-on* and *less eccentric*). At $t_{\rm ref}=2008.0$, **8 of 10** ($p = 0.0547$; **8 of 9** excluding `S145` near $z=0$, 1-sided binomial $p = 0.0195$) have their published Gillessen et al. (2017) orbit on the more edge-on, lower-$e$ branch (e.g., `S89`: published $i=87.6^\circ, |\cos i|=0.042, e=0.64$ vs mirror $i=58.1^\circ, |\cos i|=0.529, e=1.00$; `S42`: published $i=67.2^\circ, |\cos i|=0.388, e=0.57$ vs mirror $i=49.9^\circ, |\cos i|=0.644, e=0.87$). Across reference epochs $t_{\rm ref}\in[2002, 2014]$, this count spans **9/10** ($p=0.0107$) at 2002–2005, **8/10** ($p=0.0547$) at 2008, and **7/10** ($p=0.1719$) at 2011–2014 as `S145` and `S71` cross $z=0$. Empirically, post-pericenter 2021–2022 observations confirmed that both `S42` ($i: 67.2^\circ \to 39.85^\circ$) and `S29` ($i: 105.8^\circ \to 144.37^\circ$) were substantially more face-on than their pre-pericenter fits. Together with the matched-$(a_k,e_k)$ FOV+acceleration bias ($\langle|\cos i|\rangle_{\rm pred} \approx 0.40\text{--}0.44$), the outer edge-on excess reduces to a mild $\sim 1.5\sigma$ fluctuation.

---

## 6. Posterior Uncertainty & Exact $2^K$ Multimodal Degeneracy Propagation

Table 6 propagates ($N_{\rm post}=2{,}000$ realizations) both $1\times$ and $2\times$-inflated Gaussian uncertainties and exact discrete orbital degeneracies (`no_rv`: $(\Omega,\omega)\to(\Omega+\pi,\omega+\pi)$; `z_sign`: exact $(x,y,-z,v_x,v_y,v_z)$ mirror), together with **exhaustive enumeration of all $2^K$ discrete degeneracy states** ($2^{12}=4{,}096$ for `G17_noCWD8`; $2^{11}=2{,}048$ for `Consensus22_noCWD8`).

**Table 6: Uncertainty & Exhaustive Degeneracy Propagation (5th / 50th / 95th Percentiles)**

| Catalog & Propagation Mode | $p_{\rm Bing}$ [5 / 50 / 95%] | $p_{C_4}$ [5 / 50 / 95%] | $p_{\rm AliEq}$ [5 / 50 / 95%] | $P(p_{\rm AliEq}<0.01)$ | $\langle|\cos i|\rangle$ [5 / 50 / 95%] |
|---|---|---|---|---:|---|
| `G17_noCWD8` ($1\times$ Gauss) | 0.302 / 0.398 / 0.513 | 0.570 / 0.718 / 0.809 | 0.016 / 0.027 / 0.042 | 0.003 | 0.369 / 0.378 / 0.386 |
| `G17_noCWD8` ($2\times$ Gauss) | 0.236 / 0.397 / 0.612 | 0.396 / 0.658 / 0.843 | 0.010 / 0.027 / 0.056 | 0.050 | 0.361 / 0.377 / 0.392 |
| `G17_noCWD8` ($1\times$ Gauss + degen.) | 0.262 / 0.440 / 0.637 | 0.325 / 0.664 / 0.910 | 0.026 / 0.056 / 0.099 | **0.000** | 0.380 / 0.397 / 0.414 |
| `G17_noCWD8` (**exact $2^{12}=4096$ enum.**) | $\min p = 0.1711$ | $\min p = 0.1765$ | $\min p = \mathbf{0.0259}$ (med 0.0542) | **0.000** | range $[0.377, 0.417]$ |
| `Consensus22_noCWD8` ($1\times$ Gauss) | 0.522 / 0.588 / 0.654 | 0.790 / 0.851 / 0.884 | 0.092 / 0.117 / 0.143 | **0.000** | 0.405 / 0.410 / 0.415 |
| `Consensus22_noCWD8` ($2\times$ Gauss) | 0.476 / 0.596 / 0.723 | 0.689 / 0.828 / 0.896 | 0.076 / 0.118 / 0.166 | **0.000** | 0.398 / 0.410 / 0.419 |
| `Consensus22_noCWD8` ($1\times$ Gauss + degen.) | 0.335 / 0.587 / 0.801 | 0.590 / 0.881 / 0.983 | 0.120 / 0.186 / 0.254 | **0.000** | 0.412 / 0.427 / 0.443 |
| `Consensus22_noCWD8` (**exact $2^{11}=2048$ enum.**) | $\min p = \mathbf{0.2111}$ | $\min p = \mathbf{0.4439}$ | $\min p = \mathbf{0.1159}$ (med 0.1856) | **0.000** | range $[0.409, 0.446]$ |

Across all 2,048 exact discrete orbital-degeneracy branches of `Consensus22_noCWD8`, **not a single realization achieves $p < 0.11$** for Ali's two-plane hypothesis, and incorporating the degeneracies systematically shifts $\langle|\cos i|\rangle$ *upward* from $0.410$ to median $0.427$ (still closer to isotropic $0.500$).

---

## 7. Weakest Step & What Remains Open

**Weakest Step.** Our selection-bias model (Section 5) uses an idealized circular FOV ($R_{\rm proj} < R_{\rm FOV}$) and constant-precision quadratic astrometric acceleration threshold rather than full image-level crowding/PSF confusion and spectroscopic RV-measurement completeness maps (which vary spatially around bright stars like IRS 16 and S2). Additionally, our `z_sign` mirror calculation uses single reference epochs ($t_{\rm ref}=2002\text{--}2014$) rather than refitting each star's unpublished raw astrometric/RV time series, and our `Consensus22` sample cannot evaluate the 20 unpublished candidate orbits from Ali's inaccessible PhD thesis Chapter 5.

**What Remains Open.**
1. **Fainter/larger S-star samples ($N \gtrsim 80\text{--}150$):** While dominant ($\ge 50\%$) narrow-to-moderate ($\Delta\theta_{\rm RMS}\le 25^\circ$) two-plane configurations are ruled out at $>95\%$ CL, detecting or excluding a minor ($f \lesssim 20\%$) or very broad ($\Delta\theta_{\rm RMS} \ge 30^\circ$) planar subpopulation among fainter ($K > 17.5$) S-stars awaits public orbital catalogs with full multimodal posteriors from GRAVITY+/ERIS/ELT-MICADO (and public release of the candidate orbits in Ali's thesis with verified RVs).
2. **Origin of the single-plane anisotropy in dusty G/D/X objects:** Determining whether the marginal single-plane concentration of Peißker et al. (2024)'s 13 dusty objects ($p_{\rm Bing}^{\rm cond} = 0.023$, principal axis $(i=100^\circ, \Omega=68^\circ)$) reflects a coherent gas-infall/tidal-streamer origin (cf. Gillessen et al. 2025, `arXiv:2510.00897`) or L-band/Br$\gamma$ selection and orbit-fitting systematics requires independent Keck/OSIRIS + VLT/ERIS orbital cross-validation and clarification of the West-of-North/East-of-North `PA` handedness discrepancy in Peißker et al. Table 5.

---

## References (All Opened & Verified)

1. Gillessen, S., Plewa, P. M., Eisenhauer, F., et al. 2017, ApJ, 837, 30 ([arXiv:1611.09144](https://arxiv.org/abs/1611.09144)) — Tables 2 & 3.
2. Ali, B., Paul, D., Eckart, A., et al. 2020, ApJ, 896, 100 ([arXiv:2006.11399](https://arxiv.org/abs/2006.11399)) — Sections 2–4, Appendices A–B, Tables 2–7.
3. Peißker, F., Eckart, A., Zajaček, M., Ali, B., & Parsa, M. 2020, ApJ, 899, 50 ([arXiv:2008.04764](https://arxiv.org/abs/2008.04764)) — Table 1 (`S62, S4711–S4715`).
4. GRAVITY Collaboration (Abuter, R., et al.) 2022, A&A, 657, L12 ([arXiv:2112.07478](https://arxiv.org/abs/2112.07478)) — Table 1 (`S2, S29, S38, S55`).
5. von Fellenberg, S. D., Gillessen, S., Stadler, J., et al. 2022, ApJL, 932, L6 ([arXiv:2205.07595](https://arxiv.org/abs/2205.07595)) — Section 7, Appendix H, Table 4.
6. Peißker, F., Eckart, A., Zajaček, M., & Britzen, S. 2022, ApJ, 933, 49 ([arXiv:2207.02142](https://arxiv.org/abs/2207.02142)) — Table 1 (`S4716`).
7. Burkert, A., Gillessen, S., Lin, D. N. C., et al. 2024, ApJ, 962, 81 ([arXiv:2306.02076](https://arxiv.org/abs/2306.02076)) — Sections 1–3.
8. Peißker, F., Zajaček, M., Melamed, M., et al. 2024, A&A, 686, A235 ([arXiv:2406.09916](https://arxiv.org/abs/2406.09916)) — Sections 3.2–3.3, 4.3–4.6, Table 5 (13 dusty objects).
9. GRAVITY Collaboration (Abd El Dayem, K., et al.) 2024 ([arXiv:2409.12261](https://arxiv.org/abs/2409.12261)) — Extended mass constraints with refined S2/S29/S38/S55 orbits.
10. Gillessen, S., Eisenhauer, F., Cuadra, J., et al. 2025 ([arXiv:2510.00897](https://arxiv.org/abs/2510.00897)) — *The gas streamer G1-2-3 in the Galactic Center*.
11. Peißker, F., Zajaček, M., Karas, V., et al. 2025 ([arXiv:2511.22761](https://arxiv.org/abs/2511.22761)) — ERIS follow-up of dusty G objects.
12. GRAVITY Collaboration (Abd El Dayem, K., et al.) 2026 ([arXiv:2607.12664](https://arxiv.org/abs/2607.12664)) — Discovery & orbit of S301 (Extended Data Table 2).
