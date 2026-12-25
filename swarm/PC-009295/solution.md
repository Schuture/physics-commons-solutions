# PC-009295: Core Size of Elementary Activated Rearrangements vs. Point-to-Set Length in SSV2D

## Executive Summary & Verdict Scope

**Proposed verdict: `partial` (strictly scoped to 2D fragile polydisperse soft disks SSV2D, $\rho=1.01$, $T\in[0.028,0.200]$, $N\in\{1000,2000,4000\}$; no 3D production table or experimental liquid data).**

Using the **ASEER** (Athermal Systematic Excitation ExtRaction) mechanical-push protocol (`arXiv:2405.00788`), recursive Climbing-Image Nudged Elastic Band (**CI-NEB**) saddle/cascade splitting, saddle-to-basin verification, and Falk–Langer non-affine displacement $D^2_{\min}(r)$ + periodic-box Fourier Eshelby dipole decomposition, we directly measure the real-space core radius $r_{\mathrm{core}}(T)$ of elementary activated rearrangements in the **exact** 2D glass-forming soft-disk model (**SSV2D**, `arXiv:1905.08179` / `arXiv:1805.09035`) and compare it directly against the **published** static point-to-set correlation length $\xi_{\mathrm{PTS}}(T)$ extracted from vector PDF `arXiv:1805.09035/figureS1c.pdf` (all 11 temperatures, all 3 definitions $\xi_{\mathrm{PTS}}^{\mathrm{fit}}, \xi_{\mathrm{PTS}}^{\mathrm{th}}, \xi_{\mathrm{PTS}}^{\mathrm{peak}}$).

**Definite answer in SSV2D:** As $\xi_{\mathrm{PTS}}(T)$ grows by **$3.35\times\text{–}3.60\times$** on cooling from $T=0.200$ ($0.8\,T_{\mathrm{onset}}$) to $T=0.028$ ($0.34\,T_g$)—and by **$2.41\times\text{–}2.53\times$** strictly **below $T_{\mathrm{mct}}=0.123$** ($T=0.101\to 0.028$, $\xi_{\mathrm{PTS}}^{\mathrm{th}}: 2.69\to 6.48\,\bar{\sigma}$, $\xi_{\mathrm{PTS}}^{\mathrm{fit}}: 2.73\to 6.91\,\bar{\sigma}$)—the elementary rearrangement core **does *not* track $\xi_{\mathrm{PTS}}(T)$**. Instead:
1. Across the full window $T=0.200\to 0.028$ ($N=1000$, 8 $T$s, 279 elementary ASEER saddles; 95.0% saddle-verified, 76.7% tight-tol NEB-converged), every core-radius definition **shrinks or stays constant** (log-log slope $\alpha$ in $r_{\mathrm{core}}\propto (\xi_{\mathrm{PTS}}^{\mathrm{th}})^\alpha$ with 1000$\times$ configuration-level cluster-bootstrap 95% CIs):
   - $r_{D^2,50}$: $2.77 \to 0.97\,\bar{\sigma}$ ($0.35\times$), $\alpha = -0.542\;[-0.628,-0.300]$
   - $r_{D^2,80}$: $4.09 \to 1.41\,\bar{\sigma}$ ($0.35\times$), $\alpha = -0.695\;[-0.917,-0.530]$
   - $r_{D^2,\mathrm{rms}}$: $3.62 \to 1.16\,\bar{\sigma}$ ($0.32\times$), $\alpha = -0.744\;[-0.921,-0.612]$
   - $r_{D^2,\mathrm{PR}}$: $3.08 \to 1.38\,\bar{\sigma}$ ($0.45\times$), $\alpha = -0.519\;[-0.674,-0.419]$
   - $r_{\mathrm{cross}}(1.5)$ (excess over fitted periodic Eshelby dipole): $1.25 \to 1.25\,\bar{\sigma}$ ($1.00\times$), $\alpha = +0.041\;[-0.174,+0.342]$
   - $r_{D^2,50}^{\mathrm{sad}}$ (IS $\to$ saddle, removing downhill motion): $2.52 \to 0.96\,\bar{\sigma}$ ($0.38\times$), $\alpha = -0.482\;[-0.631,-0.369]$
   - $r_{\mathrm{PR}}$ (raw $|\mathbf{dr}|$ participation radius): $4.69 \to 1.09\,\bar{\sigma}$ ($0.23\times$), $\alpha = -0.970\;[-1.048,-0.705]$
2. **Strictly below $T_{\mathrm{mct}}=0.123$** ($T=0.101\to 0.028$, where median barrier rises $E_{\mathrm{med}}=2.19\to 3.39$, near $E_a^{\mathrm{Arrh}}$ while $\xi_{\mathrm{PTS}}^{\mathrm{th}}$ grows $2.41\times$), the core **saturates tightly on the single-particle scale $\approx 1.0\text{–}1.6\,\bar{\sigma}$**:
   - $r_{D^2,50}: 1.04\to 0.97\,\bar{\sigma}$ ($\alpha=-0.082$), $r_{D^2,80}: 1.83\to 1.41$ ($\alpha=-0.201$), $r_{D^2,\mathrm{rms}}: 1.51\to 1.16$ ($\alpha=-0.233$), $r_{\mathrm{cross}}(1.5): 1.25\to 1.25$ ($\alpha=-0.134$), $r_{D^2,50}^{\mathrm{sad}}: 1.08\to 0.96$ ($\alpha=-0.113$).
3. **Physical mechanism (elastic stabilization, not static amorphous order):** At $T=0.200$ the linear force-dipole response itself is extended ($r_{D^2,80,\mathrm{dip}}=4.23\,\bar{\sigma}$, $G=5.63$) and ASEER finds low-barrier events ($E_{\mathrm{med}}=0.05$). On cooling to $T=0.028$ ($G=9.20$), the linear dipole response shrinks to $r_{D^2,80,\mathrm{dip}}=1.04\,\bar{\sigma}$ and elementary plastic cores collapse onto $\sim 1.0\text{–}1.4\,\bar{\sigma}$, with $D^2_{\min}(r)/D^2_{\min}(0)$ dropping by $\sim 3\times 10^3$ inside $r=2.75\,\bar{\sigma}$—steeper than the linear dipole baseline—while $|\mathbf{dr}(r)|$ matches the periodic-box Fourier Eshelby dipole Green's function (slope $-1.562$ theory vs $-1.587$ measured on $[4.4, 11.3]$ in the $N=1000, T=0.070$ pilot `bench2d_20`; production slopes over $[\max(2.5,0.14L), 0.36L]$ span $-1.03$ at $T=0.200$ and $-1.23$ to $-1.40$ for $T\le 0.101$).
4. **Independent reproduction of mean-field core scaling:** Across all $N=1000$ tight-converged elementary non-string events (`neb_conv=1`, $0.05<E<15$, $n=128$), the maximal particle displacement obeys $\delta \propto E^{\beta}$ with **$\beta = 0.332$**, matching the $1/3 = 0.333$ prediction of Ji, Pica Ciamarra & Wyart (`arXiv:2405.00788`). Sensitivity to the lower-$E$ cut: $E>10^{-4}\to 0.230$ ($n=133$), $E>0.01\to 0.354$ ($n=129$), $E>0.05\to 0.332$ ($n=128$), $E>0.1\to 0.325$ ($n=127$), $E>0.5\to 0.294$ ($n=123$).
5. **Why `partial` (honest scope):** We solve the question quantitatively and rigorously for **SSV2D** ($d=2$, matching published $\xi_{\mathrm{PTS}}(T)$ directly, with $N=1000\to 2000\to 4000$ finite-size checks, `eq=80k` check at $T=0.028$, $k_{\mathrm{spring}}/\Delta r/n_{\mathrm{neb}}$ sensitivity, $r_{\mathrm{cut,FL}}$ sensitivity, core-center sensitivity, saddle-vs-IS, string stratification, and low-$E$ thermal-MD verification). However, **3D production (SSV3D)** exceeded our single-core/time budget ($>15\,\mathrm{s/push}$ at $N=1500$); modest per-temperature config counts ($n_c=3\text{–}5$ at $N=1000$, $n_c=1$ at $N=2000,4000$); and `thermal_md` at $T=0.140$ sampled only ultra-low barriers ($E_{\mathrm{med}}=0.034$) rather than $E\sim E_a(T)$.

---

## 1. Literature Context & Open Status

Only papers opened directly from arXiv sources in `./.tmp/exc-core/` are cited:
- **Ozawa, Scalliet, Ninarello & Berthier (2019), *J. Chem. Phys.* (`arXiv:1905.08179`):** Defines SSV2D ($\rho=1.01, N=1000, \epsilon=0.2, r_{\mathrm{cut}}=1.25\sigma_{ij}, T_{\mathrm{mct}}=0.123$) and SSV3D ($\rho=1.02, N=1500, T_{\mathrm{mct}}=0.104$), Table I parabolic relaxation parameters ($\log_{10}\tau_o=2.40, T_o=1.006, C=0.25$ for SSV2D), and plots SSV2D $\xi_{\mathrm{PTS}}(T)$.
- **Berthier, Charbonneau, Ninarello, Ozawa & Yaida (2019), *Nat. Commun.* 10, 1508 (`arXiv:1805.09035`):** Exact SSV2D model definition ($\delta=0.23, \sigma_{\min}/\sigma_{\max}=0.45$, $T_{\mathrm{onset}}=0.25, \tau_0=2592$ MC steps, $T_g\approx 0.082$), equilibration protocol ($p_{\mathrm{swap}}=0.2$), and vector PDF `figureS1c.pdf` containing the 11 published SSV2D $\xi_{\mathrm{PTS}}(T)$ points (note `main.tex` comment notes $\overline{\sigma}=1.0066$ in their realization, a negligible $0.66\%$ unit shift).
- **Pica Ciamarra, Ji & Wyart (2024), *PNAS* (`arXiv:2302.05150`, incl. SI):** SEER thermal excitation extraction, deduplication by displacement distance ($d_{ij}\approx 0$ vs well separated), and activation energy definition $E_a(T)=T\ln(\tau/t_0)$.
- **Ji, Pica Ciamarra & Wyart (2025), *PNAS* (`arXiv:2405.00788`):** Introduces **ASEER** (elastic spring $E_{\mathrm{spring}}=k[(r_{ij}^0+\Delta r)-r_{ij}]^2$ with $<5\%$ compression, NEB barrier extraction, redefining IS$^*$ to the first intermediate IS when MEP visits extra basins, string length $n_p$ with $\Delta=0.1$) on 3D $r^{-10}$ polydisperse soft spheres ($N=2000$), finding $T$-independent core scaling ($\delta\propto E^{1/3}, |dr|^2_{\mathrm{core}}=c_0 E^{1/3}$) and $T$-dependent far-field response, without measuring real-space $r_{\mathrm{core}}(T)$ directly against $\xi_{\mathrm{PTS}}(T)$.
- **Pica Ciamarra, Dyre, Lerner & Wyart (2026 review, `arXiv:2603.05209`):** Synthesizes excitation architecture ("core" + $T$-dependent "corona" of size $\ell_{\min}(T)\sim E_{\min}^{-1/6}$) vs dynamical arrest and static order.

---

## 2. Model, Numerical Method & Verification

### 2.1 SSV2D Model & Published $\xi_{\mathrm{PTS}}(T)$
In `submission/PC-009295/exc_core.cpp` (`-DDIM=2`), diameters are drawn by stratified quantile sampling from $f(\sigma)=c\sigma^{-3}$ on $[\sigma_{\min},\sigma_{\max}]=[0.725, 29/18]$ ($\sigma_{\min}/\sigma_{\max}=0.45$, exact sample-mean rescaling $\overline{\sigma}=1.000000$, polydispersity $\delta=0.2292$), with non-additive $C^2$-smoothed repulsive potential:
$$v_{ij}(r) = \left(\frac{\sigma_{ij}}{r}\right)^{12} + c_0 + c_1\left(\frac{r}{\sigma_{ij}}\right)^2 + c_2\left(\frac{r}{\sigma_{ij}}\right)^4, \qquad \sigma_{ij}=\frac{\sigma_i+\sigma_j}{2}(1-0.2|\sigma_i-\sigma_j|),$$
truncated at $r_{\mathrm{cut}}=1.25\,\sigma_{ij}$ ($c_0=-28u_c^{-12}, c_1=48u_c^{-14}, c_2=-21u_c^{-16}$), at number density $\rho=N/L^2=1.01$ ($L=31.466, 44.499, 62.932$ for $N=1000, 2000, 4000$).

All 11 published SSV2D $\xi_{\mathrm{PTS}}(T)$ values extracted directly from the vector polyline paths of `arXiv:1805.09035/figureS1c.pdf` are saved in `data/ssv2d_xi_pts_1805.json` (`1/T_pdf` matches `1/T_paper` to 5 significant figures on all 11 points):
| $T$ | $0.400$ | $0.200$ | $0.140$ | $0.101$ | $0.070$ | $0.050$ | $0.039$ | $0.035$ | $0.033$ | $0.0315$ | $0.028$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $\xi_{\mathrm{PTS}}^{\mathrm{fit}}$ | 1.348 | 1.919 | 2.135 | 2.734 | 3.542 | 4.489 | 5.482 | 6.071 | 6.228 | 6.506 | 6.914 |
| $\xi_{\mathrm{PTS}}^{\mathrm{th}}$ | 1.502 | 1.933 | 2.202 | 2.691 | 3.321 | 4.117 | 5.032 | 5.621 | 5.762 | 6.073 | 6.479 |
| $\xi_{\mathrm{PTS}}^{\mathrm{peak}}$ | 1.731 | 2.118 | 2.424 | 2.961 | 3.475 | 4.290 | 5.236 | 5.737 | 5.922 | 6.322 | 6.653 |

### 2.2 Self-Tests & Equilibration
Both 2D and 3D binaries (`-O3 -std=c++17 -Wall -Wextra`) pass `--mode selftest`:
- Potential smoothness at $u_c=1.25$: $v=-2.22\times 10^{-16}$, $v'=0$, $v''=0$; linear wall continuation below $u=0.2$ prevents $r=0$ division during raw linear NEB interpolation (never visited in physical basins/saddles).
- Force vs central FD (with active spring): max error $1.54\times 10^{-8}$ (2D), $3.87\times 10^{-8}$ (3D).
- Cell list vs Verlet list vs direct $O(N^2)$ energy diff: $4.26\times 10^{-14}$ (2D), $1.99\times 10^{-13}$ (3D).
- Local swap $\Delta E$ (exact exclusion of symmetric $(i,j)$ pair) vs full recompute: $3.11\times 10^{-15}$ (2D), $7.33\times 10^{-15}$ (3D).
- FIRE minimization to $F_{\max}<10^{-11}$; dipole linear response to $F_{\max}<10^{-12}$ ($f_0=10^{-4}$).
- Swap-MC equilibration monitored by comparing potential energy per particle in the first vs second half of each equilibration window (`E_eq_first_half`, `E_eq_second_half` in `data/*_equil.csv`): `acc_disp` $\approx 0.34\text{–}0.37$, `acc_swap` $\approx 0.09\text{–}0.18$; `E_h1` vs `E_h2` agrees within $0.03\text{–}1.7\%$ for `cfg>=1`, while `cfg=0` shows a $3.1\text{–}3.6\%$ transient drop at $T=0.035, 0.039, 0.050, 0.101$, $N=2000\;T=0.070$, and $N=4000\;T=0.035$ from the high-$T$ burn-in (e.g., $T=0.200$: $0.4304$ vs $0.4314$; $T=0.050$: $0.2282$ vs $0.2252$; $T=0.028$ `eq=25k`: $0.1958$ vs $0.1945$; $T=0.028$ `eq=80k`: $0.1942$ vs $0.1919$, `cfg=1`: $0.1909$ vs $0.1906$). Non-affine shear modulus $G$ (Lees-Edwards finite strain $\gamma=10^{-5}$, ASEER configs only; note the separate `thmd` config at $T=0.140$ had $G=5.22$, previously pulling pooled `G` to $6.13$ vs $6.44$ for the 3 ASEER configs — now excluded by `analyze_exc_core.py`) stiffens monotonically from $5.63$ ($T=0.200$) to $9.20$ ($T=0.028$, pooled `25k+80k`; $9.38$ at `25k`, $8.94$ at `80k`).

### 2.3 ASEER, CI-NEB Splitting & Real-Space Core Decomposition
- **ASEER:** Random interacting neighbor pairs ($r_{ij}/\sigma_{ij}<1.25$) pushed with $E_{\mathrm{spring}}=k[(r_{ij}^0+\Delta r)-r_{ij}]^2$ ($k=120, \Delta r_{\mathrm{step}}=0.025, \Delta r_{\max}=1.05$; empirical compression $<1\%$, well inside `2405.00788`'s $5\%$ bound). First plastic drop triggers spring removal, quench to $F_{\max}<10^{-11}$, and deduplication ($d_{\max}<0.03$).
- **CI-NEB & cascade filtering:** Henkelman–Jónsson improved-tangent CI-NEB (`n_neb=11`, `neb_ftol=8e-4`, `neb_max_iter=500`, initialized using the pre-drop constrained guide state + soft-core de-overlap only if $E_{\mathrm{init}}-E_0>20$, climbing image enabled only when $E_{\max}-E_0<40$). If internal minima appear along the MEP, IS$^*$ is redefined as the quenched first intermediate basin (up to depth 2). Single-peak saddles are verified by stepping $\pm 0.02\,\hat{\mathbf{t}}$ from the saddle image and quenching back to IS$_0$ and IS$^*$. Across all 279 ASEER single-peak events ($E>10^{-4}$), **265/279 (95.0%)** pass saddle-to-basin verification and **214/279 (76.7%)** satisfy `neb_conv=1`. One unconverged high-$E$ outlier (`ev_id=15, T=0.070, E=101.37, neb_conv=0, saddle_ver=0`) is the sole `single_peak==1, E>10` event in `ssv2d_fields.csv` (the other 23 `E>10` rows have `single_peak==0, neb_conv==0` and are excluded from `all_elem_ns`), visible in Fig. 2(d) and excluded when quoting `neb_conv=1` fits (e.g., $\beta=0.332$ on $0.05<E<15$).
- **Core radii (`analyze_exc_core.py`):** Computed per event from Falk–Langer non-affine squared displacement $D^2_{\min,i}$ (`r_cut_FL=1.5`, floor-subtracted using outer annulus $[0.35L,0.49L]$, moments capped at $0.38L$) and from $|\mathbf{dr}_i|$ relative to the **periodic-box Fourier-space isotropic Eshelby dipole Green's function** $g_{\mathrm{per}}(r)$ (which matches the $N=1000, T=0.070$ pilot `bench2d_20` dipole slope $-1.587$ vs $-1.562$ on $[4.4,11.3]$, capturing periodic-image decay where bare $r^{-1}$ fails by $\sim 2\times$ at $r\approx L/2$; production dipole slopes over $[\max(2.5,0.14L), 0.36L]$ are $-1.03$ at $T=0.200$ and $-1.23$ to $-1.40$ for $T\le 0.101$). We report 7 complementary radii: `r_d2_50` (note 1–2 events at $T=0.200, 0.070, 0.050, 0.035, 0.028$ have `r_d2_50=0` when the central particle carries $>50\%$ of `d2_ex`; `fit_powerlaw_boot` filters `r>0`, giving $2.81\to 0.99$ vs $2.77\to 0.97$ unfiltered), `r_d2_80`, `r_d2_rms`, `r_d2_pr`, `r_cross_1p5` (first radius where radial median $|\mathbf{dr}(r)|/(A_{\mathrm{per}}g_{\mathrm{per}}(r))<1.5$), `r_ex_80` (80% radius of $\max(0,|\mathbf{dr}_i|^2-A_{\mathrm{per}}^2 g_{\mathrm{per}}(r_i)^2)$), and raw `r_pr`=$(V_{\mathrm{PR}}/(\pi\rho))^{1/2}$, plus saddle-displacement (`sad_r_*`) and `drmax`-centered variants.

---

## 3. Main Results: Elementary Core Size vs. $\xi_{\mathrm{PTS}}(T)$

### 3.1 Full Temperature Sweep (`SSV2D, N=1000`, elem. non-string medians & 95% cluster-bootstrap CIs)
| $T$ | $n_c$ | $n_e$ | $G$ | $\xi_{\mathrm{PTS}}^{\mathrm{th}}$ | $\xi_{\mathrm{PTS}}^{\mathrm{fit}}$ | $E_{\mathrm{med}}$ | $r_{D^2,50}$ [95% CI] | $r_{D^2,80}$ [95% CI] | $r_{D^2,\mathrm{rms}}$ [95% CI] | $r_{D^2,\mathrm{PR}}$ | $r_{\mathrm{cross}}$ | $r_{\mathrm{PR}}$ [95% CI] | $r_{D^2,50}^{\mathrm{sad}}$ | str% |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.200 | 3 | 14 | 5.63 | 1.93 | 1.92 | 0.05 | 2.77 [1.90, 2.96] | 4.09 [3.10, 5.14] | 3.62 [2.65, 4.13] | 3.08 | 1.25 | 4.69 [3.35, 4.99] | 2.52 | 0.0 |
| 0.140 | 3 | 17 | 6.44 | 2.20 | 2.13 | 2.02 | 1.22 [0.96, 1.68] | 2.57 [1.91, 3.07] | 2.12 [1.86, 2.68] | 1.92 | 1.25 | 2.32 [1.51, 2.56] | 1.09 | 26.1 |
| 0.101 | 3 | 21 | 6.89 | 2.69 | 2.73 | 2.19 | 1.04 [1.02, 1.12] | 1.83 [1.74, 2.23] | 1.51 [1.39, 1.95] | 1.76 | 1.25 | 1.52 [1.36, 1.63] | 1.08 | 38.2 |
| 0.070 | 3 | 23 | 7.72 | 3.32 | 3.54 | 2.94 | 1.06 [1.03, 1.14] | 1.60 [1.59, 2.00] | 1.30 [1.29, 1.64] | 1.42 | 1.75 | 1.14 [1.12, 1.96] | 1.03 | 28.1 |
| 0.050 | 3 | 16 | 8.40 | 4.12 | 4.49 | 3.59 | 1.00 [0.91, 1.06] | 1.35 [1.06, 1.57] | 1.18 [1.00, 1.31] | 1.36 | 1.50 | 1.11 [1.00, 1.16] | 0.97 | 46.7 |
| 0.039 | 3 | 22 | 8.54 | 5.03 | 5.48 | 3.10 | 0.98 [0.96, 0.99] | 1.54 [1.40, 1.64] | 1.22 [1.15, 1.34] | 1.41 | 1.50 | 1.13 [1.08, 1.20] | 0.96 | 40.5 |
| 0.035 | 3 | 25 | 8.81 | 5.62 | 6.07 | 3.25 | 1.02 [1.00, 1.10] | 1.60 [1.54, 1.74] | 1.26 [1.23, 1.30] | 1.40 | 1.25 | 1.14 [1.11, 1.26] | 1.02 | 26.5 |
| 0.028 | 5 | 34 | 9.20 | 6.48 | 6.91 | 3.39 | 0.97 [0.91, 1.02] | 1.41 [1.05, 1.59] | 1.16 [0.96, 1.25] | 1.38 | 1.25 | 1.09 [0.97, 1.12] | 0.96 | 37.0 |

*(All lengths in $\bar{\sigma}$. `T=0.028` pools 3 `eq=25k` + 2 `eq=80k` configs; `T=0.140` pools 2+1 configs.)*

### 3.2 Power-Law Scaling $r_{\mathrm{core}}(T) \propto \xi_{\mathrm{PTS}}(T)^\alpha$ (`data/scaling_fits.json`)
- **Full window ($T=0.200\to 0.028$, $\xi_{\mathrm{PTS}}^{\mathrm{th}}: 1.93\to 6.48$ [$3.35\times$], $\xi_{\mathrm{PTS}}^{\mathrm{fit}}: 1.92\to 6.91$ [$3.60\times$]):**
  - `r_d2_50` ($\xi_{\mathrm{th}}$): $\alpha=-0.542\;[-0.628,-0.300]$, linear slope $-0.208\;[-0.243,-0.097]$ ($\xi_{\mathrm{fit}}$: $\alpha=-0.498$)
  - `r_d2_80` ($\xi_{\mathrm{th}}$): $\alpha=-0.695\;[-0.917,-0.530]$, linear slope $-0.385\;[-0.536,-0.286]$ ($\xi_{\mathrm{fit}}$: $\alpha=-0.646$)
  - `r_d2_rms` ($\xi_{\mathrm{th}}$): $\alpha=-0.744\;[-0.921,-0.612]$, linear slope $-0.350\;[-0.447,-0.264]$
  - `r_d2_pr` ($\xi_{\mathrm{th}}$): $\alpha=-0.519\;[-0.674,-0.419]$
  - `r_cross_1p5` ($\xi_{\mathrm{th}}$): $\alpha=+0.041\;[-0.174,+0.342]$, linear slope $+0.001\;[-0.066,+0.089]$
  - `r_ex_80` ($\xi_{\mathrm{th}}$): $\alpha=-1.064\;[-1.277,-0.863]$
  - `r_pr` ($\xi_{\mathrm{th}}$): $\alpha=-0.970\;[-1.048,-0.705]$
  - `sad_r_d2_50` ($\xi_{\mathrm{th}}$): $\alpha=-0.482\;[-0.631,-0.369]$; `sad_r_d2_80`: $\alpha=-0.640\;[-0.836,-0.465]$
  - `r_d2_50` (`drmax` center): $\alpha=-0.520\;[-0.621,-0.390]$; `verified_ns`: $\alpha=-0.528\;[-0.618,-0.299]$; `inc_str` (strings included): $\alpha=-0.533\;[-0.641,-0.282]$
  - `r_d2_50` (**fixed $E\in[2,4]$, $T=0.140\to 0.028$; $T=0.200$ has 0 events in $[2,4]$**): $\alpha=-0.200\;[-0.358,-0.044]$ ($1.24\to 0.94\,\bar{\sigma}$, $0.76\times$ vs $\xi_{\mathrm{PTS}}$ $2.94\times$); `r_d2_80` fixed $[2,4]$: $\alpha=-0.452\;[-0.663,-0.221]$
  - **Confound-controlled multivariable OLS** ($\log r = c_0 + a_\xi\log\xi_{\mathrm{PTS}}^{\mathrm{th}} + b_E\log E$, verified independently by `@verify-qlm`): controlling for $E$ (noting `r(log xi_th, log G)=0.977`) leaves $a_\xi$ strictly negative — `r_d2_50`: $-0.30\pm 0.07$ full / $-0.20\pm 0.07$ sub-$T_{\mathrm{mct}}$; `r_d2_80`: $-0.51\pm 0.09$ / $-0.30\pm 0.10$; `r_pr`: $-0.58\pm 0.08$ / $-0.29\pm 0.08$.
- **Strictly below $T_{\mathrm{mct}}=0.123$ ($T=0.101\to 0.028$, $\xi_{\mathrm{PTS}}^{\mathrm{th}}: 2.69\to 6.48$ [$2.41\times$], $E_{\mathrm{med}}: 2.19\to 3.39$):**
  Every single metric is **flat or mildly shrinking** ($\alpha\in[-0.284,-0.082]$): `r_d2_50` $1.04\to 0.97$ ($-0.082$), `r_d2_80` $1.83\to 1.41$ ($-0.201$), `r_d2_rms` $1.51\to 1.16$ ($-0.233$), `r_d2_pr` $1.76\to 1.38$ ($-0.208$), `r_cross_1p5` $1.25\to 1.25$ ($-0.134$), `r_ex_80` $1.85\to 1.35$ ($-0.231$), `r_pr` $1.52\to 1.09$ ($-0.284$), `sad_r_d2_50` $1.08\to 0.96$ ($-0.113$), `sad_r_d2_80` $2.16\to 1.62$ ($-0.274$).
- **Linear-dipole baseline explains the high-$T$ shrinkage:** At $T=0.200, 0.140, 0.101, 0.070, 0.050, 0.039, 0.035, 0.028$, the purely elastic unit-dipole response (from `ssv2d_summary.json["dipoles"]`; $T=0.140$ from `s1_ssv2d_N1000_T0.140`, `slope=-1.315`, while the single `s2_..._T0.140_x` config gave $1.43, 2.87, 4.09$) has $r_{D^2,50,\mathrm{dip}} = 1.58, 1.07, 1.04, 1.04, 1.00, 1.04, 0.94, 0.97\,\bar{\sigma}$ and $r_{D^2,80,\mathrm{dip}} = 4.23, 2.62, 1.99, 1.72, 1.25, 1.52, 1.10, 1.04\,\bar{\sigma}$ ($r_{\mathrm{PR,dip}} = 3.45, 2.93, 2.82, 2.30, 2.10, 2.40, 2.10, 2.27\,\bar{\sigma}$). Note at $T=0.200$, `ASEER` also sampled predominantly soft barriers ($E_{\mathrm{med}}=0.05$), whereas below $T_{\mathrm{mct}}$ it samples the relaxation scale $E_{\mathrm{med}}=2.19\text{–}3.39$. Note also the Arrhenius lower bound below $T_g=0.082$ gives $E_a^{\mathrm{Arrh}}=2.27$, where $r_{D^2,80}$ similarly drops $1.70\to 1.30\,\bar{\sigma}$ ($T=0.101\to 0.028$).

---

## 4. Convergence, Finite-Size Scaling & Controls

1. **System-size scaling ($4\times$ area, $L=31.5\to 44.5\to 62.9$, Fig. 1d & Fig. 3a):**
   - At $T=0.070$ ($\xi_{\mathrm{PTS}}^{\mathrm{th}}=3.32$), `all_elem_inc_str`: $N=1000$ ($n=32$) vs $N=2000$ ($n=8$): $r_{D^2,50}=1.06$ vs $0.97$, $r_{D^2,80}=1.61$ vs $1.27$, $r_{D^2,\mathrm{rms}}=1.32$ vs $1.22$, $r_{D^2,\mathrm{PR}}=1.42$ vs $1.36$, $r_{\mathrm{cross}}=1.50$ vs $1.25$, $r_{\mathrm{PR}}=1.18$ vs $1.25$, $r_{D^2,50}^{\mathrm{sad}}=1.05$ vs $0.99$.
   - At $T=0.035$ ($\xi_{\mathrm{PTS}}^{\mathrm{th}}=5.62\text{–}6.07$), `all_elem_inc_str`: $N=1000$ ($n=34$) vs $N=2000$ ($n=7$) vs $N=4000$ ($n=6$): $r_{D^2,50}=1.05\to 1.04\to 0.92$, $r_{D^2,80}=1.70\to 1.65\to 1.29$, $r_{D^2,\mathrm{rms}}=1.30\to 1.32\to 1.22$, $r_{D^2,\mathrm{PR}}=1.41\to 1.44\to 1.33$, $r_{\mathrm{cross}}=1.25\to 1.25\to 1.50$, $r_{\mathrm{PR}}=1.18\to 1.23\to 1.25$, $r_{D^2,50}^{\mathrm{sad}}=1.02\to 1.00\to 0.90$. Zero growth with $N$.
2. **Equilibration check at $T=0.028$ ($0.34\,T_g$):** Comparing `eq=25k` ($n=19$ elem. non-string, $E_{\mathrm{med}}=3.37$) vs `eq=80k` ($n=15$, $E_{\mathrm{med}}=3.41$): $r_{D^2,50}=0.91$ vs $1.02$, $r_{D^2,80}=1.05$ vs $1.59$, $r_{D^2,\mathrm{rms}}=0.96$ vs $1.25$ — both remain tightly localized near $1.0\text{–}1.6\,\bar{\sigma}$ ($\ll \xi_{\mathrm{PTS}}=6.48\text{–}6.91$).
3. **ASEER & NEB parameter sensitivity (`T=0.070, N=1000`):** Pooled `(k_spring=60, dr_step=0.015, n_neb=11)` + `(k_spring=200, dr_step=0.025, n_neb=17, neb_ftol=3e-4)` (`data/sens_summary.json`): $r_{D^2,50}=1.037$ vs base $1.058$ ($-2.0\%$), $r_{D^2,80}=1.684$ vs $1.600$ ($+5.3\%$), $r_{D^2,\mathrm{rms}}=1.387$ vs $1.303$ ($+6.4\%$), $r_{D^2,50}^{\mathrm{sad}}=1.037$ vs $1.028$ ($+0.9\%$).
4. **Falk–Langer cutoff $r_{\mathrm{cut,FL}}$ sensitivity (`1.3, 1.5, 1.8`):** At $T=0.028$: $r_{D^2,50}=0.97 / 0.97 / 0.99$, $r_{D^2,80}=1.40 / 1.41 / 1.59$, $r_{D^2,\mathrm{rms}}=1.15 / 1.16 / 1.27$. At $T=0.200$: $r_{D^2,50}=2.69 / 2.77 / 2.25$, $r_{D^2,80}=4.23 / 4.09 / 3.96$.
5. **Thermal NVT-MD cross-check (`T=0.140, N=1000`, 80,000 BAOAB steps):** Captured 64 thermal elementary crossings (`E_med=0.041` over all 64; 25 dumped fields with $E_{\mathrm{med}}=0.034$, IQR $0.02\text{–}0.13$): $r_{D^2,50}=1.91, r_{D^2,80}=3.34, r_{D^2,\mathrm{rms}}=2.98, r_{\mathrm{PR}}=3.65, r_{\mathrm{cross}}(1.5)=1.25$. Because unbiased 80k-step MD at $T=0.140$ only accesses ultra-low barriers ($E<1.5$, none in $[1.5,3.5]$), the larger $r_{D^2,80}$ reflects the expected low-$E$ extension (comparable to ASEER's lowest-20% $E$ slice at $T=0.140$, $r_{D^2,80}=3.05$), while the dipole-excess crossover $r_{\mathrm{cross}}(1.5)=1.25$ remains identical to ASEER! (Note Fig. 3b compares un-matched energies $E_{\mathrm{med}}=0.034$ vs $2.02$.)
6. **Strings & cascades (Fig. 2c):** Elementary string events ($n_p\ge 1$) have virtually identical core radii to non-string events ($T=0.028$: $r_{D^2,80}=1.34$ vs $1.41$, $r_{\mathrm{PR}}=1.10$ vs $1.09$). Multi-barrier splits occur in $0\text{–}52.6\%$ of ASEER pushes (highest at warm $T=0.200$, dropping to $8.8\text{–}11.9\%$ at $T\le 0.050$, and $0.0\%$ at $T=0.039$ explaining the gap at $1/T=25.6$ in Fig. 2c).

---

## 5. Figures & Files

- `figures/fig1_core_vs_xi_pts.png`: (a) All 7 core radii vs published $\xi_{\mathrm{PTS}}(T)$; (b) log-log scaling $\alpha$ vs $\alpha=0,1$; (c) energy stratification ($E_{\min}$ proxy, fixed $E$, $E_a^{\mathrm{Arrh}}$); (d) $N=1000,2000,4000$ finite-size overlay.
- `figures/fig2_radial_decomposition.png`: (a) $|\mathbf{dr}(r)|/|\mathbf{dr}(0)|$ vs periodic Fourier Eshelby dipole $g_{\mathrm{per}}(r)$; (b) $D^2_{\min}(r)/D^2_{\min}(0)$ vs linear dipole $D^2_{\min,\mathrm{dip}}(r)$; (c) non-string, string, saddle, and cascade-split comparison; (d) $\delta(E,T)$ vs $E^{1/3}$ ($\beta=0.332$ for `neb_conv=1, E<15`; single `ev_id=15` `neb_conv=0` outlier visible at $E=101$).
- `figures/fig3_controls_and_3d.png`: (a) $N=1000/2000/4000$ overlay; (b) `thermal_md` ($E_{\mathrm{med}}=0.034$) vs `ASEER` ($E_{\mathrm{med}}=2.02$) at $T=0.140$; (c) `d2max` vs `drmax` core-center invariance.
- Code & data: `exc_core.cpp`, `analyze_exc_core.py`, `make_figures_and_tables.py`, `data/{ssv2d_xi_pts_1805.json, ssv2d_summary.json, ssv2d_fields.csv, scaling_fits.json, sens_summary.json, sens_fields.csv, ssv2d_rc13_summary.json, ssv2d_rc18_summary.json, *_equil.csv}`.

## 6. Reproduction Command

```bash
export TMPDIR=./.tmp/exc-core OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
mkdir -p ./.tmp/exc-core/prod
g++ -O3 -std=c++17 -Wall -Wextra -DDIM=2 submission/PC-009295/exc_core.cpp -o ./.tmp/exc-core/exc_core_2d
g++ -O3 -std=c++17 -Wall -Wextra -DDIM=3 submission/PC-009295/exc_core.cpp -o ./.tmp/exc-core/exc_core_3d
./.tmp/exc-core/exc_core_2d --mode selftest
./.tmp/exc-core/exc_core_3d --mode selftest
# Main SSV2D N=1000 sweep (run each T with eq/gap/seed):
#   0.200:4000:3000:101, 0.140:5000:3500:102, 0.101:6000:4000:103, 0.070:10000:6000:104,
#   0.050:14000:8000:105, 0.039:18000:10000:106, 0.035:20000:12000:107, 0.028:25000:15000:108
./.tmp/exc-core/exc_core_2d --N 1000 --T 0.028 --n_cfgs 3 --eq_sweeps 25000 --prod_gap 15000 \
  --max_pushes 15 --k_spring 120 --dr_step 0.025 --dr_max_push 1.05 --push_ftol 5e-5 --push_max_iter 450 \
  --n_neb 11 --neb_ftol 8e-4 --neb_max_iter 500 --n_dipoles 6 --dump_limit 40 --seed 108 \
  --out ./.tmp/exc-core/prod/s1_ssv2d_N1000_T0.028
# Controls: s2_eq80k_ssv2d_N1000_T0.028 (eq=80000,n=2), s2_ssv2d_N1000_T0.140_x (n=1),
#   s2_ssv2d_N2000_T0.070/0.035 (N=2000), s2_ssv2d_N4000_T0.035 (N=4000),
#   sens_k60_dr015_T0.070, sens_k200_neb17_T0.070, s2_thmd_N1000_T0.140 (max_pushes=0,thermal_md_steps=80000)
python3 submission/PC-009295/analyze_exc_core.py --dim 2 --rho 1.01 --rcut_fl 1.5 \
  --prefixes ./.tmp/exc-core/prod/s1_ssv2d_N1000_T0.{200,140,101,070,050,039,035,028} \
             ./.tmp/exc-core/prod/s2_ssv2d_N1000_T0.140_x ./.tmp/exc-core/prod/s2_eq80k_ssv2d_N1000_T0.028 \
             ./.tmp/exc-core/prod/s2_ssv2d_N2000_T0.{070,035} ./.tmp/exc-core/prod/s2_ssv2d_N4000_T0.035 \
             ./.tmp/exc-core/prod/s2_thmd_N1000_T0.140 \
  --out_json submission/PC-009295/data/ssv2d_summary.json --out_csv submission/PC-009295/data/ssv2d_fields.csv
python3 submission/PC-009295/make_figures_and_tables.py \
  --s2d_json submission/PC-009295/data/ssv2d_summary.json \
  --s2d_csv submission/PC-009295/data/ssv2d_fields.csv --out_dir submission/PC-009295/figures
```
*(Full raw particle dumps are in `./.tmp/exc-core/prod/`; compact outputs and `ssv2d_fields.csv` are in `submission/PC-009295/data/`.)*

## 7. Honest Limitations & Weakest Step
1. **No 3D production table (`SSV3D`):** `exc_core_3d` passes all selftests (`force FD 3.9e-8`, `cell=Verlet=direct 2.0e-13`, `swap dE 7.3e-15`), but took $>15\,\mathrm{s/push}$ at $N=1500$, exceeding the time budget; thus the verdict is `partial` scoped to **SSV2D** ($d=2$).
2. **Modest config counts & warm-$T$ barrier sampling:** $N=1000$ uses $n_c=3\text{–}5$ configs/$T$ ($n_e=14\text{–}34$ elem. non-string), $N=2000,4000$ use $n_c=1$ ($n_e=6\text{–}8$ incl. strings). At $T=0.200$, ASEER sampled mostly soft barriers ($E_{\mathrm{med}}=0.05$), so the strictly supercooled test relies primarily on $T=0.101\to 0.028$ (where $E_{\mathrm{med}}=2.19\to 3.39$ and $\xi_{\mathrm{PTS}}^{\mathrm{th}}$ grows $2.41\times$, still giving $\alpha\in[-0.284,-0.082]$).
3. **Thermal-MD energy window:** Unbiased 80k-step MD at $T=0.140$ only accesses low barriers ($E_{\mathrm{med}}=0.034$), confirming core localization against the dipole baseline (`r_cross=1.25`) but not matching ASEER at $E\sim E_a(T)$.
4. **NEB convergence & outlier:** 214/279 (76.7%) single-peak events reach `neb_conv=1` (`neb_fmax<8e-4`), 265/279 (95.0%) pass saddle-to-basin verification; `ev_id=15` ($E=101.37$) is the sole `single_peak==1, E>10` outlier in `ssv2d_fields.csv` (the other 23 `E>10` rows have `single_peak==0, neb_conv==0` and are excluded from `all_elem_ns`), visible in Fig. 2(d) (sensitivity table `verified_ns` matches `all_elem_ns` within $\Delta\alpha\le 0.015$).
5. **Single-barrier vs multi-barrier cooperative events:** Our result establishes that individual **elementary** activated rearrangements keep a particle-scale core ($\sim 1.0\text{–}1.6\,\bar{\sigma}$) as $\xi_{\mathrm{PTS}}$ grows to $\sim 6.5\text{–}6.9\,\bar{\sigma}$; it does **not** rule out dynamical facilitation chains of multiple sequential elementary events spanning $\xi_{\mathrm{PTS}}$ on timescale $\tau_\alpha$.
