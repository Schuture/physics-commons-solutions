# PC-003785: Boundary Bias in Simulations of Inflation from Strongly Inhomogeneous Initial Data (1+1D Spherical and 3+1D Octant Full GR)

**Verdict:** `partial` (Tier A: 1+1D spherical full-GR matched-profile boundary comparison with non-zero momentum $\Pi_0 \neq 0$, localized shear perturbations $A_0 \neq 0$, Starobinsky plateau check, and forward radial null-ray diagnostics. Tier B: 3+1D octant pure-Cartesian BSSN matched-profile comparison of `T3`, `FLRW`, and `AF` boundaries for spherical and $\ell=2$ prolate/oblate lumps at $\Pi = 0, A_{ij}^{\rm TT} = 0$ with constraint-induced longitudinal shear $A_{ij} \neq 0$. Still open: resolving sub-percent $T^3$-versus-FLRW and AF-versus-FLRW 60 e-fold threshold shifts at higher resolution, combined non-spherical $\Pi \neq 0$ and free gravitational waves $A_{ij}^{\rm TT} \neq 0$, non-quadratic potentials in 3+1D, strong-curvature trapped throats, and the periodic causal-origin question.)

---

## 1. Executive Summary

We compare **matched** inhomogeneous inflaton lumps across asymptotically flat (`AF`), asymptotically homogeneous expanding (`FLRW`), and compact/periodic (`PER_EQ` closed $S^3$ in 1+1D; Cartesian three-torus `T3` in 3+1D) spatial domains using two independent full-GR solvers: an exact isotropic-gauge constrained 1+1D spherical solver (`gr1d_iso_sph.cpp`) and a 3+1D octant pure-Cartesian BSSN solver (`tierb/bssn3d_oct.cpp`).

### Critical Correction: Matched Initial Fluctuation Profiles (Withdrawing the 9–11% AF-vs.-FLRW Attribution)

In an earlier version of this submission, `FLRW` and `PER_EQ`/`T3` initial data were constructed with an additive offset $\phi(x) = \phi_{\rm bg} + (\phi_0 - \phi_{\rm bg})\,G(x)$ while `AF` used $\phi(x) = \phi_0\,G(x)$. Because $\phi_{\rm bg} = 0.55$ (quadratic) or $0.10$ (Starobinsky), only the central value $\phi(0)=\phi_0$ matched: the lump amplitude $\Delta\phi = \phi_0 - \phi_{\rm bg}$ was smaller by $17.2\%$ ($2.644$ vs. $3.194$ for quadratic) and the core curvature $\phi''(0)$ was reduced by the same factor, equivalent to widening $\sigma$ by $\sqrt{\phi_0/(\phi_0-\phi_{\rm bg})} = 1.099$ ($+9.9\%$). That unmatched-profile error—not the exterior boundary condition—generated the previously claimed $9\text{--}11\%$ (1+1D) and $10.1\text{--}11.0\%$ (3+1D) `AF`-vs.-`FLRW` threshold shifts, the $8\text{--}10$ e-fold shear-scan gap, and the $+2.5\%$ Starobinsky shift. **We withdraw all boundary attributions based on the additive profile.**

To match the fluctuation profile across boundaries while transitioning smoothly ($C^\infty$) to $\phi_{\rm bg}$ in the exterior, both solvers now use the **peak-matched $L_p$ floor** (default $p = 4$):
$$\phi_{\rm matched}(x) = \left[(\phi_0^p - \phi_{\rm bg}^p)\,G(x)^p + \phi_{\rm bg}^p\right]^{1/p},$$
where $G(x) = e^{-r^2/\sigma^2}$ (1+1D) or $e^{-((x^2+y^2)/a^2 + z^2/c^2)}$ (3+1D) on non-periodic domains, and the unsubtracted periodic image sum $G_{\rm per}(x) = \sum_{k=-3}^{3} e^{-(x-2kL)^2/\sigma^2} / \sum_{k=-3}^{3} e^{-(2kL)^2/\sigma^2}$ on compact/periodic domains (`per_norm = 0`, avoiding artificial core steepening when $L/\sigma < 4$). This matches $\phi(0) = \phi_0$ identically, reduces to $\phi_0 G(x)$ for `AF` ($\phi_{\rm bg} = 0$) and to constant $\phi_{\rm bg}$ for homogeneous FLRW ($\phi_0 = \phi_{\rm bg}$), and matches the core lump profile and curvature $\phi''(0)$ to $O((\phi_{\rm bg}/\phi_0)^4) = 8.8\times 10^{-4}$ (quadratic) and $6.8\times 10^{-5}$ (Starobinsky), transitioning smoothly to $\phi_{\rm bg}$ around $r_{\rm match} \approx 1.33\,\sigma$. We also verify sensitivity against the un-normalized floor $(g^4 + \phi_{\rm bg}^4)^{1/4}$ (`lp_raw`), higher exponents $p = 6, 8$, and legacy additive $p = 1$.

### Core Quantitative Findings with Matched Profiles ($G=c=1$, $L_{\rm infl} = \sqrt{3/(8\pi V(\phi_0))} = 1$)

1. **1+1D spherical 60 e-fold thresholds with $\Pi_0 \neq 0$ ($V = \frac12 m^2\phi^2$, $\phi_0 = \phi_{65} = 3.194185$, $m = 0.152966$):**
   - **Profile-matching audit at $\Pi_0 = 0$ (`profile_sensitivity.csv`):** Using `stop_on_infl=1`, $\sigma_{\rm prop}^{(60)}$ is `4.9652` (`AF`), `4.9559` (`FLRW` un-normalized $(g^4+0.55^4)^{1/4}$, `-0.19%`), `4.9699` (`FLRW` peak-matched $L_4$, `+0.09%`), `4.9605` (`FLRW` $L_6$, `-0.09%`), `4.9559` (`FLRW` $L_8$, `-0.19%`), and `4.9793` (`PER_EQ` $L=12$, $L_4$, `+0.28%`), compared to legacy unmatched additive `FLRW` at `4.5270` (`-8.83%`). At fixed late time $t = 4.0$ (`nr = 900`, where $N_{\rm extrap}$ has plateaued), `AF = 5.0590`, `FLRW` ($L_4$) = `5.0496` (`-0.19%`), `FLRW` ($L_6, L_8$) = `5.0543` (`-0.09%`), `FLRW` (`lp_raw`) = `5.0379` (`-0.42%`), and `PER_EQ` ($L=12$, $L_4$) = `5.0684` (`+0.19%`).
   - **Momentum scan $\Pi_0 \in [-0.15, +0.30]$ (`pi_thresholds.csv`):** Across `AF`, matched `FLRW` ($\phi_{\rm bg} = 0.55$), and `PER_EQ` ($L = 12$), $\sigma_{\rm prop}^{(60)}$ agrees to **$\le 0.74\%$** (`-0.15`: `6.414 / 6.367 / 6.388`; `0`: `4.961 / 4.977 / 4.978`; `+0.15`: `4.148 / 4.164 / 4.143`; `+0.30`: `3.602 / 3.602 / 3.605`), and the amplitude threshold $\phi_0^{(60)}$ at $\sigma = 4.0$ matches across `AF` and `FLRW` to $\le 0.018$ (`3.445 / 3.428` at `-0.15`; `3.269 / 3.264` at `0`; identical `3.205` at `+0.15`, `3.152` at `+0.30`, and `3.580` at `-0.30`). At strong inward momentum $\Pi_0 = -0.30$, `sig_60` at `nr = 450` is affected by isotropic-shift compression ($r_H < \Delta r/2$); refining `nr = 600 -> 1200 -> 2400` at $\sigma = 12.5, t = 2.0$ reduces the `FLRW - AF` gap from `+1.43` to `+0.17` e-folds (`60.142` vs. `60.313`).
   - **Inflation onset threshold $\sigma_{\rm prop}^{\rm infl}$:** A resolution audit at $\Pi_0 = 0$ (`nr = 450, 900, 1800`) reveals that the apparent `+4%` `AF/FLRW` and `-14%` `PER_EQ/FLRW` onset shifts at `nr = 450` were driven by unequal $\Delta r$ (`rmax = 25` vs. `12`) and isotropic-shift compression; at matched grid spacing ($\Delta r \approx 0.013$, `nr = 1800` for `AF`/`FLRW` vs. `nr = 900` for `PER_EQ`), all three agree within $\sim 1\%$ (`AF = 1.759`, `FLRW = 1.778`, `PER_EQ = 1.778`). Accordingly, we do **not** claim a resolved boundary shift in $\sigma_{\rm prop}^{\rm infl}$.
   - **Finite-volume box-size scan ($\sigma = 3.0$, $\Delta r = 0.04$):** Matched `PER_EQ` converges smoothly to `FLRW` as $L$ increases (`phi_bg = 0.9`, $\Pi_0 = 0$: `51.325` at $L=6 \to 51.508$ at $L=15$ vs. `FLRW 51.441`; `phi_bg = 0.55`, $\Pi_0 = +0.15$: `53.766` at $L=10 \to 54.255$ at $L=30$ vs. `FLRW 54.057`).
2. **1+1D independent shear family $A^r{}_r \neq 0$ (York-scaled fixed-$K$ CTTK):**
   - Redoing the original $\sigma = 2.5, \epsilon = 0.05$ scan (`shear_scan.csv`, `nr = 450`) with matched $L_4$ profiles collapses the previous $8\text{--}10$ e-fold `AF`-vs.-`FLRW` gap to **$0.02\text{--}0.23$ e-folds** (`AF`: `43.43–45.08`; `FLRW`: `43.47–45.00`; `PER_EQ`: `44.78–46.80`). Grid refinement (`nr = 450 -> 900 -> 1800`) eliminates the coarse-grid `AF` black-hole flag at $A_0 \ge +0.30$ and shows that $\sigma = 2.5$ is unconverged in $N_{\rm extrap}$ due to $r_H < \Delta r/2$ compression.
   - A well-resolved matched shear scan at $\sigma = 4.0, \epsilon = 0.02, A_0 \in [-0.50, +0.50]$ (`shear_scan_sig4.csv`, fixed $t = 2.0$, `nr = 450, 900`, `t0_H_l2 <= 2.7e-5`, `max_H_l2 <= 6.7e-4`, `bh = False` throughout) confirms that all three domains lie on a single curve within **`0.06–0.17` e-folds** at matched $\sigma_{\rm prop}$ (at $\sigma_{\rm prop} = 4.50$: `AF = 59.07`, `FLRW = 59.14`, `PER_EQ = 59.24`).
3. **1+1D Starobinsky plateau check ($\phi_0 = \phi_{65} = 1.099465$, $\phi_{\rm bg} = 0.1$, $N_{\rm bg} = 0.184$):**
   - At fixed late time $t = 4.0$ (`stop_on_infl = 0`, verified plateaued against $t = 6.0$ to `0.004` e-folds—removing premature stopping at $t \approx 0.64\text{--}0.77$), `AF` and matched `FLRW` ($L_4$) give **identical** 60 e-fold thresholds to four digits: $\sigma_{\rm prop}^{(60)} = 7.5586$ (`AF`) vs. $7.5586$ (`FLRW`, **`0.00%` shift**), compared to `7.2070` (`-4.65%`) for legacy additive `FLRW`. Closed `PER_EQ` ($L_4$, `per_norm=0`) gives `7.5039` at $L=10$ (`-0.72%`) and `7.5664` at $L=20$ (`+0.10%`). At fixed $\sigma = 2.5, t = 4.0$ (`starobinsky_scan.csv`), `AF` and `FLRW` agree to $\le 0.06$ e-folds across $\Pi_0 \in \{-0.20, 0, +0.20\}$ (`25.929 / 25.866`, `33.297 / 33.297`, `43.432 / 43.437`).
4. **3+1D octant $\ell=2$ lumps (`Tier B Addendum` below):**
   - With matched $L_4$ profiles, the previous $+10.1\text{--}11.0\%$ `AF`-vs.-`FLRW` threshold shift collapses to **sub-percent** across all three shapes (oblate, spherical, prolate), matching `T3` ($L=14$) as well; see the Tier B Addendum and `tierb/tierb_summary.md` for full $n = 32, 48$ tables.
5. **Forward null-ray diagnostics (limited observation; causal-origin question remains open):**
   - Unchanged qualitative conclusions: `AF_strong_sig077_eps045` fails to confirm inflation (`bh=True`), `AF_strong_sig15_eps022` does not converge in $N_{\rm extrap}$ across `nr = 600..9600` (`45.72 -> 53.72 < 60`) and peaks at the origin itself, and matched sheared off-center high-curvature shells (`A0 = -0.80`, $|{}^{(3)}R|_{\rm peak} = 1.02\text{--}1.50$ at $r \approx 2.5$) remain causally disconnected from the inflating origin (`hc_in = hcb_in = False` across `nr = 450, 900, 1800` in all three domains). The periodic causal-origin question remains **still open**.

**Physical interpretation:** Because the 60 e-fold threshold already requires a lump several inflationary Hubble lengths wide ($\sigma_{\rm prop}^{(60)} \approx 5.0\,L_{\rm infl}$ for quadratic, $7.56\,L_{\rm infl}$ for Starobinsky; $R_{\rm vol}^{(60)} \approx 5.05\text{--}5.71\,L_{\rm infl}$ for $\ell=2$), matching the core fluctuation profile places the exterior boundary transition ($r_{\rm match} \approx 1.33\,\sigma$) outside the causal past of the inflating center during slow-roll onset (`bdry_hit = False`), leaving only **sub-percent** boundary/topology shifts (unresolved at current resolutions) in the single-lump regimes tested here.

---

## 2. Exact Formulation and Numerical Method

### 2.1 Isotropic-Gauge Constrained Spherical Full GR
In spherical symmetry, every spatial 3-metric is globally conformally flat without approximation:
$$ds^2 = -\alpha^2 dt^2 + e^{4\zeta}\left[(dr + \beta^r dt)^2 + f(r)^2 d\Omega^2\right],$$
with reference geometry $f(r)=r, w=1/r, K_c=0$ for `AF`/`FLRW`, and $f(r)=R_c\sin(r/R_c), w=\cot(r/R_c)/R_c, K_c=1/R_c^2$ ($L=\pi R_c/2$) for closed $S^3$ (`PER_EQ`). Five smooth even fields $(\zeta, K, \alpha, \Phi, \Pi)$ are evolved with 4th-order centered finite differences, untapered 6th-order Kreiss–Oliger dissipation (`ko_eps = 0.05`), and classical RK4:
- $\partial_t \zeta = \beta^r \zeta' + \frac12 w\beta^r + \frac14 \alpha A_a - \frac16 \alpha K$,
- $\partial_t K = \beta^r K' - e^{-4\zeta}\!\left[\alpha'' + 2(w+\zeta')\alpha'\right] + \alpha\!\left(\frac32 A_a^2 + \frac13 K^2 + 8\pi(\Pi^2 - V)\right)$,
- $\partial_t \alpha = \beta^r \alpha' - \alpha e^{-\alpha}\!\left(K + \sqrt{24\pi\rho}\right)$ (modified `1+log` slicing, arXiv:2607.06441 Eq. 34),
- $\partial_t \Phi = \beta^r \Phi' + \alpha \Pi$,
- $\partial_t \Pi = \beta^r \Pi' + \alpha\!\left(K\Pi + e^{-4\zeta}[\Phi'' + 2(w+\zeta')\Phi'] - V'\right) + e^{-4\zeta}\alpha'\Phi'$.

At every RK4 substage, $A_a \equiv A^r{}_r$ and $\beta^r$ are solved by exact radial quadrature:
$$f^3 e^{6\zeta} A_a(r) = \int_0^r f^3 e^{6\zeta}\left(\frac23 K' - 8\pi \Pi \Phi'\right) ds, \qquad \beta^r(r) = -f(r)\int_r^{r_{\max}} \frac{3\alpha A_a}{2f}\,ds,$$
using cell-wise 4-point Gauss–Legendre quadrature with PCHIP monotone Hermite reconstruction (`integrate_Aa_gl`). The Hamiltonian constraint $\mathcal{H} = {}^{(3)}R + \frac23 K^2 - \frac32 A_a^2 - 16\pi\rho = 0$ is never enforced during evolution and acts as an independent diagnostic check alongside $\mathcal{M}_r$. Outer boundaries use even reflection at the $S^3$ equator ($L=\pi R_c/2$) for `PER_EQ` and outgoing Sommerfeld damping onto the exact evolved 0D background for `AF`/`FLRW`. Proper radius $\sigma_{\rm prop} = \int_0^\sigma \psi^2 dr$ is integrated continuously with fractional-cell interpolation at $r = \sigma$.

### 2.2 Initial Data, Matched Profiles, Potentials, and Diagnostics
- **Matched field profile (`--prof_mode lp --prof_p 4 --per_norm 0`):**
  $$\phi(r) = \left[(\phi_0^p - \phi_{\rm bg}^p)\,G(r)^p + \phi_{\rm bg}^p\right]^{1/p}, \qquad \Pi(r) = \Pi_{\rm bg} + (\Pi_0 - \Pi_{\rm bg})\,G(r),$$
  with $\Pi_{\rm bg} = 0$ across all domains so $\Pi(r)$ is identical in `AF` and `FLRW`. Options `--prof_mode lp_raw` ($((\phi_0 G)^p + \phi_{\rm bg}^p)^{1/p}$) and `--prof_mode additive` ($p=1$) are retained for sensitivity audits.
- **Potentials ($G=c=1$, $L_{\rm infl}=1$ at $\phi_0$):**
  - Quadratic $V(\phi) = \frac12 m^2\phi^2$: `quad_60` $(3.067441, 0.159287)$, `quad_65` $(3.194185, 0.152966)$, `quad_5` $(0.850890, 0.574225)$.
  - Starobinsky plateau $V(\phi) = V_0(1 - e^{-\gamma\phi})^2$, $\gamma = \sqrt{16\pi/3}$: `star_65` $\phi_0 = 1.099465$.
  - Background e-folds: `quad(0.55)` = $2.203$, `quad(0.9)` = $5.559$, `star(0.1)` = $0.184$.
- **Constraint branches (`INIT_SPLIT`) and independent shear (`INIT_SHEAR`):** Same RK4 shooting (`INIT_SPLIT`) and York-scaled fixed-$K$ Newton–Raphson Lichnerowicz–York solver (`INIT_SHEAR`, $\bar A = \psi^6 A_a$, convergence $< 10^{-10}$).
- **E-folds, inflation confirmation, and null rays:** Normal-observer proper e-folds $N_c = \int_0^t (-\frac13 \alpha K)\,dt'$, $N_{\rm extrap} = N_c + N_{\rm FLRW}(\phi_c, \Pi_c)$; radial null geodesics $dr/dt = \pm \alpha e^{-2\zeta} - \beta^r$.

---

## 3. Reproduction Commands

All Tier A (1+1D spherical) code, data, and figures are reproduced on **1 CPU core** by:
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -u run_pc003785.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -u run_causal_conv.py
```
Outputs in the submission root: `gr1d_iso_sph.cpp`, `run_pc003785.py`, `run_causal_conv.py`, `results.json`, 10 CSVs (`eps_crit_fig2.csv`, `fig9_af60.csv`, `profile_sensitivity.csv`, `pi_thresholds.csv`, `shear_scan.csv`, `shear_scan_sig4.csv`, `starobinsky_scan.csv`, `causal_connection.csv`, `causal_convergence.csv`, `convergence.csv`), and 3 figures (`fig1_boundary_thresholds.png`, `fig2_shear_and_boxsize.png`, `fig3_causal_and_convergence.png`).

Tier B (3+1D octant BSSN) scripts in `tierb/`: `run_tierb_id_audit.py` (`tierb_initial_shear_K.csv`), `run_tierb_thresh_conv.py` (`tierb_matched_profile_check.csv`, `tierb_thresh_conv_runs.csv`, `tierb_thresh_conv_summary.csv`, `results_tierb_thresh_conv.json`), `run_tierb.py` (`results_tierb.json`, `tierb_{af60,matched_Rvol3_n48,thresholds,box_t3,convergence}.csv`), and `plot_tierb_rev.py` (`fig4_3d_nonspherical_bias.png`, `fig5_3d_boxsize_and_conv.png`, `fig6_3d_thresh_convergence.png`).

---

## 4. Experiment 1: Benchmarks vs. FLRW and arXiv:2607.06441 / 2509.26470

### 4.1 Homogeneous FLRW Limits
| Config | $N_c$ | $N_{\rm extrap}$ | Target $N$ | $\max\|\mathcal{H}\|_2$ | $\max\|\mathcal{M}_r\|_2$ |
|---|---:|---:|---:|---:|---:|
| `quad_60` | 4.9140 | 60.0040 | 60.0 | `5.68e-09` | `2.40e-17` |
| `quad_65` | 4.9207 | 65.0007 | 65.0 | `5.24e-09` | `1.03e-17` |
| `quad_5` | 2.6611 | 5.0011 | 5.0 | `6.90e-08` | `5.07e-17` |
| `star_65` | 4.9982 | 65.0032 | 65.0 | `1.19e-10` | `8.16e-17` |

### 4.2 Constraint Existence Limit (`eps_crit_fig2.csv`, cf. arXiv:2607.06441 Fig. 2)
| $\sigma / L_{\rm infl}$ | 0.77 | 1.00 | 1.50 | 2.00 | 3.00 | 5.00 | 10.00 |
|---|---:|---:|---:|---:|---:|---:|---:|
| $\epsilon_{\rm crit}$ | 0.96982 | 0.57500 | 0.25555 | 0.14375 | 0.06389 | 0.02300 | 0.00575 |
| $\epsilon_{\rm crit}\sigma^2$ | 0.57501 | 0.57500 | 0.57500 | 0.57500 | 0.57500 | 0.57497 | 0.57487 |

### 4.3 Weak vs. Strong Branches at $\sigma = 0.77, \epsilon = 0.45$
- **Weak branch:** $\psi_c = 1.0638$, $\sigma_{\rm prop} = 0.854$, `ever_bh=True`, `infl_confirmed=False`, $N_{\rm extrap} = 0.10$.
- **Strong branch:** $\psi_c = 2.2933$, $\sigma_{\rm prop} = 2.954$, `ever_bh=True`, `infl_confirmed=False`, $N_{\rm extrap} = 44.11$.

### 4.4 `AF` Transition vs. $\sigma_{\rm prop}$ (`fig9_af60.csv`, $\Pi_0=0, N_{\rm FLRW}=60$)
| $\sigma = \sigma_{\rm prop}$ | 1.5 | 2.0 | 2.25 | 2.5 | 3.0 | 4.0 | 5.0 | 7.0 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `infl` / `bh` | F / T | F / T | F / T | F / T | T / F | T / F | T / F | T / F |
| $N_{\rm extrap}$ | 0.274 | 37.036 | 38.439 | 41.521 | 41.207 | 52.336 | 55.453 | 58.181 |

---

## 5. Experiment 2: Matched-Profile Boundary Comparison with $\Pi_0 \neq 0$

### 5.1 Profile-Matching Sensitivity Audit at $\Pi_0 = 0$ (`profile_sensitivity.csv`)
| Profile / Domain | Formula | $\sigma_{\rm prop}^{(60)}$ (`soi=1`, $N_r=450$) | Shift vs. `AF` | $\sigma_{\rm prop}^{(60)}$ ($t=4$, $N_r=900$) | Shift vs. `AF` | $N_{\rm extrap}$ ($\sigma=4.96, t=4$) | $\max\|\mathcal{H}\|_2$ |
|---|---|---:|---:|---:|---:|---:|---:|
| `AF` | $\phi_0 G$ | 4.9652 | — | 5.0590 | — | 59.7996 | `1.16e-05` |
| `FLRW` (legacy additive, $p=1$) | $\phi_{\rm bg}+(\phi_0-\phi_{\rm bg})G$ | 4.5270 | `-8.83%` | 4.5879 | `-9.31%` | 60.7050 | `6.54e-07` |
| `FLRW` (`lp_raw`, $p=4$) | $(g^4 + \phi_{\rm bg}^4)^{1/4}$ | 4.9559 | `-0.19%` | 5.0379 | `-0.42%` | 59.8459 | `3.67e-04` |
| `FLRW` (peak-matched $L_4$) | $[(\phi_0^4-\phi_{\rm bg}^4)G^4+\phi_{\rm bg}^4]^{1/4}$ | **4.9699** | **`+0.09%`** | **5.0496** | **`-0.19%`** | 59.8200 | `3.69e-04` |
| `FLRW` (peak-matched $L_6$) | $p=6$ | 4.9605 | `-0.09%` | 5.0543 | `-0.09%` | 59.8144 | `4.30e-03` |
| `FLRW` (peak-matched $L_8$) | $p=8$ | 4.9559 | `-0.19%` | 5.0543 | `-0.09%` | 59.8144 | `1.43e-02` |
| `PER_EQ` ($L=12$, peak-$L_4$) | $p=4$, `per_norm=0` | 4.9793 | `+0.28%` | 5.0684 | `+0.19%` | 59.7859 | `7.04e-04` |

Replacing the unmatched additive profile by any matched $L_p$ floor ($p=4, 6, 8$ or un-normalized `lp_raw`) eliminates the apparent $-8.8\%$ to $-9.3\%$ `AF`-to-`FLRW` shift, reducing it to **$\le 0.4\%$** (`-0.19%` for peak-matched $L_4$ and `-0.09%` for $L_6, L_8$ at fixed $t=4.0$, where `AF = 5.0590` also agrees with the 3+1D spherical `AF` threshold `5.0540` to `0.10%`). Note that `lp_raw` shifts $\phi(0)$ upward by $+0.00070$ ($+0.026$ FLRW e-folds), accounting for its slightly lower $\sigma_{\rm prop}^{(60)}$ relative to peak-matched $L_4$.

### 5.2 Matched $\Pi_0$ Scan (`pi_thresholds.csv`, `quad_65`, peak-matched $L_4$, `per_norm=0`)
| Domain | $\Pi_0$ | $\sigma_{\rm prop}^{(60)}$ (`soi=1`) | $\phi_0^{(60)}$ ($\sigma=4$) | $N_{\rm extrap}$ ($\sigma=2.5$) | `infl`/`bh` ($\sigma=2.5$) |
|---|---:|---:|---:|---:|---|
| `AF` | -0.30 | 12.700* | 3.580 | 41.260 | F / T |
| `AF` | -0.15 | 6.414 | 3.445 | 42.270 | F / T |
| `AF` | +0.00 | 4.961 | 3.269 | 42.257 | T / T |
| `AF` | +0.15 | 4.148 | 3.205 | 43.754 | T / F |
| `AF` | +0.30 | 3.602 | 3.152 | 49.533 | T / F |
| `FLRW` | -0.30 | 13.627* | 3.580 | 42.165 | F / T |
| `FLRW` | -0.15 | 6.367 | 3.428 | 1.037 | F / T |
| `FLRW` | +0.00 | 4.977 | 3.264 | 42.205 | T / T |
| `FLRW` | +0.15 | 4.164 | 3.205 | 46.327 | T / F |
| `FLRW` | +0.30 | 3.602 | 3.152 | 51.563 | T / F |
| `PER_EQ` ($L=12$) | -0.30 | 10.248* | 3.656 | 35.439 | T / T |
| `PER_EQ` ($L=12$) | -0.15 | 6.388 | 3.363 | 39.435 | T / T |
| `PER_EQ` ($L=12$) | +0.00 | 4.978 | 3.264 | 42.433 | T / F |
| `PER_EQ` ($L=12$) | +0.15 | 4.143 | 3.205 | 48.841 | T / F |
| `PER_EQ` ($L=12$) | +0.30 | 3.605 | 3.152 | 52.188 | T / F |

*\*At $\Pi_0 = -0.30$, `sig_60` exceeds $10\,L_{\rm infl}$ (where `PER_EQ` $L=12$ is near box-filling and `AF`/`FLRW` at $N_r=450, r_{\max}\approx 60$ suffer isotropic-shift compression $r_H < \Delta r/2$). Refining $\sigma=12.5, t=2.0$ (`results.json["exp2_pim030_conv"]`) across $N_r = 600, 1200, 2400$ drives `AF` ($55.91 \to 58.94 \to 60.14$) and `FLRW` ($57.34 \to 59.58 \to 60.31$) together, shrinking their gap from `+1.43` to `+0.17` e-folds.*

Across $\Pi_0 \in [-0.15, +0.30]$, `AF`, `FLRW`, and `PER_EQ` ($L=12$) agree to **$\le 0.74\%$** in $\sigma_{\rm prop}^{(60)}$ (`fig1_boundary_thresholds.png` right), and `AF` vs. `FLRW` agree to $\le 0.018$ in $\phi_0^{(60)}$ (identical at $\Pi_0 = -0.30, +0.15, +0.30$).

### 5.3 Onset Threshold $\sigma_{\rm prop}^{\rm infl}$ Resolution Audit (`results.json["exp2_onset_resolution"]`, $\Pi_0 = 0$)
| $N_r$ | `AF` ($\Delta r$) | `FLRW` ($\Delta r$) | `PER_EQ` $L=12$ ($\Delta r$) |
|---:|---:|---:|---:|
| 450 | 2.4969 (`0.0556`) | 2.3969 (`0.0556`) | 2.0594 (`0.0267`) |
| 900 | 2.1719 (`0.0278`) | 2.0781 (`0.0278`) | 1.7781 (`0.0133`) |
| 1800 | 1.7594 (`0.0139`) | 1.7781 (`0.0139`) | 1.8031 (`0.0067`) |

The apparent onset shifts at $N_r = 450$ (`+4%` `AF/FLRW` and `-14%` `PER_EQ/FLRW`) were resolution artifacts of unequal $\Delta r$ (`rmax = 25` vs. `12`) and isotropic-shift compression near black-hole formation; at matched $\Delta r \approx 0.013$, all three domains agree within $\sim 1\%$ (`1.759` vs. `1.778` vs. `1.778`).

### 5.4 Finite-Volume Convergence: `PER_EQ` $\to$ `FLRW` (`results.json["exp2_box_size_scan"]`, $\sigma=3.0$, $\Delta r=0.04$, matched $L_4$)
| $\phi_{\rm bg}$ | $\Pi_0$ | $L=6$ | $L=8$ | $L=10$ | $L=12$ | $L=15/16$ | $L=20$ | $L=30$ | `FLRW` ($L=\infty$) | `AF` ($\phi_{\rm bg}=0$) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.55 | -0.15 | — | — | 43.566 | 43.503 | 43.455 (`16`) | 43.441 | 43.354 | 43.244 | 43.161 |
| 0.55 | +0.00 | — | — | 47.948 | 48.723 | 49.587 (`16`) | 49.584 | 49.784 | 48.961 | 47.318 |
| 0.55 | +0.15 | — | — | 53.766 | 53.854 | 54.119 (`16`) | 54.233 | 54.255 | 54.057 | 53.455 |
| 0.90 | -0.15 | 44.136 | 44.625 | 44.668 | — | 44.612 (`15`) | — | — | 44.835 | 43.161 |
| 0.90 | +0.00 | 51.325 | 51.370 | 51.268 | — | 51.508 (`15`) | — | — | 51.441 | 47.318 |
| 0.90 | +0.15 | 54.299 | 54.362 | 54.376 | — | 54.480 (`15`) | — | — | 54.466 | 53.455 |

*(Note: at $\sigma = 3.0$ with `stop_on_infl=1` and $\Delta r = 0.04$, `AF` has larger shift-compression error `H_l2 = 0.16–2.04` for $\Pi_0 \le 0$; at fixed $t = 2.0, N_r = 1200$ in Sec. 8.1, `AF`, `FLRW`, and `PER_EQ` at $\sigma=3.0, \Pi_0=+0.15$ converge together to `54.583`, `54.637`, and `54.595`.)*

---

## 6. Experiment 3: Matched Independent Shear Family and Starobinsky Plateau Check

### 6.1 Matched Shear Family: Original $\sigma = 2.5, \epsilon = 0.05$ (`shear_scan.csv`) and Well-Resolved $\sigma = 4.0, \epsilon = 0.02$ (`shear_scan_sig4.csv`)
Redoing the $\sigma = 2.5, \epsilon = 0.05$ scan (`nr = 450`, $A_0 \in [-0.80, +0.80]$) with matched $L_4$ profiles completely eliminates the previous $8\text{--}10$ e-fold `AF`-vs.-`FLRW` gap: `AF` yields $N_{\rm extrap} = 43.43\text{--}45.08$ ($\sigma_{\rm prop} \in [2.71, 2.99]$), `FLRW` yields $43.47\text{--}45.00$ ($\sigma_{\rm prop} \in [2.66, 2.92]$—agreeing within $0.02\text{--}0.23$ e-folds at fixed $A_0$), and `PER_EQ` yields $44.78\text{--}46.80$ ($\sigma_{\rm prop} \in [2.65, 2.90]$). However, at marginal $\sigma = 2.5$ all three domains have $r_H < \Delta r/2$ and large late-time $\max\|\mathcal{H}\|_2 \in [0.18, 1.69]$; refining to $N_r = 900, 1800$ eliminates `AF`'s coarse-grid `bh=True` flag for $A_0 \ge +0.30$ while $N_{\rm extrap}$ continues to drift upward in all three domains.

To obtain a **cleanly converged** matched shear comparison, we run $\sigma = 4.0, \epsilon = 0.02$ (below $\epsilon_{\rm crit}(\sigma=4) = 0.0359$) at fixed $t = 2.0$ across $A_0 \in [-0.50, +0.50]$ (`nr = 450, 900`, `bh = False` throughout; `shear_scan_sig4.csv`, `fig2_shear_and_boxsize.png` left):

| Domain | $A_0$ | $\psi_c$ | $\sigma_{\rm prop}$ | $N_{\rm extrap}$ ($N_r=450$) | $N_{\rm extrap}$ ($N_r=900$) | `t0_H_l2` ($900$) | $\max\|\mathcal{H}\|_2$ ($900$) |
|---|---:|---:|---:|---:|---:|---:|---:|
| `AF` | -0.50 | 1.036 | 4.3229 | 58.3922 | 58.4462 | `1.2e-05` | `1.48e-04` |
| `AF` | -0.30 | 1.047 | 4.4123 | 58.7177 | 58.7768 | `7.4e-06` | `1.30e-04` |
| `AF` | +0.00 | 1.064 | 4.5597 | 59.2019 | 59.2712 | `9.3e-08` | `1.10e-04` |
| `AF` | +0.30 | 1.084 | 4.7253 | 59.6792 | 59.7587 | `6.9e-06` | `9.75e-05` |
| `AF` | +0.50 | 1.097 | 4.8475 | 59.9863 | 60.0808 | `1.1e-05` | `9.30e-05` |
| `FLRW` | -0.50 | 1.028 | 4.2478 | 58.1419 | 58.1957 | `2.1e-05` | `1.77e-04` |
| `FLRW` | -0.30 | 1.038 | 4.3291 | 58.4828 | 58.5269 | `1.3e-05` | `1.59e-04` |
| `FLRW` | +0.00 | 1.054 | 4.4649 | 58.9828 | 59.0222 | `1.6e-07` | `2.64e-04` |
| `FLRW` | +0.30 | 1.072 | 4.6184 | 59.4810 | 59.5157 | `1.5e-05` | `5.08e-04` |
| `FLRW` | +0.50 | 1.085 | 4.7317 | 59.8088 | 59.8435 | `2.7e-05` | `6.72e-04` |
| `PER_EQ` ($L=12$) | -0.50 | 1.016 | 4.1508 | 57.9228 | 57.9277 | `3.4e-06` | `6.45e-05` |
| `PER_EQ` ($L=12$) | -0.30 | 1.026 | 4.2284 | 58.2490 | 58.2489 | `2.1e-06` | `8.50e-05` |
| `PER_EQ` ($L=12$) | +0.00 | 1.041 | 4.3545 | 58.7345 | 58.7345 | `1.4e-08` | `1.34e-04` |
| `PER_EQ` ($L=12$) | +0.30 | 1.058 | 4.4938 | 59.2183 | 59.2183 | `2.2e-06` | `1.68e-04` |
| `PER_EQ` ($L=12$) | +0.50 | 1.070 | 4.5950 | 59.5365 | 59.5415 | `3.8e-06` | `1.94e-04` |

Interpolated at matched proper size $\sigma_{\rm prop} = 4.50$, `AF = 59.071`, `FLRW = 59.135` (`+0.064` e-folds), and `PER_EQ = 59.238` (`+0.103` vs. `FLRW`): all three boundaries agree within **`0.06–0.17` e-folds** across the entire well-resolved shear family.

### 6.2 Matched Starobinsky Plateau Check (`starobinsky_scan.csv` and `results.json["exp3_starobinsky_sig60"]`)
At fixed $\sigma = 2.5, \epsilon = 0$ evaluated at fixed late time $t = 4.0$ ($\phi_0 = 1.099465$, $\phi_{\rm bg} = 0.1$):
- $\Pi_0 = -0.20$: `AF` `25.929`, `FLRW` `25.866`, `PER_EQ` ($L=5,8,10$) `25.196, 25.609, 25.705`.
- $\Pi_0 = +0.00$: `AF` `33.297`, `FLRW` `33.297`, `PER_EQ` ($L=5,8,10$) `32.631, 33.043, 33.133`.
- $\Pi_0 = +0.20$: `AF` `43.432`, `FLRW` `43.437`, `PER_EQ` ($L=5,8,10$) `42.905, 43.232, 43.309`.

Exact late-time ($t = 4.0$, `stop_on_infl = 0`) bracketed 60 e-fold thresholds ($\Pi_0 = 0$, $\max\|\mathcal{H}\|_2 \le 1.5 \times 10^{-5}$; verified plateaued vs. $t = 6.0$ to `0.004` e-folds):
- **`AF`:** $\sigma_{\rm prop}^{(60)} = 7.5586$ (`[7.5547, 7.5625]`)
- **`FLRW` (matched $L_4$, $\phi_{\rm bg}=0.1$):** $\sigma_{\rm prop}^{(60)} = 7.5586$ (`[7.5547, 7.5625]`, **`0.00%` shift vs. `AF`**)
- **`FLRW` (legacy additive, $p=1$):** $\sigma_{\rm prop}^{(60)} = 7.2070$ (`-4.65%` unmatched-profile artifact)
- **`PER_EQ` ($L=10$, matched $L_4$, `per_norm=0`):** $\sigma_{\rm prop}^{(60)} = 7.5039$ (`-0.72%`)
- **`PER_EQ` ($L=20$, matched $L_4$, `per_norm=0`):** $\sigma_{\rm prop}^{(60)} = 7.5664$ (`+0.10%`).

*(Note: in the earlier version, `stop_on_infl = 1` halted Starobinsky runs prematurely at $t = 0.64\text{--}0.77$ while $\phi_c$ was still rolling down the plateau by $\sim 1.8$ e-folds, and `per_norm = 1` artificially steepened the `PER_EQ L=10` profile; both artifacts are now eliminated.)*

---

## 7. Experiment 4: Forward Null-Ray Causal-Connection Tests (`causal_connection.csv` & `causal_convergence.csv`)

| Case | $\sigma_{\rm prop}$ | $|{}^{(3)}R|_{\rm peak} @ r$ | $r_{\rm hc}$ | `infl`/`bh` | $N_{\rm extrap}$ | $t_{\rm final}$ | `hc_in` | `hcb_in` | `bdry_hit` |
|---|---:|---:|---:|---|---:|---:|---|---|---|
| `AF_strong_sig077_eps045` | 2.954 | `2.700 @ 0.008` | 0.442 | F / T | 48.13 | 5.000 | F | F | F |
| `AF_weak_sig077_eps045` | 0.854 | `2.699 @ 0.008` | 0.442 | F / T | 0.10 | 0.295 | F | F | F |
| `AF_strong_sig15_eps022` | 3.340 | `1.320 @ 0.008` | 0.558 | T / F | 45.72* | 1.831 | **T** | **T** | F |
| `AF_shear_sig25_A0m80` | 2.710 | `1.044 @ 2.472` | 2.583 | T / F | 43.43 | 2.104 | **F** | **F** | F |
| `FLRW_shear_sig25_A0p00` | 2.781 | `0.291 @ 0.028` | 0.000 | T / F | 44.13 | 2.346 | T | T | F |
| `FLRW_shear_sig25_A0m80` | 2.664 | `1.503 @ 2.528` | 2.917 | T / F | 43.55 | 2.227 | **F** | **F** | F |
| `PER_shear_sig25_A0m80` | 2.647 | `1.016 @ 2.493` | 2.547 | T / F | 44.63 | 2.487 | **F** | **F** | F |
| `AF_large_sig55_eps001` | 6.210 | `0.060 @ 0.033` | 0.000 | T / F | 62.71 | 0.645 | T | T | F |
| `FLRW_large_sig55_eps001` | 6.092 | `0.058 @ 0.033` | 0.000 | T / F | 62.75 | 0.578 | T | T | F |
| `PER_large_sig55_eps001` | 5.839 | `0.158 @ 0.013` | 0.000 | T / F | 61.72 | 1.223 | T | T | F |

### 7.1 Resolution Study (`causal_convergence.csv`, `run_causal_conv.py`)
- **`AF_strong_sig15_eps022` (`nr = 600..9600`):** `infl_confirmed = True`, `ever_bh = False`, and `hc_in = hcb_in = True` persist, **but $N_{\rm extrap}$ is unconverged and below 60** (`45.72 -> 46.22 -> 49.42 -> 51.92 -> 53.72`) due to isotropic-shift compression ($r_H < \Delta r/2$), and the peak sits at the origin itself in an `AF` domain. This is reported strictly as a limited diagnostic observation; the periodic causal-origin question remains **still open**.
- **Matched off-center sheared shells (`A0 = -0.80`, `nr = 450, 900, 1800`):** `hc_in = hcb_in = False` persists cleanly across all three domains and resolutions (`AF`: $43.43 \to 44.08 \to 46.78$; `FLRW`: $43.55 \to 45.03 \to 47.50$; `PER_EQ`: $44.63 \to 47.33 \to 48.69$; all three exhibit the same marginal-$\sigma=2.5$ shift compression in $N_{\rm extrap}$ while $\max\|\mathcal{H}\|_2$ drops to `1.5e-2–2.3e-2` at `nr = 1800`).

---

## 8. Experiment 5: Convergence Ladder and Domain-Size Independence

### 8.1 4-Resolution Interior Constraint Convergence ($t = 2.0$, matched $L_4$, `convergence.csv`)
| Config | $N_r$ | $\max\|\mathcal{H}\|_2$ | Order $p_{\mathcal{H}}$ | $\max\|\mathcal{M}_r\|_2$ | $N_c$ | $N_{\rm extrap}$ |
|---|---:|---:|---:|---:|---:|---:|
| `AF_quad_Pi015` | 150 / 300 / 600 / 1200 | `1.84e-1 / 3.66e-2 / 7.09e-3 / 1.19e-3` | 2.33 / 2.37 / 2.58 | `1.35e-1 .. 6.32e-3` | 1.5177 (`1200`) | `49.73 -> 53.07 -> 54.26 -> 54.58` |
| `FLRW_quad_Pi015` | 150 / 300 / 600 / 1200 | `5.64e-2 / 2.63e-2 / 1.99e-2 / 9.63e-3` | 1.10 / 0.40 / 1.05 | `3.63e-2 .. 6.17e-3` | 1.5168 (`1200`) | `52.10 -> 53.97 -> 54.53 -> 54.64` |
| `PER_quad_Pi015` | 150 / 300 / 600 / 1200 | `5.19e-2 / 5.28e-2 / 3.51e-2 / 1.33e-2` | -0.02 / 0.59 / 1.40 | `3.98e-2 .. 9.13e-3` | 1.5051 (`1200`) | `53.96 -> 54.49 -> 54.59 -> 54.60` |
| `FLRW_star_Pi000` | 150 / 300 / 600 / 1200 | `7.93e-3 / 1.39e-3 / 2.55e-4 / 6.78e-5` | 2.51 / 2.45 / 1.91 | `3.25e-3 .. 1.31e-5` | 1.8230 (`1200`) | `33.61 -> 33.62 -> 33.63 -> 33.63` |

At $N_r = 1200$, `AF` (`54.583`), matched `FLRW` (`54.637`), and matched `PER_EQ` (`54.595`) converge together within `0.054` e-folds. The slower $\mathcal{H}$ convergence rate in `FLRW_quad_Pi015` and `PER_quad_Pi015` ($p \approx 1.1\text{--}1.4$ on $600 \to 1200$) reflects the steeper $L_4$ floor transition elbow at $r \approx 1.33\sigma$ for $\sigma = 3.0$; at larger $\sigma \ge 4.0$ (Sec. 5.1, 6.1, 6.2), $\max\|\mathcal{H}\|_2 \le 6.7\times 10^{-4}$ with clean $p \gtrsim 2$.

### 8.2 Outer Domain-Size Independence (`results.json["exp5_domain_independence"]`, $\Delta r = 1/16, \sigma=3.0, \Pi_0=0.15$)
- `AF` (`rmax = 20, 30, 40`): `N_extrap = 51.886, 52.431, 52.940` (`H_l2 = 4.07e-2 -> 1.81e-2`, `bdry_hit = False`; $O(r_{\max}^{-3/2})$ Painlevé–Gullstrand shift-integral truncation drift, verified at fixed $t=2.0$ up to $r_{\max}=60$).
- `FLRW` (matched $L_4$, `rmax = 20, 30, 40`): `N_extrap = 53.390, 53.397, 53.644` (`H_l2 = 3.91e-2 -> 2.20e-2`, `bdry_hit = False`).

---

## 9. Limitations, Weakest Step, and Still Open

- **Scope (`partial`):** Tier A is 1+1D spherical (`PER_EQ` is $S^3$, not $T^3$); Tier B is 3+1D $\ell=2$ at $\epsilon=0, \psi=1, \Pi=0, A_{ij}^{\rm TT}=0, V=\frac12 m^2\phi^2$ with zero shift and constraint-induced longitudinal shear $A_{ij}$ and boundary-dependent $K_{\rm bg}$.
- **Profile-matching transition elbow (weakest step):** Matching a Gaussian lump to a non-zero FLRW floor via the $L_4$ norm creates a localized curvature/shear elbow around $r_{\rm match} \approx 1.33\sigma$ that demands finer grids ($n \ge 48$ in 3+1D at $t=4.0$, and $t \le 1.5\text{--}2.0$ at steep $R_{\rm vol}=3.0$) and slows 1+1D $\mathcal{H}$ convergence at small $\sigma \le 3.0$.
- **Gauge / resolution tradeoffs:** In 1+1D, isotropic-shift compression ($r_H < \Delta r/2$) prevents convergence of $N_{\rm extrap}$ at marginal widths ($\sigma \le 2.5$) and at $\Pi_0 = -0.30$ on coarse grids, and makes $\sigma_{\rm prop}^{\rm infl}$ resolution-dependent.
- **Still open:** (1) Resolving sub-percent `AF`-vs.-`FLRW` and `T3`-vs.-`FLRW` 60 e-fold threshold shifts at higher resolution and larger $L$ (and across smoother matching functions); (2) combined non-spherical $\ell \ge 2$ geometry with $\Pi \neq 0$, free gravitational waves $A_{ij}^{\rm TT} \neq 0$, non-quadratic potentials, and strong-curvature trapped throats ($\epsilon > 0$) in 3+1D; (3) evolving Csukás's (arXiv:2607.21308) nonperiodic parabolic-hyperbolic initial data; (4) answering the causal-origin question in periodic simulations traced through 60 e-folds.

---

## 10. References Opened

1. J. C. Aurrekoetxea, K. Clough, and E. A. Lim, *Cosmology using numerical relativity*, Living Rev. Relativ. **28** (2025), [arXiv:2409.01939](https://arxiv.org/abs/2409.01939).
2. A. Brady, T. W. Baumgarte, and K. Clough, *Starting inflation in asymptotically flat spacetimes*, Phys. Rev. D **114**, 064031 (2026), [arXiv:2607.06441](https://arxiv.org/abs/2607.06441).
3. T. W. Baumgarte, K. Clough, and J. T. Giblin, *Restrictions on Initial Conditions in Cosmological Scenarios and Implications for Simulations of Primordial Black Holes and Inflation*, Phys. Rev. D **112**, 123528 (2025), [arXiv:2509.26470](https://arxiv.org/abs/2509.26470).
4. K. Csukás, *Cosmological initial data without periodic boundary conditions* (2026), [arXiv:2607.21308](https://arxiv.org/abs/2607.21308).
5. C. Joana, *Beginning inflation in conformally curved spacetimes*, Phys. Rev. D (2024), [arXiv:2406.00811](https://arxiv.org/abs/2406.00811).
6. S. Shterenberg, D. Garfinkle, A. Rosenzweig, D. Shlivko, and P. J. Steinhardt, *Anti-Ultralocality and Plateau Models of Inflation* (2026), [arXiv:2608.24997](https://arxiv.org/abs/2608.24997).


---

## Tier B Addendum: 3+1D Octant Pure-Cartesian BSSN (`T^3` vs `FLRW` vs `AF`, $\ell=2$ Lumps, Matched $L_4$ Profiles)

Full standalone code, data, figures, and report are in `tierb/tierb_summary.md`:
- **Code & repro:** `tierb/bssn3d_oct.cpp`, `tierb/run_tierb_id_audit.py` (`tierb_initial_shear_K.csv`), `tierb/run_tierb_thresh_conv.py` (`tierb_matched_profile_check.csv`, `tierb_thresh_conv_{runs,summary}.csv`, `results_tierb_thresh_conv.json`), `tierb/run_tierb.py` (`results_tierb.json`, `tierb_{af60,matched_Rvol3_n48,thresholds,box_t3,convergence}.csv`), and `tierb/plot_tierb_rev.py` (`fig4`–`fig6`).
- **Initial shear and mean curvature with matched $L_4$ profiles (`tierb_initial_shear_K.csv`):** Only scalar momentum $\Pi = 0$ and free transverse-traceless shear $A_{ij}^{\rm TT} = 0$ vanish initially; non-uniform $K$ induces substantial longitudinal shear $A_{ij} = 2\partial_i\partial_j U - \frac23\delta_{ij}\nabla^2 U$ ($\max\sqrt{A_{ij}A^{ij}} \in [0.82, 1.20]$ near $R_{\rm vol}^{(60)}$, with $K_{\rm bg} = 0$ on `AF`, $-0.517$ on `FLRW`, and $-0.85$ to $-0.96$ on `T3`). Replacing the legacy additive profile by peak-matched $L_4$ aligns central shear $|A|(0)$ across `T3`, `FLRW`, and `AF` to $4\text{--}8\%$ (e.g., oblate $R=5.715$: `0.509 / 0.511 / 0.532`, vs. `0.297` legacy additive `FLRW`; prolate $R=5.474$: `0.073 / 0.084 / 0.078`, vs. `0.039` additive). All quoted 3+1D shifts include the remaining constraint-induced differences in exterior shear and $K_{\rm bg}$.
- **Profile-matching audit at $n = 32, t = 2.0$ (`tierb_matched_profile_check.csv`, `fig6` left):** At the `AF` 60 e-fold radii (`oblate 5.7147`, `spherical 5.0540`, `prolate 5.4742`), legacy additive `FLRW` lies `+0.84` to `+0.89` e-folds above `AF`, whereas un-normalized $(g^4 + 0.55^4)^{1/4}$ agrees within `+0.031` to `+0.046` e-folds (`60.149 / 60.150 / 60.140` vs. `AF 60.104 / 60.114 / 60.109`) and peak-matched $L_4$ agrees within `+0.0001` to `+0.015` e-folds (`60.119 / 60.119 / 60.110`; spherical/prolate $L_6$ within `-0.005` to `0.000`).
- **Fixed-time ($t = 4.0$), $O(\Delta x_0^4)$ origin-extrapolated 60 e-fold thresholds at $n = 48$ (`tierb_thresh_conv_summary.csv`, `fig4` right, `fig6` right):** All 9 shape $\times$ domain pairs run cleanly to $t = 4.0$ (`blew = False`, `bh = False`, `bdry_hit = False`, `al_min >= 0.925`), yielding:
  - **Oblate ($c/a = 0.5$):** `AF = 5.7147`, `FLRW = 5.7053` (**`AF/FLRW = +0.17%`**), `T3 (L=14) = 5.6651` (**`T3/FLRW = -0.70%`**) — vs. legacy additive `FLRW = 5.1499` (`+10.97%` artifact).
  - **Spherical ($c/a = 1.0$):** `AF = 5.0540`, `FLRW = 5.0512` (**`AF/FLRW = +0.06%`**, matching $n=32$ `+0.06%` and 1+1D `5.059 / 5.050`), `T3 (L=14) = 5.0464` (**`T3/FLRW = -0.10%`**, tightening from `-0.62%` at $n=32$) — vs. legacy additive `FLRW = 4.5888` (`+10.14%` artifact).
  - **Prolate ($c/a = 2.0$):** `AF = 5.4742`, `FLRW = 5.4741` (**`AF/FLRW = +0.00%`**), `T3 (L=14) = 5.4527` (**`T3/FLRW = -0.39%`**) — vs. legacy additive `FLRW = 4.9575` (`+10.42%` artifact).
  Both `AF`-vs.-`FLRW` (`0.00%` to `+0.17%`) and `T3`($L=14$)-vs.-`FLRW` (`-0.70%` to `-0.10%`) shifts are **sub-percent and unresolved** at current resolutions.
- **Matched $R_{\rm vol} = 3.0$, outer $L$-independence, and constraint convergence (`run_tierb.py`, `fig4` left, `fig5`):** At $R_{\rm vol} = 3.0, n = 48, t = 1.5$, spherical (`AF 52.883`, `FLRW 52.893`, `T3 52.983`) and prolate (`AF 51.823`, `FLRW 51.849`, `T3 51.958`) agree within `0.011–0.026` e-folds between `AF` and `FLRW` (eliminating the old ~1.7–1.8 e-fold gap; steep oblate $R_{\rm vol}=3.0$ blows up at the $z$-axis $L_4$ elbow before $t=1.5$ on `FLRW`/`T3`). Outer $L = 20, 24, 32$ spread for prolate $R_{\rm vol}=3.0$ is `0.0003` e-folds (`FLRW`) and `0.0002` e-folds (`AF`, `bdry=False`). Spherical $R_{\rm vol}^{(60)}$ constraint convergence ($n = 32 \to 48$) achieves $p_{\mathcal{H}} = 2.47$ (`AF`), $2.84$ (`FLRW`), and $2.54$ (`T3`).
