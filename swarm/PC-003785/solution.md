# PC-003785: Boundary Bias and Causal Origin of Inflation from Strongly Inhomogeneous Initial Data (1+1D Spherical Full GR)

**Draft verdict:** `partial` (Tier A: exact 1+1D spherical full-GR matched boundary comparison with non-zero momentum $\Pi_0 \neq 0$, independent shear $A^r{}_r \neq 0$, plateau-potential check, and forward radial null-ray causal-connection tests. Non-spherical $\ell \ge 2$ modes, gravitational waves / Weyl curvature $A_{ij}^{\rm TT}$, and true Cartesian three-torus $T^3$ periodicity remain open.)

---

## 1. Executive Summary

We construct a stable, exact isotropic-gauge constrained 1+1D spherical full-GR solver (`gr1d_iso_sph.cpp`) that compares **matched** Gaussian inflaton fluctuations across three spatial boundary conditions:
1. **Asymptotically flat (`AF`):** $\phi_{\rm bg} = 0$, $K_{\rm bg} = 0$, Robin/Sommerfeld outer boundary (reproducing Brady, Baumgarte & Clough, arXiv:2607.06441).
2. **Asymptotically homogeneous expanding FLRW (`FLRW`):** non-inflating background ($\phi_{\rm bg} = 0.55$, $N_{\rm bg} = 2.203$ for $V = \frac12 m^2\phi^2$; $\phi_{\rm bg} = 0.1$, $N_{\rm bg} = 0.184$ for Starobinsky), with an exact 0D FLRW ODE evolved alongside the grid.
3. **Closed reflective $S^3$ equator (`PER_EQ`):** compact positive-curvature reference 3-sphere ($f(r) = R_c\sin(r/R_c)$, $K_c = 1/R_c^2$, reflective equator at $L = \pi R_c / 2$, symmetric-image Gaussian profile) serving as a finite-volume spherical analogue of repeating boundaries (distinct from a flat $T^3$ torus).

**Core quantitative findings (geometrized units $G=c=1$, $L_{\rm infl} = \sqrt{3/(8\pi V(\phi_0))} = 1$):**

1. **Exact boundary-condition shift with non-zero momentum $\Pi_0$ ($V = \frac12 m^2\phi^2$, $\phi_0 = \phi_{65} = 3.194185$, $m = 0.152966$):**
   - Replacing `AF` by `FLRW` ($\phi_{\rm bg} = 0.55$) **lowers** the minimum proper radius for sustained inflation onset ($\sigma_{\rm prop}^{\rm infl}$) by $16\%$–$22\%$ ($2.500 \to 2.056$ at $\Pi_0 = 0$; $3.472 \to 2.722$ at $\Pi_0 = -0.30$; $2.056 \to 1.722$ at $\Pi_0 = +0.30$), **lowers** the exact 60 e-fold threshold ($\sigma_{\rm prop}^{(60)}$) by $9\%$–$11\%$ for $\Pi_0 \ge -0.15$ ($4.972 \to 4.528$ at $\Pi_0 = 0$; $6.409 \to 5.794$ at $\Pi_0 = -0.15$; $3.639 \to 3.250$ at $\Pi_0 = +0.30$; and $>12.5 \to 9.321$ at $\Pi_0 = -0.30$), and **lowers** the required central amplitude $\phi_0^{(60)}$ at fixed $\sigma = 4.0$ by $0.033$–$0.153$ ($3.273 \to 3.229$ at $\Pi_0 = 0$; $3.448 \to 3.295$ at $\Pi_0 = -0.15$; $3.152 \to 3.109$ at $\Pi_0 = +0.30$).
   - Replacing `FLRW` by compact `PER_EQ` ($L = 12.0$, $\phi_{\rm bg} = 0.55$) further **lowers** $\sigma_{\rm prop}^{\rm infl}$ by $13\%$–$19\%$ ($2.056 \to 1.773$ at $\Pi_0 = 0$; $2.722 \to 2.200$ at $\Pi_0 = -0.30$), yet leaves $\sigma_{\rm prop}^{(60)}$ and $\phi_0^{(60)}$ nearly identical to `FLRW` for $\Pi_0 \ge -0.15$ ($4.528 \to 4.547$ at $\Pi_0 = 0$; $3.778 \to 3.760$ at $\Pi_0 = +0.15$; $3.250 \to 3.280$ at $\Pi_0 = +0.30$; $\phi_0^{(60)}$ matches to $\le 0.011$). At the marginal benchmark $\sigma = 2.5$, inward momentum $\Pi_0 = -0.15$ collapses to a black hole in `AF` ($N_{\rm extrap} = 42.27$, `ever_bh=True`) but inflates in both `FLRW` ($42.76$) and `PER_EQ` ($43.60$); $\Pi_0 = -0.30$ collapses in both `AF` and `FLRW` yet confirms inflation in `PER_EQ` ($40.04$, though with a black hole `ever_bh=True`).
   - Thus, the **largest systematic shift** in the 60 e-fold threshold comes from asymptotic vacuum (`AF`) versus expanding background (`FLRW`), whereas finite-volume periodicity (`PER_EQ` at $L = 12$) mainly biases *near-threshold inflation onset* (and strong inward momentum $\Pi_0 = -0.30$). At fixed $\sigma = 3.0$, `PER_EQ` converges smoothly to `FLRW` as $L \to \infty$: at $\phi_{\rm bg} = 0.55, \Pi_0 = -0.15$, $N_{\rm extrap}$ moves from $47.673$ ($L=10$) and $48.045$ ($L=12$) to $48.947$ ($L=30$) versus `FLRW` $48.924$ ($0.023$ e-fold difference); at $\phi_{\rm bg} = 0.9, \Pi_0 = -0.15$, from $52.122$ ($L=6$) to $53.231$ ($L=15$) versus `FLRW` $53.165$.
2. **Independent shear $A^r{}_r \neq 0$ (York-scaled fixed-$K$ CTTK family, $\epsilon = 0.05, \sigma = 2.5, \Pi_0 = 0$):** Adding a strictly $\psi$-independent localized shear-generating perturbation $\Delta K_{\rm sh}(r) = 3 A_0 x^2(1-x^2)e^{-x^2}$ (tapered by $\cos^2(\pi r/2L)$ on $S^3$) and solving the exact coupled York-scaled Lichnerowicz–York constraint ($\bar A = \psi^6 A_a$, `t0_H_l2` $\le 2.29 \times 10^{-4}$, exact $p=2.00$ convergence) keeps $\sigma_{\rm prop}$ within $[2.71, 3.21]$ across $A_0 \in [-0.80, +0.80]$. At matched $\sigma_{\rm prop} \approx 2.77\text{--}2.99$, **`AF` trails `FLRW` and `PER_EQ` by $8\text{--}10$ e-folds** ($43.43\text{--}45.08$ vs. $52.11\text{--}53.70$ and $52.31\text{--}54.88$), `PER_EQ` exceeds `FLRW` by $+0.12\text{--}+1.89$ e-folds, and $A_0 \ge +0.30$ triggers a black hole in `AF` (`bh=True`) while `FLRW` and `PER_EQ` stay completely BH-free (`H_l2 <= 2.61e-2`).
3. **Starobinsky plateau check ($\phi_0 = \phi_{65} = 1.099465$, $\phi_{\rm bg} = 0.1$, $N_{\rm bg} = 0.184$):** For $\Pi_0 = 0$, the exact 60 e-fold threshold shifts in the **opposite direction** at small $S^3$ radius: $\sigma_{\rm prop}^{(60)} = 6.395$ (`AF`), $6.238$ (`FLRW`), $7.533$ (`PER_EQ`, $L=10$, where positive curvature $3K_c/(8\pi)$ removes $\sim 21\%$ of $V(\phi_{\rm bg})$ and the compact cosine/image tail steepens $\phi'$), and converges back to $6.200$ at $L = 20$ (`FLRW` matched to $0.038$).
4. **Causal-connection test (forward radial null rays):**
   - For the strongly curved origin-peaked `sigma=0.77, eps=0.45` initial data ($|{}^{(3)}R|_{\rm peak} = 2.70$ at $r = 0.0083$, $r_{\rm hc} = 0.442$), **neither** the weak branch (`ever_bh=True`, $N_{\rm extrap} = 0.10$) nor the strong branch (`ever_bh=True`, `infl_confirmed=False`, $N_{\rm extrap} = 48.13$) yields a confirmed inflating region (`hc_in=False`, `hcb_in=False`). By contrast, a *moderately* strongly curved strong-branch lump (`sigma=1.5, eps=0.22`, $|{}^{(3)}R|_{\rm peak} = 1.320$, $r_{\rm hc} = 0.558$) **does** confirm inflation (`infl=True, bh=False, N_extrap=45.72, hc_in=True, hcb_in=True`).
   - For sheared `sigma=2.5, eps=0.05, A0=-0.80` runs (which create a genuinely high-curvature off-center shell $|{}^{(3)}R|_{\rm peak} = 1.044$ `AF` and $1.194$ `FLRW` at $r = 2.42\text{--}2.47$, $r_{\rm hc} = 2.58\text{--}2.69$; and $0.813$ at $r = 2.31$ on `PER_EQ`), the inflating core at $r=0$ confirms inflation (`N_extrap = 43.43` `AF`, `52.23` `FLRW`, `52.28` `PER_EQ`) **before** any ingoing null ray from the peak or $r_{\rm hc}$ shell reaches the inflating horizon (`hc_in = False` in all three domains; `hcb_in = False` in `AF` and `FLRW`).
   - Weak, broad curvature profiles ($|{}^{(3)}R|_{\rm peak} \le 0.291$) inflate directly around their origin peak (`hc_in = True`).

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

*(Implementation note vs. unregularized BSSN: an initial standard spherical BSSN prototype using $(a, A_a, D_r)$ exhibited an exact $r=0$ conical-defect Jacobian instability, $\max\mathrm{Re}(\lambda) = +31.75$ at $\Delta r = 0.2$, regardless of momentum-constraint substitution, and was discarded in favor of this exact isotropic-gauge constrained formulation, whose linearized origin spectrum is purely imaginary to machine precision, $\max\mathrm{Re}(\lambda) = +3.72 \times 10^{-15}$.)*

At every RK4 substage, the traceless extrinsic curvature component $A_a \equiv A^r{}_r$ (with $A^i{}_j = \mathrm{diag}(A_a, -A_a/2, -A_a/2)$) and isotropic-preserving shift $\beta^r$ are solved exactly by radial quadrature:
$$f^3 e^{6\zeta} A_a(r) = \int_0^r f^3 e^{6\zeta}\left(\frac23 K' - 8\pi \Pi \Phi'\right) ds, \qquad \beta^r(r) = -f(r)\int_r^{r_{\max}} \frac{3\alpha A_a}{2f}\,ds.$$
*(Sign check relative to arXiv:2607.06441: for $\Pi = +n^\mu\partial_\mu\Phi$ and $K_{ij} = -\frac12 \mathcal{L}_n\gamma_{ij}$, the standard ADM momentum density is $S_r = -\Pi\partial_r\Phi$ and $D_j A^j{}_r - \frac23 D_r K = 8\pi S_r = -8\pi\Pi\partial_r\Phi$, verified by the positive outward energy flux of a flat-space right-moving wave. In arXiv:2607.06441, Eqs. (2)+(4) consistently pair $S_i = +\Pi D_i\phi$ with $-8\pi S^i$, whereas Eq. (8) flips the sign of $8\pi S^i$ relative to Eq. (2) — immaterial for their $\Pi=0$ evolutions.)*

To prevent Runge overshoots when $e^{6\zeta}$ steepens near $r=0$ during expansion, `integrate_Aa_gl` evaluates the scaled recurrence $(f^3 A_a)_j = e^{-6(\zeta_j-\zeta_{j-1})}(f^3 A_a)_{j-1} + \text{cell}$ using cell-wise 4-point Gauss–Legendre quadrature with PCHIP monotone Hermite reconstruction of $\zeta(s)$ (exponentiated directly, strictly positive) and $q(s)=(f/s)^3 g(s)/s$. The Hamiltonian constraint $\mathcal{H} = {}^{(3)}R + \frac23 K^2 - \frac32 A_a^2 - 16\pi\rho = 0$ is **never** enforced during evolution and therefore acts as an independent diagnostic check alongside the finite-difference momentum constraint $\mathcal{M}_r$. Outer boundaries use even-parity reflection at the $S^3$ equator ($L=\pi R_c/2$) for `PER_EQ` (which smoothly permits a non-zero even equatorial shear $A_a(L)$ and odd $\beta^r$ satisfying $\beta^r(L)=0$ and $(\beta^r)'(L) = \frac32\alpha(L)A_a(L)$), and outgoing Sommerfeld damping onto the exact evolved 0D background (`bg`) for `AF`/`FLRW`.

### 2.2 Initial Data, Potentials, Diagnostics, and Null Rays
- **Potentials ($G=c=1$, $L_{\rm infl}=1$ at $\phi_0$):**
  - Quadratic: $V(\phi) = \frac12 m^2\phi^2$, calibrated to exact FLRW e-folds `quad_60`: $(\phi_0, m) = (3.067441, 0.159287)$, `quad_65`: $(3.194185, 0.152966)$, `quad_5`: $(0.850890, 0.574225)$.
  - Starobinsky plateau: $V(\phi) = V_0 (1 - e^{-\gamma\phi})^2$, $\gamma = \sqrt{16\pi/3}$, $V_0$ scaled so $V(\phi_0) = 3/(8\pi)$; `star_65`: $\phi_0 = 1.099465$.
  - Background e-folds: `quad(0.55)` = $2.203$, `quad(0.9)` = $5.559$, `star(0.1)` = $0.184$. (Closed `PER_EQ` requires $V(\phi_{\rm bg}) \ge 3 K_c/(8\pi)$ for a homogeneous equator with $\psi=1$, which motivated $\phi_{\rm bg}=0.55, L \ge 10.0$ for `quad_65`.)
- **Constraint branches (`INIT_SPLIT`) and independent shear (`INIT_SHEAR`):**
  - `INIT_SPLIT` replicates the $\epsilon$-split Hamiltonian constraint of arXiv:2607.06441 / 2509.26470 (with $\epsilon(V - V_{\rm bg})$ for `FLRW`/`PER_EQ` and $\Lambda_{\rm per}$ balancing the spatial average on $S^3$), solved by RK4 shooting to locate weak-field and strong-field roots of $\psi_c$, followed by self-consistent $(K, A_a)$ iteration.
  - `INIT_SHEAR` builds on the converged `INIT_SPLIT` baseline ($A_0=0$ reproduces `INIT_SPLIT` identically) by adding a strictly $\psi$-independent localized perturbation $\Delta K_{\rm sh}(r) = 3 A_0 x^2(1-x^2)e^{-x^2}$ ($x=r/\sigma$, multiplied by $\cos^2(\pi r / 2L)$ on $S^3$ so $\Delta K_{\rm sh}(L)=\Delta K_{\rm sh}'(L)=0$) to a fixed trace $K(r)$. It then iterates the exact momentum constraint with **York conformal scaling** $\bar A \equiv \psi^6 A_a$ and the tridiagonal Newton–Raphson Lichnerowicz–York BVP solver `solve_ly_newton` ($\psi'' + 2w\psi' - \frac34 K_c\psi - \psi^5 s_5 + \frac{3}{16}\bar A^2 \psi^{-7} + \pi\psi\phi'^2 = 0$, strictly diagonally dominant since $\partial_\psi(\bar A^2\psi^{-7}) = -7\bar A^2\psi^{-8} < 0$). Convergence strictly requires $\max|\Delta\psi| < 10^{-10}$, $\max|\Delta\bar A| < 10^{-10}$, and final Newton residual $< 10^{-8}$ (else returning `ok=false`), and the solver exports post-`solve_constraints_step` `t0_H_l2` and `t0_M_l2`.
- **E-folds and inflation confirmation:** Normal-observer proper e-folds at the center are $N_c = \int_0^t (-\frac13 \alpha K)\,dt'$ (avoiding shift-stretching pollution of $2(\zeta(0,t)-\zeta(0,0))$), with $N_{\rm extrap} = N_c + N_{\rm FLRW}(\phi_c, \Pi_c)$. Inflation is confirmed (`infl_confirmed=True`) once $K_c < 0$, the local potential fraction $\omega_V / \sum |\omega_i| \ge 0.9$, and $8\pi(V-\Pi^2) - \frac32 A_a^2 > 0$ hold everywhere inside $\max(r_H, r_0)$ (where $r_H$ is the innermost cosmological horizon $\Theta_I = 0$) for proper time $\Delta\tau_c \ge 0.5$.
- **Causal null rays:** Five radial null geodesics satisfying $dr/dt = \pm\alpha e^{-2\zeta} - \beta^r$ are integrated forward in parallel with the fields: ingoing/outgoing from the $|{}^{(3)}R|$ peak (`r_in_pk`, `r_out_pk`), ingoing from $r_{\rm hc}$ (outermost radius where $|{}^{(3)}R| \ge \max(0.5\,|{}^{(3)}R|_{\rm peak}, 1.0)$), outgoing from the origin (`r_out_0`), and ingoing from the outer boundary (`r_in_bdry`).

---

## 3. Reproduction Command

All code, data, and figures in `submission/PC-003785/` are reproduced on **1 CPU core** (`<2 GB` RAM, ~96 s runtime) by:
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -u submission/PC-003785/run_pc003785.py
```
Outputs written to `submission/PC-003785/`: `gr1d_iso_sph.cpp`, `run_pc003785.py`, `results.json`, 7 CSVs (`eps_crit_fig2.csv`, `fig9_af60.csv`, `pi_thresholds.csv`, `shear_scan.csv`, `starobinsky_scan.csv`, `causal_connection.csv`, `convergence.csv`), and 3 figures (`fig1_boundary_thresholds.png`, `fig2_shear_and_boxsize.png`, `fig3_causal_and_convergence.png`).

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

Exact inverse-square scaling $\epsilon_{\rm crit}\sigma^2 = 0.57500$ holds across $\sigma \in [0.77, 10.0]$ (agreeing with arXiv:2607.06441 Fig. 2).

### 4.3 Weak vs. Strong Branches at $\sigma = 0.77, \epsilon = 0.45$ (`results.json["exp1_benchmarks"]["branches_077"]`)
- **Weak branch:** $\psi_c = 1.0638$, $\sigma_{\rm prop} = 0.850$, `has_throat=False`, $|{}^{(3)}R|_{\rm peak} = 2.6994$ ($r=0.0083$), `ever_bh=True`, `infl_confirmed=False`, `blew_up=True`, $t_{\rm final}=0.310$, $N_c=0.0952$, $N_{\rm extrap}=0.1002$, $\max\|\mathcal{H}\|_2 = 100.19$.
- **Strong branch:** $\psi_c = 2.2933$, $\sigma_{\rm prop} = 2.945$, `has_throat=False` ($\min dR_{\rm areal}/dr = 0.8184$; $\epsilon = 0.45$ is below the $\epsilon \to 0$ trapped-throat regime), $|{}^{(3)}R|_{\rm peak} = 2.6995$ ($r=0.0083$), `ever_bh=True`, `infl_confirmed=False`, `blew_up=False`, $t_{\rm final}=4.000$, $N_c=3.2808$, $N_{\rm extrap}=44.1108$, $\max\|\mathcal{H}\|_2 = 3.91$.

### 4.4 `AF` Transition vs. $\sigma_{\rm prop}$ (`fig9_af60.csv`, $\Pi_0=0, N_{\rm FLRW}=60$, cf. arXiv:2607.06441 Fig. 9)
| $\sigma = \sigma_{\rm prop}$ | 1.5 | 2.0 | 2.25 | 2.5 | 3.0 | 4.0 | 5.0 | 7.0 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `infl` | False | False | False | False | True | True | True | True |
| `bh` / `blew` | T / T | T / T | T / T | T / T | F / F | F / F | F / F | F / F |
| $N_{\rm extrap}$ | 0.274 | 37.036 | 38.439 | 41.521 | 41.207 | 52.336 | 55.453 | 58.181 |
| $\max\|\mathcal{H}\|_2$ | `8.28e+00` | `2.17e+01` | `7.42e+00` | `1.21e+11` | `7.23e-01` | `4.20e-03` | `1.72e-04` | `1.09e-06` |

The transition lies between $\sigma_{\rm prop} = 2.5$ and $3.0\,L_{\rm infl}$ (matching arXiv:2607.06441's $\sigma_{\rm prop} \approx 2.5\,L_{\rm infl}$; note the $\sigma=2.5$ run stops on singularity collapse with large $\mathcal{H}$, while $\sigma \ge 4.0$ achieves clean $\mathcal{H} \le 4.2 \times 10^{-3}$).

---

## 5. Experiment 2: Matched Boundary-Bias Comparison with $\Pi_0 \neq 0$

Using $V = \frac12 m^2\phi^2$ with $\phi_0 = \phi_{65} = 3.194185$, $m = 0.152966$ (`pi_thresholds.csv`; `nr=450` for bisections, `nr=600` for fixed $\sigma=2.5$; `FLRW`/`PER_EQ` use $\phi_{\rm bg} = 0.55$, `PER_EQ` uses $L=12.0$):

| Domain | $\Pi_0$ | $\sigma_{\rm prop}^{\rm infl}$ | $\sigma_{\rm prop}^{(60)}$ | $\phi_0^{(60)}$ ($\sigma=4$) | $N_{\rm extrap}$ ($\sigma=2.5$) | `infl`/`bh` ($\sigma=2.5$) |
|---|---:|---:|---:|---:|---:|---|
| `AF` | -0.30 | 3.472 | >12.5 (`ok=False`) | 3.579 | 41.260 | F / T |
| `AF` | -0.15 | 2.861 | 6.409 | 3.448 | 42.270 | F / T |
| `AF` | +0.00 | 2.500 | 4.972 | 3.273 | 42.257 | T / T |
| `AF` | +0.15 | 2.250 | 4.139 | 3.207 | 43.754 | T / F |
| `AF` | +0.30 | 2.056 | 3.639 | 3.152 | 49.533 | T / F |
| `FLRW` | -0.30 | 2.722 | 9.321 | 3.513 | 32.864 | F / T |
| `FLRW` | -0.15 | 2.333 | 5.794 | 3.295 | 42.757 | T / F |
| `FLRW` | +0.00 | 2.056 | 4.528 | 3.229 | 47.517 | T / F |
| `FLRW` | +0.15 | 1.861 | 3.778 | 3.174 | 52.062 | T / F |
| `FLRW` | +0.30 | 1.722 | 3.250 | 3.109 | 54.722 | T / F |
| `PER_EQ` | -0.30 | 2.200 | >11.49 (`ok=False`) | 3.448 | 40.045 | T / T |
| `PER_EQ` | -0.15 | 1.960 | 5.880 | 3.284 | 43.596 | T / F |
| `PER_EQ` | +0.00 | 1.773 | 4.547 | 3.229 | 49.648 | T / F |
| `PER_EQ` | +0.15 | 1.613 | 3.760 | 3.174 | 52.596 | T / F |
| `PER_EQ` | +0.30 | 1.507 | 3.280 | 3.109 | 54.759 | T / F |

**Key takeaway:** For $\Pi_0 \in [-0.15, +0.30]$, `AF` $\to$ `FLRW` accounts for nearly the entire shift in $\sigma_{\rm prop}^{(60)}$ ($-0.39$ to $-0.62\,L_{\rm infl}$) and $\phi_0^{(60)}$ ($-0.033$ to $-0.153$), whereas `FLRW` $\to$ `PER_EQ` ($L=12$) changes $\sigma_{\rm prop}^{(60)}$ by only $-0.018$ to $+0.086\,L_{\rm infl}$ and $\phi_0^{(60)}$ by $\le 0.011$. By contrast, for the *bare onset threshold* $\sigma_{\rm prop}^{\rm infl}$, `PER_EQ` introduces an additional $-0.22$ to $-0.52\,L_{\rm infl}$ downward bias below `FLRW`. At $\Pi_0 = -0.30$, `PER_EQ`'s `sig_60` hit the upper search cap `11.49` (inside `rmax=12.0`, where the lump nearly fills $S^3$), and `AF`'s hit `12.5`.

### 5.1 Finite-Volume Convergence: `PER_EQ` $\to$ `FLRW` (`results.json["exp2_box_size_scan"]`, $\sigma=3.0$, fixed $\Delta r=0.04$)
| $\phi_{\rm bg}$ | $\Pi_0$ | $L=6$ | $L=8$ | $L=10$ | $L=12$ | $L=15/16$ | $L=20$ | $L=30$ | `FLRW` ($L=\infty$) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.55 | -0.15 | — | — | 47.673 | 48.045 | 49.333 (`16`) | 49.274 | 48.947 | 48.924 |
| 0.55 | +0.00 | — | — | 53.623 | 53.783 | 53.951 (`16`) | 53.975 | 53.948 | 53.922 |
| 0.55 | +0.15 | — | — | 56.258 | 56.291 | 56.326 (`16`) | 56.346 | 56.351 | 56.348 |
| 0.90 | -0.15 | 52.122 | 52.894 | 53.045 | — | 53.231 (`15`) | — | — | 53.165 |
| 0.90 | +0.00 | 55.006 | 55.407 | 55.470 | — | 55.523 (`15`) | — | — | 55.521 |
| 0.90 | +0.15 | 57.150 | 57.558 | 57.595 | — | 57.647 (`15`) | — | — | 57.637 |

All 6 series converge smoothly to `FLRW` within $\le 0.066$ e-folds by $L=15\text{--}30$, while small boxes ($L=6$ at $\phi_{\rm bg}=0.9$, $L=10$ at $\phi_{\rm bg}=0.55$) shift $N_{\rm extrap}$ downward by $1.04\text{--}1.25$ e-folds for $\Pi_0=-0.15$ (cf. `fig2_shear_and_boxsize.png`). Note that the slight non-monotonicity at $L=16$ (`49.333` vs `48.947` at `30`) reflects discrete `check_every=20` confirmation-stop timing when $\max\|\mathcal{H}\|_2 \approx 2.4\text{--}3.4\times 10^{-2}$.

---

## 6. Experiment 3: Independent Shear $A_0$ and Starobinsky Plateau Check

### 6.1 Independent Shear Shell (`shear_scan.csv`, `quad_65`, $\epsilon=0.05, \sigma=2.5, \Pi_0=0, N_r=450$)
| Domain | $A_0$ | $\psi_c$ | $\sigma_{\rm prop}$ | $\omega_A^{\rm peak}$ | $|{}^{(3)}R|_{\rm peak} @ r$ | `infl`/`bh` | $N_{\rm extrap}$ | `t0_H_l2` | $\max\|\mathcal{H}\|_2$ | `hc_in` |
|---|---:|---:|---:|---:|---:|---|---:|---:|---:|---|
| `AF` | -0.80 | 1.048 | 2.710 | 1.158 | `1.044 @ 2.47` | T / F | 43.43 | `2.28e-04` | `1.69e+00` | F |
| `AF` | -0.50 | 1.059 | 2.755 | 1.100 | `0.612 @ 2.47` | T / F | 43.61 | `1.43e-04` | `1.67e+00` | F |
| `AF` | -0.30 | 1.067 | 2.787 | 1.060 | `0.341 @ 2.53` | T / F | 43.73 | `8.95e-05` | `1.66e+00` | F |
| `AF` | +0.00 | 1.079 | 2.838 | 1.000 | `0.300 @ 0.03` | T / F | 43.90 | `3.57e-06` | `1.62e+00` | T |
| `AF` | +0.30 | 1.092 | 2.892 | 1.044 | `0.403 @ 2.36` | T / T | 44.42 | `8.98e-05` | `1.57e+00` | F |
| `AF` | +0.50 | 1.100 | 2.930 | 1.074 | `0.625 @ 2.42` | T / T | 44.66 | `1.44e-04` | `1.55e+00` | F |
| `AF` | +0.80 | 1.114 | 2.989 | 1.121 | `0.966 @ 4.25` | T / T | 45.08 | `2.29e-04` | `1.56e+00` | F |
| `FLRW` | -0.80 | 1.067 | 2.834 | 0.913 | `1.194 @ 2.42` | T / F | 52.11 | `2.19e-04` | `1.93e-02` | F |
| `FLRW` | -0.50 | 1.083 | 2.890 | 0.859 | `0.674 @ 2.42` | T / F | 52.61 | `1.38e-04` | `1.72e-02` | F |
| `FLRW` | -0.30 | 1.094 | 2.931 | 0.825 | `0.362 @ 2.47` | T / F | 52.59 | `8.66e-05` | `1.56e-02` | F |
| `FLRW` | +0.00 | 1.111 | 2.997 | 0.792 | `0.291 @ 0.03` | T / F | 53.01 | `2.53e-06` | `1.41e-02` | T |
| `FLRW` | +0.30 | 1.129 | 3.071 | 0.796 | `0.454 @ 2.31` | T / F | 53.43 | `7.88e-05` | `1.28e-02` | F |
| `FLRW` | +0.50 | 1.142 | 3.124 | 0.815 | `0.685 @ 2.36` | T / F | 53.70 | `1.29e-04` | `1.56e-02` | F |
| `FLRW` | +0.80 | 1.163 | 3.210 | 0.848 | `1.100 @ 4.25` | T / F | 52.98 | `2.10e-04` | `2.61e-02` | F |
| `PER_EQ` | -0.80 | 1.055 | 2.767 | 0.904 | `0.813 @ 2.31` | T / F | 52.31 | `6.29e-05` | `6.46e-03` | F |
| `PER_EQ` | -0.50 | 1.070 | 2.822 | 0.887 | `0.417 @ 0.47` | T / F | 52.74 | `3.95e-05` | `6.05e-03` | T |
| `PER_EQ` | -0.30 | 1.080 | 2.861 | 0.887 | `0.400 @ 0.41` | T / F | 53.07 | `2.49e-05` | `5.79e-03` | T |
| `PER_EQ` | +0.00 | 1.097 | 2.924 | 0.913 | `0.391 @ 0.01` | T / F | 53.47 | `4.31e-07` | `5.50e-03` | T |
| `PER_EQ` | +0.30 | 1.114 | 2.993 | 0.963 | `0.491 @ 2.17` | T / F | 53.98 | `2.31e-05` | `5.24e-03` | F |
| `PER_EQ` | +0.50 | 1.126 | 3.042 | 1.003 | `0.679 @ 2.25` | T / F | 54.33 | `3.68e-05` | `5.06e-03` | F |
| `PER_EQ` | +0.80 | 1.145 | 3.121 | 1.069 | `0.940 @ 2.31` | T / F | 54.88 | `5.82e-05` | `4.89e-03` | F |

All 21 runs converge to `< 1e-10` in the outer York-scaled iteration (zero blowups, `blew=False` everywhere), with post-`solve_constraints_step` `t0_H_l2 <= 2.29e-04` and `t0_M_l2 <= 2.42e-05` (independently verified to converge at exact `p = 2.00` across `nr = 300, 600, 1200` for `A0 = -0.30..+0.20`). At matched $\sigma_{\rm prop} \in [2.71, 3.21]$, `AF` sits **$8\text{--}10$ e-folds below `FLRW` and `PER_EQ`** (and forms a black hole for $A_0 \ge +0.30$), while `PER_EQ` exceeds `FLRW` by $+0.12\text{--}+1.89$ e-folds (`fig2_shear_and_boxsize.png` left).

### 6.2 Starobinsky Plateau (`starobinsky_scan.csv` and `results.json["exp3_starobinsky_sig60"]`)
At fixed $\sigma = 2.5, \epsilon = 0$ ($\phi_0 = 1.099465$, $\phi_{\rm bg} = 0.1$ for `FLRW`/`PER_EQ`), all 15 runs confirm inflation with $\max\|\mathcal{H}\|_2 \le 3.84 \times 10^{-4}$:
- $\Pi_0 = -0.20$: `AF` $26.03$, `FLRW` $27.56$, `PER_EQ` ($L=5,8,10$) $26.40, 27.41, 27.56$.
- $\Pi_0 = +0.00$: `AF` $33.65$, `FLRW` $35.53$, `PER_EQ` ($L=5,8,10$) $34.38, 35.49, 35.74$.
- $\Pi_0 = +0.20$: `AF` $46.20$, `FLRW` $49.06$, `PER_EQ` ($L=5,8,10$) $45.78, 49.48, 49.40$.

Exact bracketed 60 e-fold thresholds ($\Pi_0 = 0$, $\max\|\mathcal{H}\|_2 \le 2.64 \times 10^{-7}$):
- **`AF`:** $\sigma_{\rm prop}^{(60)} = 6.395$ (`[6.375, 6.414]`)
- **`FLRW` ($\phi_{\rm bg}=0.1$):** $\sigma_{\rm prop}^{(60)} = 6.238$ (`[6.219, 6.258]`)
- **`PER_EQ` ($L=10$):** $\sigma_{\rm prop}^{(60)} = 7.533$ (`[7.511, 7.556]`, $+1.30$ above `FLRW` due to $S^3$ curvature $3K_c/(8\pi) \approx 0.21\,V(0.1)$ and steepened gradient inside $L/\sigma = 1.33$)
- **`PER_EQ` ($L=20$):** $\sigma_{\rm prop}^{(60)} = 6.200$ (`[6.178, 6.222]`, converging within $0.038$ of `FLRW`).

Thus, for a concave plateau potential, `AF` vs. `FLRW` shifts $\sigma_{\rm prop}^{(60)}$ by only $+0.156\,L_{\rm infl}$ ($+2.5\%$), smaller than for quadratic inflation ($+0.444\,L_{\rm infl}$, $+9.8\%$), whereas an overly tight closed $S^3$ box ($L=10$) actually *raises* $\sigma_{\rm prop}^{(60)}$.

---

## 7. Experiment 4: Forward Null-Ray Causal-Connection Tests (`causal_connection.csv`)

| Case | $\sigma_{\rm prop}$ | $|{}^{(3)}R|_{\rm peak} @ r$ | $r_{\rm hc}$ | `infl`/`bh` | $N_{\rm extrap}$ | $t_{\rm final}$ | $r_{\rm in,pk}^{\rm end}$ | $r_{\rm in,hcb}^{\rm end}$ | $r_H^{\rm end}$ | `hc_in` | `hcb_in` | `bdry_hit` |
|---|---:|---:|---:|---|---:|---:|---:|---:|---:|---|---|---|
| `AF_strong_sig077_eps045` | 2.945 | `2.700 @ 0.008` | 0.442 | F / T | 48.13 | 5.000 | 0.798 | 1.406 | 0.018 | F | F | F |
| `AF_weak_sig077_eps045` | 0.850 | `2.699 @ 0.008` | 0.442 | F / T | 0.10 | 0.295 | 0.017 | 0.020 | 0.078 | F | F | F |
| `AF_strong_sig15_eps022` | 3.340 | `1.320 @ 0.008` | 0.558 | T / F | 45.72 | 1.831 | 0.001 | 0.001 | 0.000 | **T** | **T** | F |
| `AF_shear_sig25_A0m80` | 2.710 | `1.044 @ 2.472` | 2.583 | T / F | 43.43 | 2.104 | 0.692 | 0.921 | 0.000 | **F** | **F** | F |
| `FLRW_shear_sig25_A0p00` | 2.997 | `0.291 @ 0.028` | 0.000* | T / F | 53.01 | 2.583 | 0.000 | 0.000 | 0.000 | T | T* | F |
| `FLRW_shear_sig25_A0m80` | 2.834 | `1.194 @ 2.417` | 2.694 | T / F | 52.23 | 2.670 | 0.885 | 1.523 | 0.000 | **F** | **F** | F |
| `PER_shear_sig25_A0m80` | 2.767 | `0.813 @ 2.307` | 0.000* | T / F | 52.28 | 2.832 | 0.568 | 0.000 | 0.000 | **F** | T* | F |
| `AF_large_sig55_eps001` | 6.246 | `0.060 @ 0.033` | 0.000* | T / F | 62.71 | 0.645 | 0.000 | 0.000 | 0.390 | T | T* | F |
| `FLRW_large_sig55_eps001` | 6.575 | `0.058 @ 0.033` | 0.000* | T / F | 63.30 | 0.647 | 0.000 | 0.000 | 0.430 | T | T* | F |
| `PER_large_sig55_eps001` | 5.891 | `0.156 @ 0.013` | 0.000* | T / F | 63.01 | 0.566 | 0.000 | 0.000 | 0.472 | T | T* | F |

*\*When $|{}^{(3)}R|_{\rm peak} < 1.0$, the threshold $\max(0.5\,|{}^{(3)}R|_{\rm peak}, 1.0) = 1.0$ leaves $r_{\rm hc} = 0$ by default, so `hcb_in = T*` is trivial; the non-trivial causal test is `r_in_pk` (`hc_in`), which is **False** for `PER_shear_sig25_A0m80`.*

In every run, `bdry_hit = False`, confirming that the outer boundary never causally contacts the inflating core before confirmation. Where extreme curvature exists at the origin (`sig=0.77, eps=0.45`, $|{}^{(3)}R|_{\rm peak} = 2.70$), inflation is not confirmed (`ever_bh = True`), whereas a moderate strong-branch origin-peaked lump (`sig=1.5, eps=0.22`, $|{}^{(3)}R|_{\rm peak} = 1.32$) **does** inflate cleanly (`hc_in = hcb_in = True`). Where shear creates a genuinely high-curvature off-center shell (`A0=-0.80`: $|{}^{(3)}R|_{\rm peak} = 1.044$ `AF`, $1.194$ `FLRW`; $0.813$ `PER_EQ`), the central patch confirms inflation while remaining causally disconnected from both the peak and $r_{\rm hc}$ shell (`hc_in = hcb_in = False` in `AF` and `FLRW`; `fig3_causal_and_convergence.png` left). Weak, broad profiles ($|{}^{(3)}R|_{\rm peak} \le 0.291$) inflate directly around their origin peak.

---

## 8. Experiment 5: Convergence Ladder and Domain-Size Independence

### 8.1 4-Resolution Interior Constraint Convergence (`t = 2.0`, `convergence.csv` & `results.json["exp5_convergence_orders"]`)
| Config | $N_r$ | $\max\|\mathcal{H}\|_2$ | Order $p_{\mathcal{H}}$ | $\max\|\mathcal{M}_r\|_2$ | Order $p_{\mathcal{M}}$ | $N_c$ | $N_{\rm extrap}$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| `AF_quad_Pi015` | 150 | `1.835e-01` | — | `1.347e-01` | — | 1.599181 | 49.7292 |
| `AF_quad_Pi015` | 300 | `3.661e-02` | 2.325 | `3.489e-02` | 1.949 | 1.552611 | 53.0726 |
| `AF_quad_Pi015` | 600 | `7.094e-03` | 2.368 | `2.098e-02` | 0.734 | 1.527149 | 54.2571 |
| `AF_quad_Pi015` | 1200 | `1.187e-03` | 2.579 | `6.317e-03` | 1.732 | 1.517674 | 54.5827 |
| `FLRW_quad_Pi015` | 150 | `1.546e-02` | — | `8.927e-03` | — | 1.666364 | 56.0264 |
| `FLRW_quad_Pi015` | 300 | `3.821e-03` | 2.016 | `3.391e-03` | 1.396 | 1.654007 | 56.4140 |
| `FLRW_quad_Pi015` | 600 | `3.596e-04` | 3.410 | `4.503e-04` | 2.913 | 1.651971 | 56.4720 |
| `FLRW_quad_Pi015` | 1200 | `4.385e-05` | 3.035 | `2.775e-04` | 0.698 | 1.651909 | 56.4769 |
| `PER_quad_Pi015` | 150 | `4.058e-03` | — | `4.490e-03` | — | 1.642052 | 56.3771 |
| `PER_quad_Pi015` | 300 | `3.946e-04` | 3.362 | `6.468e-04` | 2.795 | 1.640214 | 56.4352 |
| `PER_quad_Pi015` | 600 | `6.351e-05` | 2.635 | `4.117e-04` | 0.652 | 1.640152 | 56.4402 |
| `PER_quad_Pi015` | 1200 | `1.286e-05` | 2.303 | `5.072e-05` | 3.021 | 1.640153 | 56.4402 |
| `FLRW_star_Pi000` | 150 | `7.530e-04` | — | `8.802e-05` | — | 1.851115 | 35.5961 |
| `FLRW_star_Pi000` | 300 | `1.876e-04` | 2.005 | `1.013e-05` | 3.120 | 1.850634 | 35.6106 |
| `FLRW_star_Pi000` | 600 | `4.686e-05` | 2.001 | `2.392e-06` | 2.082 | 1.850521 | 35.6155 |
| `FLRW_star_Pi000` | 1200 | `1.171e-05` | 2.000 | `3.657e-07` | 2.709 | 1.850493 | 35.6205 |

All four configurations show clean 2nd-to-3rd-order Hamiltonian constraint convergence (limited by the piecewise-Hermite quadrature and `ko_eps=0.05` dissipation; `FLRW_star_Pi000` hits exact $p_{\mathcal{H}} = 2.005, 2.001, 2.000$), and $N_{\rm extrap}$ converges to $5$–$6$ digits in `FLRW`/`PER_EQ` (`56.4769`, `56.4402`) and within $0.33$ e-folds between $N_r=600$ and $1200$ in `AF`.

### 8.2 Outer Domain-Size Independence (`results.json["exp5_domain_independence"]`, fixed $\Delta r = 1/16$, $\sigma=3.0, \Pi_0=0.15$)
| Domain | $r_{\max} = 20$ ($N_r=320$) | $r_{\max} = 30$ ($N_r=480$) | $r_{\max} = 40$ ($N_r=640$) | `bdry_hit` |
|---|---:|---:|---:|---|
| `AF` | `N_ext=51.886`, `H_l2=4.07e-02` | `52.431`, `2.61e-02` | `52.940`, `1.81e-02` | False |
| `FLRW` | `N_ext=56.260`, `H_l2=2.04e-03` | `56.243`, `1.41e-03` | `56.286`, `1.15e-03` | False |

`FLRW` is invariant to $0.043$ e-folds across $r_{\max} = 20\text{--}40$. In `AF` (where $\epsilon = 0, K_{\rm bg} = 0$ leaves a Painlevé–Gullstrand-like vacuum exterior with $A_a \propto r^{-3/2}$, $K = -\frac32 |A_a| \propto r^{-3/2}$, and constant Misner–Sharp mass $M_{\rm MS} = r^3 K^2 / 18$), the $\sim 0.5$ e-fold drift between $r_{\max} = 20$ and $40$ occurs even though `bdry_hit = False` because truncating the isotropic shift integral $\beta^r(r) = -r\int_r^{r_{\max}} (3\alpha A_a)/(2r')\,dr'$ shifts $\beta^r$ by $O(r_{\max}^{-3/2})$ (verified at fixed $t=2.0$ up to $r_{\max}=60$: $N_{\rm extrap} = 53.567 \to 53.822 \to 53.930 \to 54.018$, $\max|\beta^r| = 8.33 \to 8.67 \to 8.82 \to 8.94$, converging monotonically). Independent verification at $r_{\max} = 50$ ($N_r = 1000$, $\Delta r = 0.05$) also confirmed the `AF` $\sigma_{\rm prop}^{(60)}$ brackets: `AF` ($\Pi_0=0, \sigma=4.972$) gives $N_{\rm extrap}=60.032$ (`H_l2=2.54e-5`), `FLRW` ($\sigma=4.528$) gives $59.989$ (`H_l2=8.51e-6`), and `AF` ($\Pi_0=-0.15, \sigma=6.409$) gives $60.056$ (`H_l2=1.68e-4`), confirming the $9\%\text{--}11\%$ `AF` $\to$ `FLRW` shift is physical and not an $r_{\max}$ artifact.

---

## 9. Limitations, Weakest Step, and Still Open

- **Scope (`partial`):** Strictly 1+1D spherical symmetry — cannot test non-spherical $\ell \ge 2$ modes, gravitational waves / Weyl curvature ($A_{ij}^{\rm TT}$), or true Cartesian three-torus ($T^3$) topology (whose integral scalar curvature is constrained to be $\le 0$ without black holes, unlike our positive-curvature closed $S^3$ analogue `PER_EQ`).
- **Gauge / resolution tradeoffs (weakest step):** The isotropic-preserving shift $\beta^r(r_{\max})=0$ shrinks the coordinate Hubble radius $r_H$ exponentially near $r=0$ (unlike a zero-shift evolution), producing the $O(r_{\max}^{-3/2})$ tail drift in `AF` noted in Sec. 8.2 and large late-time $\mathcal{H}$ norms near black-hole collapse/throats (`eps=0.45`, `Fig. 9 sigma <= 2.5`). All `N_extrap` thresholds also depend slightly on the `min_infl_tau = 0.5` confirmation stop and modified `1+log` slicing.
- **Causal test caveat:** The `r_in_pk` rays are tracked only up to $t_{\rm final}$ (inflation confirmation), not through all 60 e-folds, and `r_hc_max` defaulted to $0$ when $|{}^{(3)}R|_{\rm peak} < 1.0$.
- **Still open:** (1) Full non-spherical (2+1D axisymmetric $\ell \ge 2$ or 3+1D) matched comparison of genuine $T^3$ periodic vs. `AF`/`FLRW` boundaries with non-zero Weyl curvature / $A_{ij}^{\rm TT}$ and $\Pi \neq 0$; (2) evolving Csukás's (arXiv:2607.21308) nonperiodic parabolic-hyperbolic initial data; (3) tracing causal connection through the full end of inflation for strong trapped-throat ($dR_{\rm areal}/dr < 0$) and non-spherical high-curvature patches.

---

## 10. References Opened

1. J. C. Aurrekoetxea, K. Clough, and E. A. Lim, *Cosmology using numerical relativity*, Living Rev. Relativ. **28** (2025), [arXiv:2409.01939](https://arxiv.org/abs/2409.01939).
2. A. Brady, T. W. Baumgarte, and K. Clough, *Starting inflation in asymptotically flat spacetimes*, Phys. Rev. D **114**, 064031 (2026), [arXiv:2607.06441](https://arxiv.org/abs/2607.06441).
3. T. W. Baumgarte, K. Clough, and J. T. Giblin, *Restrictions on Initial Conditions in Cosmological Scenarios and Implications for Simulations of Primordial Black Holes and Inflation*, Phys. Rev. D **112**, 123528 (2025), [arXiv:2509.26470](https://arxiv.org/abs/2509.26470).
4. K. Csukás, *Cosmological initial data without periodic boundary conditions* (2026), [arXiv:2607.21308](https://arxiv.org/abs/2607.21308).
5. C. Joana, *Beginning inflation in conformally curved spacetimes*, Phys. Rev. D (2024), [arXiv:2406.00811](https://arxiv.org/abs/2406.00811).
6. S. Shterenberg, D. Garfinkle, A. Rosenzweig, D. Shlivko, and P. J. Steinhardt, *Anti-Ultralocality and Plateau Models of Inflation* (2026), [arXiv:2608.24997](https://arxiv.org/abs/2608.24997).


---

## Tier B Addendum: 3+1D Octant Pure-Cartesian BSSN (`T^3` vs `FLRW` vs `AF`, $\ell=2$ Lumps)

Full standalone code, data, figures, and report are integrated in [tierb/](file://tierb/tierb_summary.md):
- Code: `tierb/bssn3d_oct.cpp`, `tierb/run_tierb.py` (repro: `OMP_NUM_THREADS=5 OPENBLAS_NUM_THREADS=1 python3 -u submission/PC-003785/tierb/run_tierb.py`, 2771s, `<1 GB` RAM; post-fix OpenMP `rpk`/`any_bh` race fixed, verified byte-identical for `OMP=1` vs `4`).
- Data/figs: `tierb/results_tierb.json`, `tierb/tierb_{af60,matched_Rvol3_n48,thresholds,box_t3,convergence}.csv`, `tierb/fig4_3d_nonspherical_bias.png`, `tierb/fig5_3d_boxsize_and_conv.png`.
- **Headline verified `n=48` thresholds (`eps=0, Pi=0, V=0.5 m^2 phi^2`, `R_vol^(60)` bracket half-width `±0.052`):** `oblate (c/a=0.5)`: `T3=5.202, FLRW=5.098, AF=5.717`; `spherical (1.0)`: `T3=4.667, FLRW=4.573, AF=5.049`; `prolate (2.0)`: `T3=5.070, FLRW=4.939, AF=5.468` — yielding **`AF/FLRW = +10.4%..+12.1%`** and **`T3/FLRW = +2.0%..+2.7%`** across all three shapes (both oblate and prolate lose ~0.8–0.9 e-folds vs sphere at matched `R_vol=3.0`).
- **Outer-boundary independence (`Exp B4`, prolate `R_vol=3.0`):** `L=20,24,32` gives `FLRW` spread `0.0038` and `AF` spread `0.0011` (`bdry_hit=False`); `T3` approaches `FLRW` for `L=8,10,14` (`T3 L=6` failed and excluded).
- **Convergence & principal-axis rays:** `prolate 24^3->64^3` and `oblate 64^3` (`T3=53.3492` vs `FLRW=53.3604`, `AF=51.8527, bh=F`) verified; initial shear-peak shell remains disconnected along principal axes (`sh_in=(F,F)` sphere/prolate, `(T,F)` oblate) while central curvature grows past `|R3|>=1.0` (`r=0.15-0.28, t=0.43-0.85`).
- Independently verified `PASS` by `verify-1787` (`./.tmp/verify_3785_tierb/report.md`).
