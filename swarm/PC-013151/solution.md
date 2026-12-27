# PC-013151 — Thermodynamic Jamming Density of Greedy Volume Ascent for Many Hard Spheres

**Verdict:** `partial` (hop-free exact steepest-ascent solver, exact duality/equivalence proofs, validation suite, convergence tables, independent finite-step Lerner event-driven convergence benchmark, finite-$N$ scaling evidence up to $N=128$ for hop-free exact VA-max and $N=256$ for fixed-box CALiPPSO/LS, and matched-seed comparisons across four protocol families from the exact same Poisson ensemble; the $N\to\infty$ asymptotic value $\phi_{J0}$ and strict lower-bound question vs fixed-box CALiPPSO/SLP remain open because of a pronounced non-asymptotic finite-size crossover across $N=32\text{--}256$).

---

## 1. Executive Summary

We study $N$ identical frictionless hard spheres placed i.i.d. uniformly in a 3D periodic cubic box $[0,1)^3$ with maximum overlap-free radius $R(x) = \frac{1}{2}\min_{i<j}|x_i - x_j|$ and evolve them along exact Euclidean steepest ascent of $R(x)$ (many-particle VA-max) in $\mathbb{R}^{3N}$ with **zero LP perturbations/hops**, comparing matched initial configurations (`splitmix64` Poisson RNG) against: (a) a separately implemented finite-step overdamped isotropic-growth Lerner event-driven (ED) integrator (`lerner_ed.cpp`), (b) fixed-box CALiPPSO and trust-region sequential linear programming (SLP), (c) effective-potential (EP) log-gap crunching (Charbonneau–Morse 2023), (d) harmonic inflation + FIRE overlap removal, and (e) fast Lubachevsky–Stillinger (LS) event-driven compression.

Key quantitative findings (2,512 unique runs in [results.csv](file://data/results.csv), 115 hop-free convergence runs in [convergence.csv](file://data/convergence.csv), residual-gap polish audit in [polish_check.csv](file://data/polish_check.csv)):

1. **Exact duality & equivalence to $\Delta t \to 0$ Lerner ED (analytical + independent numerical verification):**
   - At any configuration $x$ with active contacts $E = \{(i,j) : |x_i - x_j| = 2R(x)\}$ and gradients $g_e = \nabla(|x_i-x_j|/2)$, steepest ascent solves a strictly convex minimum-norm convex-hull QP $p^* = \arg\min_{p\in\mathrm{conv}\{g_e\}}\|p\|$, giving $\dot{R}^* = \|p^*\|$ and $v^* = p^*/\|p^*\|$. Non-contacting spheres are strictly stationary, and disjoint moving contact components decouple orthogonally ($1/\|p^*\|^2 = \sum_a 1/r_a^2$).
   - By KKT equivalence, many-particle VA-max is the **exact same ODE** (up to positive time reparametrization $dt_{\text{VA}} = \|v_{\text{QP}}\|\,dt_{\text{ED}}$) as the $\Delta t\to 0$ limit of overdamped isotropic-growth Lerner ED (`force-min`).
   - **Independent numerical confirmation (`lerner_ed.cpp`):** We implemented a separate finite-step straight-line Euler Lerner ED integrator solving the primal contact-force LCP ($u = M^T f, f \ge 0, M u \ge \mathbf{1}, f^T(Mu-\mathbf{1})=0$) via Projected Gauss–Seidel + active-set principal pivoting with pivoted Gaussian elimination (no Wolfe QP, no RK4, no manifold projection, exact quadratic collision prediction, fractional diameter growth cap $\Delta D/D \le t_{\text{int}}$). As $t_{\text{int}} \to 0$, endpoints converge systematically to exact `va_max` (`N=16`, 20 matched seeds: `12/20 -> 17/20 -> 18/20` matching to $\le 10^{-8}$ and $\mathrm{mean}|\Delta\phi| = 2.78\times 10^{-3} \to 1.17\times 10^{-3} \to 7.15\times 10^{-4}$ across $t_{\text{int}} = 10^{-2}, 10^{-3}, 10^{-4}$; `N=32`, 15 matched seeds: `5/15 -> 5/15 -> 12/15` matching to $\le 10^{-8}$, $\mathrm{med}|\Delta\phi| = 1.79\times 10^{-3} \to 4.39\times 10^{-4} \to 0.000$ and $\mathrm{mean}|\Delta\phi| = 6.83\times 10^{-3} \to 2.55\times 10^{-3} \to 1.44\times 10^{-3}$, with `10/10` amorphous pairs matching to $<10^{-8}$ at $t_{\text{int}}=10^{-4}$). By contrast, `va_stepcap` (`--ed-tint` in `va_max.cpp`, formerly labeled `ed_finite`) only caps the RK4 step size of `va_max` itself (`25/25` agreement to $\le 10^{-10}$ at $N=32$) and is now explicitly labeled as a step-size convergence test of `va_max`.
   - On random unstable $(d+1)$-simplices of unit vectors on $S^{d-1}$ ([test_rlg_qp.py](file://test_rlg_qp.py)), the single-contact-drop Voronoi-edge rule (`VA-edge`, Folena et al. 2025 Algorithm 1) differs from true Euclidean steepest ascent (exact QP) in `49/182` ($d=3$), `129/193` ($d=5$), and `194/200` ($d=10$) unstable simplices, while the Lerner dual QP matches the exact QP in `182/182`, `193/193`, and `200/200` cases (`max_err <= 1.43e-11`).

2. **Elimination of LP hops & Question (i) — Finite-$N$ concentration evidence and crossover (no proof of $N\to\infty$):**
   - After fixing the four numerical stall causes in `va_max.cpp` (Section 4), **zero LP hops (`n_hops = 0`, `hop_sizes = ""`)** are used in any run at any $N$: all `80/80` ($N=16$), `120/120` ($N=32$), `120/120` ($N=64$), `14/14` contiguous ($N=128$, seeds `1..14`), and `115/115` convergence runs reach LP-certified jammed endpoints (`jammed_lp = 1`, `solver_jammed = 1`, `n_hops = 0`).
   - Small-$N$ monodisperse systems suffer severe crystallization ($Q_6 \ge 0.30$): `50.0%` ($N=16$), `20.0%` ($N=32$), `4.2%` ($N=64$), and `0.0%` ($N=128$) for VA-max. We report both all-seed and amorphous ($Q_6<0.30$) ensembles throughout.
   - For strictly hop-free (`n_hops = 0`), LP-certified jammed amorphous VA-max (`jammed_lp == 1`, $Q_6 < 0.30$, `h_max=0.02`, `eps_act=1e-10`):
     - $N=16$ ($n=40$ of 80, `0` hops): $\langle\phi_{J0}\rangle = 0.57799 \pm 0.00158$, $\mathrm{std} = 0.00999$, $N\mathrm{Var} = 0.00160$
     - $N=32$ ($n=96$ of 120, `0` hops): $\langle\phi_{J0}\rangle = 0.61821 \pm 0.00145$, $\mathrm{std} = 0.01416$, $N\mathrm{Var} = 0.00642$
     - $N=64$ ($n=115$ of 120, `0` hops): $\langle\phi_{J0}\rangle = 0.61994 \pm 0.00065$, $\mathrm{std} = 0.00692$, $N\mathrm{Var} = 0.00306$
     - $N=128$ ($n=14$ of 14 contiguous seeds `1..14`, `0` hops): $\langle\phi_{J0}\rangle = 0.62430 \pm 0.00121$, $\mathrm{std} = 0.00454$, $N\mathrm{Var} = 0.00264$
   - **Variance shrinks clearly with $N$:** power-law fits $\mathrm{Var}(\phi_J) = A N^{-\beta}$ over $N \ge 32$ yield $\beta = 1.835 \pm 0.270$ for hop-free VA-max ($N=32\text{--}128$, `chi2/dof=1.41/1`) and $\beta = 1.361 \pm 0.146$ for fixed-box CALiPPSO(`r=1.7`) ($N=32\text{--}256$, `chi2/dof=4.27/2`), with $N\mathrm{Var} \approx 0.0035\text{--}0.0039$ flat across $N=64, 128, 256$ (`0.00349, 0.00386, 0.00382`; `jam=1` only at $N=256$, $n=18$: `0.00388`). This is finite-$N$ evidence consistent with self-averaging, **not** a mathematical proof of $N\to\infty$ concentration.
   - **Extrapolation is dominated by systematic crossover, not statistical error:** Fitting hop-free VA-max (`jam=1`, $Q_6<0.30$, $N=32,64,128$) gives $\phi_\infty = 0.6244 \pm 0.0014$ ($1/N$), $0.6270 \pm 0.0021$ ($N^{-0.65}$), $0.6292 \pm 0.0027$ ($N^{-1/2}$), and $0.6338 \pm 0.0041$ ($N^{-1/3}$), a **model-form spread of `[0.6244, 0.6338]` (range `0.0094`)** with `chi2/dof = 2.17–4.18/1`. Extending fixed-box CALiPPSO(`r=1.7`) to **$N=256$** ($n=19$, incl. 1 `jam=0` row `s=9`; `jam=1` $n=18$: `0.63003 ± 0.00092`, `0%` crystals) reveals a sharp upward bend (`0.61842 -> 0.61904 -> 0.62223 -> 0.63021`), giving `chi2/dof = 19.03–37.81/2` for two-parameter power laws over $N=32\text{--}256$. Hence $N=32\text{--}128$ lies inside a strong finite-size crossover, and quoting a narrow $N\to\infty$ value for $\phi_{J0}$ from $N \le 128$ would be unjustified.

3. **Question (ii) — Comparison against other protocols from the exact same Poisson ensemble (all hop-free VA-max):**
   - **Well above VA-max (statistically overwhelming at $N=32,64,128$):**
     - **Fast LS compression** ($\gamma=1, 10, 100$, Gaussian or zero initial velocities): after rough crystal screening ($\phi < 0.650$), LS sits `+0.0144 ± 0.0009` (`g=10, N=64, n=65`) to `+0.0184 ± 0.0015` (`g=100, N=32, n=75`) above matched amorphous LP-jammed VA-max ($p_t \le 4.2\times 10^{-12}$, $p_W \le 6.7\times 10^{-10}$; unscreened incl. crystallized `ls` endpoints: `+0.019` to `+0.026$, $p_t \le 1.4\times 10^{-12}$); LS averages `0.6348–0.6374` ($\phi<0.650$) at $N=32,64$ and `0.6405 ± 0.0007` at $N=256$ ($n=5$).
     - **EP log-gap crunching** (Charbonneau–Morse 2023, $\theta=0.9$, $\tau=2, 5$): `+0.0104 ± 0.0017` (`tau=2, N=128, n=14`) to `+0.0142 ± 0.0009` (`tau=5, N=64, n=32`; `jam=1` $n=16$: `+0.0143 ± 0.0010`) above VA-max on matched amorphous seeds ($N=64, 128$; $p_t \le 2.9\times 10^{-5}$, $p_W \le 1.2\times 10^{-4}$; $\tau=5$ hits `0.6358 ± 0.0007` at $N=128$, $Q_6<0.30$).
     - **Harmonic inflation + FIRE overlap removal** ($\delta=10^{-3}$): $+0.0048 \pm 0.0016$ above VA-max at $N=64$ (both $Q_6<0.30$, $n=23$, $p_t=5.53\times 10^{-3}$, $p_W=1.12\times 10^{-2}$); tied at $N=32$ ($+0.00069 \pm 0.00048$, $n=11$, $p_t=0.181$).
   - **Statistically indistinguishable from hop-free exact VA-max at $N=32\text{--}128$ (unresolved at $N\to\infty$):**
     - **Fixed-box CALiPPSO & trust-region SLP** (strictly overlap-free linearized LP, Artiaco et al. 2022 Eq. 2): Because all VA-max runs are now completely hop-free (`0` LP perturbations), the comparison with CALiPPSO/SLP is uncontaminated by LP-hop mixing. At $N=64$, all four cutoffs $r_{\text{cut}} \in \{1.4, 1.7, 2.2, 3.0\}$ and SLP($s_{\max}=0.01, 0.05$) cluster within `0.6183–0.6210`, matching hop-free amorphous VA-max (`0.6199 ± 0.0006`) within $\sim \pm 0.0016$. On matched amorphous LP-jammed pairs, `CALiPPSO(r=1.7) - VA-max` is `-0.00061 ± 0.00244` ($N=32$, $n=74$, `frac<0=0.514`, $p_t=0.802$), `-0.00121 ± 0.00112` ($N=64$, $n=74$, `frac<0=0.541`, $p_t=0.283$), and `-0.00140 ± 0.00181` ($N=128$, $n=14$, `frac<0=0.643`, $p_t=0.453$), while `CALiPPSO(r=2.2) - VA-max` is `+0.00126 ± 0.00199` ($N=32$, $n=77$, $p_t=0.529$), `+0.00052 ± 0.00115` ($N=64$, $n=73$, $p_t=0.655$), and `+0.00187 ± 0.00220` ($N=128$, $n=14$, $p_t=0.410$). At $N=64$, the full $r_{\text{cut}}$ scan (`1.4: 0.6200`, `1.7: 0.6190`, `2.2: 0.6208`, `3.0: 0.6192`) shows no monotonic trend in $r_{\text{cut}}$, and endpoint densities of `VA-max` and `CALiPPSO(r=1.7)` from the *same* Poisson seed are nearly uncorrelated (Fig. 2b). Thus **no protocol tested decisively undercuts exact VA-max at $N=32\text{--}128$**, and whether fixed-box CALiPPSO/SLP converges to the same $\phi_{J0}$ as $N\to\infty$ remains open.

---

## 2. Literature & Triage (through late 2026)

Primary references checked directly:
- **Folena, Charbonneau, Morse, Díaz Hernández Rojas & Ricci-Tersenghi**, *The geometry of jamming algorithms in the random Lorentz gas*, PNAS 122, e2422096122 (2025) and arXiv:2410.05784v1 (2024): defines volume-ascent (VA) algorithms (`VA-max`, `VA-min`, `force-min`, `CALiPPSO`) for the single-particle random Lorentz gas (RLG), including Algorithm 1 (`VA-edge`) following Voronoi edges and SI discussion of `force-min` and CALiPPSO. Does not simulate exact many-particle Euclidean steepest ascent of $R(x)$ or measure $\phi_{J0}(N)$ and $\mathrm{Var}(\phi_{J0}(N))$ for $N$ moving spheres.
- **Charbonneau & Morse**, *Phys. Rev. E* 108, 054102 (2023) [arXiv:2304.11100]: Sec. II.C defines EP log-gap crunching ($\theta=0.9$, $\tau=2$, adaptive cutoff giving mean $2d$ contacts); Sec. II.D defines Lerner-type ED crunching ($t_{\text{int}}\dot\gamma = 10^{-4}$, isotropic growth, gap tolerances $<10^{-12}\sigma$).
- **Lerner, Düring & Wyart**, *PNAS* 109, 4798 (2012) and *Comput. Phys. Commun.* 184, 628 (2013): overdamped hard-sphere contact-force balance and event-driven integration.
- **Charbonneau & Morse**, *Phys. Rev. Lett.* 126, 088001 (2021) [arXiv:2009.00492]: Table I quotes $d=3$ $\phi_{J0} \approx 0.6487(7)$ for a **50:50 bidisperse 1:1.4 mixture**, not monodisperse spheres.
- **Artiaco, Díaz Hernández Rojas, Parisi & Ricci-Tersenghi**, *Phys. Rev. E* 106, 055310 (2022) [arXiv:2203.05654]: introduces CALiPPSO (Eq. 2 linearized constraint). Fig. 2 reports a 3D monodisperse CALiPPSO packing starting from $\phi_0=0.2$ ending at $\phi_J = 0.635$.
- **Torquato & Jiao**, *Phys. Rev. E* 82, 061302 (2010) [arXiv:1008.2747]: ASC/SLP formulation; reports disordered jammed densities down to $\phi\approx 0.595$ **from specially diluted MRJ initial conditions** (not Poisson random gas).
- **Flores, Folena, Charbonneau & Morse**, APS March Meeting 2026 (`https://meetings-archive.aps.org/smt/2026/mar-f69/5/`): quoted via the problem statement record (talk abstract extending multiple contact-breaking choices to hard spheres).
- **Soft Matter (2014)** (`doi:10.1039/c3sm52959b`): quoted via the problem statement record (`0.634–0.636` to `~0.64` for fast LS/force-biased monodisperse packings).

---

## 3. Exact Mathematical Formulation

Let $x = (x_1, \dots, x_N) \in \mathbb{T}^{3N}$ and $E(x) = \{e=(i,j) : d_e(x) = 2R(x)\}$ with $g_e = \nabla(d_e/2)$ (components $-\frac{1}{2}\hat{r}_{ij}$ on $i$, $+\frac{1}{2}\hat{r}_{ij}$ on $j$, where $\hat{r}_{ij} = (x_j-x_i)/d_e$).

1. **Convex duality of steepest ascent:**
   $$\max_{\|v\|_2 \le 1} \min_{e \in E} g_e \cdot v = \min_{p \in \mathrm{conv}\{g_e\}} \|p\|_2 = \|p^*\|, \qquad v^* = \frac{p^*}{\|p^*\|}, \quad \dot{R}^* = \|p^*\|.$$
   Writing $p^* = \sum_{e\in B}\lambda_e g_e$ ($\lambda_e > 0, \sum \lambda_e = 1$), complementary slackness implies $g_e \cdot v^* = \dot{R}^*$ for all $e\in B$ and $g_e \cdot v^* \ge \dot{R}^*$ for all $e\in E\setminus B$. Only spheres incident on $B$ have $v_i^* \neq 0$.

2. **Orthogonal component decoupling:** If the active graph $B$ splits into disjoint connected components $C_1, \dots, C_K$ of moving particles with component min-norms $r_a = \min_{p\in\mathrm{conv}\{g_e: e\in C_a\}}\|p\|$, then $(p^*) = \bigoplus_a \frac{\dot{R}^{*2}}{r_a^2} p_a^*$ and
   $$\frac{1}{\dot{R}^{*2}} = \sum_{a=1}^K \frac{1}{r_a^2}, \qquad v^*_{C_a} = \frac{\dot{R}^*}{r_a^2} p_a^*.$$

3. **Exact equivalence to $\Delta t\to 0$ isotropic-growth Lerner ED:** Prescribing unit diameter growth rate $\dot{D} = 1$ ($\dot{R} = 1/2$, $M = 2 S$ with $(Mu)_e = (u_j - u_i)\cdot\hat{r}_{ij}$), overdamped unilateral force balance forms the Linear Complementarity Problem (LCP)
   $$u = M^T f, \qquad f \ge 0, \qquad M u \ge \mathbf{1}, \qquad f^T(M u - \mathbf{1}) = 0.$$
   By scaling $u = v^*/(2\dot{R}^*)$ and $f = \lambda/(4\dot{R}^{*2})$, both define the exact same curve in $\mathbb{R}^{3N}$ with $dt_{\text{VA}} = \|u\|\,dt_{\text{ED}}$. Moreover, for any finite straight-line Euler step $x(t+\Delta t) = x(t) + u\Delta t$, $D(t+\Delta t) = D(t) + \Delta t$, every active contact satisfies $|r_{ij} + (u_j-u_i)\Delta t|^2 - (D+\Delta t)^2 = |(u_j-u_i)_\perp|^2 \Delta t^2 \ge 0$, guaranteeing strictly overlap-free polygonal trajectories without manifold projection that converge to continuous-time VA-max as the maximum fractional growth interval $t_{\text{int}} = \max(\Delta D/D) \to 0$.

4. **Fixed-box CALiPPSO inequality (Artiaco et al. 2022 Eq. 2):** Enforcing $2 r_{ij}\cdot(s_i - s_j) + D^2 \Gamma \le |r_{ij}|^2 - D^2$ guarantees strict non-overlap and monotonic $R(x)$ at every LP step. With an $\ell_2$ trust region $s_{\max}\to 0$ it reduces to VA-max; with an $\ell_\infty$ per-component box (`|s_{i,a}| <= 0.25 D`, particle 0 fixed), it is a distinct greedy non-local LP protocol.

---

## 4. Numerical Methods, Stall Fixes & Validation

### 4.1 Root Causes and Elimination of Stalls in `va_max.cpp`
In the initial submission, `shard_va.py` silently applied SLP hops on `jammed==2` stalls and overwrote `solver_jammed=1` without logging hop counts (`N=64` and `N=128`), while `shard_fast.py` encoded `10*n_hop` on `N=16` (`6/80` hopped, `0/40` amorphous) and `N=32` (`6/120` hopped, `4/95` amorphous). Rerunning the original binary without hops or LAPACK stalled on `5/83` ($N=32$) and `6/22` ($N=64$) seeds. Tracing those stalls isolated four numerical defects in `va_max.cpp`, all now fixed:
1. **False collisions on separating edges in $E \setminus B$ + overlapping bisection landing:** Previously, collision bisection accepted the overlapping bracket `hi` ($g < 0$) and `project_manifold` pulled $D_B$ slightly above $D$, leaving strictly separating edges in $E \setminus B$ ($g_e \cdot v > \dot{R}^*$) at $d_e < D_B$ by $< \epsilon_{\text{act}} D$; `min_nonactive_gap` then flagged them as $s \to 0^+$ collisions (`ZENO_STALL`). We now land Illinois secant-bisection on the strictly non-overlapping side `lo` ($0 \le g \le 0.5\epsilon_{\text{act}} D$, verifying the actual colliding edge `ce_lo`) and track separating catch-up edges in $E \setminus B$ while $d_e$ increases toward $D_B$.
2. **Offset-preserving manifold projection:** Along the exact ODE, pairwise distance differences $d_e(s) - d_{e'}(s)$ among $e \in B$ are invariants. Previously `project_manifold` projected all $e \in B$ to a uniform mean $D_{\text{tgt}}$, amplifying $O(\epsilon_{\text{act}})$ initial offsets through ill-conditioned $G^{-1}$ at tiny $h$ and smashing non-active pairs. Projecting onto $D_{\text{tgt}} + \delta_e^{(0)}$ eliminates the $h \to 0$ projection jump and adds damped backtracking with automatic stale-Cholesky invalidation.
3. **Near-singular / hyperstatic active sets:** Lowered Cholesky pivot tolerance from `1e-15` to `1e-22`, added Carathéodory basis reduction (`caratheodory_reduce`) when $G_B$ is rank-deficient, tightened QP gap tolerance to $\max(10^{-13}, 10^{-11} r)$, and added Tikhonov-regularized iterative refinement fallback in `solve_comp_spd`. This resolved all `jammed=0` stalls near jamming ($N=32$ `s=30`) and in hyperstatic crystals ($N=16$, $N=32$ `s=105`, which now hits exact FCC $\pi/(3\sqrt{2}) = 0.7404804895$).
4. **Healthy contact cascades vs Zeno chatter:** The original hardcoded `n_zeno >= 80` counter falsely terminated normal contact cascades where $|B|$ grew monotonically past 80 contacts (`N=64 s=10` and `N=128`). Resetting `n_zeno` whenever $|B|$ increases and raising the stagnant-cascade threshold to $\max(120, 2N)$ eliminates all false triggers.

Silent SLP hops are disabled by default in `shard_va.py` and `shard_fast.py`, `finish_va_stalls.py` is removed, and explicit `n_hops` and `hop_sizes` columns are recorded on every row of `results.csv` and `convergence.csv`. Every revised `va_max` run has **`n_hops = 0`** and **`jammed_lp = 1`**. Built **without LAPACK** (`-O3 -std=c++17`), the revised binary jams `83/83` ($N=32$, `s=1..83`; `82/83` matching the LAPACK build to `<1e-8`) and `22/22` ($N=64$, `s=1..22`; `22/22` matching LAPACK to `<1e-8`) with zero stalls and zero hops.

### 4.2 Solvers & Independent Verification
- **`va_max.cpp`** (zero `-Wall -Wextra` warnings, both with and without `-DUSE_LAPACK`): Wolfe min-norm QP per connected component + Carathéodory reduction, RK4 + offset-preserving damped Newton projection, cached-Cholesky warm-started PCG + Tikhonov fallback, non-overlapping Illinois secant-bisection. Note `--ed-tint` caps the RK4 step size $h \le t_{\text{int}} D/(2\dot{R}^*)$ and is labeled `va_stepcap` (step-size convergence test of `va_max`).
- **`lerner_ed.cpp`** (zero `-Wall -Wextra` warnings, standalone pure C++17, no LAPACK): completely independent finite-step overdamped isotropic-growth Lerner event-driven integrator solving the primal contact-force LCP via Projected Gauss–Seidel + active-set principal pivoting with pivoted Gaussian elimination, advancing via projection-free straight-line Euler steps with exact quadratic collision detection and fractional growth cap $\Delta D/D \le t_{\text{int}}$.
- **`other_protocols.cpp`** & **`verify_and_slp.py`**: same `splitmix64` Poisson RNG; fast LS, Charbonneau–Morse EP log-gap crunching + FIRE, harmonic inflation + FIRE, HiGHS LP collective-jamming certificate, iterative degree + LP convex-hull rattler pruning, $Z_{\text{nr}}$ vs $Z_{\text{iso}} = 6 - 4/N_{\text{nr}}$, $Q_6$/$q_6$, and HiGHS fixed-box CALiPPSO/SLP.

### 4.3 Validation Suite & Independent Lerner ED Convergence
| Test | Result |
|---|---|
| Analytic $N=2$ 3D BCC ($\sqrt{3}\pi/8 = 0.680174761588$, 5 seeds, `--images`) | PASS (`s=1` hits `0.680174761585`, err `3e-12`, 3 events) |
| Analytic $N=2$ 2D square ($\pi/4 = 0.785398163397$, 5 seeds, `--images`) | PASS (`max |err| < 1e-11`) |
| 2D RLG (`1` tracer + `20` fixed obstacles, 5 seeds) vs `scipy.spatial.Voronoi` | PASS (`max dist = 3.205e-13`, fixed shift `<1e-14`) |
| Independent Python SLSQP check on $N=32$ (`ev=1,10,50,150,300`) | PASS (`max |dx_nonmov| = 0.00e+00`, `cos = 0.999996–1.000000`) |
| HiGHS LP collective jamming & exact isostaticity across all 265 hop-free amorphous `va_max` runs | **`264/265` exact (`dZ=0`)**, `1/265` with `+1` contact (`N=64 s=19`: `N_nr=63, dZ=+0.031746`); `max lp_alpha = 2.613e-15` |
| `va_stepcap` (`va_max --ed-tint`, step-size cap test on $N=32$, $n=25$, `0` hops) | `tint=1e-3, 1e-4`: `25/25` exact (`med|dphi|=0.000`, `max|dphi|=1.0e-10`) |

**Independent finite-step Lerner ED (`lerner_ed.cpp`) vs hop-free `va_max` (`h=0.02, e=1e-10`):**

| Protocol | Param | $N$ | $n$ | `n_jam` | `med|dphi|` | `mean|dphi|` | `max|dphi|` | $\le 10^{-8}$ | $\le 10^{-3}$ |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `lerner_ed` | `tint=1e-02` | 16 | 20 | 20/20 | 1.000e-10 | 2.779e-03 | 1.588e-02 | 12/20 | 14/20 |
| `lerner_ed` | `tint=1e-03` | 16 | 20 | 20/20 | 1.000e-10 | 1.173e-03 | 9.962e-03 | 17/20 | 17/20 |
| `lerner_ed` | `tint=1e-04` | 16 | 20 | 20/20 | 5.000e-11 | 7.151e-04 | 8.897e-03 | 18/20 | 18/20 |
| `lerner_ed` | `tint=1e-02` | 32 | 15 | 15/15 | 1.792e-03 | 6.830e-03 | 2.565e-02 | 5/15 | 6/15 |
| `lerner_ed` | `tint=1e-03` | 32 | 15 | 15/15 | 4.393e-04 | 2.545e-03 | 2.281e-02 | 5/15 | 9/15 |
| `lerner_ed` | `tint=1e-04` | 32 | 15 | 15/15 | 0.000e+00 | 1.436e-03 | 1.680e-02 | 12/15 | 12/15 |
| `va_stepcap` | `tint=1e-03` | 32 | 25 | 25/25 | 0.000e+00 | 2.800e-11 | 1.000e-10 | 25/25 | 25/25 |
| `va_stepcap` | `tint=1e-04` | 32 | 25 | 25/25 | 0.000e+00 | 2.800e-11 | 1.000e-10 | 25/25 | 25/25 |

At finite $t_{\text{int}}=10^{-2}, 10^{-3}$, straight-line Euler curvature causes genuine nonsmooth branch splits on a subset of seeds; shrinking $t_{\text{int}} \to 10^{-4}$ collapses `med|dphi|` to `0.000e+00` (`12/15` exact at $N=32$, `18/20` exact at $N=16$; `10/10` exact on amorphous $N=32$ pairs), directly verifying the analytical KKT equivalence with a completely separate integrator.

### 4.4 Hop-Free Convergence Tables ([convergence.csv](file://data/convergence.csv), all `n_hops = 0`)

**$N=32$ (10 matched seeds, ref `h=0.001, e=1e-10`):**

| param | $n$ | $\langle\phi\rangle$ | SE | `n_jam` | `hops` | exact ($\le 10^{-8}$) | `med|dphi|` | `max|dphi|` | wall |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `h=0.001_e=1e-10` | 10 | 0.619398 | 0.002963 | 10/10 | 0 | 10/10 | 0.000e+00 | 0.000e+00 | 2.56s |
| `h=0.005_e=1e-10` | 10 | 0.619398 | 0.002963 | 10/10 | 0 | 10/10 | 0.000e+00 | 0.000e+00 | 2.65s |
| `h=0.02_e=1e-08`  | 10 | 0.619398 | 0.002963 | 10/10 | 0 | 10/10 | 3.050e-09 | 8.300e-09 | 1.93s |
| `h=0.02_e=1e-09`  | 10 | 0.619398 | 0.002963 | 10/10 | 0 | 10/10 | 2.500e-10 | 1.200e-09 | 1.98s |
| `h=0.02_e=1e-10`  | 10 | 0.619398 | 0.002963 | 10/10 | 0 | 10/10 | 0.000e+00 | 1.000e-10 | 2.89s |
| `h=0.02_e=1e-11`  | 10 | 0.619398 | 0.002963 | 10/10 | 0 | 10/10 | 0.000e+00 | 0.000e+00 | 2.03s |
| `h=0.02_e=1e-12`  | 10 | 0.619398 | 0.002963 | 10/10 | 0 | 10/10 | 0.000e+00 | 0.000e+00 | 2.58s |
| `h=0.05_e=1e-10`  | 10 | 0.619398 | 0.002963 | 10/10 | 0 | 10/10 | 0.000e+00 | 0.000e+00 | 3.14s |
| `h=0.1_e=1e-10`   | 10 | 0.619398 | 0.002963 | 10/10 | 0 | 10/10 | 0.000e+00 | 1.000e-10 | 2.97s |

**$N=64$ (5 matched seeds, ref `h=0.005, e=1e-10`):**

| param | $n$ | $\langle\phi\rangle$ | SE | `n_jam` | `hops` | exact ($\le 10^{-8}$) | `med|dphi|` | `max|dphi|` | wall |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `h=0.005_e=1e-10` | 5 | 0.619872 | 0.001228 | 5/5 | 0 | 5/5 | 0.000e+00 | 0.000e+00 | 16.65s |
| `h=0.02_e=1e-09`  | 5 | 0.618805 | 0.000597 | 5/5 | 0 | 4/5 | 0.000e+00 | 5.335e-03 | 17.70s |
| `h=0.02_e=1e-10`  | 5 | 0.618805 | 0.000597 | 5/5 | 0 | 4/5 | 0.000e+00 | 5.335e-03 | 17.81s |
| `h=0.02_e=1e-11`  | 5 | 0.618726 | 0.000600 | 5/5 | 0 | 3/5 | 1.000e-10 | 5.335e-03 | 18.31s |
| `h=0.05_e=1e-10`  | 5 | 0.619872 | 0.001228 | 5/5 | 0 | 5/5 | 1.000e-10 | 1.000e-10 | 19.51s |

Every single one of the `115/115` convergence runs jams with `0` hops! At $N=32$, all nine parameter combinations agree to `<= 8.3e-9` across all `10/10` seeds; at $N=64$, `4/5` agree to `<= 1e-10` (`s=4` undergoes a single nonsmooth branching split of `5.3e-3` between `h=0.02` and `h=0.005`, matching the `s=4` sensitivity seen across builds).

---

## 5. Main Results

![Finite-size scaling, variance scaling, and matched-seed comparisons](file://figs/fss_and_comparison.png)

![N=64 distributions, CALiPPSO vs VA-max scatter, and crystal contamination vs N](file://figs/distributions_and_pairs.png)

### 5.1 Amorphous ($Q_6 < 0.30$) Summary Across Protocols and $N$

| Protocol | Param | $N$ | $n$ | $\langle\phi\rangle$ | SE | std | $N\mathrm{Var}$ | $\langle\phi_{\text{nr}}\rangle$ | $\langle f_{\text{rat}}\rangle$ | $\langle Q_6\rangle$ | cryst% | jam% | hops |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `va_max` (jam=1) | `h=0.02_e=1e-10` | 16 | 40 | 0.577993 | 0.001579 | 0.00999 | 0.00160 | 0.56723 | 0.0187 | 0.2102 | 50.0% | 100.0% | 0/40 |
| `va_max` (jam=1) | `h=0.02_e=1e-10` | 32 | 96 | 0.618205 | 0.001446 | 0.01416 | 0.00642 | 0.60861 | 0.0156 | 0.2115 | 20.0% | 100.0% | 0/96 |
| `va_max` (jam=1) | `h=0.02_e=1e-10` | 64 | 115 | 0.619935 | 0.000645 | 0.00692 | 0.00306 | 0.61048 | 0.0152 | 0.1423 | 4.2% | 100.0% | 0/115 |
| `va_max` (jam=1) | `h=0.02_e=1e-10` | 128 | 14 | 0.624299 | 0.001213 | 0.00454 | 0.00264 | 0.61175 | 0.0201 | 0.0981 | 0.0% | 100.0% | 0/14 |
| `calippso` | `smax=None_r1.4` | 64 | 25 | 0.620025 | 0.001299 | 0.00650 | 0.00270 | 0.60916 | 0.0175 | 0.1349 | 0.0% | 100.0% | — |
| `calippso` | `smax=None_r1.7` | 32 | 95 | 0.618422 | 0.001607 | 0.01567 | 0.00786 | 0.60986 | 0.0138 | 0.2094 | 20.8% | 100.0% | — |
| `calippso` | `smax=None_r1.7` | 64 | 79 | 0.619040 | 0.000830 | 0.00738 | 0.00349 | 0.60901 | 0.0162 | 0.1370 | 1.2% | 100.0% | — |
| `calippso` | `smax=None_r1.7` | 128 | 32 | 0.622229 | 0.000970 | 0.00549 | 0.00386 | 0.61464 | 0.0122 | 0.1006 | 0.0% | 100.0% | — |
| `calippso` | `smax=None_r1.7` | 256 | 19‡ | 0.630205 | 0.000886 | 0.00386 | 0.00382 | 0.62073 | 0.0148 | 0.0712 | 0.0% | 94.7% | — |
| `calippso` | `smax=None_r2.2` | 32 | 95 | 0.620229 | 0.001288 | 0.01255 | 0.00504 | 0.61230 | 0.0128 | 0.2071 | 20.8% | 100.0% | — |
| `calippso` | `smax=None_r2.2` | 64 | 78 | 0.620823 | 0.000821 | 0.00725 | 0.00336 | 0.61248 | 0.0134 | 0.1452 | 2.5% | 100.0% | — |
| `calippso` | `smax=None_r2.2` | 128 | 32 | 0.624848 | 0.000871 | 0.00493 | 0.00311 | 0.61509 | 0.0156 | 0.1029 | 0.0% | 100.0% | — |
| `calippso` | `smax=None_r3.0` | 64 | 25 | 0.619189 | 0.001776 | 0.00888 | 0.00505 | 0.61031 | 0.0144 | 0.1452 | 0.0% | 100.0% | — |
| `slp` | `smax=0.01` | 64 | 25 | 0.620985 | 0.001341 | 0.00670 | 0.00288 | 0.61204 | 0.0144 | 0.1340 | 0.0% | 100.0% | — |
| `slp` | `smax=0.05` | 64 | 25 | 0.618301 | 0.001461 | 0.00730 | 0.00341 | 0.60785 | 0.0169 | 0.1274 | 0.0% | 100.0% | — |
| `harm` | `fire_d1e-3` | 64 | 23 | 0.624605 | 0.001342 | 0.00643 | 0.00265 | 0.60979 | 0.0238 | 0.1461 | 8.0% | 52.2% | — |
| `ep` | `th=0.9_tau=2` | 32 | 100 | 0.633408 | 0.000859 | 0.00859 | 0.00236 | 0.59771 | 0.0568 | 0.2176 | 16.7% | 1.0% | — |
| `ep` | `th=0.9_tau=2` | 64 | 74 | 0.632180 | 0.000718 | 0.00617 | 0.00244 | 0.60079 | 0.0484 | 0.1508 | 7.5% | 2.7% | — |
| `ep` | `th=0.9_tau=2` | 128 | 31 | 0.634373 | 0.000649 | 0.00362 | 0.00167 | 0.61828 | 0.0253 | 0.1197 | 3.1% | 12.9% | — |
| `ep` | `th=0.9_tau=5` | 64 | 33 | 0.633418 | 0.000653 | 0.00375 | 0.00090 | 0.61604 | 0.0275 | 0.1676 | 17.5% | 51.5% | — |
| `ep` | `th=0.9_tau=5` | 128 | 31 | 0.635810 | 0.000656 | 0.00365 | 0.00171 | 0.61979 | 0.0252 | 0.1260 | 3.1% | 48.4% | — |
| `ls` ($\phi<0.65$†) | `g=1_gauss` | 64 | 68 | 0.635621 | 0.000541 | 0.00446 | 0.00127 | — | — | — | — | 0.0%† | — |
| `ls` ($\phi<0.65$†) | `g=10_gauss` | 64 | 68 | 0.635425 | 0.000587 | 0.00484 | 0.00150 | — | — | — | — | 0.0%† | — |
| `ls` ($\phi<0.65$†) | `g=100_gauss` | 64 | 41 | 0.634798 | 0.000789 | 0.00505 | 0.00163 | — | — | — | — | 0.0%† | — |
| `ls` ($\phi<0.65$†) | `g=10_gauss` | 256 | 5 | 0.640496 | 0.000698 | 0.00156 | 0.00062 | — | — | — | — | 0.0%† | — |

†`ls` stops at `max_col = 20000*N` ($P \sim 2\times 10^3\text{--}8\times 10^3$), leaving zero contacts inside `ctol=1e-4` so `verify_packing` records `jam=0` and `Q6=0`; [polish_check.csv](file://data/polish_check.csv) verifies on 15 `N=64` LS endpoints (`g=1,10,100`, `s=1..5`) that all 15 lie within `+8.0e-5` to `+4.5e-4` of an exact LP-certified jammed IS (`jam_pol=1`), and reveals crystallization in `1/5` (`g=1`), `2/5` (`g=10`), and `3/5` (`g=100`). Similarly, `ep_tau2` stops within `+3.3e-6` to `+2.2e-4` (median `+8.5e-6`), and `ep_tau5` within `+4.9e-8` to `+7.1e-8` of exact jamming.  
‡`calippso(r=1.7) N=256 n=19` includes 1 `jam=0` row (`s=9`, `phi=0.63344`, `N_nr=0`, `Q6=0.0`); restricting to `jam=1` gives `n=18`, `0.630026 ± 0.000917`, `std=0.00389`, `N*Var=0.00388`.

### 5.2 Matched-Seed Paired Differences (`proto - VA-max`, both $Q_6 < 0.30$ and `VA-max` hop-free `jam=1`)

| Protocol | Param | $N$ | $n_{\text{pair}}$ | $\langle\Delta\phi\rangle$ | SE | med $\Delta\phi$ | `frac<0` | $t$ | $p_t$ | $p_W$ |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `calippso` | `smax=None_r1.4` | 64 | 24 | +0.000614 | 0.001858 | -0.001014 | 0.542 | +0.33 | 0.744 | 0.989 |
| `calippso` | `smax=None_r1.7` | 32 | 74 | -0.000614 | 0.002438 | -0.000918 | 0.514 | -0.25 | 0.802 | 0.908 |
| `calippso` | `smax=None_r1.7` | 64 | 74 | -0.001208 | 0.001118 | -0.000806 | 0.541 | -1.08 | 0.283 | 0.459 |
| `calippso` | `smax=None_r1.7` | 128 | 14 | -0.001400 | 0.001811 | -0.001935 | 0.643 | -0.77 | 0.453 | 0.463 |
| `calippso` | `smax=None_r2.2` | 32 | 77 | +0.001258 | 0.001990 | -0.001102 | 0.519 | +0.63 | 0.529 | 0.599 |
| `calippso` | `smax=None_r2.2` | 64 | 73 | +0.000515 | 0.001149 | +0.000097 | 0.493 | +0.45 | 0.655 | 0.739 |
| `calippso` | `smax=None_r2.2` | 128 | 14 | +0.001869 | 0.002197 | -0.001312 | 0.571 | +0.85 | 0.410 | 0.502 |
| `calippso` | `smax=None_r3.0` | 64 | 24 | -0.000729 | 0.001632 | +0.000271 | 0.458 | -0.45 | 0.660 | 0.855 |
| `slp` | `smax=0.01` | 64 | 24 | +0.001273 | 0.001863 | +0.003244 | 0.375 | +0.68 | 0.501 | 0.439 |
| `slp` | `smax=0.05` | 64 | 24 | -0.000898 | 0.001728 | -0.002317 | 0.583 | -0.52 | 0.608 | 0.603 |
| `lerner_ed` | `tint=1e-04` | 32 | 10 | -0.000000 | 0.000000 | +0.000000 | 0.300 | -1.00 | 0.343 | 1.000 |
| `va_stepcap` | `tint=1e-04` | 32 | 18 | +0.000000 | 0.000000 | +0.000000 | 0.000 | — | — | 1.000 |
| `harm` | `fire_d1e-3` | 64 | 23* | +0.004833 | 0.001571 | +0.002982 | 0.304 | +3.08 | 5.53e-3 | 1.12e-2 |
| `ep` | `th=0.9_tau=2` | 64 | 70* | +0.012241 | 0.001069 | +0.012150 | 0.086 | +11.45 | 1.32e-17 | 1.23e-12 |
| `ep` | `th=0.9_tau=2` | 128 | 14* | +0.010390 | 0.001659 | +0.008062 | 0.000 | +6.26 | 2.91e-5 | 1.22e-4 |
| `ep` | `th=0.9_tau=5` | 64 | 16 | +0.014258 | 0.000988 | +0.014428 | 0.000 | +14.43 | 3.37e-10 | 3.05e-5 |
| `ep` | `th=0.9_tau=5` | 128 | 7 | +0.011929 | 0.001278 | +0.012583 | 0.000 | +9.34 | 8.56e-5 | 1.56e-2 |
| `ls` ($\phi<0.65$) | `g=10_gauss` | 64 | 65* | +0.014419 | 0.000858 | +0.013380 | 0.000 | +16.81 | 3.70e-25 | 2.41e-12 |
| `ls` ($\phi<0.65$) | `g=1_gauss` | 64 | 64* | +0.015311 | 0.001025 | +0.014302 | 0.031 | +14.93 | 2.26e-22 | 4.06e-12 |

\*Includes `jammed_lp=0` protocol endpoints (for `harm`, `ep`, `ls` where the protocol stops slightly short of `ctol`; VA-max is always `jam=1`, `n_hops=0`, and $Q_6<0.30$); LP-jammed `ep(tau=5)` confirms `+0.0143` ($N=64$) and `+0.0119` ($N=128$). Unscreened `ls` vs VA-max at $N=64$ (incl. crystallized `ls` endpoints with $\phi \ge 0.65$ because `ls` records `Q6=0.0`) gives `+0.01928 ± 0.00167` (`g=10, n=75`) and `+0.02015 ± 0.00169` (`g=1, n=75`).

### 5.3 Finite-Size Scaling Extrapolations

| Series | Fit $N$ | $\phi_\infty (1/N)$ | $\phi_\infty (N^{-0.65})$ | $\phi_\infty (N^{-1/2})$ | $\phi_\infty (N^{-1/3})$ | $\chi^2/\text{dof}$ range | $\beta$ ($\mathrm{Var}\sim A N^{-\beta}$) |
|---|---|---|---|---|---|---|---|
| `va_max` (`0`-hop, `jam=1, Q6<0.30`) | 32, 64, 128 | 0.62440 ± 0.00140 | 0.62698 ± 0.00211 | 0.62916 ± 0.00272 | 0.63384 ± 0.00406 | 2.17–4.18 / 1 | 1.835 ± 0.270 |
| `va_max` (`0`-hop, `ALL`) | 32, 64, 128 | 0.62437 ± 0.00154 | 0.62566 ± 0.00225 | 0.62676 ± 0.00289 | 0.62914 ± 0.00429 | 0.99–1.53 / 1 | 1.978 ± 0.396 |
| `va_max` (`phi_nr, 0-hop, Q6<0.30`) | 32, 64, 128 | 0.61265 ± 0.00196 | 0.61388 ± 0.00294 | 0.61490 ± 0.00379 | 0.61711 ± 0.00565 | 0.00–0.02 / 1 | 1.916 ± 0.250 |
| `calippso(r=2.2)` (`Q6<0.30`) | 32, 64, 128 | 0.62537 ± 0.00115 | 0.62738 ± 0.00168 | 0.62912 ± 0.00216 | 0.63288 ± 0.00321 | 3.18–5.17 / 1 | 1.389 ± 0.223 |
| `calippso(r=1.7)` (`Q6<0.30`‡) | 32, 64, 128, 256 | 0.62868 ± 0.00086 | 0.63232 ± 0.00119 | 0.63541 ± 0.00150 | 0.64207 ± 0.00219 | **19.03–37.81 / 2** | 1.361 ± 0.146 |
| `ep(tau=2)` (`Q6<0.30`) | 32, 64, 128 | 0.63400 ± 0.00085 | 0.63448 ± 0.00121 | 0.63491 ± 0.00154 | 0.63584 ± 0.00228 | 3.94–4.46 / 1 | 1.238 ± 0.167 |

Notice the dramatic `chi2/dof = 19.03–37.81 / 2` for `CALiPPSO(r=1.7)` once $N=256$ (`n=19`) is included: both `VA-max` and `CALiPPSO` appear flat around `0.618–0.621` over $N=32\text{--}64$ before bending sharply upward at $N=128\text{--}256$. That demonstrates the $N=32\text{--}128$ window is **not yet asymptotic**, so we do not claim a narrow $N\to\infty$ value for $\phi_{J0}$.

---

## 6. Explicit Scope, Caveats & What Remains Open

1. **Finite-$N$ ceiling:** Hop-free exact VA-max reaches $N=128$ ($n=14$ contiguous seeds `1..14`, `14/14` LP-jammed, `0` hops), fixed-box CALiPPSO reaches $N=256$ ($n=19$, `18/19` LP-jammed), and LS reaches $N=256$ ($n=5$). Reaching $N=512\text{--}4096$ with an $O(N\log N)$ sparse solver / direct-factorization active-set QP would be required to resolve the $N\ge 128$ crossover seen in CALiPPSO(`r=1.7`).
2. **Non-proof of concentration:** Decreasing $\mathrm{Var}(\phi_J)$ ($\beta \approx 1.84$ for VA-max $N=32\text{--}128$; $\beta \approx 1.36$ and $N\mathrm{Var} \approx 0.0035\text{--}0.0039$ for CALiPPSO $N=64\text{--}256$) is empirical finite-$N$ evidence consistent with self-averaging, **not** a rigorous proof of $N\to\infty$ concentration.
3. **Nonsmooth branching sensitivity:** Exact VA-max trajectories can split across distinct jammed basins on isolated seeds under small changes in step size or floating-point rounding (`1/5` at $N=64$ in `convergence.csv`), shifting individual endpoints without shifting the ensemble mean materially.
4. **Protocol stopping caveats:** `ls` stops at `max_col=20000*N` ($P\sim 2\text{--}8\times 10^3$, `0.8–4.5e-4` below jamming per `polish_check.csv`) and lacks `Q6` in `results.csv`; `ep(tau=2)` stops `3e-6–2e-4` below jamming; `harm` times out on difficult seeds at `N=32, 64` (potential selection bias toward faster seeds).
5. **Unresolved question (ii) vs CALiPPSO/SLP:** While hop-free exact VA-max sits decisively below EP crunching, harmonic crunching ($N=64$), and fast LS, it is statistically tied with fixed-box CALiPPSO/SLP at $N=32\text{--}128$ (`CALiPPSO(r=1.7) - VA-max = -0.0006` to `-0.0014`, $p \ge 0.28$; `CALiPPSO(r=2.2) - VA-max = +0.0005` to `+0.0019`, $p \ge 0.41$). Whether exact VA-max and fixed-box CALiPPSO converge to the same $\phi_{J0}$ as $N\to\infty$, or whether one strictly undercuts the other, remains open.

---

## 7. Reproduction

Run `bash reproduce.sh` from the submission directory (single-threaded, compiles `va_max.cpp`, `lerner_ed.cpp`, and `other_protocols.cpp` with `-Wall -Wextra`, runs `test_rlg_qp.py`, `test_validation.py`, `polish_check.py`, `merge_data.py`, and `analyze.py`). Key files:
- Solvers: `va_max.cpp`, `lerner_ed.cpp`, `other_protocols.cpp`, `verify_and_slp.py`
- Runners & checks: `shard_va.py`, `shard_fast.py`, `shard_cal_tmo.py`, `run_lerner_ed.py`, `run_suite.py`, `polish_check.py`, `test_validation.py`, `test_rlg_qp.py`, `merge_data.py`, `analyze.py`, `reproduce.sh`
- Data: `data/results.csv` (2,512 rows, with explicit `n_hops` and `hop_sizes` columns), `data/convergence.csv` (115 hop-free rows), `data/polish_check.csv` (25 rows), plus individual shard CSVs `data/sh_*.csv`
- Figures: `figs/fss_and_comparison.png`, `figs/distributions_and_pairs.png`
