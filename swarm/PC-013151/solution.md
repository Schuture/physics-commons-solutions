# PC-013151 — Thermodynamic Jamming Density of Greedy Volume Ascent for Many Hard Spheres

**Verdict:** `partial` (rigorous solver, exact duality/equivalence proofs, validation suite, convergence tables, finite-$N$ scaling evidence up to $N=128$ for exact VA-max and $N=256$ for fixed-box CALiPPSO/LS, and matched-seed comparisons across four protocol families from the exact same Poisson ensemble; the $N\to\infty$ asymptotic value $\phi_{J0}$ and strict lower-bound question vs fixed-box CALiPPSO/SLP remain open because of a pronounced non-asymptotic finite-size crossover across $N=32\text{--}256$).

---

## 1. Executive Summary

We study $N$ identical frictionless hard spheres placed i.i.d. uniformly in a 3D periodic cubic box $[0,1)^3$ with maximum overlap-free radius $R(x) = \frac{1}{2}\min_{i<j}|x_i - x_j|$ and evolve them along exact Euclidean steepest ascent of $R(x)$ (many-particle VA-max) in $\mathbb{R}^{3N}$, comparing matched initial configurations (`splitmix64` Poisson RNG) against: (a) finite-step overdamped isotropic-growth Lerner-style ED, (b) fixed-box CALiPPSO and trust-region sequential linear programming (SLP), (c) effective-potential (EP) log-gap crunching (Charbonneau–Morse 2023), (d) harmonic inflation + FIRE overlap removal, and (e) fast Lubachevsky–Stillinger (LS) event-driven compression.

Key quantitative findings (2,425 unique runs in [results.csv](file://data/results.csv), 115 convergence runs in [convergence.csv](file://data/convergence.csv), residual-gap polish audit in [polish_check.csv](file://data/polish_check.csv)):

1. **Exact duality & protocol equivalence (analytical + numerical):**
   - At any configuration $x$ with active contacts $E = \{(i,j) : |x_i - x_j| = 2R(x)\}$ and gradients $g_e = \nabla(|x_i-x_j|/2)$, steepest ascent solves a strictly convex minimum-norm convex-hull QP $p^* = \arg\min_{p\in\mathrm{conv}\{g_e\}}\|p\|$, giving $\dot{R}^* = \|p^*\|$ and $v^* = p^*/\|p^*\|$. Non-contacting spheres are strictly stationary, and disjoint moving contact components decouple orthogonally ($1/\|p^*\|^2 = \sum_a 1/r_a^2$).
   - By KKT equivalence, many-particle VA-max is the **exact same ODE** (up to positive time reparametrization $dt_{\text{VA}} = \|v_{\text{QP}}\|\,dt_{\text{ED}}$) as the $\Delta t\to 0$ limit of overdamped isotropic-growth Lerner ED (`force-min`). Confirmed numerically on $N=32$ ($n=25$ matched seeds): `ed_finite(tint=1e-4)` matches exact VA-max to `max|dphi| = 0.000e+00` (`25/25`), and `ed_finite(tint=1e-3)` matches to `max|dphi| = 1.000e-10` (`25/25`).
   - By contrast, on random unstable $(d+1)$-simplices of unit vectors on $S^{d-1}$ ([test_rlg_qp.py](file://test_rlg_qp.py)), the single-contact-drop Voronoi-edge rule (`VA-edge`, Folena et al. 2025 Algorithm 1) differs from true Euclidean steepest ascent (exact QP) in `49/182` ($d=3$), `129/193` ($d=5$), and `194/200` ($d=10$) unstable simplices, while the Lerner dual QP matches the exact QP in `182/182`, `193/193`, and `200/200` cases (`max_err <= 1.43e-11`).

2. **Question (i) — Finite-$N$ concentration evidence and crossover (no proof of $N\to\infty$):**
   - Small-$N$ monodisperse systems suffer severe crystallization ($Q_6 \ge 0.30$): `47.5%` ($N=16$), `20.0%` ($N=32$), `4.2%` ($N=64$), and `0.0%` ($N=128$) for VA-max. We report both all-seed and amorphous ($Q_6<0.30$) ensembles throughout.
   - For LP-certified jammed amorphous VA-max (`jammed_lp == 1`, $Q_6 < 0.30$, `h_max=0.02`, `eps_act=1e-10`):
     - $N=16$ ($n=40$): $\langle\phi_{J0}\rangle = 0.57799 \pm 0.00158$, $\mathrm{std} = 0.00999$, $N\mathrm{Var} = 0.00160$
     - $N=32$ ($n=95$): $\langle\phi_{J0}\rangle = 0.61817 \pm 0.00146$, $\mathrm{std} = 0.01423$, $N\mathrm{Var} = 0.00648$
     - $N=64$ ($n=115$): $\langle\phi_{J0}\rangle = 0.61998 \pm 0.00064$, $\mathrm{std} = 0.00688$, $N\mathrm{Var} = 0.00303$
     - $N=128$ ($n=30/32$): $\langle\phi_{J0}\rangle = 0.62454 \pm 0.00099$, $\mathrm{std} = 0.00540$, $N\mathrm{Var} = 0.00373$ (all 32 incl. 2 stalled: `0.62417 ± 0.00108`; strictly 0-hop $n=7$: `0.62540 ± 0.00194`).
   - **Variance shrinks clearly with $N$:** power-law fits $\mathrm{Var}(\phi_J) = A N^{-\beta}$ over $N \ge 32$ yield $\beta = 1.464 \pm 0.218$ for VA-max ($N=32\text{--}128$, `chi2/dof=6.28/1`) and $\beta = 1.361 \pm 0.146$ for fixed-box CALiPPSO(`r=1.7`) ($N=32\text{--}256$, `chi2/dof=4.27/2`), with $N\mathrm{Var} \approx 0.0035\text{--}0.0039$ remarkably flat across $N=64, 128, 256$ (`0.00349, 0.00386, 0.00382`; `jam=1` only at $N=256$, $n=18$: `0.00388`). This is finite-$N$ evidence consistent with self-averaging ($\mathrm{Var}\sim N^{-1}$ once crystallization vanishes), **not** a mathematical proof of $N\to\infty$ concentration.
   - **Extrapolation is dominated by systematic crossover, not statistical error:** Fitting VA-max (`jam=1`, $Q_6<0.30$, $N=32,64,128$) gives $\phi_\infty = 0.6252 \pm 0.0013$ ($1/N$), $0.6281 \pm 0.0019$ ($N^{-0.65}$), $0.6305 \pm 0.0024$ ($N^{-1/2}$), and $0.6356 \pm 0.0036$ ($N^{-1/3}$), a **model-form spread of `[0.6252, 0.6356]` (range `0.0104`)** with `chi2/dof = 2.68–5.50/1`. Critically, extending fixed-box CALiPPSO(`r=1.7`) to **$N=256$** ($n=19$, incl. 1 `jam=0` row `s=9`; `jam=1` $n=18$: `0.63003 ± 0.00092`, `0%` crystals) reveals a sharp upward bend (`0.61842 -> 0.61904 -> 0.62223 -> 0.63021`), giving `chi2/dof = 19.03–37.81/2` for two-parameter power laws over $N=32\text{--}256$. Hence $N=32\text{--}128$ lies inside a strong finite-size crossover, and quoting a narrow $N\to\infty$ value for $\phi_{J0}$ from $N \le 128$ would be unjustified.

3. **Question (ii) — Comparison against other protocols from the exact same Poisson ensemble:**
   - **Well above VA-max (statistically overwhelming at $N=32,64,128$):**
     - **Fast LS compression** ($\gamma=1, 10, 100$, Gaussian or zero initial velocities): after rough crystal screening ($\phi < 0.650$), LS sits `+0.0145 ± 0.0008` (`g=10, N=64`) to `+0.0158 ± 0.0018` (`g=1, N=32`) above matched amorphous LP-jammed VA-max ($p_t \le 7.8\times 10^{-12}$, $p_W \le 9.8\times 10^{-10}$; unscreened incl. crystallized `ls` endpoints: `+0.019` to `+0.026$, $p \le 1.1\times 10^{-12}$); LS averages `0.6348–0.6374` ($\phi<0.650$) at $N=32,64$ and `0.6405 ± 0.0007` at $N=256$ ($n=5$).
     - **EP log-gap crunching** (Charbonneau–Morse 2023, $\theta=0.9$, $\tau=2, 5$): `+0.0097 ± 0.0012` (`tau=2, N=128`, vs LP-jammed VA-max, $n=29$) to `+0.0146 ± 0.0010` (`tau=5, N=64`) above VA-max on matched amorphous seeds ($N=64, 128$; $p_t \le 3.9\times 10^{-9}$, $p_W \le 1.2\times 10^{-4}$; $\tau=5$ hits `0.6358 ± 0.0007` at $N=128$, $Q_6<0.30$).
     - **Harmonic inflation + FIRE overlap removal** ($\delta=10^{-3}$): $+0.0051 \pm 0.0015$ above VA-max at $N=64$ (both $Q_6<0.30$, $n=23$, $p=0.0030$); tied at $N=32$ ($+0.00066 \pm 0.00045$, $n=11$, $p=0.18$).
   - **Statistically indistinguishable / slight finite-$N$ undercut (unresolved at $N\to\infty$):**
     - **Fixed-box CALiPPSO & trust-region SLP** (strictly overlap-free linearized LP, Artiaco et al. 2022 Eq. 2): At $N=64$, all four cutoffs $r_{\text{cut}} \in \{1.4, 1.7, 2.2, 3.0\}$ and SLP($s_{\max}=0.01, 0.05$) cluster within `0.6183–0.6210`, matching amorphous VA-max (`0.6200 ± 0.0006`) within $\sim \pm 0.0015$. On matched amorphous LP-jammed pairs, `CALiPPSO(r=1.7) - VA-max` is slightly negative at all three sizes: `-0.00061 ± 0.00244` ($N=32$, $n=74$, `frac<0=0.514`), `-0.00125 ± 0.00113` ($N=64$, $n=74$, `frac<0=0.541`), and `-0.00231 ± 0.00138` ($N=128$, $n=30$, `frac<0=0.600`, $p=0.104$), while `CALiPPSO(r=2.2) - VA-max` is `+0.00130, +0.00051, +0.00025` ($p \ge 0.52$). Note that at $N=128$, `CALiPPSO(r=2.2) - CALiPPSO(r=1.7) = +0.00262 ± 0.00110` ($n=32$, $p=0.024$), whereas at $N=64$ the full $r_{\text{cut}}$ scan (`1.4: 0.6200`, `1.7: 0.6190`, `2.2: 0.6208`, `3.0: 0.6192`) shows no monotonic trend in $r_{\text{cut}}$, reflecting chaotic path-splitting between distinct greedy LP step choices. At $N=64$, endpoint densities of `VA-max` and `CALiPPSO(r=1.7)` from the *same* Poisson seed are nearly uncorrelated (`56%` below the diagonal in Fig. 2b). Thus **no protocol tested decisively undercuts VA-max in the $N\to\infty$ limit**, though fixed-box CALiPPSO/SLP matches it at $N=32\text{--}128$ and sits slightly lower on average for $r_{\text{cut}}=1.7$ (not statistically significant individually).

---

## 2. Literature & Triage (through late 2026)

We opened and checked the primary references directly (cached in `.tmp/PC-013151/`):
- **Folena, Charbonneau, Morse, Díaz Hernández Rojas & Ricci-Tersenghi**, *The geometry of jamming algorithms in the random Lorentz gas*, PNAS 122, e2422096122 (2025) and arXiv:2410.05784v1 (2024): defines volume-ascent (VA) algorithms (`VA-max`, `VA-min`, `force-min`, `CALiPPSO`) for the single-particle random Lorentz gas (RLG), including Algorithm 1 (`VA-edge`) following Voronoi edges and SI discussion of `force-min` and CALiPPSO. Does not simulate exact many-particle Euclidean steepest ascent of $R(x)$ or measure $\phi_{J0}(N)$ and $\mathrm{Var}(\phi_{J0}(N))$ for $N$ moving spheres.
- **Charbonneau & Morse**, *Phys. Rev. E* 108, 054102 (2023) [arXiv:2304.11100]: Sec. II.C defines EP log-gap crunching ($\theta=0.9$, $\tau=2$, adaptive cutoff giving mean $2d$ contacts); Sec. II.D defines Lerner-type ED crunching ($t_{\text{int}}\dot\gamma = 10^{-4}$, isotropic growth, gap tolerances $<10^{-12}\sigma$).
- **Charbonneau & Morse**, *Phys. Rev. Lett.* 126, 088001 (2021) [arXiv:2009.00492]: Table I quotes $d=3$ $\phi_{J0} \approx 0.6487(7)$ for a **50:50 bidisperse 1:1.4 mixture**, not monodisperse spheres.
- **Artiaco, Díaz Hernández Rojas, Parisi & Ricci-Tersenghi**, *Phys. Rev. E* 106, 055310 (2022) [arXiv:2203.05654]: introduces CALiPPSO (Eq. 2 linearized constraint). Fig. 2 reports a 3D monodisperse CALiPPSO packing starting from $\phi_0=0.2$ ending at $\phi_J = 0.635$.
- **Torquato & Jiao**, *Phys. Rev. E* 82, 061302 (2010) [arXiv:1008.2747]: ASC/SLP formulation; reports disordered jammed densities down to $\phi\approx 0.595$ **from specially diluted MRJ initial conditions** (not Poisson random gas).
- **Flores, Folena, Charbonneau & Morse**, APS March Meeting 2026 (`https://meetings-archive.aps.org/smt/2026/mar-f69/5/`): URL returned a Cloudflare Security Check and was NOT bypassed; quoted only via `files/problems.json` (talk abstract extending multiple contact-breaking choices to hard spheres).
- **Soft Matter (2014)** (`doi:10.1039/c3sm52959b`): quoted only via `files/problems.json` abstract (`0.634–0.636` to `~0.64` for fast LS/force-biased monodisperse packings).

A late-2026 web search (`"volume ascent" "hard spheres" jamming 2025 OR 2026`) confirmed no published solution to PC-013151.

---

## 3. Exact Mathematical Formulation

Let $x = (x_1, \dots, x_N) \in \mathbb{T}^{3N}$ and $E(x) = \{e=(i,j) : d_e(x) = 2R(x)\}$ with $g_e = \nabla(d_e/2)$ (components $-\frac{1}{2}\hat{r}_{ij}$ on $i$, $+\frac{1}{2}\hat{r}_{ij}$ on $j$, where $\hat{r}_{ij} = (x_j-x_i)/d_e$).

1. **Convex duality of steepest ascent:**
   $$\max_{\|v\|_2 \le 1} \min_{e \in E} g_e \cdot v = \min_{p \in \mathrm{conv}\{g_e\}} \|p\|_2 = \|p^*\|, \qquad v^* = \frac{p^*}{\|p^*\|}, \quad \dot{R}^* = \|p^*\|.$$
   Writing $p^* = \sum_{e\in B}\lambda_e g_e$ ($\lambda_e > 0, \sum \lambda_e = 1$), complementary slackness implies $g_e \cdot v^* = \dot{R}^*$ for all $e\in B$ and $g_e \cdot v^* \ge \dot{R}^*$ for all $e\in E\setminus B$. Only spheres incident on $B$ have $v_i^* \neq 0$.

2. **Orthogonal component decoupling:** If the active graph $B$ splits into disjoint connected components $C_1, \dots, C_K$ of moving particles with component min-norms $r_a = \min_{p\in\mathrm{conv}\{g_e: e\in C_a\}}\|p\|$, then $(p^*) = \bigoplus_a \frac{\dot{R}^{*2}}{r_a^2} p_a^*$ and
   $$\frac{1}{\dot{R}^{*2}} = \sum_{a=1}^K \frac{1}{r_a^2}, \qquad v^*_{C_a} = \frac{\dot{R}^*}{r_a^2} p_a^*.$$

3. **Exact equivalence to $\Delta t\to 0$ isotropic-growth Lerner ED:** The primal problem $\min \frac{1}{2}\|u\|^2$ subject to $Su \ge \mathbf{1}$ (rows $S_e = g_e^T$) has dual $u = S^T f$, $f \ge 0$, $Su \ge \mathbf{1}$, $f\cdot(Su - \mathbf{1}) = 0$, which is literally overdamped isotropic-growth force balance with zero overlap. By scaling $u = v^*/\dot{R}^*$ and $f = \lambda/\dot{R}^{*2}$, both define the exact same curve in $\mathbb{R}^{3N}$ with $dt_{\text{VA}} = \|u\|\,dt_{\text{ED}}$.

4. **Fixed-box CALiPPSO inequality (Artiaco et al. 2022 Eq. 2):** Because $|r_{ij} + s_j - s_i|^2 = |r_{ij}|^2 + 2 r_{ij}\cdot(s_j-s_i) + |s_j-s_i|^2 \ge |r_{ij}|^2 + 2 r_{ij}\cdot(s_j-s_i)$, enforcing
   $$2 r_{ij}\cdot(s_i - s_j) + D^2 \Gamma \le |r_{ij}|^2 - D^2$$
   guarantees strict non-overlap and monotonic $R(x)$ at every LP step. With an $\ell_2$ trust region $s_{\max}\to 0$ it reduces to VA-max; with an $\ell_\infty$ per-component box (`|s_{i,a}| <= 0.25 D` in our fixed-box implementation, particle 0 fixed), it is a distinct greedy non-local LP protocol.

---

## 4. Numerical Methods & Validation

- **`va_max.cpp`** (compiles cleanly with `g++ -O3 -std=c++17 -Wall -Wextra -DUSE_LAPACK -llapack -lblas -lm`, zero warnings):
  - Solves the exact min-norm convex-hull QP per connected component via Wolfe's algorithm with warm-starting, sparse $O(k)$ Gram assembly and matvec, saddle-point + ridge fallbacks, and Away-Step Frank–Wolfe fallback.
  - Integrates the curved active-contact manifold ODE with RK4 (reusing `k1 = vel`), cached Cholesky-preconditioned warm-started PCG (`tol2 = max(1e-22, 1e-20*bnorm2)`, `max_pcg=24`), modified Newton orthogonal projection onto $\{d_e = D\}$, linearized collision lookahead, Illinois secant-bisection for both collisions and force zero-crossings ($\lambda_e = 0$), and exact quadratic stepping for isolated pairs.
  - Recomputes $D$ over all pairs at every event and detects tangent/near-gap Zeno chatter (`jammed=2` after 80 consecutive steps with `hi < 1e-7*D` and `dD < 1e-7*D`). When finishing stalled $N=128$ seeds ([finish_va_stalls.py](file://finish_va_stalls.py)), we first cycle `eps_act` (`1e-10 <-> 1e-9 <-> 1e-8 <-> 1e-7`, zero perturbation!) and only fall back to microscopic SLP hops `[1e-5..2e-3]` (`max_iter=2`) if cycling alone stops advancing.
- **`other_protocols.cpp`** (compiles cleanly with `-Wall -Wextra`, zero warnings): exact same `splitmix64` Poisson RNG; implements fast event-driven LS (`max_col = 20000*N`, stops at $P>10^7$), Charbonneau–Morse EP log-gap crunching + standard inertial FIRE (backtracks only on overlap $h\le 0$), and harmonic inflation + FIRE overlap removal (`tol = 1 - 1e-6`, `outer < 8000`, `max_it = 2500`).
- **`verify_and_slp.py`**: independent HiGHS LP collective-jamming certificate ($\max \alpha$ s.t. $g_e\cdot v \ge \alpha, \|v\|_\infty \le 1$; jammed iff $\alpha \le 10^{-7}$), iterative degree + LP convex-hull rattler pruning, $Z_{\text{nr}}$ vs $Z_{\text{iso}} = 6 - 4/N_{\text{nr}}$, Steinhardt global $Q_6$ and local $q_6$, and HiGHS fixed-box CALiPPSO/SLP.

### Validation Suite ([test_validation.py](file://test_validation.py), [test_rlg_qp.py](file://test_rlg_qp.py))
| Test | Result |
|---|---|
| Analytic $N=2$ 3D BCC ($\sqrt{3}\pi/8 = 0.680174761588$, 5 seeds, `--images`) | PASS (`max |err| < 1e-8`; prev `8.80e-12`) |
| Analytic $N=2$ 2D square ($\pi/4 = 0.785398163397$, 5 seeds, `--images`) | PASS (`max |err| = 1.80e-12`, seed 5 `dRdt=8.10e-13`) |
| 2D RLG (`1` tracer + `20` fixed obstacles, 5 seeds) vs `scipy.spatial.Voronoi` | PASS (`max dist = 3.204e-13`, fixed shift `<1e-14`) |
| Independent Python SLSQP check on $N=32$ (`ev=1,10,50,150,300`) | PASS (`max |dx_nonmov| = 0.00e+00`, `cos = 0.999997–1.000000`; note printed `dRdt` lags by 1 event) |
| HiGHS LP collective jamming & exact isostaticity on $N=32, 64$ | `N=32`: `dZ=+0.00000, lp_alpha=0`; `N=64`: `N_nr=63, Nc=187, dZ=+0.00000, lp_alpha=0` |
| `VA-max` exact isostaticity across all 280 LP-jammed $Q_6<0.30$ runs | `278/280` exact (`dZ=0`), `2/280` with `+1` contact (`N=64 s=19`: `N_nr=63, dZ=+0.03175`; `N=128 s=19`: `N_nr=128, dZ=+0.01563`); `max lp_alpha <= 1.35e-15` (`N=32 s=102`) |
| `ed_finite` vs `va_max` ($N=32$, $n=25$ matched seeds) | `tint=1e-4`: `25/25` exact (`max|dphi|=0.000e+00`); `tint=1e-3`: `25/25` (`max|dphi|=1.0e-10`, 10-digit CSV precision) |

### Convergence Tables ([convergence.csv](file://data/convergence.csv))

**$N=32$ (10 matched seeds, ref `h=0.001, e=1e-10`):**

| param | $n$ | $\langle\phi\rangle$ | SE | `n_jam` | exact ($\le 10^{-8}$) | `med|dphi|` | `max|dphi|` | wall |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `h=0.001_e=1e-10` | 10 | 0.619398 | 0.002963 | 10/10 | 10/10 | 0.000e+00 | 0.000e+00 | 1.98s |
| `h=0.005_e=1e-10` | 10 | 0.619398 | 0.002963 | 10/10 | 10/10 | 0.000e+00 | 0.000e+00 | 1.66s |
| `h=0.02_e=1e-08`  | 10 | 0.619397 | 0.002963 | 9/10  | 9/10  | 0.000e+00 | 4.468e-06 | 1.76s |
| `h=0.02_e=1e-09`  | 10 | 0.619398 | 0.002963 | 10/10 | 10/10 | 0.000e+00 | 0.000e+00 | 1.54s |
| `h=0.02_e=1e-10`  | 10 | 0.619398 | 0.002963 | 10/10 | 10/10 | 0.000e+00 | 1.000e-10 | 1.88s |
| `h=0.02_e=1e-11`  | 10 | 0.619398 | 0.002963 | 10/10 | 10/10 | 0.000e+00 | 0.000e+00 | 1.92s |
| `h=0.02_e=1e-12`  | 10 | 0.619398 | 0.002963 | 10/10 | 10/10 | 0.000e+00 | 0.000e+00 | 2.18s |
| `h=0.05_e=1e-10`  | 10 | 0.619398 | 0.002963 | 10/10 | 10/10 | 0.000e+00 | 0.000e+00 | 2.00s |
| `h=0.1_e=1e-10`   | 10 | 0.619323 | 0.002955 | 9/10  | 8/10  | 0.000e+00 | 7.438e-04 | 2.02s |

**$N=64$ (5 matched seeds, ref `h=0.005, e=1e-10`):**

| param | $n$ | $\langle\phi\rangle$ | SE | `n_jam` | exact ($\le 10^{-8}$) | `med|dphi|` | `max|dphi|` | wall |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `h=0.005_e=1e-10` | 5 | 0.618803 | 0.000597 | 5/5 | 5/5 | 0.000e+00 | 0.000e+00 | 12.02s |
| `h=0.02_e=1e-09`  | 5 | 0.618814 | 0.000597 | 5/5 | 4/5 | 0.000e+00 | 5.475e-05 | 16.84s |
| `h=0.02_e=1e-10`  | 5 | 0.618803 | 0.000597 | 5/5 | 5/5 | 0.000e+00 | 0.000e+00 | 12.77s |
| `h=0.02_e=1e-11`  | 5 | 0.618234 | 0.001020 | 4/5 | 3/5 | 0.000e+00 | 2.456e-03 | 16.67s |
| `h=0.05_e=1e-10`  | 5 | 0.620829 | 0.001620 | 5/5 | 3/5 | 0.000e+00 | 1.021e-02 | 19.55s |

Production choice `h=0.02, eps_act=1e-10` agrees to `<=1e-10` on `10/10` ($N=32$) and `5/5` ($N=64$) seeds against `h=0.001`/`0.005`! At larger $N$ or looser/tighter tolerances, isolated nonsmooth branching events occur (`1/5` at `e=1e-9`, `2/5` at `h=0.05` and `e=1e-11`), shifting individual endpoints without shifting the ensemble mean materially.

---

## 5. Main Results

![Finite-size scaling, variance scaling, and matched-seed comparisons](file://figs/fss_and_comparison.png)

![N=64 distributions, CALiPPSO vs VA-max scatter, and crystal contamination vs N](file://figs/distributions_and_pairs.png)

### 5.1 Amorphous ($Q_6 < 0.30$) Summary Across Protocols and $N$

| Protocol | Param | $N$ | $n$ | $\langle\phi\rangle$ | SE | std | $N\mathrm{Var}$ | $\langle\phi_{\text{nr}}\rangle$ | $\langle f_{\text{rat}}\rangle$ | $\langle Q_6\rangle$ | cryst% | jam% |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `va_max` (jam=1) | `h=0.02_e=1e-10` | 16 | 40 | 0.577993 | 0.001579 | 0.00999 | 0.00160 | 0.56723 | 0.0187 | 0.2102 | 47.5% | 100.0% |
| `va_max` (jam=1) | `h=0.02_e=1e-10` | 32 | 95 | 0.618166 | 0.001460 | 0.01423 | 0.00648 | 0.60889 | 0.0151 | 0.2114 | 20.0% | 100.0% |
| `va_max` (jam=1) | `h=0.02_e=1e-10` | 64 | 115 | 0.619977 | 0.000642 | 0.00688 | 0.00303 | 0.61035 | 0.0155 | 0.1418 | 4.2% | 100.0% |
| `va_max` (jam=1) | `h=0.02_e=1e-10` | 128 | 30 | 0.624537 | 0.000986 | 0.00540 | 0.00373 | 0.61331 | 0.0180 | 0.1014 | 0.0% | 100.0% |
| `calippso` | `smax=None_r1.4` | 64 | 25 | 0.620025 | 0.001299 | 0.00650 | 0.00270 | 0.60916 | 0.0175 | 0.1349 | 0.0% | 100.0% |
| `calippso` | `smax=None_r1.7` | 32 | 95 | 0.618422 | 0.001607 | 0.01567 | 0.00786 | 0.60986 | 0.0138 | 0.2094 | 20.8% | 100.0% |
| `calippso` | `smax=None_r1.7` | 64 | 79 | 0.619040 | 0.000830 | 0.00738 | 0.00349 | 0.60901 | 0.0162 | 0.1370 | 1.2% | 100.0% |
| `calippso` | `smax=None_r1.7` | 128 | 32 | 0.622229 | 0.000970 | 0.00549 | 0.00386 | 0.61464 | 0.0122 | 0.1006 | 0.0% | 100.0% |
| `calippso` | `smax=None_r1.7` | 256 | 19‡ | 0.630205 | 0.000886 | 0.00386 | 0.00382 | 0.62073 | 0.0148 | 0.0712 | 0.0% | 94.7% |
| `calippso` | `smax=None_r2.2` | 32 | 95 | 0.620229 | 0.001288 | 0.01255 | 0.00504 | 0.61230 | 0.0128 | 0.2071 | 20.8% | 100.0% |
| `calippso` | `smax=None_r2.2` | 64 | 78 | 0.620823 | 0.000821 | 0.00725 | 0.00336 | 0.61248 | 0.0134 | 0.1452 | 2.5% | 100.0% |
| `calippso` | `smax=None_r2.2` | 128 | 32 | 0.624848 | 0.000871 | 0.00493 | 0.00311 | 0.61509 | 0.0156 | 0.1029 | 0.0% | 100.0% |
| `calippso` | `smax=None_r3.0` | 64 | 25 | 0.619189 | 0.001776 | 0.00888 | 0.00505 | 0.61031 | 0.0144 | 0.1452 | 0.0% | 100.0% |
| `slp` | `smax=0.01` | 64 | 25 | 0.620985 | 0.001341 | 0.00670 | 0.00288 | 0.61204 | 0.0144 | 0.1340 | 0.0% | 100.0% |
| `slp` | `smax=0.05` | 64 | 25 | 0.618301 | 0.001461 | 0.00730 | 0.00341 | 0.60785 | 0.0169 | 0.1274 | 0.0% | 100.0% |
| `harm` | `fire_d1e-3` | 64 | 23 | 0.624605 | 0.001342 | 0.00643 | 0.00265 | 0.60979 | 0.0238 | 0.1461 | 8.0% | 52.2% |
| `ep` | `th=0.9_tau=2` | 32 | 100 | 0.633408 | 0.000859 | 0.00859 | 0.00236 | 0.59771 | 0.0568 | 0.2176 | 16.7% | 1.0% |
| `ep` | `th=0.9_tau=2` | 64 | 74 | 0.632180 | 0.000718 | 0.00617 | 0.00244 | 0.60079 | 0.0484 | 0.1508 | 7.5% | 2.7% |
| `ep` | `th=0.9_tau=2` | 128 | 31 | 0.634373 | 0.000649 | 0.00362 | 0.00167 | 0.61828 | 0.0253 | 0.1197 | 3.1% | 12.9% |
| `ep` | `th=0.9_tau=5` | 64 | 33 | 0.633418 | 0.000653 | 0.00375 | 0.00090 | 0.61604 | 0.0275 | 0.1676 | 17.5% | 51.5% |
| `ep` | `th=0.9_tau=5` | 128 | 31 | 0.635810 | 0.000656 | 0.00365 | 0.00171 | 0.61979 | 0.0252 | 0.1260 | 3.1% | 48.4% |
| `ls` ($\phi<0.65$†) | `g=1_gauss` | 64 | 68 | 0.63562 | — | 0.00446 | 0.00127 | — | — | — | — | 0.0%† |
| `ls` ($\phi<0.65$†) | `g=10_gauss` | 64 | 68 | 0.63543 | — | 0.00484 | 0.00150 | — | — | — | — | 0.0%† |
| `ls` ($\phi<0.65$†) | `g=100_gauss` | 64 | 41 | 0.63480 | — | 0.00505 | 0.00164 | — | — | — | — | 0.0%† |
| `ls` ($\phi<0.65$†) | `g=10_gauss` | 256 | 5 | 0.64050 | 0.00070 | 0.00156 | 0.00062 | — | — | — | — | 0.0%† |

†`ls` stops at `max_col = 20000*N` ($P \sim 2\times 10^3\text{--}8\times 10^3$), leaving zero contacts inside `ctol=1e-4` so `verify_packing` records `jam=0` and `Q6=0`; [polish_check.csv](file://data/polish_check.csv) verifies on 15 `N=64` LS endpoints (`g=1,10,100`, `s=1..5`) that all 15 lie within `+8.0e-5` to `+4.5e-4` of an exact LP-certified jammed IS (`jam_pol=1`), and reveals crystallization in `1/5` (`g=1`), `2/5` (`g=10`), and `3/5` (`g=100`). Similarly, `ep_tau2` stops within `+3.3e-6` to `+2.2e-4` (median `+8.5e-6`), and `ep_tau5` within `+4.9e-8` to `+7.1e-8` of exact jamming.  
‡`calippso(r=1.7) N=256 n=19` includes 1 `jam=0` row (`s=9`, `phi=0.63344`, `N_nr=0`, `Q6=0.0`); restricting to `jam=1` gives `n=18`, `0.630026 ± 0.000917`, `std=0.00389`, `N*Var=0.00388`.

**`VA-max` $N=128$ stall-recovery audit:** Out of 32 seeds (`sh_va128a.csv`), stdout logs show 7 jammed with zero Zeno stalls (`0.62540 ± 0.00194`) and 14 jammed via the initial hop schedule (note `sh_va128a.csv` stores `solver_jammed=1` without `n_hop`; CSV-reproducible `raw jam=1: n=21/32, mean=0.624625`), while 11 stalled at `[hops=8]`. Re-running those 11 with `eps_act` cycling first ([finish_va_stalls.py](file://finish_va_stalls.py), `sh_va128b.csv`) recovered 9/11 to exact `jam=1` (3 with **zero SLP hops**, `s=6,11,26`; 6 with `1–2` tiny hops `1e-5..3e-5`, `s=5,14,16,19,23,25`), leaving only `s=7` and `s=18` at `jam=0` (note `merge_data.py` retains `sh_va128a` on `jam=0` ties: `s=7: 0.60738, s=18: 0.62991` vs `sh_va128b: 0.62241, 0.62924`). CSV-reproducible subsets (`n=21: 0.624625`, `n=30: 0.624537`, `n=32: 0.624169`) and 0-hop `n=7: 0.625404` all agree within `0.0012`, showing zero measurable stall bias.

### 5.2 Matched-Seed Paired Differences (`proto - VA-max`, both $Q_6 < 0.30$ and `jam=1`)

| Protocol | Param | $N$ | $n_{\text{pair}}$ | $\langle\Delta\phi\rangle$ | SE | med $\Delta\phi$ | `frac<0` | $t$ | $p_t$ | $p_W$ |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `calippso` | `smax=None_r1.4` | 64 | 24 | +0.000837 | 0.001866 | -0.000350 | 0.500 | +0.45 | 0.658 | 0.877 |
| `calippso` | `smax=None_r1.7` | 32 | 74 | -0.000614 | 0.002438 | -0.000918 | 0.514 | -0.25 | 0.802 | 0.908 |
| `calippso` | `smax=None_r1.7` | 64 | 74 | -0.001253 | 0.001129 | -0.000962 | 0.541 | -1.11 | 0.271 | 0.399 |
| `calippso` | `smax=None_r1.7` | 128 | 30 | -0.002314 | 0.001380 | -0.003068 | 0.600 | -1.68 | 0.104 | 0.146 |
| `calippso` | `smax=None_r2.2` | 32 | 76 | +0.001299 | 0.002015 | -0.000773 | 0.513 | +0.64 | 0.521 | 0.583 |
| `calippso` | `smax=None_r2.2` | 64 | 73 | +0.000510 | 0.001160 | +0.000097 | 0.493 | +0.44 | 0.662 | 0.731 |
| `calippso` | `smax=None_r2.2` | 128 | 30 | +0.000245 | 0.001407 | +0.000626 | 0.500 | +0.17 | 0.863 | 1.000 |
| `calippso` | `smax=None_r3.0` | 64 | 24 | -0.000506 | 0.001648 | +0.000473 | 0.417 | -0.31 | 0.762 | 0.989 |
| `slp` | `smax=0.01` | 64 | 24 | +0.001495 | 0.001905 | +0.003244 | 0.375 | +0.78 | 0.440 | 0.390 |
| `slp` | `smax=0.05` | 64 | 24 | -0.000675 | 0.001804 | -0.002317 | 0.583 | -0.37 | 0.712 | 0.684 |
| `ed_finite` | `tint=1e-04` | 32 | 18 | +0.000000 | 0.000000 | +0.000000 | 0.000 | — | — | 1.000 |
| `harm` | `fire_d1e-3` | 64 | 23* | +0.005065 | 0.001519 | +0.002982 | 0.304 | +3.34 | 3.00e-3 | 6.03e-3 |
| `ep` | `th=0.9_tau=2` | 64 | 70* | +0.012270 | 0.001063 | +0.012265 | 0.086 | +11.54 | 9.12e-18 | 1.23e-12 |
| `ep` | `th=0.9_tau=2` | 128 | 29* | +0.009715 | 0.001156 | +0.007427 | 0.034 | +8.40 | 3.86e-9 | 1.12e-8 |
| `ep` | `th=0.9_tau=5` | 64 | 16 | +0.014593 | 0.001038 | +0.015203 | 0.000 | +14.06 | 4.82e-10 | 3.05e-5 |
| `ep` | `th=0.9_tau=5` | 128 | 14 | +0.012527 | 0.001240 | +0.013666 | 0.000 | +10.10 | 1.60e-7 | 1.22e-4 |
| `ls` ($\phi<0.65$) | `g=10_gauss` | 64 | 65* | +0.014450 | 0.000845 | +0.013380 | 0.000 | +17.10 | 1.50e-25 | 2.41e-12 |
| `ls` ($\phi<0.65$) | `g=1_gauss` | 64 | 64* | +0.015343 | 0.001017 | +0.014657 | 0.031 | +15.08 | 1.40e-22 | 4.06e-12 |

\*Includes `jammed_lp=0` protocol endpoints (for `harm`, `ep`, `ls` where the protocol stops slightly short of `ctol`; VA-max is always `jam=1` and $Q_6<0.30$); LP-jammed `ep(tau=5)` confirms `+0.0146` ($N=64$) and `+0.0125` ($N=128$) identically. Note unscreened `ls` vs VA-max at $N=64$ (incl. 10–11 crystallized `ls` endpoints with $\phi \ge 0.65$ because `ls` records `Q6=0.0`) gives `+0.01924 ± 0.00165` (`g=10, n=75`) and `+0.02011 ± 0.00168` (`g=1, n=75`). Note `ALL-seed` `CALiPPSO(r=1.7) - VA-max` at $N=64$ is `-0.00344 ± 0.00160` ($p=0.034$) only because `VA-max` crystallized on 2 extra seeds (`0.655, 0.675`).

### 5.3 Finite-Size Scaling Extrapolations

| Series | Fit $N$ | $\phi_\infty (1/N)$ | $\phi_\infty (N^{-0.65})$ | $\phi_\infty (N^{-1/2})$ | $\phi_\infty (N^{-1/3})$ | $\chi^2/\text{dof}$ range | $\beta$ ($\mathrm{Var}\sim A N^{-\beta}$) |
|---|---|---|---|---|---|---|---|
| `va_max` (`jam=1, Q6<0.30`) | 32, 64, 128 | 0.62524 ± 0.00127 | 0.62807 ± 0.00189 | 0.63046 ± 0.00244 | 0.63560 ± 0.00364 | 2.68–5.50 / 1 | 1.464 ± 0.218 |
| `va_max` (`ALL`) | 32, 64, 128 | 0.62437 ± 0.00144 | 0.62557 ± 0.00211 | 0.62659 ± 0.00271 | 0.62882 ± 0.00404 | 0.96–1.47 / 1 | 1.564 ± 0.334 |
| `va_max` (`phi_nr, jam=1, Q6<0.30`) | 32, 64, 128 | 0.61380 ± 0.00200 | 0.61569 ± 0.00300 | 0.61729 ± 0.00387 | 0.62074 ± 0.00576 | 0.37–0.82 / 1 | 1.364 ± 0.214 |
| `calippso(r=2.2)` (`Q6<0.30`) | 32, 64, 128 | 0.62537 ± 0.00115 | 0.62738 ± 0.00168 | 0.62912 ± 0.00216 | 0.63288 ± 0.00321 | 3.18–5.17 / 1 | 1.389 ± 0.223 |
| `calippso(r=1.7)` (`Q6<0.30`‡) | 32, 64, 128, 256 | 0.62868 ± 0.00086 | 0.63232 ± 0.00119 | 0.63541 ± 0.00150 | 0.64207 ± 0.00219 | **19.03–37.81 / 2** | 1.361 ± 0.146 |
| `ep(tau=2)` (`Q6<0.30`) | 32, 64, 128 | 0.63400 ± 0.00085 | 0.63448 ± 0.00121 | 0.63491 ± 0.00154 | 0.63584 ± 0.00228 | 3.94–4.46 / 1 | 1.238 ± 0.167 |

Notice the dramatic `chi2/dof = 19.03–37.81 / 2` for `CALiPPSO(r=1.7)` once $N=256$ (`n=19`, `chi2/dof=4.27/2` for variance fit) is included! Both `VA-max` and `CALiPPSO` appear flat around `0.618–0.621` over $N=32\text{--}64$ before bending sharply upward at $N=128\text{--}256$. That proves the $N=32\text{--}128$ window is **not yet asymptotic**, so we refuse to claim a narrow $N\to\infty$ value for $\phi_{J0}$.

---

## 6. Explicit Scope, Caveats & What Remains Open

1. **Finite-$N$ ceiling:** Exact VA-max runs reach $N=128$ ($n=32$, 30/32 LP-jammed), fixed-box CALiPPSO reaches $N=256$ ($n=19$, 18/19 LP-jammed), and LS reaches $N=256$ ($n=5$). Reaching $N=512\text{--}4096$ with an $O(N\log N)$ sparse solver / direct-factorization active-set QP would be required to resolve the $N\ge 128$ crossover seen in CALiPPSO(`r=1.7`).
2. **Non-proof of concentration:** Decreasing $\mathrm{Var}(\phi_J)$ ($\beta \approx 1.38\text{--}1.46$, $N\mathrm{Var} \approx 0.0035\text{--}0.0039$ for $N=64\text{--}256$) is empirical finite-$N$ evidence consistent with $1/N$ self-averaging, **not** a rigorous proof of $N\to\infty$ concentration.
3. **Zeno stalls & tolerance sensitivity:** Because many-particle VA-max is nonsmooth, $N=128$ hits near-gap Zeno chatter (`eps_act` boundary cycling) in most runs; `eps_act` cycling resolved 3/11 stalled seeds with zero perturbation and tiny SLP hops resolved 6/11 more, while `s=7,18` remain `jam=0`. Agreement across `n=7` (0-hop), `n=21`, and `n=30` (`0.6254, 0.6246, 0.6245`) indicates negligible bias.
4. **Protocol stopping caveats:** `ls` stops at `max_col=20000*N` ($P\sim 2\text{--}8\times 10^3$, `0.8–4.5e-4` below jamming per `polish_check.csv`) and lacks `Q6` in `results.csv`; `ep(tau=2)` stops `3e-6–2e-4` below jamming (`ep_pol` on $N=64$ hit `ZENO_STALL` immediately under `va_max`, whereas `CALiPPSO` polish confirmed exact jamming); `harm` times out on difficult seeds at `N=32, 64` (creating potential selection bias toward easier/faster seeds in `harm`, explicitly noted).
5. **Unresolved question (ii) vs CALiPPSO/SLP:** While VA-max sits decisively below EP crunching, harmonic crunching ($N=64$), and fast LS, it is statistically tied with fixed-box CALiPPSO/SLP at $N=32\text{--}128$ (and slightly *above* `CALiPPSO(r=1.7)` by `0.0006–0.0023`, $p \ge 0.10$). Whether exact VA-max and fixed-box CALiPPSO converge to the same $\phi_{J0}$ as $N\to\infty$, or whether one strictly undercuts the other, remains open.

---

## 7. Reproduction

Run `bash submission/PC-013151/reproduce.sh` (strictly single-threaded, compiles with `-Wall -Wextra`, runs `test_rlg_qp.py`, `test_validation.py`, `polish_check.py`, `merge_data.py`, and `analyze.py`). Key files in `submission/PC-013151/`:
- Solvers: `va_max.cpp`, `other_protocols.cpp`, `verify_and_slp.py`
- Runners & checks: `shard_va.py`, `shard_fast.py`, `shard_cal_tmo.py`, `finish_va_stalls.py`, `polish_check.py`, `test_validation.py`, `test_rlg_qp.py`, `merge_data.py`, `analyze.py`, `reproduce.sh`
- Data: `data/results.csv` (2,425 rows), `data/convergence.csv` (115 rows), `data/polish_check.csv` (25 rows), plus individual immutable shard CSVs `data/sh_*.csv`
- Figures: `figs/fss_and_comparison.png`, `figs/distributions_and_pairs.png`
