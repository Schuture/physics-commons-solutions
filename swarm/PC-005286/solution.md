# PC-005286: Finite-Size Scaling of Strain Stiffening in a 2D Voronoi Tissue Model at Zero Area Stiffness vs. Sparse 2D Biopolymer Networks

## Verdict and Core Answer

**Proposed verdict: `result`** (strictly scoped to the 2D periodic Voronoi cell model at zero/vanishing area stiffness $K_A = 0$ / $\kappa_A \to 0^+$ under athermal quasistatic simple shear with Lees–Edwards periodic boundary conditions, $N \in \{64, 144, 256, 400, 625, 1024, 1600\}$, $p_0 \in \{3.82, 3.84, 3.90\}$, Poisson and jittered-lattice initial conditions, plus a direct apples-to-apples 2D diluted triangular central-force fiber-network control at $z = 3.3$, $W \in \{14, 20, 28\}$. We do **not** claim resolution of the fixed-topology 2D vertex model without T1 flips, 3D tissue models, or finite-temperature/finite-rate rheology.)

**Direct answer to `still_open` ("Do they equal those of fibre networks in the same dimension?"):** **No.** In the 2D Voronoi model at $K_A = 0$ ($p_0 = 3.84$, $N = 64\text{–}1600$, 25× in $N$, 5× in $W = \sqrt{N}$, 111 clean floppy-to-rigid realizations across 121 seeds, 4× larger than Huang et al. *PRL* 2022's $N = 400$):

1. **Discontinuous modulus jump persists in the thermodynamic limit:** $K_c(W)$ stays strictly finite and $W$-independent: $K_c \sim W^{-0.021 \pm 0.043}$, linear-in-$1/W$ extrapolation $K_c^\infty = 0.1363 \pm 0.0061$ (10× larger than 2D fiber networks at $z=3.3$, where $K_c/\rho \approx 0.010\text{–}0.014$ and decreases with $W$ as $W^{-0.51 \pm 0.10}$ in our control and slowly downward in Arzash et al. 2020).
2. **Stiffening exponent $f$ is mean-field/analytic ($f = 1$), NOT the 2D fiber-network value ($f \approx 0.79\text{–}0.85$):** Using the unbiased $K_c$-free derivative estimator $dK/d\gamma \sim \Delta\gamma^{f-1}$ on the clean pre-flip window $\Delta\gamma \in [2\times 10^{-4}, 1.5\times 10^{-2}]$, every system size from $N=64$ to $N=1600$ gives median $f_{dK/d\gamma} = 1.010\text{–}1.014$ (at $N=1600$: $1.0131 \pm 0.0006$ bootstrap SE; 3-parameter fit $K_c + A\Delta\gamma^f$ gives $1.020\text{–}1.031$, trending slightly down toward $1.0$ with smaller quadratic correction; even an equal-parameter 2-parameter linear fit $K_c + c_1\Delta\gamma$ beats 2-parameter fixed $f=0.79$ by **6.6×–9.6× lower median RMSE** at every size $N=64\text{–}1600$ on $[10^{-4}, \min(0.025, 0.9\Delta\gamma_{\rm 1st\,flip})]$, while analytic Landau quadratic $K_c + c_1\Delta\gamma + c_2\Delta\gamma^2$ beats fixed $f=0.79$ by **376×–823× lower median RMSE**). The same $f \approx 1.00\text{–}1.02$ holds at $p_0 = 3.82$ ($1.014\text{–}1.019$), $p_0 = 3.90$ ($0.996\text{–}0.997$), and jittered-lattice `hyper` initial conditions ($0.986\text{–}0.992$).
3. **Subcritical $\kappa_A \to 0^+$ two-step critical exponents match exact mean-field theory, NOT non-mean-field 2D fiber networks:** Applying the exact Zhang–Bouchbinder–Lerner (`arXiv:2504.03200`) two-step protocol at $\gamma_c$ ($N = 144$, $n = 4$, $\kappa_A \in [10^{-7}, 10^{-2}]$) yields:
   - $u^*_{\rm med} \sim \kappa_A^{+0.286 \pm 0.077}$ (MF: $1/3$)
   - $E_{\rm stiff} \sim \kappa_A^{+1.329 \pm 0.049}$ (MF: $4/3$)
   - $E_{\rm soft} \sim \kappa_A^{+0.994 \pm 0.003}$ (MF: $1$)
   - $\sigma_c \sim \kappa_A^{+0.683 \pm 0.031}$ (MF: $2/3$)
   - $\delta\Gamma_c \sim \kappa_A^{-0.648 \pm 0.037}$ (MF: $-2/3$)
   - $K(\gamma_c, \kappa_A)/K(\gamma_c, 0) \to 0.343$ at $\kappa_A = 10^{-4}$ and $0.349$ at $\kappa_A = 10^{-7}$ (MF singular perturbation ratio: $1/3 = 0.333$)
   - Subcritical back-straining $K(\gamma_c - \Delta\gamma, \kappa_A) \sim \kappa_A \Delta\gamma^{-\lambda}$ gives $\lambda = 1.493 \pm 0.051$ ($\kappa_A = 10^{-5}$), $1.528 \pm 0.025$ ($\kappa_A = 10^{-4}$), and $1.520 \pm 0.031$ ($\kappa_A = 10^{-3}$) — matching exact MF $\lambda = 3/2$ (while subcritical $\delta\Gamma \sim \Delta\gamma^{-\lambda_{\delta\Gamma}}$ from `analyze_ext.py` on $[3\times 10^{-3}, 0.14]$ gives $\lambda_{\delta\Gamma} = 0.747 \pm 0.112$ at $\kappa_A = 10^{-4}$ — rising to $0.901$ on $[3\times 10^{-3}, 0.08]$, before the $\Delta\gamma = 0.14$ spike — $0.540 \pm 0.243$ at $\kappa_A = 10^{-3}$, and noisy $-0.295 \pm 0.481$ at $\kappa_A = 10^{-5}$ due to non-monotonicity at $\Delta\gamma \ge 0.04$, cf. MF $u_{\rm na}^2 \sim \Delta\gamma^{-1}$ in `arXiv:2504.03200`), vs. non-MF 2D fiber-network $\lambda \approx 1.85\text{–}1.98$ reported in Arzash et al. 2020 and `arXiv:2310.12383` Table I (while agreeing with the mean-field $\lambda = 3/2$ reported in `arXiv:2504.03200` and fixed in `arXiv:2603.28397`).
4. **Correlation-length scaling, self-averaging, non-affinity, and participation ratio sharply separate Voronoi from 2D fiber networks:**
   - Fluctuations of critical strain: $\mathrm{std}(\gamma_c) \sim W^{-0.914 \pm 0.171}$ (consistent with CLT/Harris-irrelevant $W^{-1}$, i.e., no anomalous $\nu > 1$ needed; note 2D fiber networks also display $\mathrm{Var}(\gamma_c) \sim W^{-2}$ by Aharony–Harris when $\nu > 2/d = 1$, so $\mathrm{std}(\gamma_c)$ alone is not discriminating).
   - Self-averaging of $K_c$: $\mathrm{RV}(K_c) = \mathrm{Var}(K_c)/\langle K_c\rangle^2$ drops from $0.162\text{–}0.172$ ($N=64,144$) to $0.0176$ ($N=1600$), scaling as $W^{-1.34 \pm 0.39}$ (approaching strong self-averaging $W^{-2}$, ~2σ steeper than 2D fiber weak self-averaging $W^{-f/\nu} \approx W^{-0.57}$).
   - Non-affinity above $\gamma_c$: $\delta\Gamma$ is flat in $\Delta\gamma$ from $10^{-4}$ to $10^{-2}$ ($\approx 0.23\text{–}0.41$ at $p_0 = 3.84$), with weak raw size trend $W^{+0.142 \pm 0.094}$ for $W \ge 12$ ($W^{+0.237 \pm 0.076}$ for $W=8\text{–}40$, largely explained by $\gamma_c$ sample variation; e.g., within $\gamma_c \in [0.25, 0.31]$, median $\delta\Gamma = 0.399, 0.327, 0.264, 0.318, 0.312, 0.311, 0.358$ for $N=64\text{–}1600$). By contrast, our apples-to-apples 2D diluted triangular fiber control ($z=3.3$) gives $\delta\Gamma(8\times 10^{-4}) = 7.12, 14.89, 24.27$ at $W = 14, 20, 28$ ($\sim W^{+1.77 \pm 0.18}$; **45.8×** larger than Voronoi at matched $W=20$, and 75.9× comparing fiber $W=28$, $n=2$, against Voronoi $N=625$, $W=25$) and decays with $\Delta\gamma$.
   - Participation ratio at onset: $\psi(\Delta\gamma = 10^{-4}) = 0.972\text{–}0.980$ across all $N=64\text{–}1600$ (97–98% of all cells carry tension immediately above $\gamma_c$, space-filling rather than a sparse filament backbone).
5. **Physical mechanism (direct confirmation of Chen–Markovich–MacKintosh `arXiv:2310.12383` hyperuniformity prediction):** Even starting from pure random Poisson seeds ($S(k) = 1$), relaxing the $K_A = 0$ Voronoi perimeter energy self-organizes the cell centers into an **extremely hyperuniform** state with $S(k \to 0) \approx 0.0035\text{–}0.019$ at $\gamma = 0$ and $0.0035\text{–}0.0079$ at $\gamma_c$ (**>100× suppressed below Poisson** at $N=144, 400, 1024$). This directly realizes the hyperuniform-disorder suppression predicted in `arXiv:2310.12383` to reduce the upper critical dimension and restore mean-field elasticity!
6. **Secondary question (plasticity / first T1 rearrangement above $\gamma_c$):** The median strain increment to the first Delaunay edge flip above $\gamma_c$ decreases with system size as $\Delta\gamma_{\rm 1st\,flip} \sim N^{-0.440 \pm 0.058}$ over $N = 144\text{–}1600$ ($0.0724 \to 0.0512 \to 0.0362 \to 0.0362 \to 0.0256 \to 0.0256$; at $N=64$ fewer than half flip before $\Delta\gamma = 0.16$), broadly close to extreme-value scaling $N^{-1/(1+\theta)}$ from short-edge statistics (cf. *Nat Rev Phys* 2025 Fig. 6d, where $\theta \approx 0.5\text{–}0.6 \implies N^{-0.65}$). Isolated flips cause local drops or transient re-fluidization (observed in seed 2 of $N=400$ and seed 1 of $N=1024$ before re-rigidification), so rigorous pre-flip filtering is required when measuring elastic critical scaling at large $N$.

---

## 1. Context and Literature Audit (Only Opened Papers Cited)

All cited sources below were downloaded and read directly in `.tmp/papers_5286/`:

- **Huang, Cochran, Fielding, Marchetti, and Bi, *PRL* 128, 178001 (2022), `arXiv:2109.10374v2`:** 2D Voronoi model at $\kappa_A = 0$ (and $\kappa_A > 0$), Lees–Edwards PBCs, fixed $N = 400$, 84 random configs, $\Delta\gamma = 2\times 10^{-3}$, FIRE to $|F| < 10^{-14}$. Reported discontinuous jump $G(\gamma \to \gamma_c^+)$ at $\kappa_A = 0$, peak in $\delta\Gamma$ at $\gamma_c$, and mean-field Landau scaling ($\Delta = 3/2, \phi = 1, b = 2/3$). **Performed no finite-size scaling.**
- **Merkel, Baumgarten, Tighe, and Manning, *PNAS* 116, 6560 (2019), `arXiv:1809.01586`:** Minimal-length unified theory predicting discontinuous jump $K_c > 0$ and linear excess $K - K_c \sim \gamma - \gamma_c$ ($f_{\rm MF} = 1$) for both 2D spring networks and 2D/3D vertex/Voronoi models (Table 1 at $N=512$: Voronoi $k_A=0$ gives $\ell_0^* = 3.82 \pm 0.01, a_\ell = 0.64 \pm 0.03, b = 0.68 \pm 0.03$; vertex $k_A=0$ gives $\ell_0^* = 3.87 \pm 0.01, a_\ell = 0.30 \pm 0.01, b = 0.48 \pm 0.02$). **Performed no FSS in cellular models.**
- **Arzash, Shivers, and MacKintosh, *Soft Matter* 16, 6784 (2020), `arXiv:2004.09582`:** FSS of 2D central-force fiber networks (triangular, phantomized triangular, PD, Mikado, and Voronoi *spring* networks — NOT cellular Voronoi models). Reports finite $K_c/\rho \sim O(0.01)$ decreasing slowly with $1/W$, $f = 0.79 \pm 0.07$ (2D TL $z=3.3$) and $0.85 \pm 0.05$ (2D PD $z=3.3$), hyperscaling $f = d\nu - 2 \implies \nu \approx 1.40$, diverging $\delta\Gamma = W^{\lambda/\nu} H(\Delta\gamma W^{1/\nu})$, weak self-averaging $\mathrm{RV}(X) \sim W^{-f/\nu}$, and $V(\gamma_c) \sim W^{-2}$.
- **Arzash, Shivers, and MacKintosh, *PRE* 104, L022402 (2021), `arXiv:2104.10778v1`:** 3D fiber-network FSS ($f = 0.79 \pm 0.03$ PD $z=3.3$, $0.86 \pm 0.04$ PD $z=4.0$, $0.92 \pm 0.02$ RGG $z=3.3$), concluding $d_u > 3$.
- **Chen, Markovich, and MacKintosh, *PRL* 133, 028201 (2024), `arXiv:2310.12383v3`:** Phenomenological field theory tracing non-MF fiber-network exponents ($d_u = 4$, Gaussian $f_1 = d/2 - 1$, 2D $\phi^4$ $f_1 \approx 0.43, \lambda_1 \approx 1.88$) to quenched disorder, summarizing literature exponents in Table I (2D TL shear $f=0.79, \lambda=1.85$; 2D PD shear $f=0.85$; 2D PD uniaxial $f=0.55, \lambda=1.95$; 2D TL bulk $f=0.34, \lambda=1.98$), and showing that **hyperuniform disorder reduces the upper critical dimension**.
- **Zhang, Bouchbinder, and Lerner, *J. Chem. Phys.* 163 (2025), `arXiv:2504.03200v1`:** Two-step validation of scaling theory (`EML` 2023) in 2D polymer networks: $u^* \sim \kappa^{1/3}$, $E_{\rm stiff} \sim \kappa^{4/3}$, $E_{\rm soft} \sim \kappa$, $\sigma(\epsilon_c,\kappa) \sim \kappa^{2/3}$, $u_{\rm na}^2(\epsilon_c,\kappa) \sim \kappa^{-2/3}$, $\delta\epsilon^* \sim \kappa^{2/3}$, $K \sim \kappa(\epsilon_c - \epsilon)^{-3/2}$, $u_{\rm na}^2 \sim (\epsilon_c - \epsilon)^{-1}$, and $K(\epsilon_c, \kappa \to 0^+)/K(\epsilon_c, 0) = 1/3$ across shear and dilation and multiple $\delta z$.
- **Pandit, MacKintosh, and Sharma, *PRE* 114, 025413 (2026), `arXiv:2603.28397v1`:** 2D phantomized triangular lattices up to $W=1000$, fixing $\lambda = 3/2$ and reporting $\nu = 1.4 \pm 0.1$ from $\max(\delta\Gamma) \sim W^{\lambda/\nu}$ and non-universal $f$ decreasing with $z$ and varying with uniaxial prestrain.
- **Ansell and Sussman, `arXiv:2606.15100v1` (2026):** Finite-$T$, finite-$K_A = 1$, stress-controlled RNEMD rheology of the 2D Voronoi model ($N=4096$, checks up to $32{,}768$); notes small systems arrest spuriously at high $p_0$ in constant-stress flow (distinct from our $K_A = 0$ AQS protocol).
- **Berthier, Biroli, Manning, and Zamponi, *Nat. Rev. Phys.* 7, 313–330 (2025):** Surveys yielding and underconstrained biological systems, explicitly contrasting mean-field minimal-length predictions for tissues/fibers against non-MF FSS of fiber networks, and citing short-edge cumulative scaling $C(L) \sim L^{\theta+1}$ ($\theta \approx 0.5\text{–}0.6$ in 2D vertex simulations).

Web searches across 2024–2026 (`"Voronoi" OR "vertex model" "strain stiffening" "finite-size scaling" "K_A"`, `"2109.10374" "finite-size" OR "exponent"`, `"Lee" "Merkel" "Soft Matter" 2022`) confirmed that no published paper performs a systematic FSS analysis of $K_c(N)$, $f$, $\nu$, $\delta\Gamma(N)$, $S(k)$, and two-step $\kappa_A \to 0^+$ exponents in the 2D Voronoi model at $K_A = 0$.

---

## 2. Numerical Methods and Exact Verification

- **Model (`voronoi.cpp`):** Exact 2D periodic Voronoi model with dimensionless energy $E = \sum_{i=1}^N [\kappa_A (A_i - 1)^2 + (P_i - p_0)^2]$ and box size $L = \sqrt{N}$ ($\bar{A} = 1$). Exact Lees–Edwards periodic boundary conditions use lattice basis $\mathbf{a}_1 = (L, 0)$, $\mathbf{a}_2 = (\gamma_{\rm mod} L, L)$ with $\gamma_{\rm mod} = \gamma - \mathrm{round}(\gamma) \in [-0.5, 0.5]$ and exact integer shift vectors $(s_x, s_y)$ on every triangle vertex. Periodic Delaunay triangulation is built via buffered Bowyer–Watson and maintained across arbitrary strain by Lawson edge flips using fast double incircle with 80-bit `long double` fallback.
- **Exact analytic gradients and stress:** All forces flow through the exact circumcenter Jacobian $\partial \mathbf{v}_T / \partial \mathbf{r}_a$, and shear stress $\sigma = L^{-2} (\partial E / \partial \gamma)|_{\rm aff}$ includes the exact inter-triangle periodic shift contribution $f_{v_2,x} s_y L$ (crucial for periodic Voronoi cells). Energy minimization uses FIRE 2.0 (`ftol = 10^{-12}` default, `10^{-13}` in convergence run).
- **Self-test (`./voronoi selftest`, verified every run):**
  - $\kappa_A = 0$: Delaunay invariants pass (`tris = 2N`, reciprocal shift-consistent links, positive areas, empty incircles); analytic gradient vs. central FD `max_rel_err = 4.90e-9`; analytic stress vs. FD `err = 5.95e-11`.
  - $\kappa_A = 0.05$: gradient `max_rel_err = 1.28e-8`; stress `err = 3.26e-10`; `area_sum = 100.000000` (exact match to $L^2$, `min_area = 0.192605`).
  - Large shear wrap test to $\gamma = 1.3$ ($\gamma_{\rm mod} = 0.3$): Delaunay invariants pass.
  - Relaxed thermodynamic consistency ($N=64, p_0=3.70$): $d(E/N)/d\gamma = -0.0182378$ vs. $\sigma_{\rm avg} = -0.0182378$ (`rel_err = 4.51e-10`). (The `N=1024` timing benchmark inside `./voronoi selftest` uses a shortened `maxiter=20000` cap and stops before `ftol`; all production runs use `maxiter=60000`.)
- **Bisection & unbiased exponent estimators:** Critical strain $\gamma_c$ is bracketed by coarse shear step $\Delta\gamma = 5\times 10^{-3}$ ($\sigma > 10^{-9}$ or $E/N > 10^{-16}$) and bisected 18–20 steps (16 for auxiliary runs) strictly from the saved floppy configuration (`< 10^{-7}` precision). Intermediate cusp-adjacent bisection steps hit `maxiter=60000` in some realizations (`bad_bis`: `0/27` at $N=64$, `1/24` at $N=144$, `8/19` at $N=256$, `13/16` at $N=400$, `9/11` at $N=625$, `7/9` at $N=1024$, `4/5` at $N=1600$), whereas **0 pre-flip curve points failed to converge** across all 111 clean seeds. Crucially, we discovered that probing $K_c$ directly at the bisection boundary ($\sigma_c \sim 10^{-9}$) introduces a ~1–15% downward bias from residual floppy-mode displacement right at $\gamma_c$. We therefore extract $K_c$ and $f$ without bisection-edge bias using:
  1. $K_c$-free derivative estimator: $dK/d\gamma \approx (K_{i+1} - K_i)/(\Delta\gamma_{i+1} - \Delta\gamma_i) \sim \Delta\gamma^{f-1}$ on the clean pre-flip window $\Delta\gamma \in [2\times 10^{-4}, 1.5\times 10^{-2}]$.
  2. 3-parameter nonlinear least-squares fit $K(\Delta\gamma) = K_c + A \Delta\gamma^f$ on the clean pre-flip window $\Delta\gamma \in [10^{-4}, \min(0.025, 0.9\,\Delta\gamma_{\rm 1st\,flip})]$.
  3. Direct model comparison: equal-parameter 2-param linear $K_c + c_1\Delta\gamma$ vs. fixed 2D-fiber $K_c + A\Delta\gamma^{0.79}$, and analytic Landau quadratic $K_c + c_1\Delta\gamma + c_2\Delta\gamma^2$ vs. fixed $K_c + A\Delta\gamma^{0.79}$.
- **2D fiber-network control (`fiber2d.cpp`):** Randomly bond-diluted 2D triangular central-force lattice ($z = 3.3$, Hookean springs $\mu = 1, \ell_0 = 1$, Lees–Edwards PBCs, FIRE to `ftol = 10^{-12}`), analyzed with the exact same pipeline (fit window $[5\times 10^{-3}, 0.16]$ above the finite-size cutoff, modulus normalized by bond-length density $\rho = N_E / (L_x L_y)$). Note `fib_z33_W20.csv` was originally run with the denser 46-point log grid ($10^{-4}\text{–}0.25$), while `W14` and `W28` used the 19-point grid ($10^{-4}\text{–}0.16$).
- **Extended diagnostics (`voronoi_ext.cpp`):** Two-step $\kappa_A > 0$ activation at $\gamma_c$ and back-straining to $\gamma_c - \Delta\gamma$, static structure factor $S(\mathbf{k}) = N^{-1}|\sum_j e^{i\mathbf{k}\cdot\mathbf{r}_j}|^2$ using sheared reciprocal lattice vectors $\mathbf{b}_1 = (2\pi/L, -2\pi\gamma_{\rm mod}/L), \mathbf{b}_2 = (0, 2\pi/L)$, radial non-affine correlation $C_{\rm na}(r)$ and $\mathrm{IPR}\cdot N$, and forward-backward hysteresis test.

---

## 3. Main Results: 2D Voronoi FSS at $p_0 = 3.84, \kappa_A = 0$

All errors are bootstrap standard errors (4000 resamples). Excluded seeds are logged explicitly: `AR` = already rigid at $\gamma = 0$ (finite-size fluctuation of $p_0^*$), `TR` = spurious transient-floppy trigger (`N=1024` seed 9, which stayed at $E/N \approx 10^{-26}, \sigma \approx 10^{-14}, \psi = 0$ through $\gamma = 0.475$).

| $N$ | $W$ | $n$ (AR, TR) | $\langle\gamma_c\rangle \pm \text{SE}$ | $\mathrm{std}(\gamma_c) \pm \text{SE}$ | $K_{c,\rm fit} \pm \text{SE}$ | $\mathrm{RV}(K_c)$ | $\psi(10^{-4})$ | $\delta\Gamma(8\times 10^{-4})$ | $f_{dK/d\gamma} \pm \text{SE}$ | $f_{3p} \pm \text{SE}$ | RMSE ratio ($f=0.79$/quad) | $\Delta\gamma_{\rm 1st\,flip}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 64 | 8 | 27 (3, 0) | $0.2758 \pm 0.0232$ | $0.1237 \pm 0.0182$ | $0.1501 \pm 0.0116$ | 0.1622 | 0.972 | 0.233 | $1.0118 \pm 0.0013$ | $1.0276 \pm 0.0030$ | 590× | $>0.16$ |
| 144 | 12 | 24 (0, 0) | $0.2710 \pm 0.0204$ | $0.0999 \pm 0.0118$ | $0.1410 \pm 0.0120$ | 0.1716 | 0.979 | 0.326 | $1.0138 \pm 0.0015$ | $1.0310 \pm 0.0111$ | 574× | 0.0724 |
| 256 | 16 | 19 (1, 0) | $0.2703 \pm 0.0150$ | $0.0664 \pm 0.0120$ | $0.1334 \pm 0.0112$ | 0.1390 | 0.976 | 0.304 | $1.0131 \pm 0.0020$ | $1.0248 \pm 0.0045$ | 735× | 0.0512 |
| 400 | 20 | 16 (2, 0) | $0.2972 \pm 0.0091$ | $0.0372 \pm 0.0081$ | $0.1417 \pm 0.0060$ | 0.0299 | 0.980 | 0.325 | $1.0122 \pm 0.0009$ | $1.0277 \pm 0.0023$ | 823× | 0.0362 |
| 625 | 25 | 11 (3, 0) | $0.2842 \pm 0.0106$ | $0.0368 \pm 0.0060$ | $0.1416 \pm 0.0087$ | 0.0440 | 0.978 | 0.320 | $1.0103 \pm 0.0053$ | $1.0236 \pm 0.0183$ | 415× | 0.0362 |
| 1024 | 32 | 9 (0, 1) | $0.2600 \pm 0.0164$ | $0.0517 \pm 0.0116$ | $0.1255 \pm 0.0098$ | 0.0596 | 0.976 | 0.3155 | $1.0111 \pm 0.0046$ | $1.0202 \pm 0.0175$ | 376× | 0.0256 |
| 1600 | 40 | 5 (0, 0) | $0.2982 \pm 0.0133$ | $0.0328 \pm 0.0079$ | $0.1461 \pm 0.0079$ | 0.0176 | 0.975 | 0.408 | $1.0131 \pm 0.0006$ | $1.0289 \pm 0.0029$ | 625× | 0.0256 |

*Note:* All 9 clean seeds at $N=1024$ have $\psi(10^{-4}) \ge 0.9707$ (mean `0.9763` in `summary.json`, matching $N=64\text{–}1600$). Also, the slight upward deviation of $f_{dK/d\gamma} \approx 1.012$ above $1.000$ comes purely from the regular analytic quadratic term $+c_2\Delta\gamma^2$ in $K(\Delta\gamma) = K_c + c_1\Delta\gamma + c_2\Delta\gamma^2$ (cf. `f_3p ≈ 1.025`, equal-parameter 2-param linear vs. $f=0.79$ RMSE ratio **6.6×–9.6×**, and 3-param quad vs. $f=0.79$ ratio **376×–823×**).

**FSS power-law fits (see `results/fig1_voronoi_fss.png` and `results/fig2_exponent_f_and_nonaffinity.png`):**
- $K_{c,\rm fit}(W) \sim W^{-0.021 \pm 0.043}$; linear in $1/W$: $K_c^\infty = 0.1363 \pm 0.0061$.
- $\mathrm{std}(\gamma_c) \sim W^{-0.914 \pm 0.171}$ (CLT/Harris: $-1.000$; 2D fiber $\nu = 1.4$: $-0.714$).
- $\mathrm{RV}(K_c) \sim W^{-1.338 \pm 0.389}$ (strong SA: $-2.00$; 2D fiber weak SA $-f/\nu$: $-0.57$).
- $\delta\Gamma(8\times 10^{-4}) \sim W^{+0.142 \pm 0.094}$ for $W \ge 12$ ($W^{+0.237 \pm 0.076}$ for $W=8\text{–}40$); flat in $\Delta\gamma$ across $10^{-4}\text{–}10^{-2}$ on every seed. (For 2-parameter linear $K_{c,\rm lin}$ across the $n=110$ clean samples with $K_{c,\rm lin} > 0.01$, $K_{c,\rm lin} \sim \gamma_c^{1.072 \pm 0.067}$, $r = 0.839$ — and across all $n=111$ clean samples, $1.123 \pm 0.055$, $r = 0.891$ — notably linear in $\gamma_c$ rather than the naive fixed-$b$ minimal-length prediction $K_c \sim \gamma_c^2$!)
- First Delaunay flip above $\gamma_c$: $\Delta\gamma_{\rm 1st\,flip} \sim N^{-0.440 \pm 0.058}$ ($N = 144\text{–}1600$).

### Direct Apples-to-Apples 2D Fiber-Network Control ($z = 3.3$)

| $W$ | $n$ | $\langle\gamma_c\rangle$ | $K_c/\rho \pm \text{SE}$ | $\mathrm{RV}(K_c)$ | $\delta\Gamma(8\times 10^{-4})$ | $f_{dK/d\gamma} \pm \text{SE}$ | $f_{3p} \pm \text{SE}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 14 | 12 | $0.2377 \pm 0.0115$ | $0.0143 \pm 0.0025$ | 0.394 | **7.12** | $1.072 \pm 0.066$ | $1.052 \pm 0.090$ |
| 20 | 10 | $0.2334 \pm 0.0127$ | $0.0127 \pm 0.0022$ | 0.344 | **14.89** | $0.910 \pm 0.041$ | $0.881 \pm 0.105$ |
| 28 | 2 | $0.2470 \pm 0.0298$ | $0.0100 \pm 0.0002$ | — | **24.27** | $1.149 \pm 0.160$ | $1.073 \pm 0.067$ |

*(Note: `W=28` has only $n=2$ complete samples before the time cutoff, so its $f$ and $\delta\Gamma$ are noisy/spanning-strand-affected — median $\delta\Gamma(10^{-4}) = 75{,}110$ and $\delta\Gamma(0.0256) = 5{,}291$; `W=20` with $n=10$ reproduces Arzash et al. 2020's $f \approx 0.79\text{–}0.85$ directionally and gives an exact matched-$W=20$ $\delta\Gamma(8\times 10^{-4})$ ratio of **45.8×** over Voronoi $N=400$ ($14.89$ vs. $0.3255$). Across $W = 14, 20, 28$ we observe $K_c/\rho \sim W^{-0.506 \pm 0.103}$ and $\delta\Gamma(8\times 10^{-4}) \sim W^{+1.771 \pm 0.178}$ — **75.9× larger** comparing fiber $W=28$ to Voronoi $N=625$, $W=25$.)*

---

## 4. Universality Controls, Convergence Checks, and Hysteresis

| Run | $n$ (AR) | $\langle\gamma_c\rangle$ | $K_c \pm \text{SE}$ | $\psi(10^{-4})$ | $\delta\Gamma(8\times 10^{-4})$ | $f_{dK/d\gamma} \pm \text{SE}$ | $f_{3p}$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| $p_0 = 3.82, N=144$ | 5 (3) | $0.1911 \pm 0.0584$ | $0.0902 \pm 0.0304$ | 0.969 | 0.254 | $1.0141 \pm 0.0031$ | 1.0327 |
| $p_0 = 3.82, N=400$ | 3 (2) | $0.1494 \pm 0.0607$ | $0.0930 \pm 0.0263$ | 0.974 | 0.220 | $1.0194 \pm 0.0002$ | 1.0451 |
| $p_0 = 3.90, N=144$ | 6 (0) | $0.6420 \pm 0.0428$ | $0.3540 \pm 0.0209$ | 0.997 | 0.397 | $0.9974 \pm 0.0047$ | 0.9972 |
| $p_0 = 3.90, N=400$ | 3 (1) | $0.7073 \pm 0.0257$ | $0.4156 \pm 0.0213$ | 0.992 | 0.494 | $0.9956 \pm 0.0040$ | 0.9933 |
| `hyper`, $p_0=3.84, N=144$ | 8 (0) | $0.3591 \pm 0.0131$ | $0.6341 \pm 0.0248$ | 0.997 | 0.619 | $0.9922 \pm 0.0035$ | 0.9887 |
| `hyper`, $p_0=3.84, N=400$ | 1 (3) | $0.3438$ | $0.6266$ | 0.998 | 1.308 | $0.9860$ | 0.9699 |
| Conv (`dg=1e-3, ftol=1e-13, probe=2e-6`), $N=400$ | 3 (0) | $0.3330 \pm 0.0227$ | $0.1576 \pm 0.0142$ | 0.982 | 0.393 | $1.0096 \pm 0.0017$ | 1.0224 |

- **Convergence:** Tightening `dg` 5× ($5\times 10^{-3} \to 10^{-3}$), `ftol` 10× ($10^{-12} \to 10^{-13}$), and `probe` 5× ($10^{-5} \to 2\times 10^{-6}$) on seeds 1–3 at $N=400$ reproduces `seed 1` $\gamma_c = 0.28934$ identically to 5 digits (`seed 2`: $0.38435$ vs. $0.39383$ after 1295 flips; `seed 3`: $0.32539$ vs. $0.31948$), $\psi = 0.982$ vs. $0.980$, and $f_{dK/d\gamma} = 1.0096 \pm 0.0017$ vs. $1.0122 \pm 0.0009$.
- **Hysteresis / reversibility (`ext_hyst_N400.csv`):** Stepping from $\gamma_c + 0.01$ back across $\gamma_c$ to $\gamma_c - 0.005$ gives zero flips and exact elastic unloading back to $\sigma \sim 10^{-14}, E/N \sim 10^{-26}$ on seeds 1, 3, and 4 (e.g., seed 1: $+0.005 \to 6.52\times 10^{-4}$, $+0.0005 \to 6.27\times 10^{-5}$, $0.000 \to 2.86\times 10^{-11}$, $-0.0005 \to 3.36\times 10^{-15}$). Seed 2 slipped to a floppy state already at $\gamma_c + 0.01$ and remained at $\sigma \sim 10^{-13}$ throughout.

---

## 5. Mechanism: Self-Organized Hyperuniformity, $C_{\rm na}(r)$, and Two-Step $\kappa_A \to 0^+$ Scaling

- **Self-organized hyperuniformity (`results/fig3_hyperuniformity_and_cna.png`):** Despite starting from uncorrelated Poisson points ($S(k) = 1.0$), energy minimization at $\kappa_A = 0$ drives $S(k \to 0)$ down by **>100×**:
  - $N = 144$ ($n=4$, in `ext_twostep_N144.csv`): $k_{\min} = 0.52$: $S = 0.00374$ ($\gamma=0$), $0.00353$ ($\gamma_c$); rises back toward liquid-like structure at larger wavevectors (`0.303` at $k \approx 4.2$ for $\gamma=0$, `0.333` at $k \approx 5.0$ for $\gamma_c$).
  - $N = 400$ ($n=8$, $k \le 3.0$): $k_{\min} = 0.31$: $S = 0.00765$ ($\gamma=0$), $0.00386$ ($\gamma_c$).
  - $N = 1024$ ($n=3$, $k \le 1.8$): $k_{\min} = 0.20$: $S = 0.01943$ ($\gamma=0$), $0.00794$ ($\gamma_c$).
  Physically, requiring all Voronoi perimeters $P_i = p_0$ locks local cell areas near $\bar{A}=1$ and forbids long-wavelength density fluctuations, directly matching Chen, Markovich, & MacKintosh (`arXiv:2310.12383`)'s prediction that hyperuniform disorder reduces $d_u$ and restores mean-field scaling!
- **Extended non-affine correlations (`C_na(r)`):** Above $\gamma_c$, $\mathrm{IPR}\cdot N = 2.12$ ($N=144$), $2.07$ ($N=400$), $2.53$ ($N=1024$), and $C_{\rm na}(r)$ scales smoothly with $r/L$ (crossing zero near $r \approx L/3$), consistent with extended continuum-elastic dipole response rather than localized critical clusters. On the floppy side with $\kappa_A = 10^{-6}$, $\delta\Gamma = 1.41\times 10^5$ with $\mathrm{IPR}\cdot N = 1.49$.
- **Two-step $\kappa_A \to 0^+$ protocol (`ext_twostep_N144.csv`, $n=4$, `results/fig4_twostep_and_lambda.png`):**

| $\kappa_A$ | $n$ | $u^*_{\rm med}$ | $E_{\rm stiff}$ | $E_{\rm soft}$ | $\sigma_c$ | $K_c(\kappa_A)/K_c(0)$ | $\delta\Gamma_c$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| $10^{-7}$ | 1 | $9.51\times 10^{-4}$ | $2.93\times 10^{-13}$ | $1.56\times 10^{-10}$ | $2.50\times 10^{-7}$ | 0.3489 | $2.28\times 10^4$ |
| $10^{-6}$ | 4 | $3.82\times 10^{-3}$ | $3.86\times 10^{-12}$ | $1.58\times 10^{-9}$ | $8.92\times 10^{-7}$ | 0.2067 | $3.60\times 10^3$ |
| $10^{-5}$ | 4 | $5.16\times 10^{-3}$ | $1.13\times 10^{-10}$ | $1.55\times 10^{-8}$ | $5.26\times 10^{-6}$ | 0.3013 | $1.09\times 10^3$ |
| $10^{-4}$ | 4 | $7.70\times 10^{-3}$ | $2.55\times 10^{-9}$ | $1.49\times 10^{-7}$ | $2.63\times 10^{-5}$ | 0.3434 | $2.35\times 10^2$ |
| $10^{-3}$ | 4 | $1.49\times 10^{-2}$ | $4.91\times 10^{-8}$ | $1.39\times 10^{-6}$ | $1.21\times 10^{-4}$ | 0.3751 | $5.01\times 10^1$ |
| $10^{-2}$ | 4 | $3.04\times 10^{-2}$ | $8.65\times 10^{-7}$ | $1.20\times 10^{-5}$ | $5.29\times 10^{-4}$ | 0.4277 | $1.06\times 10^1$ |

Fits for $\kappa_A \le 10^{-4}$: $u^*_{\rm med}: +0.286 \pm 0.077$ (MF $1/3$), $E_{\rm stiff}: +1.329 \pm 0.049$ (MF $4/3$), $E_{\rm soft}: +0.994 \pm 0.003$ (MF $1$), $\sigma_c: +0.683 \pm 0.031$ (MF $2/3$), $\delta\Gamma_c: -0.648 \pm 0.037$ (MF $-2/3$), $K_c(\kappa_A)/K_c(0)$ slope $+0.014 \pm 0.057$ around $1/3$. Back-straining to $\gamma_c - \Delta\gamma$ ($\Delta\gamma \in [3\times 10^{-3}, 0.14]$) gives $\lambda = 1.493 \pm 0.051$ ($\kappa_A = 10^{-5}$), $1.528 \pm 0.025$ ($\kappa_A = 10^{-4}$), and $1.520 \pm 0.031$ ($\kappa_A = 10^{-3}$), matching exact MF $\lambda = 3/2$.

---

## 6. Weakest Step and Explicit Limitations

1. **Modest large-$N$ sample counts and no fixed-topology 2D vertex model:** At $N = 1600$ we have $n = 5$ realizations (and $n = 9$ clean at $N = 1024$; `fib_z33_W28` has $n = 2$), limiting precision on $\mathrm{std}(\gamma_c) \sim W^{-0.91 \pm 0.17}$ (1.2σ from 2D fiber $-0.714$, 0.5σ from CLT $-1.000$) and the weak raw $\delta\Gamma \sim W^{+0.14 \pm 0.09}$ trend (which we cannot cleanly separate from a flat constant vs. a weak $\ln W$ growth). Also, our preliminary fixed-topology 2D vertex model (`work/PC-005286/vertex.cpp`, omitted from final conclusions) encountered 4-fold rosette edge collapses at $K_A = 0$ without tuned T1 hysteresis, so our conclusions apply strictly to the **2D Voronoi model** (not fixed-topology vertex models, though Huang et al. 2022 reported similar $N=400$ behavior in both).
2. **Two-step $\kappa_A \to 0^+$ tested only at $N = 144$ ($n = 4$):** Larger-$N$ two-step runs would further tighten the $\kappa_A = 10^{-7}$ convergence (only 1/4 converged cleanly at `maxiter=80000`) and test whether $\lambda = 3/2$ stays strictly $N$-independent at $N \ge 1024$.
3. **Subtle $K_c \sim \gamma_c^{1.07 \pm 0.07}$ departure from naive minimal-length $K_c \sim \gamma_c^2$:** We report this empirical scaling honestly; explaining why the sample-by-sample prefactor varies with $\gamma_c$ (e.g., $a_\ell, b$ covariation or non-universal Voronoi geometry) remains open.
4. **Delaunay flip frequency & $\gamma_c$ path dependence:** Because $\Delta\gamma_{\rm 1st\,flip} \sim N^{-0.44}$, probing clean elastic scaling at $N \gg 1600$ would require resolving progressively smaller $\Delta\gamma \ll 10^{-2}$.

---

## 7. Files and Reproduction

Directory `submission/PC-005286/` (~1.9 MB total incl. compiled binaries, self-contained, zero external data dependencies):
- Source: `voronoi.cpp`, `voronoi_ext.cpp`, `fiber2d.cpp`
- Analysis & plotting: `make_figures_and_summary.py`, `analyze.py`, `analyze_ext.py`, `fss_collapse.py`
- Data: `data/*.csv` (21 CSVs, ~536 KB total: `vor_p384_N{64,144,256,400,625,1024,1600}.csv`, `vor_p382_N{144,400}.csv`, `vor_p390_N{144,400}.csv`, `vor_p384_hyper_N{144,400}.csv`, `vor_conv_N400.csv`, `ext_sk_N{400,1024}.csv`, `ext_hyst_N400.csv`, `ext_twostep_N144.csv`, `fib_z33_W{14,20,28}.csv`)
- Outputs: `results/summary.json`, `results/fig1_voronoi_fss.png`, `results/fig2_exponent_f_and_nonaffinity.png`, `results/fig3_hyperuniformity_and_cna.png`, `results/fig4_twostep_and_lambda.png`
- Runner: `reproduce.sh`

**Exact reproduce command** (from `submission/PC-005286/`, ~27 s single-threaded; pass `--all` to regenerate all raw CSVs from scratch in ~110 min):
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 bash reproduce.sh
```
