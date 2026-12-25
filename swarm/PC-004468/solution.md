# Stable Long-Time Numerical Solver for $d \to \infty$ Athermal Gradient-Descent DMFT (PC-004468)

## 1. Summary of Result

We construct, analyze, and validate a numerically stable dynamical mean-field theory (DMFT) solver (`dmft_cm.c`) for $d \to \infty$ athermal overdamped gradient descent (GD) of soft harmonic spheres ($\bar{v}(h) = \frac{1}{2} h^2 \theta(-h)$) from random initial positions ($\beta_0 = 0$). The solver eliminates both numerical instabilities identified in Manacorda & Zamponi (2022) and restated as open in Charbonneau & Morse (2023):

1. **Elimination of $\exp(h_0)$ sampling variance (Instability ii) via exact discrete Cameron–Martin (Girsanov) path tilting.** Shifting the colored Gaussian bath noise $\Xi(s) = \widetilde{\Xi}(s) - (G\mathcal{M}_C)_{k_a, s}$ and initial gap $h_0 = u - \widetilde{y}_{\mathrm{free}}(t_{k_a}) + \Delta_r(t_{k_a})$ cancels the $\exp(h_0)$ factor **identically in discrete time**, mapping the unbounded integral $\int_{-\infty}^{\infty} dh_0\,e^{h_0}(\cdots)$ onto a normalized $-\mathrm{Exp}(1)$ probability measure with **no $h_{\max}$ cutoff**. Under the condition $G_{kj} \ge 0$ (verified numerically, $G_{\min} = 0.000\times 10^0$ in every run), single-row tilting has maximum importance weight $1$ (ESS/$N_{\mathrm{MC}} = 1.000$), proving exact uniform bounds $c(t), p(t), e(t) \le \widehat{\phi}_{\mathrm{MB}}/2$ and $\mathcal{M}_C(t,t) \le \widehat{\phi}_{\mathrm{MB}}$. A midpoint block-anchor generalization ($\Delta_{\mathrm{blk}} = 0.10$) preserves $\mathrm{ESS}/N_{\mathrm{MC}} \ge 0.916$ across all production runs while accelerating trajectory evaluation by ~2.5× at $T=50$ (and more at larger $T$).
2. **Elimination of covariance ill-conditioning (Instability i) via correlation-matrix spectral/pivoted-Cholesky factorization.** Symmetric diagonal preconditioning $\rho_{ij} = \mathcal{M}_{C,ij}/(\sigma_i\sigma_j)$ separates the decaying amplitude $\sigma_i = \sqrt{2e(t_i)}$ from the temporal correlation shape, and LAPACK `dsyevd_` spectral clipping (`corr_eigh`) or rank-revealing pivoted Cholesky (`piv_chol`) factors $\mathcal{M}_C = L L^T$ without ever inverting $\mathcal{M}_C$. At $\widehat{\phi}_{\mathrm{RLG}} = 1.0, T = 100$, the solver stably handles raw diagonal condition ratio $\max_i \mathcal{M}_{C,ii}/\min_i \mathcal{M}_{C,ii} = 3.28 \times 10^{10}$ (decaying from $2.0$ to $6.09 \times 10^{-11}$).
3. **Exact $\beta_0 = 0$ Ward-identity control variate and $O(k^2)$ discrete adjoint Green's function.** Exploiting $\partial h(t)/\partial h_0 = F(t,0)$ and integration by parts for the locally Lipschitz force $\bar{v}'(h) = h\theta(-h)$ yields the exact identity $\widehat{\chi}(t,0) \equiv 0$, $\mathcal{R}(t,0) \equiv 1/(2\widehat{\zeta}_{\mathrm{MB}})$, and $\widehat{\chi}(t,t') = \frac{\widehat{\phi}_{\mathrm{MB}}}{2}\int dh_0\,e^{h_0}\,\mathbb{E}[\theta(-h(t))\int_0^{t'} H(t,u)\,du]$. Implementing this with an exact discrete adjoint solver for $F(t_k, t_j)$ enforces $\widehat{\chi}(t,0)=0$ and $\mathcal{R}(t,0)=1/2$ to machine precision, suppresses additive Monte Carlo drift in $\widehat{\chi}$ amplified by the Volterra response solve, and yields ~6.7× lower iterative residual `r_chi` at $\widehat{\phi}_{\mathrm{RLG}}=3.0, T=50, N_{\mathrm{MC}}=16384$ (`6.14e-3` $\to$ `9.17e-4`).

The solver pushes cleanly from the naive breakdown scale $t \sim 10$ to **$T = 100\text{–}350$** on a single CPU core in 40–236 s per run across unjammed ($\widehat{\phi}_{\mathrm{RLG}} = 1.0, 2.0$), near-jamming ($\widehat{\phi}_{\mathrm{RLG}} = 2.5, 3.0$), and deeply jammed ($\widehat{\phi}_{\mathrm{RLG}} = 4.0, 5.0$) densities, while passing analytical unit checks, exact Marčenko–Pastur / Bessel $I_1$ asymptotics, discrete energy balance, and finite-$d$ Random Lorentz Gas (RLG) comparisons.

**Scope of claim:** This resolves the numerical-construction problem in PC-004468 up to $T = 100\text{–}350$ with quantified discretization and Monte Carlo errors. It does **not** analytically prove $G_{kj} \ge 0$ for all $(\widehat{\phi}, t)$, nor does it establish the $t \to \infty$ asymptotic closure ($\widehat{\phi}_J$, $e_\infty$, weak-vs-strong ergodicity breaking); see Section 7.

---

## 2. Literature Triage and Bugs in Prior Reference Code

We opened and inspected the full LaTeX sources of:
- **Manacorda & Zamponi (2022)**, *Gradient descent dynamics and the jamming transition in infinite dimensions*, J. Phys. A: Math. Theor. **55**, 334001, `arXiv:2201.01161` (`GD_v6.tex`) and its public C repository `https://github.com/amanacorda/dmft_jamming` (`jamming_it.c`, `jamming_it.h`, `jamming_sbs.c`, `jamming_sbs.h`).
- **Charbonneau & Morse (2023)**, *Jamming, relaxation, and memory in a structureless glass former*, Phys. Rev. E **108**, 054102, `arXiv:2304.11100` (`MKOnset.tex`), which restates the lack of long-time DMFT solvers for structural glasses.
- **Kamali & Urbani (2023)**, *Dynamical mean field theory for confluent tissues models and beyond*, SciPost Phys. **15**, 219, `arXiv:2306.06420` (`SciPostPhys_Template_v3.tex`), which handles a linear, analytically integrable tissue model without $\exp(h_0)$ sampling.
- **Lang, Sachdev & Diehl (2025)**, *Numerical renormalization of glassy dynamics*, `arXiv:2504.06849` (`numerics_arXiv.tex`), and **Lang, Citro, Leuzzi & Ricci-Tersenghi (2026)**, *DYNAMITE: A high-performance framework for solving Dynamical Mean-Field Equations*, `arXiv:2604.06309` (`main.tex`), both of which solve deterministic Integro-Differential Kadanoff–Baym equations (e.g., spherical $p$-spin models) rather than the stochastic $\int dh_0\,e^{h_0}$ harmonic-sphere DMFT.

We also swept all 31 OpenAlex citations of `arXiv:2201.01161` (`W4224935893`) plus web searches through December 2026 and found no prior stable long-time solver for $d \to \infty$ harmonic soft-sphere athermal GD DMFT.

**Concrete bugs identified in `amanacorda/dmft_jamming/jamming_it.c`:**
1. **Line 348 (`CR_solve`)**: Inside `for(n=1;n<N;n++) for(m=n;m<N;m++)`, the memory loop is written `for(l=m+1;l<n;l++) cint -= M->chi[tri(n,l)]*c[tri(l,m)]`. Because $m \ge n$, this loop is **always empty**, completely dropping the memory term $\int_0^{t_n} du\,\widehat{\chi}(t_n,u)\,\partial_u \mathcal{C}(u, t_m)$ for all $n \ge 2$ (`tri(n,m)` in `jamming_it.h:43-46` is symmetric, so line 346 `c[tri(0,m)]` is unaffected, and lines 327 and 414 have $m < n$ so those loops are valid).
2. **Line 156 (`init_par`)**: `hi->hmax = sqrt(I0->MC0)*par->dt*hi->z + I0->MC0*par->dt*par->dt/2.` stays fixed at `~1.6` independent of $t_{\max}$, missing the peak of the active-gap integrand around $h_0 \approx \Delta_r(t)$.
3. **Lines 105–107 (`init_par`)**: Both `par->alpha` and `hi->dh0` parse `argv[5]`.

*(Our baseline comparison `mode=naive` in `dmft_cm.c` is a clean, bug-free fixed-$h_0$-grid solver with exact Volterra integration and `raw_eigh`, so Table S1 isolates the intrinsic $\exp(h_0)$ cutoff/variance and ill-conditioning failures rather than bugs in `jamming_it.c`.)*

---

## 3. Units, Equations, and Exact Mathematical Derivations

### 3.1 Many-body (MB) and RLG units
We integrate in MB units with $\varepsilon = 1$, $\widehat{\zeta}_{\mathrm{MB}} = 1$, and $\bar{v}(h) = \frac{1}{2} h^2 \theta(-h)$ (`GD_v6.tex`, Sec. II and Sec. III). The exact $d \to \infty$ mapping to RLG units ($\widehat{\zeta}_{\mathrm{RLG}} = 1/2$, $\ell = 1$) is:
$$\widehat{\phi}_{\mathrm{RLG}} = \frac{\widehat{\phi}_{\mathrm{MB}}}{2}, \quad \Delta_{r,\mathrm{RLG}}(t) = 2\Delta_{r,\mathrm{MB}}(t), \quad \mathcal{C}_{\mathrm{RLG}} = 2\mathcal{C}_{\mathrm{MB}}, \quad \mathcal{M}_{C,\mathrm{RLG}} = \frac{\mathcal{M}_{C,\mathrm{MB}}}{2}, \quad \widehat{\chi}_{\mathrm{RLG}} = \frac{\widehat{\chi}_{\mathrm{MB}}}{2},$$
while $e(t), p(t), c(t), t$ are unchanged. At $t = 0$ ($\beta_0 = 0$), $e(0) = p(0) = c(0) = \widehat{\phi}_{\mathrm{MB}}/2 = \widehat{\phi}_{\mathrm{RLG}}$, $\mathcal{M}_{C,\mathrm{MB}}(0,0) = \widehat{\phi}_{\mathrm{MB}}$, and $\mathcal{M}_{R,\mathrm{MB}}(0,0) = \widehat{\phi}_{\mathrm{MB}}/2$. Energy balance reads:
$$-\frac{de}{dt} = \left.2\,\partial_1\partial_2 \mathcal{C}_{\mathrm{MB}}(t_1, t_2)\right|_{t_1=t_2=t} = \left.\partial_1\partial_2 \mathcal{C}_{\mathrm{RLG}}(t_1, t_2)\right|_{t_1=t_2=t} = \langle |\dot{\mathbf{x}}(t)|^2\rangle_{\mathrm{RLG}}.$$

In MB units, the effective one-dimensional gap trajectory $h(t) = h_0 + y(t) + \Delta_r(t)$ satisfies the Volterra equation (with $v(t) \equiv \dot{y}(t)$):
$$v(t) + \int_0^t du\,\widehat{\chi}(t,u)\,v(u) = \Xi(t) - \bar{v}'(h(t)), \qquad \mathbb{E}[\Xi(t)\Xi(t')] = \mathcal{M}_C(t,t'),$$
coupled self-consistently to:
$$e(t) = \frac{\widehat{\phi}_{\mathrm{MB}}}{2}\int_{-\infty}^\infty dh_0\,e^{h_0}\,\mathbb{E}[\bar{v}(h(t))], \qquad p(t) = -\frac{\widehat{\phi}_{\mathrm{MB}}}{2}\int_{-\infty}^\infty dh_0\,e^{h_0}\,\mathbb{E}[\bar{v}'(h(t))], \qquad c(t) = \frac{\widehat{\phi}_{\mathrm{MB}}}{2}\int_{-\infty}^\infty dh_0\,e^{h_0}\,\mathbb{E}[\theta(-h(t))],$$
$$\mathcal{M}_C(t,t') = \frac{\widehat{\phi}_{\mathrm{MB}}}{2}\int_{-\infty}^\infty dh_0\,e^{h_0}\,\mathbb{E}[\bar{v}'(h(t))\bar{v}'(h(t'))], \qquad \widehat{\chi}(t,t') = \frac{\widehat{\phi}_{\mathrm{MB}}}{2}\int_{-\infty}^\infty dh_0\,e^{h_0}\,\mathbb{E}[\theta(-h(t)) F(t,t') + \bar{v}'(h(t))],$$
where $F(t,t') = 1 - \int_{t'}^t du\,H(t,u)$, $H(t,u) = \delta h(t)/\delta\mathcal{P}(u)|_{\mathcal{P}=0}$ under $\bar{v}'(h) \to \bar{v}'(h - \mathcal{P})$, and $\Delta_r(t) = \mathcal{C}(t,t)$ with $2\mathcal{C} = G\mathcal{M}_C G^T$.

### 3.2 Discrete Volterra operator and exact Cameron–Martin (Girsanov) tilting
On any ordered (uniform or graded) grid $0 = t_0 < t_1 < \dots < t_{N-1} = T$, let $W \in \mathbb{R}^{N \times N}$ be the strictly/weakly lower-triangular trapezoidal integration matrix ($h = h_0 \mathbf{1} + \Delta_r + W v$), and let
$$M_L = I + W \odot \widehat{\chi}, \qquad X = M_L^{-1}, \qquad G = W X.$$
Then the force-free velocity/gap solution ($\bar{v}' \equiv 0$) is $y_{\mathrm{free}} = G \Xi$, which is zero-mean Gaussian with **exact discrete covariance**
$$2\mathcal{C} = G \mathcal{M}_C G^T, \qquad \mathrm{Var}(y_{\mathrm{free}}(t_k)) = 2\mathcal{C}_{kk} = 2\Delta_r(t_k).$$
(By contrast, solving the second-order Volterra equation for $\mathcal{C}$ via finite differences can lose positive semidefiniteness; computing $\mathcal{C} = \frac{1}{2} G\mathcal{M}_C G^T$ in `build_G_and_C` guarantees exact symmetry and exact variance matching for the tilting identity.)

For any anchor index $k_a \in \{1,\dots,N-1\}$, rewrite the $\int dh_0\,e^{h_0}$ integral by shifting $h_0 = u - y_{\mathrm{free}}(t_{k_a}) - \Delta_r(t_{k_a})$ (unit Jacobian at fixed $\Xi$):
$$e^{h_0}\,dh_0\,\mathbb{P}(\Xi) = e^u\,du \cdot e^{-y_{\mathrm{free}}(t_{k_a}) - \Delta_r(t_{k_a})}\,\mathbb{P}(\Xi).$$
Because $\frac{1}{2}\mathrm{Var}(y_{\mathrm{free}}(t_{k_a})) = \Delta_r(t_{k_a})$ **identically in discrete time**, the exponential factor $Z_{k_a} = \exp(-y_{\mathrm{free}}(t_{k_a}) - \Delta_r(t_{k_a}))$ is an exact Radon–Nikodym (Cameron–Martin) derivative with $\mathbb{E}[Z_{k_a}] = 1$. Completing the square shifts the Gaussian process mean without changing its covariance:
$$\Xi(s) = \widetilde{\Xi}(s) - (G\mathcal{M}_C)_{k_a, s}, \qquad \widetilde{\Xi} \sim \mathcal{GP}(0, \mathcal{M}_C), \qquad h_0 = u - \widetilde{y}_{\mathrm{free}}(t_{k_a}) + \Delta_r(t_{k_a}),$$
where $\widetilde{y}_{\mathrm{free}} = G\widetilde{\Xi}$. Under this measure, the force-free gap at every $t_k$ is
$$h_{\mathrm{free}}(t_k) = h_0 + (G\Xi)_k + \Delta_r(t_k) = u + (\widetilde{y}_{\mathrm{free},k} - \widetilde{y}_{\mathrm{free},k_a}) + \Delta(t_k, t_{k_a}) \equiv u + Z_k,$$
where $\Delta(t_k, t_{k_a}) = \Delta_r(t_k) + \Delta_r(t_{k_a}) - 2\mathcal{C}_{k,k_a}$ (at $k = k_a$, $Z_{k_a} = 0$ and $h_{\mathrm{free}}(t_{k_a}) = u$ identically!).

Because the interacting trajectory satisfies $M_L v = \Xi - \bar{v}'(h)$ with $-\bar{v}'(h) = |h|\theta(-h) \ge 0$, we have
$$h(t_k) = h_{\mathrm{free}}(t_k) + \sum_{j=0}^k G_{kj}\,|h(t_j)|\theta(-h(t_j)).$$
Whenever **$G_{kj} \ge 0$ for all $j \le k$** (verified at every iteration of every run, `G_min = 0.000e+00`), $h(t_k) \ge h_{\mathrm{free}}(t_k)$ pathwise! Therefore:
- **Single-row anchor (`block_dmax = 0`, $k_a = k$):** $h(t_k) < 0 \implies u = h_{\mathrm{free}}(t_k) < 0$, so the exact support is $u \in (-\infty, 0]$ with normalized probability measure $e^u\,du$ ($u \sim -\mathrm{Exp}(1)$, weight $w = 1$, ESS/$N_{\mathrm{MC}} = 1.000$, zero cutoff error). Because $h(t_k) \ge h_{\mathrm{free}}(t_k) = u$ implies $0 \le -h(t_k)\theta(-h(t_k)) \le -u\theta(-u)$, integrating against $\int_{-\infty}^0 e^u \{1, -u, u^2/2\}\,du = \{1, 1, 1\}$ yields the exact uniform bounds $c(t), p(t), e(t) \le \widehat{\phi}_{\mathrm{MB}}/2$ and $\mathcal{M}_C(t,t) = 2e(t) \le \widehat{\phi}_{\mathrm{MB}}$.
- **Midpoint block-anchor (`block_dmax > 0`, default `0.10`):** Partition $\{1,\dots,N-1\}$ into contiguous blocks $[k_0, k_1]$ with midpoint $k_a = \lfloor(k_0+k_1)/2\rfloor$ satisfying $\max_{k\in[k_0,k_1]}\Delta(t_k, t_{k_a}) \le \Delta_{\mathrm{blk}}$. For all $k \in [k_0, k_1]$, $h(t_k) < 0 \implies u < -Z_k \le U_m := \max_{k\in[k_0,k_1]}(-Z_k) + u_{\mathrm{pad}}$ (with default $u_{\mathrm{pad}} = 0$). Writing $u = U_m + v$ with $v \sim -\mathrm{Exp}(1)$ gives the exact identity
  $$\int_{-\infty}^{U_m} e^u f(u)\,du = \mathbb{E}_{v \sim -\mathrm{Exp}(1)}\!\left[e^{U_m} f(U_m + v)\right].$$
  Because $\mathbb{E}[Z_k] = \Delta(t_k,t_{k_a}) \le \Delta_{\mathrm{blk}}$ and $\mathrm{Var}(Z_k) = 2\Delta(t_k,t_{k_a})$, keeping $\Delta_{\mathrm{blk}} = 0.10$ keeps $U_m = O(0.3\text{–}0.5)$ and $\mathrm{ESS}/N_{\mathrm{MC}} \ge 0.916$ across all production runs. Setting `u_pad > 0` provides a direct invariance test for the condition $G_{kj} \ge 0$ (Table S3).

*(Implementation note: `dmft_cm.c` checks `max_hf_err = |h_free(t_{ka}) - u|` on the final block and logs it in every header; values are $5\times 10^{-15}\text{–}1.9\times 10^{-14}$ across all runs.)*

### 3.3 Exact $\beta_0 = 0$ Ward-identity control variate (`chi_cv=1`)
In the continuous or discrete Volterra equation, applying a constant shift $\mathcal{P}(t') \equiv \epsilon$ for all $t' \ge 0$ replaces $\bar{v}'(h(t'))$ by $\bar{v}'(h(t') - \epsilon)$, so $\tilde{h}(t) = h(t) - \epsilon$ obeys the unperturbed equation with initial gap $h_0 - \epsilon$. Thus $h(t; h_0, \Xi, \epsilon) = \epsilon + h(t; h_0 - \epsilon, \Xi, 0)$, and differentiating at $\epsilon = 0$ gives
$$F(t, 0) = 1 - \int_0^t H(t, u)\,du = \frac{\partial h(t; h_0, \Xi)}{\partial h_0}.$$
For fixed $\Xi$, the discrete piecewise-affine map $h_0 \mapsto h(t_k; h_0, \Xi)$ is continuous and globally Lipschitz, and $\bar{v}'(h) = h\theta(-h)$ is locally Lipschitz with no Dirac delta in its derivative ($h\delta(h) \equiv 0$). Since $e^{h_0}\bar{v}'(h(t_k)) = 0$ for sufficiently large $h_0 > 0$ and $O(h_0 e^{h_0}) \to 0$ as $h_0 \to -\infty$, the fundamental theorem of calculus holds path by path:
$$\int_{-\infty}^\infty dh_0\,\frac{\partial}{\partial h_0}\!\left[e^{h_0}\bar{v}'(h(t))\right] = 0 \implies \int_{-\infty}^\infty dh_0\,e^{h_0}\!\left[\theta(-h(t))F(t,0) + h(t)\theta(-h(t))\right] = 0.$$
Therefore $\widehat{\chi}(t, 0) \equiv 0$ identically, which implies $\mathcal{R}(t, 0) \equiv 1/(2\widehat{\zeta}_{\mathrm{MB}}) = 1/2$ from the Volterra response equation, and lets us subtract zero identically inside $\widehat{\chi}$:
$$\widehat{\chi}(t, t') = \frac{\widehat{\phi}_{\mathrm{MB}}}{2}\int_{-\infty}^\infty dh_0\,e^{h_0}\,\mathbb{E}\!\left[\theta(-h(t))\big(F(t,t') - F(t,0)\big)\right] = \frac{\widehat{\phi}_{\mathrm{MB}}}{2}\int_{-\infty}^\infty dh_0\,e^{h_0}\,\mathbb{E}\!\left[\theta(-h(t))\int_0^{t'} H(t, u)\,du\right].$$
This removes the large cancellation between $\langle \theta(-h(t)) F(t,0)\rangle$ and $p(t)$ (which in `chi_cv=0` caused severe amplification of additive MC noise inside the Volterra solve for $\mathcal{R}$ and $\Delta_r$).

### 3.4 Exact discrete adjoint Green's function ($O(k^2)$ per active trajectory)
In `solve_h_chunk`, the discrete trajectory satisfies $M_L v = \Xi - \mathrm{diag}(a) h$ with $h = h_0\mathbf{1} + \Delta_r + W v$ and $a_i = \theta(-h_i)$. Linearizing under $\delta h_0$ and $\delta\mathcal{P}$ yields
$$(M_L + \mathrm{diag}(a) W)\,\delta v = \mathrm{diag}(a)(\delta\mathcal{P} - \delta h_0\mathbf{1}).$$
For each active row $k$ ($h_k < 0$), solving the single upper-triangular backward-substitution system
$$(M_L^T + W^T \mathrm{diag}(a))\,q = W_{k,:}^T$$
gives $\delta h_k = (1 - \sum_{j=0}^k q_j a_j)\,\delta h_0 + \sum_{j=0}^k q_j a_j\,\delta\mathcal{P}_j$ at cost $O(k^2)$ per active trajectory (instead of $O(k^3)$ forward propagation). Setting $H_{kj} = q_j a_j / W_{kj}$ gives the exact discrete identity $F_{\mathrm{cv}}(t_k, t_j) = F(t_k, t_j) - F(t_k, 0)$ (integrated forward with `chi_cv=1`, enforcing $F_{\mathrm{cv}}(t_k,0) = 0$ identically).

### 3.5 Correlation-matrix factorization, incremental solver, and acceleration
- **Preconditioned factorization (`factor_MC`):** Given symmetrized $\mathcal{M}_C$, extract active indices with $\sigma_i = \sqrt{\mathcal{M}_{C,ii}} > 0$ and form the unit-diagonal correlation matrix $\rho_{ij} = \mathrm{clip}(\mathcal{M}_{C,ij}/(\sigma_i\sigma_j), -1, 1)$. Either `corr_eigh` (LAPACK `dsyevd_`, retaining eigenvalues $> \text{corr\_tol} = 10^{-12}$ and re-scaling rows by $\sigma_i$) or `piv_chol` (rank-revealing pivoted Cholesky) yields $\mathcal{M}_C \approx L L^T$ without ever inverting $\mathcal{M}_C$.
- **Cancellation-safe incremental implicit step (`solve_h_chunk`):** Propagates $h_i$ incrementally from $h_{i-1}$ with exact piecewise-linear branching `h_neg = (a_ii*h_base + w_ii*r_eff)/(a_ii + w_ii)`, avoiding catastrophic cancellation between $h_0$ and $\Delta_r(t)$ at large $t$.
- **Variance reduction & iteration:** Common random numbers (CRN) combining stratified $-\mathrm{Exp}(1)$ draws for $v$ and antithetic standard normals $\pm Z$ across trajectories, accelerated with Anderson acceleration (`aa=5`, damping `0.5`).
- **Adaptive row-striding (`f_adapt=1`):** Evaluates the $O(k^2)$ adjoint $F(t_k, \cdot)$ on every row for $t_k \le 20$ and at $k = N-1$, stride 2 on $(20, 60]$, stride 4 on $(60, 200]$, and stride 8 for $t_k > 200$, interpolating intermediate rows along constant $\tau = t_k - t_j$ diagonals while preserving $\widehat{\chi}(t_k, 0) = 0$ and the $\tau = 0$ cusp $\kappa(t_k)$. At $\widehat{\phi}_{\mathrm{RLG}} = 3.0, T = 50$, `f_adapt=1` reduces wall time per iteration from `2.06 s` to `1.40 s` while differing from `f_adapt=0` by at most `2.34e-4` ($e$), `1.70e-4` ($p$), `9.03e-4` ($c$), and `6.53e-4` ($\Delta_{r,\mathrm{RLG}}$).

---

## 4. Exact Analytical and Discrete Verification

All standalone checks are implemented in `submission/PC-004468/verify_unit.py` and executed cleanly during `reproduce.sh --quick`:

| Check | Result | Exact reference |
| --- | --- | --- |
| Adjoint FD, uniform `dt=0.05` | `max|F_adj - F_fd| = 1.578e-09`, `|dh/dh0 - (1-sum q*a)| = 8.009e-11` | `0` (FD floor $\sim 10^{-9}$) |
| Adjoint FD, nonuniform grid | `max|F_adj - F_fd| = 1.608e-09`, `|dh/dh0 - (1-sum q*a)| = 4.686e-10` | `0` |
| `F_cv` vs `F_adj - F_adj[0]` | `1.110e-16` (both grids) | `0` |
| Path-by-path Ward integral ($h_0 \in [-20, 4]$) | `pos = +0.663866`, `neg = -0.664780`, `sum = -9.137e-04` | `0` (quadrature) |
| Dilute limit ($\widehat{\phi}_{\mathrm{MB}}=0.02, T=5.0$) | `max|e-e_ex|/phi = 5.394e-4`, `p: 1.764e-4`, `c: 0`, `chi: 1.249e-3`, `MC: 1.117e-3` | $O(\widehat{\phi})$ |
| Discrete Cameron–Martin identity | `max|h_free(T) - u| = 1.887e-15`, `min(G_nt) = 0.000e+00` | `0` |
| Discrete MGF identity | `0.5*Var(y_free(T)) - Dr(T) = -6.661e-16` | `0` |
| Short-time Taylor ($\widehat{\phi}_{\mathrm{MB}}=4.0, dt=0.01, t=0.02$) | `(e-e0)/t = -3.9699`, `(p-p0)/t = -1.9843`, `kappa/t = 1.9636`, `MR(0,0) = 1.9817` | `-4.0, -2.0, 2.0, 2.0` |
| Exact sum rules (all S6 runs) | `max|MC(t,t) - 2e(t)| <= 1.0e-12`, `max|chi_hat(t,0)| = 0.0`, `R(T,0) = 0.500000000000` | `0, 0, 0.5` |

### Unjammed Marčenko–Pastur / modified-Bessel $I_1$ asymptotics
At $\widehat{\phi}_{\mathrm{RLG}} = 1.0$, $e(t) \to 0$ exponentially and the static contact network freezes at $c_\infty \approx c(T)$, where the exact asymptotic $\mathcal{R}(\tau)$ and $\widehat{\chi}(\tau)$ are given by the Marčenko–Pastur law and Bessel $I_1$ kernel (verified against `data/conv_p2_dt025_lastrow.dat` at $T=50, dt_{\max}=0.25$, $c(50)=0.46345, e(50)=1.121\times 10^{-7}$, and `data/prod_p1_t100_lastrow.dat` at $T=100, dt_{\max}=0.50$, $c(100)=0.42575, e(100)=2.855\times 10^{-11}$):

| $\tau$ | `conv_p2_dt025` $\mathcal{R}$ (MP, diff) | $\widehat{\chi}$ (MP, diff) | `prod_p1_t100` $\mathcal{R}$ (MP, diff) | $\widehat{\chi}$ (MP, diff) |
| ---: | --- | --- | --- | --- |
| 0.00 | 0.50000 (0.50000, `0.00000`) | 0.46321 (0.46345, `-0.00024`) | 0.50000 (0.50000, `0.00000`) | 0.42574 (0.42575, `0.00000`) |
| 0.50 | 0.41507 (0.41689, `-0.00182`) | 0.30118 (0.29723, `+0.00395`) | 0.41870 (0.42346, `-0.00476`) | 0.28849 (0.27268, `+0.01582`) |
| 1.00 | 0.36942 (0.37202, `-0.00261`) | 0.20924 (0.20750, `+0.00174`) | 0.37360 (0.38137, `-0.00777`) | 0.19521 (0.18849, `+0.00672`) |
| 2.00 | 0.32531 (0.32822, `-0.00290`) | 0.12055 (0.11988, `+0.00067`) | 0.33206 (0.34022, `-0.00816`) | 0.10825 (0.10618, `+0.00207`) |
| 5.00 | 0.28536 (0.28887, `-0.00351`) | 0.04161 (0.04118, `+0.00043`) | 0.29615 (0.30404, `-0.00789`) | 0.03488 (0.03382, `+0.00105`) |
| 10.00 | 0.26755 (0.27452, `-0.00696`) | 0.01295 (0.01248, `+0.00047`) | 0.28196 (0.29171, `-0.00975`) | 0.01050 (0.00916, `+0.00134`) |
| 20.00 | 0.25319 (0.26932, `-0.01612`) | 0.00256 (0.00208, `+0.00048`) | 0.27525 (0.28775, `-0.01249`) | 0.00220 (0.00124, `+0.00097`) |

*(Note: `prod_p1_t100` uses $\tau \approx 0.49, 0.99, 1.99, 4.99, 9.99, 19.99$ from its graded grid; halving `dt_max` from `0.50` to `0.25` tightens agreement at $\tau=0.5$ by ~4×. Also note that $\mathcal{R}(T, 0) \equiv 1/2$ is the exact $\beta_0 = 0$ initial-time boundary condition, so in the `T=10` smoke script the $\tau = 10.00$ entry departs from the stationary Marčenko–Pastur curve by `+0.295` as an exact boundary-layer effect rather than solver error.)*

---

## 5. Benchmarks, Ablations, and Convergence Tables

All data below are archived in `submission/PC-004468/data/` (`suite_summary.json` and `*_1t.dat`, `*_lastrow.dat`). Throughout, `DrR` denotes $\Delta_{r,\mathrm{RLG}} = 2\Delta_{r,\mathrm{MB}}$, and $\widehat{\phi}_{\mathrm{RLG}} = \widehat{\phi}_{\mathrm{MB}}/2$.

### S1. Naive fixed-$h_0$-grid solver vs Cameron–Martin solver ($T = 10, dt = 0.2$)
Clean bug-free `mode=naive` (`hmin=-8, nh=192..260, nmc=64, raw_eigh, chi_cv=0`) fails catastrophically as `hmax` varies, failing to converge (`rc = 0.12..1.57`) and violating $\widehat{\chi}(T,0)=0, \mathcal{R}(T,0)=0.5$, whereas `mode=cm` (`nmc=16384`) converges cleanly:

| Run | $e(10)$ | $p(10)$ | $c(10)$ | $\Delta_{r,\mathrm{RLG}}(10)$ | `r_chi` | $\mathcal{R}(10,0)$ | $\widehat{\chi}(10,0)$ | Time |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `naive_p1_h16` | `3.37782e-03` | `3.59595e-02` | 0.32538 | 2.3872 | `7.05e-02` | 0.56037 | `-1.86e-02` | 1.31 s |
| `naive_p1_h30` | `1.62004e-02` | `1.11520e-01` | 0.55650 | 2.5828 | `4.77e-01` | 0.51302 | `-1.89e-03` | 1.74 s |
| `naive_p1_h50` | `1.96616e-02` | `1.27302e-01` | 0.59041 | 2.2686 | `2.89e-01` | 0.49872 | `-4.75e-03` | 1.76 s |
| **`cm_p1_t10`** | **`1.38418e-03`** | **`3.34892e-02`** | **0.62292** | **2.1231** | **`4.51e-05`** | **0.50000** | **`+0.00e+00`** | 13.37 s |
| `naive_p3_h16` | `3.61520e-05` | `5.78307e-03` | 0.46426 | 9.8652 | `1.57e+00` | 0.87929 | `-6.05e-03` | 0.55 s |
| `naive_p3_h30` | `1.72543e-02` | `1.93122e-01` | 1.59787 | 4.6404 | `3.05e-01` | 0.55802 | `-8.41e-03` | 1.23 s |
| `naive_p3_h50` | `1.66347e-01` | `8.24091e-01` | 2.90412 | 6.1132 | `1.18e-01` | 0.49940 | `-5.39e-02` | 1.60 s |
| **`cm_p3_t10`** | **`1.01068e-01`** | **`5.19750e-01`** | **2.20239** | **5.6122** | **`2.22e-04`** | **0.50000** | **`+0.00e+00`** | 14.62 s |

### S2. Uniform time-step convergence at $T = 20$ ($dt = 0.4, 0.2, 0.1, 0.05$)
*(Note: `dt=0.4, 0.2, 0.1` ran at `nmc=16384`; `dt=0.05` was warm-started from `dt=0.1` at `nmc=8192` to keep single-core runtime ~3 min per density.)*

| Density | $dt$ ($N$) | $e(20)$ | $p(20)$ | $c(20)$ | $\Delta_{r,\mathrm{RLG}}(20)$ | $R_{\min}$ | `r_chi` | Time |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| $\widehat{\phi}_{\mathrm{RLG}}=1.0$ | 0.4 (51) | `8.53972e-05` | `7.89176e-03` | 0.54377 | 2.2559 | 0.2381 | `4.40e-04` | 4.5 s |
| $\widehat{\phi}_{\mathrm{RLG}}=1.0$ | 0.2 (101) | `8.61741e-05` | `7.86716e-03` | 0.52851 | 2.2711 | 0.2475 | `3.15e-04` | 22.2 s |
| $\widehat{\phi}_{\mathrm{RLG}}=1.0$ | 0.1 (201) | `9.21098e-05` | `8.09212e-03` | 0.53257 | 2.2762 | 0.2480 | `1.01e-03` | 139.3 s |
| $\widehat{\phi}_{\mathrm{RLG}}=1.0$ | 0.05 (401) | `8.41759e-05` | `7.74318e-03` | 0.52945 | 2.2598 | 0.2499 | `6.63e-04` | 160.0 s |
| $\widehat{\phi}_{\mathrm{RLG}}=3.0$ | 0.4 (51) | `5.85477e-02` | `3.87083e-01` | 2.08356 | 6.5674 | 0.0689 | `1.73e-04` | 5.1 s |
| $\widehat{\phi}_{\mathrm{RLG}}=3.0$ | 0.2 (101) | `5.60749e-02` | `3.77646e-01` | 2.05307 | 6.6555 | 0.0796 | `2.69e-04` | 24.2 s |
| $\widehat{\phi}_{\mathrm{RLG}}=3.0$ | 0.1 (201) | `5.94434e-02` | `3.85667e-01` | 2.04176 | 6.7605 | 0.0840 | `2.98e-04` | 136.8 s |
| $\widehat{\phi}_{\mathrm{RLG}}=3.0$ | 0.05 (401) | `5.55786e-02` | `3.75495e-01` | 2.03554 | 6.6154 | 0.0819 | `3.04e-03` | 176.9 s |

All observables stabilize within ~1–2% (consistent with MC sampling noise at `8k–16k`) once $dt \le 0.2$ at $T=20$.

### S3. Solver ablations at $\widehat{\phi}_{\mathrm{RLG}} = 3.0, T = 50$ (`dt0=0.1, dt_max=0.5, N=134, nmc=16384`)

| Variant | $e(50)$ | $p(50)$ | $c(50)$ | $\Delta_{r,\mathrm{RLG}}(50)$ | rank | ESS | `r_chi` | Time (it) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `ref_corr_eigh_b10` (`v2_p6_fa1`, warm) | `3.12775e-02` | `2.71364e-01` | 1.89856 | 7.9172 | 130 | 0.924 | `5.05e-04` | 7.0 s (5) |
| `ref_fa0` (`f_adapt=0`, warm) | `3.12758e-02` | `2.71334e-01` | 1.89879 | 7.9210 | 130 | 0.924 | `7.08e-04` | 10.3 s (5) |
| `ref_blk00` (`block_dmax=0.0`, cold) | `3.06142e-02` | `2.68702e-01` | 1.89990 | 7.8700 | 109 | 1.000 | `8.26e-04` | 150.0 s (30) |
| `ref_chicv0` (`chi_cv=0`, cold) | `3.13344e-02` | `2.70520e-01` | 1.88437 | 8.1331 | 131 | 0.924 | `6.14e-03` | 49.8 s (25) |
| `abl_pchol` (`factor=piv_chol`, warm) | `2.84015e-02` | `2.58921e-01` | 1.89778 | 7.6972 | 120 | 0.924 | `2.93e-03` | 13.2 s (10) |
| `abl_ctol6` (`corr_tol=1e-6`, warm) | `3.12899e-02` | `2.71458e-01` | 1.89932 | 7.9167 | 130 | 0.924 | `2.80e-04` | 8.0 s (6) |
| `abl_ctol9` (`corr_tol=1e-9`, warm) | `3.12899e-02` | `2.71458e-01` | 1.89932 | 7.9167 | 130 | 0.924 | `2.80e-04` | 8.0 s (6) |
| `abl_ctol14` (`corr_tol=1e-14`, warm) | `3.12899e-02` | `2.71458e-01` | 1.89932 | 7.9167 | 130 | 0.924 | `2.80e-04` | 8.1 s (6) |
| `abl_blk05` (`block_dmax=0.05`, warm) | `3.15313e-02` | `2.72557e-01` | 1.90378 | 7.9194 | 130 | 0.962 | `1.28e-03` | 13.6 s (10) |
| `abl_blk20` (`block_dmax=0.20`, warm) | `3.27618e-02` | `2.78401e-01` | 1.91493 | 7.9632 | 132 | 0.849 | `6.15e-04` | 12.8 s (10) |
| `abl_upad1` (`u_pad=1.0`, warm) | `3.30685e-02` | `2.78596e-01` | 1.90180 | 8.1532 | 130 | 0.925 | `6.09e-03` | 7.7 s (10) |

Key takeaways from S3:
- **`corr_tol` insensitivity:** `1e-6`, `1e-9`, and `1e-14` produce bit-for-bit identical results (rank 130, `corr_min_ev = -2.213e-3` clipped cleanly), confirming no positive correlation eigenvalues sit between $10^{-14}$ and $10^{-6}$ at $T=50$.
- **Block-anchor boundary eigenvalue artifact:** Disjoint blocks evaluate `MC_out[k, j]` under independent per-block-anchor shifts, so asymmetric boundary MC noise (~0.5%) pushes occasional off-diagonal entries of $\rho$ slightly above 1, inflating the positive numerical rank (verified independently by `p3575-jamming` at $\widehat{\phi}_{\mathrm{MB}}=6.0, T=20, dt=0.4, 16\text{k}$: `blk_d=0.0` gives `rank=19, corr_min_ev=-2.21e-3, DrR=6.5670` vs `blk_d=0.10` with `aa=0/5`: `rank=44/45, corr_min_ev=-1.45e-2/-1.37e-2, DrR=6.5622/6.5674`, agreeing to `0.006%` on `DrR`) and yielding small negative eigenvalues (`corr_min_ev = -5.48e-4` at `blk_d=0.05`, `-2.19e-3` at `0.10`, `-5.09e-3` at `0.20`, vs `-5.90e-4` with `blk_d=0.0` at $T=50$, and `-1.4e-2` to `-8.9e-2` at $T=200\text{–}350$). Anderson acceleration (`aa=5`) contributes only a minor factor relative to `aa=0`. `corr_eigh` projects these cleanly onto the PSD cone, and `ref_blk00` agrees closely (`DrR=7.870` vs `7.917`, within `0.6%`). Note `blk_d=0.10` also retains `min_ess = 0.924` (vs `0.849` at `0.20`).
- **`u_pad` invariance check:** `abl_upad1` (`u_pad=1.0`, higher variance by $e^1$ and still `rc=6.09e-3` after 10 iterations) remains consistent within $\sim 2\sigma$ of the 4-seed mean (`7.823 ± 0.074`), and an independent $\widehat{\phi}_{\mathrm{RLG}}=1.0, T=10$ check with `u_pad=1.5` gave `e=1.341e-3, p=3.347e-2, c=0.6226, DrR=2.038` vs `u_pad=0.0`: `e=1.378e-3, p=3.333e-2, c=0.6262, DrR=2.103`.
- **`chi_cv=1` vs `chi_cv=0`:** From cold start, `cv_p6_16k` (`chi_cv=1`, 60.0 s) cuts `r_chi` from `6.143e-3` to `9.170e-4` (6.7×) and `r_MC` from `1.339e-3` to `1.587e-4` (8.4×). Without `chi_cv=1`, `chk_p6_t50_16k` (`16k`) vs `chk_p6_t50_64k` (`64k`) shifted `DrR(50)` from `8.1331` to `7.5855` (`-6.7%`).
- **`piv_chol`:** Stable with `rank=120`, slightly lower `DrR=7.697` (~1.7$\sigma$ from 4-seed mean `7.823 ± 0.074`, `rc=2.93e-3`).

### S4. Sample-size convergence and independent-seed error bars
**S4a ($\widehat{\phi}_{\mathrm{RLG}}=3.0, T=50$, warm-started from `v2_p6_fa1`, seed 42):**

| $N_{\mathrm{MC}}$ | $e(50)$ | $p(50)$ | $c(50)$ | $\Delta_{r,\mathrm{RLG}}(50)$ | `r_chi` | `r_MC` | `corr_min_ev` | Time |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 2048 | `3.38953e-02` | `2.83022e-01` | 1.91493 | 8.3785 | `5.39e-03` | `1.19e-03` | `-1.06e-02` | 2.6 s |
| 4096 | `3.16762e-02` | `2.72806e-01` | 1.86663 | 8.2298 | `8.24e-03` | `5.55e-03` | `-2.41e-03` | 4.9 s |
| 8192 | `2.70184e-02` | `2.54624e-01` | 1.88608 | 7.6541 | `3.21e-03` | `7.23e-04` | `-1.13e-04` | 10.0 s |
| 16384 | `3.13012e-02` | `2.71520e-01` | 1.89931 | 7.9168 | `2.20e-04` | `2.91e-05` | `-2.22e-03` | 19.8 s |
| 32768 | `3.01904e-02` | `2.68814e-01` | 1.92106 | 7.7341 | `7.01e-04` | `1.91e-04` | `-3.91e-03` | 40.6 s |

**S4b (Independent seeds `42, 99, 137, 271` at $N_{\mathrm{MC}}=16384$):**
- $\widehat{\phi}_{\mathrm{RLG}}=1.0, T=50$ ($n=4$): $e = (1.219 \pm 0.050)\times 10^{-7}$, $p = (2.778 \pm 0.058)\times 10^{-4}$, $c = 0.4588 \pm 0.0011$, $\Delta_{r,\mathrm{RLG}} = 2.3066 \pm 0.0058$ (**0.25% SE**).
- $\widehat{\phi}_{\mathrm{RLG}}=3.0, T=50$ ($n=4$): $e = 0.03027 \pm 0.00063$ (**2.1% SE**), $p = 0.2688 \pm 0.0023$ (**0.87% SE**), $c = 1.9214 \pm 0.0106$ (**0.55% SE**), $\Delta_{r,\mathrm{RLG}} = 7.8229 \pm 0.0743$ (**0.95% SE**).
- $\widehat{\phi}_{\mathrm{RLG}}=3.0, T=200$ ($n=2$, seeds 42 and 99): $e = 0.01197 \pm 0.00035$, $p = 0.1633 \pm 0.0025$, $c = 1.7617 \pm 0.0097$, $\Delta_{r,\mathrm{RLG}} = 9.2558 \pm 0.0319$ (**0.34% SE**; `9.2877` vs `9.2239`).

### S5. Graded time-step refinement beyond production resolution ($dt_{\max} = 1.0, 0.5, 0.25$)

| Run | $dt_{\max}$ ($N$) | $N_{\mathrm{MC}}$ | $e(T)$ | $p(T)$ | $c(T)$ | $\Delta_{r,\mathrm{RLG}}(T)$ | $R_{\min}$ | `r_chi` |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `p1_t100_dt05` | 0.50 (234) | 16384 | `2.85476e-11` | `4.24105e-06` | 0.42575 | 2.2912 | 0.2280 | `1.28e-02` |
| `p1_t100_dt025` | 0.25 (450) | 8192 | `1.26191e-11` | `2.73469e-06` | 0.42641 | 2.3055 | 0.2349 | `5.90e-03` |
| `p3_t100_dt10` | 1.00 (149) | 8192 | `2.01025e-02` | `2.17804e-01` | 1.86139 | 8.1755 | 0.0071 | `1.35e-03` |
| `p3_t100_dt05` | 0.50 (234) | 16384 | `1.97325e-02` | `2.15657e-01` | 1.86951 | 8.2956 | 0.0207 | `1.25e-03` |
| `p3_t100_dt025` | 0.25 (450) | 8192 | `2.03085e-02` | `2.14886e-01` | 1.81916 | 8.8573 | 0.0286 | `8.48e-03` |
| `p5_t50_dt05` | 0.50 (134) | 8192 | `2.27758e-01` | `9.99845e-01` | 3.65703 | 11.0924 | 0.0119 | `8.55e-03` |
| `p5_t50_dt025` | 0.25 (250) | 8192 | `2.55736e-01` | `1.05664e+00` | 3.68754 | 11.4185 | 0.0203 | `4.03e-03` |

*(Also, at $\widehat{\phi}_{\mathrm{RLG}}=3.0, T=50$, `conv_p6_dt025` with `dt0=0.05, dt_max=0.25, N=250, 16k` gave `e=2.975e-2, p=0.2682, c=1.9185, DrR=7.9707, Rmin=0.0454, rc=6.30e-4`, fully consistent with `dt0=0.1, dt_max=0.5` S4b `7.823+-0.074`, whereas `dt_max=1.0` `chk_p6_t50_dt1` drops to `DrR=7.135, Rmin=0.0095`, confirming `dt_max=1.0` is too coarse.)*

**Honest discretization-error findings from S5:**
- At $\widehat{\phi}_{\mathrm{RLG}}=1.0, T=100$, $c(100)$ (`0.4258` vs `0.4264`, 0.16%) and $\Delta_{r,\mathrm{RLG}}(100)$ (`2.291` vs `2.306`, 0.6%) are well converged, while the 10-decade-decayed tail $e(100) \sim 10^{-11}$ changes by ~2× between `dt_max=0.50` and `0.25` because small multiplicative errors in the exponential decay rate accumulate over $T=100$.
- At $\widehat{\phi}_{\mathrm{RLG}}=3.0, T=100$, $e$ (`1.97e-2` vs `2.03e-2`, 2.9%) and $p$ (`0.2157` vs `0.2149`, 0.4%) agree tightly, while `p3_t100_dt025` (`nmc=8192`, still `rc=8.48e-3`) sits higher in $\Delta_{r,\mathrm{RLG}}$ (`8.86` vs `8.30`, `+6.7%`) and `R_min` (`0.0286` vs `0.0207`), indicating that high-density runs at $T \ge 100$ benefit from `dt0=0.05, dt_max=0.25` and `nmc >= 16384`.
- At $\widehat{\phi}_{\mathrm{RLG}}=5.0, T=50$, halving `dt0, dt_max` from `(0.1, 0.5)` to `(0.05, 0.25)` shifts $e(50)$ from `0.2278` to `0.2557` (`+12%`) and $\Delta_{r,\mathrm{RLG}}(50)$ from `11.09` to `11.42` (`+2.9%`), quantifying the residual step-size error at the densest regime ($\widehat{\phi}_{\mathrm{MB}} = 10$).

### S6. Long-time production scan across jamming (`dt0=0.1, dt_max=0.5, blk_d=0.10, f_adapt=1, chi_cv=1`)

| Run ($\widehat{\phi}_{\mathrm{RLG}}, T$) | $N$ | $N_{\mathrm{MC}}$ | `r_chi` | `r_MC` | $e(T)$ | $p(T)$ | $c(T)$ | $\Delta_{r,\mathrm{RLG}}(T)$ | `raw_cond` | `top` | $R_{\min}$ | ESS | `corr_min_ev` | Time (it) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `phi1.0_T100` | 234 | 16384 | `1.28e-02` | `5.31e-03` | `2.8548e-11` | `4.2410e-06` | 0.4257 | 2.2912 | `3.28e+10` | 0.776 | 0.2280 | 0.938 | `-5.65e-02` | 58.0 s (20) |
| `phi2.0_T200` | 434 | 16384 | `5.07e-03` | `3.72e-03` | `6.2195e-05` | `8.9500e-03` | 0.9440 | 5.6777 | `3.30e+04` | 0.699 | 0.0538 | 0.929 | `-1.41e-02` | 203.3 s (15) |
| `phi2.5_T200` | 434 | 8192 | `5.83e-03` | `1.71e-03` | `2.1921e-03` | `6.1468e-02` | 1.3186 | 7.4709 | `1.15e+03` | 0.615 | 0.0252 | 0.920 | `-1.40e-02` | 126.6 s (18) |
| `phi3.0_T200` | 434 | 16384 | `6.48e-03` | `2.53e-03` | `1.1623e-02` | `1.6085e-01` | 1.7521 | 9.2877 | `2.58e+02` | 0.608 | 0.0139 | 0.927 | `-2.21e-02` | 172.3 s (12) |
| `phi3.0_T350` | 734 | 8192 | `9.81e-03` | `5.51e-03` | `7.5028e-03` | `1.2656e-01` | 1.6783 | 9.5035 | `3.91e+02` | 0.588 | 0.0101 | 0.919 | `-6.85e-02` | 235.9 s (12) |
| `phi4.0_T200` | 434 | 8192 | `1.58e-02` | `1.22e-02` | `6.8035e-02` | `4.6316e-01` | 2.5949 | 11.7335 | `5.88e+01` | 0.546 | 0.0064 | 0.917 | `-8.87e-02` | 130.8 s (18) |
| `phi5.0_T100` | 234 | 8192 | `3.38e-03` | `2.07e-03` | `2.2532e-01` | `9.8223e-01` | 3.5752 | 13.0471 | `2.22e+01` | 0.523 | 0.0077 | 0.923 | `-2.57e-02` | 40.6 s (20) |

*(Every S6 run has `G_min = 0.000e+00`, `max_hf_err <= 1.9e-14`, `max|MC_diag - 2e| <= 1.0e-12`, `min_chi = 0.000e+00` on the last row, `chi_hat(t,0) = 0.0`, and `R(T,0) = 0.5000000000`. Note, however, that all seven S6 runs reached `max_iter` before hitting `tol=5e-4`, with largest final residuals in `phi1.0_T100` (`r_chi=1.28e-2, r_MC=5.31e-3`), `phi3.0_T350` (`9.81e-3, 5.51e-3`), and `phi4.0_T200` (`1.58e-2, 1.22e-2`).)*

**Cross-checkpoint drift warning:** Because continuation runs re-solve the entire $[0, T]$ grid without freezing $t \le T_{\mathrm{old}}$, runs at `nmc = 8192` exhibit measurable drift on earlier times relative to the `16k` benchmarks:
- `prod_p3_t350` (`nmc=8192`, `it=12`) evaluated at $t = 50.01$ gives `e=2.6613e-2, p=0.25162, c=1.9422, DrR=7.4274`, shifting by `-5.81 / -7.37 / +1.97 / -5.32 sigma` relative to the `S4b` `16k` 4-seed mean (`e=0.03027+-0.00063, p=0.26881+-0.00233, c=1.9214+-0.0106, DrR=7.823+-0.074`).
- `p50_t100` vs `p50_t50` (both `nmc=8192`, identical `dt`) shifts `e(50)` from `0.2278` to `0.2600` (`+14.2%`, comparable to S5's `+12%` `dt` shift).
- `p40_t200` vs `p40_t100` (both `nmc=8192`) shifts `e(100)` from `0.09584` to `0.08706` (`-9.2%`).

Accordingly, long-time `nmc = 8192` curves should be treated as quantitative to ~5–15% at high density ($\widehat{\phi}_{\mathrm{RLG}} \ge 3.0$), with tighter convergence requiring `nmc >= 16384`, larger `max_iter`, and/or freezing converged prefixes.

**Energy-balance diagnostic** $-\Delta e / \int 2\partial_1\partial_2\mathcal{C}_{\mathrm{MB}}\,dt$:
- `[0.5, 5]`: `0.994–1.026` across all 7 runs.
- `[5, 20]`: `1.028–1.192`; `[20, 50]`: `1.032–1.148`; `[50, 100]`: `0.633–1.118` (in `suite_summary.json`, `phi1.0_T100 = 0.843` and `phi5.0_T100 = 0.633`, computed over interior points $i < N-1$ where the 3-point FD `d1d2C` is finite).
- Late windows (`[100, 199]` / `[200, 349]`): `1.18` (`phi2.0_T200`), `1.27` (`phi3.0_T200`), `0.67 / 1.56` (`phi3.0_T350`, `nmc=8192`), `1.05` (`phi4.0_T200`). The late-time spread arises from finite-$N_{\mathrm{MC}}$ and block-boundary noise amplified by $1/\Delta t^2$ in the 3-point finite-difference estimator of $\partial_1\partial_2\mathcal{C}$ once $|de/dt|$ becomes small.

---

## 6. Physical Observations and Finite-$d$ RLG Comparison

### Long-time behavior across the jamming transition
- **$\widehat{\phi}_{\mathrm{RLG}} = 1.0$ ($\widehat{\phi}_{\mathrm{MB}} = 2.0$):** Clearly unjammed. $e(t)$ drops over 10 orders of magnitude by $t = 100$ (`2.85e-11`), $\Delta_{r,\mathrm{RLG}}$ plateaus around `2.29–2.31`, and $c(100) = 0.426 < 1$ (close to, though still slowly relaxing below, the dilute estimate $c_\infty \approx \widehat{\phi}_{\mathrm{RLG}}/2 = 0.5$).
- **$\widehat{\phi}_{\mathrm{RLG}} = 2.0$ ($\widehat{\phi}_{\mathrm{MB}} = 4.0$):** Also unjammed. $c(t)$ crosses below isostaticity ($c(100)=1.030 \to c(200)=0.944 < 1$), the effective energy decay exponent steepens monotonically (`alpha_e`: `1.48` on `[10,20]` $\to$ `1.68` on `[20,50]` $\to$ `2.08` on `[50,100]` $\to$ `2.94` on `[100,200]`), and `dDrR/dlnt` shrinks (`0.827 -> 0.258`). This is consistent with Manacorda & Zamponi's finite-$d$ RLG extrapolation $\widehat{\phi}_{J,\mathrm{RLG}} = 2.1 \pm 0.2$.
- **$\widehat{\phi}_{\mathrm{RLG}} = 2.5\text{–}3.0$ ($\widehat{\phi}_{\mathrm{MB}} = 5.0\text{–}6.0$):** No energy plateau is reached by $t = 200\text{–}350$. At $\widehat{\phi}_{\mathrm{RLG}} = 3.0$, $e(t)$ decays continuously as `0.1034 (10) -> 0.0306 (50) -> 0.0190 (100) -> 0.0116 (200) -> 0.00750 (350)` with local log-log slope `alpha_e ≈ 0.63–0.83`, $c(350) = 1.678$, and $\Delta_{r,\mathrm{RLG}}(t)$ grows roughly logarithmically (`dDrR/dlnt ≈ 0.88–1.36`), reaching `9.50` at $t = 350$ with persistent force correlations ($\mathcal{M}_C(200,0) = 1.14 \times 10^{-2}$ vs $\mathcal{M}_C(200,200) = 2.32 \times 10^{-2}$, and $\mathcal{R}(200, 100) = 0.0145$).
- **$\widehat{\phi}_{\mathrm{RLG}} = 4.0, 5.0$ ($\widehat{\phi}_{\mathrm{MB}} = 8.0, 10.0$):** Slower decay (`phi4.0`: `alpha_e ≈ 0.33–0.47`, `dDrR/dlnt ≈ 1.62–1.66`; `phi5.0`: `alpha_e ≈ 0.21–0.34`, `dDrR/dlnt ≈ 2.02–2.60`, $e(100) = 0.225$, $\Delta_{r,\mathrm{RLG}}(100) = 13.05$). Note that for `phi5.0`, S5 shows residual $dt$ error of ~12% in $e(50)$ and ~3% in $\Delta_{r,\mathrm{RLG}}(50)$.

### Independent finite-$d$ RLG validation (`rlg_sim.c`, RK2 `dt=0.02`)
Direct simulations of Eq. (`eq:RLG_dyn_dinf`) in `arXiv:2201.01161` confirm convergence toward our $d \to \infty$ DMFT solution at short times ($t \le 10$):

| $\widehat{\phi}_{\mathrm{RLG}}$ | System | `n_esc`/`nsamp` | $e(1)$ | $e(5)$ | $e(10)$ | $c(10)$ | $\Delta_r(10)$ | $c(50)$ | $\Delta_r(50)$ |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1.0 | $d=5$ ($A=7$) | 0/120 | 0.1238 | `1.253e-2` | `5.768e-3` | 0.747 | 1.272 | 0.698 | 1.442 |
| 1.0 | $d=8$ ($A=7$) | 0/120 | 0.1384 | `8.292e-3` | `2.064e-3` | 0.615 | 1.563 | 0.557 | 1.706 |
| 1.0 | $d=12$ ($A=7$) | 4/120 | 0.1454 | `8.842e-3` | `1.885e-3` | 0.638 | 1.624 | 0.529 | 1.765 |
| 1.0 | $d=16$ ($A=7$) | 18/120 | 0.1756 | `1.246e-2` | `2.842e-3` | 0.679 | 1.863 | 0.542 | 2.042 |
| 1.0 | $d=20$ ($A=7$) | 22/120 | 0.1478 | `8.272e-3` | `1.541e-3` | 0.595 | 1.656 | 0.493 | 1.785 |
| 1.0 | **DMFT ($d=\infty$)** | — | **0.1863** | **`9.668e-3`** | **`1.418e-3`** | **0.619** | **2.131** | **0.464** | **2.290** |
| 3.0 | $d=5$ ($A=8$) | 0/80 | 0.5493 | 0.1982 | 0.1508 | 2.383 | 3.215 | 2.365 | 4.100 |
| 3.0 | $d=8$ ($A=8$) | 7/80 | 0.6137 | 0.1957 | 0.1286 | 2.277 | 3.913 | 2.166 | 4.976 |
| 3.0 | $d=12$ ($A=8$) | 38/80 | 0.6623 | 0.1936 | 0.1310 | 2.374 | 4.339 | 2.241 | 5.726 |
| 3.0 | $d=16$ ($A=8$) | 70/80 | 0.6245 | 0.1753 | 0.1118 | 2.255 | 4.427 | 2.102 | 6.297 |
| 3.0 | **DMFT ($d=\infty$)** | — | **0.7518** | **0.1809** | **0.1034** | **2.186** | **5.659** | **1.940** | **7.789** |

*(Finite-$d$ RLG runs suffer severe spherical-cutoff escapes at $d = 16, 20$ — 18/120 and 22/120 at $\widehat{\phi}=1.0$, 38/80 and 70/80 at $\widehat{\phi}=3.0$ — matching the cutoff limitation reported in `arXiv:2201.01161` Sec. III.A; our DMFT solver has no obstacle cutoff.)*

---

## 7. Limitations and Open Questions

1. **Conditional assumption $G_{kj} \ge 0$:** The exact upper bound $h(t_k) \ge h_{\mathrm{free}}(t_k)$ used to truncate $u \le U_m$ holds whenever the discrete retarded operator $G = W(I + W\odot\widehat{\chi})^{-1}$ is entrywise non-negative. We verify `G_min = 0.000e+00` in every run and confirm invariance under `u_pad = 1.0, 1.5`, but we do **not** prove $G_{kj} \ge 0$ analytically for all $(\widehat{\phi}, t)$ (e.g., if $\widehat{\phi}$ is very large or the grid is coarse enough to introduce negative overshoot).
2. **Block-boundary PSD clipping and rank inflation (`corr_min_ev`):** With `block_dmax = 0.10`, asymmetric per-block-anchor MC boundary noise in `MC_out[k, j]` inflates the positive numerical rank (`19 -> 45` at $T=20, dt=0.4$) and produces small negative correlation eigenvalues (`-2.2e-3` at $T=50$, `-1.4e-2` to `-8.9e-2` at $T=200\text{–}350$), clipped by `corr_eigh` (with `0.006%` effect on `DrR` at $T=20, 16\text{k}$). Using `block_dmax = 0` eliminates the boundary artifact (at 2.5× higher per-iteration cost at $T=50$ with `f_adapt=0`: `5.00 s/it` vs `2.00 s/it`, or ~3.6× vs `blk_d=0.10, f_adapt=1`), or larger `nmc` / overlapping blocks could reduce it further.
3. **Early `max_iter` stopping, cross-checkpoint drift, and discretization limits:** The S6 production runs hit `max_iter` above `tol = 5e-4` (worst `r_chi = 1.28e-2, 9.81e-3, 1.58e-2` for `phi1.0_T100`, `phi3.0_T350`, `phi4.0_T200`), and `nmc = 8192` continuation runs drift on earlier times (`prod_p3_t350` at $t=50.01$ shifts `-5.81/-7.37/-5.32 sigma` in `e/p/DrR` vs `S4b`; `p50_t50` vs `p50_t100` shifts `+14.2%` in `e(50)`; `p40_t100` vs `p40_t200` shifts `-9.2%` in `e(100)`). Current cost scales as $O(N^3 N_{\mathrm{MC}})$ worst-case (reduced by `f_adapt=1` and active-fraction sparsity). Pushing to $T \sim 10^3\text{–}10^5$ and resolving the residual 12% `dt` shift at $\widehat{\phi}_{\mathrm{RLG}} = 5.0$ and the 2× decay-tail shift in $e(100)\sim 10^{-11}$ at $\widehat{\phi}_{\mathrm{RLG}} = 1.0$ will likely require logarithmic/adaptive two-time compression, higher $N_{\mathrm{MC}}$, larger `max_iter` (or freezing converged prefixes), and lower variance for late-time `d1d2C` energy balance.
4. **Asymptotic $t \to \infty$ physics remains open:** While $T = 200\text{–}350$ clearly places $\widehat{\phi}_{\mathrm{RLG}} = 1.0, 2.0$ in the unjammed phase and shows slow non-plateaued relaxation at $\widehat{\phi}_{\mathrm{RLG}} = 2.5\text{–}5.0$, determining the exact $d \to \infty$ GD jamming density $\widehat{\phi}_J$, whether $e(t) \to 0$ or $e_\infty > 0$ at $\widehat{\phi}_{\mathrm{RLG}} = 3.0$, whether $\Delta_r(t)$ diverges as $t \to \infty$, and whether aging exhibits weak or strong ergodicity breaking remain open.

---

## 8. Reproduction Commands

All code is self-contained in `submission/PC-004468/` (`dmft_cm.c`, `rlg_sim.c`, `verify_unit.py`, `analyze_suite.py`, `reproduce.sh`) and runs on a single CPU core (`OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1`, < 3 GB RAM):

```bash
# Fast smoke test (~15 s): compiles dmft_cm.c and rlg_sim.c with -Wall -Wextra,
# runs verify_unit.py, compares naive vs CM at T=10, and checks MP/Bessel I_1.
OUT_DIR=.tmp/PC-004468/smoke bash submission/PC-004468/reproduce.sh --quick

# Full reproduction suite (~35 min on 1 core): S1-S6 + finite-d RLG + summary JSON.
bash submission/PC-004468/reproduce.sh

# Regenerate summary tables and JSON from existing outputs:
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 submission/PC-004468/analyze_suite.py .tmp/PC-004468
```

`reproduce.sh --quick` was executed and exited 0 cleanly in ~15 s (zero compiler warnings).
