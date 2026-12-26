# PC-006999: First-Principles Prediction of the Real-Space Matter-Density Profile of Cosmic Voids (E-CGMSE)

**Verdict proposed for independent verification:** `partial` (strong zero-free-parameter first-principles success for dark-matter spherical-underdensity voids in flat $\Lambda$CDM, but scoped conservatively as `partial` because validation uses $128^3$ PM without full TreePM/hydrodynamical SU catalogues, Magneticum watershed voids require a $r_c=0.6 R_{\rm eff}$ core match with wall-location/height mismatches on larger and higher-$z$ bins, tracer selection is tested only with a synthetic Poisson $\alpha=1.5$ model without HOD/DESI/UNIONS, and residuals remain $0.025\text{--}0.064$ on shallow/small Eulerian SU voids; see Section 8).

**Exact claim (scoped):** We formulate, implement, and validate the **Ellipsoidal Constrained-Gaussian Multi-Shell Ensemble (E-CGMSE)**, a **zero-free-parameter** first-principles predictor of the evolved real-space void matter-density profile $\delta_m(r, z) = \rho_m(r, z)/\bar\rho_m - 1$ and enclosed contrast $\Delta_m(<r, z)$ for spherical-underdensity (SU) matter voids in flat $\Lambda$CDM. Given only the cosmology $(\Omega_m, \Omega_b, h, n_s, \sigma_8)$, redshift $z$, smoothing/mesh regularization scale $R_g$, void threshold $\delta_v$, and void radius $R_v$—with **no fitted radial-profile parameters**—E-CGMSE combines: (i) the exact joint Gaussian covariance of the enclosed-mass profile and excursion-set trough (EST) constraints $(y_0, y_1 > 0, x_H > 0)$ with filter-consistent global first-crossing; (ii) the statistically independent, radially correlated 3D Doroshkevich traceless tidal shear tensor; (iii) a flat-$\Lambda$CDM $N_s$-shell collisionless spherical gravitating solver handling arbitrary shell crossing with exact mass conservation, coupled to uncapped 4th-order RK4 Bond–Myers 3-axis ellipsoidal deformation (8-pt Gauss–Legendre shape integrals) projected over equal-area Fibonacci solid-angle directions; (iv) ensemble averaging *after* nonlinear evolution (resolving the non-commutation of averaging and evolution highlighted by Massara & Sheth 2018); and (v) an explicit positivity-preserving moving-center bias-evolution coupling ($\delta_2$) for conserved advected centers, plus a direct Eulerian largest-crossing selection variant (`T8`) matching the Banerjee & Dalal (2016) / Pylians3 void finder across $(0, r_{\max,f}]$ with explicit rejection of unclosed outer crossings. Across four independent $128^3$, $L = 500\,h^{-1}\mathrm{Mpc}$ 3D dark-matter particle-mesh (PM) simulations (total volume $0.5\,(h^{-1}\mathrm{Gpc})^3$, Planck 2018), E-CGMSE achieves profile RMSE over $r/R_v \in [0, 3]$ of:
- **Lagrangian EST advected voids (`T7+δ₂`)**: $0.0123$ at $z=0, \delta_v=-0.7$ ($\langle R_v\rangle = 19.38\,h^{-1}\mathrm{Mpc}$, $N=356$; $52.5\times$ below linear theory $0.6462$) and $0.0382$ at $z=0, \delta_v=-0.5$ ($\langle R_v\rangle = 16.73\,h^{-1}\mathrm{Mpc}$, $N=2101$; $7.2\times$ below linear $0.2751$), improving to $0.0195\text{--}0.0282$ at $z=0.5\text{--}2.0$.
- **Eulerian Banerjee–Dalal (2016) / Pylians3 non-overlapping SU voids (`T8`, *without* `δ₂`)**: $0.0248\text{--}0.0339$ at $z=0, \delta_v \in \{-0.7, -0.8\}$ ($N=561, 191$), $0.0424\text{--}0.0555$ at $\delta_v \in \{-0.4, -0.5, -0.6\}$ ($\langle R_v\rangle \approx 16.7\,h^{-1}\mathrm{Mpc}$), $0.0363$ for large voids $R_v \in [24, 32]\,h^{-1}\mathrm{Mpc}$ ($\delta_v=-0.5$), and $0.0270\text{--}0.0353$ at $z=0.5\text{--}2.0$.
- **Unified regime separation:** For conserved Lagrangian-selected advected voids (`PM_adv`), **`T7+δ₂` wins in every tested case** ($0.0123\text{--}0.0429$). For Eulerian-selected non-overlapping BD16 voids (`BD16`), **`T8` without `δ₂` wins at every threshold ($\delta_v=-0.4\text{ to }-0.8$), every redshift ($z=0\text{ to }2$), and radius bins $R\in[12, 24]\,h^{-1}\mathrm{Mpc}$** (tying `T7` at $R\in[24, 32]$: $0.0363$ vs $0.0362$).
- **Secondary checks (no profile fitting)**: radial outflow velocity $v_r/(aHR_v)$ RMSE $=0.0156\text{--}0.0216$ (beating threshold-only linear continuity $0.0195\text{--}0.0305$, though linear continuity applied to the measured BD16 profile achieves $0.0118\text{--}0.0194$); biased Poisson tracer-selected voids ($\alpha=1.5, \delta_v^t=-0.6$) matter-profile RMSE $=0.0557$ (`T7`) and $0.0605$ (`T8`) via analytic threshold mapping; and published Magneticum Box0 hydrodynamical CDM watershed voids (`arXiv:2509.07092`, WMAP7, $N=19{,}355\text{--}169{,}172$, core-matched at $r_c=0.6R_{\rm eff}$ with zero shape parameters) RMSE $=0.0367\text{--}0.0768$ (`T7`) and $0.0422\text{--}0.0834$ (`T8`, `T8+δ₂`: $0.0444\text{--}0.0699$).

---

## 1. Literature Triage & Closest Prior Result

All cited arXiv papers below were downloaded and inspected directly in HTML during this session (cached locally in `.tmp/PC-006999/papers/` during development; compact Magneticum CSV benchmarks archived in `submission/PC-006999/data/magneticum/`):

| Paper | Locator read | What is established / missing |
|---|---|---|
| Contarini, Verza & Pisani (2026), *A&A Review*, [`arXiv:2601.14362`](https://arxiv.org/abs/2601.14362) | Sec. 3.2.1–3.2.8 | Explicitly states that *"a predictive theoretical model that matches measured voids would be extremely helpful but unfortunately it does not currently exist"* (Sec. 3.2.1), motivating empirical forms (HSW, Paz, Voivodic), Abel deprojection, or neural emulators (Sec. 3.2.7). |
| Lapi, Corioni, Haridasu, Ronconi & Danese (Dec 2026), *Universe*, [`arXiv:2612.18086`](https://arxiv.org/abs/2612.18086) | Sec. 2.6, 3.1 (Table 1), 4.2, 5.4 | Nonlinear Fokker–Planck VSF, large-scale bias, and **only** the linear outer profile $\delta_m(r|R) \approx b_v(R)\xi_{mm}(r)$ (Eq. 33); explicitly states *"not intended to describe the void interior or the compensation region"* (Sec. 2.6, 4.2). Table 1 provides $\Lambda$CDM spherical-evolution thresholds reproduced in Section 4. |
| Moretti, Frusciante, Verza & Pace (Feb/Jul 2026), [`arXiv:2602.17644`](https://arxiv.org/abs/2602.17644) | Sec. 2.3 | Hydrodynamical evolution of a single isolated **inverse top-hat** void in modified gravity up to shell crossing (no constrained Gaussian profile, variance, or multi-shell post-crossing evolution). |
| Moretti, Verza, Frusciante & Pace (Jul 2025/Feb 2026), [`arXiv:2507.14120`](https://arxiv.org/abs/2507.14120) | Abstract, outline | Same hydrodynamical inverse top-hat framework for $\Lambda$CDM and $w_0w_a$CDM, including shell-crossing epoch determination. |
| Verza, Carbone, Renzi, Barausse & Pisani (2024), *JCAP* 10 (2024) 079, [`arXiv:2401.14451`](https://arxiv.org/abs/2401.14451) | Sec. 4.1 (Table 1), 5.1, 6 | Effective moving-barrier **Lagrangian** void profile (linearly evolved to $z=0$ only; explicitly does *not* perform the Lagrangian-to-Eulerian mapping, Sec. 6). Table 1 reproduced in Section 4. |
| Massara & Sheth (2018), [`arXiv:1811.03132`](https://arxiv.org/abs/1811.03132) | Sec. 3, 4 (Eq. 25), 5, Appendix A | **Closest prior result.** Combines EST profile form (Eq. 29) with Bernardeau mapping (Eq. 2) and adds moving-center bias-evolution term $\delta_2(r)$ (Eqs. 13–18). Crucially, it **fits $(b_{10}, b_{01})$ as free parameters** (Tables 1–2; Sec. 5.1: *"predicting how these parameters depend on void size is beyond the scope of this work"*), uses single-stream Bernardeau approximation without shell crossing, and notes (Sec. 3.3) that averaging and evolution do not commute without computing the conditional Gaussian ensemble average. |
| Schuster, Hamaus, Pisani, Dolag & Weller (Sep 2025), [`arXiv:2509.07092`](https://arxiv.org/abs/2509.07092) | Sec. 2 (Table 1), 3.1, 5.1, 6.2, GitHub CSVs | Magneticum hydrodynamical simulation VIDE/ZOBOV watershed void profiles ($z=5.04\to 0.00$, WMAP7). Public CSVs (`Fig5_midres_cdm_voids.csv`, `Fig13_ultra_hr.csv`) downloaded from `github.com/nicosmo/void_profile_analysis` and used in Section 7. |
| Monllor-Berbegal et al. (Oct 2026), [`arXiv:2610.18348`](https://arxiv.org/abs/2610.18348) | Sec. 4.3, 4.4 | DESI DR1 BGS/LRG AVISM void catalogues; fits empirical Ricciardelli (2013) form and infers mass profile from TNG300-2 matched mocks. |
| Martin et al. (Jul 2025/Jan 2026), *MNRAS*, [`arXiv:2507.13450`](https://arxiv.org/abs/2507.13450) | Abstract | UNIONS × BOSS weak-lensing detection ($6.2\sigma$) of void matter profiles using parametric/empirical fits. |
| Findlay & Nadathur (May/Aug 2026), [`arXiv:2605.03779`](https://arxiv.org/abs/2605.03779) | Abstract, Sec. 3.1 | VERSUS spherical void finder aligned with excursion-set void size function predictions (no first-principles profile prediction). |
| Stopyra, Peiris, Pontzen, Jasche & Lavaux (2021), *MNRAS*, [`arXiv:2007.14395`](https://arxiv.org/abs/2007.14395) | Outline, abstract | Tests linearity and Zel'dovich evolution of "anti-halo" voids identified in inverted initial conditions. |

**What is new here relative to Massara & Sheth (2018) and Verza et al. (2024):**
1. Eliminates the free profile parameters $(b_{10}, b_{01})$ entirely by sampling the exact joint Gaussian covariance of $(\bar\delta_L(q_1,\dots,q_{N_s}), \bar\delta_p(q_{\rm check}), y_0, y_1, x_H)$ conditioned on exact EST weighting $y_1 \Theta(y_1) F_{\rm BBKS}(x_H) \Theta(x_H)$ and filter-consistent global first-crossing $\bar\delta_p(q_{\rm check}) > \delta_v^L$.
2. Resolves the non-commutation $\langle \mathcal{E}[\delta_L] \rangle \neq \mathcal{E}[\langle \delta_L \rangle]$ by evolving every realization individually through an exact flat-$\Lambda$CDM $N_s$-shell collisionless Lagrangian solver past shell crossing.
3. Incorporates exact 3D correlated radial Doroshkevich traceless tidal shear evolved via uncapped 4th-order RK4 Bond–Myers (1996) 3-axis ellipsoidal dynamics, cutting the wall-region error sharply (e.g., $\delta_v=-0.5$ Lagrangian `PM_fix` RMSE $0.0752\to 0.0565$).
4. Introduces direct Eulerian largest-crossing selection (`T8`) on the evolved ellipsoidal multi-shell ensemble, matching the Banerjee & Dalal (2016) / Pylians3 spherical-underdensity void finder without locking $y_0 = \delta_v^L$ and cleanly rejecting unclosed outer crossings beyond $r_{\max,f}$.
5. Demonstrates a positivity-preserving multiplicative coupling $1+\delta_m = (1+\delta_{T7})(1+\delta_2)$ for the Massara–Sheth void-motion bias-evolution term, removing unphysical negative interior undershoots and cleanly separating where $\delta_2$ applies (conserved advected centers, `PM_adv`) versus where pure Eulerian selection (`T8`, without $\delta_2$) wins across all thresholds and redshifts tested.

*(Note on `already_solved`: the problem is explicitly **not** already solved as of Dec 2026, confirmed by `2601.14362` Sec. 3.2.1 and `2612.18086` Sec. 2.6/4.2.)*

---

## 2. Mathematical Formulation (E-CGMSE)

All computations use flat $\Lambda$CDM with exact Heath linear growth factor $D(a) \propto E(a)\int_0^a [x E(x)]^{-3} dx$ (normalized $D(1)=1$), growth rate $f(a) = d\ln D/d\ln a$, and Eisenstein & Hu (1998) full baryon-wiggle transfer function $T(k)$ normalized so $\sigma(R=8\,h^{-1}\mathrm{Mpc}) = \sigma_8$. Main benchmarks use Planck 2018 ($\Omega_m=0.315, \Omega_b=0.0493, h=0.6736, n_s=0.9649, \sigma_8=0.8111$); Magneticum checks use WMAP7 ($\Omega_m=0.272, \Omega_b=0.0456, h=0.704, n_s=0.963, \sigma_8=0.809$).

### 2.1 Constrained Gaussian Initial Profile & Filter-Consistent Global First-Crossing (`cosmology.py`, `cgmse_theory.py`)

For a void defined on Eulerian radius $R_v$ and nonlinear enclosed threshold $\delta_v$ at redshift $z$ ($a=(1+z)^{-1}$), exact inversion of the flat-$\Lambda$CDM spherical top-hat ODE gives the linearly extrapolated ($z=0$) threshold $\delta_v^L$ and Lagrangian radius $R_L = R_v (1+\delta_v)^{1/3}$.

Because any mesh void finder locates minima on a finite grid (smoothing scale $R_g$; we match $R_g = 0.5\,\Delta x$), the constraint field uses the regularized spherical top-hat window $W_p(kR) = W_{\rm TH}(kR)\exp(-\tfrac{1}{2}k^2 R_g^2)$, keeping $\sigma_2$ finite for CDM. By rotational invariance, only three scalar constraints correlate with the spherically averaged enclosed-mass profile $\bar\delta_L(q)$:
$$y_0 = \delta_p(R_L), \qquad y_1 = \partial_{R_L}\delta_p(R_L), \qquad x_H = +\nabla^2 \delta_p(R_L)/\sigma_2,$$
with Fourier kernels $W_p(kR_L)$, $\partial_{R_L}W_p(kR_L)$, and $-(k^2/\sigma_2)W_p(kR_L)$. (Spatial gradients $\nabla\delta_p$ and traceless Hessian modes are strictly orthogonal to $\bar\delta_L(q)$.) Under the excursion-set trough (EST) density (Paranjape & Sheth 2012; Massara & Sheth 2018 Appendix A, symmetry $\delta\to -\delta$ from maxima to minima), conditioning on $y_0 = \delta_v^L$ yields
$$P_{\rm EST}(y_1, x_H \mid y_0 = \delta_v^L) \propto y_1\,\Theta(y_1)\,F_{\rm BBKS}(x_H)\,\Theta(x_H)\,\mathcal{N}\!\left((y_1,x_H);\boldsymbol\mu_2,\boldsymbol\Sigma_2\right),$$
where $F_{\rm BBKS}(x)$ is BBKS (1986) Eqs. (A14)–(A19).

Given a vector $\mathbf{d} = (\bar\delta_L(q_1),\dots,\bar\delta_L(q_{N_s}), \delta_p(q_{\rm check},1),\dots,\delta_p(q_{\rm check},64))^T$ with exact covariance $\mathbf{C}_{\rm all}$ and cross-covariance $\mathbf{C}_{qc,{\rm all}}$, each draw combines an importance-sampled constraint vector $\mathbf{c}^{(i)}$ with a conditional Gaussian residual $\mathbf{z}\mathbf{L}_{\Sigma}^T$ ($\boldsymbol\Sigma = \mathbf{C}_{\rm all} - \mathbf{C}_{qc,{\rm all}}\mathbf{C}_{cc}^{-1}\mathbf{C}_{qc,{\rm all}}^T$, square root via clipped symmetric eigendecomposition). Global first-crossing enforces $\delta_p^{(i)}(q_{\rm check}) > \delta_v^L$ on a **fixed** 64-point log grid $q_{\rm check} \in [1.01 R_L, q_{\max}]$ using the **exact same filter $W_p$** as $y_0$—making acceptance strictly independent of $N_s$. Note on shell-smoothing flag: `cgmse_theory.py` defaults to `use_pure_tophat_shells=True` (`smooth_mass_shells=False`), whereas `run_benchmarks.py` and `ellipsoidal_cgmse.py` pass `smooth_mass_shells=True` (`use_pure_tophat_shells=False`) to match the $R_g$-smoothed mesh density field; the measured sensitivity is reported explicitly in Section 5.1 (`RMSE = 0.01547`, `max_abs = 0.03231`).

### 2.2 Exact Flat-$\Lambda$CDM $N_s$-Shell Collisionless Solver (`spherical_model.py`)

Shells are placed on $[0, q_{\max}]$ with edges $q_{j\pm 1/2}$, exact shell mass weights $\Delta q_j^3 = q_{j+1/2}^3 - q_{j-1/2}^3$, and center radii $q_j = [\tfrac{1}{2}(q_{j-1/2}^3 + q_{j+1/2}^3)]^{1/3}$ so $M_{\rm init}(<q_j) = q_j^3$ to machine precision. Each shell's comoving radius $x_j(\ln a) = r_j/a$ obeys (by Gauss's law, with $\Lambda$ canceling identically against $\ddot a$):
$$x_j'' + \left(2 + \frac{d\ln H}{d\ln a}\right) x_j' = -\frac{1}{2}\Omega_m(a)\left[\frac{M(<x_j)}{x_j^3} - 1\right] x_j, \qquad M(<x_j) = \sum_{k:\,x_k < x_j} \Delta q_k^3 + \tfrac{1}{2}\Delta q_j^3,$$
integrated by RK4 in $\ln a$ from $a_i = \min(10^{-2}, 0.1 a)$ with 2nd-order spherical growing-mode ICs ($\delta_i = \delta_1 + \tfrac{17}{21}\delta_1^2$, $\delta_i' = f_i(\delta_1 + \tfrac{34}{21}\delta_1^2)$) and insertion-sort tracking of arbitrary shell crossings. Each shell deposits continuously in $r^3$ across half-distances to neighbors into Eulerian radial bins (falling back to point deposition only if a shell reverses), conserving mass across crossings.

### 2.3 Exact 3D Doroshkevich Shear & Bond–Myers Ellipsoidal Coupling (`ellipsoidal_cgmse.py`)

By rotational invariance, the traceless initial tidal shear tensor $\tilde\Phi_{ij}(q)$ is statistically independent of all spherically averaged quantities $\bar\delta_L(q')$, with exact Gaussian covariance
$$\langle \tilde\Phi_{ij}(q)\tilde\Phi_{kl}(q')\rangle = \frac{C_{qq}(q,q')}{15}\left(\delta_{ik}\delta_{jl} + \delta_{il}\delta_{jk} - \tfrac{2}{3}\delta_{ij}\delta_{kl}\right).$$
We sample 5 independent Gaussian fields on $q_1,\dots,q_{N_s}$ from the eigen square root of $C_{qq}$ (two diagonal orthonormal modes scaled by $\sqrt{2/15}$ and three off-diagonals scaled by $1/\sqrt{15}$) and diagonalize at each $(m, j)$ to obtain exact traceless eigenvalues $(s_1, s_2, s_3)$ with $s_1+s_2+s_3=0$ and $\langle \sum s_k^2\rangle = \tfrac{2}{3}\sigma^2(q)$.

For each shell, Bond & Myers (1996) 3-axis scale factors $(a_1, a_2, a_3)$ evolve alongside linear growth $D(a)$ via
$$a_k'' + \left(2 + \frac{d\ln H}{d\ln a}\right) a_k' = -\frac{3}{2}\Omega_m(a) a_k \left[\frac{\delta_E}{3} + \frac{b_k'}{2}\delta_E + D(a) s_k\right], \qquad \delta_E = (a_1 a_2 a_3)^{-1} - 1,$$
with $b_k' = \alpha_k - \tfrac{2}{3}$, $\alpha_k = a_1 a_2 a_3 \int_0^\infty dt\,[(a_k^2+t)\prod_l(a_l^2+t)^{1/2}]^{-1}$ evaluated by **8-point Gauss–Legendre quadrature** (`_GL8_U`, `_GL8_W` in `ellipsoidal_cgmse.py`) under $t = (a_1 a_2 a_3)^{2/3} u^2/(1-u)^2$ (normalized to $\sum \alpha_k = 2$). Integration uses **full un-capped 4th-order RK4** (`_bm_rhs`, `_evolve_bm_one`) over all `n_steps` with collapse floor $a_k \ge a_{\rm floor}=0.12$ (sensitivity $\le 0.00037$ over $0.08\text{--}0.25$). The shell's semi-axes are volume-matched to the exact $N_s$-shell radial solution: $r_k = x_j (a_k / (a_1 a_2 a_3)^{1/3})$. Equal-mass Lagrangian solid-angle elements along $N_{\rm dirs}=32$ Fibonacci unit-sphere directions $\hat{\mathbf{n}}$ map to Eulerian radius $r(\hat{\mathbf{n}}) = (r_1^2 \hat n_1^2 + r_2^2 \hat n_2^2 + r_3^2 \hat n_3^2)^{1/2}$ and deposit into radial bins, conserving total mass identically and reducing to spherical CGMSE (`T4`) when $s_k = 0$. *(An earlier draft used semi-implicit Euler capped at `min(n_steps, 48)`, causing a $1.02\%$ radius error at $s=0$ and artificially flattening `n_steps` convergence; switching to uncapped RK4 + 8-pt Gauss–Legendre eliminated both—see Section 5.1.)*

### 2.4 Model Hierarchy (Ablation Ladder `T0`–`T8`) & Selection Variants

- **`T0`**: Linear threshold-only mean $\langle\bar\delta_L(q)\mid y_0=\delta_v^L\rangle D(a)$.
- **`T1`**: `T0` mapped by Bernardeau (1994) $(1 - D\bar\delta_L/\delta_c)^{-\delta_c} - 1$.
- **`T2`**: Local EST mean profile mapped by exact $\Lambda$CDM single-stream spherical evolution (truncated at first shell crossing if any).
- **`T3`**: Accepted EST mean profile evolved by exact $N_s$-shell solver (single deterministic profile; omits averaging–evolution non-commutation).
- **`T4` (CGMSE-sph)**: Full conditional Gaussian ensemble + global first-crossing + $N_s$-shell solver.
- **`T5` (CGMSE-sph + $\delta_2$)**: `T4` plus additive Massara & Sheth (2018) moving-center bias-evolution term $\delta_2(r, a) = D^2(a)\int\frac{k^2 dk}{2\pi^2} P_L(k) b_v(kR_L) W_p(kR_L) j_0(kr)$, with $b_v(k) = 1 - k^2 s_0^{pp}/s_1^{pp}$.
- **`T7` (E-CGMSE, Lagrangian EST)**: `T4` + exact Doroshkevich Bond–Myers ellipsoidal shear (`n_shells=128, n_steps=60, n_dirs=32, n_mc=2000\text{--}2500` in production).
- **`T7+δ₂`**: Positivity-preserving multiplicative coupling $1 + \delta_m = (1 + \delta_{T7})(1 + \delta_2)$ for conserved, advected void centers (exact $b_E = b_L + 1$ limit at large $r$).
- **`T8` (E-CGMSE, Eulerian SU selection)**: Importance-samples $y_0 \sim \mathcal{N}(\delta_v^L, \sigma_{\rm imp}^2)$ with exact prior ratio $\mathcal{N}(y_0;0,\sigma_0^2)/\mathcal{N}(y_0;\delta_v^L,\sigma_{\rm imp}^2)$ and BBKS minimum weight $F_{\rm BBKS}(x_H)$ (no fixed $y_0=\delta_v^L$ lock, no Lagrangian $y_1$ lock), evolves every realization in 3D ellipsoidal multi-shell dynamics, computes $\Delta_m^{(i)}(<r)$ on a fine radial grid of `nr_f=240` bins extending to $r_{\max,f} = \min(3.5 R_v, 0.98 q_{\max})$ (`r_max_f_fac=6.0` for Magneticum), locates the **true largest upward crossing** $R_{v,i}$ across all of $(0, r_{\max,f}]$ where $\Delta_m^{(i)}(<R_{v,i}) = \delta_v$, **explicitly rejects** realizations that remain $\le \delta_v$ at $r_{\max,f}$ (`n_unclosed`), keeps only those with $r_{\rm lo} \le R_{v,i} \le r_{\rm hi}$ (`[0.85, 1.15] R_v`, with no boundary pileup), rescales $u = r/R_{v,i}$, stacks importance-weighted $\delta_m(u)$, and reports 16-chunk weighted MC SEMs (`mc_err_t8`) plus diagnostics `ESS`, `frac_near_rhi` (fraction with $R_{v,i} > 0.98 r_{\rm hi}$), `Delta_at_1`, and `Delta_at_3`. **`T8+δ₂`** multiplies $(1+\delta_{T8})(1+\delta_2)$. *(The identical largest-crossing / reject-unclosed fix was also applied to the spherical variant `T6` in `cgmse_theory.py`. An earlier v1 draft contained an `elif Db <= delta_v` overwrite bug that pinned $72\%$ of accepted `T8` voids at $r_{\rm hi}$ and erased the compensation wall; removing it restored `Delta_at_1 = -0.4998`, `frac_near_rhi = 0.08\text{--}0.10`, `n_unclosed = 0`, and the wall peak across all benchmarks.)*

---

## 3. Independent 3D Dark-Matter PM Simulation & Void Finders (`pm3d_sim.py`)

We run an independent 3D dark-matter particle-mesh (PM) code (single-threaded Numba + `numpy.fft.rfftn`):
- Hermitian Gaussian initial conditions from Eisenstein–Hu $P_L(k)$, **2LPT** displacements and canonical momenta $u = a^2 E(a)\,dx/d\ln a$ at $z_{\rm init} = 49$ (exact $\Lambda$CDM $D_2, f_2$ ODE).
- KDK leapfrog in $\sqrt{a}$ (`n_steps = 50` production; `25, 50, 100` tested), CIC deposit/interpolation, Fourier Poisson solver with CIC$^2$ deconvolution capped at $0.05$. (Sign verified: $F = -\nabla\phi$ with $\nabla^2\phi = +\delta$ gives $du/d\ln a = +1.5\,\Omega_m F / (aE)$.)
- **Population A (Lagrangian EST voids)**: 26-neighbor local minima of $W_p$-smoothed $\delta_L$ with largest crossing radius at $\Delta_L(<R_L) \le \delta_v^L$ ($\Delta R = 0.25\,h^{-1}\mathrm{Mpc}$), non-overlapping ($|\mathbf{x}_i - \mathbf{x}_j| \ge R_i + R_j$, largest first); stacked at $z$ around both fixed initial center $\mathbf{q}_0$ (`PM_fix`) and 1LPT-advected center $\mathbf{x}_0 = \mathbf{q}_0 + D(a)\bar{\boldsymbol\Psi}_{R_L}(\mathbf{q}_0)$ (`PM_adv`).
- **Population B (Eulerian BD16 / Pylians3 voids)**: Exact Banerjee & Dalal (2016) algorithm directly on the evolved nonlinear density mesh $\delta_m(\mathbf{x}, z)$: scan radii largest-to-smallest ($\Delta R = 0.25\,h^{-1}\mathrm{Mpc}$ in ablation, threshold, redshift, and radius sweeps; $\Delta R = 0.50\,h^{-1}\mathrm{Mpc}$ in the tracer check), collect cells with $\Delta_m(<R) \le \delta_v$ sorted deepest-first, accept non-overlapping spheres with $|\mathbf{x}_i - \mathbf{x}_j| \ge R_i + R_j$.
- Production suite: 4 independent $128^3$, $L = 500\,h^{-1}\mathrm{Mpc}$ boxes (seeds `42, 101, 202, 303`; $\Delta x = 3.906\,h^{-1}\mathrm{Mpc}$; $R_g = 0.5\Delta x = 1.953\,h^{-1}\mathrm{Mpc}$; total volume $0.5\,(h^{-1}\mathrm{Gpc})^3$). Error bars are realization-to-realization SEMs across the 4 boxes.

---

## 4. Exact Validation & Limiting-Case Tests (`data/validation.json`)

| Test | Result |
|---|---|
| Growth $D(a), f(a)$: Heath integral vs ODE ($a \in [0.1, 1]$) | $\max|\Delta D| = 1.49\times 10^{-12}$, $\max|\Delta f| = 1.22\times 10^{-11}$ |
| Power spectrum normalization $\sigma_8$ (target $0.811100$) | $0.811100$ |
| 2LPT EdS limit ($a=0.5$): $D_2/(-\tfrac{3}{7}D_1^2)$, $f_2$ | $1.000011$, $2.000000$ |
| EdS top-hat ODE vs exact parametric cycloid ($\delta_L = -0.4\text{ to }-4.0$) | $\max|\Delta\delta_E| = 6.51\times 10^{-10}$ to $2.65\times 10^{-8}$ |
| Planck 18 top-hat vs `arXiv:2612.18086` Table 1 ($\delta_v=-0.3\text{ to }-0.8$) | $\delta_L$: $-0.3994,-0.6016,-0.8675,-1.2373,-1.7983,-2.7859$ vs pub $-0.40,-0.60,-0.87,-1.24,-1.80,-2.78$; $R/R_L$: $1.1262\text{--}1.7100$ vs pub $1.13\text{--}1.71$ |
| Planck 13 top-hat vs `arXiv:2401.14451` Table 1 ($z=1, z=0$) | All 12 entries match to $\le 0.0005$ (e.g. $\delta_L=-2.786$: $z=1\ -0.6837$ vs $-0.684$, $z=0\ -0.8000$ vs $-0.800$) |
| $N_s$-shell uniform inverse top-hat ($\delta_L=-1.8, z=0, q<18$) | $\max|x/q - y_{\rm exact}| = 2.44\times 10^{-4}$ |
| $N_s$-shell linear regime ($z=19$, compensated Gaussian) | $\max|\Delta_{N_s} - D\bar\delta_L| = 1.03\times 10^{-2}$; mass integral $-2.32\times 10^{-5}$ |
| $N_s$-shell compensated ($z=0$) & deep shell crossing ($\delta_L=-4.0$) | Mass integral $-2.33\times 10^{-5}$ ($z=0$); deep crossing: $20$ inverted pairs, peak $\delta = +2.447$, min $-0.868$, mass integral $-5.19\times 10^{-6}$ |
| Doroshkevich shear moments ($20{,}000$ draws, $q=[10,20,30]$) | $\max|\sum s_k| = 1.22\times 10^{-15}$; $\langle\sum s_k^2\rangle/(\tfrac{2}{3}\sigma^2) = [1.0052, 1.0065, 1.0046]$ |
| 3D PM fundamental-mode growth ($64^3, L=500, k_0=0.0126$) | $P_{\rm PM}/(D^2 P_{\rm IC}) = 0.9965\ (z=5),\ 0.9964\ (z=2),\ 0.9944\ (z=1),\ 0.9925\ (z=0)$ |
| Isolated 3D spherical void ($96^3, L=400$) vs 1D $N_s$-shell | $\mathrm{RMSE}_{\rm all} = 0.0135$; $\mathrm{RMSE}(r>8\,h^{-1}\mathrm{Mpc}) = 0.0061$ |

*(Note: in `linear z=19`, the $0.0103$ max error occurs in the innermost radial bin from finite $N_s=200$ linear-shell interpolation of the steep Gaussian core, while outer bins match to $<10^{-3}$. For `PM low-k` averaged over $k < 0.06$, the $0.976$ factor is the diagnostic CIC density-assignment window $\mathrm{sinc}^4(k\Delta x/2)$ on the $64^3$ mesh.)*

---

## 5. Convergence Tables (One Step Beyond Relied-Upon Settings)

### 5.1 E-CGMSE Theory Convergence (`T7` and `T8`, $z=0, \delta_v=-0.5, R_g=1.953$; `data/convergence_theory.json`)

**`T7` Lagrangian EST** (`Rv=17.0`; baseline `n_shells=128, n_steps=60, k_max=50, q_max_fac=5.0, n_dirs=32, n_mc=2000, a_collapse_floor=0.12`; global reference `n_shells=256, n_steps=200, k_max=100, q_max_fac=6.5, n_dirs=64, n_mc=4000`, `seed=101`, whose $0.00563$ floor at `n_shells=256` reflects combined independent-seed MC noise):

| Parameter | Sweep values $\to$ RMSE vs finest in sweep (`rmse_vs_ref` in parentheses) | Relied-upon | Beyond |
|---|---|---|---|
| `n_shells` | `64`: $0.01010$ ($0.01425$), `100`: $0.00433$ ($0.00777$), **`128`**: **$0.00328$** ($0.00682$), `200`: $0.00227$ ($0.00613$), `256`: $0.00000$ ($0.00563$) | `128` | `200, 256` |
| `n_steps` (uncapped RK4) | `30`: $0.00001$ ($0.00682$), **`60`**: **$0.00000$** ($0.00682$), `120`: $0.00000$ ($0.00682$), `240`: $0.00000$ ($0.00682$) | `60` | `120, 240` |
| `k_max` [$h$/Mpc] | `10`: $0.00000$, `25`: $0.00000$, **`50`**: **$0.00000$**, `100`: $0.00000$ (all $0.00682$ vs ref) | `50` | `100` |
| `q_max_fac` | `4.0`: $0.00403$ ($0.00608$), **`5.0`**: **$0.00336$** ($0.00682$), `6.5`: $0.00000$ ($0.00851$) | `5.0` | `6.5` |
| `n_dirs` | `8`: $0.00763$ ($0.01016$), `16`: $0.00281$ ($0.00716$), **`32`**: **$0.00250$** ($0.00682$), `64`: $0.00029$ ($0.00506$), `128`: $0.00000$ ($0.00521$) | `32` | `64, 128` |
| `n_mc` | `500`: $0.00560$ ($0.00621$), `1000`: $0.00217$ ($0.00680$), **`2000`**: **$0.00243$** ($0.00682$), `4000`: $0.00000$ ($0.00702$) | `2000` | `4000` |
| `a_collapse_floor` | `0.08`: $0.00037$ ($0.00687$), **`0.12`**: **$0.00029$** ($0.00682$), `0.18`: $0.00019$ ($0.00677$), `0.25`: $0.00000$ ($0.00665$) | `0.12` | `0.08, 0.25` |

- **Why `k_max` is identically flat (`0.00000`)**: the Gaussian smoothing factor $\exp(-\tfrac{1}{2}k^2 R_g^2)$ with $R_g = 1.953\,h^{-1}\mathrm{Mpc}$ already gives $\exp(-\tfrac{1}{2}(10\times 1.953)^2) < 10^{-82}$ at $k = 10\,h\,\mathrm{Mpc}^{-1}$, so all UV modes above $k \sim 5\,h\,\mathrm{Mpc}^{-1}$ are suppressed to machine zero.
- **Shell-smoothing convention sensitivity (`t7_smooth_vs_pure_tophat`)**: comparing `smooth_mass_shells=True` (used in `run_benchmarks.py` and `ellipsoidal_cgmse.py` to match the $R_g$-smoothed mesh density) against `smooth_mass_shells=False` (the `use_pure_tophat_shells=True` default of `cgmse_theory.py`) gives `RMSE = 0.01547`, `max_abs = 0.03231` (chiefly in the core, $-0.6166$ vs $-0.6489$ at $u=0.1$).

**`T8` Eulerian BD16 selector** (`Rv=16.802`; baseline `n_shells=128, n_steps=50, n_mc=12000, nr_f=240, r_max_f_fac=3.5, n_dirs=32`; `mc_err_max` is the max 16-chunk weighted MC SEM across $u=0.1\text{--}2.9$):

| Parameter | Sweep values $\to$ RMSE vs finest (`ESS`, `frac_near_rhi`, `Δ(<1)`, `mc_err_max`, `n_unclosed`) | Relied-upon | Beyond |
|---|---|---|---|
| `n_mc` | `4000`: $0.02230$ (`151.1, 0.0759, -0.5000, 0.01975, 0`), `8000`: $0.00909$ (`251.1, 0.0860, -0.4999, 0.02061, 0`), `16000`: $0.00000$ (`571.0, 0.0903, -0.4999, 0.01450, 0`) | `12000–16000` | `16000` |
| `n_shells` | `64`: $0.01179$ (`496.5, 0.0887, -0.4997, 0.01365, 0`), **`128`**: **$0.00652$** (`457.6, 0.0929, -0.5004, 0.01403, 0`), `192`: $0.00000$ (`463.4, 0.0825, -0.4999, 0.01240, 0`) | `128` | `192` |
| `n_steps` (uncapped RK4) | `30`: $0.00001$ (`457.6, 0.0929, -0.5003, 0.01403, 0`), **`60`**: **$0.00000$** (`457.6, 0.0929, -0.5004, 0.01403, 0`), `120`: $0.00000$ (`457.6, 0.0933, -0.5004, 0.01403, 0`) | `50` | `60, 120` |
| `nr_f` | `120`: $0.00169$ (`457.6, 0.0881, -0.4997, 0.01430, 0`), **`240`**: **$0.00117$** (`457.6, 0.0929, -0.5004, 0.01403, 0`), `480`: $0.00000$ (`455.6, 0.0906, -0.5002, 0.01465, 0`) | `240` | `480` |
| `r_max_f_fac` | `2.5`: $0.00107$ (`452.9, 0.0968, -0.4998, 0.01482, 18`), **`3.5`**: **$0.00082$** (`457.6, 0.0929, -0.5004, 0.01403, 0`), `4.8`: $0.00000$ (`451.4, 0.0919, -0.4998, 0.01465, 0`) | `3.5` | `4.8` |

Every `T7` parameter is converged to $\le 0.0034$ (`n_steps=30 -> 1e-5`), and every `T8` discretization parameter is converged to $\le 0.0065$ (`nr_f=0.00117`, `r_max_f_fac=0.00082`, `n_steps <= 1e-5`), with `n_unclosed = 0` at `r_max_f_fac >= 3.5` (`18` caught and rejected at `2.5`), exact crossing calibration `Delta_at_1 = -0.5004` to `-0.4998`, and `frac_near_rhi ≈ 0.08–0.09` (no boundary pileup!). Notice `T8` MC sampling noise at `n_mc=12000` (`ESS ~ 450–585`) is `mc_err_max ≈ 0.011–0.015`, properly accounted for by the error bars in Figure 1 (bottom panels) and reported per bin below. *(In `fig3_convergence.png` top-left, `T7` and `T8` `n_steps` sit at the plotted floor of $10^{-5}$.)*

### 5.2 3D PM Simulation Convergence (BD16, $z=0, \delta_v=-0.5, R_v\in[15,19]$, fixed $R_g=1.953$; `data/convergence_pm.json`)

| Sweep | Config 1 | Config 2 (production) | Config 3 (beyond) |
|---|---|---|---|
| Resolution ($L=500$) | $64^3$ ($\Delta x=7.812, N_v=239$): $\mathrm{RMSE}=0.20854$ ($0.12343$ excl. empty $u=0.3$ bin) | $128^3$ ($\Delta x=3.906, N_v=454$): **$0.02520$** ($0.02569$ excl. $u=0.3$) | $192^3$ ($\Delta x=2.604, N_v=477$): $0.00000$ |
| KDK steps ($128^3, L=500$) | `25`: $0.00170$ | `50`: **$0.00082$** | `100`: $0.00000$ |
| ICs ($z_{\rm init}=49$) | 1LPT: $0.00277$ | 2LPT: **$0.00000$** | — |
| Box size ($\Delta x=3.906$) | $L=250$ ($64^3, N_v=46$): $0.01049$ | $L=500$ ($128^3, N_v=454$): **$0.00608$** | $L=750$ ($192^3, N_v=1470$): $0.00000$ |

Notice the genuine physics in the $128^3 \to 192^3$ comparison: at $192^3$, the compensation wall at $u=1.3\text{--}1.5$ sharpens slightly ($+0.091, +0.144$ vs $+0.020, +0.114$ at $128^3$; $\mathrm{RMSE}=0.02520$), while $L=500$ vs $L=750$ at matched $\Delta x$ agrees to $0.00608$. Thus the $128^3$ PM wall peak carries a $\sim 0.025$ finite-force-resolution smoothing compared to $192^3$ (Figure 3 top-right).

---

## 6. Main Quantitative Results vs $4\times 128^3$ 3D PM Simulations (`data/production_benchmarks.json`)

### 6.1 Ablation Ladder `T0`–`T8` ($z=0$, Figure 1)

| Population & threshold | $N_v$ | $\langle R_v\rangle$ | `T0` lin | `T1` Bern | `T2` SS | `T3` $N_s$-mean | `T4` sph | `T7` ell | `T7+δ₂` | `T8` Eul | `T8+δ₂` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Lag `PM_fix`, $\delta_v=-0.5$ | 2101 | 16.733 | 0.2751 | 0.1383 | 0.0594 | 0.0635 | 0.0752 | **0.0565** | — | — | — |
| Lag `PM_adv`, $\delta_v=-0.5$ | 2101 | 16.733 | — | — | — | — | 0.0592 | 0.0568 | **0.0382** | — | — |
| Eul `BD16`, $\delta_v=-0.5$ | 1680 | 16.802 | — | — | — | — | — | 0.0569 | 0.0933 | **0.0503** | 0.0758 |
| Lag `PM_fix`, $\delta_v=-0.7$ | 356 | 19.383 | 0.6462 | 0.0743 | 0.0297 | 0.0300 | 0.0352 | **0.0277** | — | — | — |
| Lag `PM_adv`, $\delta_v=-0.7$ | 356 | 19.383 | — | — | — | — | 0.0332 | 0.0373 | **0.0123** | — | — |
| Eul `BD16`, $\delta_v=-0.7$ | 561 | 16.529 | — | — | — | — | — | 0.0348 | 0.0700 | **0.0248** | 0.0569 |

(`T8` diagnostics in ablation, `n_mc=16000, n_unclosed=0`: $\delta_v=-0.5$ has `sel=3064, ESS=585.9, frac_near_rhi=0.0973, Δ(<1)=-0.4998, Δ(<3)=-0.0088, mc_err_max=0.0112`; $\delta_v=-0.7$ has `sel=4043, ESS=1170.0, frac_near_rhi=0.0866, Δ(<1)=-0.6998, Δ(<3)=-0.1000, mc_err_max=0.0067`.)

**Key profile values across $r/R_v = 0.1, 0.3, \dots, 2.9$ ($z=0$, zero free parameters):**
- **$\delta_v=-0.7$ Lag advected (`RMSE = 0.0123`):**
  - `PM_adv`: `[-0.809, -0.789, -0.764, -0.701, -0.566, -0.371, -0.214, -0.119, -0.067, -0.048, -0.039, -0.032, -0.031, -0.022, -0.018]`
  - `T7+δ₂`:  `[-0.790, -0.793, -0.787, -0.702, -0.572, -0.384, -0.212, -0.130, -0.090, -0.066, -0.047, -0.037, -0.026, -0.018, -0.013]`
- **$\delta_v=-0.7$ Eulerian BD16 (`RMSE = 0.0248`):**
  - `BD16`:   `[-0.811, -0.807, -0.780, -0.739, -0.670, -0.535, -0.341, -0.182, -0.100, -0.068, -0.054, -0.043, -0.033, -0.028, -0.024]`
  - `T8`:     `[-0.793, -0.786, -0.772, -0.735, -0.644, -0.470, -0.294, -0.181, -0.126, -0.092, -0.064, -0.047, -0.037, -0.029, -0.023]`
  - `T8_err`: `[0.002, 0.002, 0.001, 0.001, 0.001, 0.005, 0.006, 0.007, 0.005, 0.006, 0.005, 0.005, 0.006, 0.006, 0.005]`
- **$\delta_v=-0.5$ Lag advected (`RMSE = 0.0382`, high compensation wall):**
  - `PM_adv`: `[-0.673, -0.644, -0.600, -0.479, -0.262, -0.023, +0.116, +0.141, +0.116, +0.082, +0.055, +0.038, +0.023, +0.013, +0.006]`
  - `T7+δ₂`:  `[-0.608, -0.636, -0.643, -0.563, -0.274, +0.043, +0.168, +0.139, +0.090, +0.060, +0.040, +0.028, +0.021, +0.018, +0.013]`
- **$\delta_v=-0.5$ Eulerian BD16 (`RMSE = 0.0503` for `T8`, `0.0758` for `T8+δ₂`):**
  - `BD16`:   `[-0.695, -0.673, -0.639, -0.574, -0.451, -0.221, +0.025, +0.125, +0.115, +0.079, +0.048, +0.029, +0.014, +0.005, -0.002]`
  - `T8`:     `[-0.604, -0.627, -0.621, -0.568, -0.405, -0.138, +0.020, +0.047, +0.034, +0.019, +0.011, +0.008, +0.010, +0.009, +0.009]`
  - `T8_err`: `[0.006, 0.003, 0.002, 0.001, 0.002, 0.007, 0.009, 0.011, 0.011, 0.010, 0.007, 0.007, 0.007, 0.007, 0.006]`
  - `T8+δ₂`:  `[-0.592, -0.628, -0.642, -0.571, -0.314, -0.013, +0.122, +0.121, +0.087, +0.057, +0.039, +0.029, +0.026, +0.022, +0.019]`

**Physics revealed by the ablation:**
1. Adding exact Doroshkevich Bond–Myers ellipsoidal shear (`T4 -> T7`) cuts `PM_fix` RMSE by $24.9\%$ ($\delta_v=-0.5$: $0.0752\to 0.0565$) and $21.3\%$ ($\delta_v=-0.7$: $0.0352\to 0.0277$), smoothing the overly sharp spherical wall at $u=0.9\text{--}1.3$. *(Note: `T2` slightly beats `T4` in global RMSE on `PM_fix` because `T2`'s single-stream truncation happens to soften the spike differently; `T7` beats both `T2` and `T4`.)*
2. Adding the void-motion bias-evolution term (`T7 -> T7+δ₂`) slashes `PM_adv` RMSE to $0.0382$ ($\delta_v=-0.5$) and **$0.0123$** ($\delta_v=-0.7$), matching the conserved-tracer relation $b_E = b_L + 1$ quantitatively.
3. For **Eulerian BD16** voids, removing the boundary-pileup bug gives a **completely clean unified result**: direct Eulerian selection **`T8` without `δ₂`** beats `T7`, `T7+δ₂`, and `T8+δ₂` at **every** threshold ($\delta_v=-0.4\text{ to }-0.8$) and **every** redshift ($z=0\text{ to }2$), and restores the compensation wall peak location at $u=1.5$ for $\delta_v=-0.5$ (`+0.047` vs `BD16 +0.125`, though still under-predicting the peak height by $\sim 0.078$). Meanwhile `T8+δ₂` hits the wall height (`+0.122` at $u=1.5$) but overshoots at $u=1.1\text{--}1.3$, worsening global RMSE ($0.0758$ vs $0.0503$).
4. **Central `u=0.1 -> 0.3` rise in `T4/T7/T8` (e.g. $\delta_v=-0.5$: `T4: -0.591 -> -0.610`, `T7: -0.619 -> -0.635`, `T8: -0.604 -> -0.627`):** unlike 3D PM (`PM_adv: -0.673 -> -0.644`), the 1D multi-shell ensemble exhibits a slight central bump at $u=0.1$. This is genuine **1D Jensen / non-commutation physics**: in the innermost shell ($q=0.519\,h^{-1}\mathrm{Mpc}$ at $\delta_v=-0.5$), conditional fluctuations are large ($\langle\delta_L\rangle = -1.383$, $\mathrm{std}(\delta_L) = 0.911$), and because nonlinear spherical evolution $\delta_E(\delta_L)$ is strictly convex (upward fluctuations collapse much more strongly than downward fluctuations empty), $\langle\delta_E(\delta_L)\rangle > \delta_E(\langle\delta_L\rangle)$ pushes the mean central density upward. In full 3D, those small-scale fluctuations are distributed off-center throughout the volume inside $R_L$ rather than all acting concentrically at $r=0$.

### 6.2 Threshold, Redshift, and Radius-Bin Sweeps (Figure 2)

| Sweep | Bin | $N_v$ | $\langle R_v\rangle$ | `T7` | `T7+δ₂` | `T8` | `T8+δ₂` | `T8 ESS` | `frac_rhi` | `mc_err_max` |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Threshold ($z=0$, BD16) | $\delta_v=-0.4$ | 1618 | 16.779 | 0.0675 | 0.1159 | **0.0555** | 0.0953 | 258.4 | 0.0818 | 0.0199 |
| | $\delta_v=-0.5$ | 1680 | 16.802 | 0.0569 | 0.0933 | **0.0503** | 0.0758 | 585.9 | 0.0973 | 0.0112 |
| | $\delta_v=-0.6$ | 1324 | 16.669 | 0.0482 | 0.0816 | **0.0424** | 0.0617 | 753.7 | 0.0869 | 0.0125 |
| | $\delta_v=-0.7$ | 561 | 16.529 | 0.0348 | 0.0700 | **0.0248** | 0.0569 | 1170.0 | 0.0866 | 0.0067 |
| | $\delta_v=-0.8$ | 191 | 13.457 | 0.0491 | 0.0922 | **0.0339** | 0.0739 | 816.9 | 0.0862 | 0.0064 |
| Redshift (Lag adv / BD16) | $z=0.0, \delta_v=-0.5$ | 2363 / 1996 | 16.11 / 15.77 | — | **0.0429** | **0.0484** | 0.0852 | 428.7 | 0.0803 | 0.0130 |
| | $z=0.5, \delta_v=-0.5$ | 2186 / 1723 | 16.03 / 15.67 | — | **0.0282** | **0.0353** | 0.0545 | 663.2 | 0.0929 | 0.0066 |
| | $z=1.0, \delta_v=-0.5$ | 1442 / 1077 | 15.96 / 15.56 | — | **0.0218** | **0.0270** | 0.0395 | 818.9 | 0.0924 | 0.0050 |
| | $z=2.0, \delta_v=-0.4$ | 1377 / 1728 | 15.00 / 13.52 | — | **0.0195** | **0.0271** | 0.0334 | 760.5 | 0.0905 | 0.0053 |
| Radius ($z=0, \delta_v=-0.5$, BD16) | $R\in[12,15]$ | 2283 | 13.320 | 0.0822 | 0.1572 | **0.0635** | 0.1243 | 360.7 | 0.0805 | 0.0211 |
| | $R\in[15,19]$ | 1618 | 16.735 | 0.0611 | 0.0951 | **0.0582** | 0.0819 | 471.1 | 0.0868 | 0.0145 |
| | $R\in[19,24]$ | 839 | 21.140 | 0.0514 | 0.0607 | **0.0441** | 0.0522 | 579.0 | 0.0907 | 0.0119 |
| | $R\in[24,32]$ | 480 | 27.110 | **0.0362** | 0.0403 | 0.0363 | 0.0384 | 701.8 | 0.0850 | 0.0100 |

*(Threshold sweep rows for $\delta_v=-0.5$ and $-0.7$ reuse the `n_mc=16000` ablation runs; all other `T8` rows use `n_mc=12000`, `n_steps=50`, `nr_f=240`, `r_max_f_fac=3.5`. Threshold sweep `T8` `Delta_at_1` equals `-0.4002, -0.4998, -0.5998, -0.6998, -0.8000` across $\delta_v=-0.4\text{ to }-0.8$, confirming exact crossing calibration everywhere, and `frac_near_rhi` stays tightly in $0.080\text{--}0.097$. In `fig2_sweeps.png` right panel, the dashed curves plot `T8+δ₂` while the legend lists the `T8` RMSEs.)*

### 6.3 Secondary Checks: Outflow Velocity & Tracer-Selected Voids (Figure 3 bottom)

- **Radial outflow velocity $v_r/(aHR_v)$** (seed 0 particles, $z=0$, BD16, $R_v\in[15,19]$): CGMSE $N_s$-shell (`T4` Lagrangian `vrad`) achieves RMSE $=0.0156$ ($\delta_v=-0.5, N=452$) and $0.0216$ ($\delta_v=-0.7, N=124$), beating threshold-only linear continuity (`vr_lin_cont`: $0.0195, 0.0305$). However, applying linear continuity directly to the measured Eulerian BD16 profile, $-(f_0/3)\Delta_{\rm BD16}(<u)u$ (`vr_lin_from_bd16`), achieves even lower RMSE: **$0.0118$** ($\delta_v=-0.5$) and **$0.0194$** ($\delta_v=-0.7$). Note the **sign** of the residual at $u = 2.9$ (`vr_pm = +0.0026` vs `vr_cgmse = -0.0069` at $\delta_v=-0.5$; `+0.0640` vs `+0.0441` at $\delta_v=-0.7$): `arXiv:1811.03132` Eq. (25) gives
  $$\frac{v_{bm}(r|a)}{f a H r}\,[1+\xi_{bm}(r|a)] = -\frac{\bar\xi_{bm}(r|a)}{3} - b_v\frac{\bar\xi_{mm}(r|a)}{3}.$$
  With $b_v > 0$ at $r > R_L$ and $\bar\xi_{mm} > 0$, the missing $b_v$ term is **negative (inward)**, reducing outflow—*opposite* to the observed `vr_pm > vr_cgmse` sign! Therefore the positive offset cannot be attributed to a missing $b_v$ term; rather it reflects comparing `T4`'s Lagrangian-selected velocity profile against Eulerian-selected non-overlapping BD16 voids (plus nonlinear continuity / selection bias differences, as confirmed by `vr_lin_from_bd16` closing much of the gap).
- **Biased Poisson tracer-selected voids** (zero tuning): draw tracers $n_t(\mathbf{x}) \sim \mathrm{Poisson}[\bar n (1+\delta_m)^\alpha / \langle(1+\delta_m)^\alpha\rangle]$ with $\alpha=1.5$, find BD16 voids in $\delta_t$ with $\delta_v^t=-0.6$ ($R_v\in[15,20], N=1993, \langle R_v\rangle=17.133, \Delta R = 0.5\,h^{-1}\mathrm{Mpc}$), and apply the naive analytic mapping $\delta_v^m = (1+\delta_v^t)^{1/\alpha}-1 = -0.4571$ (measured $\Delta_m(<R_v) = -0.4061$; the $+0.051$ offset is Jensen's inequality from sub-sphere density variance). Without tuning, `T7` predicts the underlying matter profile to $\mathrm{RMSE} = 0.0557$ and fixed `T8` achieves $\mathrm{RMSE} = 0.0605$ (`ESS=368.0, frac_near_rhi=0.0860, mc_err_max=0.0162`, nearly closing its gap to `T7` once the boundary-pileup bug was fixed).

---

## 7. Comparison with Published Magneticum Hydrodynamical Profiles (`arXiv:2509.07092`; Figure 4)

Data archived in `submission/PC-006999/data/magneticum/` (source: `github.com/nicosmo/void_profile_analysis`, WMAP7). **Crucial caveat:** Magneticum uses **VIDE/ZOBOV watershed voids**, not spherical-underdensity voids. *(Bug fix disclosed: an earlier v1 run of `analyze_magneticum.py` defined `edges = np.linspace(0, 3.0, 51)` against the Box0 CSV grid $u=0.05\dots 4.95$ spanning $[0, 5.0]$, compressing `T7` radially by $0.6\times$ and creating an artificial `u=0.1` cliff in `fig4`; fixing `edges = [0.0, 0.1, ..., 5.0]` with `q_max_fac=10.0, r_max_f_fac=6.0` removed the cliff and reduced `T7` RMSE by $\sim 2.5\times$.)*

- **Test A (`Fig13_ultra_hr.csv`, Box4 $L=48\,h^{-1}\mathrm{Mpc}$, fixed $z=0.07$ voids evolved from $z=2.79\to 0.07$, $u\in[0.2, 2.5]$):** $N_s$-shell vs linear-growth RMSE is $0.7526$ vs $0.8760$ ($Q=[0.0,0.25], N=60$), $0.3772$ vs $0.3735$ ($[0.25,0.5], N=61$), $0.3747$ vs $0.3862$ ($[0.5,0.75], N=59$), and $0.1789$ vs $0.1322$ ($[0.75,1.0], N=60$). Because Box4 contains only $\sim 60$ voids per quartile with noisy $0.05 R_v$ bins, inverting the noisy $z=2.79$ profile amplifies inner-core fluctuations, so this test is inconclusive beyond confirming consistent evolution amplitude.
- **Test B (`Fig5_midres_cdm_voids.csv`, Box0 $L=2688\,h^{-1}\mathrm{Mpc}$, $r/R_{\rm eff}\in[0,5]$):** Matching a single core threshold $\Delta_m(<r_c)$ at $r_c = 0.6 R_{\rm eff}$ (zero radial shape parameters; $R_g = 1.0\,h^{-1}\mathrm{Mpc}$):

| Case | $N_v$ | $r_c$ | $\delta_v^c$ | RMSE `T7` | RMSE `T7+δ₂` | RMSE `T8` | RMSE `T8+δ₂` | `T8 ESS` | Wall peak Mag vs `T7+δ₂` vs `T8` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| $z=0.00, [15,20]$ | 169172 | 10.5 | $-0.5847$ | 0.0768 | 0.0959 | 0.0834 | **0.0699** | 348.7 | $+0.2905@1.05$ vs $+0.2656@0.85$ vs $+0.0202@1.15$ |
| $z=0.00, [20,25]$ | 121331 | 13.5 | $-0.5863$ | 0.0545 | 0.0647 | 0.0622 | **0.0537** | 449.9 | $+0.1651@1.05$ vs $+0.1173@0.85$ vs $+0.0043@2.65$ |
| $z=0.00, [25,30]$ | 59033 | 16.5 | $-0.5915$ | **0.0453** | 0.0523 | 0.0506 | 0.0488 | 485.3 | $+0.0915@1.05$ vs $+0.0225@0.85$ vs $+0.0063@2.95$ |
| $z=0.00, [30,35]$ | 19355 | 19.5 | $-0.6055$ | **0.0367** | 0.0440 | 0.0422 | 0.0444 | 543.1 | $+0.0491@1.15$ vs $+0.0022@4.85$ vs $+0.0024@4.15$ |
| $z=0.90, [20,25]$ | 138987 | 13.5 | $-0.4955$ | 0.0500 | **0.0434** | 0.0569 | 0.0487 | 510.8 | $+0.1042@1.05$ vs $+0.0021@4.05$ vs $+0.0010@4.35$ |
| $z=1.98, [20,25]$ | 140535 | 13.5 | $-0.4265$ | 0.0564 | **0.0519** | 0.0604 | 0.0562 | 535.5 | $+0.0722@1.05$ vs $-0.0003@3.95$ vs $-0.0009@4.95$ |

*(With `T8 frac_near_rhi = 0.0655–0.0972`.)* On the corrected $[0, 5]$ radial grid, the `T7+δ₂` compensation wall sits **`-0.20 R_eff` inward** of the Magneticum watershed wall (`0.85` vs `1.05`) in `[15,20], [20,25], [25,30]` (reflecting the geometric mismatch between spherical core-matched radius $r_c = 0.6 R_{\rm eff}$ and Voronoi ridge radius $R_{\rm eff}$). `T7+δ₂` approaches the Magneticum peak height only at `[15,20]` (`+0.2656` vs `+0.2905`) and largely misses the wall in `[25,30]`, `[30,35]`, `z=0.90`, and `z=1.98`. Fixed `T8` (without `δ₂`) misses the watershed ridge peak in all 6 bins (`<= +0.0202`), whereas adding `δ₂` improves `T8` in 5 of 6 bins (`T8+δ₂` peaks at `+0.1815@0.95` for `[15,20]`, `+0.0496@0.95` for `[20,25]`).

---

## 8. Weakest Step, Limitations & What Remains Open

- **Weakest step:** Coupling Bond–Myers *isolated homogeneous* ellipsoidal deformation independently per shell (neglecting cross-shell torque, filamentary/sheet infall from neighboring halos, and non-overlapping void-in-cloud exclusion) and adding the linear-theory void-motion term $\delta_2(r)$ multiplicatively rather than deriving the full nonlinear Eulerian displacement convolution. This is directly visible in the remaining $\sim 0.050\text{--}0.064$ wall-height gap for shallow or small Eulerian BD16 voids ($\delta_v=-0.4, -0.5$, $R_v \lesssim 17\,h^{-1}\mathrm{Mpc}$) and the central 1D Jensen bump at $u=0.1$.
- **Still open:**
  1. First-principles treatment of **watershed/topological void finders** (VIDE/ZOBOV, AVISM) without a finder-dependent core-radius mapping (`r_c = 0.6 R_eff`), closing the `-0.20 R_eff` wall-location offset and missing wall ridges on large/high-$z$ Magneticum bins.
  2. Coupling E-CGMSE to a non-calibrated **conditional halo mass function / HOD** (cf. PC-007001), including Jensen fluctuation corrections (our simple $\alpha=1.5$ Poisson demo shows a $+0.051$ threshold shift), plus **RSD, Alcock–Paczyński, and weak-lensing** comparison against Stage-IV surveys (DESI, Euclid, Roman, UNIONS×BOSS).
  3. Validation against large-volume, high-resolution **full TreePM/hydrodynamical $N$-body SU void catalogues** (our PM validation has $\Delta x = 3.91\,h^{-1}\mathrm{Mpc}$ in production and $2.60\,h^{-1}\mathrm{Mpc}$ at $192^3$, with no baryonic physics).
  4. First-principles derivation of the residual $\sim 0.078$ wall-height deficit in `T8` at $\delta_v=-0.5$ (non-overlapping exclusion / local tidal web) and of the Eulerian-vs-Lagrangian velocity outflow offset beyond `arXiv:1811.03132` Eq. (25) (where $b_v > 0$ has the opposite sign to `vr_pm - vr_cgmse`).

---

## 9. Exact Reproduction Command & Search Log

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 TMPDIR=$PWD/.tmp/PC-006999
python3 -u submission/PC-006999/run_benchmarks.py       # ~55-60 min on 1 core, <1 GB RAM (incl. 4x128^3 + 192^3/750^3 PM, RK4 T7/T8 conv & production)
python3 -u submission/PC-006999/analyze_magneticum.py   # ~5 min on 1 core (uses local data/magneticum/)
python3 -u submission/PC-006999/make_figures.py         # ~5 s
```

*(Quick physics unit tests alone: `python3 -u submission/PC-006999/test_physics.py`, ~12 s.)*

**Files in `submission/PC-006999/`:** `cosmology.py`, `spherical_model.py`, `cgmse_theory.py`, `ellipsoidal_cgmse.py`, `pm3d_sim.py`, `run_benchmarks.py`, `analyze_magneticum.py`, `make_figures.py`, `test_physics.py`, `pilot_compare.py`, `requirements.txt`, `data/{validation.json, convergence_theory.json, convergence_pm.json, production_benchmarks.json, magneticum_comparison.json, magneticum/{Fig5_midres_cdm_voids.csv, Fig13_ultra_hr.csv}}`, `figures/fig1_ablation_ladder.png .. fig4_magneticum.png`.

**Searches logged (2026-12-25):**
1. `"cosmic void" "density profile" "first principles" OR "excursion set" OR "constrained" 2025 2026 arxiv`
2. `site:arxiv.org "void" "matter density profile" "spherical" OR "Zel'dovich" OR "Lagrangian" 2024 2025 2026`
3. `"2612.18086" OR "2602.17644" OR "2601.14362" arxiv void profile`
4. `"Massara" "Sheth" "void" "density profile" "2024" OR "2025" OR "2026" arxiv`
5. `site:arxiv.org "excursion set" "void" "density profile" "spherical" 2023 2024 2025 2026`
6. `site:arxiv.org "void" "matter density profile" "shell crossing" OR "constrained" "peak" 2024 2025 2026`
7. `"void" "density profile" "1811.03132" OR "Massara" "excursion set peaks" OR "constrained" "trough"`
8. `"void density profile" "first-principles" OR "perturbation theory" OR "Zel'dovich" OR "Eulerian" "2022" OR "2023" OR "2024" OR "2025" OR "2026"`
9. `"Stopyra" "void" "Zel'dovich" "density profile" 2021 arxiv`
10. `"spherical" "void finder" "matter density profile" "excursion set" "Massara" OR "Verza" OR "Jennings" OR "Chan" 2020..2026 arxiv`
11. `"void density profile" "shell crossing" "multi-shell" OR "conditional variance" OR "constrained realization" arxiv`
12. `"void" "density profile" "constrained" "Gaussian" "spherical" "evolution" OR "multi-shell" "shell crossing"`
13. `"Banerjee & Dalal" OR "Pylians" "spherical void" "density profile" "theory" OR "excursion set"`
14. `"void" "density profile" "excursion set peak" OR "BBKS" "spherical" "evolution" "non-commutation" OR "variance" "multi-shell"`
15. `"spherical underdensity" "void density profile" "first principles" "no free parameters" OR "parameter-free" arxiv`
16. Direct arXiv API/abs/HTML queries for `2601.14362`, `2602.17644`, `2612.18086`, `2610.18348`, `2507.13450`, `2509.07092`, `2507.14120`, `2504.15902`, `2504.14616`, `2605.03779`, `2502.05262`, `2608.13347`, `1811.03132`, `2401.14451`, `2007.14395`; GitHub API queries for `nicosmo/void_profile_analysis` and `oscarmonllor99/AVISM_BGS_LRG_voids`.
17. *(Two failed/empty searches logged for completeness: `site:arxiv.org "void density profile" "theory" OR "model" "BBKS" OR "Zel'dovich" OR "Massara" OR "Hamaus" 2024 2025 2026` returned no summary; arXiv API XML `all:void+AND+all:"density+profile"` returned empty body.)*
