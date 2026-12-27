# PC-006998: Unified Parameter-Free Analytical Model for Redshift-Space Cosmic Void Auto- and Cross-Correlations

## Executive Summary & Verdict (`partial`)

We construct and validate a unified, **zero-free-nuisance-parameter** analytical model predicting **both** the redshift-space void auto-correlation $\xi_{vv}^s(s,\mu)$ and the void–galaxy cross-correlation $\xi_{vg}^s(s,\mu)$ directly from flat-$\Lambda$CDM cosmology, redshift $z$, linear tracer bias $b_g$, and the fixed deterministic Gaussian-smoothed spherical-minima void finder parameters $(R_G, \delta_{\rm th}, R_{\rm ex})$. No empirical $(M, Q)$ nuisance factors, no mock-fitted HSW templates, and no neural-network emulators are used.

Two distinct observational/finder regimes are treated within the same spectral inputs:
- **Case A** (voids identified in real space and shifted by peculiar velocities $\mathbf{v}_G$): a sharp isotropic real-space hard-sphere cut $\Theta(r - R_{\rm ex})$ (without a Percus–Yevick $g_{\rm PY}$ factor) applied on top of exact 20×20 Kac–Rice 2-point Gaussian local-minima correlations with Eulerian advection ($b_v^E(k) = 1 + b_v^L(k)$), mapped into redshift space via the Gaussian streaming model using the Desjacques (2008) peak velocity bias filter $W_{\rm vel}(k) = (1 - (\sigma_0^2/\sigma_1^2)k^2) W_G(kR_G)$.
- **Case B** (voids identified directly in the redshift-space tracer field $\delta_g^s$): combines exact anisotropic 20×20 Kac–Rice correlations of $(b_g + f\mu_k^2) W_G(kR_G) \delta_L(\mathbf{k})$ (reproducing Chuang et al. 2017's $\beta_v = f/b_g$ opposite-sign quadrupole) with a sharp isotropic $s$-space hard cut $\Theta(s - R_{\rm ex})$, plus an anisotropic Gaussian conditional expectation for $\xi_{vg}^{s,{\rm B}}$.

Across a **24-box PM12 ensemble** ($N=128^3$, $L=640\,h^{-1}\,\mathrm{Mpc}$, total volume $6.29\,h^{-3}\,\mathrm{Gpc}^3$, $z=0.5$, $R_G=8$, $\delta_{\rm th}=-0.40$, $R_{\rm ex}=18\,h^{-1}\,\mathrm{Mpc}$), **12 biased-tracer boxes** ($b_g = 1.965 \pm 0.031$), and **36 out-of-sample boxes** across two alternative cosmologies and a second void-finder setting (zero refitting), the model:
- Cuts `vvA0` $\chi^2/\mathrm{dof}$ from **124.12** (naive Kaiser) and **104.25** (linear $b_v(k)^2 P_L + R_{\rm ex} g_{\rm PY}$; **90.20** with $\Theta$ only) to **5.72** (total $\chi^2_{\rm 1box} = 3.10$, i.e. `0.24/dof` per single $0.26\,h^{-3}\,\mathrm{Gpc}^3$ box). Multiplying the Kac–Rice Case A model by the equilibrium Percus–Yevick factor $g_{\rm PY}(r/R_{\rm ex}; \eta_{\rm ex})$ shifts the theory monopole at $s = 22.5\,h^{-1}\,\mathrm{Mpc}$ from `-0.2648` to `-0.2457` (further from PM `-0.3035 ± 0.0108`) and worsens fiducial `vvA0` $\chi^2/\mathrm{dof}$ from `5.72` to `7.37` (`95.81/13`).
- Matches the Case A quadrupole `vvA2` at $\chi^2/\mathrm{dof} = \mathbf{0.55}$ (vs. Kaiser `3.25`; `0.54` with $g_{\rm PY}$), `0.40` for biased tracers ($b_g = 1.965$), and `0.34` at $(R_G, R_{\rm ex})=(10, 22)$.
- Reproduces the **opposite-sign** Case B quadrupole `vvB2` at $\chi^2/\mathrm{dof} = \mathbf{3.39}$ (total $\chi^2_{\rm 1box} = 1.84$, i.e. `0.14/dof`/box, vs. Chuang+17 linear `10.65` and vs. Eulerian-advected Case B `11.08`), **`1.55`** for biased tracers ($\beta_B = f/b_g = 0.381$ vs. $\beta_A = -4.952$), and **`0.53 / 1.69 / 0.20`** out of sample with zero refitting.
- Predicts the Desjacques (2008) void-center 1D velocity dispersion $\sigma_v = \mathbf{2.379}\,h^{-1}\,\mathrm{Mpc}$ vs. PM `2.228` (`6.8%`), compared to naive Gaussian-smoothed $W_G$ `2.734` (`22.7%` off), and predicts Case B excluded void counts to `0.4%` (`2090.7` vs. `2099.0`; Case A `1527.6` vs. `1803.2`).
- **Does not achieve unbiased cosmological parameter recovery:** At the true fiducial cosmology, varying **only** the velocity-field amplitude $f$ (at fixed $P_L(k)$ and real-space density profile) and the AP distortion $\epsilon_{\rm AP}$ across five separation bins of $\xi_{vg,0+2}^{s,{\rm A}}$ ($s = 22.5, 32.5, 42.5, 52.5, 62.5\,h^{-1}\,\mathrm{Mpc}$; 10 points, $\mathrm{dof}=8$) yields formal best-fit values $f = 0.7631 \pm 0.0173$ (true `0.7492`) and $\epsilon_{\rm AP} = -0.00040 \pm 0.00133$ (true `0`), **but this model is rejected by the 24-box data** ($\chi^2_{\rm min}/\mathrm{dof} = 72.97/8$, $p = 1.3\times 10^{-12}$; $\chi^2 = 73.56$ at truth). Its formal $\Delta\chi^2$ error bars therefore do not support unbiased parameter recovery: raising $s_{\rm min}$ to $32.5$ or $42.5\,h^{-1}\,\mathrm{Mpc}$ reaches the grid bounds, the quadrupole-only fit is off by $-4.62\sigma_{24}$ in $f$ and $+3.51\sigma_{24}$ in $\epsilon_{\rm AP}$ ($\chi^2_{\rm min}/\mathrm{dof} = 16.39/3$), the joint `vvA + vgA` fit is also rejected ($\chi^2_{\rm min}/\mathrm{dof} = 55.87/12$, $p = 1.3\times 10^{-7}$), and mismatched $\Omega_m^{\rm fid}=0.35$ shifts $\epsilon_{\rm AP}$ by $-5.32\sigma_{24}$ ($\chi^2_{\rm min}/\mathrm{dof} = 70.04/8$).

**Why `verdict = "partial"` (not `"result"`):** Residual quasi-linear wall/exclusion errors at Stage-IV precision ($\mathrm{SE}[\xi_{vg,0}] \approx 0.001$ over $6.29\,h^{-3}\,\mathrm{Gpc}^3$) keep `vgA0` at $\chi^2/\mathrm{dof} = 31.18$ (`142.8` at $\sigma_8 = 0.90$, though `2.77` at $\sigma_8 = 0.70$ and `0.95` at $R_G=10, R_{\rm ex}=22$), cause the 5-bin `vgA` parameter fits to be strongly rejected ($\chi^2_{\rm min}/\mathrm{dof} = 72.97/8$ at true cosmology, `80.95/6` and `49.88/6` hitting grid bounds at $s_{\rm min}=32.5$ and $42.5$, `16.39/3` with $-4.62\sigma_{24}$ $f$-offset on `vgA_quad_only`, and $-5.32\sigma_{24}$ AP offset on mismatched $\Omega_m^{\rm fid}=0.35$), leave `vvA_0+2` hitting the upper $f=1.15$ bound, and expose a non-conserved-tracer gap in Case B (`eulerian_adv=False` matches `vvB2` [`3.39` vs. `11.08`] while leaving `vvB0` at `64.28` [`24.78` with $+\delta_m$ advection]) and in `vgB` core/wall profiles (`850.09 / 241.55`). Moreover, the testbed uses collisionless PM12 dark matter and exponential-weighted biased tracers with a single family of Gaussian-smoothed spherical-minima finders—not watershed/VIDE/Revolver/ZOBOV finders, HOD galaxy catalogs, satellite Fingers-of-God, or survey masks.

---

## 1. Formulation & Physical Components

All code lives in this folder:
- [cosmology_and_theory.py](file://cosmology_and_theory.py): `FlatLCDM` (exact growth ODE + Eisenstein & Hu 1998 full-wiggle $P_L(k)$ + exact `ap_alphas`), exact EdS parametric spherical expansion (`delta_l_to_e`, `delta_e_to_l`), Wertheim/Thiele Percus–Yevick $g_{\rm PY}(r/R_{\rm ex};\eta)$ (used in the legacy linear-bias baseline `UnifiedVoidModel.xi_vv_s_caseA` / `old_bv2_A0`, in Exp 0 Limit 4 pair conservation, and in the optional `use_py=True` ablation—**not** in the default unified Kac–Rice models), threshold-averaged BBKS (1986) local-minima density and peak biases $(b_{10}, b_{01})$, Eulerian advection $b_v^E(k) = 1 + b_v^L(k)$ (`b_v_L(k) = -(b_{10} + b_{01} k^2) W_G`), Desjacques (2008) peak velocity filter $W_{\rm vel}(k)$, pairwise streaming moments $(v_{12}^{vv}, \Psi_\perp, \Psi_\parallel)$, Case A panel-split Gaussian streaming integrals, Case B Chuang+17 linear baseline, and Kaiser baselines.
- [kac_rice.py](file://kac_rice.py): Exact $20\times 20$ Kac–Rice 2-point correlation of Gaussian local minima $[\delta, \mathbf{g}, \mathbf{H}]$ at both points using azimuthal Bessel integrals $J_0$–$J_4$ and Gauss–Legendre $\mu_k$ quadrature (zero finite-difference noise), exact 3×3 Sylvester positive-definiteness criterion, deterministic scrambled Sobol QMC with **exact unit-variance symmetric trace-shift importance sampling** in the 12D conditional Hessian subspace (`b_each = 0.9`, Radon–Nikodym weight $\exp(-\mathbf{b}\cdot\mathbf{z} - \frac{1}{2}\|\mathbf{b}\|^2)$, zero approximation), multiplicative Eulerian advection $(1 + \xi_L^{\rm pk})\max(1 + \Delta\xi_{\rm adv}, 0) - 1$ for Case A, sharp real-space hard-sphere exclusion $\Theta(r - R_{\rm ex})$ in `xi_vv_s_caseA_kr` (`use_py=False` by default, with optional `use_py=True` evaluating step-free $g_{\rm PY}$ on $r \ge R_{\rm ex}$ for ablation), optional advection ablation for Case B, and anisotropic 1-point conditional expectation $\langle \delta_g^s(\mathbf{s}) \mid \min \text{ in } \delta_{G,g}^s \rangle$ mapped via monopole spherical stretch for $\xi_{vg}^{s,{\rm B}}$.
- [sim_and_measure.py](file://sim_and_measure.py): Numba CIC deposit/interpolation, 2LPT ICs (verified skewness $S_3 = 3.410$ vs. PM12 $3.275$, $r=0.9965$), DKD leapfrog PM solver in $\sqrt{a}$-spaced steps with $W_{\rm CIC}^2$ Poisson deconvolution (capped at `0.05`), $W_{\rm CIC}$-deconvolved Gaussian smoothing (capped at `0.1`), 26-neighbor periodic local-minima finder with 1D-per-axis parabolic sub-cell refinement and Numba linked-cell deepest-first greedy $R_{\rm ex}$ exclusion, exact periodic cubic/rectangular pair counters (for AP rescaling), and exponential-weighted biased tracer subsampling (`sample_biased_tracers`).
- [run_experiments.py](file://run_experiments.py) & [plot_results.py](file://plot_results.py): End-to-end 2-worker suite writing [results_summary.json](file://results_summary.json) (0 NaN/Inf, `929.5 s` runtime on 2 CPU cores) and three figures.

### Subtle Physical Details Discovered During Validation
1. **Why naive $b_v(k)^2 P_L(k)$ fails at $s = 15\text{--}35\,h^{-1}\,\mathrm{Mpc}$:** The curvature bias term $b_{01}^2 k^4$ causes unphysical positive correlation bumps (`+0.15` at $s=22.5\,h^{-1}\,\mathrm{Mpc}$ even after $R_{\rm ex}$ clipping; $\chi^2/\mathrm{dof} = 104.25$ with $g_{\rm PY}$ and `90.20` with $\Theta$ only). Exact 20×20 Kac–Rice resolves the soft Gaussian peak exclusion intrinsically.
2. **Why Case A Kac–Rice uses only the sharp cut $\Theta(r - R_{\rm ex})$ (no $g_{\rm PY}$):** The equilibrium Wertheim/Thiele Percus–Yevick factor $g_{\rm PY}(r/R_{\rm ex}; \eta) > 1$ near contact ($g_{\rm PY}(1^+) = (1+\eta/2)/(1-\eta)^2 = 1.0458$ at fiducial $\eta_{\rm ex} = 0.0178$, and `1.0760` at biased $\eta_{\rm ex} = 0.0290$; verified to `2.98e-7` on $1 \le r/R_{\rm ex} \le 2$ in [verify_revision.py](file://verify_revision.py)) arises from thermodynamic crowding of equilibrium hard spheres. By contrast, deepest-first greedy thinning of softly repelled Gaussian local minima is a non-equilibrium process: even exact Matérn Type-II thinning of an uncorrelated Poisson field yields only $g_{\rm MII}(1^+) = 1.0156$ at fiducial $n_{\rm raw} V_{\rm ex} = 0.1536$, and accounting for intrinsic Kac–Rice depletion inside $R_{\rm ex}$ ($\langle 1 + \xi_{\rm pk} \rangle_{r < R_{\rm ex}} = 0.1154$) reduces the contact enhancement to $g_{\rm MII}^{\rm KR}(1^+) = 1.0018$ ([verify_revision.py](file://verify_revision.py)). Enabling `use_py=True` in `xi_vv_s_caseA_kr` raises `vvA0` near contact in every ensemble (`s=22.5`: `-0.2648 -> -0.2457` vs. PM `-0.3035 ± 0.0108` fiducial; `-0.3205 -> -0.2925` vs. PM `-0.3370 ± 0.0092` biased), worsening fiducial 24-box `vvA0` $\chi^2/\mathrm{dof}$ from `5.72` to `7.37` (`74.40 -> 95.81`) and biased `vvA0` from `41.92` to `46.16`.
3. **Eulerian advection $+1$ (`b_v^E(k) = 1 + b_v^L(k)`):** Mo & White (1996) / Desjacques (2008) advection is required for real-space-conserved Case A voids (and filtering `xi_L_sm` by a single $W_G$ matches the exact cross-correlation of unsmoothed matter with a smoothed void center, preventing core divergence). In contrast, for **Case B** redshift-space-found voids, Chuang et al. (2017, [arXiv:1605.05352](https://arxiv.org/abs/1605.05352)) proved void number density is not conserved under redshift-space mapping ($b_T^\eta \neq 1$). Empirically, enabling full $+\delta_m$ advection improves `vvB0` (`64.28 -> 24.78`) while *worsening* `vvB2` (`3.39 -> 11.08`), directly revealing that isotropic advection persists in the Case B monopole while quadrupole advection is suppressed.
4. **Trace-shift importance sampling for 2-point Kac–Rice:** Because $\det(H_1)\det(H_2)$ is a degree-6 polynomial in Gaussians, plain Sobol QMC at $m_{\rm mc}=16384$ suffers $\mathrm{std} = 0.04\text{--}0.08$ scramble noise (`top-10` of $131{,}072$ draws carry `5.0%` of the integral). Unit-variance symmetric shifting along $\mathrm{tr}(H_1)$ and $\mathrm{tr}(H_2)$ (`b_each = 0.9`, $m_{\rm mc}=65536$) leaves the expectation exact while cutting seed-to-seed variance by `4–32×` (e.g., biased tracers at $s=27.5,\mu=0.7$: `0.0353 -> 0.0011`; $R_G=10$: `0.0137 -> 0.0005`).
5. **Approximation disclosed in `xi_vg_s_caseB_eul`:** In [kac_rice.py](file://kac_rice.py#L445-L454), the enclosed monopole used for the radial stretch divides out $K_0/b_g$, whereas the point-amplitude mapping applies `delta_l_to_e(dl_0)` directly to the redshift-space linear contrast `dl_0`, followed by `sigma_m_1d` LOS smoothing. This yields agreement to `0.001` at $s \ge 32.5\,h^{-1}\,\mathrm{Mpc}$ but leaves core/wall mismatches at $s \le 28\,h^{-1}\,\mathrm{Mpc}$.

---

## 2. Analytic Limits & Numerical Convergence (Exp 0)

| Analytic Limit Check | Result | Target |
|---|---|---|
| $f \to 0$ limit (`xi_vv_s_caseA`, `xi_vg_s_caseA`) | max abs diff **`0.0`**, **`0.0`** | exact `0` |
| Pure hard-sphere + constant $\sigma_{vv}$ vs. exact `erf` | max abs diff **`5.77e-15`** | machine precision |
| $R_{\rm ex} \to 0$, $s = 100\,h^{-1}\,\mathrm{Mpc}$ vs. linear Kaiser | $\xi_0$: `0.002720` vs. `0.002698` (**`0.82%`**); $\xi_2$: `0.004026` vs. `0.004137` | $<1\%$ |
| Case A 1D pair-count conservation along $s_\parallel$ (split at $\pm y_0$) | rel diff **`2.98e-3`** (`UnifiedVoidModel.xi_vv_s_caseA`), **`6.16e-3`** (`xi_vv_s_caseA_kr`) | finite $y_{\rm half}=90$ |
| 2-pt Kac–Rice $r\to\infty$ vs. analytic BBKS $n_{\rm raw}^2$ | `3.9493e-11` vs. `3.9515e-11` (**`0.99945`**) | `1.000` |
| Pure 3D Gaussian field (4× $128^3$ boxes, no gravity) vs. KR | `17.5: -0.336±0.020 / -0.256`; `22.5: -0.087±0.033 / -0.007`; `27.5: +0.065±0.046 / +0.090`; `32.5: +0.049±0.041 / +0.095`; `42.5: +0.045±0.033 / +0.051`; `52.5: +0.026±0.016 / +0.026`; `62.5: +0.027±0.012 / +0.011` | soft exclusion reproduced |

### Convergence Tables (last row one step beyond production)

**Theory (Kac–Rice IS `b_each=0.9` & streaming quadrature):**
- $m_{\rm mc}$ (`8192 / 16384 / 32768 /` **65536** `/ 131072`):
  - `xi_pk_iso(22.5)`: `-0.17796 / -0.18911 / -0.19690 / -0.19640 / -0.19688` (drift `0.00048`)
  - `xi_pk_iso(32.5)`: `+0.04428 / +0.03207 / +0.02554 / +0.02904 / +0.02906` (drift `0.00002`)
  - `xi_pk_s(27.5, 0.7)` (Lagr.): `-0.07907 / -0.07962 / -0.07818 / -0.08380 / -0.08550` (drift `0.00170`)
- `n_quad` (`80 /` **140** `/ 220 / 320`) at $(s_\perp, s_\parallel)=(15,15)$: `-0.3721445 / -0.3721435 / -0.3721076 / -0.3721217` (drift `<4e-5`).
- `n_k` (`160 /` **280** `/ 480`) at `xi_pk_s(27.5, 0.7)`: `-0.081091 / -0.083797 / -0.074895` (`max|C12(n_k) - C12(160)| = 2.62e-13` at `280` and `4.07e-13` at `480`, showing the 20×20 covariance matrix is converged to $\sim 10^{-13}$ already at `n_k=160` and the `+0.0089` variation comes from `eigh` eigenvector-sign QMC sampling noise rather than $k$-quadrature error). *(Note: Exp 1, 2, and 4 production evaluations use `n_k = 260, n_mu_k = 20`, vs. `280, 24` in Exp 0.)*

**Simulation & Covariance:**
- Mesh $N$ at $L=640$ (`64 /` **128** `/ 192 / 256`, $\Delta x = 10 / 5 / 3.33 / 2.5$): `n_A = 1323 / 1828 / 1885 / 1925`, `sig0_r = 0.3520 / 0.3639 / 0.3594 / 0.3671`, `vgA0_17.5 = -0.3753 / -0.4061 / -0.3982 / -0.4070`, `vvB2_27.5 = -0.2440 / -0.3285 / -0.3520 / -0.3016`. *(Single-box `N` runs use independent random realizations per $N$, so single-box `sig_v = 2.176 / 2.301 / 1.975 / 2.489` and `vvA0_22.5 = -0.371 / -0.106 / -0.302 / -0.189` reflect cosmic variance.)*
- Box size $L$ at $\Delta x = 5$ (`400 /` **640** `/ 960`): `n_A/V = (7.1 / 6.8 / 7.0)×10^-6`, `sig_v = 2.329 / 2.252 / 2.220`, `vgA0_17.5 = -0.3861 / -0.4036 / -0.4070`.
- Time integration (`2LPT / PM6 /` **PM12** `/ PM24`, same seed): `n_A = 1713 / 1844 / 1828 / 1828`, `n_B = 1960 / 2127 / 2124 / 2125`, `sig_v = 2.260 / 2.316 / 2.301 / 2.298`, `vgA0_17.5 = -0.3990 / -0.4035 / -0.4030 / -0.4042`.
- Mock covariance $M_{\rm box}$ (`16 / 20 /` **24**, $p=10$ so Hartlap $>0$): `mean_1box_std(vvA0) = 0.03889 / 0.03811 / 0.03804`, total per-box `chi2_vvA0_1box = 3.39 / 4.42 / 3.84` (`0.34 / 0.44 / 0.38` per dof), total per-box `chi2_vvB2_1box = 1.34 / 2.30 / 1.20` (`0.13 / 0.23 / 0.12` per dof).

---

## 3. Main Results: Fiducial 24-Box Ensemble (Exp 1, $6.29\,h^{-3}\,\mathrm{Gpc}^3$)

**Catalog & velocity summary:** `N_A = 1803.2` (theory `1527.6`), `N_B = 2099.0` (theory `2090.7`), `sig0_r = 0.3607` (lin `0.3560`), `sig0_s = 0.4455` (lin `0.4520`), `sig_v = 2.228` (Desjacques+08 `2.379`, naive $W_G$ `2.734`), $b_v^E = -1.849$ ($\beta_A = -0.405$), $b_v^s = -1.564$ ($\beta_B = +0.749$).

| Statistic / Model (`vv`: $s\in[20,85]$, `dof=13`; `vg`: $s\in[15,75]$, `dof=12`) | $\chi^2_{\rm 24box}$ | $\chi^2/\mathrm{dof}$ (24-box) | $\chi^2$ (1 box, total; `/dof` in parens) |
|---|---|---|---|
| **Unified `vvA0` (Kac–Rice + sharp $\Theta(r-R_{\rm ex})$ + SM + $+1$ adv.)** | **74.40** | **5.72** | **3.10** (`0.24`) |
| Ablation `vvA0_py` (Kac–Rice + $\Theta(r-R_{\rm ex}) g_{\rm PY}$ + SM + $+1$ adv.) | 95.81 | 7.37 | 3.99 (`0.31`) |
| Baseline `vvA_old0` (linear $b_v(k)^2 P_L + \Theta g_{\rm PY}$) | 1355.24 | 104.25 | 56.47 (`4.34`) |
| Baseline `vvA_old0_nopy` (linear $b_v(k)^2 P_L + \Theta$ only) | 1172.64 | 90.20 | 48.86 (`3.76`) |
| Baseline `vvA_kaiser0` (linear Kaiser, no exclusion) | 1613.52 | 124.12 | 67.23 (`5.17`) |
| **Unified `vvA2` (sharp $\Theta(r-R_{\rm ex})$, exclusion-induced quadrupole)** | **7.13** | **0.55** | **0.30** (`0.02`) |
| Ablation `vvA2_py` (with $g_{\rm PY}$) | 6.97 | 0.54 | 0.29 (`0.02`) |
| Baseline `vvA_kaiser2` | 42.28 | 3.25 | 1.76 (`0.14`) |
| **Unified `vvB0` (aniso KR + $\Theta(s-R_{\rm ex})$, `eulerian_adv=False`)** | **835.63** | **64.28** | **34.82** (`2.68`) |
| Ablation `vvB0_adv` (aniso KR + $\Theta(s-R_{\rm ex})$, `eulerian_adv=True`) | 322.17 | 24.78 | 13.42 (`1.03`) |
| Baseline `vvB_chuang0` (Chuang+17 linear) | 2820.76 | 216.98 | 117.53 (`9.04`) |
| **Unified `vvB2` (aniso KR + $\Theta(s-R_{\rm ex})$, `eulerian_adv=False`)** | **44.06** | **3.39** | **1.84** (`0.14`) |
| Ablation `vvB2_adv` (aniso KR + $\Theta(s-R_{\rm ex})$, `eulerian_adv=True`) | 144.08 | 11.08 | 6.00 (`0.46`) |
| Baseline `vvB_chuang2` (Chuang+17 linear) | 138.47 | 10.65 | 5.77 (`0.44`) |
| `vgA0` (sph. exp. + $W_G$-filtered $+1$ adv. + SM; $\mathrm{SE}\approx 0.001$) | 374.15 | 31.18 | 15.59 (`1.30`) |
| `vgA2` | 166.02 | 13.84 | 6.92 (`0.58`) |
| `vgB0` (monopole-stretched aniso cond. + SM) | 10201.05 | 850.09 | 425.04 (`35.42`) |
| `vgB2` | 2898.61 | 241.55 | 120.78 (`10.06`) |

**Exclusion-induced quadrupole (`vvA2` vs. `vvA2_nox`):** Turning off $R_{\rm ex}$ shifts `vvA2` at $s = 17.5\,h^{-1}\,\mathrm{Mpc}$ from `+0.0097` to `-0.0422` (`+0.0519` shift localized around $s \sim R_{\rm ex}=18$).

**Case A error separation (diagnostic isolating real-space clustering vs. velocity mapping):**
- For `vvA` (`dof=13`, $s\in[20,85]$): replacing only real-space $\xi_{vv}^r$ with the 24-box PM measurement while keeping the parameter-free Desjacques (2008) streaming velocity $(v_{12}^{vv}, \sigma_{vv})$ drops `vvA0` $\chi^2/\mathrm{dof}$ from `5.72` (`74.40/13`) to **`0.56`** (`7.32/13`; `vvA2`: `0.58`, `7.58/13`), whereas replacing only $v_{12}^{vv}$ leaves `vvA0` at `5.85` (`76.06/13`). Over 90% of the residual `vvA0` $\chi^2$ therefore originates in nonlinear real-space void clustering beyond linear-Gaussian Kac–Rice + Eulerian advection, not the velocity streaming mapping.
- For `vgA` (`dof=12`, $s\in[15,75]$): the baseline `v_vg_r` models only galaxy outflow around a stationary void center and omits the void-center peculiar-velocity pull term $-\langle \delta_g(\mathbf{r})\mathbf{v}_v(\mathbf{0})\cdot\hat{\mathbf{r}}\rangle = -f b_g \int \frac{k\,dk}{2\pi^2} j_1(kr) W_{\rm vel}(k) P_L(k)$ present when both void centers and galaxies are shifted into redshift space. Adding this parameter-free term brings theory $v_{vg}(r)$ into close agreement with PM at $r \ge 27.5\,h^{-1}\,\mathrm{Mpc}$ (e.g., `+0.701` vs. PM `+0.698` at $r=37.5$ vs. baseline `+0.998`) and cuts `vgA0 / vgA2` $\chi^2/\mathrm{dof}$ from `31.18 / 13.84` to `22.71 / 6.16` (`17.09 / 4.19` with $1/(1+\xi)$). Substituting PM $\xi_{vg}^r$ and PM $v_{vg}^r$ into the Gaussian streaming integral with theory $\sigma_{vg}$ reduces `vgA2` to `1.60` (`19.25/12`) and `vgA0` to `10.88` (`130.55/12`), showing both real-space profile errors and streaming-dispersion/non-Gaussianity errors contribute to the `vgA` rejection.

**Selected profiles (PM mean $\pm$ SE / zero-parameter theory):**
- `vvA0`: `17.5: -0.778±0.008/-0.797`, `22.5: -0.303±0.011/-0.265` (`-0.246` w/ $g_{\rm PY}$), `27.5: -0.145±0.011/-0.073` (`-0.062` w/ $g_{\rm PY}$), `32.5: -0.067±0.011/-0.004`, `42.5: -0.009±0.008/+0.018`, `52.5: +0.017±0.005/+0.009`
- `vvA2`: `22.5: -0.020±0.022/-0.082`, `27.5: -0.021±0.022/-0.033`, `32.5: +0.049±0.019/+0.020`, `42.5: +0.036±0.022/+0.043`, `52.5: +0.027±0.016/+0.029`, `62.5: +0.011±0.010/+0.018`
- `vvB2`: `17.5: -0.092±0.016/-0.116`, `22.5: -0.224±0.021/-0.296`, `27.5: -0.279±0.021/-0.313`, `32.5: -0.269±0.013/-0.260`, `42.5: -0.137±0.014/-0.133`, `52.5: -0.043±0.012/-0.068`
- `vgA0`: `12.5: -0.598±0.001/-0.607`, `17.5: -0.400±0.001/-0.425`, `22.5: -0.184±0.001/-0.189`, `27.5: -0.051±0.001/-0.057`, `32.5: -0.010±0.001/-0.023`, `42.5: -0.004±0.001/-0.011`
- `vgA2`: `22.5: +0.039±0.003/+0.030`, `27.5: +0.057±0.003/+0.072`, `32.5: +0.056±0.002/+0.062`, `42.5: +0.018±0.002/+0.029`, `52.5: +0.008±0.002/+0.015`
- `vgB0`: `12.5: -0.583±0.001/-0.497`, `22.5: -0.164±0.001/-0.094`, `27.5: -0.035±0.001/-0.014`, `32.5: +0.002±0.001/+0.001`, `42.5: 0.000±0.001/+0.001`
- `vgB2`: `17.5: +0.061±0.003/+0.177`, `22.5: +0.127±0.003/+0.163`, `27.5: +0.150±0.002/+0.122`, `32.5: +0.116±0.002/+0.080`, `42.5: +0.054±0.001/+0.035`
- Real-space & velocities: `vv_r0(22.5/27.5/32.5/42.5) = -0.246/-0.095/-0.036/+0.001` vs. `-0.196/-0.010/+0.033/+0.023`; `vg_r0(2.5/12.5/22.5/27.5) = -0.725/-0.527/-0.150/-0.042` vs. `-0.678/-0.549/-0.137/-0.042`; `v_vg(12.5/22.5/32.5/42.5) = +2.113/+1.888/+0.990/+0.519` vs. `+2.179/+2.184/+1.267/+0.811`; `v_vv(27.5/32.5/42.5/52.5) = +1.606/+1.669/+1.401/+1.030` vs. `+1.443/+1.562/+1.279/+0.956`.

![Unified Case A & Case B void auto- and cross-correlation multipoles](file://fig1_unified_vv_vg_multipoles.png)

---

## 4. Biased Tracers (Exp 2) & Out-of-Sample Generalization (Exp 4)

**Biased galaxy tracers (12 PM12 boxes, exponential weight `b_g_target=1.45`, nonlinearly boosted to measured `b_g`, `R_G=8, delta_th=-0.50, R_ex=18`):**
Measured $b_g = \mathbf{1.965 \pm 0.031}$ (directly fed into theory), `N_A = 3022.9` (theory `2490.5`), `N_B = 2878.2` (theory `2606.5`), $b_v^E = -0.151$ ($\beta_A = -4.952$), $b_v^s = -0.866$, **Chuang+17 $\beta_B = f/b_g = 0.381$**. Over `s` bins `5..12` ($s \in [25, 65]$, `dof=8`):
- `vvA2`: $\chi^2/\mathrm{dof} = \mathbf{0.40}$ (`0.38` w/ $g_{\rm PY}$; total $\chi^2_{\rm 1box} = 0.27$, `0.03/dof`) — stays positive (`42.5: +0.039±0.015/+0.026`).
- `vvB2`: $\chi^2/\mathrm{dof} = \mathbf{1.55}$ (total $\chi^2_{\rm 1box} = 1.03$, `0.13/dof`) — strongly negative (`22.5: -0.165/-0.114`, `27.5: -0.150/-0.120`, `32.5: -0.123/-0.091`, `42.5: -0.056/-0.036`).
- Remaining Exp 2 $\chi^2/\mathrm{dof}$: `vvA0 = 41.92` (`46.16` w/ $g_{\rm PY}$; at $s=22.5$, `-0.3205 -> -0.2925` vs. PM `-0.3370 ± 0.0092`), `vvB0 = 50.31`, `vgA0 = 64.24` (`80.14` w/ void-pull diagnostic), `vgA2 = 7.51` (`6.77` w/ void-pull diagnostic, which also predicts the observed `vgA2` sign flip at $s = 47.5\text{--}62.5\,h^{-1}\,\mathrm{Mpc}$: `-0.0069, -0.0083, -0.0084, -0.0079` vs. PM `-0.0052, -0.0076, -0.0094, -0.0072`, whereas the baseline stays positive), `vgB0 = 106.11`, `vgB2 = 5.36`.

*(Minor code housekeeping note: `_generate_2lpt_ic` in `sim_and_measure.py` lines 285–293 retains an overwritten initial FFT draw before the active real-space white-noise draw so the RNG sequence and mock realizations remain bit-for-bit reproducible.)*

**Out-of-sample cosmologies & second finder (12 PM12 boxes each, zero refitting, `dof=8`, $s \in [25, 65]$):**

| Case | $f_{\rm true}$ | `N_A` (PM/th) | `N_B` (PM/th) | $\sigma_v$ (PM/th) | `vvA0` (w/ $g_{\rm PY}$) | `vvA2` | `vvB0` | `vvB2` | `vgA0` | `vgA2` | `vgB0` | `vgB2` |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| `Om025_sig070` ($\delta_{\rm th}=-0.35$) | 0.7047 | 1851/1651 | 2098/2099 | 2.096/2.292 | 25.22 (24.77) | 3.63 | 29.93 | **0.53** | **2.77** | **0.78** | 5.28 | 22.53 |
| `Om035_sig090` ($\delta_{\rm th}=-0.45$) | 0.7862 | 1658/1274 | 2032/1974 | 2.263/2.417 | 17.67 (19.84) | 3.57 | 22.20 | **1.69** | 142.8 | **1.87** | 7.54 | 7.36 |
| `fid_RG10_Rex22` ($\delta_{\rm th}=-0.35$) | 0.7492 | 1004/848 | 1189/1151 | 2.116/2.229 | 7.06 (7.13) | **0.34** | 155.89 | **0.20** | **0.95** | **1.45** | 51.17 | 19.79 |

![Kac-Rice vs linear bias, biased tracers, and out-of-sample tests](file://fig2_kacrice_biased_outofsample.png)

---

## 5. Joint $(f, \epsilon_{\rm AP})$ Fit Diagnostics & Mismatched-Fiducial Tests (Exp 3)

We test parameter sensitivity using the Hartlap-corrected 24-box mock covariance (`M = 24`; fine grid $\Delta\epsilon = 0.002$ for `vgA`, $\Delta\epsilon = 0.01$ for `vvA`). In every fit below, **only the velocity-field amplitude $f$** (scaling $v_{vg}^r, v_{12}^{vv}, \sigma_v, \sigma_m \propto f$ and $\Psi_{\perp,\parallel} \propto f^2$ while holding $P_L(k)$ and the real-space density profiles fixed at the true cosmology) **and the AP distortion $\epsilon_{\rm AP}$** (with isotropic dilation fixed to the exact true ratio $\alpha_{\rm true} = (q_{\perp,\rm true}^2 q_{\parallel,\rm true})^{1/3}$: `1.0` at true cosmology, `0.9764` for $\Omega_m^{\rm fid}=0.25$, and `1.0227` for $\Omega_m^{\rm fid}=0.35$) are varied. To keep the 24-box Hartlap factor $(M - p - 2)/(M - 1)$ positive, the main `vgA_0_2` fits use **five separation bins** (every second $5\,h^{-1}\,\mathrm{Mpc}$ bin: $s = 22.5, 32.5, 42.5, 52.5, 62.5\,h^{-1}\,\mathrm{Mpc}$; 10 points across $\xi_0+\xi_2$, $\mathrm{dof} = 8$, Hartlap factor `12/23 = 0.522`).

**Important caveat — model rejected by the 24-box data:** Every `vgA` and `joint_vvA_vgA` fit in the table below is statistically rejected at $p \le 9.4\times 10^{-4}$ (and $p = 1.3\times 10^{-12}$ for `vgA_0_2_true_cosmo`, $\chi^2_{\rm min}/\mathrm{dof} = 72.97/8$, vs. $\chi^2 = 73.56$ at truth). Consequently, the tabulated best-fit points and formal $\Delta\chi^2$ widths $\sigma_{24}$ represent the **formal best fit of a rejected model** rather than calibrated statistical confidence intervals, and **do not support a claim of unbiased parameter recovery**.

| Fit | Separation bins ($h^{-1}\,\mathrm{Mpc}$) | $f_{\rm true}$ | $f_{\rm best} \pm \sigma_{24}$ | Formal $f$ offset ($\sigma_{24}$ / $\sigma_{\rm 1box}$) | $\epsilon_{\rm true}$ | $\epsilon_{\rm best} \pm \sigma_{24}$ | Formal $\epsilon$ offset ($\sigma_{24}$ / $\sigma_{\rm 1box}$) | $\chi^2_{\rm min}/\mathrm{dof}$ | $p$-value |
|---|---|---|---|---|---|---|---|---|---|
| `vgA_0_2_true_cosmo` *(rejected)* | 5: 22.5, 32.5, 42.5, 52.5, 62.5 | 0.7492 | 0.7631±0.0173 | +0.81 / +0.16 | 0.0000 | -0.00040±0.00133 | -0.30 / -0.06 | 72.97/8 | `1.3e-12` |
| `joint_vvA_vgA_true` *(rejected)* | 3 `vvA` (27.5–57.5) + 4 `vgA` (22.5–52.5) | 0.7492 | 0.7650±0.0176 | +0.90 / +0.18 | 0.0000 | -0.00075±0.00131 | -0.57 / -0.12 | 55.87/12 | `1.3e-07` |
| `vgA_0_2_smin32p5` *(rejected, at bound)* | 4: 32.5, 42.5, 52.5, 62.5 | 0.7492 | 0.6975±0.0356 | -1.45 / -0.30 | 0.0000 | +0.01600±0.00728 | +2.20 / +0.45 | 80.95/6 | `2.3e-15` |
| `vgA_0_2_smin42p5` *(rejected, at bound)* | 4: 42.5, 52.5, 62.5, 72.5 | 0.7492 | 0.5400±0.0166 | -12.62 / -2.58 | 0.0000 | -0.01600±0.00839 | -1.91 / -0.39 | 49.88/6 | `5.0e-09` |
| `vgA_quad_only_true` *(rejected)* | 5 ($\xi_2$ only): 22.5–62.5 | 0.7492 | 0.6056±0.0311 | -4.62 / -0.94 | 0.0000 | +0.00560±0.00159 | +3.51 / +0.72 | 16.39/3 | `9.4e-04` |
| `vvA_0_2_true_cosmo` *(at bound)* | 5: 27.5, 37.5, 47.5, 57.5, 67.5 | 0.7492 | 1.1500±0.0418 | +9.60 / +1.96 | 0.0000 | -0.01350±0.01219 | -1.11 / -0.23 | 16.43/8 | `3.7e-02` |
| `vgA_mismatched_OmFid025` *(rejected)* | 5: 22.5, 32.5, 42.5, 52.5, 62.5 | 0.7492 | 0.7106±0.0169 | -2.28 / -0.47 | -0.0060 | -0.00260±0.00173 | +1.98 / +0.40 | 84.91/8 | `5.0e-15` |
| `vgA_mismatched_OmFid035` *(rejected)* | 5: 22.5, 32.5, 42.5, 52.5, 62.5 | 0.7492 | 0.7579±0.0118 | +0.73 / +0.15 | +0.0056 | -0.00020±0.00108 | **-5.32 / -1.09** | 70.04/8 | `4.8e-12` |
| `baseline_naive_Kaiser_vvA` *(rejected, bound)* | 5: 27.5, 37.5, 47.5, 57.5, 67.5 | 0.7492 | 1.1500±0.0517 | +7.75 / +1.58 | 0.0000 | +0.06000±0.03075 | +1.95 / +0.40 | 432.55/8 | `2.0e-88` |
| `vvB2_quad_1D_f_only` ($\epsilon=0$) | 5 ($\xi_2$ only): 27.5–67.5 | 0.7492 | 0.5875±0.0488 | -3.32 / -0.68 | — | — | — | 3.44/4 | `4.9e-01` |

**Diagnosis of the rejected `vgA` fits:** Across the five bins ($s = 22.5, 32.5, 42.5, 52.5, 62.5\,h^{-1}\,\mathrm{Mpc}$), theory $\xi_{vg,0}^{s,{\rm A}}$ lies systematically below PM (`PM - th` $= +0.0048, +0.0130, +0.0069, +0.0031, +0.0016$, up to $+8.7\sigma$ at $s=32.5$), while $\xi_{vg,2}^{s,{\rm A}}$ has opposite-sign residuals at $s=22.5$ (`PM - th = +0.0091`) versus $s=32.5\text{--}62.5$ (`-0.0061, -0.0104, -0.0079, -0.0048`). When $s=22.5$ is included at the true fiducial cosmology, those opposing quadrupole residuals partially cancel so the formal minimum lands near $(f_{\rm true}, 0)$ despite $\chi^2_{\rm min}/\mathrm{dof} = 72.97/8$; dropping $s=22.5$ (`s_min = 32.5` or `42.5`) immediately drives the fit onto the grid boundaries ($\epsilon_{\rm AP} = +0.016$; $f = 0.54, \epsilon_{\rm AP} = -0.016$), and fitting $\xi_{vg,2}$ alone yields $-4.62\sigma_{24}$ in $f$ and $+3.51\sigma_{24}$ in $\epsilon_{\rm AP}$. Adding the omitted void-center velocity pull term (`vpull_diagnostic_fits` in `results_summary.json`) directly confirms this accidental cancellation: `vgA_0_2_true_cosmo` improves from `72.97/8` to `27.07/8` (still rejected, $p = 6.9\times 10^{-4}$) while shifting to $f = 0.9233 \pm 0.0196$ and $\epsilon_{\rm AP} = -0.00740 \pm 0.00126$, whereas `vgA_quad_only` improves from `16.39/3` ($p = 9.4\times 10^{-4}$) to `1.81/3` ($p = 0.613$; $f = 0.7211 \pm 0.0376$, $\epsilon_{\rm AP} = -0.00180 \pm 0.00166$). A direct differential test on the steep inner wall ($s=22.5$) confirms zero sign error in the AP transform (`data(0.35) - data(0.30)` matches `theory(q_perp, q_para) - theory(1,1)` in sign and amplitude on both $\xi_0$ and $\xi_2$); the $-5.32\sigma_{24}$ offset at $\Omega_m^{\rm fid}=0.35$ likewise reflects the fixed-parameter wall mismatch coupling to the rescaled inner-wall bin $s_{\rm true}=23.0$.

![Formal Delta chi^2 contours of the rejected vgA model](file://fig3_recovery_contours.png)

---

## 6. Relation to Prior Literature & Scope Limitations

- **Contarini, Verza & Pisani (2026, [arXiv:2601.14362](https://arxiv.org/abs/2601.14362), A&A Review Sec. 3.2):** States that a fully predictive void clustering model does not yet exist and no cosmological constraints have yet been obtained from $\xi_{vv}$. Our model provides a first-principles parameter-free baseline for both $\xi_{vv}^s$ and $\xi_{vg}^s$ under a deterministic spherical-minima finder, while falling short of Stage-IV unbiasedness in $\xi_{vg,0}^s$ / Case B $\xi_{vv,0}^s$, parameter recovery, and HOD/watershed realism.
- **Chuang et al. (2017, [arXiv:1605.05352](https://arxiv.org/abs/1605.05352)):** Derived the large-scale linear RSD law $\hat\delta_v^s(\mathbf{k})=(1+\beta_v\mu^2)b_v^s\hat\delta(\mathbf{k})$ with $\beta_v = \beta_g = f/b_g$ and noted $b_T^\eta \neq 1$ for redshift-space-found voids (non-conserved density). We verify the opposite-sign quadrupole across DM and $b_g=1.965$ tracers, extend it into the exclusion regime ($s=18\text{--}65\,h^{-1}\,\mathrm{Mpc}$), and isolate the monopole-vs.-quadrupole advection split (`vvB0`: `64.28 -> 24.78` vs. `vvB2`: `3.39 -> 11.08`).
- **Desjacques (2008, [arXiv:0806.0007](https://arxiv.org/abs/0806.0007)):** Peak velocity bias $W_{\rm vel}(k)$ directly accounts for our measured $\sigma_v = 2.228$ vs. `2.379` (vs. naive `2.734`).
- **Variu et al. (2023, [arXiv:2211.04328](https://arxiv.org/abs/2211.04328)) & Correa et al. (2021, 2022, [arXiv:2007.12064](https://arxiv.org/abs/2007.12064), [arXiv:2107.01314](https://arxiv.org/abs/2107.01314)):** Address empirical void exclusion for BAO and spherical-void RSD effects (expansion + velocity shifting); here we treat soft peak exclusion analytically via 20×20 Kac–Rice plus a sharp hard-sphere cut $\Theta(r - R_{\rm ex})$ (explicitly testing and omitting an equilibrium Percus–Yevick $g_{\rm PY}$ factor) without mock-calibrated exclusion templates.
- **Fraser et al. (2024/2025, [arXiv:2407.03221](https://arxiv.org/abs/2407.03221)), Degni et al. (2025/2026, [arXiv:2509.08884](https://arxiv.org/abs/2509.08884)), Nan (2026, [arXiv:2605.12482](https://arxiv.org/abs/2605.12482)):** Represent the current state of the art using neural-network emulators (`AbacusSummit`), reconstructed-space AP analysis, and input profile templates for $f(R)$ $\xi_{vg}^s$, respectively.

**Reproduction command (2 CPU cores, `~15.5 min`; quick verification `~3 s`):**
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 \
    python3 -u run_experiments.py && python3 plot_results.py && python3 verify_revision.py
```
