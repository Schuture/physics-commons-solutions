# PC-012772: Merger Rate of Perturbed Early Primordial Binaries Across an Extended Mass Spectrum

**Claim status:** Partial result (`verdict: "partial"`).  
**Implementation:** Self-contained C++17/OpenMP (`src/pbh_3body.cpp`) + Python 3 (`src/analyze_kernels.py`, `src/merger_rate.py`, `src/halo_replenish_test.py`, `src/bootstrap_crossover.py`, `src/summarize_conv.py`, `src/make_plots.py`).

---

## 1. Summary of Main Results

We address the perturbed early PBH binary merger rate across extended mass spectra—including much lighter and heavier interlopers—and the regimes in which it rivals or exceeds the isolated early two-body rate $R_{\rm E2}$ (building on and auditing Raidal, Vaskonen & Veermäe 2024 v2 `arXiv:2404.08416`, Bagui et al. 2025 `arXiv:2310.19857` Sec. 4.1.4, Dizon 2025 `arXiv:2506.06648`, Andrés-Carcasona et al. 2026 `arXiv:2605.15749` App. A, and Carr et al. 2026 `arXiv:2610.28723` Sec. VII.1):

1. **Direct regularized 3-body calibration across extreme mass ratios (`114,000` simulations total):** Using a self-contained C++ minimum-spanning-tree chain, Battin/Encke cancellation-free, Mikkola–Tanikawa (1999) / Mikkola–Merritt (2006) Logarithmic-Hamiltonian (`LogH`) + Gragg–Bulirsch–Stoer (`kmax=8`) integrator with an angular-momentum-conserving orbit-averaged quadrupole secular hop, we simulate:
   - **Suite 1 (`54,000` expanding-universe RD triplets, `y/x in [1.0, 4.0]`):** 32 `(q, mu3)` grid points spanning binary mass ratio `q = m2/m1 in {1, 3, 10, 100}` and interloper mass ratio `mu3 = m3/(m1+m2) in [10^-3, 10^2]` (`q=1, mu3=0.5` is exact equal mass `m1=m2=m3`). We directly measure component ejection probabilities `(p1, p2, p3)`, the **nonparametric per-channel angular-momentum CDF `F(j | q, mu3, ch)` and local small-`j` tail exponent `beta_low`** (replacing the KS-rejected global power-law fit), energy hardening `E/E_unp`, and long-lived triple fraction `f_triple`.
   - **Suite 2 (`60,000` pure-Newtonian early-halo binary-single scatterings):** 53 `(q, mu3, j0, v_inf)` configurations spanning `mu3 in [10^-4, 10^2]`, `j0 in {0.001, 0.01, 0.1}`, `v_inf in {0.03, 0.1, 0.3, 1.0}`, and `q in {1, 10, 100}`, directly testing the light-interloper perturbation threshold flagged in `arXiv:2610.28723` Sec. VII.1.
2. **Exact audit of `arXiv:2404.08416` Sec. 2.3 (`Eqs. 81–84`):**
   - **Eq. (81) exponent typo:** prints `K(alpha) = alpha^(-25/9) e^alpha Gamma(25/9, alpha)` instead of the exact **`alpha^(-16/9) e^alpha Gamma(25/9, alpha)`** (agrees only at `alpha=1`, where both give `3.994`; off by `2x` at `alpha=0.5, 2.0` and `10x` at `alpha=10`).
   - **Omitted `E' >= E_min` boundary cap:** enforcing `E' >= E_min` inside `j_min(r) = (r E_min/E_ref)^(4/7)` reduces `K_eff(alpha=1, gamma=1, m=1 Msun, f_PBH=1)` from **`3.994` to `1.447` (`2.76x` reduction)**.
   - **Eq. (83) omitted `<m>^2/(m1 m2)` conversion factor:** converting `dn(m1)/n dn(m2)/n` to `psi(m1) psi(m2) dlnm1 dlnm2` introduces `<m>^2/(m1 m2)`; without it Eq. (83) is dimensionally inconsistent with `dn/n = (<m>/m) psi dlnm`, while including it verbatim inside Eq. (83) causes extreme blow-up in broad spectra (`R_2404_mf` reaches `1.15e7 Gpc^-3 yr^-1` at `sigma=1.5, f=0.1` and `6.0e10` at `sigma=2.0, f=0.1`).
3. **Extended-mass merger rates with measured empirical `P(j)` and exact root-finding `R_E3 = R_E2` crossover map:**
   - Across all 32 Suite-1 grid points (`hier_1.5_4.0`), the global power-law fit `P(j) = gamma j^(gamma-1)` is strongly rejected by KS tests (`p` down to `2e-311`), whereas the **local small-`j` tail** on the lowest 10% of escaping binaries obeys `F(j) propto j^(beta_low)` with `beta_low in [0.87, 1.60]` (KS `p > 0.10` on 31/32 points): flat (`beta_low ~ 1`, matching the weak-tide `|sin 2 theta|` limit) at light/equal mass and steeper (`1.1–1.6`, toward thermal) for heavy interlopers, while cutting off sharply at `j_max ~ 8 mu3` (light interlopers) or `~ 2/q` (`q=100, mu3 >= 10`).
   - Integrating `d^2 R_E3 / (d ln m1 d ln m2)` directly with the measured 21-quantile per-channel empirical `P(j)` CDF and solving `R_E3 = R_E2` directly by `scipy.optimize.brentq` at `z = 0, m_c = 10 Msun`—where the isolated early-binary benchmark is **$R_{\rm E2} = S_{\rm E} \times S_{\rm L} \times R_{\rm E2}^{(0)}$ (`arXiv:2404.08416`, Eqs. 13, 42, 46, and 60)**, with the late-halo suppression factor $S_{\rm L}$ (`0.048` to `0.311` at the quoted `z = 0` roots) applied to $R_{\rm E2}$ but not to $R_{\rm E3}$ (justified and qualified in Sec. 2.4)—the baseline crossover abundance `f_PBH,crit` (with combined 1-sigma Suite-1 bootstrap + tail/CDF/energy systematic range **at fixed $S_{\rm L}$, excluding $S_{\rm L}$ uncertainty**) is:
     - **`sigma = 0.05`: `0.112` (`0.102–0.121`; `±0.008` stat, `0.105–0.114` tail/CDF sys; `S_L = 0.048`)** (exact-root power-law `P(j)`: `0.135`; `2404.08416`: `0.062`),
     - **`sigma = 0.30`: `0.103` (`0.096–0.107`; `±0.004` stat, `0.098–0.103` sys; `S_L = 0.051`)** (PL: `0.114`; `2404`: `0.060`),
     - **`sigma = 0.60`: `0.080` (`0.077–0.082`; `±0.0024` stat, `0.078–0.080` sys; `S_L = 0.063`)** (PL: `0.076`; `2404`: `0.054`),
     - **`sigma = 1.00`: `0.043` (`0.042–0.045`; `±0.0009` stat, `0.043–0.045` sys; `S_L = 0.104`)** (PL: `0.039`; `2404`: `0.035`),
     - **`sigma = 1.50`: `0.020` (`0.0196–0.0213`; `±0.0004` stat, `0.020–0.021` sys; `S_L = 0.201`)** (PL: `0.016`; `2404`: `0.0064`),
     - **`sigma = 2.00`: `0.0124` (`0.0119–0.0137`; `±0.0003` stat, `0.0120–0.0137` sys; `S_L = 0.311`)** (PL: `0.0083`; `2404`: `<1e-4`; **caveat:** `41.9%` of `R_E3^(cal)` at `f=0.0123` and `39.9%` at `f=0.1` arise from boundary-clamped triplets).
   - **Strong sensitivity to $S_{\rm L}$ (Sec. 4.4; Fig. 6):** The quoted uncertainty ranges above **do not include the systematic uncertainty in $S_{\rm L}$**, which is the dominant source of model dependence for total-rate crossovers. Switching $S_{\rm L}$ off for $R_{\rm E2}$ ($S_{\rm L} = 1$, mathematically equivalent for $R_{\rm E3}/R_{\rm E2}$ to applying the same $S_{\rm L}$ to both channels) removes the `z = 0` total-rate crossover up to `f_PBH = 1` for `sigma = 0.05, 0.3, 0.6, 1.0`, and `1.5` (`R_E3^(cal)/R_E2^(no SL) = 0.105, 0.131, 0.183, 0.379`, and `0.903` at `f_PBH = 1`) and shifts the `sigma = 2.0` crossover by `16x` from `0.0124` to **`0.198`** (`39.1%` clamped; at `z = 100`, from `0.113` to `0.426`). Keeping isolated-halo disruption while removing subhalos inside $S_{\rm L}$ (`arXiv:2404.08416` Eqs. 52, 55–59 without the subhalo term) raises the `z = 0` crossovers to `0.297, 0.247, 0.163, 0.068, 0.027`, and `0.0159`; applying $S_{\rm L}$ selectively to the weakly perturbed (`mu3 < 0.1`) subset of $R_{\rm E3}$ gives `0.112, 0.103, 0.086, 0.074, 0.052, 0.039`; and maximal strong-encounter core-collapse thermalization of the `(1 - S_L)` halo-processed fraction of $R_{\rm E3}$ to $F(j) = j^2$ (with measured `1.164x` hardening, directly tested via `42,000` additional binary-single halo scatterings in Sec. 2.4) yields `0.497, 0.461, 0.437, 0.379, 0.247`, and `0.120`—still crossing below `f_PBH = 1` at every width. Even with $S_{\rm L} = 1$, $R_{\rm E3}^{(\rm cal)}$ still exceeds $R_{\rm E2}^{(S_{\rm L}=1)}$ in the high-mass tail of the differential `(m1, m2)` plane (equal-mass diagonal `m1 = m2 >= 17.2 Msun` at `sigma = 0.6` and `>= 3.52 Msun` at `sigma = 1.5`, `f = 0.1, z = 0`) because $S_{\rm E} \propto \exp(-\bar{N}(y))$ exponentially suppresses heavy pairs in $R_{\rm E2}$.
   - Adding an ambient-tide perturbation floor (`2 mu3 >= j_tau12`) raises `f_crit` at `sigma = 2.0` to `0.0182` (`z = 0`) and `0.199` (`z = 100`), while including unresolved triples lowers `f_crit` by `5–7%` (`0.105` at `sigma=0.05` to `0.0116` at `sigma=2.0`, `z=0`).
   - Across `f_PBH in [0.01, 1.0]` at `z = 0`, `R_E3^(cal) / R_E3^(2404)` equals `0.398–0.463` (`sigma=0.05`), `0.585–0.600` (`sigma=0.6`, `0.00%` clamped), `0.669–0.733` (`sigma=1.0`), `0.130–0.174` (`sigma=1.5`, `10.4%` clamped), and **`0.0029–0.0045` (`sigma=2.0`, i.e., `222x–345x` overestimate by Eq. 83; `39.9%` clamped at `f=0.1`)**. Because the true small-`j` slope `beta_low ~ 1.0–1.5` replaces the artificial global `gamma = 0.14–0.44` fit, the effective time slope `d ln R_E3^(cal) / d ln t` at `f_PBH = 0.1` (`z = 0 -> 10`) remains nearly universal, shifting only mildly from `-0.856` (`sigma=0.05`) to `-0.879` (`sigma=2.0`).
   - For a power-law spectrum (`gamma_PL = -0.5, q_max = 10^3, m_c = 10 Msun, f_PBH = 0.1, z = 0`), Poisson placement gives `R_E3^(cal)/R_E2 = 1.67` (`0.109 x 2404`, `7.60%` clamped), whereas applying Dizon (2025) `G(q) = q^(-6/5)` suppresses the three-body ratio to `R_E3^(cal)/R_E2 = 0.131` (`0.030 x 2404`).
4. **Sharp light-interloper threshold in Suite 2 (resolving `arXiv:2610.28723` Sec. VII.1 for single encounters):** Single binary-single encounters produce a **sharp cutoff at `mu3 / j0 ~ 0.03–0.1`** (`sigma_tau10 = 0` at `mu3/j0 = 0.01` for both `j0=0.01` and `j0=0.1`). Consequently, the `t_pert propto m3^(+1/3)` scaling implied by `arXiv:2404.08416` Eq. (49) and `arXiv:2610.28723` Eq. (VII.8) breaks down catastrophically for `mu3 <= 0.03 j0` (`t_pert -> infinity` rather than `-> 0`). Above `mu3 ~ 0.1 j0`, `sigma_tau10 / sigma_Eq49` peaks at `~4.9–6.2x` near `mu3/j0 ~ 0.3–1` and plateaus near `~2.15–2.33x` for `mu3 >= 0.1` (`q=1, j0=0.01, v_inf=0.1`).

---

## 2. Scope, Prior-Art Context, and Exact Method

### 2.1 Scope & Assumptions
- **Physics modeled:** Newtonian point-mass 3-body gravity (`G = 1` in simulation units); Suite 1 embeds the triplet in an expanding flat radiation-dominated (`gamma_exp(t) = -1/(4 t^2), s = sqrt(2 t)`) or `RD+MD` (`ds/dt = s^-1 sqrt(1 + s/delta12)`) Friedmann background, turning off Hubble expansion smoothly at `s_off = 10` (checked at `5, 10, 20`). Suite 2 is pure Newtonian hyperbolic binary-single scattering (`exp_mode = 0`).
- **Cosmology (Stage 2):** Planck 2018 parameters (`h = 0.674, Omega_M = 0.315, Omega_DM = 0.264, Omega_Lambda = 0.685, z_eq = 3402, t_0 = 13.8 Gyr`, yielding `t_eq,RD = a_eq^2/(2 K_R) = 65.10 kyr`, `sigma_M = 0.006`).
- **Explicitly outside scope:** Post-Newtonian / 2.5PN GW radiation reaction during 3-body encounters (close-passage fraction `r_min/a_12 < 10^-4` is tracked as a diagnostic), ambient tidal torques from `>= 4`-th PBHs during Suite-1 isolated triplet integration (tested analytically via the `ambient_floor` toggle in Stage 2), baryon/disk accretion, and full `N`-body cluster core collapse.
- **Note on prior work audited:** Despite Zenodo `10.5281/zenodo.17918405` distributing lognormal `sigma=0.6` total `[z, Rate]` tables (metadata inspected; file downloads returned HTTP 403 and were not bypassed), Aljaf & Cholis (2026, `arXiv:2512.12227`, PRD 113, 123001) contains no extended-mass formalism and models late (`z <= 12`) equal-mass halo ODEs only, while Andrés-Carcasona et al. (2026, `arXiv:2605.15749`, v2 Jul 2026) still uses `arXiv:2404.08416` Eq. (83) verbatim.

### 2.2 Regularized 3-Body Integrator (`src/pbh_3body.cpp`)
- **Coordinates & regularization:** 3-body minimum-spanning-tree chain `(X0, X1, W0, W1)` with Battin/Encke cancellation-free `tidal_diff(R, d)` for `R/|R|^3 - (R+d)/|R+d|^3`. Integrated with Mikkola–Tanikawa (1999) / Mikkola–Merritt (2006) `LogH` leapfrog and Gragg–Bulirsch–Stoer extrapolation (`kmax=8`).
- **Hierarchical secular hop:** When the outer body is sufficiently isolated (`r_iso = 20.0` times inner separation) and the perturbation ratio falls below `eps_hop = 10^-6`, `try_hierarchical_hop` advances the inner binary analytically with exact angular-momentum-conserving orbit-averaged quadrupole secular equations including exact outer `dL_out/dt` back-reaction (verified against `eps_hop = 0, 1e-5, 1e-6, 1e-7` in Sec. 5).
- **Production parameters (`run_sim_grid.sh`):**
  - Suite 1: `rtol=1e-9, s_off_mult=10.0, exp_mode=1 (RD), max_t_mult=200, max_steps=100000, eps_hop=1e-6`; `N=2000` per `mu3` at `q=1` (12 points) and `N=1500` at `q=3, 10, 100` (20 points) — `54,000` triplets across `y/x in [1.0, 4.0]`. Primary kernel table uses the hierarchical subset `yt_bin = hier_1.5_4.0` (`N=1422` at `q=1`; `1061–1079` at `q>1`).
  - Suite 2: `rtol=1e-9, rp_mode=0 (log-uniform r_p in [0.02, max(5, 2.5 r_t)])` with exact gravitational-focusing weight `w = pi ln(rp_max/rp_min) rp (2 rp + 2 M_tot/v_inf^2)`, `max_t_mult=500, max_steps=80000, eps_hop=1e-6`; `N=1500` on primary `(q=1, j0=0.01, v=0.1)` curve and `N=1000` on `q in {10,100}`, `j0 in {0.001,0.1}`, and `v_inf in {0.03,0.3,1.0}` sweeps (`60,000` encounters).

### 2.3 Empirical Angular-Momentum Integration & Root-Finding (`src/merger_rate.py`)
For a surviving binary of masses `(m1, m2)` with energy hardening ratio `r = E / E_unp` and final angular momentum `j`, the exact merger-rate kernel for ejection channel `ch` is:
$$\mathcal{M}_{\rm ch}(x_{\lim}; q, \mu_3) = \iint_{j \ge (r x_{\lim})^{4/7}} dr\,dj\; P(r, j \mid q, \mu_3, \mathrm{ch})\, r^{16/9} j^{-28/9}, \qquad x_{\lim} \equiv \frac{E_{\min}}{E_{\rm ref}(m_1, m_2, t)}.$$
In our revised Stage-2 pipeline, we replace the KS-rejected global power-law fit `P(j) = gamma j^(gamma-1)` with the **measured per-channel empirical `j` distribution** (`j_cdf_p`, `j_cdf_vals`, `beta_low` stored in `data/kernels_suite1.json`):
1. **Per-channel nonparametric CDF:** At each `(q, mu3)` and ejection channel `ch in {0, 1, 2}` (pooling `ch = 0, 1` at `q = 1` by exact exchange symmetry, and falling back to the pooled distribution if a channel has `< 20` escaping binaries), `analyze_kernels.py` records 21 empirical quantiles `p in {0.01, 0.02, 0.03, 0.05, 0.075, 0.10, 0.15, 0.20, 0.25, 0.30, 0.40, 0.50, 0.60, 0.70, 0.80, 0.85, 0.90, 0.95, 0.98, 0.99, 1.00}` and interpolates `log10(j_p)` across `(log10 q, log10 mu3)`—preserving the exact self-similar `j_p propto mu3` scaling for light interlopers and the sharp upper cutoff `j_max`.
2. **Exact piecewise-linear integration + local small-`j` tail continuation:** Above the tail anchor `j_lo` (baseline `p_lo = 0.05`, checked at `0.02` and `0.10`), `I_j(j_min) = int_{j_min}^1 j^(-28/9) dF(j)` is evaluated analytically on each quantile interval `[j_m, j_{m+1}]` using precomputed suffix integrals (also verified against piecewise log-uniform bins to `<0.7%`). Below `j_lo`, where finite sample size prevents direct discrete summation at very small `j_min`, we splice the measured local small-`j` power law `F(j) = p_lo (j / j_lo)^beta` fitted by truncated MLE on the lowest 10% of samples (`beta_low in [0.87, 1.60]`, KS `p > 0.10` on 31/32 grid points). We bracket tail-model sensitivity by evaluating both exact flat (`beta = 1`) and thermal (`beta = 2`) small-`j` continuations, splice anchors `p_lo in {0.02, 0.05, 0.10}`, and 19-quantile per-channel `E_ratio` quadrature, and quantify finite-sample Monte Carlo uncertainty via a 50-replicate Suite-1 bootstrap (`src/bootstrap_crossover.py`, `data/crossover_bootstrap.csv`).
3. **Direct crossover root-finding:** Instead of interpolating on a coarse 7-point grid, `solve_f_crit` brackets `ln(R_E3(f) / R_E2(f)) = 0` on a 25-point log-spaced grid in `[1e-4, 1.0]` and solves directly via `scipy.optimize.brentq` (`xtol = rtol = 1e-8`, verifying `R_E3/R_E2 = 1.000000` at every root).

### 2.4 Baseline $R_{\rm E2}$ Model and Asymmetric Treatment of Late-Halo Suppression $S_{\rm L}$
Following Raidal, Vaskonen & Veermäe (2024 v2, `arXiv:2404.08416`, Eqs. 13, 42, 46–47, and 60; building on Vaskonen & Veermäe 2020 `arXiv:1908.09752` and Hütsi et al. 2021 `arXiv:2012.02786`), our isolated early two-body benchmark is:
$$\frac{{\rm d}^2 R_{\rm E2}}{{\rm d}\ln m_1\,{\rm d}\ln m_2} = S_{\rm E}(M, \psi, f_{\rm PBH}) \times S_{\rm L}(t, f_{\rm PBH}) \times \frac{{\rm d}^2 R_{\rm E2}^{(0)}}{{\rm d}\ln m_1\,{\rm d}\ln m_2},$$
where $S_{\rm E}$ (`arXiv:2404.08416` Eqs. 46–47, with $\bar{N}(y) = (M/\langle m\rangle) f_{\rm PBH}/(f_{\rm PBH}+\sigma_M)$; verified against the exact Eq. 43 integral to within `1.3–7.3%` on $R_{\rm E2}$ for `sigma <= 1.0` and `12.1–13.5%` at `sigma = 1.5–2.0`, shifting `z=0` `f_crit` by `-1.1%` to `+9.2%`; `data/sl_sensitivity.json`) accounts for early matter perturbations and exclusion of a nearby third PBH at formation, and $S_{\rm L}$ (`arXiv:2404.08416` Eq. 60) is the analytic fit to the probability that a binary avoids residing in a collapsing PBH halo or subhalo of size $N \le N_c(z)$ (where $18 t_r(N_c) < t(z)$):
$$S_{\rm L}(t, f_{\rm PBH}) = \min\!\left\{1,\; 0.01 \left[\left(\frac{t}{t_0}\right)^{0.44} f_{\rm PBH}\right]^{-0.65} \exp\!\left(0.03 \ln^2\!\left[\left(\frac{t}{t_0}\right)^{0.44} f_{\rm PBH}\right]\right)\right\}.$$
At our baseline `z = 0` crossover roots, $S_{\rm L}$ ranges from `0.0478` (`sigma = 0.05`, `f = 0.112`) to `0.3105` (`sigma = 2.0`, `f = 0.0124`). Direct numerical evaluation of the discrete halo/subhalo sum (`arXiv:2404.08416` Eqs. 52, 55–59, normalized over $N \ge 2$ as in `arXiv:1908.09752` Eq. 11 and using Gauss `${}_2F_1$` in Eq. 59) reproduces Eq. (60) to within `~3%` across `f_PBH in [0.01, 1.0]` at `z = 0` (shifting `f_crit` by only `-1.9%` to `-3.0%`; `data/benchmark_2404.json`, `data/sl_sensitivity.json`), while omitting the subhalo term gives the isolated-halos-only curve $S_{\rm L}^{\rm no\text{-}sub}$ (`arXiv:2404.08416` Fig. 6), which is `1.4x` larger at `f = 0.01` (`0.518` vs `0.377`), `2.05x` larger at `f = 0.1` (`0.107` vs `0.052`), and `6.3x` larger at `f = 1.0` (`0.0632` vs `0.0100`).

**Physical justification and direct 3-body numerical test of applying $S_{\rm L}$ to $R_{\rm E2}$ but not to $R_{\rm E3}$:**
1. *Both channels are hard against ionization in $N \le N_c$ halos, so $S_{\rm L}$ reflects angular-momentum disruption rather than ionization:* At `m1 = m2 = 10 Msun, z = 0, f_PBH = 0.112` (`N_c ~ 217`), `arXiv:2404.08416` Eq. (53) gives halo velocity dispersion `sigma_v = 2.08 km/s` (`1.04–3.88 km/s` for `f = 0.01–1.0`), whereas both merging $R_{\rm E2}$ binaries (`sqrt(E/mu) = 5.76 km/s` at `j_E2 = 0.010`) and $R_{\rm E3}$ binaries (`sqrt(E_min/mu) = 7.73 km/s` at `j_min = 0.014`, rising to `43.6 km/s` at `j = 0.1` and `327 km/s` at `j = 1.0`; `data/sl_sensitivity.json`) are hard (`E/mu > sigma_v^2`).
2. *Angular-momentum disruption of $R_{\rm E2}$ vs dynamical replenishment of already-perturbed $R_{\rm E3}$—directly tested with `42,000` binary-single halo scatterings (`src/halo_replenish_test.py`, `data/halo_replenish_test.json`, Fig. 7):* Using `src/pbh_3body.cpp` unmodified (`rp_mode = 1`, uniform in $b^2$, `0 / 42,000 = 0.00%` ionization across $q \in \{1, 10\}$, $\mu_3 \in \{0.05, 0.5, 5.0\}$, and $v_\infty \in \{0.1, 0.3\}$), we directly measured the post- vs pre-encounter Peters merger-rate kernel ratio $\mathcal{M}_{\rm post}(x_{\lim})/\mathcal{M}_{\rm pre}(x_{\lim}) = \langle r^{16/9} j_f^{-28/9}\mathbf{1}_{j_f \ge (r x_{\lim})^{4/7}}\rangle / \langle j_0^{-28/9}\mathbf{1}_{j_0 \ge x_{\lim}^{4/7}}\rangle$ (excluding already-merged $j_0 < j_{\min}$ binaries for pre-encounter ensembles, while also recording the early-encounter `all` limit in `data/halo_replenish_test.json`):
   - *Distant tidal flybys (`r_p in [2, 15] a_0`, `12,000` encounters at `q=1, mu3=0.5, v_inf=0.1`, the dominant cross section driving $S_{\rm L}$ for $R_{\rm E2}$):* For unperturbed $R_{\rm E2}$-like binaries at $j_0 = j_{\min}$, `88.7%` (`j_0 = 0.01`) and `74.3%` (`j_0 = 0.02`) suffer $\tau_f > 10\,\tau_0$, dropping $\mathcal{M}_{\rm post}/\mathcal{M}_{\rm pre}$ to **`0.064 ± 0.004`** (`j_{\min} = 0.010`), **`0.124 ± 0.005`** (`0.020`), and **`0.222 ± 0.007`** (`0.050`). For comparable-mass Suite-1 $R_{\rm E3}$ binaries (`q=1, mu3=0.5`, broad $P(j)$ spanning `[0, 1]`), replenishment from the $j_0 \in [j_{\min}, 1]$ reservoir preserves **`0.421 ± 0.020`** (`6.5x` $R_{\rm E2}$ at `j_min = 0.010`), **`0.506 ± 0.020`** (`0.0139`), **`0.634 ± 0.023`** (`5.1x` $R_{\rm E2}$ at `0.020`), and **`0.772 ± 0.018`** (`0.0467`; `0.514–1.160` in the early-encounter limit before `j_0 < j_min` mergers), while already-thermalized $F(j) = j^2$ gives **`1.11–1.40`**. Weakly perturbed light-interloper $R_{\rm E3}$ (`Suite-1 q=1, mu3=0.01`) drops to **`0.169–0.387`** (`0.010–0.0467`). This directly validates applying flyby-driven $S_{\rm L}$ to $R_{\rm E2}$ rather than to comparable-mass $R_{\rm E3}$.
   - *Strong 3D resonant encounters (`r_p <= 2 a_0`, `7.5x` smaller cross section; `18,000` encounters at `q=1, v_inf=0.1, mu3=0.5`, plus `3,000` each at `v_inf=0.3`, `mu3=5.0`, unequal-mass `q=10, mu3=0.5`, and light-perturber `q=1, mu3=0.05`):* Zero ionization (`0 / 30,000`), median hardening `1.164x` (`q=1, mu3=0.5, v=0.1`), `1.07x` (`v=0.3`), `1.75x` (`mu3=5.0`), `1.16–1.19x` (`q=10, mu3=0.5`, with `61–64%` swaps thermalizing to $\beta_{\rm lo} = 1.68\text{--}2.09$), and `1.03x` (`q=1, mu3=0.05`, `0%` swap, which still disrupts `99.0%` of $R_{\rm E2}$ at `j_0 = 0.01` while only mildly diffusing $R_{\rm E3}$ at `j_0 >= 0.15` with `P(tau_f < 0.1 tau_0) = 10–15%`). An $R_{\rm E2}$-like binary at $j_0 = j_{\min}$ collapses to $\mathcal{M}_{\rm post}/\mathcal{M}_{\rm pre} = \mathbf{0.00032 \pm 0.00011}$ (`0.010`), **`0.0021 ± 0.0006`** (`0.020`), and **`0.0111 ± 0.0013`** (`0.050`), and a weakly perturbed light-interloper $R_{\rm E3}$ ensemble (`Suite-1 q=1, mu3=0.01`) collapses similarly to **`0.0022 ± 0.0007`** (`0.010`), **`0.0032 ± 0.0008`** (`0.0139`), and **`0.0056 ± 0.0012`** (`0.020`). Importantly, for comparable-mass Suite-1 $R_{\rm E3}$ (which is super-thermal/flat `beta_low ~ 0.91` from coplanar early collapse), a single strong 3D encounter **globally thermalizes the small-$j$ tail to the 3D thermal fixed point $F(j) = j^2$** (`beta_low = 1.79–2.27`, `P(j < 0.05) = 0.002–0.006`, $\mathcal{M}_{\rm post}/\mathcal{M}_{\rm pre} = 0.051\text{–}0.271$), which is strictly steady-state with Heggie–Hills hardening under further strong encounters: $\mathcal{M}_{\rm post}/\mathcal{M}_{\rm pre} = \mathbf{1.44 \pm 0.52}$ (`0.010`), **`0.96 ± 0.19`** (`0.0139`), **`1.07 ± 0.17`** (`0.020`), and **`1.36 ± 0.10`** (`0.0467`). Iterating the measured scattering transition kernels across $k = 1, 2, 5, 10$ successive encounters at $j_{\min} = 0.02$ (`multi_encounter_markov_jmin0p02` in `data/halo_replenish_test.json`) confirms the same separation: under repeated flybys $R_{\rm E2}$ decays monotonically (`0.124 -> 0.070 -> 0.031 -> 0.015`) and light-interloper $R_{\rm E3}$ decays (`0.30 -> 0.046`), whereas comparable-mass $R_{\rm E3}$ retains `0.32` after `10` flybys (`22x` $R_{\rm E2}$) and thermal $F(j) = j^2$ never decays (`1.42 -> 2.33`); under repeated strong encounters without hardening ($r = 1$), comparable-mass $R_{\rm E3}$ sits at a stationary thermal plateau (`0.041` for $k = 2\text{--}10$), while with Heggie–Hills hardening it climbs back above unity (`0.079 -> 1.31` by $k = 10$). Thus even maximal core-collapse resonant processing does not destroy $R_{\rm E3}$ like $R_{\rm E2}$—it transitions the `(1 - S_L)` halo-processed fraction to global $F(j) = j^2$ (`cal_halo_therm` in Sec. 4.4).

![Direct 3-body halo-scattering test of R_E2 disruption vs R_E3 replenishment](file://figures/fig7_halo_replenish.png)

**Three key limitations of this asymmetric prescription (quantified in Sec. 4.4 and `data/sl_sensitivity.json`):**
- *Large unmodeled systematic uncertainty in $S_{\rm L}$ itself:* As emphasized in `arXiv:1908.09752` Sec. III and `arXiv:2404.08416` Sec. 2.2, Eq. (60) was constructed as a *conservative lower bound* on $R_{\rm E2}$ survival (for conservative LVK constraints on $f_{\rm PBH}$), derived for a narrow mass function assuming every binary in an $N \le N_c$ halo or subhalo is perturbed and all subhalos survive tidal stripping inside host halos. For `f_PBH > 0.03` at `z = 0`, subhalo disruption dominates $S_{\rm L}$ despite unmodeled tidal stripping.
- *Global thermalization of halo-processed $R_{\rm E3}$ under strong 3D core-collapse encounters:* Whereas flybys preserve Suite-1's flat $P(j)$, strong resonant encounters (`r_p <= 2 a_0`) thermalize the `(1 - S_L)` halo-processed fraction globally to $F(j) = j^2$ (`~5–28%` of the flat rate before hardening, steady-state thereafter), shifting `z = 0` crossovers up to `0.497–0.120` (`cal_halo_therm`, Sec. 4.4).
- *Extended-mass caveat for weakly perturbed light-interloper triplets in $R_{\rm E3}$:* For broad spectra (`sigma = 1.0, 1.5, 2.0`), `54.5%, 79.7%`, and `89.6%` of $R_{\rm E3}^{(\rm cal)}$ at the baseline `z = 0` crossover come from light-interloper triplets (`mu3 < 0.1`; `24.6%, 66.8%, 84.7%` from `mu3 < 0.03`) whose Suite-1 post-ejection $P(j)$ cuts off sharply at `j_max ~ 8 mu3 << 1`. As confirmed directly by our `Suite-1 q=1, mu3=0.01` halo-scattering test above (`M_post/M_pre = 0.0022–0.0056` under strong encounters and `0.17–0.30` under flybys at `j_min = 0.01–0.02`), these weakly perturbed binaries lack a `j ~ 1` replenishment reservoir and are suppressed by comparable-mass halo encounters similarly to $R_{\rm E2}$. Sec. 4.4 therefore brackets the full range from Eq. (60) through `S_L_nosub`, selective `S_L` on `mu3 < 0.1`, `cal_halo_therm`, to `S_L = 1`.

### 2.5 Integrator Self-Tests (`data/selftest.log`)
All 5 unit tests pass (`OMP_NUM_THREADS=1 ./pbh_3body test`, exit 0, `<5 s`):
- **Test 1 (Kepler eccentricity conservation & time-reversal):**
  - `e = 0.90000`: `|dE/E| = 6.33e-12`, `|dL/L| = 1.67e-12`, `rev_pos_err = 9.04e-10`.
  - `e = 0.99900`: `|dE/E| = 3.06e-10`, `|dL/L| = 3.27e-13`, `rev_pos_err = 1.31e-08`.
  - `e = 0.99999`: `|dE/E| = 3.25e-09`, `|dL/L| = 3.96e-12`, `rev_pos_err = 3.08e-07`.
- **Test 2 (RD cosmological decoupling benchmark, `yt = 3, 5, 10`):** `r_a = 0.10589, 0.10607, 0.10583` (`C_RA = 0.10585 * 8pi/3 = 0.8868`); `c_j = 1.3882, 1.3800, 1.3676` (mean `1.380`, matching `2404.08416` `~1.40` to `<2.3%`). `tidal_diff` relative error `5.21e-18`.
- **Test 4 (impulsive distant tide, `mu3=0.01, b=5, v=100`):** `dj_num = 3.0927e-5` vs `dj_exact = 3.1968e-5` (ratio `0.967`).
- **Test 5 (secular-hop conservation, RD `mu3=1.0, hop=1`):** `steps = 1146, hops = 262, |dE/E| = 1.348e-12` (vs `16,817` steps without hop in Test 3). At `mu3=100, hop=1`, reaches `s = 763` in `5,626` steps (`742` hops).

---

## 3. Audit of `arXiv:2404.08416` Sec. 2.3 (`data/benchmark_2404.json`)

Using our calibrated decoupling constants `C_RA = 0.8868`, `C_X4 = 0.5638`, `C_J = 1.380`, `SIGMA_M = 0.006`, `t_eq,RD = 65.10 kyr`, and `<|sin 2 theta|^(7/9)> = 0.7125` (exact value in `src/merger_rate.py`; saved in `data/benchmark_2404.json`):
- **Monochromatic `f_PBH=1, m=1 Msun, K=1` normalization (`E_min/E_ref = 2.725e-3, j_min = 0.03424`):**
  - `gamma=1.0`: `R_first_principles = 54,643` vs Eq. (84) `37,421` (`ratio = 1.4602`).
  - `gamma=1.5`: `19,802` vs `14,850` (`ratio = 1.3335`).
  - `gamma=2.0`: `6,947` vs `5,796` (`ratio = 1.1986`).
  (Difference arises from our calibrated `C_RA, C_J` and exact angular average `<|sin 2 theta|^(7/9)>` inside `E_min`.)
- **Hardening integral Eq. (81) & `E' >= E_min` boundary cap (`alpha = K(E|E')` shift-exponential):**

| `alpha` | Numerical `K` | Exact `alpha^(-16/9) e^alpha Gamma(25/9, alpha)` | `2404` Eq. (81) (`alpha^(-25/9)`) | With `E' >= E_min` cap (`E_min/E_ref=0.015, gamma=1`) |
|---|---|---|---|---|
| 0.5 | 9.097 | 9.097 | 18.194 (`2.0x`) | 1.746 |
| 1.0 | 3.994 | 3.994 | 3.994 (`1.0x`) | 1.433 (`1.447` at exact `m=1 Msun` `E_min/E_ref`) |
| 2.0 | 2.209 | 2.209 | 1.104 (`0.5x`) | 1.240 |
| 5.0 | 1.409 | 1.409 | 0.282 (`0.2x`) | 1.105 |
| 10.0 | 1.191 | 1.191 | 0.119 (`0.1x`) | 1.054 |

- **Additional algebraic notes:** Eq. (83) omits `<m>^2/(m1 m2)` when changing variables from `dn(m1)/n dn(m2)/n` to `psi(m1) psi(m2) dlnm1 dlnm2` (adding it verbatim inflates `sigma=1.5` to `1.15e7` and `sigma=2.0` to `6.0e10 Gpc^-3 yr^-1` at `f=0.1` because Eq. 83's `Fbar` heuristic is inconsistent with the mass-number factor). Eq. (71) writes `E_min = <m> [11 km/s]^2`, corresponding to `v_min = sqrt(2 E_min/<m>) = 15.56 km/s` (vs `12.79 km/s` with our calibrated `C_RA, C_J, <|sin 2 theta|^(7/9)> = 0.7125`).

---

## 4. Numerical Results

### 4.1 Suite 1: Early Cosmological RD Three-Body Kernels (`hier_1.5_4.0`)

Selected rows from `data/kernels_suite1.csv` (`32` grid points total; full table with SEs, 21-point `j_cdf_vals`, `beta_low`, `nonhier_1.0_1.5`, and per-channel stats in `data/kernels_suite1.{csv,json}`). Note `q=1, mu3=0.5` is exact equal mass.

| `q` | `mu3` | `n_esc/n_tot` | `f_triple` | `(p0, p1, p2)` | Global `gamma ± SE` (`KS p`) | Small-`j` `beta_low ± SE` (`KS p`) | `med(E/E_unp)` | `med(j_fin)` | `max(j_fin)` | `f(r_min<1e-4)` |
|---:|---:|---:|---:|:---:|---:|---:|---:|---:|---:|---:|
| 1 | 0.001 | 1384/1422 | 0.023 | (0.000, 0.000, 1.000) | `0.141 ± 0.004` (`2.1e-311`) | `0.981 ± 0.083` (`0.758`) | 0.893 | 0.0010 | 0.0082 | 1.000 |
| 1 | 0.01 | 1363/1422 | 0.039 | (0.000, 0.001, 0.999) | `0.208 ± 0.006` (`1.5e-227`) | `0.873 ± 0.075` (`0.739`) | 0.943 | 0.0100 | 0.408 | 1.000 |
| 1 | 0.1 | 1322/1422 | 0.063 | (0.007, 0.008, 0.986) | `0.438 ± 0.012` (`8.4e-98`) | `1.082 ± 0.094` (`0.800`) | 1.174 | 0.1300 | 0.935 | 0.974 |
| 1 | 0.3 | 1268/1422 | 0.086 | (0.139, 0.121, 0.741) | `0.898 ± 0.025` (`3.4e-4`) | `0.923 ± 0.082` (`0.930`) | 1.306 | 0.4450 | 0.998 | 0.880 |
| 1 | **0.5** | 1246/1422 | 0.082 | (0.328, 0.366, 0.306) | **`1.044 ± 0.030`** (`5.2e-7`) | **`0.911 ± 0.082`** (`0.690`) | **1.360** | 0.5528 | 1.000 | 0.833 |
| 1 | 1 | 1304/1422 | 0.048 | (0.498, 0.485, 0.018) | `1.420 ± 0.039` (`6.6e-4`) | `1.040 ± 0.091` (`0.502`) | 2.245 | 0.6547 | 1.000 | 0.566 |
| 1 | 3 | 1189/1422 | 0.102 | (0.466, 0.524, 0.010) | `1.578 ± 0.046` (`1.3e-2`) | `1.087 ± 0.100` (`0.474`) | 4.192 | 0.6435 | 0.999 | 0.368 |
| 1 | 10 | 994/1422 | 0.245 | (0.508, 0.488, 0.004) | `1.117 ± 0.035` (`1.5e-10`) | `1.107 ± 0.111` (`0.270`) | 13.10 | 0.4753 | 0.999 | 0.645 |
| 1 | 30 | 823/1422 | 0.395 | (0.490, 0.508, 0.002) | `0.953 ± 0.033` (`5.1e-6`) | `1.118 ± 0.123` (`0.179`) | 59.83 | 0.4076 | 0.998 | 0.910 |
| 1 | 100 | 600/1422 | **0.556** | (0.498, 0.502, 0.000) | `0.796 ± 0.032` (`1.6e-5`) | `1.389 ± 0.179` (`0.994`) | **1043** | 0.3230 | 0.991 | 1.000 |
| 3 | 0.5 | 982/1079 | 0.047 | (0.798, 0.015, 0.186) | `0.684 ± 0.022` (`1.9e-2`) | `0.964 ± 0.097` (`0.893`) | 1.597 | 0.3500 | 0.999 | 0.730 |
| 10 | 0.5 | 1015/1061 | 0.026 | (0.914, 0.007, 0.079) | `0.441 ± 0.014` (`2.0e-72`) | `1.302 ± 0.129` (`0.548`) | 1.898 | 0.1066 | 0.987 | 0.768 |
| 10 | 10 | 948/1061 | 0.080 | (0.989, 0.009, 0.001) | `0.403 ± 0.013` (`9.1e-163`) | `1.481 ± 0.152` (`0.538`) | 38.10 | 0.1046 | 0.993 | 0.638 |
| 100 | 0.01 | 753/1061 | 0.240 | (0.165, 0.000, 0.835) | `0.614 ± 0.022` (`1.4e-2`) | `1.026 ± 0.119` (`0.467`) | 1.146 | 0.3110 | 0.998 | 1.000 |
| 100 | 1 | 1027/1061 | 0.021 | (0.985, 0.009, 0.006) | `0.184 ± 0.006` (`6.2e-206`) | `1.071 ± 0.106` (`0.621`) | 9.496 | 0.0049 | 0.949 | 0.964 |
| 100 | 100 | 556/1061 | 0.471 | (1.000, 0.000, 0.000) | `0.210 ± 0.009` (`3.6e-154`) | `1.331 ± 0.178` (`0.100`) | 12174 | 0.0110 | 0.024 | 1.000 |

**Physical insights (Fig. 1, [fig1_suite1_kernels.png](file://figures/fig1_suite1_kernels.png); Fig. 5, [fig5_empirical_pj.png](file://figures/fig5_empirical_pj.png)):**
- **Equal-mass benchmark (`q=1, mu3=0.5`):** `p0 ~ p1 ~ p2` within binomial SE, `med(E/E_unp) = 1.360`, and the global power-law fit `gamma = 1.044 ± 0.030` (`ch0/1: 1.20/1.18`, `ch2: 0.82`) underpredicts the true small-`j` density near `j ~ 0.02`: the measured density in `j in [0, 0.05]` is `~0.86` for `ch0/1` and `~2.0` for `ch2` (pooled `1.17`), vs `0.54` (`ch0`) and `0.88` (pooled) from the global power-law fit! Replacing the power-law fit with the measured empirical `P(j)` boosts `R_E3` at `sigma = 0.05` by `~25%` (`153 -> 192 Gpc^-3 yr^-1` at `f=0.1`) and lowers `f_crit` from `0.135` to `0.112`.
- **Light interlopers (`mu3 << 1`) and extreme binary ratios (`q >> 1`):** `p2 -> 1.000` at `mu3 << 1` (`p0 -> 1.000` at `q = 100, mu3 >= 0.5`), and `P(j)` concentrates near `j ~ mu3` (or `~ 1/q`) with a flat plateau `beta_low ~ 1.0` as `j -> 0` and a sharp cutoff at `j_max` (`0.0082` at `q=1, mu3=0.001`; `0.024` at `q=100, mu3=100`). Global power laws (`gamma = 0.14–0.44`) are strongly rejected (`KS p` down to `2e-311`) because they simultaneously put a spurious `j^(-0.86)` divergence at `j << mu3` and a spurious tail at `j >> mu3`; removing those artifacts raises `f_crit` at `sigma = 1.5` (`0.016 -> 0.020`) and `sigma = 2.0` (`0.0083 -> 0.0124`).
- **Heavy interlopers (`mu3 >= 1`):** Exchange dominates (`p2 <= 0.018` at `q=1`), hardening grows dramatically (`med(E/E_unp) = 13.1, 59.8, 1043` at `mu3=10, 30, 100`), `beta_low` steepens toward `1.1–1.6`, and `f_triple` climbs to `55.6%` (`mu3=100`). Note `arXiv:2404.08416` Eq. (77)'s exponential fit yields much steeper `lambda_fit ~ 11.3–13.5` at `q=1, mu3=0.1, 0.3, 1.0` (`6.23` at `mu3=3`) than `lambda = 2–4`.

![Suite 1 calibrated kernels](file://figures/fig1_suite1_kernels.png)

### 4.2 Suite 2: Early-Halo Perturbation Cross Section & Light-Interloper Threshold

Primary curve (`q=1, j0=0.01, v_inf=0.1`, `N=1500` each; cross sections in units of `pi a0^2`, from `data/kernels_suite2.csv` and `data/halo_threshold_suite2.csv`). Unperturbed slow-receding `outcome==1` trajectories are excluded from `pert_j` and `pert_tau10` unless `|Delta j| >= j0` (or `tau` shift `>= 10x`), `|E_ratio-1| >= 0.2`, swap, or ionization actually occurs.

| `mu3` | `mu3/j0` | `f_res` | `f_badE` | `sigma_pert_j ± SE` | `sigma_tau10 ± SE` | `sigma_strong` | `sigma_Eq49` | `r_tau10/Eq49` | `gamma_close` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.0001 | 0.01 | 0.047 | 0.017 | `0.00 ± 0.00` | `0.00 ± 0.00` | 0.00 | 14.58 | **0.000** | 0.217 |
| 0.0003 | 0.03 | 0.052 | 0.036 | `0.00 ± 0.00` | `18.4 ± 7.9` | 0.00 | 30.34 | **0.607** | 0.217 |
| 0.001 | 0.1 | 0.046 | 0.050 | `4.9 ± 4.9` | `327.1 ± 26.8` | 0.00 | 67.73 | 4.830 | 0.217 |
| 0.003 | 0.3 | 0.053 | 0.055 | `304.3 ± 26.6` | `873.5 ± 43.0` | 0.00 | 141.1 | **6.192** | 0.227 |
| 0.01 | 1.0 | 0.053 | 0.041 | `1070 ± 47` | `1898 ± 76` | 71.75 | 316.3 | 6.001 | 0.274 |
| 0.03 | 3.0 | 0.050 | 0.013 | `1903 ± 72` | `2643 ± 98` | 610.8 | 666.5 | 3.966 | 0.380 |
| 0.1 | 10 | 0.063 | 0.009 | `3303 ± 123` | `3564 ± 130` | 1511 | 1554 | 2.294 | 0.664 |
| 0.5 | 50 | 0.085 | 0.003 | `11705 ± 502` | `13029 ± 544` | 4937 | 5587 | 2.332 | 1.578 |
| 1.0 | 100 | 0.100 | 0.003 | `22008 ± 982` | `24890 ± 1080` | 9350 | 10744 | 2.317 | 2.202 |
| 10 | 1000 | 0.121 | 0.003 | `3.07e5 ± 1.5e4` | `3.39e5 ± 1.6e4` | 1.24e5 | 1.55e5 | 2.180 | 0.904 |
| 100 | 10000 | 0.161 | 0.004 | `6.21e6 ± 3.1e5` | `6.81e6 ± 3.4e5` | 2.37e6 | 3.16e6 | 2.152 | 0.508 |

**Universal threshold scaling (Fig. 2, [fig2_suite2_threshold.png](file://figures/fig2_suite2_threshold.png)):** Across the clean `j0 = 0.01` (`f_badE <= 5.5%`) and `j0 = 0.1` (`f_badE = 0.0%`) curves, `sigma_tau10 = 0` at `mu3/j0 = 0.01` (`0` `tau10` hits in both clean and `badE` rows at `mu3=1e-4, j0=0.01`; `6` in clean and `0` in `badE` at `mu3=3e-4`), rises at `mu3/j0 = 0.03–0.1` (`r_tau10 = 4.83` at `j0=0.01, mu3=0.001`; `4.86` at `j0=0.1, mu3=0.01`), peaks near `mu3/j0 ~ 0.3–1` (`r_tau10 = 5.58–6.19`), and settles to `~2.15–2.33x` Eq. (49) for `mu3 >= 0.1`. The green `j0 = 0.001` curve dips at `mu3 = 0.1–10` due to `rtol=1e-9` periapsis drift (`f_badE = 9.4–41.4%`, Sec. 6), so quantitative threshold claims rest strictly on `j0 = 0.01` and `j0 = 0.1`. Because single-encounter kicks saturate at `Delta j_max ~ O(1) mu3` even for grazing passages `r_p ~ a0`, **`arXiv:2610.28723` Eq. (VII.8) (`t_pert propto m3^(+1/3)`) breaks down below `mu3 ~ 0.03 j0`**.

![Suite 2 early-halo cross section and light-interloper threshold](file://figures/fig2_suite2_threshold.png)

### 4.3 Stage 2: Extended-Mass Merger Rates & Exact `R_E3 = R_E2` Crossover

Selected `z = 0, m_c = 10 Msun` totals (`Gpc^-3 yr^-1`, `N_m = 28` mass grid; primary `R_E3^(cal)` uses measured per-channel empirical `P(j)`; full 19-point `f_PBH` x 8-redshift grid in `data/rates_lognormal.csv` and `data/rates_powerlaw.csv`):

| Spectrum | `f_PBH` | `R_E3^(cal)` | `R_E3` incl. triples | `R_E3` amb. floor | `R_E3^(PL)` | `R_E3^(2404)` | `R_E2` | `R_E3^(cal)/R_E2` | `R_E3^(cal)/2404` |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| LN `sigma=0.05` | 0.1 | 192 | 209 | 192 | 153 | 417 | 223 | 0.862 | **0.461** |
| LN `sigma=0.05` | 1.0 | `1.11e4` | `1.21e4` | `1.11e4` | `1.05e4` | `2.79e4` | `1.06e3` | 10.5 | **0.398** |
| LN `sigma=0.6` | 0.01 | 4.20 | 4.51 | 4.20 | 5.86 | 7.18 | 87.1 | 0.048 | 0.585 |
| LN `sigma=0.6` | 0.1 | 289 | 310 | 289 | 297 | 482 | 217 | 1.33 | 0.600 |
| LN `sigma=0.6` | 1.0 | `1.90e4` | `2.03e4` | `1.90e4` | `1.61e4` | `3.23e4` | `1.04e3` | 18.3 | 0.587 |
| LN `sigma=1.0` | 0.01 | 9.68 | 10.3 | 9.67 | 15.8 | 13.5 | 87.0 | 0.111 | 0.719 |
| LN `sigma=1.0` | 0.1 | 659 | 704 | 651 | 624 | 902 | 221 | 2.98 | 0.731 |
| LN `sigma=1.5` | 0.1 | `2.20e3` | `2.40e3` | `1.69e3` | `1.83e3` | `1.33e4` | 262 | 8.38 | **0.165** |
| LN `sigma=1.5` | 1.0 | `1.16e5` | `1.27e5` | `6.76e4` | `6.41e4` | `8.92e5` | `1.28e3` | 90.2 | **0.130** |
| LN `sigma=2.0` | 0.01 | 102 | 113 | 60.5 | 175 | `2.26e4` | 140 | 0.731 | **0.00451** |
| LN `sigma=2.0` | 0.1 | `5.97e3` | `6.70e3` | `2.80e3` | `5.52e3` | `1.52e6` | 390 | 15.3 | **0.00394** |
| LN `sigma=2.0` | 1.0 | `2.95e5` | `3.35e5` | `9.20e4` | `1.83e5` | `1.02e8` | `1.92e3` | 154 | **0.00290** |
| PL `gamma=-0.5`, Poisson | 0.1 | `1.84e3` | — | `1.75e3` | `1.77e3` | `1.69e4` | `1.10e3` | **1.67** | 0.109 |
| PL `gamma=-0.5`, Dizon `G(q)` | 0.1 | 512 | — | 511 | 504 | `1.69e4` | `3.90e3` | **0.131** | 0.030 |
| PL `gamma=+0.5`, Poisson | 0.1 | `1.08e3` | — | 614 | 775 | `1.12e4` | 70.9 | 15.3 | 0.097 |
| PL `gamma=+0.5`, Dizon `G(q)` | 0.1 | 255 | — | 128 | 117 | `1.12e4` | 639 | 0.400 | 0.023 |

- **Exact `brentq` crossover `f_PBH,crit` (`R_E3 == R_E2` with baseline $R_{\rm E2} = S_{\rm E} S_{\rm L} R_{\rm E2}^{(0)}$ using Eq. 60, from `data/crossover_summary.csv` and `data/crossover_bootstrap.csv`; quoted `boot`/`sys` ranges are at fixed $S_{\rm L}$ and exclude $S_{\rm L}$ uncertainty):**

| `sigma` | `z=0` **cal** (`boot ±1σ` / `tail-CDF sys`) | `S_L` (`z=0`) | `z=0` `cal_pl` | `z=0` `amb` | `z=0` `2404` | `z=10` **cal** (`sys`) | `z=100` **cal** (`boot ±1σ` / `sys`) | `z=100` `cal_pl` | `z=100` `amb` | `z=100` `2404` |
|---:|:---|---:|---:|---:|---:|:---|:---|---:|---:|---:|
| 0.05 | **0.112** (`±0.008` / `0.105–0.114`) | 0.048 | 0.135 | 0.112 | 0.062 | **0.344** (`0.312–0.361`) | `>1.0` (th `0.964`) | `>1.0` | `>1.0` | 0.586 |
| 0.3 | **0.103** (`±0.004` / `0.098–0.103`) | 0.051 | 0.114 | 0.103 | 0.060 | **0.315** (`0.287–0.318`) | **0.994** (`0.879–0.999`) | `>1.0` | 0.994 | 0.572 |
| 0.6 | **0.080** (`±0.0024` / `0.078–0.080`) | 0.063 | 0.076 | 0.080 | 0.054 | **0.244** (`0.232–0.244`) | **0.772** (`±0.022` / `0.715–0.775`) | 0.775 | 0.772 | 0.515 |
| 1.0 | **0.043** (`±0.0009` / `0.043–0.045`) | 0.104 | 0.039 | 0.043 | 0.035 | **0.130** (`0.129–0.131`) | **0.411** (`±0.008` / `0.406–0.413`) | 0.407 | 0.416 | 0.324 |
| 1.5 | **0.020** (`±0.0004` / `0.020–0.021`) | 0.201 | 0.016 | 0.022 | 0.0064 | **0.059** (`0.058–0.062`) | **0.184** (`±0.0035` / `0.183–0.190`) | 0.165 | 0.219 | 0.032 |
| 2.0 | **0.0124** (`±0.0003` / `0.0120–0.0137`) | 0.311 | 0.0083 | 0.018 | `<1e-4` | **0.036** (`0.035–0.040`) | **0.113** (`±0.0030` / `0.111–0.123`) | 0.083 | 0.199 | `<1e-4` |

*(At `z=1`, `cal` crossovers are `0.149, 0.136, 0.106, 0.057, 0.026, 0.0161` for `sigma=0.05..2.0`, with `S_L = 0.052–0.344`; at `z=100`, `S_L = 0.090, 0.111, 0.191, 0.395, 0.626` for `sigma=0.3..2.0`. Including unresolved triples shifts `z=0` `cal` down by `5–7%` to `0.105, 0.097, 0.076, 0.041, 0.019, 0.0116`.)*

- **Ablation of the two numerical/modeling fixes:**
  1. *Root-finding alone (`cal_pl` vs coarse 7-point log-linear interpolation):* Crossing the `S_E`/`S_L` curvature near `f_PBH ~ sigma_M = 0.006` caused coarse interpolation across `[1e-3, 1e-2]` and `[0.03, 0.1]` to underestimate `f_crit` at `sigma = 2.0` (`0.0069 -> 0.0083` at `z=0`, where `R_E3/R_E2 = 0.803` at `0.0069`; `0.064 -> 0.083` at `z=100`) and slightly shift `sigma = 0.05` (`0.136 -> 0.135`) and `sigma = 0.6` (`0.078 -> 0.076`).
  2. *Empirical per-channel `P(j)` (`cal` vs `cal_pl`):* Replacing the rejected global power law shifts `z=0` `f_crit` down at narrow width (`0.135 -> 0.112` at `sigma=0.05`, because the measured small-`j` density near `j_min ~ 0.019` exceeds the global power-law fit) and up at broad width (`0.016 -> 0.020` at `sigma=1.5`; `0.0083 -> 0.0124` at `sigma=2.0`, because removing the spurious global power-law tail at `j >> mu3` and `j << mu3` reduces `R_E3` near crossover). Pooled-channel empirical `P(j)` reproduces the rough pooled shifts (`0.098–0.108` at `sigma=0.05`, `0.019–0.020` at `sigma=1.5`, `0.0115–0.0130` at `sigma=2.0`).
  3. *Robustness of the empirical `P(j)` integration:* Across `z=0`, varying the splice anchor `p_lo in {0.02, 0.05, 0.10}`, switching bin densities from linear-uniform to log-uniform, and replacing the 7-quantile energy quadrature with 19-quantile per-channel `E_ratio` shift `f_crit` by `<1.8%` at `sigma=0.05` (`0.111–0.114`) and `<0.6%` for `sigma >= 0.6`. Direct joint `(r_i, j_i)` vs shuffled-independent expectation checks at representative `(q, mu3)` grid points give `J/I = 0.90–1.20` (`<= ~6%` on `f_crit`).
- **Effective time-evolution slope & `f_PBH`-scaling:** Under empirical `P(j)`, `d ln R_E3^(cal) / d ln t` (`f_PBH = 0.1, z = 0 -> 10`) stays near `-0.856` (`sigma=0.05`), `-0.856` (`0.6`), `-0.858` (`1.0`), `-0.868` (`1.5`), and `-0.879` (`2.0`) (`z = 10 -> 100` within `0.008`), instead of artificially steepening to `-0.940` under the rejected global power-law fit. Likewise `R_E3^(cal)/R_E3^(2404)` varies much more weakly with `f_PBH` (Fig. 3 right).
- **Differential maps (Fig. 3, Fig. 4, Fig. 5):** At `f_PBH = 0.1, z = 0` (solid black contour in Fig. 4, with $S_{\rm L}$ Eq. 60), `R_E3^(cal)` dominates over `R_E2` in the heavy corner (log-interpolated equal-mass diagonal crossing `m1 = m2` at `7.22 Msun` for `sigma=0.6`, `0.83 Msun` for `sigma=1.5`, and `0.70 Msun` for power-law `gamma_PL = -0.5`; rising along the asymmetric axes to `~18 Msun`, `~4.5 Msun`, and `~2 Msun`). Switching $S_{\rm L}$ off (`S_L = 1`, dashed black contour in Fig. 4) shifts the equal-mass crossing outward to `17.2 Msun` (`sigma=0.6`), `3.52 Msun` (`sigma=1.5`), and `1.72 Msun` (`gamma_PL = -0.5`), showing that $R_{\rm E3}^{(\rm cal)}$ still exceeds $R_{\rm E2}^{(S_{\rm L}=1)}$ in the high-mass tail (`10.8%`, `76.9%`, and `55.8%` of total $R_{\rm E3}^{(\rm cal)}$ lies in pixels with $R_{\rm E3}^{(\rm cal)} > R_{\rm E2}^{(S_{\rm L}=1)}$; `data/sl_sensitivity.json`) because $S_{\rm E} \propto \exp(-\bar{N}(y))$ exponentially suppresses heavy pairs in $R_{\rm E2}$. White region at `m > 2e3 Msun` in Fig. 4 middle reflects floating-point underflow of `R_E2 propto exp(-Nbar)`.

![Total R_E3 crossover and ratio to 2404.08416](file://figures/fig3_rates_crossover.png)
![Component-mass crossover map at z=0](file://figures/fig4_diff_m1_m2_map.png)
![Empirical P(j) vs power-law fit and crossover shift](file://figures/fig5_empirical_pj.png)

### 4.4 Sensitivity of `R_E3 = R_E2` Crossovers to Late-Halo Suppression $S_{\rm L}$

Because the quoted bootstrap + tail/CDF error bars in Sec. 4.3 hold $S_{\rm L}$ fixed at `arXiv:2404.08416` Eq. (60), we directly quantify how strongly the crossovers depend on $S_{\rm L}$ (`data/crossover_summary.csv`, `data/sl_sensitivity.json`, Fig. 6):

| `sigma` | `z=0` Baseline (`S_L` Eq. 60) | `S_L` at root | `0.5x–2x S_L` band | Isolated halos only (`S_L_nosub`) | Partial `S_L` on `mu3 < 0.1` in `R_E3` | Halo-therm. `R_E3` (`1-S_L -> F=j^2`) | `S_L = 1` (off for `R_E2` / both) | `R_E3/R_E2^(no SL)` at `f = 1` | `z=100` `S_L_nosub` / `S_L = 1` |
|---:|---:|---:|:---|---:|---:|---:|---:|---:|:---|
| 0.05 | **0.112** | 0.048 | `0.066–0.198` | `0.297` (`S_L=0.073`) | `0.112` | `0.497` | **`>1.0`** | `0.105` | `>1.0` / `>1.0` |
| 0.30 | **0.103** | 0.051 | `0.061–0.180` | `0.247` (`S_L=0.076`) | `0.103` | `0.461` | **`>1.0`** | `0.131` | `>1.0` / `>1.0` |
| 0.60 | **0.080** | 0.063 | `0.048–0.139` | `0.163` (`S_L=0.087`) | `0.086` | `0.437` | **`>1.0`** | `0.183` | `>1.0` / `>1.0` |
| 1.00 | **0.043** | 0.104 | `0.027–0.073` | `0.068` (`S_L=0.131`) | `0.074` | `0.379` | **`>1.0`** | `0.379` | `0.990` / `>1.0` |
| 1.50 | **0.020** | 0.201 | `0.013–0.033` | `0.027` (`S_L=0.238`) | `0.052` | `0.247` | **`>1.0`** | `0.903` | `0.283` / `>1.0` |
| 2.00 | **0.0124** | 0.311 | `0.0078–0.020` | `0.0159` (`S_L=0.356`) | `0.039` | `0.120` | **`0.198`** (`39.1%` cl.) | `1.537` | `0.150` / **`0.426`** |

Key takeaways from this sensitivity audit (Fig. 6, [fig6_SL_sensitivity.png](file://figures/fig6_SL_sensitivity.png)):
1. **Dominance of $S_{\rm L}$ over Suite-1 statistical/tail errors (two-sided extended-mass uncertainty):** Even a factor-of-2 variation in $S_{\rm L}$ shifts `f_PBH,crit` by `~1.6–1.8x` (roughly an order of magnitude larger than the `±3–9%` bootstrap + tail/CDF ranges). Simply removing subhalos from $S_{\rm L}$ while keeping isolated-halo disruption (`arXiv:2404.08416` Eqs. 52, 55–59, no subhalos) raises `f_crit` at `z = 0` by `2.6x` at `sigma = 0.05` (`0.112 -> 0.297`), `2.0x` at `sigma = 0.6` (`0.080 -> 0.163`), and `1.3x` at `sigma = 2.0` (`0.0124 -> 0.0159`), and eliminates the `z = 10` crossover for `sigma <= 0.3` and `z = 100` crossover for `sigma <= 0.6`. Conversely, in broad mass spectra, accelerated multi-mass two-body relaxation and Spitzer mass segregation (`t_r -> t_r / kappa` with conservative cap `kappa = min(10, <m^2>/<m>^2)` in `extended_mass_spitzer_SL_z0`, `data/sl_sensitivity.json`) pushes $S_{\rm L}$ *downward*, lowering `z = 0` `f_crit` at `sigma = 0.6, 1.0, 1.5, 2.0` to `0.073, 0.033, 0.0112`, and `0.0067` (uncapped `<m^2>/<m>^2`: `0.0042` at `sigma = 2.0`; and even without subhalos, `0.143, 0.050, 0.0146, 0.0085`). Thus extended-mass halo physics can push $S_{\rm L}$ in either direction relative to the narrow-mass Eq. (60) baseline.
2. **Switching $S_{\rm L}$ completely off (`S_L = 1` for $R_{\rm E2}$, or equivalently applying the same $S_{\rm L}$ to both channels):** Eliminates any `z = 0` total-rate crossover for `f_PBH <= 1` across `sigma = 0.05, 0.3, 0.6, 1.0`, and `1.5` (reaching `R_E3^(cal)/R_E2^(no SL) = 0.105–0.903` at `f_PBH = 1`), and moves `sigma = 2.0` by `16x` from `0.0124` to `0.198` (`0.1977`; `39.1%` clamped, `21.8%` from `q > 100` and `25.7%` from `mu3 < 10^-3`). At `z = 1, 10, 100`, only `sigma = 2.0` crosses below `f_PBH = 1` (`0.217, 0.285, 0.426`). Across peak masses `m_c in {1, 10, 30, 100} Msun` (`data/sl_sensitivity.json`), baseline `z = 0` crossovers scale gently as `~ m_c^(-0.11)` (`0.145, 0.112, 0.100, 0.088` at `sigma = 0.05`; `0.0151, 0.0124, 0.0112, 0.0101` at `sigma = 2.0`), while with `S_L = 1` no crossover occurs for `sigma <= 1.0` anywhere in `[1, 100] Msun` (`sigma = 1.5` crosses only at heavy `m_c = 100 Msun`, `0.613`; `sigma = 2.0` at `0.453, 0.198, 0.136, 0.091`). (Notably, even the uncalibrated `arXiv:2404.08416` Eq. 83/84 analytic benchmark with `gamma = 1, K = 4` has no `z = 0` crossover for `f_PBH <= 1` when `S_L = 1` across `sigma <= 1.0`, reaching `R_E3^(2404)/R_E2^(no SL) = 0.265–0.567` at `f_PBH = 1`: in the `arXiv:2404.08416` framework, total-rate dominance of `R_E3` over `R_E2` for narrow-to-moderate spectra relies directly on `S_L` suppressing `R_E2`.)
3. **Maximal core-collapse resonant thermalization (`cal_halo_therm`) vs partial $S_{\rm L}$ on `mu3 < 0.1`:** If all `(1 - S_L)` halo-processed $R_{\rm E3}$ binaries undergo strong 3D resonant encounters (`r_p <= 2 a_0`) that globally thermalize `P(j)` to $F(j) = j^2$ with our measured `1.164x` hardening (`R_E3 = S_L R_E3^(cal) + (1 - S_L) R_E3^(glob-therm)`), `R_E3` is still not destroyed like `R_E2` and crosses below `f_PBH = 1` at every width (`0.497, 0.461, 0.437, 0.379, 0.247, 0.120` at `z = 0`, reaching `R_E3/R_E2 = 2.94–6.27` at `f_PBH = 1`; without hardening: `0.550–0.125`). Applying $S_{\rm L}$ selectively only to weakly perturbed `mu3 < 0.1` triplets in $R_{\rm E3}$ leaves `sigma <= 0.3` unaffected (`0.112, 0.103`), shifts `sigma = 0.6` slightly (`0.080 -> 0.086`), and increases `sigma = 1.0, 1.5, 2.0` to `0.074, 0.052`, and `0.039`.
4. **Power-law spectra (`q_max = 10^3, m_c = 10 Msun, z = 0`; `data/rates_powerlaw.csv`, `data/sl_sensitivity.json`):** For Poisson `gamma_PL = -0.5`, `f_crit` moves from `0.066` (`S_L = 0.073`, Eq. 60) to `0.126` (`S_L_nosub`) and `>1.0` (`S_L = 1`, where `R_E3/R_E2^(no SL) = 0.088` at `f = 0.1` and `0.210` at `f = 1.0`); with Dizon `G(q)` it moves from `0.606` to `>1.0` (both `S_L_nosub` and `S_L = 1`). For the heavier-weighted Poisson `gamma_PL = +0.5`, `f_crit` moves from `0.0118` (`S_L = 0.324`) to `0.0152` (`S_L_nosub`) and **`0.215`** (`S_L = 1`, where `R_E3/R_E2^(no SL) = 0.802` at `f = 0.1` and `1.37` at `f = 1.0`; Dizon `G(q)` moves from `0.313` to `>1.0`).

![Sensitivity of R_E3 = R_E2 crossover to late-halo suppression S_L](file://figures/fig6_SL_sensitivity.png)

---

## 5. Convergence & Systematic Checks

Full CSVs: `data/convergence_suite1.csv`, `data/convergence_suite2.csv`, `data/convergence_stage2.csv`, `data/crossover_bootstrap.csv`.

### 5.1 Suite 1 (`q=1, mu3=0.5, yt in [1.5, 4.0]`)
- **`rtol = 1e-8 / 1e-9 / 1e-10` (`N=2000`):** `gamma = 1.108 / 1.078 / 1.129` (all within `1.4 sigma`, SE `0.025–0.028`); `p_ej2 = 0.281 / 0.291 / 0.282`; `med_dE_post = 5.5e-10 / 1.5e-10 / 5.6e-11`.
- **`s_off_mult = 5 / 10 / 20` (`N=1500`):** `gamma = 1.069 / 1.090 / 1.091`; `p_ej2 = 0.291 / 0.303 / 0.305`; `f_badE` drops `7.1% -> 3.7% -> 1.4%`.
- **`eps_hop = 0 / 1e-5 / 1e-6 / 1e-7` (`N=1000`):** `gamma = 1.512 (f_esc=0.454, stalled) / 1.084 / 1.108 / 1.086`; `f_esc = 0.900 / 0.886 / 0.892` (converged for all `eps_hop <= 1e-5`).
- **`N = 500 / 1000 / 2000 / 4000`:** `gamma = 1.108±0.053 / 0.996±0.033 / 1.011±0.024 / 1.037±0.017`; `f_esc = 0.882 / 0.891 / 0.882 / 0.884`.
- **`RD+MD` transition `delta12 = a_eq/a_12 = 10 / 100 / 1000 / 10000` (`N=1500`):** `gamma = 1.043 / 1.101 / 1.047 / 1.051`; `f_badE = 0.0%` at `delta12=10, 1000, 10000` (`p95 dE_post = 1.4e-8 / 1.3e-8 / 1.4e-8 / 7.4e-9`).
- **Heavy-interloper integration time `mu3=100, max_t_mult = 200 -> 1000` (`N=1000`):** `f_esc = 0.414 -> 0.454`, `f_triple = 0.560 -> 0.516`, `gamma = 0.783 -> 0.820`.

### 5.2 Suite 2 (`q=1, mu3=0.5, j0=0.01, v_inf=0.1`)
- **`rtol = 1e-8 / 1e-9 / 1e-10` (`N=1500`):** `sigma_pert_j = 11360±515 / 12136±527 / 12385±536`; `gamma_close = 1.579 / 1.554 / 1.554`; `med_dE_err = 4.0e-6 / 2.2e-7 / 9.0e-9`; `f_badE = 4.9% / 0.8% / 0.0%`.
- **`eps_hop = 0 / 1e-5 / 1e-6 / 1e-7` (`N=1000`):** `sigma_pert_j = 11491 / 11449 / 11503 / 11503` (`<0.5%` spread).
- **`max_t_mult = 200 / 500 / 1500` (`N=1500`):** `sigma_pert_j = 12413` identical; `sigma_tau10 = 13321` identical; `f_res = 14.3% -> 8.1% -> 5.1%`.
- **Sampling mode (`rp_mode=0` log-`r_p` vs `rp_mode=1` uniform-`b^2`):** `sigma_pert_j = 12413 ± 532` vs `12659 ± 119` (`0.45 sigma` agreement).
- **`N = 500 / 1000 / 2000 / 4000`:** `sigma_pert_j = 13083±903 / 12593±616 / 11887±419 / 12076±309`.

### 5.3 Stage-2 Mass-Grid Quadrature (`f_PBH=0.1, z=0`, prod uses `N_m = 28`, empirical `P(j)`)
- **LN `sigma=0.6`, `N_m = 16 / 24 / 28 / 36 / 48`:** `R_E3^(cal) = 289.33 / 288.78 / 288.63 / 288.48 / 288.41` (`<0.1%` for `N_m >= 24`).
- **LN `sigma=1.5`, `N_m = 16 / 24 / 28 / 36 / 48`:** `R_E3^(cal) = 2225.4 / 2193.1 / 2196.7 / 2190.1 / 2188.8` (`<0.4%` for `N_m >= 24`).
- **PL `gamma=-0.5`, `N_m = 16 / 24 / 28 / 36 / 48`:** `R_E3^(cal) = 1906.7 / 1849.0 / 1835.1 / 1822.3 / 1813.0` (`1.2%` shift from `28 -> 48`).

---

## 6. Weakest Steps & Honest Caveats

1. **Strong sensitivity to late-halo suppression $S_{\rm L}$ (excluded from quoted crossover error bars) and mean-mass $S_{\rm E}$:** The baseline `R_E2 = S_E * S_L * R_E2^(0)` applies the narrow-mass subhalo-dominated `S_L` of `arXiv:2404.08416` Eq. (60) (`0.048–0.311` at our `z = 0` roots) to `R_E2` but not to `R_E3`. Our quoted `±3–9%` bootstrap + tail/CDF ranges hold $S_{\rm L}$ fixed and **do not include its large systematic uncertainty** (Sec. 2.4, Sec. 4.4, Fig. 6): omitting subhalos (`S_L_nosub`) raises `z = 0` `f_crit` by `1.3–2.6x` (`0.297` at `sigma = 0.05` to `0.0159` at `sigma = 2.0`), applying `S_L` selectively to weakly perturbed `mu3 < 0.1` triplets in `R_E3` raises `sigma = 1.5–2.0` to `0.052–0.039`, maximal strong-encounter core-collapse thermalization of the `(1 - S_L)` halo-processed `R_E3` fraction to `F(j) = j^2` yields `0.497` (`sigma = 0.05`) to `0.120` (`sigma = 2.0`), and switching `S_L` off for `R_E2` (`S_L = 1`) eliminates any `z = 0` total-rate crossover for `f_PBH <= 1` at `sigma <= 1.5` and moves `sigma = 2.0` from `0.0124` to `0.198`. In addition, `S_E` (`arXiv:2404.08416` Eq. 41) uses the average-mass nearest-neighbor count `Nbar(y) propto M/<m>`, which can overestimate disruption of heavy pairs by very light PBHs in broad spectra (`arXiv:2404.08416` Sec. 2.1).
2. **No GW radiation reaction / PN loss during close passages:** In Suite 1, `f(r_min < 10^-4 a_12)` reaches `0.83–1.00` for light and very heavy interlopers. Some close passages in physical units (`m <= 10 Msun`) would undergo prompt GW capture rather than pure Newtonian ejection.
3. **Unresolved long-lived triples & energy-tolerance tails:**
   - Suite 1: `f_triple` reaches `47–58%` at `mu3=100` (bracketed by `R_E3_cal_incl_triples`, shifting `z=0` `f_crit` downward by `5–7%`). Also `f_badE` is `0.000–0.062` (highest at `q=1, mu3=3`).
   - Suite 2: `f_badE` is small on the primary `(q=1, j0=0.01, v=0.1)` curve (`0.002–0.055`, peak at `mu3=0.003`; verified `0` `tau10` hits in `badE` at `mu3=1e-4, 3e-4`) and `0.000` at `j0=0.1`, **but reaches `0.094–0.414` at `j0=0.001` and `0.702` at `(q=100, mu3=100, j0=0.01, v=0.1)`** (steps `>= 80000: 0`, `dL_err > 1e-4: 0` in both): (a) at `j0=0.001`, `rtol=1e-9` suffers periapsis energy drift at `e=0.9999995` (`r_peri=5e-7`, `dE_err med=0.539, max=377.2` at `mu3=0.1`), biasing `ratio_tau10_to_eq49` downward; (b) at `(q=100, mu3=100, j0=0.01, v=0.1)`, catastrophic `E0` cancellation (`E0 = +4.90e-5`) biases `ratio_tau10_to_eq49 = 0.363`. Both corners are biased/unreliable and excluded from quantitative threshold claims.
4. **Isolated-triplet approximation (no ambient 4th-body tide or cumulative diffusive kicks):** Stage 2 brackets the early ambient-tide cutoff via `R_E3_ambient_floor` (shifts `f_crit` at `sigma=2.0, z=0` from `0.0124 -> 0.0182`, and `z=100` from `0.113 -> 0.199`), and Suite 2 tests *single* encounters only (cumulative `N >> 1` diffusive kicks in halos scale as `<(Delta j)^2> propto rho_PBH mu3 -> 0` as `mu3 -> 0` and require Fokker–Planck modeling).
5. **Residual small-`j` tail and factorized `(r, j)` approximation:** While the KS-rejected global power-law `P(j)` has been replaced with the measured per-channel empirical CDF, rates at `f_PBH << f_crit` (especially for narrow spectra where `j_min << j_q05`) remain sensitive to the unmeasured `j -> 0` tail exponent `beta_low` (visible as the low-`f` shaded band in Fig. 3). Near crossover (at fixed `S_L`), the flat-to-thermal bracket (`beta in [1, 2]`), splice-anchor checks (`p_lo in {0.02, 0.05, 0.10}`), 19-quantile per-channel energy quadrature, and 50-replicate Suite-1 bootstrap constrain `f_crit` to `±3–9%` (Table in Sec. 4.3). Residual `(r, j)` correlation and top-5% energy-tail weight checked on raw pairs shift point expectations by `<= 10–20%` (`<= 6%` on `f_crit`).
6. **Mass-grid clamping beyond `mu3 in [1e-3, 100]` or `q > 100`:** Masked-cache audits (`data/benchmark_2404.json`) measure the exact fraction of empirical-`P(j)` `R_E3^(cal)` from clamped triplets at `z = 0`: **`lognormal sigma=0.6 (f=0.1)`: `0.00%`**; **`sigma=1.5 (f=0.1)`: `10.36%`** (`q>100: 6.80%, mu3<1e-3: 4.43%, mu3>100: 0.00%`); **`sigma=2.0 (f=0.1)`: `39.88%`** (`q>100: 21.29%, mu3<1e-3: 26.44%`), **`41.93%` at `f=0.0123`** (`q>100: 19.31%, mu3<1e-3: 28.91%`, qualifying the baseline `sigma=2.0` crossover), and **`39.11%` at `f=0.1977`** (`q>100: 21.82%, mu3<1e-3: 25.71%`, qualifying the `S_L=1` crossover); and **`powerlaw gamma_PL=-0.5 (f=0.1)`: `7.60%`** (`q>100: 7.60%, mu3<1e-3: 0.10%`). In addition, `q > 1` rows start at `mu3 = 0.01` and clamp to `mu3 = 0.01` below that edge, and Dizon `G(q) = q^(-6/5)` applied to triplets extends beyond pair-neighbor `N(y, q)`.

---

## 7. Reproduction Commands

- **Recompute all Stage-2 tables, crossovers, and figures from `data/kernels_suite{1,2}.json`:**
  ```bash
  python3 src/merger_rate.py --data-dir data
  python3 src/make_plots.py --data-dir data --fig-dir figures
  ```
- **Full from-scratch rebuild (compile C++ integrator, run self-tests, Suite 1, Suite 2, convergence sweeps, kernel analysis, Stage-2 rates, bootstrap, and plots):**
  ```bash
  bash run_sim_grid.sh /path/to/scratch_dir
  python3 src/summarize_conv.py --conv-dir /path/to/scratch_dir/conv --out-dir data
  python3 src/halo_replenish_test.py --run-sim --bin ./pbh_3body --raw-dir /path/to/scratch_dir/halo_replenish --s1-json data/kernels_suite1.json --out-json data/halo_replenish_test.json
  python3 src/merger_rate.py --data-dir data
  python3 src/bootstrap_crossover.py --s1-dir /path/to/scratch_dir/raw_s1 --out-csv data/crossover_bootstrap.csv
  python3 src/make_plots.py --data-dir data --fig-dir figures
  ```

See [data/README.md](file://data/README.md) for schema details.

---

## 8. References

1. Vaskonen, V. & Veermäe, H. (2020), *Phys. Rev. D* 101, 043015 — `https://arxiv.org/html/1908.09752`
2. Hütsi, G., Raidal, M., Vaskonen, V. & Veermäe, H. (2021), *JCAP* 03 (2021) 068 — `https://arxiv.org/html/2012.02786`
3. Raidal, M., Vaskonen, V. & Veermäe, H. (2024 v2; Springer 2025) — `https://arxiv.org/html/2404.08416`
4. Bagui, E. et al. / LISA Cosmology WG (2025), *Living Rev. Rel.* 28, 1 — `https://arxiv.org/html/2310.19857` (Sec. 4.1.4)
5. Dizon, P. (2025 v4), *Phys. Rev. D* (`10.1103/cwsc-p4v8`) — `https://arxiv.org/html/2506.06648`
6. Stasenko, V. (2025 v3), *Phys. Dark Univ.* 50, 102138 — `https://arxiv.org/html/2506.11290`
7. Aljaf, M. & Cholis, I. (2026), *Phys. Rev. D* 113, 123001 (`10.1103/qkjt-sytc`) — `https://arxiv.org/html/2512.12227` (Zenodo `10.5281/zenodo.17918405` API metadata only; downloads returned HTTP 403)
8. Kasai, K., Kawasaki, M., Murai, K. & Neda, H. (2026) — `https://arxiv.org/html/2604.19316`
9. Andrés-Carcasona, M., Iovino, A. J., Vallejo-Pagès, V., Vaskonen, V., Veermäe, H. et al. (2026 v2) — `https://arxiv.org/html/2605.15749` (App. A)
10. Aljaf, M. & Cholis, I. (2026) — `https://arxiv.org/html/2607.23892`
11. Barceló-Sastre, D. & García-Bellido, J. (2026 v2) — `https://arxiv.org/html/2609.01331`
12. Carr, B., Clesse, S., García-Bellido, J., Hawkins, M. & Kühnel, F. (2026) — `https://arxiv.org/html/2610.28723` (Sec. VII.1, Eq. VII.8)
