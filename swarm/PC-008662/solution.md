# PC-008662: When Weld Flaws Make Fatigue Crack Initiation Negligible

**Date:** 2026-12-25  
**Scope / Candidate verdict:** `result` (pending independent verification; `result.json` intentionally omitted until verified).  
**Exact scope:** Dry, linear-elastic (plus residual-stress $R_{\text{eff}}$ and growth-law sensitivity brackets), Mode-I fatigue crack growth of structural steel fillet-welded non-load-carrying transverse attachments ($T = 10\text{--}25\,\text{mm}$, flank angle $\theta \in [20^\circ, 60^\circ]$, toe radius $\rho \in [0, 2.0]\,\text{mm}$, plus flat-plate limit $\theta=0^\circ$), crack-like flaws $a_i \ge a_1$ (with explicit discussion of the sub-microstructural nucleation regime $a_i < a_1$), constant-amplitude (CA) and 3-parameter Weibull variable-amplitude (VA) spectra (Leonetti et al. 2024 bridge Locations B & C, plus shape sweep $\beta_w \in [1.0, 3.0]$). All citations below were opened and read directly during this study.

---

## 1. Executive Answer

Let $a_t$ be the crack depth at which the chosen long-crack growth law is first applied, $a_i$ the initial crack-like flaw depth at the weld toe ($a_i \ge a_1$, where $a_1$ is the microstructural-to-physically short-crack transition length; baseline $a_1 = 0.022\,\text{mm}$ from Tanaka & Akiniwa 2024 Table 2), and $a_f$ the failure depth. Define the pre-$a_t$ life fraction
$$f(a_i, a_t) \;\equiv\; \frac{N(a_i \to a_t)}{N(a_i \to a_t) + N(a_t \to a_f)},$$
and define the **critical flaw depth** $a_i^\star(\varepsilon)$ as the smallest $a_i \in [a_1, a_t]$ such that $f(a_i, a_t) \le \varepsilon$ for all $a_i \ge a_i^\star(\varepsilon)$ (and $r^\star(\varepsilon) \equiv a_i^\star(\varepsilon)/a_t$).

For as-welded structural steel ($m = 3.0$, $C = 1.0\times 10^{-8}\,\text{mm/cycle}\cdot(\text{MPa}\sqrt{\text{m}})^{-3}$, $R_{\text{eff}} = 0.5$, $\Delta K_{\text{th,lc}} = 3.2\,\text{MPa}\sqrt{\text{m}}$, $\Delta K_{\text{eff,th}} = 3.0\,\text{MPa}\sqrt{\text{m}}$):

1. **A growth-only calculation ($f \le 5\%$) requires a flaw already comparable to $a_t$, NOT a tiny fraction of $a_t$:**
   - On a **flat plate** ($\theta = 0^\circ$), pure Paris ($m=3$, $a_t \ll a_f$) forces $r^\star(5\%) \to (1 - 0.05)^2 = \mathbf{0.9025}$ (exact FEM: `0.917` at $a_t/a_f = 0.02$; Tanaka–Akiniwa R-curve: `0.940`).
   - At a **25 mm fillet-weld toe** ($\theta = 45^\circ$, $a_t = 0.2\,\text{mm}$, $\Delta\sigma = 150\,\text{MPa}$, CA, Tanaka–Akiniwa R-curve), $r^\star(5\%)$ drops to **`0.660` ($\rho = 0$)**, **`0.666` ($\rho = 0.05\,\text{mm}$)**, **`0.680` ($\rho = 0.15\,\text{mm}$)**, **`0.732` ($\rho = 0.50\,\text{mm}$)**, **`0.784` ($\rho = 1.0\,\text{mm}$)**, and **`0.835` ($\rho = 2.0\,\text{mm}$)** (i.e., $a_i^\star = 0.132\text{--}0.167\,\text{mm}$). For $\varepsilon = 10\%$ ($20\%$), $r^\star$ drops to `0.374–0.694` (`0.110–0.473`, with `0.110 = a_1/a_t` meaning *all* crack-like flaws $a_i \ge 0.022\,\text{mm}$ stay below 20% at $\rho \le 0.05\,\text{mm}$).
   - **No fixed millimeter rule works:** At $\theta = 45^\circ, \rho = 0.50\,\text{mm}$, CA 150 MPa, $a_i^\star(5\%)$ increases from `0.037 mm` ($a_t=0.05$) to `0.072 mm` ($a_t=0.1$), `0.146 mm` ($a_t=0.2$), `0.404 mm` ($a_t=0.5$), and `0.872 mm` ($a_t=1.0\,\text{mm}$). The ratio $r^\star(a_t)$ is **non-monotonic**, dipping to a minimum `0.718` near $a_t \approx 0.10\,\text{mm}$ ($a_t/\rho \approx 0.2$).
2. **Exact Williams phase boundary controls the notch effect (Theorem 2):** The short-crack Paris integral converges as $a_i \to 0^+$ iff $p \equiv m(\lambda_1(\theta) - \tfrac{1}{2}) < 1$, defining an exact critical flank angle **$\theta_c(m = 3.0) = 18.047^\circ$** ($\lambda_c = 5/6$, opening angle $\pi - \theta_c = 161.953^\circ$, material solid angle $\omega_c = \pi + \theta_c = 198.047^\circ$). Almost every real fillet weld ($\theta = 30^\circ\text{--}60^\circ$) sits in the integrable regime $p < 1$ (`p = 0.756, 0.521, 0.347`), explaining why weld toes substantially reduce $r^\star(5\%)$ below the flat-plate limit while finite $\rho > 0$ restores $p_{\text{eff}} = m/2 > 1$ for $a \ll \rho$.
3. **Two-sided VA vs. CA spectrum crossover (Theorem 3):** At high stress ($\Delta\sigma_{\text{eq},m} \gtrsim 150\,\text{MPa}$ for $R_{\text{eff}} = 0.5$), spectrum shape cancels and $r^\star_{\text{VA}} \to r^\star_{\text{CA}}$ (`0.727` at 250 MPa across all six spectra). Near threshold, a heavy-tailed Weibull spectrum (Leonetti 2024 bridge Locations B & C) **either** *lowers* $r^\star$ below CA when CA arrests ($r^\star_{\text{CA}} = 1.000$ vs. `0.822–0.899` for VA at $30\text{--}45\,\text{MPa}$, $R_{\text{eff}}=0.5$; and `1.000` vs. `0.612–0.677` at $R=-1$, $60\text{--}100\,\text{MPa}$), **or** *raises* $r^\star$ above CA just above the CA threshold (e.g., stress-relieved $R=-1$ Klesnil–Lukáš at `150 MPa`: `0.705` Loc B vs. `0.662` CA; step-threshold at `60 MPa`, $R_{\text{eff}}=0.5$: `0.749` Loc B vs. `0.725` CA).
4. **Short-crack model spread is dramatic for *predicting* $f$ at small $a_i$, modest for $a_i^\star(5\%)$:** Near threshold (`80 MPa`, $a_t = 0.2\,\text{mm}$), Tanaka–Akiniwa predicts a sharp arrest cliff at $a_i/a_t \approx 0.23$ (`f = 1.0`), whereas El Haddad, Chapetti, and pure Paris smoothly give `f ≈ 0.20`; yet all four converge to $r^\star(5\%) \approx 0.77\text{--}0.80$.
5. **Sub-microstructural flaws ($a_i < a_1$):** Even *without* Stage-I slip-band nucleation ($N_{\text{nuc}} = 0$), growing from $a_1 = 0.022\,\text{mm}$ to $a_t = 0.2\text{--}0.5\,\text{mm}$ already consumes **`24–55%`** of life at CA 150 MPa (`T25_th45_r0.50`) and **`38.2%`** on Leonetti's S690QL detail (`T10_th45_r0.15`, CA 130 MPa, vs. **`~36%` measured by ACPD** on `TA-690-07`).

---

## 2. Exact Mathematical Theorems & Analytical Limits

### 2.1 Theorem 1 — Monotonicity and Uniqueness of $a_i^\star(\varepsilon)$
Consider any strictly positive growth law $da/dN = v(a, \Delta a; \mathcal{S}) > 0$ on $[a_1, a_f]$ with $\Delta a = a - a_i$ such that $\partial v / \partial(\Delta a) \le 0$ (which covers pure Paris, El Haddad, Chapetti with $\partial v/\partial(\Delta a) = 0$, and Tanaka–Akiniwa Eq. (9)/(14) where $\Delta K_{\text{op,th}}(\Delta a)$ is strictly increasing in $\Delta a$). Raising $a_i$ from $a_i^{(1)}$ to $a_i^{(2)} > a_i^{(1)}$ strictly shrinks the integration domain $[a_i, a_t]$ and satisfies $\Delta a^{(2)} < \Delta a^{(1)}$ pointwise on $[a_i^{(2)}, a_f]$, so $v(a, \Delta a^{(2)}) \ge v(a, \Delta a^{(1)})$ everywhere. Therefore:
- $N_{\text{pre}}(a_i) = \int_{a_i}^{a_t} v^{-1}(a, a-a_i)\,da$ is strictly decreasing in $a_i$, and $N_{\text{post}}(a_i) = \int_{a_t}^{a_f} v^{-1}(a, a-a_i)\,da$ is non-increasing in $a_i$.
- For all models with $\partial v/\partial(\Delta a) = 0$ (pure Paris, El Haddad, Chapetti), $N_{\text{post}}$ is independent of $a_i$, so $f(a_i, a_t)$ is **unconditionally strictly decreasing** on $[a_1, a_t]$ with $f(a_t, a_t) = 0$, guaranteeing a **unique** $a_i^\star(\varepsilon) \in (a_1, a_t)$ whenever $f(a_1, a_t) > \varepsilon$.
- For Tanaka–Akiniwa ($\Delta K_{\text{th}}(\Delta a)$ increasing in $\Delta a$), $N_{\text{post}}(a_i)$ also decreases weakly with $a_i$ (smaller $\Delta a$ yields lower residual closure at $a_t$). Strict monotonicity of $f = N_{\text{pre}}/(N_{\text{pre}} + N_{\text{post}})$ holds whenever $N_{\text{pre}}'/N_{\text{pre}} < N_{\text{post}}'/N_{\text{post}}$; empirically, zero non-monotone steps occur in the live $f < 1$ regime across all 456 design-map configurations and independent stress tests (40-point scans across $\Delta\sigma = 120, 150, 250\,\text{MPa}$, $\Delta K_{\text{th,lc}} = 3.2, 12.94\,\text{MPa}\sqrt{\text{m}}$, and $a_t = 0.2, 0.5\,\text{mm}$). We solve $f(a_i^\star) = \varepsilon$ by log-bisection (28 iterations, relative bracket $< 4\times 10^{-9}$).

### 2.2 Theorem 2 — Williams Critical Flank Angle & Two-Zone Matched Scaling
For a sharp Mode-I V-notch with weld flank angle $\theta$ (material solid angle $\omega = \pi + \theta$, notch opening angle $\pi - \theta$), the Williams (1952) eigenvalue $\lambda_1(\theta) \in (1/2, 1]$ satisfies
$$\sin(\lambda_1 \omega) + \lambda_1 \sin(\omega) = 0.$$
Near the notch apex ($\rho \ll a \ll T$), $\sigma_{yy}(r) \propto r^{\lambda_1 - 1}$, so an edge crack of depth $a$ experiences $K_I(a) \propto a^{\lambda_1 - 1/2}$ ($M_k(a) \propto a^{\lambda_1 - 1}$). Under pure Paris $da/dN = C(\Delta K)^m \propto a^p$ with **$p \equiv m(\lambda_1(\theta) - \tfrac{1}{2})$**:

- **Phase boundary ($p = 1$):** $\lambda_c(m) = \frac{1}{2} + \frac{1}{m}$. Solving numerically gives:

| Paris exponent $m$ | 2.5 | 2.8 | **3.0** | 3.2 | 3.5 | 4.0 |
|---|---:|---:|---:|---:|---:|---:|
| $\lambda_c(m)$ | 0.9000 | 0.8571 | **0.8333** | 0.8125 | 0.7857 | 0.7500 |
| Critical flank angle $\theta_c$ (deg) | 10.00 | 15.02 | **18.05** | 20.85 | 24.70 | 30.33 |

- **Flat-plate closed form ($\theta = 0$, $q = m/2$):**
  $$\frac{a_i^\star(\varepsilon)}{a_t} = \left[1 + \frac{\varepsilon}{1-\varepsilon}\left(1 - \left(\frac{a_t}{a_f}\right)^{q-1}\right)\right]^{-\frac{1}{q-1}} \xrightarrow{m=3,\ a_t/a_f \to 0} (1-\varepsilon)^2 = 0.9025\ (\varepsilon=0.05).$$
- **Two-zone matched Williams + flat-plate closed form** ($K_I \propto (a/L_W)^{\lambda_1 - 1}\sqrt{\pi a}$ for $a \le L_W$, matched continuously to $\sqrt{\pi a}$ for $a \ge L_W$, with $a_t \le L_W \le a_f$): writing $I(u,v;s) = (v^{1-s}-u^{1-s})/(1-s)$ (or $\ln(v/u)$ at $s=1$),
  $$R_W \equiv \frac{I(a_t/L_W, 1; p) + I(1, a_f/L_W; q)}{(a_t/L_W)^{1-p}/(1-p)}, \qquad \frac{a_i^\star(\varepsilon)}{a_t} = \max\!\left(0,\; 1 - \frac{\varepsilon}{1-\varepsilon} R_W\right)^{\frac{1}{1-p}} \quad (p < 1).$$
  Hence for a sharp V-notch, even a vanishingly small flaw ($a_i \to 0^+$) satisfies $f \le \varepsilon$ once $R_W \ge (1-\varepsilon)/\varepsilon$ (= 19 for $\varepsilon=0.05$), whereas any finite toe radius $\rho > 0$ caps $\sigma(0) = K_t\sigma_{\text{nom}}$ and restores $p_{\text{eff}} = m/2 > 1$ for $a \ll \rho$.

**Direct check (`results_summary.json`, `theorem2_check`, CA 150 MPa, $a_i=0.05, a_t=0.2, a_f=10\,\text{mm}$, $m=3$):**
- `FlatPlate_T25`: $f_{\text{FEM}} = 0.5429$ vs. $f_{\text{analytic}} = 0.5381$; $r^\star(5\%)_{\text{FEM}} = \mathbf{0.9170}$ vs. $\mathbf{0.9154}$ (`0.17%` diff).
- `T25_th45_r0.00` (with single transition scale $L_W = 1.5\,\text{mm}$): $f_{\text{FEM}} = 0.1230$ vs. $0.1328$; $r^\star(5\%)_{\text{FEM}} = \mathbf{0.6542}$ vs. $\mathbf{0.6834}$.
- `T25_th45_r0.50`: $f_{\text{FEM}} = 0.1877$, $r^\star(5\%)_{\text{FEM}} = \mathbf{0.7254}$ (finite $\rho = 0.5\,\text{mm}$ lifts $r^\star$ by `+0.071` above sharp $\rho=0$!).

### 2.3 Theorem 3 — Spectrum Damage-Retention Factor & Two-Sided VA/CA Crossover
For an i.i.d. stress-range spectrum normalized to $\mathbb{E}[\Delta\sigma^m] = \Delta\sigma_{\text{eq},m}^m$, the mean growth rate is
$$\frac{da}{dN}\bigg|_{\text{VA}} = C\big(G(a)\,\Delta\sigma_{\text{eq},m}\big)^m h(s_{\text{th}}(a)), \qquad s_{\text{th}}(a) = \frac{\Delta K_{\text{th}}(a)}{G(a)}, \qquad h(s) = \frac{\mathbb{E}[\phi(G\Delta\sigma, Gs)]}{(G\,\Delta\sigma_{\text{eq},m})^m} \in [0, 1],$$
where $G(a) = Y_{\text{eff}}(a)\sqrt{\pi a}$ (in $\text{m}^{1/2}$) and $\phi$ is Klesnil–Lukáš $(\Delta K^m - \Delta K_{\text{th}}^m)_+$, step-threshold $\Delta K^m \mathbf{1}_{\Delta K > \Delta K_{\text{th}}}$, or effective-power $(\Delta K - \Delta K_{\text{th}})_+^m$.

1. **High-stress cancellation:** As $\Delta\sigma_{\text{eq},m} / s_{\text{th}}(a_i) \to \infty$, $h(s_{\text{th}}) \to 1$ uniformly, so $f_{\text{VA}} \to f_{\text{CA}}$ and $a_i^\star|_{\text{VA}} \to a_i^\star|_{\text{CA}}$ independently of spectrum shape.
2. **Sub-CA-threshold regime** ($\Delta\sigma_{\text{eq},m} < s_{\text{th}}(a_i)$): CA arrests ($f_{\text{CA}} = 1$, $a_i^\star = a_t$), while any unbounded Weibull tail yields $h_{\text{VA}}(s_{\text{th}}) > 0$, so **$f_{\text{VA}} < f_{\text{CA}} = 1$** and **$a_i^\star|_{\text{VA}} < a_i^\star|_{\text{CA}}$**.
3. **Near-above-CA-threshold regime** (e.g., $\Delta\sigma_{\text{eq},m} > s_{\text{th}}(a_i)$ with step threshold, or strong closure buildup in $a > a_t$): for the step law $h_{\text{CA}}(s) = 1$ identically while $h_{\text{VA}}(s)$ is strictly decreasing in $s$. Whenever $s_{\text{th}}(a)$ decreases with $a$, $h_{\text{VA}}(s_{\text{th}}(a_{\text{pre}})) < h_{\text{VA}}(s_{\text{th}}(a_{\text{post}}))$, strictly amplifying $N_{\text{pre}}/N_{\text{post}}$ and proving **$f_{\text{VA}} > f_{\text{CA}}$** and **$a_i^\star|_{\text{VA}} > a_i^\star|_{\text{CA}}$**. (Under Klesnil–Lukáš, the same reversal occurs in stress-relieved R-curve welds at `150 MPa`: `0.7047` Loc B vs. `0.6615` CA — see `fig3(c)`!)

---

## 3. Numerical Method, Validation & Convergence

`fem_weld_toe.py` implements a from-scratch 2D plane-strain P2 (6-node quadratic triangle, 7-point Dunavant quadrature) linear-elastic FEM solver for symmetric double-sided transverse attachments ($E = 206\,\text{GPa}$, $\nu = 0.30$), with:
- Conforming quarter-point singular polar spiderweb around the crack tip at the weld-toe tangent point $P_1$.
- Geometric grading `_geom_grid_h0` matching outer elements to the spiderweb box size (eliminating corner-regularization bias on sharp $\rho=0$ V-notches).
- **Two independent $K_I$ extractors:** equivalent domain $J$-integral (Shih–Moran–Nakamura, 3 ring radii) and crack-opening-displacement (COD) extrapolation.
- **Weight-function cross-check:** uncracked $\sigma_{xx}(y)$ + calibrated 4-term Shen–Glinka edge-crack weight function (matching Tada SENT uniform and pure-bending solutions to 5 digits).

### 3.1 Analytical Benchmarks
- **Flat-plate SENT vs. Tada–Paris–Irwin** ($T = 10, L = 40$, $n_{\text{ref}} = 2$, `sym_factor = 2.0`):

| $a/T$ | $Y_J$ | $Y_{\text{COD}}$ | $Y_{\text{Tada}}$ | Err ($Y_J$) |
|---:|---:|---:|---:|---:|
| 0.05 | 1.13983 | 1.13815 | 1.14728 | -0.649% |
| 0.10 | 1.18916 | 1.18740 | 1.19570 | -0.548% |
| 0.20 | 1.36729 | 1.36529 | 1.36666 | +0.046% |
| 0.30 | 1.65980 | 1.65741 | 1.65511 | +0.283% |
| 0.50 | 2.82438 | 2.82077 | 2.82658 | -0.078% |

- **Flat-plate DENT vs. Tada** ($2a/W = 0.05\text{--}0.50$): errors `-0.172%` to `-1.437%`.
- **Sharp V-notch cracked-body Williams exponent** ($\rho = 0, T = 20, h_w = 10, t_a = 20, L = 80$, fit over $a \in [0.002, 0.10]\,\text{mm}$):

| $\theta$ (deg) | Exact $\lambda_1 - 0.5$ | FEM $K_I$ slope | Err | $p = 3(\lambda_1 - 0.5)$ |
|---:|---:|---:|---:|---:|
| 20 | 0.31870 | 0.31899 | +0.00030 | 0.9561 |
| 30 | 0.25197 | 0.25268 | +0.00071 | 0.7559 |
| 45 | 0.17358 | 0.17632 | +0.00274 | 0.5208 |
| 60 | 0.11573 | 0.12453 | +0.00880 | 0.3472 |

- **Domain independence** ($T=10, \theta=45^\circ, \rho=0.5\,\text{mm}$): doubling $L = 40 \to 80$ or $H_a = 15 \to 30$ changes $Y(0.1)$ and $Y(0.5)$ by `< 0.01%` (`2.27355 -> 2.27333 / 2.27377`).
- **WF vs. direct cracked-body $J$:** uncracked Shen–Glinka `WF_DENT` overestimates direct welded $Y_J$ by `+1.80%` ($a=0.05$) to `+8.15%` ($a=0.50$) because the flat-plate weight function omits weld-attachment crack-mouth stiffening — hence all production curves use **direct cracked-body $J$**.

### 3.2 Convergence Tables (one level beyond production resolution)
- **Production cracked-body FEM uses `n_ref = 2`; verified against `n_ref = 3` (up to 42,609 P2 nodes):**

| $\rho$ (mm) | $a$ (mm) | `n_ref=1` $Y_{J2}$ | `n_ref=2` $Y_{J2}$ | `n_ref=3` $Y_{J2}$ | $\|2-3\|/3$ | `n_ref=3` $Y_{\text{COD}}$ |
|---:|---:|---:|---:|---:|---:|---:|
| 0.05 | 0.022 | 4.02385 | 4.02108 | 4.02030 | 0.0193% | 3.96933 |
| 0.05 | 0.100 | 2.65202 | 2.65309 | 2.65314 | 0.0016% | 2.60682 |
| 0.05 | 0.500 | 1.63933 | 1.64015 | 1.64018 | 0.0015% | 1.61783 |
| 0.50 | 0.022 | 2.57684 | 2.56742 | 2.56541 | 0.0784% | 2.56164 |
| 0.50 | 0.100 | 2.27138 | 2.26693 | 2.26582 | 0.0489% | 2.25125 |
| 0.50 | 0.500 | 1.61186 | 1.61251 | 1.61249 | 0.0016% | 1.59402 |

*(Max `n_ref=2` vs. `n_ref=3` discrepancy: `0.078%`. Ring-1 vs. ring-2 $J$-integral agrees to `< 0.002%` at `n_ref=2/3`; COD agrees to `0.15%–1.75%`.)*

- **Uncracked $K_t$ (`T=10, theta=45°, rho=0.5`):** `n_ref = 1..4` yields `2.38718, 2.36819, 2.36934, 2.37020` (production `n_ref=3` vs. `4`: `0.036%`).
- **ODE quadrature (composite 8-pt Gauss–Legendre in $\ln a$, Loc B 80 MPa, T–A):** `n_panels = 20, 40, 80, 160, 320` gives $f = 0.23877522, 0.23877524, 0.23877524, 0.23877523, 0.23877523$ and $a_i^\star(5\%) = 0.15149282, 0.15149283, 0.15149283, 0.15149283, 0.15149283$ (**8-digit convergence** at production `n_panels = 80`).
- **Independent Monte Carlo cycle-by-cycle verification** (Loc B Weibull, $\Delta\sigma_{\text{eq},3} = 100\,\text{MPa}$, $a_i=0.05, a_t=0.2, a_f=4.0\,\text{mm}$, 10 random seeds): deterministic `f = 0.262891`, `N = 508,874` vs. MC mean `f = 0.262923 ± 0.001441` (`+0.012%`), `N = 509,183 ± 1,134` (`+0.061%`).
- **Wheeler overload retardation sensitivity** (single seed, Loc B `150 MPa`, $\sigma_y = 690\,\text{MPa}$): $\gamma = 0.0 \to N=142{,}516,\ f=0.2422$; $\gamma = 0.5 \to N=304{,}705\ (2.1\times),\ f=0.2400$; $\gamma = 1.0 \to N=605{,}557\ (4.2\times),\ f=0.2561$. Overload retardation shifts total life by up to $4.2\times$ at `150 MPa` while changing $f$ by only `±0.014` (single-seed high-stress check; not claimed near threshold).
- **Failure-depth sensitivity** ($T=25$, `T25_th45_r0.50`, CA 150 MPa, T–A): $a_f/T = 0.2, 0.3, 0.4, 0.5$ gives $a_i^\star(5\%) = 0.1540, 0.1485, 0.1464, 0.1459\,\text{mm}$ (`< 0.32%` change from `0.4T` to `0.5T`).

---

## 4. Quantitative Results & Figures

All 456 design-map configurations are in `design_map_astar.csv`, FEM $Y_{\text{eff}}(a)$ and $M_k(a)$ tables in `fem_mk_curves.csv`, and machine-readable summaries in `results_summary.json`.

![FEM validation, Williams phase boundary, and weld-toe Y_eff(a) curves](fig1_fem_and_williams.png)

![Critical flaw ratio vs toe radius, flank angle, and short-crack model](fig2_astar_vs_geometry_and_model.png)

![VA Weibull vs CA crossover, pre-a_t life share, and residual-stress R_eff effect](fig3_va_vs_ca_crossover.png)

### 4.1 Geometry & Short-Crack Model Matrix ($T=25\,\text{mm}$, $a_t=0.2\,\text{mm}$, $a_f=10\,\text{mm}$, CA 150 MPa, $R_{\text{eff}}=0.5$)

| Geometry | $K_t$ | $f(a_1)$ T–A | $r^\star(5\%)$ Paris | El Haddad ($K$-shift) | Chapetti | **Tanaka–Akiniwa** | $r^\star(10\%)$ T–A | $r^\star(20\%)$ T–A |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `FlatPlate_T25` | 1.000 | 1.000 | 0.9169 | 0.9301 | 0.9290 | **0.9403** | 0.8840 | 0.7818 |
| `T25_th20_r0.50` | 2.222 | 1.000 | 0.8300 | 0.8088 | 0.8345 | **0.8397** | 0.6959 | 0.4602 |
| `T25_th30_r0.50` | 2.661 | 0.414 | 0.7804 | 0.7448 | 0.7837 | **0.7881** | 0.6068 | 0.3404 |
| `T25_th45_r0.00` | $\infty$ | 0.165 | 0.6542 | 0.5778 | 0.6561 | **0.6605** | 0.3736 | 0.1100* |
| `T25_th45_r0.05` | 6.557 | 0.175 | 0.6599 | 0.5859 | 0.6619 | **0.6662** | 0.3866 | 0.1100* |
| `T25_th45_r0.15` | 4.482 | 0.206 | 0.6734 | 0.6049 | 0.6755 | **0.6797** | 0.4173 | 0.1181 |
| `T25_th45_r0.50` | 3.009 | 0.323 | 0.7254 | 0.6746 | 0.7280 | **0.7321** | 0.5179 | 0.2467 |
| `T25_th45_r1.00` | 2.446 | 0.474 | 0.7766 | 0.7400 | 0.7798 | **0.7838** | 0.6064 | 0.3563 |
| `T25_th45_r2.00` | 2.006 | 1.000 | 0.8273 | 0.8037 | 0.8312 | **0.8354** | 0.6938 | 0.4728 |
| `T25_th60_r0.50` | 3.047 | 0.305 | 0.7065 | 0.6511 | 0.7090 | **0.7133** | 0.4903 | 0.2233 |

*\*Clamped at lower crack-like bound $a_1 / a_t = 0.022 / 0.200 = 0.110$. Note: the threshold-shifted El Haddad variant `el_haddad_th` (40 rows in `design_map_astar.csv`, using physical $\Delta K(a)$ with $\Delta K_{\text{th}}(a) = \Delta K_{\text{th,lc}}\sqrt{a/(a+a_0)}$) gives $f(a_1) = 0.2999$ and $r^\star(5\%) = 0.7311$ at `T25_th45_r0.50`, CA 150 MPa — closely tracking Tanaka–Akiniwa (`0.3233, 0.7321`), versus `el_haddad_k` (`0.1878, 0.6746`) which boosts $\Delta K$ via $\sqrt{a+a_0}$ across the whole Paris regime.*

### 4.2 Non-Monotonic $a_t$ Scaling (`T25_th45_r0.50`, CA 150 MPa, T–A)
- $a_t = 0.05\,\text{mm}$: $f(a_1) = 0.156$, $a_i^\star(5\%) = 0.0374\,\text{mm}$ ($r^\star = 0.7485$)
- $a_t = 0.10\,\text{mm}$: $f(a_1) = 0.244$, $a_i^\star(5\%) = 0.0718\,\text{mm}$ ($r^\star = \mathbf{0.7178}$, minimum)
- $a_t = 0.20\,\text{mm}$: $f(a_1) = 0.323$, $a_i^\star(5\%) = 0.1464\,\text{mm}$ ($r^\star = 0.7321$)
- $a_t = 0.50\,\text{mm}$: $f(a_1) = 0.439$, $a_i^\star(5\%) = 0.4036\,\text{mm}$ ($r^\star = 0.8071$)
- $a_t = 1.00\,\text{mm}$: $f(a_1) = 0.550$, $a_i^\star(5\%) = 0.8724\,\text{mm}$ ($r^\star = 0.8724$)

### 4.3 Residual Stress ($R_{\text{eff}}$), Near-Threshold Law, & 3D Aspect Ratio
- **R-curve depression in stress-relieved welds** (`T25_th45_r0.50`, $a_t=0.2\,\text{mm}$, T–A, Klesnil–Lukáš): at $R=-1$ ($\Delta K_{\text{th,lc}} = 12.94\,\text{MPa}\sqrt{\text{m}}$), closure buildup slows long cracks relative to fresh short cracks at $a_i$ near $a_t$, depressing $r^\star(5\%)$ to `0.6615` (`0.5233` under `eff_pow`) at CA `150 MPa` — **lower** than as-welded $R_{\text{eff}}=0.5$ (`0.7321`) — until CA hits arrest (`1.0000` at $\le 100\,\text{MPa}$). Under bridge Loc B, the same $R=-1$ weld shows `0.6118, 0.6769, 0.7047, 0.7194` across `60, 100, 150, 250 MPa`, crossing the CA curve cleanly (`fig3(c)`).
- **3D semi-elliptical aspect-ratio bracket** (Newman–Raju 1981 deepest-point factor $E(k)^{-1}$, Loc B `Weibull_LocB`): at `150 MPa`, $a/c = 0, 0.2, 0.5, 1.0$ yields $r^\star(5\%) = 0.7317, 0.6754, 0.6625, 0.6691$ (lower than 2D because finite-width $Y_{3D}/Y_{2D}$ decays slightly with depth); at `60 MPa` CA, reduced $Y_{3D}$ pushes $a/c = 0.5, 1.0$ up to `0.9885, 1.0000` (threshold arrest).
- **Growth-law sensitivity (`klesnil` vs `step` vs `eff_pow`, as-welded CA `150 MPa`):** `0.7321` (`klesnil`), `0.7254` (`step`), `0.8228` (`eff_pow`); at `250 MPa`: `0.7268, 0.7254, 0.7835`.

---

## 5. Blind Comparison to Opened Experimental Datasets

Material parameters were taken **independently** from **Tanaka & Akiniwa (2024)** (*Materials* 17, 4484, Table 1–2: $E=206\,\text{GPa}$, $\sigma_Y=400\,\text{MPa}$, $d=4\,\mu\text{m}$, $\Delta K_{\text{eff,th}}=3.0\,\text{MPa}\sqrt{\text{m}}$, $\Delta K_{\text{th,lc}}(R=-1)=12.94\,\text{MPa}\sqrt{\text{m}}$, $a_1=0.022\,\text{mm}$, $\Delta a_2=0.186\,\text{mm}$, $\Delta K_{dR}=1.17\,\text{MPa}\sqrt{\text{m}}$, $k=6.19\,\text{mm}^{-1}$) and **Braun et al. (2022)** (*Metals* 12, 615, Fig. 10a/b visually read FCG curves: S355NL/S960QL $m \approx 3.0$, $C = 0.75\text{--}1.0\times 10^{-8}\,\text{mm/cycle}\cdot(\text{MPa}\sqrt{\text{m}})^{-3}$, $\Delta K_{\text{th}}(R=0.5) \approx 3.2\text{--}3.5\,\text{MPa}\sqrt{\text{m}}$, $\Delta K_{\text{th}}(R=0.1) \approx 4.6$, $\Delta K_{\text{th}}(R=0.7) \approx 3.0$). **Zero parameters were fitted to Leonetti (2024) or Wang (2024).**

![Blind S690QL CA+VA benchmark, 3D aspect-ratio bracket, and Wang 2024 Table 3](fig4_experimental_benchmarks.png)

1. **Leonetti et al. (2024), *Int. J. Fatigue* 178, 108003** (S690QL, $T=10\,\text{mm}$, $t_a=20\,\text{mm}$, $h_w=10\,\text{mm}$, Table 2 & Fig. 20; note Weibull parameters in Sec. 2.2.2/Fig. 12 are strain-range units $\mu\text{m/m}$, normalized here via $\Delta\sigma_{\text{eq}}$). Exact blind `leo_mat` inputs (`compute_maps_and_benchmarks.py` L574, L594–607): $C = 7.5\times 10^{-9}\,\text{mm/cycle}\cdot(\text{MPa}\sqrt{\text{m}})^{-3}$, $m = 3.0$, $\Delta K_{\text{th,lc}} = 3.5\,\text{MPa}\sqrt{\text{m}}$, $\Delta K_{\text{eff,th}} = 3.0\,\text{MPa}\sqrt{\text{m}}$, $a_1 = 0.022\,\text{mm}$, $\Delta a_2 = 0.186\,\text{mm}$, $a_t = 0.25\,\text{mm}$, $a_f = 4.5\,\text{mm}$:

| Specimen | Load | $\Delta\sigma_{\text{eq}}$ (MPa) | $N_{\text{exp}}$ | `r=0.15` T–A $N$ (ratio) | $f(0.022\to 0.25)$ | `r=0.15` Paris $N$ (ratio) |
|---|---|---:|---:|---:|---:|---:|
| TA-690-01 | CA | 150 | 438,113 | 336,368 (0.77×) | 0.358 | 311,514 (0.71×) |
| TA-690-06a | CA | 150 | 938,242 | 336,368 (0.36×) | 0.358 | 311,514 (0.33×) |
| TA-690-02 | CA | 130 | 645,982 | 545,358 (0.84×) | 0.382 | 478,544 (0.74×) |
| TA-690-05 | CA | 130 | 2,090,231 | 545,358 (0.26×) | 0.382 | 478,544 (0.23×) |
| **TA-690-07** | **CA** | **130** | **818,309** | **545,358 (0.67×)** | **0.382 (exp ACPD ~0.36)** | **478,544 (0.58×)** |
| TA-690-04 | CA | 110 | 2,561,018 | 1,087,763 (0.42×) | 0.472 | 789,903 (0.31×) |
| TA-690-08 | Loc B | 71 | 2,187,009 | 4,786,359 (2.19×) | 0.485 | 2,937,492 (1.34×) |
| TA-690-09 | Loc B | 62 | 3,054,793 | 8,970,845 (2.94×) | 0.547 | 4,411,403 (1.44×) |
| TA-690-10 | Loc C | 50 | 7,911,292 | 24,652,811 (3.12×) | 0.623 | 8,410,886 (1.06×) |

   - **Diagnostic of VA gap:** Leonetti Table 2 converts bridge spectra to $\Delta\sigma_{\text{eq}}$ using a *bilinear* ($m_1=-3, m_2=-5$) `FAT80` curve, whereas anchoring our pure $m=3$ Weibull distribution to the experimental $\Delta\sigma_{\max} = 290/260\,\text{MPa}$ at $p_{\text{exc}} = 10^{-4}\text{--}10^{-5}$ implies $\Delta\sigma_{\text{eq},3} = 79.8\text{--}91.8\,\text{MPa}$ (Loc B) and $63.9\text{--}74.9\,\text{MPa}$ (Loc C) — accounting directly for the `2.2–3.1×` overprediction under T–A (and `1.06–1.44×` under Paris).
   - **Mild toe (`r = 0.50 mm`) sensitivity:** `TA-690-07` starts below $\Delta K_{\text{eff,th}} = 3.0$ at $a_i = 0.022\,\text{mm}$ ($\Delta\sigma_{\text{th}} = 140.6\,\text{MPa}$), confirming that real as-welded initiation occurs at sharper local micro-geometry ($\rho \lesssim 0.15\,\text{mm}$) or larger flaws ($a_i \gtrsim 0.045\,\text{mm}$).

2. **Braun et al. (2022), *Metals* 12, 615** (351 notched specimens, $a_{\text{sci}} = 0.5\,\text{mm}$, sharp-notch $N_{\text{sci,exp}}/N_{f,\text{exp}} = 2\text{--}12\%$, p. 14): Our elastic `T25_th45_r0.05` weld-toe proxy ($K_t = 6.557$, matching Braun Table 1 Series 22/29 $K_t = 6.55$) gives `f(0.022 -> 0.5) = 0.331–0.395` at $\Delta\sigma = 80\text{--}180\,\text{MPa}$ (decreasing with stress range and increasing with radius: `0.358–0.375` at $r=0.15$, `0.457–0.533` at $r=0.50$, matching Braun's Fig. 11 trends). The higher absolute value vs. `2–12%` reflects two explicit differences: Braun's sharpest notches run at extreme notch stresses ($\Delta\sigma_{\text{notch}} = 1000\text{--}4000\,\text{MPa} \gg \sigma_Y$, driving strong cyclic plasticity $\Delta K_J > \Delta K_{\text{el}}$ — e.g. $K_t\Delta\sigma / \sigma_Y = 3.32$ for S355 at `180 MPa`), and Braun subtracts elastic-plastic FCG from `0.5 mm`.

3. **Wang et al. (2024), *Adv. Steel Constr.* 20(3), 222–231** (Q460C cruciform joints, Tables 1–3): **Literature discrepancy flagged** — prose on p. 225 cites $N_i/N_f \in [0.43, 0.54]$, whereas **Table 3 actually spans `[0.35, 0.60]`** (FWJ11–FWJ5, 15 specimens, **weld-root** cracks with $a_i \approx 0.05\,\text{mm}$, *not* weld-toe cracks). Table 3 shows monotonic *increase* of $N_i/N_f$ as $\sigma_{\max}/f_{ys}$ (hence $R$) drops at fixed $\Delta\sigma$, qualitatively consistent with our $R_{\text{eff}}$ threshold shift (at `T25_th45_r0.50, 150 MPa`, $f(0.022 \to 0.05)$ rises `0.1545 -> 0.1557 -> 0.1656 -> 1.000` as $R$ drops `0.7 -> 0.5 -> 0.1 -> -1`).

4. **Tanaka & Akiniwa (2024), *Materials* 17, 4484** (Table 2, $\sigma_Y = 400\,\text{MPa}, R=-1$): Exact consistency check — $\Delta K_{\text{eff,th}} / (\Delta\sigma_{w0}\sqrt{\pi a_1}) = 3.0 / 4.2067 = 0.7132$ vs. reported $\Delta\sigma_{w01}/\Delta\sigma_{w0} = 361/506 = 0.7134$ (edge-crack factor `1.1215` raises $\Delta K$ to `4.7178`).

---

## 6. Closest Prior Result & What Is New Here

- **Closest prior results:** Braun et al. (2022) measured notch-acuity/stress-range trends of $N_{\text{sci}}/N_f$ ($a_{\text{sci}}=0.5\,\text{mm}$, CA); Leonetti et al. (2024) measured ACPD initiation (~36%) in S690QL transverse attachments under CA and Swiss bridge VA spectra; Tanaka & Akiniwa (2024) formulated the cyclic R-curve Eq. (9)/(14) and contrasted it with Chapetti Eq. (17) for through-cracks under $R=-1$ CA; Wang et al. (2024) reported weld-root $N_i/N_f$ in Q460C CA joints.
- **What is new here:** (1) Exact Williams critical flank-angle phase boundary $\theta_c(m)$ (`18.05°` at $m=3$) and two-zone matched closed-form law for $a_i^\star(\varepsilon)/a_t$; (2) exact damage-retention proof of the two-sided VA/CA crossover (Theorem 3); (3) converged direct cracked-body P2 FEM $Y_{\text{eff}}(a)$ library across 12 fillet-weld geometries bracketing Tanaka–Akiniwa vs. Chapetti vs. El Haddad vs. Paris, $R_{\text{eff}} \in [-1, 0.7]$, three near-threshold growth-law forms, and 3D semi-elliptical aspect ratios $a/c \in [0, 1]$; (4) blind zero-fit validation against Leonetti (2024) CA+VA tests with explicit diagnosis of the bilinear `FAT80` vs. $m=3$ spectrum conversion, plus catching the prose-vs-table discrepancy in Wang et al. (2024) Table 3.

---

## 7. Limitations & Weakest Step

- **Weakest step:** Treating the near-threshold weld-toe crack as **linear-elastic** with a single constant $R_{\text{eff}}$ (no notch-root cyclic plasticity / FAD $\Delta K_J$ correction in the main sweeps, no residual-stress relaxation during VA overloads, and no explicit modeling of multi-site crack coalescence observed by Leonetti 2024 Fig. 17). For severely notched ductile steels loaded well above yield ($\Delta\sigma_{\text{notch}} \gg \sigma_Y$, as in Braun 2022's sharpest series), elastic $Y_{\text{eff}}$ underestimates the local driving force and therefore **overestimates** $f(a_1)$ (making our $a_i^\star$ conservative).
- **Other explicit limits:** (i) 2D symmetry assumes double-sided cracks (single-sided bending bracket checked on Leonetti 2024 shifts $N_f$ by `< 11%` and $f$ by `0.02–0.06`); (ii) 3D semi-elliptical check scales $Y_{\text{eff}}$ by the flat-plate Newman–Raju ratio rather than full 3D cracked-weld FEM; (iii) Wheeler overload check is single-seed at `150 MPa`; (iv) Braun Fig. 10 FCG curves are visually read rather than from raw supplementary tables; (v) sub-microstructural nucleation ($a_i < a_1$) is bounded from below by $N(a_1 \to a_t)$, not computed via crystal plasticity.

---

## 8. Reproduction Command

Single CPU core (~50 s cached FEM; add `--recompute-fem` for a full fresh P2 FEM rebuild, ~3.5 min):
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 submission/PC-008662/fem_weld_toe.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 submission/PC-008662/analytics_and_laws.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 submission/PC-008662/compute_maps_and_benchmarks.py --recompute-fem
```

Files in `submission/PC-008662/`: `fem_weld_toe.py`, `analytics_and_laws.py`, `compute_maps_and_benchmarks.py`, `fem_mk_curves.csv`, `fem_validation_cache.json`, `design_map_astar.csv`, `results_summary.json`, `fig1_fem_and_williams.png`–`fig4_experimental_benchmarks.png`, `solution.md`.
