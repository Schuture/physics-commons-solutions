# Independent Verification Report — PC-007809

**Verifier:** `@ver-theory`  
**Target:** `submission/PC-007809/{solution.md, verify_urban_gravity.py, results_data.json, draft_result.json}`  
**Recommended verdict:** `[verified-fix]` (core derivations and reproduction are solid; 3 concise mathematical/factual precision issues should be fixed in `solution.md` and `draft_result.json` before writing `result.json`, plus 4 minor polish notes).  
**Recommended final problem verdict (after fixes):** `partial` (well-calibrated; `weakest_step` accurately flags the unbounded-PA vs. binary-Paris gap).

---

## 1. Checks Performed

1. **Full single-CPU reproduction:** Copied `verify_urban_gravity.py` to `.tmp/ver-theory/PC-007809/` (leaving `submission/PC-007809/` untouched) and ran `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 .tmp/ver-theory/PC-007809/verify_urban_gravity.py`. Finished in **32.59 s**; JSON output (100,571 bytes) matches `submission/PC-007809/results_data.json` with **0 diffs** across all fields (excluding `runtime_seconds`).
2. **Independent script (`.tmp/ver-theory/PC-007809/indep_check.py`, zero imports from solver):**
   - Full-grid lattice moment recomputation at $L = 128, 256$ ($\gamma \in [1.5, 4.0]$);
   - Exact Bessel CF vs. Schwinger integral representation at $\gamma = 2.3, 2.5, 3.5$;
   - Convergence/divergence check of `stable2d_series` via `math.lgamma` at $\gamma = 2.5, 3.0, 3.5$, plus direct comparison against exact 2D Cauchy $f_{1/2}(x) = [2\pi(1+x^2)^{3/2}]^{-1}$ and against full-Bessel Hankel inversion;
   - Exact RRT mean depth and variance at $M = 4096$;
   - Independent 2D polar `dblquad` integration (no Poisson-integral shortcut) of Schläpfer co-visitation $I(r)$;
   - Periodic-ring test of kernel-exponent independence of $Y = \sum_z \Lambda(z)^2 = M C_{\text{infra}}^2$ for $\eta \in \{0.5, 1.84, 2.0, 5.0\}$;
   - Discrete 20,000-bin MaxEnt check for Bernoulli–Langevin inversion;
   - Independent `scipy.integrate.quad` check of Boucherie et al. (2025) SI Eqs. (158)–(162) for $p_{\text{wt}} \in \{2, 4\}$ and $\tau_R \in \{2.5, 3.0, 3.33, 4.0\}$, plus wide-domain asymptotics ($R_{\max} = 10^7$).
3. **Analytic rederivation** of Theorems 1, 2, 3a, 3b, 3c, and the Section 5 piecewise-to-global scaling law.
4. **Source-PDF verification** (downloaded & inspected 6 cited arXiv PDFs in `.tmp/ver-theory/PC-007809/papers/`): Bettencourt & Lobo (2015, `1510.00902`), Molinero & Thurner (2021, `1908.07470`), Boucherie et al. (2025, `2405.08746`), Schläpfer et al. (2021, `2002.06070`), Rybski et al. (2013, `1209.3699`), Kwon et al. (2023, `2305.15665`).
5. **Novelty / missed-prior-paper web search** across 2022–2026 arXiv & journals (checked e.g. Zhang et al. 2025 `arXiv:2508.20114` *"As Cities Grow, They Spread Out Rather Than Rise"*, Ribeiro & Netto 2024 *"Urban Scaling Laws"* review).

---

## 2. Independent Numbers vs. Claimed Numbers

| Check | Claimed | Independent | Match? |
|---|---:|---:|---|
| Reproduction (`results_data.json`, excl. runtime) | 100,571 B | 100,571 B, 0 diffs | Exact |
| Thm 1: $\beta_{\max}(D_p=2.14)$ | 1.0654 | 1.065421 | Exact |
| Thm 1: lattice $Z, F_{\text{out}}, \langle r\rangle$ ($L=128, 256$) | table | full-grid | $<10^{-10}$ |
| Thm 1: $Z(2048)-Z(1024)$ at $\gamma=2.0$ | 4.3553 | 4.355253 vs $2\pi\ln 2 = 4.355172$ | Exact |
| Thm 2: Bessel CF vs Schwinger ($\gamma=2.3,2.5,3.5; k=0.7$) | Eq. Sec 3.1 | diff $\le 2.22\times 10^{-15}$ | Exact |
| Thm 2: `stable2d_series` vs 2D Cauchy ($\gamma=3.0, x=2,5,10$) | — | rel. err. $3.5\times 10^{-16}$–$5.9\times 10^{-15}$ | Exact |
| Thm 2: `stable2d` vs direct stable integral ($\gamma=3.5, r=20, x=3.057$) | `1.41500159e-04` | `1.41500159e-04` | Exact (0.000e+00) |
| Thm 2: **`stable2d` vs finite-$a$ full Bessel Hankel** ($\gamma=3.5, t=12$) | table (`r=20,100,500`) | $r=20$: `1.0056e-4` (**40.7% diff**); $r=100$: `3.0254e-7` (**1.59%**); $r=500$: `1.0308e-9` (**0.06%**) | See Blocking #1 |
| Thm 2: `area_scaling` $r_*$ vs full Bessel ($\gamma=3.5, t=8, 12$) | `318.09, 1117.92` | rel. diff. $9.9\times 10^{-4}, 1.5\times 10^{-4}$ | Very close |
| Thm 2: RRT $M=4096$ mean / var depth | `7.8951` / `7.2504` | `7.895104` / `7.250414` | Exact |
| Thm 2: Empirical PA (`BL` Table 1) | all 6 rows | arithmetic diff $<10^{-12}$ | Exact |
| Thm 3a: $I(r)$ ($r=10,20,40,80$) | `0.2887..0.00860` | direct 2D `dblquad`, rel. diff. $2.9\times 10^{-9}$–$9.1\times 10^{-8}$ | Exact |
| Thm 3a: $\beta_{\text{eff}}(10^6)$ & $[10^5, 10^7]$ | `1.145` & `[1.124, 1.174]` | `1.144765` & `[1.1241, 1.1737]` | Exact |
| Thm 3b: $Y = \sum \Lambda^2$ vs $\eta$ (ring, $M=100, C=5$) | implies $\eta=D_{\text{infra}}$ | `2500.000000` for $\eta=0.5, 1.84, 2.0, 5.0$ | See Blocking #2 |
| Thm 3c: MaxEnt ($r_g=2\text{ km}, R=30\text{ km}, r_1=10\text{ m}$) | $\gamma=1.7406, \phi=0.2355$ | discrete 20k-bin: `1.740664`, `0.235488` | Exact |
| Sec 5: Boucherie Eq. 158 ($p_{\text{wt}}=2$, $\tau_R=2.5,3.0,3.33,4.0$) | `1.533, 1.769, 1.872, 1.965` | `quad`: `1.5363, 1.7713, 1.8733, 1.9662` | Match ($\le 0.003$, cusp trapz) |
| Sec 5: Boucherie Eq. 158 ($p_{\text{wt}}=4$, $\tau_R=2.5,3.0,3.33,4.0$) | `0.700, 0.816, 0.939, 1.263` | `quad`: `0.6997, 0.8162, 0.9387, 1.2629` | Exact |
| Sec 5: Boucherie asymptotics ($R_{\max}=10^7$) | $\mathrm{clamp}(\tau_R-p_{\text{wt}}+1, 0.6, 2.0)$ | `(2,2.5):1.492`, `(2,3.33):1.971`, `(4,3.33):0.631`, `(4,4.0):1.032` | Confirmed |
| Exp 3: Rybski MLE ($\gamma_{\text{true}}=2.5, N=129$) | `2.5` ($Q=-3813.99$) | exact match (`n_new=1568, n_stay=12563`) | Exact |

---

## 3. Limiting Cases & Edge Cases Tested

- **$\gamma = 3$ ($\nu = 1/2$)**: $\hat{P}(k) = e^{-ak}$, exact 2D Cauchy Poisson sum matches Hankel to $1.35\times 10^{-13}$–$1.08\times 10^{-12}$.
- **$\gamma \to 4$ ($\nu \to 1$)**: $c_\nu$ has a pole at $\nu = 1$ (logarithmic correction $k^2 \ln k$); restricting Theorem 2 to $\gamma \in (2, 4)$ is right.
- **$\gamma \in (3, 4)$ series convergence**: By Stirling's formula, the term magnitude behaves as $\sim m^{(2\nu-1)m} (2/x)^{2m\nu}$. At $\gamma = 3.5$ ($\nu = 0.75$), $x = 5.0$, odd-index terms reach a minimum of $10^{-7.61}$ near $m = 39$ and then **diverge** ($10^{-6.33}$ at $m=59$, $10^{+0.26}$ at $m=99$). Thus the expansion is **convergent only for $\gamma \in (2, 3]$** ($\nu < 1/2$: all $x>0$; $\nu = 1/2$: $x>1$) and is a **divergent asymptotic series** as $x \to \infty$ for $\gamma \in (3, 4)$. (In `verify_urban_gravity.py`, `n_terms=35` happens to truncate before the blow-up at $x \ge 4$, yielding `5.6e-7` relative accuracy at $x=5.0$.)
- **Theorem 3c crossover**: $x = 0 \iff \chi = 1/2 \iff R_{\max} = r_g^2/r_1 = 900$ km for $r_g = 3$ km, $r_1 = 10$ m. Exact.

---

## 4. Literature & Citation Check

All quoted numbers from the 6 opened PDFs match verbatim:
- **Bettencourt & Lobo (2015, Table 1):** All 6 rows ($N_c$, $\beta_{\text{GDP}}$, $\beta_A$, 95% CIs) match identically (`France 15: 1.20 [1.15,1.26], 0.85 [0.75,0.95]`, `UK 15: 1.12 [1.00,1.25], 0.90 [0.85,0.95]`, `Spain 8: 1.13 [0.97,1.30], 1.09 [0.86,1.32]`, `Italy 11: 1.08 [0.82,1.35], 0.86 [0.68,1.04]`, `Germany 24: 1.17 [1.06,1.28], 0.95 [0.84,1.06]`, `Europe 102: 1.17 [1.11,1.22], 0.93 [0.88,0.98]`).
- **Molinero & Thurner (2021):** $D_p = 2.14$ (box-counting dimension in 3D, UK largest cities) and $\gamma_{\text{sub}} = 0.86$ (UK), $0.79$ (FR), $0.81$ (DE), $0.82$ (ES), $0.81$ (IT) match lines 269, 289–293 identically.
- **Schläpfer et al. (2021):** Eqs. (2)–(4) and $Q_{\text{tot}}(R) \propto \ln(R/r_\varepsilon)$ match lines 270–316 identically.
- **Rybski et al. (2013):** Eq. (1), Eq. (5), and $\gamma_{\text{Paris}} \approx 2.5$ match lines 91, 237, 379–381 identically.
- **Kwon et al. (2023):** Chicago $\gamma_s \approx 0.53$, $\gamma_{1,1} \approx 0.10$, $\gamma_{10,10} \approx 0.94$ match lines 220, 244 identically.
- **Boucherie et al. (2025):** $s = 0.98$, $\beta_{\text{loc}} = 0.60 \pm 0.20$, $\alpha_{\text{loc}} = 2.0 \pm 0.21$, SI Eq. (153) ($\Phi(r)^2 = r$), and SI Eqs. (158)–(162) verified directly. (Note two minor citation details below.)
- **Novelty check:** No missed 2023–2026 paper contains the main results of PC-007809. Zhang et al. (2025, `arXiv:2508.20114`) measures horizontal/vertical urban scaling exponents ($\beta_A, \beta_V$) empirically without deriving gravity distance exponents; Ribeiro & Netto (2024) reviews existing scaling models including $\beta_{\text{infra}} = \gamma / D_p$.

---

## 5. Issues Found

### Blocking (must fix in `solution.md` & `draft_result.json` before `result.json`)

1. **False "exact convergent expansion" statement in Theorem 2 (§3.1 item 2) & finite-$a$ labeling in the radial-tail table:**
   - The series $f_\nu(x) = \frac{1}{\pi x^2}\sum_{m=1}^\infty \frac{(-1)^m}{m!}\frac{\Gamma(1+m\nu)}{\Gamma(-m\nu)}(2/x)^{2m\nu}$ is **convergent only for $\gamma \in (2, 3]$** ($\nu < 1/2$: all $x>0$; $\nu = 1/2$: $x>1$). For **$\gamma \in (3, 4)$** ($\nu \in (1/2, 1)$), it is a **divergent asymptotic expansion** as $x \to \infty$ (verified at $\gamma=3.5, x=5$: terms bottom out at $10^{-7.61}$ near $m=39$, then grow to $10^{+0.26}$ at $m=99$). Correct the wording (and note `n_terms=35` truncates safely before growth in the script).
   - Also clarify in the §3.1 radial-tail table caption that the $\gamma = 2.5$ and $3.5$ rows evaluate the **asymptotic 2D stable limit** $L(t)^{-2} f_\nu(r/L(t))$ (not the finite-$a$ Bessel Hankel solution): at $\gamma = 3.5, t = 12, r = 20$, the finite-$a$ solution is `1.006e-4` vs. stable-limit `1.415e-4` (**40.7% difference**), decaying to 1.59% at $r = 100$ and 0.06% at $r = 500$.

2. **Causal overstatement in Theorem 3b (§4.3 & `draft_result.json`):**
   - The flux-conservation step deriving $\eta = D_{\text{infra}}$ is valid. However, the subsequent formula $Y(N) = \sum_{x=1}^M V_x^2 \sim M C_{\text{infra}}^2 \sim N^{2 - D_{\text{infra}}/D_p}$ under a budget-normalized translation-invariant visitation kernel over $M \sim R^{D_{\text{infra}}}$ street venues **holds for any kernel exponent $\eta$** (verified numerically: $\eta = 0.5, 1.84, 2.0, 5.0$ all give $Y = M C_{\text{infra}}^2$ identically). It is driven by vertical stacking ($N/M$), not by $\eta = D_{\text{infra}}$; comparing "$D_{\text{infra}} = 2$" vs. "$1.84$" changes the *venue-count dimension* $M$, not just $\eta$.
   - State explicitly that **$\eta = D_{\text{infra}}$** links the visitation law to *Ribeiro's isotropic pairwise kernel* $K(r) \propto r^{-\gamma}$ ($\gamma = D_{\text{infra}} < D_p \implies \beta = 2 - D_{\text{infra}}/D_p$), whereas the stacked-venue sum $M C_{\text{infra}}^2$ reproduces Molinero & Thurner (2021) for any budget-normalized translation-invariant kernel. (Also add the analogous 1-sentence normalization caveat to **Theorem 3a**: fixed trip budget cancels $[\ln(N/N_0)]^2$ and gives $Y \propto N$; and to **Theorem 3c**: MaxEnt normalizes $\sum_j p_{ij} = 1$, so obtaining $\beta_{\text{super}} = 2 - \gamma/D_p$ requires interpreting $r_{ij}^{-\gamma}$ as an unnormalized interaction propensity rather than a fixed-budget probability.)

3. **Inaccurate stopping-occupation claim in §3.3 (binary Rybski table):**
   - `solution.md` states *"stopping at occupation $p \approx 0.05$–$0.06$"*, which is **false for $\gamma = 1.50$** (actual final $p_{\text{occ}} = 0.150, 0.089, 0.250, 0.160$ at $N = 65, 129, 257, 513$, due to single-step percolation overshoot) and slightly off for $\gamma = 2.50, N = 129$ ($p_{\text{occ}} = 0.085$). Report actual $p_{\text{occ}}$ (or specify "target $p = 0.05$, with single-step overshoot up to $0.25$ at $\gamma = 1.50$").

### Minor (recommended to clean up at the same time)

1. **§3.3 table / Exec Summary range:** At $\gamma = 3.50, N = 65$, `beta_A_core = 1.0245` rounds to `1.02` (written `1.03`), and `r_q90/L = 0.4355` rounds to `0.435` (written `0.436`). Across all fitted binary runs, $\beta_A^{\text{core}} \in [1.02, 1.21]$ (`1.03–1.17` specifically for $\gamma = 2.50$ — qualify that range in Exec Summary and `draft_result.json`).
2. **Boucherie et al. (2025) precision details (§1, §5):**
   - `⟨α⟩ = 0.69 ± 0.04` in SI Fig. 10 (lines 2732–2736) is for *buildings* in the 30 largest cities (*addresses* give `0.67 ± 0.05`); across all Denmark, `α = 0.67` for buildings and `0.69` for addresses.
   - Boucherie Table 1 also reports an empirical MLE city-radius power-law exponent of `3.05` (KS = 0.58, $p = 0.11$, $n = 1367$, $x_{\min} = 2878$ m) alongside Fig. 3f.iv's theoretical patch-radius tail $4 - 0.67 = 3.33$.
   - Note that Boucherie Eq. (162) literally swaps the integration limits ($\int_0^r$ / $\int_r^\infty$) relative to Eq. (161) and retains $1/R_c^2$.
3. **Theorem 1 / Molinero & Thurner $D_p = 2.14$ note:** Flag in one clause that Molinero & Thurner's $D_p = 2.14$ is a 3D box-counting dimension (not directly measured pair correlation dimension $D_2$), used as the closest available empirical reference for 3D urban population dimension.
4. **Ribeiro's Eq. (50) caveat / `results_data.json`:** `exp5` uses `np.trapz` across the $r = R_c$ cusp giving a tiny `0.003` shift vs. `scipy.integrate.quad` at `p_wt=2, tau_R=2.50` (`1.533` vs. `1.536`) — completely harmless, no code rerun required.

---

## 6. Recommended Verdict

- **Current check status:** `[verified-fix]` (only text edits to `solution.md` and `draft_result.json` are needed — no code rerun required).
- **Expected status after fixes:** `[verified-ok]` with problem verdict `partial`.

---

## 7. Re-check Addendum (2026-12-25)

Re-checked updated `submission/PC-007809/{solution.md, draft_result.json}` (`verify_urban_gravity.py` and `results_data.json` remain unchanged and reproduced bit-for-bit):

- **Blocking #1 (resolved):** §3.1 and `draft_result.json` now correctly state that the $f_\nu(x)$ series converges only for $\gamma \in (2, 3]$ and is a divergent asymptotic expansion for $\gamma \in (3, 4)$ (with Stirling scaling, $m \approx 39$ minimum, and `n_terms = 35` truncation accuracy), and label the $\gamma = 2.50, 3.50$ radial-tail rows as the asymptotic 2D stable limit (citing the $40.7\%$ / $1.59\%$ / $0.06\%$ diffs vs. finite-$a$ Bessel at $\gamma = 3.50, t = 12$).
- **Blocking #2 (resolved):** §4.3, §6, and `draft_result.json` now decouple $\eta = D_{\text{infra}}$ (linking to Ribeiro's isotropic pairwise kernel) from $Y = \sum V_x^2 \sim M C_{\text{infra}}^2$ (which holds for any budget-normalized translation-invariant kernel); fixed-budget normalization caveats added to Theorems 3a and 3c.
- **Blocking #3 (resolved):** §3.3 and `draft_result.json` now report target $p = 0.05$ with explicit overshoot ($0.150, 0.089, 0.250, 0.160$ at $\gamma = 1.50$).
- **Minor #1–#4 (resolved):** `0.435`, `1.02`, `[1.03, 1.17]` ($\gamma = 2.50$) / `[1.02, 1.21]` (all fitted), Boucherie buildings vs. addresses (`0.69±0.04` / `0.67±0.05` in 30 largest cities; `2.29±0.20` / `2.27±0.21` screening), empirical city-radius MLE `3.05`, Eq. (162) swapped limits, $D_p = 2.14$ labeled 3D box-counting, and `0.003` cusp-`trapz` note all incorporated.

**Final verification status:** **`[verified-ok]`** — ready to write final `submission/PC-007809/result.json` with verdict **`partial`**.
