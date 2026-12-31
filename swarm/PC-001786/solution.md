# PC-001786 — Unified Non-Uniqueness, Existence-Domain, and Instant-Dependence Audit of Vacuum Proposals in Effective Loop Quantum Cosmology

**Status:** `partial` (quantitative audit of the four leading vacuum proposals on a single fixed effective LQC background; does **not** derive or rule out a unique perturbation state from full loop quantum gravity).

**Reproducibility commands (1 CPU core, `< 2 GB` RAM):**
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -u solve_pc001786.py          # ~6m    (full numerical pipeline)
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -u verify_certificates.py     # ~50s   (independent 5-certificate symbolic & geometric suite)
```
Solver & certificates: [solve_pc001786.py](file://solve_pc001786.py), [verify_certificates.py](file://verify_certificates.py)  
Saved outputs: [results.json](file://results.json), [adiabatic4_summary.csv](file://adiabatic4_summary.csv), [adiabatic4_grid_convergence.csv](file://adiabatic4_grid_convergence.csv), [ana_summary.csv](file://ana_summary.csv), [qhih_ball.csv](file://qhih_ball.csv), [noahd_pt_benchmark.csv](file://noahd_pt_benchmark.csv), [noahd_truncation.csv](file://noahd_truncation.csv), [noahd_matching_instant.csv](file://noahd_matching_instant.csv).

---

## Executive Summary

The open question in `PC-001786` asks whether loop quantum cosmology (LQC) itself provides a physical principle that uniquely selects both a perturbation vacuum state and any instant at which it is imposed, eliminating the extra choice affecting large-scale CMB predictions. No paper through late 2026 settles this positively—for instance, Guillén et al. (`arXiv:2605.14657`, PRD 113, 126026) explicitly note that *"in pre-inflationary scenarios there is no preferred vacuum state"* from symmetry invariance alone, and that different vacua lead to *"entirely different results."* Deriving the perturbation state from full polymer LQG lies beyond the scope of an effective analysis, so this submission delivers a **`partial`**, self-contained quantitative audit placing all four leading effective-LQC vacuum proposals on **one common effective background** (natural Planck units $G = \hbar = c = 1$, $\kappa = 8\pi$, $\rho_c = 0.41$, $a_B = 1$, bounce scale $k_B = \sqrt{8\pi\rho_c/3} = 1.8533$):

1. **4th-order adiabatic vacuum at $\eta_0$ ($\rho(\eta_0)/\rho_c \in [10^{-3}, 1]$, pre- and post-bounce):** For the Parker–Fulling linear-truncation state $W_k^{(4)} = \omega_k(1+\tfrac{1}{2}\epsilon_2+\tfrac{1}{2}\epsilon_4-\tfrac{1}{8}\epsilon_2^2)$, the auxiliary squared frequency $W_{4,\rm sq} = \omega_k^2(1+\epsilon_2+\epsilon_4)$ does not enter the initial data $(\mu_0, \mu_0')$. Over the **natural continuous admissible set** $\mathcal{A}_4(k) \equiv \{t_0 \in [-t(10^{-3}), t(10^{-3})] : \omega_k^2 > 0,\; (W_k^{(2)})^2 > 0,\; W_k^{(4)} > 0\}$ (covering `73.40%` hybrid and `62.51%` dressed at $k/k_B = 0.20$), $W_k^{(4)}$ crosses zero transversely while $\omega_k^2 > 0$ and $(W_k^{(2)})^2 > 0$ throughout the infrared—at $|t_0| = 0.156417$ and $1.668355$ (hybrid) and $|t_0| = 2.131021$ (dressed) for $k/k_B = 0.20$, where $P_{\rm avg} = 1+2|\beta_k|^2 \propto |t_0 - t_{\rm edge}|^{-3} \to +\infty$—making **$\sup_{\mathcal{A}_4} P_{\rm avg} = +\infty$ (unbounded) in both approaches** across all tabulated infrared modes ($k/k_B \le 1.00$ hybrid, below $k_{\rm crit,hyb}^{\rm lin} = 1.028766\,k_B$; and $k/k_B \le 3.00$ dressed, below the exact algebraic bounce root $k_{\rm crit,dr}^{\rm lin} = 3.492551\,k_B$, with $(W_k^{(2)})^2 > 0$ intervening only in the narrow off-grid dressed band $k/k_B \in (2.1770, 2.6250)$). Dropping $(W_k^{(2)})^2 > 0$ as well to the minimal set $\mathcal{A}_4^{\rm min}(k) = \{\omega_k^2 > 0, W_k^{(4)} > 0\}$ leaves all 18 tabulated infima and suprema unchanged, and adopting the alternative square-root convention $W_k^{(4),\rm sqrt} = \sqrt{W_{4,\rm sq}}$ (where $W_{4,\rm sq} > 0$ *is* required by the state) likewise yields $\sup P_{\rm avg} = +\infty$ for $k < 1.294477\,k_B$ (hybrid) and $k < 3.810008\,k_B$ (dressed). **Restricted-set comparison:** imposing the extra cut $W_{4,\rm sq} > 0$ on the linear-truncation state defines the strictly smaller restricted set $\mathcal{A}_4^{\rm rest}(k) \equiv \mathcal{A}_4(k) \cap \{W_{4,\rm sq} > 0\}$ (`66.34%` hybrid, `56.11%` dressed at $k/k_B = 0.20$); because $W_{4,\rm sq} = 0 \implies W_k^{(4)}/\omega_k = (4 - \epsilon_2^2)/8 > 0$ whenever $|\epsilon_2| < 2$, that extra cut stops the domain short of $W_k^{(4)} = 0$ and produces finite restricted-set $\sup/\inf$ ratios of `7223.72` (hybrid, $t_0 \to +0.148610^-$) and `409.91` (dressed, $t_0 \to -2.494984^-$) at $k/k_B = 0.20$ (and `1909.46`/`151.42` at $0.50$, `547.30`/`81.38` at $0.75$, `99.09`/`51.48` at $1.00$, `26.75` at $1.50$ dressed, `683.73` at $3.00$ dressed), while remaining unbounded (`+∞`) at dressed $k/k_B = 2.00$ ($|t_0| = 0.106353$, where $\epsilon_2 > +2$; outer restricted branch `16.06`). For $k/k_B \ge 1.50$ (hybrid) and $k/k_B \ge 5.00$ (dressed), $\mathcal{A}_4 = \mathcal{A}_4^{\rm rest} = [-t(10^{-3}), t(10^{-3})]$ with finite interior suprema.
2. **Agullo–Nelson–Ashtekar (ANA, `arXiv:1412.3524`) instantaneous zero-renormalized-$T_{\mu\nu}$ vacuum (exact tensor mode on the dressed metric):** We prove an **exact, closed-form no-go theorem at the kinetic LQC bounce** ($\eta_B = 0$): in the $\mu \to 0$ limit,
   $$\Omega_k(\eta_B) = \frac{8 K^5}{8 K^4 + 12 K^2 + 135}\,k_B, \qquad \mathrm{rad}_k(\eta_B) = -\frac{27 K^2(112 K^2 + 585)}{(8 K^4 + 12 K^2 + 135)^2}\,k_B^2 < 0 \quad \forall K = k/k_B > 0,$$
   and moreover [verify_certificates.py](file://verify_certificates.py) certifies symbolically (via a positive-orthant polynomial certificate in $K > 0$ and $d = \sqrt{K^2 + (\mu/k_B)^2} - K \ge 0$) that $\Omega_k(\eta_B) > 0$ and $\mathrm{rad}_k(\eta_B) < 0$ hold for **every $k > 0$ and every finite IR regulator mass $\mu \ge 0$**. Hence **no** isotropic quasi-free state (pure *or* mixed) makes $\langle \rho_k \rangle_{\rm ren} = \langle p_k \rangle_{\rm ren} = 0$ at $\eta_B = 0$ for any $k > 0$ or $\mu \ge 0$. Over the full continuous admissible set at $\mu = 1.0$, $P_{\rm avg}$ attains finite $\sup/\inf$ ratios of **`593.12`** ($k/k_B = 0.20$, interior peak on the narrow inner island $[0.0756, 0.0895]$; vs. `10.057` on the 41-point scan), **`44.10`** ($0.50$), **`4.68`** ($1.00$), and **`1.35`** ($2.00$), rising to **`6125.6`** at $\mu = 0.1, k/k_B = 0.20$.
3. **Original Ashtekar–Gupt QHIH Planck-interval Weyl uncertainty ball $\mathcal{B}_{\rm orig}(k)$ (`arXiv:1610.09424`, `arXiv:2107.11054`):** Formulated exactly in the Poincaré upper half-plane $\mathbb{H}^+$ as the geodesically convex intersection of closed hyperbolic disks $\bigcap_{\eta \in I} \overline{B}_{\mathbb{H}^+}(c_k(\eta), D_k)$, $\mathcal{B}_{\rm orig}(k)$ alone permits a wide envelope at $k \le k_B$ (without an extra end-of-inflation selection rule). Because the instantaneous coherent power ratio $P_{\rm coh}(t_{\rm ref}) = |\alpha_k + \beta_k e^{i\phi(t_{\rm ref})}|^2$ rotates with the late-time evaluation phase $\phi(t_{\rm ref})$ over half a mode period, we report both **phase-independent** and **physically defined post-horizon-exit** observables (for both tensor $\mathcal{P}_T$ and scalar Mukhanov–Sasaki $\mathcal{P}_{\mathcal{R}}$ perturbations) at $k/k_B = 0.20$:
   - *Phase-independent $P_{\rm avg} = 1 + 2|\beta_k|^2$:* **`[1.00, 6.94]`** (hybrid) and **`[1.00, 16.55]`** (dressed).
   - *Full-period phase-sweep band of $P_{\rm coh}^{\max}/P_{\rm coh}^{\min}(\phi)$ over $\phi \in [0, 2\pi)$:* **`[16.38, 34.49]`** (hybrid; exact phase-invariant circumradius lower bound $\ge 16.38$, Jung bound $\ge 12.65$) and **`[58.40, 223.72]`** (dressed; circumradius $\ge 58.40$, Jung $\ge 44.17$), confirmed by direct ODE evolution across half a mode period $t_{\rm eval} \in [200, 294]$.
   - *Physically defined post-horizon-exit frozen power ratios ($k/(aH) = 10^{-2}$, verified vs $10^{-3}$ to $|\Delta\phi| \le 6.6\times 10^{-7}$):* on the calibrated $N_{\rm tot} = 75$ quadratic inflationary background, **`17.74`** tensor / **`17.68`** scalar (hybrid) and **`83.82`** tensor / **`83.38`** scalar (dressed); on $N_{\rm tot} = 75$ Starobinsky inflation, **`20.84`** tensor / **`20.59`** scalar (hybrid) and **`106.99`** tensor / **`104.59`** scalar (dressed). Varying $N_{\rm tot} \in \{65, 70, 75, 80\}$ on quadratic inflation sweeps the frozen ratios across `17.7–27.5` (hybrid) and `70.7–171.6` (dressed) inside the exact phase-sweep band.
   The 4th-order adiabatic bounce state lies strictly *outside* $\mathcal{B}_{\rm orig}(k)$ for $k/k_B \le 2.0$ (hybrid) and $k/k_B \le 4.0$ (dressed). Grid convergence `(161, 3600) -> (321, 7200)` at $k/k_B = 0.20$ is $\le 2.2\times 10^{-4}$ in $P_{\rm avg}^{\max}$ and $\le 6.3\times 10^{-4}$ in $R_{\rm coh}^{\max\text{-}\phi}$, `arXiv:2107.11054`'s cutoff $\rho_{\rm cut} = 10^{-4}\,\rho_{\rm Pl}$ agrees to `< 1.1e-4`, and an independent zero-ray-shooting exact 2D circle-intersection audit ([verify_certificates.py](file://verify_certificates.py)) confirms `qhih_ball.csv` to $\le 1.8\times 10^{-4}$ ($P_{\rm avg}^{\max}$) and $\le 6.5\times 10^{-4}$ (coherent ratios).
4. **NO-AHD asymptotic Riccati series & exact Pöschl–Teller (PT) benchmark (`arXiv:2005.10194`, `arXiv:2307.06813`, `arXiv:2605.14657`):** Using 50-digit `mpmath` Taylor jets up to $n = 16$, we verify the exact hypergeometric PT NO-AHD solution (`2307.06813` Eq. 51, written in the $h_- = -\overline{h_+}$ convention satisfying $h_-' = -(k^2+s+h_-^2)$) satisfies its Riccati ODE to $\le 3.95 \times 10^{-51}$, while converting the $h_+$ asymptotic recurrence (`2005.10194` Eqs. 8, 14, 36; `2307.06813` Eq. 40) consistently via $\mu_k'/\mu_k = -\overline{h_+} = h_-$. All odd coefficients $\gamma_{2m+1}(0) = 0$ by bounce time-reversal symmetry, and even $|\gamma_{2m}(0)|$ diverge factorially (`3.43` $\to$ `5.58e24` hybrid, `10.30` $\to$ `4.56e26` dressed). Against the exact PT NO-AHD solution, optimal truncation is $n^* = 0$ for $k/k_B \le 2.0$ (min relative error `1.49` at $k/k_B = 0.50$, `0.271` at $1.00$, `0.0395` at $2.00$), rising to $n^* = 2$ (`7.74e-3`) at $3.00$, $n^* = 6$ (`2.70e-4`) at $5.00$, and $n^* = 10$ (`1.68e-6`) at $8.00$. Direct truncation of the kinetic-bounce Riccati series at $t_0 = 0$ fails catastrophically for $k/k_B \le 2.0$. **Crucial fairness comparison:** actual NO-AHD papers (`2307.06813`, `2605.14657`) match the *exact* hypergeometric PT NO-AHD state at the bounce end ($t_m = 0.4\,t_{\rm Pl}$). Scanning $t_m \in \{0.1, 0.2, 0.4, 0.6, 1.0, 2.0\}$ with the exact PT solution reduces matching-instant sensitivity dramatically to phase-independent $P_{\rm avg}$ ratio **`1.3218`** at $k/k_B = 0.20$, **`1.0313`** at $0.50$, and **`1.0033`** at $1.00$, while the coherent ratio spans **`[1.099, 2.329]`** across late-time phases (`1.809` tensor / `1.797` scalar quadratic; `2.226` tensor / `2.202` scalar Starobinsky after horizon exit at $k/k_B = 0.20$)—much tighter than adiabatic or QHIH, yet retaining a non-negligible residual dependence on $t_m$.

*(Five printed typos encountered directly in `arXiv:1412.3524` App. A Eqs. 36–37 are documented neutrally in Section 2; all computations use first-principles verified equations.)*

---

## 0. Common Background, Mode Equations, and Numerical Validation

### 0.1 Conventions and Kinetic-Dominated Planck Background

All calculations use natural Planck units $G = \hbar = c = 1$ ($\kappa = 8\pi$, $m_{\rm Pl} = 1$), Barbero–Immirzi critical density $\rho_c = 0.41$, bounce scale factor $a_B = 1$, and tensor/scalar mode equation in conformal time $\eta$ ($d\eta = dt / a$):
$$\mu_k''(\eta) + \bigl(k^2 + s(\eta)\bigr)\mu_k(\eta) = 0, \qquad \mu_k \mu_k'^* - \mu_k' \mu_k^* = +i.$$
On a kinetic-dominated flat effective LQC bounce,
$$\rho(t) = \frac{\rho_c}{u(t)}, \qquad a(t) = u(t)^{1/6}, \qquad H(t) = \frac{8\pi\rho_c t}{u(t)}, \qquad u(t) = 1 + 24\pi\rho_c t^2,$$
with exact tensor effective masses:
$$s_{\rm hyb}(t) = \frac{8\pi}{3}\,a^2\rho = k_B^2\,u(t)^{-2/3}, \qquad s_{\rm dr}(t) = s_{\rm hyb}(t)\!\left(1 - \frac{4}{u(t)}\right).$$
In hybrid LQC $s_{\rm hyb}(0) = +k_B^2 > 0$, whereas in the dressed-metric approach $s_{\rm dr}^{(t)} = -a''/a = s_{\rm hyb}(1 - 4/u)$ is tachyonic at the bounce ($s_{\rm dr}(0) = -3 k_B^2$), crossing zero at $u = 4$ ($t = \sqrt{3}\,t_{1/2}$).

Key calibrated scales (`results.json["constants"]`):
- $k_B = 1.8533235$,
- $t_{1/2} = (24\pi\rho_c)^{-1/2} = 0.1798571$, $\eta_{1/2} = 0.1722268$,
- $t(\rho/\rho_c = 10^{-2}) = 1.789555$, $t(10^{-3}) = 5.684735$, $t(\rho = 10^{-4}\,\rho_{\rm Pl}) = 11.515067$, $t(\rho/\rho_c = 10^{-4}) = 17.984808$,
- late kinetic matching time $t_{\rm ref} = 200.0$ ($\rho/\rho_c \approx 8.1\times 10^{-7}$).

### 0.2 Full Quadratic and Starobinsky Calibration ($N_{\rm tot} = 75$)

To verify kinetic domination throughout the Planck era ($\rho/\rho_c \ge 10^{-4}$), verify Planck-era scalar-vs-tensor equivalence, and provide physically defined inflationary backgrounds for post-horizon-exit spectra in Sections 3 and 4, we integrate both quadratic ($V = \frac{1}{2} m^2 \phi^2$, $m = 1.21\times 10^{-6}$) and Starobinsky ($V = \frac{3m^2}{32\pi}(1 - e^{-\sqrt{16\pi/3}\,\phi})^2$, $m = 2.6\times 10^{-6}$) models with a singularity-free two-stage `DOP853` integrator (Stage 1 on $[0, 500]$ evolves $H$ directly via Raychaudhuri; Stage 2 on $[500, t_{\rm end}]$ imposes the exact algebraic Friedmann constraint).

| Model | $m$ | $\phi_B$ | $N_{\rm tot}$ | $t_{\rm end}$ | $\max|a/a_{\rm kin}-1|$ | $\max|\rho/\rho_{\rm kin}-1|$ | $\max|U/s_{\rm hyb}^{(t)}|$ | $\max|\mathcal{V}/s_{\rm dr}^{(t)}|$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Quadratic | $1.21\times 10^{-6}$ | `1.099591` | `75.0002` | `1.621e+07` | `3.11e-09` | `4.04e-08` | `1.20e-06` | `1.35e-06` |
| Starobinsky | $2.60\times 10^{-6}$ | `-1.417330` | `75.0014` | `5.669e+07` | `1.17e-07` | `4.66e-07` | `7.85e-06` | `1.73e-06` |

All Planck-era deviations remain $< 8\times 10^{-6}$. Furthermore, in the GR limit ($\rho \ll \rho_c$) we verify symbolically that $s_{\rm hyb}^{(s)} = s_{\rm hyb}^{(t)} + U$ and $s_{\rm dr}^{(s)} = s_{\rm dr}^{(t)} + \mathcal{V}$ (with $+\sqrt{96\pi/\rho}\,\dot\phi\,V_{,\phi}$) equal the exact Mukhanov–Sasaki mass $-z''/z$ ($z = a\dot\phi/H$) identically—with all apparent $1/\dot\phi$ terms cancelling so scalar modes evolve regularly across the inflaton turnaround $\dot\phi = 0$ prior to slow-roll inflation.

### 0.3 Power-Ratio Diagnostics and Numerical Validation

For any normalized initial state $(\mu_k(t_0), \mu_k'(t_0))$, we propagate with the real symplectic fundamental matrix $T(t_0 \to t_{\rm ref}) \in SL(2,\mathbb{R})$ and project onto the 4th-order adiabatic reference mode $u_{\rm BD}(t_{\rm ref})$ to obtain time-independent Bogoliubov coefficients $(\alpha_k, \beta_k)$ with $|\alpha_k|^2 - |\beta_k|^2 = 1$, i.e., $\tilde\mu_k(t) = \alpha_k u_{\rm BD}(t) + \beta_k u_{\rm BD}^*(t)$ for all $t \ge t_{\rm ref}$. We track:
- **Phase-averaged power ratio (particle-number measure):** $P_{\rm avg}(k) \equiv |\alpha_k|^2 + |\beta_k|^2 = 1 + 2|\beta_k|^2$ (strictly $\ge 1$, independent of both $t_{\rm ref}$ and the inflationary continuation).
- **Phase-dependent / post-horizon-exit coherent power ratio:** Because the linear mode equation is real, at any later time $t_{\rm eval} \ge t_{\rm ref}$ the exact modulus-squared ratio relative to the evolved Bunch–Davies mode $u_{\rm BD}(t_{\rm eval})$ is
  $$P_{\rm coh}(k; t_{\rm eval}) \equiv \frac{|\tilde\mu_k(t_{\rm eval})|^2}{|u_{\rm BD}(t_{\rm eval})|^2} = \left|\alpha_k + \beta_k\, e^{i\phi(t_{\rm eval})}\right|^2, \qquad \phi(t_{\rm eval}) \equiv -2\arg u_{\rm BD}(t_{\rm eval}) \pmod{2\pi}.$$
  At a sub-horizon kinetic time $t_{\rm ref}$, $\phi(t_{\rm ref})$ rotates by $2\pi$ per half mode period ($\Delta\eta = \pi/k$), making $P_{\rm coh}(t_{\rm ref})$ evaluation-time dependent. Carrying $u_{\rm BD}$ through slow-roll inflation (via the exact Ermakov–Pinney phase-amplitude ODE down to $k/(aH)=20$, switching seamlessly to the direct mode ODE across horizon exit to $k/(aH)=10^{-2}$) freezes $\phi(t_{\rm eval}) \to \Phi_{\rm freeze}(k)$ once $k \ll aH$, yielding the physically defined, time-independent frozen primordial tensor ($\mathcal{P}_T$) and scalar ($\mathcal{P}_{\mathcal{R}}$) power spectrum ratios relative to Bunch–Davies.

| Validation check | Hybrid | Dressed |
|---|---:|---:|
| $t_{\rm ref} = 200 \to 400$ relative shift in $P_{\rm avg}$ ($k = k_B$, bounce 0th-order state) | `8.43e-14` | `2.08e-13` |
| Determinant / Wronskian error at $t_{\rm ref} = 200$ (`rtol=1e-11`) | `6.68e-12` | `3.52e-12` |
| ODE tolerance tightening `1e-10 -> 1e-13`: $|\det T - 1|$ | `4.13e-11 -> 1.14e-13` | `2.13e-11 -> 4.33e-14` |
| ODE tolerance tightening `1e-10 -> 1e-13`: $\max|T_{10} - T_{13}|$ | `5.73e-10` | `5.97e-10` |
| Independent implicit `Radau` vs. `DOP853` ($0\to 200$, $k = 0.2\,k_B$, [verify_certificates.py](file://verify_certificates.py)) | `3.55e-12` | `2.66e-12` |
| Fast float64 vs. 50-digit `mpmath` jet max relative error | `8.12e-14` | `8.12e-14` |
| Tensor freezing $|\Delta\Phi_{\rm freeze}|$ from $k/(aH) = 10^{-2} \to 10^{-3}$ (quad / Star, $k/k_B \in \{0.2, 1.0\}$) | `6.22e-07` / `6.65e-07` | *(hyb–dr post-$t_{\rm ref}$: `1.80e-08`)* |
| Scalar freezing $|\Delta\Phi_{\rm freeze}|$ from $k/(aH) = 10^{-2} \to 10^{-3}$ (quad / Star, $0.2\,k_B$) | `5.67e-07` / `5.54e-07` | *(hyb–dr post-$t_{\rm ref}$: `1.80e-08`)* |
| Ermakov–Pinney vs. brute-force direct mode ODE $|\Delta\Phi_{\rm freeze}|$ (quad, $0.2, 1.0\,k_B$) | `1.85e-09`, `1.05e-08` | — |
| Direct $t=0 \to t_{\rm freeze}$ vs. spliced kinetic($0\to 200$)+inflationary($200\to t_{\rm freeze}$) rel. diff (quad, $0.2\,k_B$) | `5.43e-07` (T), `1.21e-07` (S) | — |
| Bogoliubov $|\beta|^2$ between $u_{\rm BD}(t_{\rm ref}=200)$ and slow-roll de Sitter BD at $k/(aH)=50$ (quad, $0.2\,k_B$) | `4.86e-13` | — |

---

## 1. Proposal 1 — 4th-Order Adiabatic Vacuum at $\eta_0$

### 1.1 Natural Admissible Set $\mathcal{A}_4(k)$, Extra $W_{4,\rm sq} > 0$ Cut, and Convention Comparison

We construct the Parker–Fulling linear-truncation 4th-order adiabatic frequency $W_k^{(4)}(\eta_0)$ using exact 50-digit `mpmath` truncated Taylor jets of $s(\eta)$, keeping strictly terms of adiabatic orders $0, 2, 4$:
$$\omega_k^2 = k^2 + s(\eta), \qquad (W_k^{(2)})^2 = \omega_k^2(1 + \epsilon_2), \qquad W_{4,\rm sq} \equiv \omega_k^2(1 + \epsilon_2 + \epsilon_4),$$
$$W_k^{(4)} = \omega_k\!\left(1 + \tfrac{1}{2}\epsilon_2 + \tfrac{1}{2}\epsilon_4 - \tfrac{1}{8}\epsilon_2^2\right), \qquad \mu_0 = \frac{1}{\sqrt{2 W_k^{(4)}}}, \qquad \mu_0' = \left(-i W_k^{(4)} - \frac{W_k^{(4)\prime}}{2 W_k^{(4)}}\right)\mu_0.$$
Because $W_{4,\rm sq}$ does **not** enter the linear-truncation initial data $(\mu_0, \mu_0')$, we take as our primary **natural continuous admissible set** over the bounce-centered Planck window $t_0 \in [-t(10^{-3}), +t(10^{-3})] = [-5.684735, +5.684735]$ ($\rho(t_0)/\rho_c \in [10^{-3}, 1]$) the domain where the 0th-, 2nd-, and linear-truncation 4th-order adiabatic frequencies are positive:
$$\mathcal{A}_4(k) \equiv \left\{ t_0 \in [-t(10^{-3}), +t(10^{-3})] \;\middle|\; \omega_k^2(t_0) > 0,\;\; (W_k^{(2)})^2(t_0) > 0,\;\; W_k^{(4)}(t_0) > 0 \right\},$$
and contrast it explicitly with the **restricted set** obtained by imposing the extra squared-frequency positivity cut $W_{4,\rm sq} > 0$:
$$\mathcal{A}_4^{\rm rest}(k) \equiv \mathcal{A}_4(k) \cap \left\{ W_{4,\rm sq}(t_0) > 0 \right\}.$$
Because $s(-t) = s(t)$, both sets are symmetric under $t_0 \mapsto -t_0$ and decompose into finitely many open/half-open intervals. We locate every connected component via a 10,001-point `sinh`-clustered bracket scan on $[0, t(10^{-3})]$ (minimum spacing $< 10^{-4}$ near $t=0$), refine every open boundary root to 14+ digits with 50-digit `mpmath` bisection (independently certified at 60 digits in SymPy in [verify_certificates.py](file://verify_certificates.py) across all 16 natural $W_k^{(4)}=0$ roots and all 10 restricted $W_{4,\rm sq}=0$ roots to $\max|\Delta t| \le 1.08\times 10^{-16}$), refine interior extrema via bounded Brent optimization, and evaluate finite restricted-edge limits directly in 50-digit `mpmath` (verified against $t_{\rm edge} \pm 10^{-8}$ to $< 7.4\times 10^{-6}$).

**Why $\sup P_{\rm avg} = +\infty$ on $\mathcal{A}_4(k)$ and why adding $W_{4,\rm sq} > 0$ yields finite restricted-set factors:**
- *Transverse zeros of $W_k^{(4)}$ on $\mathcal{A}_4(k)$ (exact closed-form divergence proof):* Whenever an open boundary root of $\mathcal{A}_4(k)$ is a simple transverse zero $W_k^{(4)}(t_{\rm edge}) = 0$ ($W_k^{(4)\prime}(t_{\rm edge}) \neq 0$) with $\omega_k^2(t_{\rm edge}) > 0$ and $(W_k^{(2)})^2(t_{\rm edge}) > 0$, the initial derivative blows up as $|\mu_0'| \sim |W_k^{(4)\prime}| / (2\sqrt{2}\,[W_k^{(4)}]^{3/2}) \propto |t_0 - t_{\rm edge}|^{-3/2}$, forcing the exact asymptotic law
  $$P_{\rm avg}(t_0) = C_{\rm exact}(t_{\rm edge})\,|t_0 - t_{\rm edge}|^{-3} + O(|t_0 - t_{\rm edge}|^{-2}), \qquad C_{\rm exact}(t_{\rm edge}) = \frac{a(t_{\rm edge})^2\,\left|T_{01}(t_{\rm edge}\to t_{\rm ref})\,u_{\rm BD}'(t_{\rm ref}) - T_{11}(t_{\rm edge}\to t_{\rm ref})\,u_{\rm BD}(t_{\rm ref})\right|^2}{4\,\left|dW_k^{(4)}/dt(t_{\rm edge})\right|} > 0,$$
  where strict positivity $C_{\rm exact} > 0$ is **guaranteed identically** at every transverse zero because $\det T = 1 \implies (T_{01}, T_{11}) \in \mathbb{R}^2 \setminus \{(0,0)\}$ while the Wronskian $u_{\rm BD} u_{\rm BD}'^* - u_{\rm BD}' u_{\rm BD}^* = +i \neq 0$ makes $\mathrm{Re}(u_{\rm BD}, u_{\rm BD}')$ and $\mathrm{Im}(u_{\rm BD}, u_{\rm BD}')$ linearly independent. As certified across **all 32 signed edges** ($\pm$ of all 16 natural $W_k^{(4)}=0$ roots) in [verify_certificates.py](file://verify_certificates.py) ($\min C_{\rm exact} = 1.803\times 10^{-5} > 0$, matching direct $\Delta t = 10^{-7}$ ODE propagation to $\le 4.60\times 10^{-6}$; post-horizon-exit frozen coherent power $P_{\rm coh}(\Phi_{\rm freeze})$ likewise diverges as $\Delta t^{-3}$ on all $k = 0.20\,k_B$ edges for both tensor and scalar modes on quadratic and Starobinsky inflation), $\sup_{\mathcal{A}_4} P_{\rm avg} = +\infty$ holds on **all four** infrared hybrid modes ($k/k_B \in \{0.20, 0.50, 0.75, 1.00\}$, below the exact threshold $k_{\rm crit,hyb}^{\rm lin} = 1.028766\,k_B$ where $\min_t W_k^{(4)}(t) = 0$ at $|t| = 0.173243$) and **all seven** dressed modes with $k/k_B \le 3.00$ (below the exact algebraic bounce threshold $k_{\rm crit,dr}^{\rm lin} = 3.492551\,k_B$, unique root $> \sqrt{3}$ of $8K^8 - 96K^6 + 324K^4 - 3942K^2 - 2997 = 0$ at $t_0 = 0$; in the narrow off-grid dressed band $k/k_B \in (2.1770, 2.6250)$, $(W_k^{(2)})^2 > 0$ temporarily masks the inner $W_k^{(4)} = 0$ zero on $\mathcal{A}_4$, up to the exact double-edge $(W_k^{(2)})^2 = W_k^{(4)} = 0 \iff (\epsilon_2 = -1, \epsilon_4 = -\tfrac{3}{4})$ at $k/k_B = 2.625048, |t| = 0.035012$).
- *Mechanism of the extra $W_{4,\rm sq} > 0$ cut on $\mathcal{A}_4^{\rm rest}(k)$:* Because $W_{4,\rm sq}$ and $(W_k^{(4)})^2$ differ at adiabatic orders $\ge 6$, on any locus $W_{4,\rm sq} = 0 \iff 1 + \epsilon_2 + \epsilon_4 = 0$ we have the exact identity (certified symbolically in [verify_certificates.py](file://verify_certificates.py)):
  $$\frac{W_k^{(4)}}{\omega_k} = 1 + \frac{1}{2}(\epsilon_2 + \epsilon_4) - \frac{1}{8}\epsilon_2^2 = \frac{4 - \epsilon_2^2}{8}.$$
  Hence whenever $|\epsilon_2| < 2$ at the $W_{4,\rm sq} = 0$ crossing, $W_{4,\rm sq}$ vanishes strictly *before* $W_k^{(4)}$ reaches zero, cutting off $\mathcal{A}_4^{\rm rest}(k)$ while $W_k^{(4)} > 0$ is still strictly positive and thereby making the restricted-set supremum finite (`7223.72` hybrid, `409.91` dressed at $k/k_B = 0.20$). Only where $\epsilon_2 > +2$ (which happens on the dressed inner island for $k/k_B \in (\sqrt{3}, 2.059006)$, including $k = 2.00\,k_B$) does $W_k^{(4)}$ cross zero before $W_{4,\rm sq}$, leaving $\sup_{\mathcal{A}_4^{\rm rest}} P_{\rm avg} = +\infty$ even on the restricted set.
- *Dropping $(W_k^{(2)})^2 > 0$ (minimal set $\mathcal{A}_4^{\rm min}(k) = \{\omega_k^2 > 0,\; W_k^{(4)} > 0\}$):* Checking all 18 `(approach, k/k_B)` pairs (`results.json["part1_adiabatic4_criterion_robustness_no_W2sq"]`) shows that dropping $(W_k^{(2)})^2 > 0$ leaves both $\mathcal{A}_4(k)$ and $\mathcal{A}_4^{\rm rest}(k)$ **identical** on 17 of 18 pairs, and on the sole remaining pair (dressed $k/k_B = 2.00$) merely extends the inner island from $(0.045784, 0.106353)$ to $(0.022227, 0.106353)$ while preserving the same divergences. Thus **every single infimum and supremum in Table 1.2 is invariant** to whether $(W_k^{(2)})^2 > 0$ is imposed (and on $\mathcal{A}_4^{\rm min}$ the off-grid dressed gap $(2.1770, 2.6250)$ also disappears).
- *Alternative square-root convention ($W_k^{(4),\mathrm{sqrt}} \equiv \sqrt{W_{4,\rm sq}}$):* If one defines the state using $\sqrt{W_{4,\rm sq}}$ so that $W_{4,\rm sq} > 0$ *is* required by the initial data itself, then $W_k^{(4),\mathrm{sqrt}} \to 0^+$ at every simple zero of $W_{4,\rm sq}$ (forcing $P_{\rm avg} \propto |t_0 - t_{\rm edge}|^{-5/2} \to +\infty$, verified directly via ODE propagation in [verify_certificates.py](file://verify_certificates.py)), yielding $\sup P_{\rm avg} = +\infty$ across the even wider ranges $k < k_{\rm crit,hyb}^{\rm sqrt} = 1.294477\,k_B$ (hybrid, $|t| = 0.160339$) and $k < k_{\rm crit,dr}^{\rm sqrt} = 3.810008\,k_B$ (dressed, exact bounce root of $2K^8 - 24K^6 + 54K^4 - 1755K^2 - 1296 = 0$). Likewise, the unexpanded iterative convention $W_k^{(4),\rm iter} = [\omega_k^2 - W_k^{(2)\prime\prime}/(2W_k^{(2)}) + \frac{3}{4}(W_k^{(2)\prime}/W_k^{(2)})^2]^{1/2}$ diverges in both approaches at $k = 0.20\,k_B$ (via $(W_k^{(2)})^2 \to 0^+$ at $|t_0| = 0.597953$ and $1.614993$ in hybrid, driving $P_{\rm avg} \propto \Delta t^{-1} \to +\infty$, and via $(W_k^{(4),\rm iter})^2 \to 0^+$ at $|t_0| = 2.198161$ in dressed, driving $P_{\rm avg} \propto \Delta t^{-5/2} \to +\infty$, certified at 60 digits in [verify_certificates.py](file://verify_certificates.py)). Thus **every 4th-order adiabatic convention examined here has an unbounded infrared supremum in both hybrid and dressed-metric LQC** (even if the real part of $\mu_0'/\mu_0$ is truncated strictly to adiabatic order 3, $g_3 = -\omega_k'/(2\omega_k) - \tfrac{1}{4}\epsilon_2'$, eliminating the $W_k^{(4)\prime}/W_k^{(4)}$ pole, the normalization $\mu_0 = (2 W_k^{(4)})^{-1/2}$ alone still drives $P_{\rm avg} \propto |t_0 - t_{\rm edge}|^{-1} \to +\infty$ at the exact same $W_k^{(4)} = 0$ roots, verified directly in [verify_certificates.py](file://verify_certificates.py)); finite infrared suprema arise solely from imposing an extra $W_{4,\rm sq} > 0$ cut on the linear-truncation state.

### 1.2 Continuous Suprema on $\mathcal{A}_4(k)$ vs. Restricted-Set Factors on $\mathcal{A}_4^{\rm rest}(k)$

From [adiabatic4_summary.csv](file://adiabatic4_summary.csv), we report the primary **natural admissible set $\mathcal{A}_4(k)$** ($\omega_k^2 > 0$, $(W_k^{(2)})^2 > 0$, $W_k^{(4)} > 0$) side by side with the **restricted set $\mathcal{A}_4^{\rm rest}(k)$** (adding the extra $W_{4,\rm sq} > 0$ cut; positive-$t_0$ intervals shown, mirrored symmetrically to $[-t(10^{-3}), 0]$):

| Approach | $k/k_B$ | $\mathcal{A}_4$ frac | $\mathcal{A}_4(k)$ positive-$t_0$ intervals (natural) | $W_k^{(4)}=0$ div. edges | $\mathcal{A}_4$ $P_{\rm avg}^{\inf}$ | $\mathcal{A}_4$ $\sup/\inf$ | $\mathcal{A}_4^{\rm rest}$ ($+W_{4,\rm sq}>0$) $\sup/\inf$ *(at $t_0$)* |
|---|---:|---:|---|---|---:|---:|---|
| Hybrid | `0.20` | `0.7340` | `[0, 0.156417); (1.668355, 5.684735]` | `0.156417; 1.668355` | `1.01042` | **`+∞`** | `7223.72` *(at `+0.148610`, $W_{4,\rm sq}=0$)* |
| Hybrid | `0.50` | `0.9288` | `[0, 0.137949); (0.542461, 5.684735]` | `0.137949; 0.542461` | `1.00000` | **`+∞`** | `1909.46` *(at `+0.128960`, $W_{4,\rm sq}=0$)* |
| Hybrid | `0.75` | `0.9631` | `[0, 0.129102); (0.338734, 5.684735]` | `0.129102; 0.338734` | `1.00000` | **`+∞`** | `547.30` *(at `+0.115779`, $W_{4,\rm sq}=0$)* |
| Hybrid | `1.00` | `0.9902` | `[0, 0.150255); (0.206043, 5.684735]` | `0.150255; 0.206043` | `1.00000` | **`+∞`** | `99.09` *(at `+0.114026`, $W_{4,\rm sq}=0$)* |
| Hybrid | `1.50` | `1.0000` | `[0, 5.684735]` | — | `1.00000` | `2.340` | `2.340` *(same: interior `-0.085446`)* |
| Hybrid | `2.00` | `1.0000` | `[0, 5.684735]` | — | `1.00000` | `1.128` | `1.128` *(same: interior `-0.061898`)* |
| Hybrid | `3.00` | `1.0000` | `[0, 5.684735]` | — | `1.00000` | `1.003` | `1.003` *(same: interior `-0.051246`)* |
| Hybrid | `5.00` | `1.0000` | `[0, 5.684735]` | — | `1.00000` | `1.00001` | `1.00001` *(same: interior `-0.048457`)* |
| Hybrid | `8.00` | `1.0000` | `[0, 5.684735]` | — | `1.00000` | `1.00000` | `1.00000` *(same: interior `-0.286958`)* |
| Dressed | `0.20` | `0.6251` | `(2.131021, 5.684735]` | `2.131021` | `1.00642` | **`+∞`** | `409.91` *(at `-2.494984`, $W_{4,\rm sq}=0$)* |
| Dressed | `0.50` | `0.8221` | `(1.011357, 5.684735]` | `1.011357` | `1.00000` | **`+∞`** | `151.42` *(at `-1.148277`, $W_{4,\rm sq}=0$)* |
| Dressed | `0.75` | `0.8712` | `(0.731922, 5.684735]` | `0.731922` | `1.00000` | **`+∞`** | `81.38` *(at `-0.827532`, $W_{4,\rm sq}=0$)* |
| Dressed | `1.00` | `0.9003` | `(0.566634, 5.684735]` | `0.566634` | `1.00000` | **`+∞`** | `51.48` *(at `-0.639110`, $W_{4,\rm sq}=0$)* |
| Dressed | `1.50` | `0.9350` | `(0.369464, 5.684735]` | `0.369464` | `1.00000` | **`+∞`** | `26.75` *(at `-0.417877`, $W_{4,\rm sq}=0$)* |
| Dressed | `2.00` | `0.9690` | `(0.045784, 0.106353); (0.236897, 5.684735]` | `0.106353; 0.236897` | `1.00000` | **`+∞`** | **`+∞`** *(inner `-0.106353`; outer `16.06` at `-0.276421`)* |
| Dressed | `3.00` | `0.9942` | `(0.033102, 5.684735]` | `0.033102` | `1.00000` | **`+∞`** | `683.73` *(at `-0.037253`, $W_{4,\rm sq}=0$)* |
| Dressed | `5.00` | `1.0000` | `[0, 5.684735]` | — | `1.00000` | `1.011` | `1.011` *(same: interior `-0.033041`)* |
| Dressed | `8.00` | `1.0000` | `[0, 5.684735]` | — | `1.00000` | `1.00002` | `1.00002` *(same: interior `-0.431042`)* |

**Direct $\Delta t^{-3}$ divergence verification at $k/k_B = 0.20$ and dressed $k/k_B = 2.00$ (`results.json["part1_adiabatic4_divergence_checks"]`, [verify_certificates.py](file://verify_certificates.py)):** Approaching every $W_k^{(4)} = 0$ boundary by $\Delta t \in \{10^{-4}, 10^{-5}, 10^{-6}, 10^{-7}, 10^{-8}\}$ confirms exact $P_{\rm avg} \sim C\,\Delta t^{-3} \to +\infty$ scaling in 50-digit `mpmath` + `DOP853`:
- *Hybrid $k/k_B = 0.20$:* inner edge $|t_{\rm edge}| = 0.156416864302$ ($\omega_k^2 = 2.4970 > 0$, $(W_k^{(2)})^2 = 5.0812 > 0$, $W_{4,\rm sq} = -1.8283 < 0$, $dW_k^{(4)}/d\eta = \mp 70.7078$) gives $C = 3.379\times 10^{-3}$ ($t_0 \to +0.156417^-$, $P_{\rm avg}(10^{-8}) = 3.379\times 10^{21}$) and $1.649\times 10^{-3}$ ($t_0 \to -0.156417^+$); outer edge $|t_{\rm edge}| = 1.668355446587$ ($\omega_k^2 = 0.3123 > 0$, $(W_k^{(2)})^2 = 0.00586 > 0$, $W_{4,\rm sq} = -0.2371 < 0$, $dW_k^{(4)}/d\eta = \pm 1.3868$) gives $C = 1.8770$ ($t_0 \to +1.668355^+$, $P_{\rm avg}(10^{-8}) = 1.877\times 10^{24}$) and $1.3450$ ($t_0 \to -1.668355^-$).
- *Dressed $k/k_B = 0.20$:* edge $|t_{\rm edge}| = 2.131020790551$ ($\omega_k^2 = 0.2604 > 0$, $(W_k^{(2)})^2 = 0.0751 > 0$, $W_{4,\rm sq} = -0.2274 < 0$, $dW_k^{(4)}/d\eta = \pm 1.8587$) gives $C = 17.2886$ ($t_0 \to -2.131021^-$, $P_{\rm avg}(10^{-8}) = 1.729\times 10^{25}$) and $1.8420$ ($t_0 \to +2.131021^+$).
- *Dressed $k/k_B = 2.00$:* on $\mathcal{A}_4$, **both** branches diverge—inner edge $|t_{\rm edge}| = 0.106352858693$ ($W_{4,\rm sq} = +10.046 > 0$, $dW_k^{(4)}/d\eta = \mp 2239.15$, $C = 2.623\times 10^{-5}$ at $-0.106353^+$ and $1.803\times 10^{-5}$ at $+0.106353^-$) **and** outer edge $|t_{\rm edge}| = 0.236897$ ($W_{4,\rm sq} < 0$, $C = 1.305\times 10^{-3}$ at $-0.236897^-$ and $7.164\times 10^{-4}$ at $+0.236897^+$). On $\mathcal{A}_4^{\rm rest}$, the inner edge still diverges (belonging to the continuous restricted-set unbounded band $k/k_B \in (\sqrt{3},\; 2.0590056628)$ certified symbolically in [verify_certificates.py](file://verify_certificates.py), bounded above by the exact double-edge $W_{4,\rm sq} = W_k^{(4)} = 0 \iff (\epsilon_2 = +2, \epsilon_4 = -3)$ at $k_{\max}/k_B = 2.059005662816, |t| = 0.1186739660$), while the outer branch is cut at $W_{4,\rm sq} = 0$ ($|t_0| = 0.276421$) to the finite restricted factor `16.0628`.

**Uniform-grid behavior and window-cutoff sensitivity at $k/k_B = 0.20$ ([adiabatic4_grid_convergence.csv](file://adiabatic4_grid_convergence.csv), `results.json["part1_adiabatic4_cutoff_sensitivity_k02"]`):**

| Criterion / Approach | $N = 41$ (adm.) | $N = 81$ (adm.) | $N = 161$ (adm.) | $N = 401$ (adm.) | $N = 801$ (adm.) | Continuous $\sup/\inf$ ($\rho_{\rm cut}=10^{-3}$) | $\rho_{\rm cut}=10^{-2}$ / $10^{-4}$ |
|---|---:|---:|---:|---:|---:|---:|---|
| Natural $\mathcal{A}_4$, Hybrid | `3.67e4` (`31/41`) | `3.67e4` (`61/81`) | `3.67e4` (`119/161`) | `2.88e6` (`295/401`) | `5.14e9` (`589/801`) | **`+∞`** ($0.156417;\,1.668355$) | **`+∞`** / **`+∞`** |
| Natural $\mathcal{A}_4$, Dressed | `6.26e3` (`26/41`) | `3.99e10` (`52/81`) | `3.99e10` (`102/161`) | `3.99e10` (`252/401`) | `3.99e10` (`502/801`) | **`+∞`** ($2.131021$) | *empty* / **`+∞`** |
| Restricted $\mathcal{A}_4^{\rm rest}$, Hybrid | `28.63` (`27/41`) | `1190.88` (`55/81`) | `1190.98` (`107/161`) | `1190.98` (`267/401`) | — | `7223.72` ($+0.148610^-$) | `845.84` / `7298.86` |
| Restricted $\mathcal{A}_4^{\rm rest}$, Dressed | `258.72` (`24/41`) | `258.77` (`46/81`) | `258.77` (`90/161`) | `390.13` (`226/401`) | — | `409.91` ($-2.494984^-$) | *empty* / `412.54` |

*(On $\mathcal{A}_4$, uniform grids grow without bound as grid points land closer to the $W_k^{(4)} = 0$ roots—for dressed $N = 81$ onward, the grid point $t = -2.131776$ happens to sit just $7.55\times 10^{-4}$ from $-2.131021$, immediately producing `3.99e10`. Tightening the window to $\rho_{\rm cut} = 10^{-2}\rho_c$ keeps hybrid unbounded on $\mathcal{A}_4$ while leaving zero admissible dressed instants, and widening to $\rho_{\rm cut} = 10^{-4}\rho_c$ leaves both unbounded on $\mathcal{A}_4$ and shifts the restricted-set factors by `< 1.1%`.)*

---

## 2. Proposal 2 — ANA (`1412.3524`) Zero-Renormalized-$T_{\mu\nu}$ Vacuum

Agullo, Nelson, and Ashtekar (`arXiv:1412.3524`, PRD 91, 064051) prove that at a fixed instant $\eta_0$ there exists *at most one* homogeneous isotropic vacuum making every mode's contribution to the 4th-order adiabatically renormalized energy density and pressure vanish: $\langle \rho_k \rangle = C_\rho(\eta_0, k, \mu)$ and $\langle p_k \rangle = C_p(\eta_0, k, \mu)$. For a massless minimally coupled scalar ($\xi = 0, m = 0$), the mode equation is **exact** for tensor modes on the dressed metric ($s_{\rm dr} = -a''/a$). Setting $\varphi_k(\eta_0) = [a\sqrt{2\Omega_k}]^{-1}$ and $\varphi_k'(\eta_0) = (-i\Omega_k + \frac{1}{2}V_k - \frac{a'}{a})\varphi_k(\eta_0)$ (`1412.3524` Eq. 16) gives (`1412.3524` Eqs. 22–25):
$$\Omega_k(\eta_0) = \frac{k^2}{3 a^4 (C_\rho - C_p)} > 0, \qquad \left(\frac{V_k}{2} - \frac{a'}{a}\right)^2 = \mathrm{rad}_k(\eta_0) \equiv 4 a^4 C_\rho \Omega_k - \Omega_k^2 - k^2 \ge 0.$$

### 2.1 First-Principles Verification (and Printed Appendix A Typos)

Inspecting `arXiv:1412.3524` Appendix A Eqs. (36)–(37) for $C_\rho^{(m=0)}$ and $C_p^{(m=0)}$ reveals five printing typos: Eq. (36) omits the square on $(1-6\xi)$ multiplying $H_{00}^{(1)}$ and prints $27\mu^6 a'^4$ and $\mu^4 a^2$ in dimensionally mismatched positions, while Eq. (37) prints $-72\mu^8 a'^4(-7+32\xi)$ and $\mu a^2(-5+24\xi)$. Rather than copying those printed expressions, we derive $C_\rho^{(m=0)}, C_p^{(m=0)}$ (orders $0, 2$ at $m=0$ and order $4$ at IR regulator mass $\mu$) directly via exact 50-digit `mpmath` adiabatic-order Taylor-jet recursion, verifying:
- **Order-by-order covariant conservation** $\frac{d}{d\eta}\rho^{(n)} + 3\frac{a'}{a}(\rho^{(n)} + p^{(n)}) = 0$: max residual across all scans = **`6.41e-50`**.
- **Exact de Sitter** ($a = -1/\eta$, $\eta_0 = -1$, $k = 1.7$, $\mu = 0$): $\rho_4 = 1.25\times 10^{-53}$, $p_4 = 1.07\times 10^{-52}$ (zero at 50 digits; conservation `3.59e-52`).
- **Exact radiation domination** ($a = \eta$, $\eta_0 = 1$, $k = 1.7$, $\mu = 0$): $\rho_4 = 0.0$, $p_4 = 0.0$, conservation `0.0`.
- **Exact kinetic LQC bounce derivatives** ($a_B = 1$, $a' = 0$, $a'' = 3 k_B^2$, $a''' = 0$, $a'''' = -99 k_B^4$): at $K = k/k_B = 1$, $\mu = 0$, $\rho_4/k_B = \frac{9}{16} = 0.5625$, $p_4/k_B = -\frac{81}{16} = -5.0625$ ($p_4/\rho_4 = -9.0$ exactly), $C_\rho/k_B = \frac{17}{16} = 1.0625$, and $C_p/k_B = -\frac{259}{48} = -5.395833$.

### 2.2 Exact Bounce Non-Existence Theorem ($\eta_B = 0$, All $k > 0$ and All $\mu \ge 0$)

**Proposition.** At the kinetic-dominated LQC bounce $\eta_B = 0$ ($a_B = 1$, $a' = 0$, $a'' = 3k_B^2$, $a''' = 0$, $a'''' = -99k_B^4$), for a massless minimally coupled scalar ($\xi = 0$, orders $0, 2$ at $m=0$ and order $4$ at arbitrary IR regulator mass $\mu = M k_B \ge 0$), let $W \equiv \sqrt{K^2 + M^2}$ with $K = k/k_B > 0$. Exact symbolic evaluation ([verify_certificates.py](file://verify_certificates.py), after certifying exact symbolic covariant conservation $\partial_\eta \rho^{(n)} + 3(a'/a)(\rho^{(n)} + p^{(n)}) \equiv 0$ for $n = 0, 2, 4$ and arbitrary $a(\eta), M \ge 0$) yields:
$$\rho_4(\eta_B) = \frac{9(K^2 - 3W^2)^2}{64 W^7}\,k_B, \qquad p_4(\eta_B) = \frac{9(K^2 - 3W^2)(7K^4 - 25K^2 W^2 + 36W^4)}{64 W^9}\,k_B,$$
with $\rho_0 = \tfrac{1}{2}K k_B$, $\rho_2 = 0$, $p_0 = \tfrac{1}{6}K k_B$, and $p_2 = -\frac{1}{2K}k_B$. In the $\mu \to 0$ ($W = K$) limit, this simplifies to:
$$C_\rho(\eta_B, k) = k\!\left(\frac{1}{2} + \frac{9}{16 K^4}\right), \qquad C_p(\eta_B, k) = k\!\left(\frac{1}{6} - \frac{1}{2 K^2} - \frac{81}{16 K^4}\right),$$
yielding a strictly positive $\Omega_k$ and strictly negative radicand:
$$\Omega_k(\eta_B) = \frac{8 K^5}{8 K^4 + 12 K^2 + 135}\,k_B > 0, \qquad \mathrm{rad}_k(\eta_B) = -\frac{27 K^2(112 K^2 + 585)}{(8 K^4 + 12 K^2 + 135)^2}\,k_B^2 < 0.$$
More generally, for **every** $K > 0$ and **every** finite $\mu \ge 0$, writing $W = K + d$ with $d = \sqrt{K^2 + M^2} - K \ge 0$ yields a positive-orthant polynomial certificate verified exactly in SymPy ([verify_certificates.py](file://verify_certificates.py)): all **27** monomials of $\mathrm{num}(C_\rho - C_p)$ (degree 11, denominator $192 K W^9 > 0$) and all **47** monomials of $-\mathrm{num}(\mathrm{rad}_k)$ (degree 20, strictly positive degree-22 denominator) have **strictly positive integer coefficients**, proving $\Omega_k(\eta_B) > 0$ and $\mathrm{rad}_k(\eta_B) < 0$ for **all $k > 0$ and all $\mu \ge 0$**.

*Proof (pure and mixed states).* Since $C_\rho - C_p > 0$ fixes $\Omega_k(\eta_B) = k^2/[3a^4(C_\rho - C_p)] > 0$ uniquely for any isotropic state with $\langle \rho_k \rangle = C_\rho, \langle p_k \rangle = C_p$ (via $\rho_k - p_k = \frac{2k^2}{3a^2}|\varphi_k|^2$, fixing $\langle |\varphi_k|^2 \rangle = (2a^2\Omega_k)^{-1}$), the Heisenberg uncertainty relation forces any isotropic quasi-free state (pure *or* mixed) to obey $\langle |\varphi_k'|^2 \rangle \ge (4 a^4 \langle |\varphi_k|^2 \rangle)^{-1} = \Omega_k / (2a^2)$, hence
$$\langle \rho_k \rangle \ge \frac{\Omega_k^2 + k^2}{4 a^4 \Omega_k} = C_\rho - \frac{\mathrm{rad}_k(\eta_B)}{4 a^4 \Omega_k} > C_\rho \quad \forall K > 0,\;\mu \ge 0.$$
Asymptotically at $\mu = 0$, $\mathrm{rad}_k(\eta_B) \sim -\frac{189}{4} k_B^2 K^{-4}$ as $K \to \infty$. Exact 50-digit jet vs. closed-form checks (`results.json["part2_ana_bounce_exact_nogo"]`, and 25-point finite-$(K, M)$ cross-check to `4.91e-12` in `verify_certificates.py`):

| $K = k/k_B$ | `exists` | `rad_jet` | `rad_exact_closed_form` |
|---:|---|---:|---:|
| `0.1` | `False` | `-0.029772023358` | `-0.029772023358` |
| `0.5` | `False` | `-0.740912910075` | `-0.740912910075` |
| `1.0` | `False` | `-2.690516176832` | `-2.690516176832` |
| `2.0` | `False` | `-3.961920535701` | `-3.961920535701` |
| `5.0` | `False` | `-0.265684250542` | `-0.265684250542` |
| `10.0` | `False` | `-0.016521172688` | `-0.016521172688` |
| `100.0` | `False` | `-1.623317e-06` | `-1.623307e-06` |

### 2.3 Finite IR Regulator Mass $\mu > 0$: 41-Point Scan and Exact Continuous Suprema

By the exact symbolic certificate of Section 2.2, **no** mode exists at $t_0 = 0$ for any finite $\mu \ge 0$ (corroborated numerically across $\mu \in \{0, 0.1, 0.5, 1.0, 5.0, 10.0, 100.0\}$ and $K \in [0.05, 10.0]$, $\max \mathrm{rad}_k(\eta_B) = -0.007442$). On $[-t(10^{-3}), +t(10^{-3})]$, because $C_\rho - C_p$ is smooth and finite everywhere, $\Omega_k > 0$ never vanishes, and whenever $C_\rho - C_p \to 0^+$ the $-\Omega_k^2$ term drives $\mathrm{rad}_k < 0$ strictly before $C_\rho - C_p = 0$; hence $\Omega_k$ stays bounded away from $0$ and $\infty$, and $\sup P_{\rm avg}$ over the continuous ANA admissible set is always **finite**. For full consistency with Section 1, [ana_summary.csv](file://ana_summary.csv) reports both the 41-point uniform scan and the exact continuous admissible-set suprema (2001-point `sinh`-clustered search + Brent refinement + 50-digit `mpmath` peak verification):

| $\mu$ | $k/k_B$ | Bounce? | 41-pt Max/Min (adm./41) | Cont. adm. frac | Positive-$t_0$ ANA intervals | $P_{\rm avg}^{\inf}$ | $P_{\rm avg}^{\sup}$ (at $t_0$) | Cont. $\sup/\inf$ |
|---:|---:|---|---:|---:|---|---:|---:|---:|
| `0.1` | `0.20` | `False` | `6.650` (`16/41`) | `0.3694` | `[0.0782, 0.0956]; [3.6020, 5.6847]` | `1.0093` | `6182.32` (`-0.0798`) | **`6125.58`** |
| `0.1` | `0.50` | `False` | `3.903` (`36/41`) | `0.8779` | `[0.0788, 0.0974]; [0.7125, 5.6847]` | `1.0000` | `81.24` (`-0.0843`) | **`81.24`** |
| `0.1` | `1.00` | `False` | `2.260` (`38/41`) | `0.9279` | `[0.0785, 0.1076]; [0.4390, 5.6847]` | `1.0000` | `5.164` (`-0.0961`) | **`5.164`** |
| `0.1` | `2.00` | `False` | `1.261` (`40/41`) | `0.9878` | `[0.0694, 5.6847]` | `1.0000` | `1.361` (`-0.1673`) | `1.361` |
| `1.0` | `0.20` | `False` | `10.057` (`36/41`) | `0.8985` | `[0.0756, 0.0895]; [0.5910, 5.6847]` | `1.0034` | `595.13` (`-0.0769`) | **`593.12`** |
| `1.0` | `0.50` | `False` | `4.167` (`38/41`) | `0.9038` | `[0.0779, 0.0951]; [0.5643, 5.6847]` | `1.0000` | `44.10` (`-0.0830`) | **`44.10`** |
| `1.0` | `1.00` | `False` | `2.206` (`38/41`) | `0.9329` | `[0.0785, 0.1083]; [0.4110, 5.6847]` | `1.0000` | `4.682` (`-0.0964`) | **`4.682`** |
| `1.0` | `2.00` | `False` | `1.257` (`40/41`) | `0.9878` | `[0.0694, 5.6847]` | `1.0000` | `1.352` (`-0.1673`) | `1.352` |
| `1.0` | `5.00` | `False` | `1.002` (`40/41`) | `0.9940` | `[0.0342, 5.6847]` | `1.0000` | `1.003` (`+0.0342`) | `1.003` |
| `1.0` | `8.00` | `False` | `1.000` (`40/41`) | `0.9970` | `[0.0168, 5.6847]` | `1.0000` | `1.000` (`+0.0168`) | `1.000` |
| `10.0` | `0.20` | `False` | `17.308` (`32/41`) | `0.7649` | `[0.1701, 0.3598]; [1.5262, 5.6847]` | `1.0036` | `28.50` (`-0.1831`) | **`28.40`** |
| `10.0` | `0.50` | `False` | `4.597` (`40/41`) | `0.9742` | `[0.1465, 5.6847]` | `1.0000` | `4.601` (`-0.5131`) | `4.601` |
| `10.0` | `1.00` | `False` | `2.107` (`40/41`) | `0.9797` | `[0.1152, 5.6847]` | `1.0000` | `2.109` (`-0.5050`) | `2.109` |
| `10.0` | `2.00` | `False` | `1.196` (`40/41`) | `0.9857` | `[0.0813, 5.6847]` | `1.0000` | `1.197` (`-1.2887`) | `1.197` |

Thus ANA fails to exist at the single geometrically distinguished instant $\eta_B = 0$ and retains strong dependence on **both** $\eta_0$ (up to `593x` at $\mu = 1.0$ and `6126x` at $\mu = 0.1$ on the narrow inner admissible island at $k/k_B = 0.20$) and the unphysical IR subtraction mass $\mu$.

---

## 3. Proposal 3 — Original QHIH Weyl Uncertainty Ball $\mathcal{B}_{\rm orig}(k)$

Ashtekar and Gupt (`arXiv:1610.09424`, CQG 34, 035004) constrain the perturbation state over the Planck interval $I$ using a quantum Weyl curvature hypothesis, formalized by Elizaga Navascués, Mena Marugán, and Prado (`arXiv:2107.11054`, Eqs. 6–8) as:
$$\mathcal{B}_{\rm orig} = \left\{ |0_{\tilde\mu}\rangle \;\middle|\; \Lambda_k(\tilde\mu_k, \eta) \le z_k \;\; \forall k \in \mathbb{R}^+,\,\eta \in I \right\}, \qquad \Lambda_k(\tilde\mu_k, \eta) = k|\tilde\mu_k(\eta)|^2 + \frac{1}{k}|\tilde\mu_k'(\eta)|^2,$$
with $z_k = \sup_{\eta_0, \eta_1 \in I} \Lambda_k(\mu_k^{\eta_0}, \eta_1)$ (where $\mu_k^{\eta_0}$ minimizes $\Lambda_k$ at $\eta_0$, satisfying $\mu_k^{\eta_0\prime}(\eta_0) = -i k \mu_k^{\eta_0}(\eta_0)$).

### 3.1 Exact Poincaré Upper-Half-Plane Formulation, Phase Dependence, and Universal Lower Bounds

Map each normalized mode at $\eta_{\rm ref}$ to $z = -\mu'/\mu = x + i y \in \mathbb{H}^+$ ($y = (2|\mu|^2)^{-1} > 0$). Then:
1. Symplectic evolution $T(\eta \to \eta_{\rm ref}) \in SL(2,\mathbb{R})$ acts as a hyperbolic isometry (Möbius transformation) on $\mathbb{H}^+$, carrying the instantaneous minimizer $z(\eta) = ik$ to $c_k(\eta) = T(\eta \to \eta_{\rm ref})\cdot(ik) \in \mathbb{H}^+$.
2. $\Lambda_k(\tilde\mu_k, \eta) = \frac{k^2 + |z(\eta)|^2}{2ky(\eta)} = 1 + \frac{|z(\eta) - ik|^2}{2ky(\eta)} = \cosh d_{\mathbb{H}^+}(z_{\rm ref}, c_k(\eta))$.
3. Therefore $D_k \equiv \mathrm{diam}_{\mathbb{H}^+}(C_k)$ gives $z_k = \cosh D_k$, and $\mathcal{B}_{\rm orig}(k) = \bigcap_{\eta \in I} \overline{B}_{\mathbb{H}^+}(c_k(\eta), D_k)$ is an exact compact, geodesically convex intersection of closed hyperbolic disks.
4. **Phase-independent $P_{\rm avg}$ vs. evaluation-time dependence of $P_{\rm coh}$:**
   - The particle-number measure $P_{\rm avg}(\tilde\mu_k) = 1 + 2|\beta_k|^2 = \cosh d_{\mathbb{H}^+}(z_{\rm ref}, z_{\rm BD})$ is strictly **invariant** under all symplectic evolution after $t_{\rm ref}$ (both free kinetic oscillation and slow-roll inflation).
   - By contrast, the coherent power ratio at any evaluation time $t_{\rm eval} \ge t_{\rm ref}$ is $P_{\rm coh}(\tilde\mu_k; \phi) = |\alpha_k + \beta_k e^{i\phi}|^2$ with $\phi = -2\arg u_{\rm BD}(t_{\rm eval}) \pmod{2\pi}$. In the Poincaré disk centered at $z_{\rm BD}$, free kinetic evolution rotates $\mathcal{B}_{\rm orig}(k)$ rigidly by $\Delta\phi = 2k\Delta\eta$ per conformal time step (completing one full rotation per half mode period $\Delta\eta = \pi/k$). Because $\mathcal{B}_{\rm orig}(k)$ is a non-circular lens-like intersection of hyperbolic disks, $R_{\rm coh}(\phi) \equiv \max_{\mathcal{B}_{\rm orig}(k)} P_{\rm coh}(\cdot; \phi) / \min_{\mathcal{B}_{\rm orig}(k)} P_{\rm coh}(\cdot; \phi)$ varies smoothly with $\phi$ over an exact bounded interval $[R_{\rm coh}^{\min\text{-}\phi}, R_{\rm coh}^{\max\text{-}\phi}]$, and is strictly attained on $\partial \mathcal{B}_{\rm orig}(k)$ by the harmonic maximum principle.
5. **Phase-invariant hyperbolic two-sided sandwich bounds (valid for every $\phi$ and every inflationary continuation):** Let $R_{\rm circ} \equiv \min_{c \in \mathbb{H}^+} \max_{\eta \in I} d_{\mathbb{H}^+}(c, c_k(\eta))$ be the exact hyperbolic circumradius of $C_k$, obeying Jung's theorem $R_{\rm circ} \le R_J \equiv \mathrm{arcsinh}\!\left(\frac{2}{\sqrt{3}}\sinh(D_k/2)\right)$. By the triangle inequality, the inscribed hyperbolic disk $\overline{B}_{\mathbb{H}^+}(c_*, D_k - R_{\rm circ}) \supseteq \overline{B}_{\mathbb{H}^+}(c_*, D_k - R_J)$ lies entirely inside $\mathcal{B}_{\rm orig}(k)$, while $\mathcal{B}_{\rm orig}(k)$ itself lies inside the 2-disk hyperbolic lens $\overline{B}_{\mathbb{H}^+}(c_a, D_k) \cap \overline{B}_{\mathbb{H}^+}(c_b, D_k)$ formed by any diametral pair $d_{\mathbb{H}^+}(c_a, c_b) = D_k$, whose cusp-to-cusp diameter is $2 h_{\rm lens} = 2\,\mathrm{arccosh}\!\left(\frac{\cosh D_k}{\cosh(D_k/2)}\right)$ by the hyperbolic Pythagorean theorem. Because any $SL(2,\mathbb{R})$ symplectic propagator (free kinetic evolution *or* full slow-roll inflation through horizon exit) acts as a hyperbolic isometry preserving both radii and diameters (with $\max y / \min y = e^{2r}$ on any disk of radius $r$), **every** late-time or post-horizon-exit coherent power ratio obeys:
   $$\exp\!\bigl(2(D_k - R_J)\bigr) \;\le\; \exp\!\bigl(2(D_k - R_{\rm circ})\bigr) \;\le\; R_{\rm coh}^{\min\text{-}\phi} \;\le\; R_{\rm coh}(\phi) \;\le\; R_{\rm coh}^{\max\text{-}\phi} \;\le\; \exp\!\left(2\,\mathrm{arccosh}\frac{\cosh D_k}{\cosh(D_k/2)}\right) \qquad \forall \phi \in [0, 2\pi).$$
   Remarkably, as certified in [verify_certificates.py](file://verify_certificates.py), at dressed $k/k_B = 0.20$ and $0.50$ all 159 interior disks strictly contain both cusps of the bounce-crossing diametral lens ($t \approx \pm 0.307$), so $\mathcal{B}_{\rm orig}(k)$ is **identically an exact 2-disk hyperbolic lens** and **both** the lower bound $e^{D_k}$ and upper bound $e^{2 h_{\rm lens}}$ are simultaneously exact (`[58.396, 223.914]` at $0.20\,k_B$, `[10.705, 34.416]` at $0.50\,k_B$, agreeing with `n_theta = 3600` ray-shooting to `< 9e-4`). In hybrid LQC, curvature of $C_k$ causes interior disks to clip the cusps (`87/161` active at $0.20\,k_B$), reducing $R_{\rm coh}^{\max\text{-}\phi}$ from `56.62` to `34.49` while $R_{\rm coh}^{\min\text{-}\phi} \approx e^{D_k} = 16.38$ stays nearly tight.

### 3.2 Phase-Independent and Post-Horizon-Exit Allowed Envelopes ($\rho/\rho_c \ge 10^{-4}$, `n_t=161, n_theta=3600`)

From [qhih_ball.csv](file://qhih_ball.csv), we report (i) the strictly phase-independent $P_{\rm avg}$ maximum (`P_avg_min = 1.0` everywhere, since $z_{\rm BD} \in \mathcal{B}_{\rm orig}(k)$), (ii) the phase-invariant lower bounds $\exp(2(D_k - R_J))$ and $\exp(2(D_k - R_{\rm circ}))$ alongside the full-period phase-sweep interval $[R_{\rm coh}^{\min\text{-}\phi}, R_{\rm coh}^{\max\text{-}\phi}]$, and (iii) the physically defined frozen post-horizon-exit power ratios at $k/(aH) = 10^{-2}$ for **both tensor ($\mathcal{P}_T$) and scalar Mukhanov–Sasaki ($\mathcal{P}_{\mathcal{R}}$) modes** on our two calibrated $N_{\rm tot} = 75$ inflationary backgrounds:

| Approach | $k/k_B$ | $D_k$ | $P_{\rm avg}^{\max}$ | Jung / Circ LB | $R_{\rm coh}(\phi)$ sweep | Quad post-exit `T / S` | Star post-exit `T / S` | `ad4_B` in $\mathcal{B}_{\rm orig}$? |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| Hybrid | `0.20` | `2.796` | **`6.937`** | `12.65` / `16.38` | **`[16.38, 34.49]`** | **`17.74`** / **`17.68`** | **`20.84`** / **`20.59`** | `False` (`3.14`) |
| Hybrid | `0.50` | `1.307` | **`1.862`** | `3.11` / `3.70` | **`[3.70, 5.93]`** | **`4.36`** / **`4.43`** | **`4.95`** / **`4.88`** | `False` (`4.62`) |
| Hybrid | `1.00` | `0.574` | **`1.143`** | `1.63` / `1.77` | **`[1.77, 2.17]`** | **`1.81`** / **`1.82`** | **`1.94`** / **`1.97`** | `False` (`2.32`) |
| Hybrid | `2.00` | `0.201` | `1.015` | `1.19` / `1.22` | `[1.22, 1.29]` | `1.23` / `1.23` | `1.23` / `1.24` | `False` (`1.04`) |
| Hybrid | `4.00` | `0.058` | `1.001` | `1.05` / `1.06` | `[1.06, 1.07]` | `1.06` / `1.06` | `1.06` / `1.06` | `True` (`0.999`) |
| Hybrid | `8.00` | `0.015` | `1.000` | `1.01` / `1.02` | `[1.02, 1.02]` | `1.02` / `1.02` | `1.02` / `1.02` | `True` (`1.000`) |
| Dressed | `0.20` | `4.067` | **`16.550`** | `44.17` / `58.40` | **`[58.40, 223.72]`** | **`83.82`** / **`83.38`** | **`106.99`** / **`104.59`** | `False` *(no `ad4`)* |
| Dressed | `0.50` | `2.371` | **`5.077`** | `8.39` / `10.71` | **`[10.71, 34.41]`** | **`20.93`** / **`21.19`** | **`17.32`** / **`19.04`** | `False` *(no `ad4`)* |
| Dressed | `1.00` | `1.378` | **`2.088`** | `3.32` / `3.97` | **`[3.97, 8.94]`** | **`6.43`** / **`6.36`** | **`6.67`** / **`6.84`** | `False` *(no `ad4`)* |
| Dressed | `2.00` | `0.637` | `1.204` | `1.72` / `1.89` | `[1.89, 2.87]` | `2.72` / `2.74` | `2.86` / `2.87` | `False` *(no `ad4`)* |
| Dressed | `4.00` | `0.178` | `1.015` | `1.16` / `1.19` | `[1.19, 1.27]` | `1.19` / `1.19` | `1.21` / `1.21` | `False` (`1.13`) |
| Dressed | `8.00` | `0.046` | `1.001` | `1.04` / `1.05` | `[1.05, 1.05]` | `1.05` / `1.05` | `1.05` / `1.05` | `True` (`0.999`) |

*(Both min and max frozen power values are saved in [qhih_ball.csv](file://qhih_ball.csv); e.g., at $k/k_B = 0.20$ quadratic tensor spans `[0.734, 13.02]` hybrid and `[0.345, 28.89]` dressed, while Starobinsky spans `[0.660, 13.75]` hybrid and `[0.188, 20.09]` dressed. Direct brute-force ODE propagation of the actual extremal boundary states confirms all four $k=0.2\,k_B$ tensor and scalar post-exit ratios to $\le 1.3\times 10^{-8}$.)*

**Direct half-period evaluation-time check & physical $N_{\rm tot}$ sweep (`results.json["part3_qhih_direct_tref_half_period_sweep_k02"]`, `["part3_qhih_ntot_sweep_k02"]`):**
- Explicitly propagating $\mathcal{B}_{\rm orig}(0.2\,k_B)$ to 13 late kinetic times $t_{\rm eval} \in [200.0, 294.0]$ (one half mode period $\Delta\eta = \pi/k$) yields $P_{\rm coh}^{\max}/P_{\rm coh}^{\min} \in [16.40, 33.97]$ (hybrid; original $t_{\rm ref}=200$ value `16.40` sat near the phase minimum) and $[59.08, 219.68]$ (dressed; original `69.37`), confirming our exact phase-sweep bands `[16.38, 34.49]` / `[58.40, 223.72]`.
- Varying inflationary duration across observationally viable quadratic trajectories $N_{\rm tot} \in \{65, 70, 75, 80\}$ at $k/k_B = 0.20$ physically shifts $\Phi_{\rm freeze}$ across $[0, 2\pi)$ and sweeps the frozen post-horizon-exit max/min ratios cleanly inside $[R_{\rm coh}^{\min\text{-}\phi}, R_{\rm coh}^{\max\text{-}\phi}]$:

| $N_{\rm tot}$ (quadratic, $0.2\,k_B$) | $\phi_B$ | Hybrid post-exit `T / S` | Dressed post-exit `T / S` |
|---:|---:|---:|---:|
| `65.0` | `0.838977` | `27.49` / `27.29` | `163.56` / `171.58` |
| `70.0` | `0.971922` | `23.46` / `23.77` | `70.75` / `71.16` |
| `75.0` | `1.099591` | `17.74` / `17.68` | `83.82` / `83.38` |
| `80.0` | `1.222557` | `23.05` / `22.95` | `135.10` / `133.49` |

**Cutoff sensitivity (including `arXiv:2107.11054`'s $\rho_{\rm cut} = 10^{-4}\,\rho_{\rm Pl}$) and grid convergence at $k/k_B = 1.00$ and $0.20$:**

| Cutoff (`dressed`, $k/k_B = 1.0$) | $t_{\rm cut}$ | $D_k$ | $P_{\rm avg}^{\max}$ | $R_{\rm coh}^{\min\text{-}\phi}$ | $R_{\rm coh}^{\max\text{-}\phi}$ |
|---|---:|---:|---:|---:|---:|
| `1e-2 rho_c` | `1.790` | `1.36105` | `2.07715` | `3.9003` | `8.6122` |
| `1e-3 rho_c` | `5.685` | `1.37842` | `2.08806` | `3.9686` | `8.9402` |
| `1e-4 rho_Pl (2107.11054)` | `11.515` | `1.37842` | `2.08808` | `3.9686` | `8.9416` |
| `1e-4 rho_c` | `17.985` | `1.37835` | `2.08794` | `3.9684` | `8.9428` |

| Mode / Approach | `(81, 360)` $P_{\rm avg}^{\max}$ / $R_{\rm max}$ | `(161, 3600)` $P_{\rm avg}^{\max}$ / $R_{\rm max}$ | `(321, 7200)` $P_{\rm avg}^{\max}$ / $R_{\rm max}$ | `2107.11054` cut $P_{\rm avg}^{\max}$ / $R_{\rm max}$ |
|---|---:|---:|---:|---:|
| Hybrid $k/k_B = 1.00$ | `1.14227` / `2.1702` | `1.14265` / `2.1735` | `1.14271` / `2.1741` | — |
| Dressed $k/k_B = 1.00$ | `2.08795` / `8.8996` | `2.08794` / `8.9428` | `2.08802` / `8.9437` | `2.08808` / `8.9416` |
| Hybrid $k/k_B = 0.20$ | — | `6.93658` / `34.485` | `6.93809` / `34.507` | `6.93657` / `34.489` |
| Dressed $k/k_B = 0.20$ | — | `16.54986` / `223.715` | `16.55190` / `223.736` | `16.54860` / `223.703` |

*(Independent zero-ray-shooting & hyperbolic duality check: [verify_certificates.py](file://verify_certificates.py) independently recomputes the exact extrema of $\mathcal{B}_{\rm orig}(k) = \bigcap_j \overline{B}_{\mathbb{H}^+}(c_j, D_k)$ via exact pairwise 2D Euclidean circle intersections—with zero angular discretization—across all 12 rows ($k/k_B \in \{0.2, 0.5, 1.0, 2.0, 4.0, 8.0\}$), matching `qhih_ball.csv` to $\le 1.82\times 10^{-4}$ in $P_{\rm avg}^{\max}$ and $\le 6.54\times 10^{-4}$ across $t_{\rm ref}=200$ and both tensor and scalar quadratic/Starobinsky post-horizon-exit coherent ratios; further refining the time grid from `n_t = 161` to `641` with exact circle intersections at $k/k_B = 0.20$ shifts $P_{\rm avg}^{\max}$ by $\le 1.4\times 10^{-4}$ and post-exit ratios by $\le 3.0\times 10^{-4}$. It also certifies the exact hyperbolic 1-center duality bracket $D_k/2 \le R_{\rm circ} \le r_{\rm mid,ub}$ on all 12 rows—with $R_{\rm circ} = D_k/2$ exact to machine precision on dressed $k/k_B \in \{0.2, 0.5, 1.0, 8.0\}$ and max midpoint excess $\le 6.13\times 10^{-4}$ overall.)*

---

## 4. Proposal 4 — NO-AHD Asymptotic Riccati Series and Exact PT Benchmark

In the NO-AHD formalism (`arXiv:2005.10194` Eqs. 8, 14, 36; `arXiv:2307.06813` Eqs. 39–41; `arXiv:2605.14657`), the mode function satisfies $\mu_k = (-2\,\mathrm{Im}\,h_+)^{-1/2} e^{-i\int \mathrm{Im}(h_+)\,d\eta}$ with $\mu_k'/\mu_k = -\overline{h_+} \equiv h_-$ ($\mathrm{Im}\,h_+ = \mathrm{Im}\,h_- < 0$ for Wronskian $\mu_k\mu_k'^* - \mu_k'\mu_k^* = +i$), where $h_+$ and $h_- = -\overline{h_+}$ obey:
$$h_+' = +\bigl(k^2 + s(\eta) + h_+^2\bigr), \qquad h_-' = -\bigl(k^2 + s(\eta) + h_-^2\bigr).$$
The exact hypergeometric PT NO-AHD solution (`2307.06813` Eq. 51) gives $h_-(\eta)$ directly, verified to satisfy $h_-' + k^2 + s + h_-^2 = 0$ to $\le 3.95\times 10^{-51}$. The asymptotic expansion of $h_+$ (`2005.10194` Eqs. 35–36; `2307.06813` Eq. 41) is
$$k h_+^{-1} \sim i\!\left[1 - \frac{1}{2k^2}\sum_{n=0}^{\infty}\left(\frac{-i}{2k}\right)^n \gamma_n(\eta)\right],$$
with $\gamma_0 = s$ and $\gamma_{n+1} = -\gamma_n' + 4s[\gamma_{n-1} + \sum_{m=0}^{n-3}\gamma_m\gamma_{n-m-3}] - \sum_{m=0}^{n-1}\gamma_m\gamma_{n-m-1}$. All truncated $h_+$ states are converted consistently via $h_- = -\overline{h_+}$ into `h_to_mu_ic`.

### 4.1 Factorial Divergence and Exact Pöschl–Teller Benchmark

At the kinetic bounce $t = 0$, time-reversal symmetry $s(-\eta) = s(\eta)$ forces every odd coefficient to vanish identically ($\gamma_{2m+1}(0) = 0$, certified symbolically in [verify_certificates.py](file://verify_certificates.py)), while even $|\gamma_{2m}(0)|$ are exact alternating integers in $k_B = 1$ units—`[1, -9, 826, -173029]` (hybrid) and `[-3, 135, -18414, 5358555]` (dressed) for $n = 0, 2, 4, 6$ (matching `results.json["part4_gamma_ratios_abs"]` to `7.99e-16`)—diverging factorially:
- Hybrid: $|\gamma_0| = 3.435$, $|\gamma_2| = 106.2$, $|\gamma_4| = 3.347\times 10^4$, $|\gamma_8| = 3.223\times 10^{10}$, $|\gamma_{12}| = 2.201\times 10^{17}$, $|\gamma_{16}| = 5.584\times 10^{24}$.
- Dressed: $|\gamma_0| = 10.30$, $|\gamma_2| = 1593$, $|\gamma_4| = 7.462\times 10^5$, $|\gamma_8| = 1.298\times 10^{12}$, $|\gamma_{12}| = 1.326\times 10^{19}$, $|\gamma_{16}| = 4.558\times 10^{26}$.

Comparing the truncated asymptotic series at $\eta = 0$ against the **exact hypergeometric PT NO-AHD solution** (`2307.06813` Eq. 51) for the `2605.14657` matching parameters ($U_0 = 8\pi\rho_c/3 = 3.43481$, $\eta(0.4) = 0.35075$, $\alpha = \mathrm{arccosh}(a(0.4)^2)/\eta(0.4) = 3.42319$) yields ([noahd_pt_benchmark.csv](file://noahd_pt_benchmark.csv)):

| $k/k_B$ | $n^*$ | $\min_n |\Delta(kh^{-1})|$ | $n = 2$ | $n = 4$ | $n = 6$ | $n = 8$ | $n = 12$ | $n = 16$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `0.50` | `0` | `1.488` | `9.11` | `265.1` | `1.56e+04` | `1.56e+06` | `5.16e+10` | `5.65e+15` |
| `1.00` | `0` | `0.271` | `0.704` | `4.68` | `64.5` | `1.58e+03` | `3.20e+06` | `2.17e+10` |
| `2.00` | `0` | `0.0395` | `0.0483` | `0.0986` | `0.326` | `1.80` | `207.4` | `8.57e+04` |
| `3.00` | `2` | `7.74e-03` | `7.74e-03` | `9.29e-03` | `0.0162` | `0.0406` | `0.805` | `61.6` |
| `5.00` | `6` | `2.70e-04` | `4.67e-04` | `2.97e-04` | `2.70e-04` | `3.25e-04` | `9.72e-04` | `8.07e-03` |
| `8.00` | `10` | `1.68e-06` | `2.14e-05` | `6.31e-06` | `3.02e-06` | `2.00e-06` | `1.71e-06` | `2.96e-06` |

### 4.2 Direct Kinetic Truncation vs. Exact PT Hypergeometric Matching-Instant Sensitivity

Applying the truncated kinetic-bounce Riccati series directly at $t_0 = 0$ fails severely for $k/k_B \lesssim 2$ ([noahd_truncation.csv](file://noahd_truncation.csv), [noahd_matching_instant.csv](file://noahd_matching_instant.csv)):

| Approach | $k/k_B$ | $P_{\rm avg}(t_0=0, n=4)$ | $n = 8$ | $n = 16$ | Match scan $t_m \in \{-1.0, -0.4, 0.0, 0.2, 0.4, 0.8, 1.5\}$ (`n=6` max/min, valid/7) |
|---|---:|---:|---:|---:|---|
| Hybrid | `0.50` | *invalid* ($\mathrm{Im}\,h \ge 0$) | *invalid* | *invalid* | `15.912` (`3/7`) |
| Hybrid | `1.00` | *invalid* | *invalid* | *invalid* | `1.069` (`3/7`) |
| Hybrid | `2.00` | `1.339` | *invalid* | *invalid* | `1.075` (`6/7`) |
| Hybrid | `5.00` | `1.000003` | `1.000187` | *invalid* | `1.000016` (`7/7`) |
| Dressed | `0.50` | `4.678e+04` | `6.857e+09` | `1.728e+22` | `30.374` (`2/7`) |
| Dressed | `1.00` | `400.08` | `3.594e+06` | `3.522e+16` | `2.855e+04` (`4/7`) |
| Dressed | `2.00` | `5.343` | `2.479e+03` | `9.311e+10` | `81.053` (`7/7`) |
| Dressed | `5.00` | `1.00145` | `1.129` | `6.726e+03` | `1.00965` (`7/7`) |

**Fairness comparison — exact PT hypergeometric matching-instant scan (hybrid):** Actual NO-AHD analyses (`2307.06813`, `2605.14657`) avoid direct small-$k$ series truncation by evaluating the *exact* hypergeometric PT NO-AHD solution $h_k^{\rm PT}(\eta_m)$ and matching it onto the kinetic era at the bounce-epoch end $t_m = 0.4\,t_{\rm Pl}$ ($\alpha(t_m) = \mathrm{arccosh}(a(t_m)^2)/\eta(t_m)$). Scanning $t_m \in \{0.1, 0.2, 0.4, 0.6, 1.0, 2.0\}$ (`results.json["part4_pt_exact_matching_scan"]`) with phase-independent $P_{\rm avg}$, the full-period coherent phase sweep, and post-horizon-exit quadratic/Starobinsky tensor & scalar ratios shows far better stability:

| $k/k_B$ | $P_{\rm avg}(0.1)$ | $P_{\rm avg}(0.4)$ | $P_{\rm avg}(2.0)$ | $P_{\rm avg}$ Max/Min | $R_{\rm coh}(\phi)$ sweep | Quad post-exit `T / S` | Star post-exit `T / S` |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `0.20` | `1.34023` | `1.14519` | `1.01392` | **`1.3218`** | `[1.0994, 2.3291]` | `1.809` / `1.797` | `2.226` / `2.202` |
| `0.50` | `1.03198` | `1.01140` | `1.00062` | **`1.0313`** | `[1.0804, 1.3308]` | `1.220` / `1.225` | `1.278` / `1.272` |
| `1.00` | `1.00335` | `1.00100` | `1.00003` | **`1.0033`** | `[1.0417, 1.1034]` | `1.101` / `1.102` | `1.103` / `1.103` |
| `2.00` | `1.00017` | `1.00004` | `1.00000` | `1.0002` | `[1.0126, 1.0245]` | `1.020` / `1.020` | `1.018` / `1.018` |
| `5.00` | `1.00000` | `1.00000` | `1.00000` | `1.0000` | `[1.0009, 1.0016]` | — | — |

Even in the exact analytic PT realization, varying $t_m \in [0.1, 2.0]\,t_{\rm Pl}$ still shifts the large-scale phase-averaged power by `32.2%` ($k/k_B = 0.20$) and the post-horizon-exit frozen power by `80%` (quadratic) to `120%` (Starobinsky) at $k/k_B = 0.20$, and `10%` at $k/k_B = 1.00$. Consistently with `arXiv:2107.11054`, [verify_certificates.py](file://verify_certificates.py) certifies that the exact PT NO-AHD state at $t_m = 0.4$ lies strictly inside hybrid $\mathcal{B}_{\rm orig}(k)$ across all $k/k_B \in [0.2, 8.0]$ ($\max \Lambda_k/z_k \in [0.9800, 0.9999] < 1$).

---

## 5. Limitations, Weakest Step, and Open Questions

- **Why this is `partial`:** It does not derive (or prove the non-existence of) a unique perturbation vacuum from full polymer LQG. It proves and quantifies that none of the four leading effective-LQC proposals removes the vacuum/instant ambiguity on a single fixed background—with the exact ANA bounce no-go theorem, unbounded infrared continuous suprema for the 4th-order adiabatic vacuum in both hybrid and dressed-metric approaches (with finite factors arising only under the extra $W_{4,\rm sq} > 0$ restriction), finite continuous suprema for ANA, and exact phase-invariant $\mathbb{H}^+$ QHIH lower bounds plus tensor and scalar post-horizon-exit envelopes.
- **Weakest step / modeling caveats:**
  1. Parts 1, 2, and 4 primarily compare proposals via the phase-independent particle-number measure $P_{\rm avg} = 1 + 2|\beta_k|^2$ on a kinetic-dominated background, while Parts 3 and 4.2 propagate both tensor and scalar Mukhanov–Sasaki modes through slow-roll horizon exit on quadratic and Starobinsky backgrounds (rather than computing full CMB angular power spectra $C_\ell$).
  2. In Part 1, unboundedness ($\sup P_{\rm avg} = +\infty$) holds throughout the infrared in every 4th-order adiabatic convention examined here (linear-truncation $W_k^{(4)}$ on $\mathcal{A}_4$ or $\mathcal{A}_4^{\rm min}$, with either full $-W_k^{(4)\prime}/(2W_k^{(4)})$ or order-3-truncated $g_3$, square-root $\sqrt{W_{4,\rm sq}}$, and unexpanded iterative $W_k^{(4),\rm iter}$), whereas finite infrared suprema (`7223.72` hybrid, `409.91` dressed at $k = 0.2\,k_B$) hold only on the restricted set $\mathcal{A}_4^{\rm rest}$ adding the extra $W_{4,\rm sq} > 0$ cut that does not enter the linear-truncation initial data.
  3. In Part 4, the exact PT hypergeometric matching scan evaluates $\alpha(t_m)$ on a pure PT potential without the constant $v_0$ shift or full PT-to-kinetic Hankel matching used in `2605.14657`; those authors note robustness to bounce-mass shape in `2608.12181`, while acknowledging that choosing the NO-AHD prescription itself remains an input rather than a symmetry theorem.
  4. In Part 2, the massless minimally coupled ANA prescription uses orders $0, 2$ at $m=0$ and order $4$ at IR regulator mass $\mu$ (matching the structure of `1412.3524` Eqs. 36–37); alternative finite-renormalization schemes (or massive fields with $\xi \neq 0$) can shift the failure boundary, though the bounce no-go theorem holds identically for $\xi = 0$ and **all** finite $\mu \ge 0$ ([verify_certificates.py](file://verify_certificates.py)).
- **Still open:** (i) Deriving the initial state of linear cosmological perturbations directly from full LQG / spinfoam / polymer quantum geometry; (ii) extending the unified audit to trans-Planckian modes, Bianchi-I anisotropic bounces, and potential-dominated (non-kinetic) bounces; (iii) projecting the exact Poincaré-disk QHIH primordial envelopes onto CMB multipoles $C_\ell$ and intersecting them with non-oscillating constraints (`2107.11054`).

---

## References

1. I. Agullo, W. Nelson, and A. Ashtekar, *Preferred instantaneous vacuum for linear scalar fields in cosmological space-times*, PRD 91, 064051 (2015), `arXiv:1412.3524`.
2. A. Ashtekar and B. Gupt, *Quantum Gravity in the Sky*, CQG 34, 014002 (2017), `arXiv:1608.04228`.
3. A. Ashtekar and B. Gupt, *Initial conditions for cosmological perturbations*, CQG 34, 035004 (2017), `arXiv:1610.09424`.
4. E. Wilson-Ewing, *Testing loop quantum cosmology*, C. R. Physique 18, 207 (2017), `arXiv:1612.04551`.
5. B. Elizaga Navascués, G. A. Mena Marugán, and S. Prado, *Non-oscillating power spectra in Loop Quantum Cosmology*, CQG 38, 035001 (2021), `arXiv:2005.10194`.
6. B. Elizaga Navascués, G. A. Mena Marugán, and S. Prado, *Non-oscillating vacuum states and the quantum homogeneity and isotropy hypothesis in Loop Quantum Cosmology* (2021), `arXiv:2107.11054`.
7. I. Agullo, A. Wang, and E. Wilson-Ewing, *Loop quantum cosmology: relation between theory and observations*, Handbook of Quantum Gravity (2023), `arXiv:2301.10215`.
8. A. Alonso-Serrano, G. A. Mena Marugán, and A. Vicente-Becerril, *Analytic Primordial Power Spectrum in the Dressed Metric Approach to Loop Quantum Cosmology and Thermodynamics of Spacetime* (2023/2024), `arXiv:2307.06813`.
9. G. A. Mena Marugán, A. Vicente-Becerril, and J. Yébana Carrilero, *Analytic and Numerical Study of Scalar Perturbations in Loop Quantum Cosmology* (2024), `arXiv:2404.04595`.
10. G. A. Mena Marugán, A. Vicente-Becerril, and J. Yébana Carrilero, *Comparing Analytic and Numerical Studies of Tensor Perturbations in Loop Quantum Cosmology* (2024), `arXiv:2409.18302`.
11. M. Henry, G. A. Mena Marugán, and A. Vicente-Becerril, *Starobinsky potential and power suppression in hybrid Loop Quantum Cosmology* (2025), `arXiv:2511.15553`.
12. A. Guillén et al., *Parametrization of the primordial power spectrum in loop quantum cosmology*, PRD 113, 126026 (2026), `arXiv:2605.14657`.
13. A. Guillén, G. A. Mena Marugán, and A. Vicente-Becerril, *Robustness of the primordial power spectrum in hybrid loop quantum cosmology to approximations near the bounce* (2026), `arXiv:2608.12181`.
