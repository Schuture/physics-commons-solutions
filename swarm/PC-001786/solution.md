# PC-001786 — Unified Non-Uniqueness, Existence-Domain, and Instant-Dependence Audit of Vacuum Proposals in Effective Loop Quantum Cosmology

**Draft status:** `partial` (rigorous quantitative audit of the four leading vacuum proposals on a single fixed effective LQC background; does **not** derive or rule out a unique perturbation state from full loop quantum gravity).

**Reproducibility command (1 CPU core, `< 2 GB` RAM, ~3m10s):**
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -u submission/PC-001786/solve_pc001786.py
```
Solver: [solve_pc001786.py](file://solve_pc001786.py)  
Saved outputs: [results.json](file://results.json), [adiabatic4_summary.csv](file://adiabatic4_summary.csv), [ana_summary.csv](file://ana_summary.csv), [qhih_ball.csv](file://qhih_ball.csv), [noahd_pt_benchmark.csv](file://noahd_pt_benchmark.csv), [noahd_truncation.csv](file://noahd_truncation.csv), [noahd_matching_instant.csv](file://noahd_matching_instant.csv).

---

## Executive Summary

The open question in `PC-001786` asks whether loop quantum cosmology (LQC) itself provides a physical principle that uniquely selects both a perturbation vacuum state and any instant at which it is imposed, eliminating the extra choice affecting large-scale CMB predictions. No paper opened through late 2026 settles this positively—for instance, Guillén et al. (`arXiv:2605.14657`, PRD 113, 126026) explicitly note that *"in pre-inflationary scenarios there is no preferred vacuum state"* from symmetry invariance alone, and that different vacua lead to *"entirely different results."* Deriving the perturbation state from full polymer LQG lies beyond the scope of a single-core effective analysis, so this submission delivers a **`partial`**, self-contained quantitative audit placing all four leading effective-LQC vacuum proposals on **one common effective background** (natural Planck units $G = \hbar = c = 1$, $\kappa = 8\pi$, $\rho_c = 0.41$, $a_B = 1$, bounce scale $k_B = \sqrt{8\pi\rho_c/3} = 1.8533$):

1. **4th-order adiabatic vacuum at $\eta_0$ ($\rho(\eta_0)/\rho_c \in [10^{-3}, 1]$, pre- and post-bounce):** Fails to exist on a large fraction of the bounce window for $k \lesssim k_B$ (`27/41` admissible in hybrid and `24/41` in dressed metric at $k/k_B = 0.20$), and suffers extreme instant sensitivity adjacent to zero crossings of $(W_k^{(4)})^2$ or $(W_k^{(2)})^2$—driven primarily by the steep derivative term $-\frac{1}{2}W_k^{(4)\prime}/W_k^{(4)}$ inside $\mu_0'$ (combined with smaller $W_k^{(4)}$ raising $|\mu_0|$ at $k/k_B = 0.20$): $P_{\rm avg} = 1 + 2|\beta_k|^2$ swings by **`28.633x`** (hybrid, max slope `1.562`) and **`258.721x`** (dressed, max slope `2.308`) at $k/k_B = 0.20$, and still `38.382x` at $k/k_B = 0.75$ and `9.001x` at $k/k_B = 2.00$ in the dressed metric.
2. **Agullo–Nelson–Ashtekar (ANA, `arXiv:1412.3524`) instantaneous zero-renormalized-$T_{\mu\nu}$ vacuum (exact tensor mode on the dressed metric):** We prove an **exact, closed-form no-go theorem at the kinetic LQC bounce** ($\eta_B = 0$, $\mu \to 0$):
   $$\Omega_k(\eta_B) = \frac{8 K^5}{8 K^4 + 12 K^2 + 135}\,k_B, \qquad \mathrm{rad}_k(\eta_B) = -\frac{27 K^2(112 K^2 + 585)}{(8 K^4 + 12 K^2 + 135)^2}\,k_B^2 < 0 \quad \forall K = k/k_B > 0.$$
   Hence **no** isotropic quasi-free state (pure *or* mixed) makes $\langle \rho_k \rangle_{\rm ren} = \langle p_k \rangle_{\rm ren} = 0$ at $\eta_B = 0$ for any $k > 0$. Numerically across $\mu \in \{0.1, 1.0, 10.0\}$ (and bounce spot-checks up to $\mu = 100$), existence at $\eta_B = 0$ fails everywhere; across admissible $\eta_0$ at $\mu = 1.0$, $P_{\rm avg}$ varies by **`10.057x`** ($k/k_B = 0.20$), **`4.167x`** ($0.50$), **`2.206x`** ($1.00$), and **`1.257x`** ($2.00$).
3. **Original Ashtekar–Gupt QHIH Planck-interval Weyl uncertainty ball $\mathcal{B}_{\rm orig}(k)$ (`arXiv:1610.09424`, `arXiv:2107.11054`):** Formulated exactly in the Poincaré upper half-plane $\mathbb{H}^+$ as the geodesically convex intersection of closed hyperbolic disks $\bigcap_{\eta \in I} \overline{B}_{\mathbb{H}^+}(c_k(\eta), D_k)$, $\mathcal{B}_{\rm orig}(k)$ alone permits a wide envelope at $k \le k_B$ (without an extra end-of-inflation selection rule): at $k/k_B = 0.20$, $P_{\rm coh}^{\max}/P_{\rm coh}^{\min} = \mathbf{16.40}$ (hybrid, universal Jung lower bound $\ge 12.65$, $P_{\rm avg} \in [1.00, 6.94]$) and $\mathbf{69.37}$ (dressed, Jung $\ge 44.17$, $P_{\rm avg} \in [1.00, 16.55]$). The 4th-order adiabatic bounce state lies strictly *outside* $\mathcal{B}_{\rm orig}(k)$ for $k/k_B \le 2.0$ (hybrid) and $k/k_B \le 4.0$ (dressed). Grid convergence (`(161, 3600)` $\to$ `(321, 7200)` on a `sinh`-clustered grid at $k/k_B = 1.0$) is `3.27e-4` (hybrid) and `9.73e-4` (dressed) in $P_{\rm coh}^{\max}/P_{\rm coh}^{\min}$.
4. **NO-AHD asymptotic Riccati series & exact Pöschl–Teller (PT) benchmark (`arXiv:2005.10194`, `arXiv:2307.06813`, `arXiv:2605.14657`):** Using 50-digit `mpmath` Taylor jets up to $n = 16$, we verify the exact hypergeometric PT NO-AHD solution (`2307.06813` Eq. 51, written in the $h_- = -\overline{h_+}$ convention satisfying $h_-' = -(k^2+s+h_-^2)$) satisfies its Riccati ODE to $\le 3.95 \times 10^{-51}$, while converting the $h_+$ asymptotic recurrence (`2005.10194` Eqs. 8, 14, 36; `2307.06813` Eq. 40) consistently via $\mu_k'/\mu_k = -\overline{h_+} = h_-$. All odd coefficients $\gamma_{2m+1}(0) = 0$ by bounce time-reversal symmetry, and even $|\gamma_{2m}(0)|$ diverge factorially (`3.43` $\to$ `5.58e24` hybrid, `10.30` $\to$ `4.56e26` dressed). Against the exact PT NO-AHD solution, optimal truncation is $n^* = 0$ for $k/k_B \le 2.0$ (min relative error `1.49` at $k/k_B = 0.50$, `0.271` at $1.00$, `0.0395` at $2.00$), rising to $n^* = 2$ (`7.74e-3`) at $3.00$, $n^* = 6$ (`2.70e-4`) at $5.00$, and $n^* = 10$ (`1.68e-6`) at $8.00$. Direct truncation of the kinetic-bounce Riccati series at $t_0 = 0$ fails catastrophically for $k/k_B \le 2.0$ (non-normalizable $\mathrm{Im}(h_k) \ge 0$ in hybrid; amplification $4.68\times 10^4$ to $1.73\times 10^{22}$ in dressed). **Crucial fairness comparison:** actual NO-AHD papers (`2307.06813`, `2605.14657`) do *not* plug the truncated series directly into $s_{\rm kin}(0)$ at small $k$; they match the *exact* hypergeometric PT NO-AHD state at the bounce end ($t_m = 0.4\,t_{\rm Pl}$). Scanning $t_m \in \{0.1, 0.2, 0.4, 0.6, 1.0, 2.0\}$ with the exact PT solution reduces matching-instant sensitivity dramatically to `P_avg` ratio **`1.3218`** (`P_coh` ratio **`1.3115`**) at $k/k_B = 0.20$, **`1.0313`** (`1.2246`) at $0.50$, and **`1.0033`** (`1.1027`) at $1.00$—leaving a modest but nonzero $\mathcal{O}(10\text{–}31\%)$ residual ambiguity from choosing $t_m$.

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
Notice that in hybrid LQC $s_{\rm hyb}(0) = +k_B^2 > 0$ (a positive barrier, since $s_{\rm hyb}^{(t)} = -\frac{4\pi}{3}a^2(\rho - 3P) = +\frac{8\pi}{3}a^2\rho$ for $P = \rho$), whereas in the dressed-metric approach $s_{\rm dr}^{(t)} = -a''/a = s_{\rm hyb}(1 - 4/u)$ becomes strongly tachyonic at the bounce ($s_{\rm dr}(0) = -3 k_B^2$), crossing zero at $u = 4$ ($t = \sqrt{3}\,t_{1/2}$).

Key calibrated scales (`results.json["constants"]`):
- $k_B = 1.8533235$,
- $t_{1/2} = (24\pi\rho_c)^{-1/2} = 0.1798571$, $\eta_{1/2} = 0.1722268$,
- $t(\rho/\rho_c = 10^{-2}) = 1.789555$, $t(10^{-3}) = 5.684735$, $t(10^{-4}) = 17.984808$,
- late kinetic reference matching time $t_{\rm ref} = 200.0$ ($\rho/\rho_c \approx 8.1\times 10^{-7}$).

### 0.2 Full Quadratic and Starobinsky Calibration ($N_{\rm tot} = 75$)

To verify that kinetic domination represents full inflationary effective LQC trajectories accurately throughout the Planck era ($\rho/\rho_c \ge 10^{-4}$) and that tensor modes accurately track scalar modes there, we integrate both quadratic ($V = \frac{1}{2} m^2 \phi^2$, $m = 1.21\times 10^{-6}$) and Starobinsky ($V = \frac{3m^2}{32\pi}(1 - e^{-\sqrt{16\pi/3}\,\phi})^2$, $m = 2.6\times 10^{-6}$) models with a singularity-free two-stage `DOP853` integrator (Stage 1 on $[0, 500]$ evolves $H$ directly via Raychaudhuri to avoid $\sqrt{1-\rho/\rho_c}$ stiffness/cancellation at $t=0$; Stage 2 on $[500, t_{\rm end}]$ imposes the exact algebraic Friedmann constraint).

| Model | $m$ | $\phi_B$ | $N_{\rm tot}$ | $t_{\rm end}$ | $\max|a/a_{\rm kin}-1|$ | $\max|\rho/\rho_{\rm kin}-1|$ | $\max|U/s_{\rm hyb}^{(t)}|$ | $\max|\mathcal{V}/s_{\rm dr}^{(t)}|$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Quadratic | $1.21\times 10^{-6}$ | `1.099591` | `75.0002` | `1.621e+07` | `3.11e-09` | `4.04e-08` | `1.20e-06` | `1.35e-06` |
| Starobinsky | $2.60\times 10^{-6}$ | `-1.417330` | `75.0014` | `5.669e+07` | `1.17e-07` | `4.66e-07` | `7.85e-06` | `1.73e-06` |

All deviations remain $< 8\times 10^{-6}$ throughout the Planck window $\rho/\rho_c \ge 10^{-4}$ (using the GR-consistent sign $+\sqrt{96\pi/\rho}\,\dot\phi\,V_{,\phi}$ in the dressed-metric scalar mass term $\mathcal{V}$, matching `U` in the GR limit $\rho \ll \rho_c$).

### 0.3 Power-Ratio Diagnostics and Numerical Validation

For any normalized initial state $(\mu_k(t_0), \mu_k'(t_0))$, we propagate with the real symplectic fundamental matrix $T(t_0 \to t_{\rm ref}) \in SL(2,\mathbb{R})$ and project onto the 4th-order adiabatic reference mode $u_{\rm BD}(t_{\rm ref})$ to obtain Bogoliubov coefficients $(\alpha_k, \beta_k)$ with $|\alpha_k|^2 - |\beta_k|^2 = 1$. We track:
- **Phase-averaged power ratio (particle-number measure):** $P_{\rm avg}(k) \equiv |\alpha_k|^2 + |\beta_k|^2 = 1 + 2|\beta_k|^2$ (strictly $\ge 1$, independent of the late-time slow-roll horizon-exit phase).
- **Coherent ratio at $t_{\rm ref}$:** $P_{\rm coh,+}(k) \equiv |\alpha_k + \beta_k|^2 = |\mu_k(t_{\rm ref})|^2 / |u_{\rm BD}(t_{\rm ref})|^2$ (phase-sensitive; reported explicitly in Parts 3 and 4).

| Validation check | Hybrid | Dressed |
|---|---:|---:|
| $t_{\rm ref} = 200 \to 400$ relative shift in $P_{\rm avg}$ ($k = k_B$, bounce 0th-order state) | `8.29e-14` | `2.09e-13` |
| Determinant / Wronskian error at $t_{\rm ref} = 200$ (`rtol=1e-11`) | `6.68e-12` | `3.52e-12` |
| ODE tolerance tightening `1e-10 -> 1e-13`: $|\det T - 1|$ | `4.13e-11 -> 1.09e-13` | `2.13e-11 -> 4.24e-14` |
| ODE tolerance tightening `1e-10 -> 1e-13`: $\max|T_{10} - T_{13}|$ | `5.73e-10` | `5.97e-10` |

---

## 1. Proposal 1 — 4th-Order Adiabatic Vacuum at $\eta_0$

The strict Parker–Fulling 4th-order adiabatic frequency $W_k^{(4)}(\eta_0)$ is built via exact 50-digit `mpmath` truncated Taylor jets of $s(\eta)$ (keeping strictly terms of adiabatic orders $0, 2, 4$ in $W_k^2 = \omega_k^2(1 + \epsilon_2 + \epsilon_4)$ and $W_k^{(4)} = \omega_k(1 + \tfrac{1}{2}\epsilon_2 + \tfrac{1}{2}\epsilon_4 - \tfrac{1}{8}\epsilon_2^2)$, setting $\mu_0 = (2W_k^{(4)})^{-1/2}$, $\mu_0' = (-iW_k^{(4)} - \frac{1}{2}W_k^{(4)\prime}/W_k^{(4)})\mu_0$). Admissibility requires $\omega_k^2 = k^2 + s > 0$, $(W_k^{(2)})^2 > 0$, and both $(W_k^{(4)})^2 > 0$ and $W_k^{(4)} > 0$. We scan 41 instants uniformly in proper time $t_0 \in [-t(10^{-3}), +t(10^{-3})] = [-5.685, +5.685]$, covering $\rho(t_0)/\rho_c \in [10^{-3}, 1]$ pre- and post-bounce (`adiabatic4_summary.csv`).

| Approach | $k/k_B$ | Adm. / 41 | Fail (0 / 2 / 4) | $P_{\rm avg}^{\min}$ | $P_{\rm avg}^{\max}$ | Max / Min | $\max \left|\frac{\partial\ln P_{\rm avg}}{\partial(\eta_0/\eta_{1/2})}\right|$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| Hybrid | `0.20` | `27/41` | `0 / 6 / 8` | `1.0105` | `28.9334` | `28.633` | `1.562` |
| Hybrid | `0.50` | `37/41` | `0 / 0 / 4` | `1.0000` | `5.6380` | `5.638` | `0.446` |
| Hybrid | `0.75` | `39/41` | `0 / 0 / 2` | `1.0000` | `3.4229` | `3.423` | `0.365` |
| Hybrid | `1.00` | `39/41` | `0 / 0 / 2` | `1.0000` | `2.1346` | `2.135` | `0.277` |
| Hybrid | `1.50` | `41/41` | `0 / 0 / 0` | `1.0000` | `1.1925` | `1.192` | `0.091` |
| Hybrid | `2.00` | `41/41` | `0 / 0 / 0` | `1.0000` | `1.0276` | `1.028` | `0.017` |
| Hybrid | `3.00` | `41/41` | `0 / 0 / 0` | `1.0000` | `1.0007` | `1.001` | `0.000` |
| Hybrid | `5.00` | `41/41` | `0 / 0 / 0` | `1.0000` | `1.0000` | `1.000` | `0.000` |
| Hybrid | `8.00` | `41/41` | `0 / 0 / 0` | `1.0000` | `1.0000` | `1.000` | `0.000` |
| Dressed | `0.20` | `24/41` | `3 / 0 / 14` | `1.0066` | `260.4367` | `258.721` | `2.308` |
| Dressed | `0.50` | `32/41` | `1 / 0 / 8` | `1.0000` | `6.8507` | `6.851` | `0.652` |
| Dressed | `0.75` | `36/41` | `1 / 0 / 4` | `1.0000` | `38.3820` | `38.382` | `2.866` |
| Dressed | `1.00` | `36/41` | `1 / 0 / 4` | `1.0000` | `2.0610` | `2.061` | `0.079` |
| Dressed | `1.50` | `38/41` | `1 / 0 / 2` | `1.0000` | `1.4447` | `1.445` | `0.102` |
| Dressed | `2.00` | `40/41` | `0 / 1 / 0` | `1.0000` | `9.0012` | `9.001` | `1.681` |
| Dressed | `3.00` | `40/41` | `0 / 0 / 1` | `1.0000` | `1.0406` | `1.041` | `0.011` |
| Dressed | `5.00` | `41/41` | `0 / 0 / 0` | `1.0000` | `1.0032` | `1.003` | `0.002` |
| Dressed | `8.00` | `41/41` | `0 / 0 / 0` | `1.0000` | `1.0000` | `1.000` | `0.000` |

**Key takeaway:** Non-monotonic spikes (e.g., dressed `k/k_B = 0.75` reaching `38.382` at $t_0 = -0.8527$, where $W_4 = 0.8721$ and $W_4'/W_4 = -8.035$ adjacent to $(W_4)^2 < 0$; and `k/k_B = 2.00` reaching `9.001` at $t_0 = -0.2842$, where $W_4 = 2.0257$ and $W_4'/W_4 = -16.309$ adjacent to the bounce failure $(W_2)^2 < 0$) are driven primarily by the steep derivative term $-\frac{1}{2}W_k^{(4)\prime}/W_k^{(4)}$ inside $\mu_0' = (-iW_k^{(4)} - \frac{1}{2}W_k^{(4)\prime}/W_k^{(4)})\mu_0$, supplemented by smaller $W_k^{(4)}$ raising $|\mu_0| = (2W_k^{(4)})^{-1/2}$ at $k/k_B = 0.20$ ($W_4 = 0.2454$, $W_4'/W_4 = -3.861$). Without a principle fixing $\eta_0$, even the *order-4 adiabatic prescription* yields order-of-magnitude variation in $P_{\rm avg}(k)$ for $k \lesssim 2 k_B$.

---

## 2. Proposal 2 — ANA (`1412.3524`) Zero-Renormalized-$T_{\mu\nu}$ Vacuum

Agullo, Nelson, and Ashtekar (`arXiv:1412.3524`, PRD 91, 064051) prove that at a fixed instant $\eta_0$ there exists *at most one* homogeneous isotropic vacuum making every mode's contribution to the 4th-order adiabatically renormalized energy density and pressure vanish: $\langle \rho_k \rangle = C_\rho(\eta_0, k, \mu)$ and $\langle p_k \rangle = C_p(\eta_0, k, \mu)$. For a massless minimally coupled scalar ($\xi = 0, m = 0$), the mode equation is **exact** for tensor modes on the dressed metric ($s_{\rm dr} = -a''/a$). Setting $\varphi_k(\eta_0) = [a\sqrt{2\Omega_k}]^{-1}$ and $\varphi_k'(\eta_0) = (-i\Omega_k + \frac{1}{2}V_k - \frac{a'}{a})\varphi_k(\eta_0)$ (`1412.3524` Eq. 16) gives (`1412.3524` Eqs. 22–25):
$$\Omega_k(\eta_0) = \frac{k^2}{3 a^4 (C_\rho - C_p)} > 0, \qquad \left(\frac{V_k}{2} - \frac{a'}{a}\right)^2 = \mathrm{rad}_k(\eta_0) \equiv 4 a^4 C_\rho \Omega_k - \Omega_k^2 - k^2 \ge 0.$$

### 2.1 First-Principles Verification (and Printed Appendix A Typos)

Opening the full HTML of `arXiv:1412.3524` reveals several printing typos in Appendix A Eqs. (36)–(37) for $C_\rho^{(m=0)}$ and $C_p^{(m=0)}$: Eq. (36) omits the square on $(1-6\xi)$ multiplying $H_{00}^{(1)}$, prints $27\mu^6 a'^4$ and $\mu^4 a^2$ in dimensionally mismatched spots, and Eq. (37) prints $-72\mu^8 a'^4(-7+32\xi)$ and $\mu a^2(-5+24\xi)$. Rather than copying those printed expressions, we derive $C_\rho^{(m=0)}, C_p^{(m=0)}$ (orders $0, 2$ at $m=0$ and order $4$ at IR regulator mass $\mu$) directly via exact 50-digit `mpmath` adiabatic-order Taylor-jet recursion, verifying:
- **Order-by-order covariant conservation** $\frac{d}{d\eta}\rho^{(n)} + 3\frac{a'}{a}(\rho^{(n)} + p^{(n)}) = 0$: max residual across all scans = **`6.41e-50`** (`6.41463530422127e-50`).
- **Exact de Sitter** ($a = -1/\eta$, $\eta_0 = -1$, $k = 1.7$, $\mu = 0$): $\rho_4 = 1.25\times 10^{-53}$, $p_4 = 1.07\times 10^{-52}$ (zero at 50 digits; conservation `3.59e-52`).
- **Exact radiation domination** ($a = \eta$, $\eta_0 = 1$, $k = 1.7$, $\mu = 0$): $\rho_4 = 0.0$, $p_4 = 0.0$, conservation `0.0`.
- **Exact kinetic LQC bounce derivatives** ($a_B = 1$, $a' = 0$, $a'' = 3 k_B^2$, $a''' = 0$, $a'''' = -99 k_B^4$, verified directly against `kinetic_a_s_jets_eta`): at $K = k/k_B = 1$, $\mu = 0$, $\rho_4/k_B = \frac{9}{16} = 0.5625$, $p_4/k_B = -\frac{81}{16} = -5.0625$ ($p_4/\rho_4 = -9.0$ exactly), $C_\rho/k_B = \frac{1}{2} + 0 + \frac{9}{16} = \frac{17}{16} = 1.0625$, and $C_p/k_B = \frac{1}{6} - \frac{1}{2} - \frac{81}{16} = -\frac{259}{48} = -5.395833$.

### 2.2 Exact Bounce Non-Existence Theorem ($\eta_B = 0$, $\mu \to 0$)

**Proposition.** At the kinetic-dominated LQC bounce $\eta_B = 0$ ($a_B = 1$, $a' = 0$, $a'' = 3k_B^2$, $a''' = 0$, $a'''' = -99k_B^4$), for a massless minimally coupled scalar ($\xi = 0$, $\mu \to 0$) and **every** wavenumber $k = K k_B > 0$:
$$C_\rho(\eta_B, k) = k\!\left(\frac{1}{2} + \frac{9}{16 K^4}\right), \qquad C_p(\eta_B, k) = k\!\left(\frac{1}{6} - \frac{1}{2 K^2} - \frac{81}{16 K^4}\right),$$
yielding a strictly positive $\Omega_k$ and strictly negative radicand:
$$\Omega_k(\eta_B) = \frac{8 K^5}{8 K^4 + 12 K^2 + 135}\,k_B > 0, \qquad \mathrm{rad}_k(\eta_B) = -\frac{27 K^2(112 K^2 + 585)}{(8 K^4 + 12 K^2 + 135)^2}\,k_B^2 < 0.$$
*Proof.* Subtracting gives $C_\rho - C_p = k\frac{8K^4 + 12K^2 + 135}{24K^4} > 0$, fixing $\Omega_k(\eta_B)$ uniquely for any isotropic state with $\langle \rho_k \rangle = C_\rho, \langle p_k \rangle = C_p$ (since $\rho_k - p_k = \frac{2k^2}{3a^2}|\varphi_k|^2$ fixes $\langle |\varphi_k|^2 \rangle = (2a^2\Omega_k)^{-1}$). By the Heisenberg uncertainty relation, any isotropic quasi-free state (pure *or* mixed) obeys $\langle |\varphi_k'|^2 \rangle \ge (4 a^4 \langle |\varphi_k|^2 \rangle)^{-1} = \Omega_k / (2a^2)$, hence
$$\langle \rho_k \rangle \ge \frac{\Omega_k^2 + k^2}{4 a^4 \Omega_k} = C_\rho - \frac{\mathrm{rad}_k(\eta_B)}{4 a^4 \Omega_k} > C_\rho \quad \forall K > 0.$$
Asymptotically $\mathrm{rad}_k(\eta_B) \sim -\frac{189}{4} k_B^2 K^{-4}$ as $K \to \infty$. Exact 50-digit jet vs. closed-form checks (`results.json["part2_ana_bounce_exact_nogo"]`):

| $K = k/k_B$ | `exists` | `rad_jet` | `rad_exact_closed_form` |
|---:|---|---:|---:|
| `0.1` | `False` | `-0.029772023358` | `-0.029772023358` |
| `0.5` | `False` | `-0.740912910075` | `-0.740912910075` |
| `1.0` | `False` | `-2.690516176832` | `-2.690516176832` |
| `2.0` | `False` | `-3.961920535701` | `-3.961920535701` |
| `5.0` | `False` | `-0.265684250542` | `-0.265684250542` |
| `10.0` | `False` | `-0.016521172688` | `-0.016521172688` |
| `100.0` | `False` | `-1.623317e-06` | `-1.623307e-06` |

*(The `6.3e-6` relative discrepancy at $K = 100$ comes solely from casting `C_rho, Om` to `float64` inside `ana_subtraction_terms` before evaluating `4 a^4 C_rho Om - k^2 - Om^2`, which cancels $K^2$ down to $K^{-4}$; the exact rational formula holds identically for all $K > 0$.)*

### 2.3 Finite IR Regulator Mass $\mu > 0$ and Instant Dependence

Across a direct bounce spot-check for $\mu \in \{0, 0.1, 0.5, 1.0, 5.0, 10.0, 100.0\}$ and $K \in [0.05, 10.0]$, **no** mode exists at $t_0 = 0$ ($\max \mathrm{rad}_k(\eta_B) = -0.007442$). Over the 41-point window $t_0 \in [-t(10^{-3}), +t(10^{-3})]$ (`ana_summary.csv`):

| $\mu$ | $k/k_B$ | Adm. / 41 | Bounce exists? | Fail ($\Omega$ / rad) | $P_{\rm avg}^{\min}$ | $P_{\rm avg}^{\max}$ | Max / Min |
|---:|---:|---:|---|---:|---:|---:|---:|
| `0.1` | `0.20` | `16/41` | `False` | `4 / 21` | `1.0093` | `6.7120` | `6.650` |
| `0.1` | `0.50` | `36/41` | `False` | `4 / 1` | `1.0000` | `3.9030` | `3.903` |
| `0.1` | `1.00` | `38/41` | `False` | `2 / 1` | `1.0000` | `2.2599` | `2.260` |
| `0.1` | `2.00` | `40/41` | `False` | `0 / 1` | `1.0000` | `1.2609` | `1.261` |
| `1.0` | `0.20` | `36/41` | `False` | `4 / 1` | `1.0034` | `10.0910` | `10.057` |
| `1.0` | `0.50` | `38/41` | `False` | `2 / 1` | `1.0000` | `4.1674` | `4.167` |
| `1.0` | `1.00` | `38/41` | `False` | `2 / 1` | `1.0000` | `2.2062` | `2.206` |
| `1.0` | `2.00` | `40/41` | `False` | `0 / 1` | `1.0000` | `1.2570` | `1.257` |
| `1.0` | `5.00` | `40/41` | `False` | `0 / 1` | `1.0000` | `1.0019` | `1.002` |
| `1.0` | `8.00` | `40/41` | `False` | `0 / 1` | `1.0000` | `1.0000` | `1.000` |
| `10.0` | `0.20` | `32/41` | `False` | `4 / 5` | `1.0036` | `17.3701` | `17.308` |
| `10.0` | `0.50` | `40/41` | `False` | `0 / 1` | `1.0000` | `4.5970` | `4.597` |
| `10.0` | `1.00` | `40/41` | `False` | `0 / 1` | `1.0000` | `2.1065` | `2.107` |
| `10.0` | `2.00` | `40/41` | `False` | `0 / 1` | `1.0000` | `1.1965` | `1.196` |

Thus ANA both fails to exist at the single geometrically distinguished instant $\eta_B = 0$ and retains strong dependence on **both** $\eta_0$ (`6.65x`–`17.31x` at $k/k_B = 0.20$) and the unphysical IR subtraction mass $\mu$ (`1.009`–`6.71` vs. `1.004`–`17.37`).

---

## 3. Proposal 3 — Original QHIH Weyl Uncertainty Ball $\mathcal{B}_{\rm orig}(k)$

Ashtekar and Gupt (`arXiv:1610.09424`, CQG 34, 035004) constrain the perturbation state over the Planck interval $I$ using a quantum Weyl curvature hypothesis, formalized by Elizaga Navascués, Mena Marugán, and Prado (`arXiv:2107.11054`, Eqs. 6–8) as:
$$\mathcal{B}_{\rm orig} = \left\{ |0_{\tilde\mu}\rangle \;\middle|\; \Lambda_k(\tilde\mu_k, \eta) \le z_k \;\; \forall k \in \mathbb{R}^+,\,\eta \in I \right\}, \qquad \Lambda_k(\tilde\mu_k, \eta) = k|\tilde\mu_k(\eta)|^2 + \frac{1}{k}|\tilde\mu_k'(\eta)|^2,$$
with $z_k = \sup_{\eta_0, \eta_1 \in I} \Lambda_k(\mu_k^{\eta_0}, \eta_1)$ (where $\mu_k^{\eta_0}$ minimizes $\Lambda_k$ at $\eta_0$, satisfying $\mu_k^{\eta_0\prime}(\eta_0) = -i k \mu_k^{\eta_0}(\eta_0)$).

### 3.1 Exact Poincaré Upper-Half-Plane Formulation and Jung Lower Bound

Map each normalized mode at $\eta_{\rm ref}$ to $z = -\mu'/\mu = x + i y \in \mathbb{H}^+$ ($y = (2|\mu|^2)^{-1} > 0$). Then:
1. Symplectic evolution $T(\eta \to \eta_{\rm ref}) \in SL(2,\mathbb{R})$ acts as a hyperbolic isometry (Möbius transformation) on $\mathbb{H}^+$, carrying the instantaneous minimizer $z(\eta) = ik$ to $c_k(\eta) = T(\eta \to \eta_{\rm ref})\cdot(ik) \in \mathbb{H}^+$.
2. $\Lambda_k(\tilde\mu_k, \eta) = \frac{k^2 + |z(\eta)|^2}{2ky(\eta)} = 1 + \frac{|z(\eta) - ik|^2}{2ky(\eta)} = \cosh d_{\mathbb{H}^+}(z_{\rm ref}, c_k(\eta))$.
3. Therefore $D_k \equiv \mathrm{diam}_{\mathbb{H}^+}(C_k)$ gives $z_k = \cosh D_k$, and $\mathcal{B}_{\rm orig}(k) = \bigcap_{\eta \in I} \overline{B}_{\mathbb{H}^+}(c_k(\eta), D_k)$ is an exact compact, geodesically convex intersection of closed hyperbolic disks.
4. At $\eta_{\rm ref}$, $P_{\rm coh}(\tilde\mu_k) / P_k^{\rm BD} = y_{\rm BD} / y$ (identical to $P_{\rm coh,+} = |\alpha_k + \beta_k|^2$ at $t_{\rm ref} = 200$ in Part 4, extremized on $\partial \mathcal{B}_{\rm orig}(k)$), while $P_{\rm avg}(\tilde\mu_k) = \cosh d_{\mathbb{H}^+}(z_{\rm ref}, z_{\rm BD})$.
5. **Universal hyperbolic Jung lower bound:** Every set $C_k \subset \mathbb{H}^2$ of diameter $D_k$ fits inside a closed disk $\overline{B}(c_*, R_J)$ of radius $R_J = \mathrm{arcsinh}\!\left(\frac{2}{\sqrt{3}}\sinh(D_k/2)\right)$. By the triangle inequality, $\overline{B}(c_*, D_k - R_J) \subseteq \mathcal{B}_{\rm orig}(k)$. Moving along the vertical geodesic through $c_*$ yields the model-independent lower bound:
   $$\frac{\max_{\mathcal{B}_{\rm orig}(k)} P_{\rm coh}}{\min_{\mathcal{B}_{\rm orig}(k)} P_{\rm coh}} = \frac{\max_{\mathcal{B}_{\rm orig}(k)} y}{\min_{\mathcal{B}_{\rm orig}(k)} y} \ge \exp\!\bigl(2(D_k - R_J)\bigr).$$

### 3.2 Exact Allowed Envelopes ($\rho/\rho_c \ge 10^{-4}$, `sinh`-Clustered Grid `n_t=161, n_theta=3600`)

*(Note: `2107.11054` defines $I$ as $\rho \ge 10^{-4}\,\rho_{\rm Pl}$, i.e., $\rho/\rho_c \ge 2.44\times 10^{-4}$, which sits strictly between our `1e-3` and `1e-4` rows below, where $D_k$ has already saturated to `<1e-4`.)*

From [qhih_ball.csv](file://qhih_ball.csv):

| Approach | $k/k_B$ | $D_k$ | $z_k$ | $P_{\rm coh}^{\min}$ | $P_{\rm coh}^{\max}$ | $P_{\rm coh}^{\max/\min}$ | Jung LB | $P_{\rm avg}^{\max}$ | `ad4_B` in $\mathcal{B}_{\rm orig}$? | $\max \Lambda/z_k$ (`ad4_B`) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|---:|
| Hybrid | `0.20` | `2.796` | `8.221` | `0.6601` | `10.8229` | `16.396` | `12.652` | `6.937` | `False` | `3.139` |
| Hybrid | `0.50` | `1.307` | `1.984` | `0.8021` | `3.0015` | `3.742` | `3.109` | `1.862` | `False` | `4.625` |
| Hybrid | `1.00` | `0.574` | `1.169` | `0.6714` | `1.3795` | `2.055` | `1.629` | `1.143` | `False` | `2.317` |
| Hybrid | `2.00` | `0.201` | `1.020` | `0.8950` | `1.1346` | `1.268` | `1.185` | `1.015` | `False` | `1.038` |
| Hybrid | `4.00` | `0.058` | `1.002` | `0.9732` | `1.0360` | `1.065` | `1.050` | `1.001` | `True` | `0.999` |
| Hybrid | `8.00` | `0.015` | `1.000` | `0.9926` | `1.0083` | `1.016` | `1.013` | `1.000` | `True` | `1.000` |
| Dressed | `0.20` | `4.067` | `29.207` | `0.4766` | `33.0620` | `69.369` | `44.170` | `16.550` | `False` | *(no `ad4`)* |
| Dressed | `0.50` | `2.371` | `5.399` | `0.5764` | `8.0937` | `14.042` | `8.391` | `5.077` | `False` | *(no `ad4`)* |
| Dressed | `1.00` | `1.378` | `2.110` | `0.4006` | `3.0164` | `7.530` | `3.315` | `2.088` | `False` | *(no `ad4`)* |
| Dressed | `2.00` | `0.637` | `1.210` | `0.6156` | `1.7021` | `2.765` | `1.721` | `1.204` | `False` | *(no `ad4`)* |
| Dressed | `4.00` | `0.178` | `1.016` | `0.8739` | `1.1008` | `1.260` | `1.162` | `1.015` | `False` | `1.131` |
| Dressed | `8.00` | `0.046` | `1.001` | `0.9721` | `1.0212` | `1.051` | `1.040` | `1.001` | `True` | `0.999` |

In every case $z_{\rm BD} \in \mathcal{B}_{\rm orig}(k)$ (`P_avg_min = 1.0`) and the 0th-order bounce state lies inside $\mathcal{B}_{\rm orig}(k)$ by definition (consistency check).

**Cutoff sensitivity (`dressed`, $k/k_B = 1.0$) and grid convergence (`hybrid` and `dressed`, $k/k_B = 1.0$):**

| $\rho_{\rm cut}/\rho_c$ | $t_{\rm cut}$ | $D_k$ | $z_k$ | $P_{\rm coh}^{\max/\min}$ | $P_{\rm avg}^{\max}$ |
|---:|---:|---:|---:|---:|---:|
| `1e-2` | `1.790` | `1.36105` | `2.07834` | `7.2652` | `2.0771` |
| `1e-3` | `5.685` | `1.37842` | `2.11031` | `7.5291` | `2.0881` |
| `1e-4` | `17.985` | `1.37835` | `2.11018` | `7.5304` | `2.0879` |

| Approach | Grid $(n_t, n_\theta)$ | $D_k$ | $z_k$ | $P_{\rm coh}^{\max/\min}$ | $P_{\rm avg}^{\max}$ |
|---|---:|---:|---:|---:|---:|
| Hybrid | `(81, 360)` | `0.57339` | `1.16894` | `2.05293` | `1.14227` |
| Hybrid | `(161, 3600)` | `0.57379` | `1.16919` | `2.05486` | `1.14265` |
| Hybrid | `(321, 7200)` | `0.57388` | `1.16924` | `2.05518` | `1.14271` |
| Dressed | `(81, 360)` | `1.37835` | `2.11018` | `7.51988` | `2.08795` |
| Dressed | `(161, 3600)` | `1.37835` | `2.11018` | `7.53040` | `2.08794` |
| Dressed | `(321, 7200)` | `1.37839` | `2.11025` | `7.53137` | `2.08802` |

*(The exact continuous diameter $D_k$ is non-decreasing in $t_{\rm cut}$; the tiny `-7.15e-5` dip in $D_k$ from $\rho_{\rm cut}=10^{-3}$ to $10^{-4}$ is pure `sinh`-grid spacing jitter smaller than the `161 -> 321` convergence shift `8.89e-5` in hybrid $D_k$, `3.27e-4` in hybrid $P_{\rm coh}^{\max/\min}$, and `9.73e-4` in dressed $P_{\rm coh}^{\max/\min}$.)*

**Key takeaway:** QHIH alone (without the extra end-of-inflation classicality minimization) leaves an allowed band spanning **`16.40x`** (hybrid) to **`69.37x`** (dressed) in $P_{\rm coh}$ at $k/k_B = 0.20$, and **`2.05x`**–**`7.53x`** at $k/k_B = 1.00$—including both power suppression ($P_{\rm coh}^{\min} = 0.40\text{–}0.66$) and strong enhancement ($P_{\rm coh}^{\max} = 10.8\text{–}33.1$).

---

## 4. Proposal 4 — NO-AHD Asymptotic Riccati Series and Exact PT Benchmark

In the NO-AHD formalism (`arXiv:2005.10194` Eqs. 8, 14, 36; `arXiv:2307.06813` Eqs. 39–41; `arXiv:2605.14657`), the mode function satisfies $\mu_k = (-2\,\mathrm{Im}\,h_+)^{-1/2} e^{-i\int \mathrm{Im}(h_+)\,d\eta}$ with $\mu_k'/\mu_k = -\overline{h_+} \equiv h_-$ ($\mathrm{Im}\,h_+ = \mathrm{Im}\,h_- < 0$ for Wronskian $\mu_k\mu_k'^* - \mu_k'\mu_k^* = +i$), where $h_+$ and $h_- = -\overline{h_+}$ obey:
$$h_+' = +\bigl(k^2 + s(\eta) + h_+^2\bigr), \qquad h_-' = -\bigl(k^2 + s(\eta) + h_-^2\bigr).$$
The exact hypergeometric PT NO-AHD solution (`2307.06813` Eq. 51) gives $h_-(\eta)$ directly, verified to satisfy $h_-' + k^2 + s + h_-^2 = 0$ to `0.00` at $\eta=0$, `2.67e-51` at $\eta=0.3$, and `3.95e-51` at $\eta=5.0$ (approaching $h_- = 2.11\times 10^{-15} - 1.85332\,i$ at $\eta = +5$). The asymptotic expansion of $h_+$ (`2005.10194` Eqs. 35–36; `2307.06813` Eq. 41) is
$$k h_+^{-1} \sim i\!\left[1 - \frac{1}{2k^2}\sum_{n=0}^{\infty}\left(\frac{-i}{2k}\right)^n \gamma_n(\eta)\right],$$
with $\gamma_0 = s$ and $\gamma_{n+1} = -\gamma_n' + 4s[\gamma_{n-1} + \sum_{m=0}^{n-3}\gamma_m\gamma_{n-m-3}] - \sum_{m=0}^{n-1}\gamma_m\gamma_{n-m-1}$ (so $\gamma_1 = -s'$). All truncated $h_+$ states are converted consistently via $h_- = -\overline{h_+}$ into `h_to_mu_ic` (at $t_m = 0$, $\mathrm{Re}(h_+) = 0$ so $h_+ = h_-$).

### 4.1 Factorial Divergence and Exact Pöschl–Teller Benchmark

At the kinetic bounce $t = 0$, time-reversal symmetry $s(-\eta) = s(\eta)$ forces every odd coefficient to vanish identically ($\gamma_{2m+1}(0) = 0$), while even $|\gamma_{2m}(0)|$ diverge factorially (`results.json["part4_gamma_ratios_abs"]`):
- Hybrid: $|\gamma_0| = 3.435$, $|\gamma_2| = 106.2$, $|\gamma_4| = 3.347\times 10^4$, $|\gamma_8| = 3.223\times 10^{10}$, $|\gamma_{12}| = 2.201\times 10^{17}$, $|\gamma_{16}| = 5.584\times 10^{24}$.
- Dressed: $|\gamma_0| = 10.30$, $|\gamma_2| = 1593$, $|\gamma_4| = 7.462\times 10^5$, $|\gamma_8| = 1.298\times 10^{12}$, $|\gamma_{12}| = 1.326\times 10^{19}$, $|\gamma_{16}| = 4.558\times 10^{26}$.

Comparing the truncated asymptotic series at $\eta = 0$ against the **exact hypergeometric PT NO-AHD solution** (`2307.06813` Eq. 51) for the `2605.14657` matching parameters ($U_0 = 8\pi\rho_c/3 = 3.43481$, $\eta(0.4) = 0.35075$, $\alpha = \mathrm{arccosh}(a(0.4)^2)/\eta(0.4) = 3.42319$) yields (`noahd_pt_benchmark.csv`):

| $k/k_B$ | $n^*$ | $\min_n |\Delta(kh^{-1})|$ | $n = 2$ | $n = 4$ | $n = 6$ | $n = 8$ | $n = 12$ | $n = 16$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `0.50` | `0` | `1.488` | `9.11` | `265.1` | `1.56e+04` | `1.56e+06` | `5.16e+10` | `5.65e+15` |
| `1.00` | `0` | `0.271` | `0.704` | `4.68` | `64.5` | `1.58e+03` | `3.20e+06` | `2.17e+10` |
| `2.00` | `0` | `0.0395` | `0.0483` | `0.0986` | `0.326` | `1.80` | `207.4` | `8.57e+04` |
| `3.00` | `2` | `7.74e-03` | `7.74e-03` | `9.29e-03` | `0.0162` | `0.0406` | `0.805` | `61.6` |
| `5.00` | `6` | `2.70e-04` | `4.67e-04` | `2.97e-04` | `2.70e-04` | `3.25e-04` | `9.72e-04` | `8.07e-03` |
| `8.00` | `10` | `1.68e-06` | `2.14e-05` | `6.31e-06` | `3.02e-06` | `2.00e-06` | `1.71e-06` | `2.96e-06` |

Because all odd $\gamma_{2m+1}(0) = 0$, the truncated series at $\eta = 0$ is purely imaginary in $k h_k^{-1}$ and misses the exponentially small non-perturbative real part $\mathrm{Re}(k h_{\rm ex}^{-1})$, setting the superasymptotic floor (e.g., `2.70e-4` at $k/k_B = 5.0$).

### 4.2 Direct Kinetic Truncation vs. Exact PT Hypergeometric Matching-Instant Sensitivity

Applying the truncated kinetic-bounce Riccati series directly at $t_0 = 0$ fails severely for $k/k_B \lesssim 2$ (`noahd_truncation.csv`, `noahd_matching_instant.csv`):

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

**Fairness comparison — exact PT hypergeometric matching-instant scan (hybrid):** Actual NO-AHD analyses (`2307.06813`, `2605.14657`) avoid direct small-$k$ series truncation by evaluating the *exact* hypergeometric PT NO-AHD solution $h_k^{\rm PT}(\eta_m)$ and matching it onto the kinetic era at the bounce-epoch end $t_m = 0.4\,t_{\rm Pl}$ (with $\alpha(t_m) = \mathrm{arccosh}(a(t_m)^2)/\eta(t_m)$). Scanning $t_m \in \{0.1, 0.2, 0.4, 0.6, 1.0, 2.0\}$ (`results.json["part4_pt_exact_matching_scan"]`) shows far better stability:

| $k/k_B$ | $P_{\rm avg}(t_m=0.1)$ | $P_{\rm avg}(t_m=0.4)$ | $P_{\rm avg}(t_m=2.0)$ | $P_{\rm avg}$ Max / Min | $P_{\rm coh,+}$ Max / Min |
|---:|---:|---:|---:|---:|---:|
| `0.20` | `1.34023` | `1.14519` | `1.01392` | `1.3218` | `1.3115` |
| `0.50` | `1.03198` | `1.01140` | `1.00062` | `1.0313` | `1.2246` |
| `1.00` | `1.00335` | `1.00100` | `1.00003` | `1.0033` | `1.1027` |
| `2.00` | `1.00017` | `1.00004` | `1.00000` | `1.0002` | `1.0128` |
| `5.00` | `1.00000` | `1.00000` | `1.00000` | `1.0000` | `1.0013` |

Even in the exact analytic PT realization, varying the phenomenological bounce-end matching instant $t_m$ across $[0.1, 2.0]\,t_{\rm Pl}$ still shifts the large-scale coherent power by `31.2%` (`k/k_B = 0.20`), `22.5%` (`0.50`), and `10.3%` (`1.00`)—and shifts $P_{\rm coh,+}$ from `0.676` ($t_m = 0.4$) to `0.886` ($t_m = 2.0$) at $k/k_B = 0.20$.

---

## 5. Limitations, Weakest Step, and Open Questions

- **Why this is `partial`:** It does not derive (or prove the non-existence of) a unique perturbation vacuum from full polymer LQG. It proves and quantifies that none of the four leading effective-LQC proposals removes the vacuum/instant ambiguity on a single fixed background—with the exact ANA bounce no-go theorem and exact $\mathbb{H}^+$ QHIH bounds as sharp mathematical results.
- **Weakest step / modeling caveats:**
  1. The late-time observable tracked consistently across all four proposals is $P_{\rm avg} = 1 + 2|\beta_k|^2$ (and $P_{\rm coh,+}$ at $t_{\rm ref} = 200$) on a kinetic-dominated tensor background, rather than propagating all the way through slow-roll horizon exit to capture the exact $k$-dependent oscillation phase of the CMB power spectrum (note in Step 0, full quadratic/Starobinsky scalar-vs-tensor mass differences are $\le 7.9\times 10^{-6}$ during the Planck era).
  2. In Part 4, the exact PT hypergeometric matching scan evaluates $\alpha(t_m)$ on a pure PT potential without the added $v_0$ shift or full PT-to-kinetic Hankel matching used in `2605.14657`; those authors note robustness to the bounce-mass shape in `2608.12181`, while acknowledging that choosing the NO-AHD prescription itself remains an input rather than a symmetry theorem.
  3. In Part 2, the massless minimally coupled ANA prescription uses orders $0, 2$ at $m=0$ and order $4$ at IR regulator mass $\mu$ (matching the structure of `1412.3524` Eqs. 36–37); alternative finite-renormalization schemes (or massive fields with $\xi \neq 0$) can shift the failure boundary, though the bounce no-go theorem holds identically for $\xi = 0, \mu \to 0$.
  4. In Part 3, the $\rho_{\rm cut} = 10^{-4}\rho_c$ interval is slightly wider than `2107.11054`'s $\rho = 10^{-4}\rho_{\rm Pl}$ ($\rho/\rho_c = 2.44\times 10^{-4}$), and the `-7.15e-5` difference in $D_k$ between `1e-3` and `1e-4` reflects finite `n_t = 161` `sinh`-grid discretization jitter.
- **Still open:** (i) Deriving the initial state of linear cosmological perturbations directly from full LQG / spinfoam / polymer quantum geometry; (ii) extending the unified audit to trans-Planckian modes, Bianchi-I anisotropic bounces, and non-kinetic (potential-dominated) bounces; (iii) propagating the exact $\mathcal{B}_{\rm orig}(k)$ boundary through slow-roll horizon exit to obtain the tightest possible $C_\ell$ envelope implied by QHIH alone (and combining with `2107.11054`'s NO intersection test).

---

## References Opened (arXiv HTML / Abstracts Inspected)

1. I. Agullo, W. Nelson, and A. Ashtekar, *Preferred instantaneous vacuum for linear scalar fields in cosmological space-times*, PRD 91, 064051 (2015), `arXiv:1412.3524` (full HTML opened).
2. A. Ashtekar and B. Gupt, *Quantum Gravity in the Sky*, CQG 34, 014002 (2017), `arXiv:1608.04228` (full HTML opened).
3. A. Ashtekar and B. Gupt, *Initial conditions for cosmological perturbations*, CQG 34, 035004 (2017), `arXiv:1610.09424` (full HTML opened).
4. E. Wilson-Ewing, *Testing loop quantum cosmology*, C. R. Physique 18, 207 (2017), `arXiv:1612.04551` (full HTML opened).
5. B. Elizaga Navascués, G. A. Mena Marugán, and S. Prado, *Non-oscillating power spectra in Loop Quantum Cosmology*, CQG 38, 035001 (2021), `arXiv:2005.10194` (full HTML opened).
6. B. Elizaga Navascués, G. A. Mena Marugán, and S. Prado, *Non-oscillating vacuum states and the quantum homogeneity and isotropy hypothesis in Loop Quantum Cosmology* (2021), `arXiv:2107.11054` (full HTML opened).
7. I. Agullo, A. Wang, and E. Wilson-Ewing, *Loop quantum cosmology: relation between theory and observations*, Handbook of Quantum Gravity (2023), `arXiv:2301.10215` (full HTML opened).
8. A. Alonso-Serrano, G. A. Mena Marugán, and A. Vicente-Becerril, *Analytic Primordial Power Spectrum in the Dressed Metric Approach to Loop Quantum Cosmology and Thermodynamics of Spacetime* (2023/2024), `arXiv:2307.06813` (full HTML opened). *(Note: Ref. [17] inside `2307.06813`, Elizaga Navascués, Mena Marugán, and Thiemann, CQG 36, 185010 (2019), was not independently opened.)*
9. G. A. Mena Marugán, A. Vicente-Becerril, and J. Yébana Carrilero, *Analytic and Numerical Study of Scalar Perturbations in Loop Quantum Cosmology* (2024), `arXiv:2404.04595` (abstract opened).
10. G. A. Mena Marugán, A. Vicente-Becerril, and J. Yébana Carrilero, *Comparing Analytic and Numerical Studies of Tensor Perturbations in Loop Quantum Cosmology* (2024), `arXiv:2409.18302` (abstract opened).
11. M. Henry, G. A. Mena Marugán, and A. Vicente-Becerril, *Starobinsky potential and power suppression in hybrid Loop Quantum Cosmology* (2025), `arXiv:2511.15553` (abstract opened).
12. A. Guillén et al., *Parametrization of the primordial power spectrum in loop quantum cosmology*, PRD 113, 126026 (2026), `arXiv:2605.14657` (full HTML opened).
13. A. Guillén, G. A. Mena Marugán, and A. Vicente-Becerril, *Robustness of the primordial power spectrum in hybrid loop quantum cosmology to approximations near the bounce* (2026), `arXiv:2608.12181` (full HTML opened).
