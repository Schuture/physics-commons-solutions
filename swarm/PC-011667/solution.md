# Resolution of the Disagreement Between Direct-Space and Laplace-Space Thrust Resummation (PC-011667)

## Executive Summary

Through a self-contained, single-command perturbative QCD benchmark suite ([thrust_resummation.py](file://thrust_resummation.py), [run_benchmark.py](file://run_benchmark.py), full outputs in [benchmark_results.json](file://benchmark_results.json)) built from the exact Catani–Trentadue–Turnock–Webber (CTTW) Sudakov radiator $g_1, f_2\text{--}f_5$ (`2502.01570` App. A), exact analytic LO thrust, and Weinzierl NNLO tables (`0904.1077` Table 0), we resolve the 15–20% discrepancy between Aglietti, Ferrera, Ju, and Miao (`2502.01570`, PRL 134, 251904 (2025)) and Buonocore, Nason, Rottoli, and Torrielli (`2603.06091`, JHEP 2026; see also Benitez et al. `2412.15164` and the Event-Shape Task Force High-Priority Recommendation #4 in `2609.03002`).

Our five core findings are:

1. **No 15–20% resummation-space gap exists in any consistent CTTW formulation.**
   - At the **unmatched resummed** level ($\alpha_s(m_Z) = 0.118$, $\mu_R = \mu_L = Q = m_Z$, $n_f = 5$), the Direct D / Laplace Minimal Prescription (MP) ratio converges smoothly order by order across the fit window $0.06 \le \tau \le 0.15$: at $\tau = 0.15$, it shrinks from $+3.92\%$ (NLL) $\to +2.27\%$ (NNLL) $\to +1.93\%$ ($\text{N}^3\text{LL}$) $\to \mathbf{+1.74\%}$ ($\text{N}^4\text{LL}$), and at $\tau = 0.06, 0.10$ it is only $+0.31\%, +1.21\%$ at $\text{N}^4\text{LL}$. All four Buonocore et al. direct-space variants (A, B, C, D) lie within $[-4.26\%, +2.06\%]$ of Laplace MP across $[0.06, 0.15]$ at $\text{N}^4\text{LL}$; changing $L = \ln N \to \ln\bar N$ shifts Laplace MP by only $+0.18\%\text{--}+0.22\%$ at $\text{N}^4\text{LL}$, and switching Minimal Prescription to Borel prescription ($W=2$) shifts NLL by only $-0.19\%\text{ to }+0.28\%$.
   - At the **consistently matched** level (where modified logarithms and $N$-space shifts are consistently expanded and subtracted in the fixed-order remainder $D$ up to $\mathcal{O}(\alpha_s^3)$), Direct D ($p=1$) vs. Laplace MP ($N_0$) converges monotonically from NLL+LO ($+25.38\%$ at $\tau = 0.15$) $\to$ NNLL+NLO ($+10.58\%$) $\to$ $\text{N}^3\text{LL}+\text{NNLO}$ ($\mathbf{+5.61\%}$; $+1.02\%$ at $\tau=0.06$, $+3.88\%$ at $\tau=0.10$) $\to$ $\text{N}^4\text{LL}+\text{NNLO}$ ($\mathbf{+4.53\%}$; $+2.31\%$ at $\tau=0.06$, $+3.92\%$ at $\tau=0.10$, $+2.97\%$ at $\tau=0.25$). Adopting `2603.06091` Eq. (42)'s cumulative order counting ($\text{N}^k\text{LL}+\text{N}^{k-1}\text{LO}$), our curves reproduce the vector-extracted ratios of `2603.06091` Fig. 7 to $0.17\%\text{--}0.57\%$ at $\text{N}^4\text{LL}+\text{N}^3\text{LO}$ ($1.0453$ vs. $1.0403$ at $\tau=0.15$) and $0.7\%\text{--}1.6\%$ at $\text{NNLL}+\text{NLO}$ and $\text{N}^3\text{LL}+\text{N}^2\text{LO}$. Every consistent matching variant ($p=1$, $p=2$, $\mu_M = 0.4Q$, $\sigma_0$ vs. $\sigma_{\mathrm{tot}}$, multiplicative/$\log$-$R$, Direct C vs. D, consistent $N_c(\Sigma=1) = -1.676$) keeps the matched direct-vs-Laplace shift within **$-1.26\%$ to $+6.67\%$** across $0.06 \le \tau \le 0.15$ at $\text{N}^3\text{LL}+\text{NNLO}$ (with Weinzierl MC error $\le 0.02\%$ on ratios and $\le 0.35\%$ on individual spectra).

2. **Exact Laplace-Shift Lower-Bound Theorem & Forensic Diagnosis of `2502.01570` Fig. 1.**
   - By exact contour translation $N' = N - N_c$, the $N$-space unitarity shift $L = \ln N \mapsto \ln(N - N_c)$ (`2502.01570` Eq. 16) acts **exactly** on the differential spectrum at all logarithmic orders as $\frac{d\Sigma(\tau; N_c)}{d\tau} = e^{N_c \tau}\frac{d\Sigma_0(\tau)}{d\tau}$.
   - **Strict Lower-Bound Theorem:** Any consistently $R$-matched spectrum $R_{\mathrm{cons}}'(\tau; N_c) = \text{FO}_3'(\tau) + e^{N_c\tau}\,\Delta_4(\tau)$ with $N_c \le 0$ satisfies $R_{\mathrm{cons}}'(\tau; N_c) > \text{FO}_3'(\tau)$ whenever the $\mathcal{O}(\alpha_s^4+)$ resummed excess $\Delta_4(\tau) > 0$ (which holds throughout $\tau \in [0.06, 0.30]$; verified also for consistent multiplicative/$\log$-$R$ matching, which stays within $1.06\text{--}1.15 \times \text{FO}_3'$).
   - Extracting the exact vector curves from `2502.01570` Fig. 1 (Page 8, where the unclipped paths extend to $\tau = 0.30$), we find: (i) Aglietti et al.'s **$\tau$-space** curves (`N3LL_tau`, `N4LL_tau`) agree with our standard consistent Direct D ($p=1$) curves to **$0.26\%\text{--}1.94\%$** across $\tau \in [0.04, 0.145]$; (ii) their **$N$-space** curve (`N4LL_N`) falls **below** fixed-order NNLO by $-3.5\%$ at $\tau = 0.145$, $-11.9\%$ at $\tau = 0.20$, $-21.1\%$ at $\tau = 0.25$, and **$-34.9\%$** at $\tau = 0.295$ ($0.1135$ vs. $\text{FO}_3' = 0.1744$), which is **mathematically impossible** under any consistent $R$-matching or multiplicative matching with $N_c \le 0$; (iii) inverting the exact shift residual $\Delta(\tau)/(C\Sigma_0') = e^{N_c^{\mathrm{eff}}\tau} - 1$ yields a nearly $\tau$-independent constant $N_c^{\mathrm{eff}} \approx -0.95 \text{ to } -1.02$ across $\tau \in [0.10, 0.295]$, and the **unsubtracted $N$-space shift model** $C e^{N_c\tau}\Sigma_0'(\tau) + D_0'(\tau)$ with $N_c = -1.00$ reproduces `2502.01570`'s vector `N4LL_N` curve to **$0.01\%\text{--}1.08\%$** across the entire range $\tau \in [0.06, 0.295]$ (while failing to vanish at higher log order because $(e^{N_c\tau}-1)[C\Sigma_0']_{\mathcal{O}(\alpha_s^3)}$ is an uncancelled $\mathcal{O}(\alpha_s N_c \tau \ln\tau)$ non-singular power shift). This simultaneously accounts for all four reported anomalies in `2502.01570`: the 15–20% gap at $\tau=0.15$ ($+21.6\%\text{--}+22.2\%$ in our $N_c=-1.00$ unsubtracted ablation), non-convergence from NLL to $\text{N}^4\text{LL}$, failure to merge with NNLO at large $\tau$, and the upward $\alpha_s(m_Z)$ shift.

3. **Two Independently Verified Published Errata Discovered During Exact Calibration.**
   - **`2502.01570` Appendix A, Eq. (25) ($f_5$) & Eq. (39) ($C_2$):** Checking $g_1, f_2\text{--}f_5$ to 40 digits against the exact 5-loop CTTW RGE second-derivative identity reveals a spurious inner factor of $\lambda$ in the $A_2 \gamma_E^3$ term of Eq. (25) (`-12 \gamma_E^3 \beta_0^6 \lambda P_3(\lambda)` inside an outer `\lambda(...)`), causing a $1.44\%$ error on $f_5''(\lambda)$; removing the extra $\lambda$ reduces the RGE residual to $\mathbf{5.48 \times 10^{-31}}$. Its numerical impact on the $\text{N}^4\text{LL}$ spectrum is negligible ($-0.027\%$ to $-0.038\%$ on $[0.06, 0.15]$) and does **not** explain the 15–20% gap. (Eq. 39 also prints $\gamma^3$ for $\gamma_E^3$.)
   - **`2603.06091` Table 1 ($\mathcal{R}_{\log}(1)$):** All 12 entries of Table 1 are reproduced to $\le 3.23 \times 10^{-5}$ if and only if $C(\alpha_s)$ is evaluated as $1 + \sum_{n=1}^3 C_n (\alpha_s/\pi^2)^n = C(a_s/\pi)$ instead of $C(a_s) = 1 + \sum_{n=1}^3 C_n (\alpha_s/\pi)^n$. This overall constant cancels identically in unmatched direct/Laplace ratios and shifts matched ratios by $< 0.13\%$ at $\text{N}^3\text{LL}+\text{NNLO}$.

4. **Scale-Variation Coverage & Theta-Function Approximation.**
   - At $\text{N}^4\text{LL}+\text{NNLO}$, **3-point ($\mu_R$)** bands fail to cover the true $+2.3\%\text{--}+4.5\%$ direct-vs-Laplace shift at every point in $[0.06, 0.25]$. **7-point ($\mu_R, \mu_L$)** bands with $p=1$ modified logs overlap at $\tau=0.06$ and $0.25$ but **do not overlap** at $\tau=0.10$ ($[0.9855, 1.0081]$ vs. $[1.0232, 1.0507]$) or $\tau=0.15$ ($[0.9819, 1.0101]$ vs. $[1.0151, 1.0609]$), closely reproducing `2603.06091` Fig. 7. Expanding to **21-point ($\mu_R, \mu_L, \mu_M$)** bands via `2511.16723` dynamical modified logs ($p=1$, $\mu_M/Q \in \{0.3, 0.4, 0.5\}$) achieves full overlap across the entire $[0.06, 0.25]$ range ($[0.9826, 1.0323]$ at $0.06$, $[0.9889, 1.0468]$ at $0.10$, $[0.9785, 1.0569]$ at $0.15$), reproducing `2603.06091` Fig. 8.
   - Independently verifying `2603.06091` Sec. 6 via an exact Euler-accelerated saddle-line Bromwich integral (converged to $3.06 \times 10^{-6}$), dropping the theta-function approximation at LL (`full` vs. `trunc`) suppresses the peak ($\text{full/trunc} = 0.630$ at $\tau=0.02$) and hardens the tail ($1.046, 1.261, 1.486$ at $\tau=0.06, 0.10, 0.15$; cutoff variation $\tau_L \to 2\tau_L$ shifts by $-3.0\%$ to $-5.1\%$). This is a genuine all-order subleading-log ambiguity shared by standard analytic CTTW resummation in both $N$-space and $\tau$-space, separate from the $N$-vs-$\tau$ inversion gap.

5. **Irreducible Uncertainty Prescription & $\Delta\alpha_s(m_Z)$ Impact.**
   - Across the standard fit window $0.06 \le \tau \le 0.15$, the **true irreducible matched direct-vs-Laplace shift** is $+1.0\% \text{ to } +5.6\%$ at $\text{N}^3\text{LL}+\text{NNLO}$ ($+2.3\% \text{ to } +4.5\%$ at $\text{N}^4\text{LL}+\text{NNLO}$, or $-1.3\%\text{ to }+3.5\%$ with $p=2$ and $+0.5\%\text{ to }+3.2\%$ with $\mu_M=0.4Q, p=1$).
   - Computing the exact logarithmic sensitivity $S(\tau) = \partial\ln(d\sigma/d\tau)/\partial\alpha_s(m_Z) \approx 14.5\text{--}15.9$ across $[0.06, 0.15]$, the **true irreducible shift** corresponds to a purely perturbative shift of $\mathbf{\Delta\alpha_s(m_Z) = +0.0023}$ ($+0.00235$ at $\text{N}^3\text{LL}+\text{NNLO}$, $+0.00231$ at $\text{N}^4\text{LL}+\text{NNLO}$ — i.e., $\pm 0.0012$ half-width symmetric uncertainty if bracketed between both spaces, or covered cleanly by 21-point $(\mu_R,\mu_L,\mu_M)$ bands). By contrast, an **unsubtracted $N_c = -1.00$ shift** induces a spurious $\mathbf{\Delta\alpha_s(m_Z) = +0.0086}$ across $[0.06, 0.15]$, quantitatively explaining the $+0.0061$ jump from $\sim 0.1120$ to $0.1181$ in `2502.01570` once non-perturbative shape parameters absorb part of the slope.

---

## 1. Exact Analytic Framework & Mathematical Proofs

### 1.1 CTTW Resummation and Exact 5-Loop RGE Verification

For $e^+e^- \to \text{hadrons}$ at $Q = m_Z = 91.1876\text{ GeV}$ ($n_f = 5$, $a_s \equiv \alpha_s(Q)/\pi$), the cumulative thrust distribution $R_T(\tau) = \frac{1}{\sigma}\int_0^\tau d\tau'\,\frac{d\sigma}{d\tau'}$ factorizes in CTTW formalism (`2502.01570` Eqs. 3–7; `2603.06091` Eqs. 28–38) as
$$R_T(\tau) = C(a_s)\,\Sigma(\tau, a_s) + D(\tau, a_s), \qquad \Sigma(\tau, a_s) = \frac{1}{2\pi i}\int_{\mathcal{C}} \frac{dN}{N}\,e^{N\tau}\,e^{\mathcal{F}(a_s, L)},$$
with $L = \ln N$, $\lambda = \beta_0 a_s L$, and
$$\mathcal{F}(a_s, L) = \frac{1}{\beta_0 a_s} g_1(\lambda) + f_2(\lambda) + a_s f_3(\lambda) + a_s^2 f_4(\lambda) + a_s^3 f_5(\lambda) + \mathcal{O}(a_s^4).$$
The Sudakov exponent obeys the exact all-order renormalization-group second-derivative identity (`2502.01570` App. A, derived from the quark jet + soft radiator integral with $\bar N = N e^{\gamma_E}$):
$$\frac{\partial^2 \mathcal{F}(a_s, L)}{\partial L^2} = -2\Big[2 A\big(a_s(2X)\big) - A\big(a_s(X)\big)\Big] - \beta_0 a_s \frac{\partial}{\partial X} B\big(a_s(X)\big), \qquad X \equiv \lambda + \beta_0 a_s \gamma_E,$$
where $a_s(X)$ solves the exact 5-loop beta-function equation $\frac{da_s}{dX} = \frac{1}{a_s(0)}\sum_{k=0}^4 \frac{\beta_k}{\beta_0} a_s^{k+2}$ with $a_s(0) = a_s$, and $A(a) = \sum_{k=1}^5 A_k a^k$, $B(a) = \sum_{k=1}^4 B_k a^k$.

Evaluating this identity at $\lambda_0 = 0.21$ to 40 decimal digits using `mpmath` (`verify_f1_to_f5_rge()` in [thrust_resummation.py](file://thrust_resummation.py)) confirms $g_1, f_2, f_3, f_4$ to $10^{-33}\text{--}10^{-38}$ and exposes **Published Erratum 1**: in `2502.01570` Eq. (25), the $A_2$ bracket prints `-12 \gamma_E^3 \beta_0^6 \lambda P_3(\lambda)` inside an outer `\lambda(...)`, inserting an extraneous factor of $\lambda$. Removing this inner $\lambda$ collapses the relative RGE residual of $f_5''(0.21)$ from $1.441 \times 10^{-2}$ to $5.475 \times 10^{-31}$ (Table 1).

### 1.2 Exact Laplace-Shift Theorem and Consistent-Matching Lower Bound

**Theorem 1 (Exact Laplace-Shift Identity).** *Let $\Sigma_0(\tau) = \frac{1}{2\pi i}\int_{\mathcal{C}} \frac{dN}{N} e^{N\tau} e^{\mathcal{F}(a_s, \ln(\frac{\mu_L}{Q}N))}$ be the unshifted Minimal Prescription cumulant, and let $\Sigma(\tau; N_c)$ be defined by the linear $N$-space shift $L_{\mu_L} = \ln(\frac{\mu_L}{Q}N) \mapsto \ln(\frac{\mu_L}{Q}N - N_c)$ (`2502.01570` Eq. 16; `2603.06091` Eq. 44 with $p=1$) for any real $N_c$ with the Hankel contour $\mathcal{C}$ placed to the right of both $0$ and $s \equiv N_c Q/\mu_L$ (and to the left of the Landau branch point $N_L + s$). Then, at all logarithmic orders and identically for every $a_s$ (real or complex):*
$$\frac{d\Sigma(\tau; N_c)}{d\tau} = \frac{1}{2\pi i}\int_{\mathcal{C}} dN\,e^{N\tau}\,e^{\mathcal{F}(a_s, \ln(\frac{\mu_L}{Q}(N - s)))} = e^{s\tau}\,\frac{d\Sigma_0(\tau)}{d\tau}, \qquad s = \frac{Q}{\mu_L} N_c.$$

*Proof.* Differentiating $\Sigma(\tau; N_c)$ with respect to $\tau$ cancels the $1/N$ prefactor (leaving an integrand holomorphic in the entire strip between the shifted branch point $s$ and the shifted Landau pole $N_L + s$). Substituting $N' = N - s$ shifts the Hankel contour horizontally by $-s$ without crossing any singularity, pulling out $e^{s\tau}$ identically. $\square$

**Corollary 1 (Consistent-Matching Strict Lower Bound).** *For any fixed $N_c \le 0$ at $\mu_L = Q$, the fixed-order expansion of the shifted differential spectrum up to $\mathcal{O}(a_s^m)$ satisfies $\big[C(a_s)\frac{d\Sigma(\tau; N_c)}{d\tau}\big]_{\mathcal{O}(a_s^m)} = e^{N_c\tau}\big[C(a_s)\frac{d\Sigma_0(\tau)}{d\tau}\big]_{\mathcal{O}(a_s^m)}$. Consequently, ANY consistently $R$-matched (additive) differential spectrum is given identically by:*
$$\frac{dR_{\mathrm{cons}}(\tau; N_c)}{d\tau} = \frac{dR_{\mathrm{FO}}^{(m)}(\tau)}{d\tau} + e^{N_c\tau}\,\Delta_{m+1}(\tau), \qquad \Delta_{m+1}(\tau) \equiv C(a_s)\frac{d\Sigma_0(\tau)}{d\tau} - \left[C(a_s)\frac{d\Sigma_0(\tau)}{d\tau}\right]_{\mathcal{O}(a_s^m)}.$$
*In particular, wherever the $\mathcal{O}(a_s^{m+1})$ resummed remainder $\Delta_{m+1}(\tau) > 0$, we have the strict, $N_c$-independent bounds:*
$$\frac{dR_{\mathrm{FO}}^{(m)}(\tau)}{d\tau} < \frac{dR_{\mathrm{cons}}(\tau; N_c)}{d\tau} \le \frac{dR_{\mathrm{cons}}(\tau; 0)}{d\tau} \qquad \forall\, N_c \le 0.$$

At NNLO ($m=3$) with $\alpha_s(m_Z) = 0.118$, $\Delta_4(\tau) > 0$ holds everywhere on $\tau \in [0.06, 0.30]$ (e.g., at $\text{N}^4\text{LL}+\text{NNLO}$, $\Delta_4(0.145) = +0.1690$, $\Delta_4(0.20) = +0.0842$, $\Delta_4(0.25) = +0.0465$, $\Delta_4(0.295) = +0.0274$). Hence **no consistent additive/$R$-matched calculation with any $N_c \le 0$ can ever fall below fixed-order NNLO on $[0.06, 0.30]$** (and consistent multiplicative/$\log$-$R$ matching likewise remains at $1.06\text{--}1.15\times\text{FO}_3'$ everywhere on $[0.06, 0.295]$).

**Corollary 2 (Effect of an Unsubtracted $N$-Space Shift).** *If the shift $L \mapsto \ln(N - N_c)$ is applied to $\Sigma(\tau; N_c)$ while the fixed-order remainder $D_0'(\tau) = \text{FO}_m'(\tau) - [C\Sigma_0']_{\mathcal{O}(a_s^m)}$ is computed from the unshifted singular expansion ($N_c = 0$), an uncancelled $\mathcal{O}(a_s N_c \tau \ln\tau)$ non-singular error remains:*
$$\frac{dR_{\mathrm{unsub}}(\tau; N_c)}{d\tau} - \frac{dR_{\mathrm{cons}}(\tau; 0)}{d\tau} = \big(e^{N_c\tau} - 1\big)\,C(a_s)\frac{d\Sigma_0(\tau)}{d\tau} \approx N_c \tau \cdot C(a_s)\frac{d\Sigma_0(\tau)}{d\tau}.$$
*Because this spurious term starts at $\mathcal{O}(\alpha_s^1)$ rather than $\mathcal{O}(\alpha_s^{m+1})$, it (i) grows linearly with $\tau$, driving the spectrum arbitrarily far below fixed order at $\tau = 0.15\text{--}0.30$, and (ii) **never diminishes** when increasing logarithmic accuracy from NLL to $\text{N}^4\text{LL}$.*

### 1.3 Analytic Continuation of $p=2$ Modified $N$-Space Logarithms

For `2603.06091` Eq. (44) with $p=2$, $L_N = \frac{1}{2}\ln(N^2 - N_0)$ ($N_0 < 0$), naive evaluation of `0.5*log(N**2 - N0)` crosses the principal branch cut of $\ln$ along $\arg(N) = \pi/2$ on any Hankel contour with $\phi \in (\pi/2, \pi)$. Writing the exact analytic continuation
$$L_N = \ln N + \frac{1}{p}\ln\!\left(1 - \frac{N_0}{N^p}\right)$$
with contour abscissa $c > |N_0|^{1/p}/\sin\phi$ removes all branch-cut crossings and restores Hankel contour independence to $4.8 \times 10^{-16}$ (verified in [thrust_resummation.py](file://thrust_resummation.py)).

---

## 2. Benchmark Calibration & Numerical Convergence Verification

All numbers in Tables 1–7 are produced deterministically by [run_benchmark.py](file://run_benchmark.py) and saved in [benchmark_results.json](file://benchmark_results.json).

### 2.1 Exact RGE Verification & Erratum 1 (`2502.01570` Eq. 25)

| Function | $f_k(0)$ | Exact RGE $\text{LHS}$ ($\lambda_0 = 0.21$) | Exact RGE $\text{RHS}$ ($\lambda_0 = 0.21$) | Relative Residual | $\text{N}^4\text{LL}$ Spectrum Shift ($\tau=0.06 / 0.10 / 0.15$) |
| :--- | :---: | :---: | :---: | :---: | :---: |
| $g_1$ | $0.0$ | $-5.819875$ | $-5.819875$ | $0.00 \times 10^{0}$ | — |
| $f_2$ | $0.0$ | $-53.83110$ | $-53.83110$ | $1.52 \times 10^{-38}$ | — |
| $f_3$ | $0.0$ | $-740.3220$ | $-740.3220$ | $8.61 \times 10^{-36}$ | — |
| $f_4$ | $0.0$ | $-12219.81$ | $-12219.81$ | $8.14 \times 10^{-33}$ | — |
| $f_5$ (corrected) | $0.0$ | $-269987.9$ | $-269987.9$ | $\mathbf{5.48 \times 10^{-31}}$ | baseline |
| $f_5$ (`2502.01570` Eq. 25 printed) | $0.0$ | $-266097.8$ | $-269987.9$ | $\mathbf{1.44 \times 10^{-2}}$ | $-0.027\% / -0.032\% / -0.038\%$ |

### 2.2 Exact Reproduction of `2603.06091` Eq. (39) & Table 1 (Erratum 2)

For `2603.06091` Eq. (39) (LL series at $\tau = 1$, $\alpha_s = 0.118$), our engine gives $1 + 6.569\times 10^{-2} + 4.104\times 10^{-3} - 1.510\times 10^{-4} = 1.06965$ (published: $1.06965$) and full MP $1.06947$ (published: $1.06947$). For Table 1 ($\mathcal{R}_{\log}(1)$ across NLL–$\text{N}^4\text{LL}$), exact reproduction of all 12 entries (max $|\Delta| = 3.23 \times 10^{-5}$) occurs uniquely with $C(a_s/\pi) = 1 + \sum C_n (\alpha_s/\pi^2)^n$:

| Order | Conj ($C=1$) | Conj ($C(a_s)$) | Conj ($C(a_s/\pi)$) | Pub Table 1 Conj | Direct C ($C(a_s/\pi)$) | Pub Direct C | Direct D ($C(a_s/\pi)$) | Pub Direct D |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| NLL | $1.06849$ | $1.06849$ | $1.06849$ | $1.0685$ | $1.00000$ | $1.0000$ | $1.00000$ | $1.0000$ |
| NNLL | $1.08134$ | $1.04249$ | $1.06898$ | $1.0690$ | $1.04363$ | $1.0436$ | $1.04519$ | $1.0452$ |
| $\text{N}^3\text{LL}$ | $1.08599$ | $1.05423$ | $1.07431$ | $1.0743$ | $1.06517$ | $1.0652$ | $1.06650$ | $1.0665$ |
| $\text{N}^4\text{LL}$ | $1.08784$ | $1.05738$ | $1.07618$ | $1.0762$ | $1.07273$ | $1.0727$ | $1.07348$ | $1.0735$ |

Notice also that `2502.01570` Eqs. (38–40) define $C_1 = -0.956473, C_2 = +4.7366, C_3 = +23.5982$ normalized to $\sigma_{\mathrm{tot}}$, whereas `2603.06091` Sec. 4.2 discusses $\sigma_0$ normalization ($C_1^{\mathrm{Born}} = C_1 + 1 = +0.043527$). We test all three conventions ($C(a_s)$ in $\sigma_{\mathrm{tot}}$, $C^{\mathrm{Born}}(a_s)$ in $\sigma_0$, and $C(a_s/\pi)$) explicitly in Section 4.2 and verify they alter matched Direct/Laplace ratios by $\le 0.21\%$.

### 2.3 Numerical Convergence & Fixed-Order Expansion Checks

Every numerical method is verified at least one resolution beyond the relied production setting (at $\tau = 0.10$, $\text{N}^4\text{LL}$ unless noted):

| Verification Check | Parameter Scan (Relied vs. Beyond) | Maximum Relative Difference |
| :--- | :--- | :---: |
| Analytic singular LO vs. Laplace $\mathcal{O}(a_s^1)$ | $\frac{1}{2}C_F(4\ln(1/\tau)/\tau - 3/\tau) = 41.40226915$ | $6.86 \times 10^{-16}$ |
| Laplace vs. Direct D $\mathcal{O}(a_s^1 / a_s^2 / a_s^3)$ | $R=0.004, N_{\mathrm{FFT}}=16$ | $6.58 \times 10^{-9} / 3.57 \times 10^{-9} / 4.28 \times 10^{-7}$ |
| Cauchy-FFT convergence ($c_3$) | $(R, N_{\mathrm{FFT}}) \in \{(0.008,12), (0.004,16), (0.002,24)\}$ | $5.45 \times 10^{-12}$ ($12\text{ vs }16$), $1.64 \times 10^{-11}$ ($24\text{ vs }16$) |
| MP contour independence ($c, \phi$) | $c \in \{1.0, 1.5, 2.5, 5.0\}$, $\phi/\pi \in \{0.65, 0.75, 0.85\}$ | $7.34 \times 10^{-16}$ |
| MP truncation & quadrature ($u_{\max}, n_{\mathrm{pts}}$) | $u_{\max} \in \{40, 80, 120\}$, $n_{\mathrm{pts}} \in \{200, 400, 800\}$ | $2.91 \times 10^{-13}$ ($u_{\max}=40$), $1.47 \times 10^{-16}$ ($n_{\mathrm{pts}}=800$) |
| Eq. (33) vs. Eq. (34) & Direct D FD step | $\epsilon/\tau \in \{10^{-3}, 10^{-4}, 10^{-5}\}$ | $5.54 \times 10^{-9}$ (MP, $10^{-4}$), $2.22 \times 10^{-8}$ (Direct D, $10^{-5}$) |
| Borel quadrature & $W$ (NLL, $\tau=0.10$) | $(n_w, n_\theta) = (64,96)$ vs. $(128,192)$ at $W=2$; $W=3$ | $4.3 \times 10^{-13}$ (quad); $-0.036\%$ ($W=2$) / $+0.004\%$ ($W=3$) vs. MP |
| Theta-approx LL full exp quadrature | $(n_t, x_{\max}) = (400, 300)$ vs. $(600, 500)$ on $[0.06, 0.15]$ | $3.06 \times 10^{-6}$ |

---

## 3. Unmatched Resummed Ablation ($\mu_R = \mu_L = Q$, $\alpha_s = 0.118$)

Table 3 and [fig1_unmatched_ablation.png](file://figures/fig1_unmatched_ablation.png) summarize the purely resummed (unmatched) comparison across orders and formulations.

### 3.1 Order-by-Order Convergence (Direct D vs. Laplace MP)

| Order | $\tau = 0.06$ | $\tau = 0.10$ | $\tau = 0.15$ | MP($\ln\bar N$)/MP ($\tau=0.15$) | Interacting Saddle/MP ($\tau=0.15$) |
| :--- | :---: | :---: | :---: | :---: | :---: |
| NLL | $-10.46\%$ | $-3.71\%$ | $+3.92\%$ | $+9.80\%$ | $+10.21\%$ |
| NNLL | $-4.00\%$ | $-0.68\%$ | $+2.27\%$ | $+1.36\%$ | $+9.09\%$ |
| $\text{N}^3\text{LL}$ | $-1.07\%$ | $+0.67\%$ | $+1.93\%$ | $+0.76\%$ | $+8.49\%$ |
| $\text{N}^4\text{LL}$ | $\mathbf{+0.31\%}$ | $\mathbf{+1.21\%}$ | $\mathbf{+1.74\%}$ | $\mathbf{+0.20\%}$ | $+7.93\%$ |

### 3.2 Formulation Variants at $\text{N}^4\text{LL}$ (Relative to Laplace MP)

| Unmatched Variant | $\tau = 0.02$ | $\tau = 0.06$ | $\tau = 0.10$ | $\tau = 0.15$ | $\tau = 0.25$ |
| :--- | :---: | :---: | :---: | :---: | :---: |
| Direct A (`2603.06091` Eq. 35, diff expanded) | $-16.14\%$ | $-4.26\%$ | $-1.56\%$ | $+0.13\%$ | $+2.52\%$ |
| Direct B (`2603.06091` Eq. 36, diff exponentiated) | $-7.20\%$ | $-0.56\%$ | $+0.46\%$ | $+1.07\%$ | $+2.39\%$ |
| Direct C (`2603.06091` Eq. 37, cumulant expanded) | $-7.12\%$ | $-0.00\%$ | $+1.25\%$ | $+2.06\%$ | $+3.48\%$ |
| Direct D (`2603.06091` Eq. 38, cumulant exponentiated) | $-6.72\%$ | $+0.31\%$ | $+1.21\%$ | $+1.74\%$ | $+2.73\%$ |
| Naive Eq. (9) Taylor (expanding $1/\Gamma(1-g_1')$) | $-26.83\%$ | $-13.83\%$ | $-7.00\%$ | $-0.00\%$ | $+15.43\%$ |
| Laplace MP with $L = \ln\bar N$ ($\gamma_E$-absorbed) | $+0.56\%$ | $+0.22\%$ | $+0.18\%$ | $+0.20\%$ | $+0.30\%$ |
| Direct D with $\bar L_\tau = \ln(e^{\gamma_E}/\tau)$ | $-2.99\%$ | $+2.23\%$ | $+2.36\%$ | $+2.49\%$ | $+3.13\%$ |
| Interacting Saddle Point (`2506.18707` Eqs. 18–20) | — | $+0.83\%$ | $+5.24\%$ | $+7.93\%$ | $+13.00\%$ |
| Borel Prescription $W=2$ vs. MP (at NLL) | $+1.23\%$ | $+0.28\%$ | $-0.04\%$ | $-0.19\%$ | $-0.30\%$ |

**Key conclusions at the unmatched level:**
1. Standard CTTW direct-space resummation (Direct D or C, keeping $1/\Gamma(1-g_1')$ resummed) agrees with Laplace MP to **$+0.3\%\text{ to }+1.7\%$** across $[0.06, 0.15]$ at $\text{N}^4\text{LL}$ and converges monotonically from NLL onward.
2. Dropping the resummation of $1/\Gamma(1-g_1')$ (Naive Eq. 9) severely distorts the peak and $\tau = 0.06$ ($-13.8\%$), while crossing $0\%$ at $\tau = 0.15$ — it does **not** reproduce a $+15\text{--}20\%$ positive excess at $\tau = 0.15$.
3. The interacting Gaussian saddle-point approximation (`2506.18707`) retains a non-vanishing $+5.2\%\text{ to }+7.9\%$ positive anharmonic error at $\tau = 0.10\text{--}0.15$ (in the opposite direction from `2502.01570`'s suppressed $N$-space curves).
4. Neither Landau-pole regularization (Minimal vs. Borel, $< 0.3\%$) nor $L = \ln N$ vs. $\ln\bar N$ ($0.2\%$) contributes materially in $[0.06, 0.15]$.

![Unmatched Resummed Ablation](file://figures/fig1_unmatched_ablation.png)

---

## 4. Matched Ingredient-by-Ingredient Ablation & Forensic Audit

### 4.1 Order-by-Order Matched Progression & Reproduction of `2603.06091` Fig. 7

Matching to exact analytic LO $A(\tau)$ and Weinzierl NNLO $B(\tau), C(\tau)$ (`0904.1077` Table 0, normalized to $\sigma_{\mathrm{tot}}$) with consistent Cauchy-FFT subtraction of the modified-log/shifted expansions yields smooth order-by-order convergence across all four benchmark points:

| Order ($\tau_{\max}$) | $N_0$ (cons.) | $N_c$ ($\Sigma=1$) | Direct $p=1$ / Laplace $N_0$ ($\tau = 0.06 / 0.10 / 0.15 / 0.25$) | Direct $p=1$ / Unshifted $N$ | Direct $p=1$ / Unsub. $N_c=-1.0$ |
| :--- | :---: | :---: | :---: | :---: | :---: |
| NLL+LO ($1/3$) | $-2.1110$ | $-1.9536$ | $-0.61\% / +12.52\% / +25.38\% / +32.86\%$ | $-5.46\% / +3.01\% / +10.03\% / +7.93\%$ | $+0.57\% / +14.46\% / +29.65\% / +49.65\%$ |
| NNLL+NLO ($0.4227$) | $-2.3213$ | $-1.7405$ | $+0.03\% / +5.90\% / +10.58\% / +15.17\%$ | $-2.02\% / +1.67\% / +4.10\% / +5.30\%$ | $+4.33\% / +13.29\% / +23.55\% / +50.36\%$ |
| $\text{N}^3\text{LL}+\text{NNLO}$ ($0.4539$) | $-2.2665$ | $-1.6762$ | $\mathbf{+1.02\% / +3.88\% / +5.61\% / +6.42\%}$ | $+0.03\% / +1.81\% / +2.58\% / +2.31\%$ | $+6.64\% / +13.66\% / +22.21\% / +46.98\%$ |
| $\text{N}^4\text{LL}+\text{NNLO}$ ($0.4539$) | $-1.4482$ | $-1.6513$ | $\mathbf{+2.31\% / +3.92\% / +4.53\% / +2.97\%}$ | $+1.53\% / +2.32\% / +2.11\% / -0.76\%$ | $+8.22\% / +14.21\% / +21.60\% / +42.02\%$ |

**Exact reproduction of `2603.06091` Fig. 7:** Note an important nomenclature distinction between the two papers: `2502.01570` labels fixed-order 3-jet accuracy ($\mathcal{O}(\alpha_s^3) = \text{NNLO}$), whereas `2603.06091` Eq. (42) labels cumulative/2-jet accuracy ($\mathcal{O}(\alpha_s^3) = \text{N}^3\text{LO}$, so $\text{N}^k\text{LL}+\text{N}^{k-1}\text{LO}$ matches $\text{NNLL}+\mathcal{O}(\alpha_s^1)$, $\text{N}^3\text{LL}+\mathcal{O}(\alpha_s^2)$, and $\text{N}^4\text{LL}+\mathcal{O}(\alpha_s^3)$). Evaluating our consistent Direct D ($p=1$) / $\text{N}^4\text{LL}_N(N_0)+\mathcal{O}(\alpha_s^3)$ ratios in `2603.06091`'s Eq. (42) counting reproduces their vector-extracted Fig. 7 lower panel closely ([fig2_matched_forensic_reproduction.png](file://figures/fig2_matched_forensic_reproduction.png), right panel):
- $\text{NNLL}_\tau+\mathcal{O}(\alpha_s^1)$: ours $[0.9652, 1.0092, 1.0606, 1.0809, 1.0423]$ vs. Fig. 7 $[0.9512, 0.9943, 1.0518, 1.0704, 1.0347]$ at $\tau = [0.04, 0.06, 0.10, 0.15, 0.19]$ (max diff $1.49\%$, capturing the exact turn-over at $\tau=0.19$);
- $\text{N}^3\text{LL}_\tau+\mathcal{O}(\alpha_s^2)$: ours $[0.9964, 1.0233, 1.0489, 1.0626, 1.0545]$ vs. Fig. 7 $[0.9803, 1.0082, 1.0403, 1.0523, 1.0474]$ (max diff $1.61\%$);
- $\text{N}^4\text{LL}_\tau+\mathcal{O}(\alpha_s^3)$: ours $[1.0034, 1.0231, 1.0392, 1.0453, 1.0434]$ vs. Fig. 7 $[1.0017, 1.0210, 1.0357, 1.0403, 1.0377]$ (**max diff $0.57\%$**). Evaluating the $\text{N}^4\text{LL}_N$ denominator instead with $N_0 = -1.0$ (matching `2603.06091` Sec. 5's statement *"with this choice, we find $N_0 \sim -1$"*, vs. our solved $N_0 = -1.4482$) lowers the $\text{N}^4\text{LL}$ max diff to **$0.28\%$** ($1.0383$ vs. $1.0403$ at $\tau=0.15$) and reduces the $\text{NNLL}$ and $\text{N}^3\text{LL}$ discrepancies on $\tau \in [0.10, 0.19]$ to **$0.39\%$** and **$0.38\%$**, leaving only $\sim 1.3\%\text{--}1.5\%$ at $\tau = 0.04\text{--}0.06$ from fixed-order (`EERAD3` vs. Weinzierl 0.01-bin) and normalization details.

### 4.2 Complete Ingredient-by-Ingredient Matched Attribution Table ($\text{N}^3\text{LL}+\text{NNLO}$)

Toggling **one ingredient at a time** at $\text{N}^3\text{LL}+\text{NNLO}$ ($\alpha_s = 0.118$, $\mu_R = \mu_L = Q$) isolates the exact percentage contribution of every theoretical and matching choice ([fig3_ingredient_ablation_and_bands.png](file://figures/fig3_ingredient_ablation_and_bands.png), left panel):

| Configuration (Single Ingredient Toggled from Baseline) | $\tau = 0.06$ | $\tau = 0.10$ | $\tau = 0.15$ | $\tau = 0.25$ | Attribution Verdict |
| :--- | :---: | :---: | :---: | :---: | :--- |
| **Weinzierl NNLO MC $1\sigma$ error** (on dist. / on ratio) | $\pm 0.20\% / 0.002\%$ | $\pm 0.25\% / 0.010\%$ | $\pm 0.35\% / 0.020\%$ | $\pm 0.55\% / 0.035\%$ | Negligible on ratios |
| **Baseline:** Consistent Direct D ($p=1, \tau_{\max}=0.4539$) / Laplace $N_0$ ($-2.2665$) | $+1.02\%$ | $+3.88\%$ | $\mathbf{+5.61\%}$ | $+6.42\%$ | **True residual ($p=1$)** |
| Unmodified $\ell$ / Unshifted $N$ ($N_c = 0$, consistent) | $-1.14\%$ | $+0.74\%$ | $+2.22\%$ | $+5.79\%$ | Pure log-space shift |
| Modified logs $p=2$ in both spaces ($N_0^{(p=2)} = -20.855$) | $-1.26\%$ | $+0.96\%$ | $+3.52\%$ | $+12.68\%$ | Power-corr. variant |
| Dynamical $\mu_M = 0.4Q$ Direct ($p=1$ / $p=2$) vs. Laplace $N_0$ | $+0.48\% / +0.37\%$ | $+3.02\% / +3.69\%$ | $+3.23\% / +6.67\%$ | $-1.93\% / +4.89\%$ | Matching scheme spread |
| Fixed $\tau_{\max} = 1/3$ (vs. $0.4539$) in Direct $p=1$ | $+1.85\%$ | $+4.56\%$ | $+5.43\%$ | $+1.37\%$ | $<0.8\%$ in fit window |
| $\sigma_0$ (Born) normalization instead of $\sigma_{\mathrm{tot}}$ | $+1.12\%$ | $+4.04\%$ | $+5.82\%$ | $+6.62\%$ | $+0.21\%$ effect |
| `2603.06091` Table 1 $C(a_s/\pi)$ scaling (once matched) | $+1.06\%$ | $+3.97\%$ | $+5.74\%$ | $+6.55\%$ | $+0.13\%$ effect |
| Multiplicative / $\log$-$R$ matching (consistent) | $+0.78\%$ | $+3.04\%$ | $+4.40\%$ | $+5.12\%$ | $-1.21\%$ vs. additive |
| Direct Variant C (expanded cumulant) vs. Laplace $N_0$ | $+0.55\%$ | $+3.95\%$ | $+6.28\%$ | $+8.71\%$ | $+0.67\%$ at $\tau=0.15$ |
| Consistent Aglietti Eq. (17) root $N_c(\Sigma=1) = -1.6762$ | $+0.78\%$ | $+3.38\%$ | $+4.90\%$ | $+5.53\%$ | **Converges when subtracted!** |
| **INCONSISTENT:** Unmodified $D_0$ subtracted from Direct $p=1$ | $+5.96\%$ | $+9.48\%$ | $+8.33\%$ | $-30.85\%$ | Crashes at large $\tau$ |
| **INCONSISTENT:** Unsubtracted $N_c = -1.00$ in $D$ ($C e^{N_c\tau}\Sigma_0' + D_0'$) | $\mathbf{+6.64\%}$ | $\mathbf{+13.66\%}$ | $\mathbf{+22.21\%}$ | $\mathbf{+46.98\%}$ | **Matches `2502.01570`!** |
| **INCONSISTENT:** Unsubtracted $N_c(\Sigma=1) = -1.6762$ in $D$ | $+11.37\%$ | $+22.53\%$ | $+37.95\%$ | $+93.17\%$ | Severe overshooting |

Decomposing the baseline $+5.61\%$ at $\tau = 0.15$ ($\text{N}^3\text{LL}+\text{NNLO}$) into additive pieces:
- **Pure unshifted resummation-space difference** (Direct D unmodified vs. Laplace unshifted): **$+2.22\%$**;
- **Consistent $N$-space endpoint shift** ($N_0 = -2.2665$ vs. $N_c=0$): pulls Laplace **down** by **$-2.87\%$** (contributing $+2.95\%$ to the $D/N$ ratio);
- **Consistent $\tau$-space endpoint modification** ($p=1, \tau_{\max}=0.4539$ vs. unmodified): shifts Direct D by **$+0.35\%$**.
Thus, **every consistent matching prescription** leaves a modest, order-by-order converging residual of $+2.2\%\text{ to }+5.8\%$ at $\tau = 0.15$ ($+2.1\%\text{ to }+4.5\%$ at $\text{N}^4\text{LL}+\text{NNLO}$).

### 4.3 Forensic Audit of `2502.01570` Fig. 1 (Vector PDF Comparison Across $\tau \in [0.04, 0.295]$)

Extracting all 8 curves from the vector graphics of `2502.01570` Fig. 1 (Page 8, calibrated to tick precision `dx = 2306.0000 pt`, `dy = 7.917796 pt/unit`, `y_top = 27.0000`; saved in [published_benchmarks.json](file://data/published_benchmarks.json)) provides a decisive diagnostic extending all the way to $\tau = 0.295$ (the unclipped PDF vector paths extend beyond the displayed axis limit $\tau = 0.15$):

| $\tau$ | FO NNLO (`0904.1077`) | `2502.01570` $\text{N}^4\text{LL}_\tau$ | Consistent Direct $p=1$ ($\Delta\%$) | `2502.01570` $\text{N}^4\text{LL}_N$ ($\text{ratio to FO}$) | Consistent Laplace $N_0$ ($\text{ratio to FO}$) | Unsubtracted $N_c=-1.00$ Model ($\Delta\%$ vs. Fig. 1) | Implied $N_c^{\mathrm{eff}}$ |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $0.040$ | $8.9980$ | $9.5127$ | $9.4881$ ($+0.26\%$) | $9.2105$ ($1.024\times\text{FO}$) | $9.4561$ ($1.051\times\text{FO}$) | $9.0933$ ($-1.27\%$) | $-0.695$ |
| $0.060$ | $5.2850$ | $5.8880$ | $5.9095$ ($-0.36\%$) | $5.5203$ ($1.045\times\text{FO}$) | $5.7761$ ($1.093\times\text{FO}$) | $5.4605$ ($-1.08\%$) | $-0.830$ |
| $0.100$ | $2.4481$ | $2.8026$ | $2.8275$ ($-0.88\%$) | $2.4906$ ($1.017\times\text{FO}$) | $2.7209$ ($1.111\times\text{FO}$) | $2.4758$ ($-0.60\%$) | $-0.946$ |
| $0.145$ | $1.2598$ | $1.4820$ | $1.4598$ ($+1.52\%$) | $\mathbf{1.2151}$ ($\mathbf{0.965\times\text{FO}}$) | $1.3968$ ($1.109\times\text{FO}$) | $\mathbf{1.2081}$ ($\mathbf{-0.57\%}$) | $-0.966$ |
| $0.200$ | $0.6341$ | — | $0.7264$ | $\mathbf{0.5589}$ ($\mathbf{0.881\times\text{FO}}$) | $0.6971$ ($1.099\times\text{FO}$) | $\mathbf{0.5590}$ ($\mathbf{+0.01\%}$) | $-1.000$ |
| $0.250$ | $0.3434$ | — | $0.3869$ | $\mathbf{0.2708}$ ($\mathbf{0.789\times\text{FO}}$) | $0.3757$ ($1.094\times\text{FO}$) | $\mathbf{0.2724}$ ($\mathbf{+0.62\%}$) | $-1.016$ |
| $0.295$ | $0.1744$ | — | $0.1934$ | $\mathbf{0.1135}$ ($\mathbf{0.651\times\text{FO}}$) | $0.1923$ ($1.102\times\text{FO}$) | $\mathbf{0.1142}$ ($\mathbf{+0.59\%}$) | $-1.009$ |

Three conclusions follow directly from Table 4.3 and [fig2_matched_forensic_reproduction.png](file://figures/fig2_matched_forensic_reproduction.png):
1. **Aglietti et al.'s $\tau$-space calculation is completely standard**, matching our consistent Direct D ($p=1$, `tot_p1` $C$-counting matching `2502.01570`'s description of $\text{N}^3\text{LO}$ hard virtual corrections) to $-0.88\%\text{ to }+1.52\%$ across $[0.04, 0.145]$ (and at $\text{N}^3\text{LL}+\text{NNLO}$ to $-0.26\%\text{ to }+1.94\%$).
2. **By Corollary 1, Aglietti et al.'s $N$-space curve cannot arise from any consistent $R$-matching or multiplicative matching with $N_c \le 0$**, because it falls below fixed-order NNLO by $-3.5\%$ at $\tau = 0.145$, $-11.9\%$ at $0.20$, $-21.1\%$ at $0.25$, and $-34.9\%$ at $0.295$, violating the exact strict lower bound $R_{\mathrm{cons}}'(\tau; N_c) > \text{FO}_3'(\tau)$.
3. **An unsubtracted (or incompletely subtracted) $N$-space unitarity shift with $N_c^{\mathrm{eff}} \approx -0.95 \text{ to } -1.02$ reproduces every quantitative signature of `2502.01570` Fig. 1** — matching `N4LL_N` to $0.01\%\text{--}1.08\%$ across $[0.06, 0.295]$ (and matching the `N3LL_N` $\mu_R$-band midpoint with $N_c^{\mathrm{eff}} \approx -0.78 \text{ to } -0.86$ and the `NNLL_N` band midpoint with $N_c^{\mathrm{eff}} \approx -0.73 \text{ to } -0.81$). Note that in `2502.01570` Fig. 1, `N3LL_N` is plotted as a $\mu_R \in [Q/2, 2Q]$ scale band rather than a separate central $\mu_R = Q$ curve (whereas `N4LL_tau / N3LL_tau` rises by $+1.14\%$ at $\tau = 0.145$ to $+2.61\%$ at $\tau = 0.04$), and the difference in fitted $N_c^{\mathrm{eff}}$ between our comparison against the `N3LL_N` band midpoint and central `N4LL_N` does not arise from the $\Sigma(\tau_{\max}) = 1$ root itself (which moves slightly less negative from $-1.6762$ to $-1.6513$).

![Forensic Audit and Buonocore Fig 7 Reproduction](file://figures/fig2_matched_forensic_reproduction.png)

---

## 5. Scale-Variation Coverage, Theta-Function Approximation, & $\Delta\alpha_s(m_Z)$ Sensitivity

### 5.1 3-Point, 7-Point, and 21-Point Scale-Variation Bands at $\text{N}^4\text{LL}+\text{NNLO}$

Using exact RG-invariant scale transformations in $(\mu_R, \mu_L)$ (verified via the self-test in [thrust_resummation.py](file://thrust_resummation.py) to yield monotonic scale-dependence reduction at $\tau=0.10$ from $-5.12\%/+10.53\%$ at NLL to $-0.90\%/+0.42\%$ at $\text{N}^4\text{LL}$ for $\mu_R = 2Q$ / $\mu_L = 2Q$) and dynamical matching-scale modified logs $\mu_M/Q \in \{0.3, 0.4, 0.5\}$ (`2511.16723` App. B Eqs. 127–130, $p=1, n=2, s=1, q=2$), Table 5.1 compares band coverage relative to central $\text{N}^4\text{LL}_N(N_0)+\text{NNLO}$ ([fig3_ingredient_ablation_and_bands.png](file://figures/fig3_ingredient_ablation_and_bands.png), right panel):

| $\tau$ | Central $D_{p=1}/N$ | $N$ 3-pt ($\mu_R$) | $D_{p=1}$ 3-pt ($\mu_R$) | 3-pt Overlap? | $N$ 7-pt ($\mu_R,\mu_L$) | $D_{p=1}$ 7-pt ($\mu_R,\mu_L$) | 7-pt Overlap? | $D_{\mu_M}$ 21-pt ($\mu_R,\mu_L,\mu_M$) | 21-pt Overlap? |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $0.06$ | $1.0231$ | $[0.9929, 1.0018]$ | $[1.0040, 1.0370]$ | **No** | $[0.9888, 1.0066]$ | $[1.0040, 1.0434]$ | Yes | $[0.9826, 1.0323]$ | **Yes** |
| $0.10$ | $1.0392$ | $[0.9913, 1.0043]$ | $[1.0287, 1.0425]$ | **No** | $[0.9855, 1.0081]$ | $[1.0232, 1.0507]$ | **No** | $[0.9889, 1.0468]$ | **Yes** |
| $0.15$ | $1.0453$ | $[0.9901, 1.0056]$ | $[1.0418, 1.0453]$ | **No** | $[0.9819, 1.0101]$ | $[1.0151, 1.0609]$ | **No** | $[0.9785, 1.0569]$ | **Yes** |
| $0.25$ | $1.0297$ | $[0.9836, 1.0134]$ | $[1.0264, 1.0315]$ | **No** | $[0.9756, 1.0146]$ | $[0.9138, 1.0786]$ | Yes | $[0.9772, 1.0753]$ | **Yes** |

Compare our 7-point bands at $\tau = 0.10, 0.15$ directly against vector-extracted `2603.06091` Fig. 7: at $\tau = 0.10$, ours $[0.9855, 1.0081]$ vs. $[1.0232, 1.0507]$ reproduces Fig. 7's $[0.9832, 1.0059]$ vs. $[1.0201, 1.0472]$; at $\tau = 0.15$, ours $[0.9819, 1.0101]$ vs. $[1.0151, 1.0609]$ reproduces Fig. 7's $[0.9785, 1.0094]$ vs. $[1.0107, 1.0543]$. Both 3-point ($\mu_R$ only, as used in `2502.01570` Fig. 1) and 7-point $(\mu_R, \mu_L)$ bands fail to cover the true $3.9\%\text{--}4.5\%$ resummation-space shift in the core fit region $\tau \in [0.10, 0.15]$, whereas 21-point $(\mu_R, \mu_L, \mu_M)$ bands cleanly bridge both spaces everywhere on $[0.06, 0.25]$.

![Ingredient-by-Ingredient Matched Ablation and Scale-Variation Bands](file://figures/fig3_ingredient_ablation_and_bands.png)

### 5.2 Theta-Function Approximation Impact (`2603.06091` Sec. 6)

Evaluating `2603.06091` Eq. (52) (full LL exponential $\widetilde{R}_{\mathrm{LL}}(N; \tau_L)$ with $\tau_L = e^{-1/(2 a_s \beta_0)}$) against Eq. (54) (theta-function truncated $\Theta(\bar\tau - 1/\bar N)$) via exact saddle-line deformation $\operatorname{Re} N = \widetilde{N}_\tau$ with Euler-accelerated half-period quadrature (converged to $3.06 \times 10^{-6}$ relative error; [fig4_theta_and_alphas_sensitivity.png](file://figures/fig4_theta_and_alphas_sensitivity.png), left panel):

| $\tau$ | $0.02$ | $0.04$ | $0.06$ | $0.08$ | $0.10$ | $0.12$ | $0.15$ | $0.20$ | $0.25$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $\text{LL,full}(\tau_L) / \text{LL,trunc}$ | $0.6297$ | $0.8920$ | $1.0465$ | $1.1624$ | $1.2614$ | $1.3528$ | $1.4859$ | $1.7214$ | $2.0068$ |
| Cutoff stability $\text{full}(2\tau_L) / \text{full}(\tau_L)$ | $0.9514$ | $0.9413$ | $0.9494$ | $0.9565$ | $0.9618$ | $0.9659$ | $0.9705$ | $0.9755$ | $0.9787$ |

This confirms `2603.06091` Sec. 6 independently: the theta-function approximation induces a large LL-level shape change ($-37\%$ at the peak $\tau=0.02$, $+5\%\text{ to }+49\%$ across $[0.06, 0.15]$), and as `2603.06091` Fig. 10 demonstrates, its subleading logarithmic series converges slowly (with few-percent residual oscillations even at high orders). Crucially, however, this approximation enters **both** standard analytic CTTW $N$-space and standard analytic $\tau$-space identically, so it is **not** the source of the 15–20% disagreement between `2502.01570` and `2603.06091`, though it underscores why conservative subleading-log/matching uncertainties are necessary in thrust $\alpha_s$ fits.

### 5.3 Perturbative $\Delta\alpha_s(m_Z)$ Sensitivity & Recommended Uncertainty Prescription

Using central finite differences at $\alpha_s(m_Z) = 0.118 \pm 0.001$ (re-solving $N_0(\alpha_s)$ consistently at each coupling value), we compute $S(\tau) \equiv \partial\ln(d\sigma/d\tau)/\partial\alpha_s(m_Z)$ and the implied shift $\Delta\alpha_s(\tau) = \ln(R_{\tau}'/R_N')/S(\tau)$ across the standard fit window $0.06 \le \tau \le 0.15$ ([fig4_theta_and_alphas_sensitivity.png](file://figures/fig4_theta_and_alphas_sensitivity.png), right panel):

| $\tau$ | $S(\tau)$ ($\text{N}^3\text{LL}+\text{NNLO}$) | True Irred. Shift ($\Delta\alpha_s \times 10^3$) | Unsub. $N_c=-1$ Shift ($\Delta\alpha_s \times 10^3$) | $S(\tau)$ ($\text{N}^4\text{LL}+\text{NNLO}$) | True Irred. Shift ($\Delta\alpha_s \times 10^3$) | Unsub. $N_c=-1$ Shift ($\Delta\alpha_s \times 10^3$) |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $0.06$ | $14.54$ | $+1.02\%$ ($+0.70$) | $+6.64\%$ ($+4.42$) | $15.07$ | $+2.31\%$ ($+1.52$) | $+8.22\%$ ($+5.24$) |
| $0.08$ | $15.10$ | $+2.72\%$ ($+1.77$) | $+10.29\%$ ($+6.48$) | $15.65$ | $+3.31\%$ ($+2.08$) | $+11.31\%$ ($+6.85$) |
| $0.10$ | $15.28$ | $+3.88\%$ ($+2.49$) | $+13.66\%$ ($+8.38$) | $15.85$ | $+3.92\%$ ($+2.42$) | $+14.21\%$ ($+8.38$) |
| $0.12$ | $15.29$ | $+4.74\%$ ($+3.03$) | $+17.04\%$ ($+10.29$) | $15.88$ | $+4.29\%$ ($+2.65$) | $+17.12\%$ ($+9.95$) |
| $0.15$ | $15.22$ | $+5.61\%$ ($+3.59$) | $+22.21\%$ ($+13.18$) | $15.85$ | $+4.53\%$ ($+2.80$) | $+21.60\%$ ($+12.34$) |
| **Window LS fit** | — | **$\mathbf{+2.35 \times 10^{-3}}$** | **$\mathbf{+8.63 \times 10^{-3}}$** | — | **$\mathbf{+2.31 \times 10^{-3}}$** | **$\mathbf{+8.63 \times 10^{-3}}$** |

**Concrete Perturbative Uncertainty Prescription for Thrust $\alpha_s(m_Z)$ Fits in $0.06 \le \tau \le 0.15$:**
1. **Mandatory consistency check:** Any matched $N$-space calculation implementing $L \mapsto \ln(N - N_c)$ MUST verify fixed-order subtraction consistency in $D(\tau; N_c)$ (e.g., via Corollary 1: checking that the matched differential spectrum merges smoothly with fixed-order NNLO at $\tau \in [0.20, 0.30]$ and never drops tens of percent below NNLO).
2. **Minimum residual resummation-space envelope to cover:** At $\text{N}^3\text{LL}/\text{N}^4\text{LL}+\text{NNLO}$, a perturbative uncertainty band in $0.06 \le \tau \le 0.15$ must cover the **true irreducible direct-vs-Laplace shift of $+1.0\%\text{ to }+5.6\%$** (at $\text{N}^3\text{LL}+\text{NNLO}$) / **$+2.3\%\text{ to }+4.5\%$** (at $\text{N}^4\text{LL}+\text{NNLO}$), corresponding to an overall $\Delta\alpha_s(m_Z) \approx +0.0023$ full span ($\pm 0.0012$ half-width).
3. **Recommended scale-variation scheme:** Standard 3-point ($\mu_R$) and 7-point ($\mu_R, \mu_L$) variations with $p=1$ modified logs systematically **underestimate** this residual in $\tau \in [0.10, 0.15]$; adopting 21-point $(\mu_R, \mu_L, \mu_M)$ variations with dynamical modified logs (`2511.16723`, $\mu_M/Q \in [0.3, 0.5]$) — or explicitly including a resummation-space/matching nuisance parameter — provides conservative, non-degenerate coverage across the entire fit window.

![Theta-Function Approximation and Alpha_s Sensitivity](file://figures/fig4_theta_and_alphas_sensitivity.png)

---

## 6. Scope, Limitations, and Caveats

1. **Private code of `2502.01570` unavailable:** Because Aglietti et al.'s source code is not public, our forensic identification of the unsubtracted $N$-space shift mechanism relies on (a) an exact mathematical impossibility proof (Corollary 1) ruling out any consistent $R$-matching or multiplicative matching with $N_c \le 0$, and (b) quantitative agreement ($0.01\%\text{--}1.08\%$) between our unsubtracted $N_c = -1.00$ model and the exact vector-extracted curves of `2502.01570` Fig. 1 across $\tau \in [0.06, 0.295]$. Direct code-to-code inspection with the authors remains the only way to confirm the exact line of code responsible.
2. **Fixed-order NNLO inputs:** We use exact analytic LO and Weinzierl's published 45-bin ($\Delta\tau = 0.01$) NNLO Table 0 (`0904.1077`) rather than re-running `EERAD3`/`CoLoRFulNNLO` with finer bins. Weinzierl's MC errors on $B(\tau), C(\tau)$ are propagated explicitly throughout ($\le 0.35\%$ on distributions and $\le 0.02\%$ on Direct/Laplace ratios in $[0.06, 0.15]$); bin-averaging vs. point-value differences are $< 0.05\%$ for $\tau \ge 0.04$ (and negligible in our target window $0.06 \le \tau \le 0.295$).
3. **Purely perturbative benchmark:** Non-perturbative hadronization models (Gaussian shape function in `2502.01570`, renormalon-subtracted $R$-gap / $\Omega_1$ in `2412.15164`, or three-jet $c(\tau)\Omega_1$ power corrections discussed in `2609.03002`) are intentionally excluded here so that perturbative resummation-space differences are isolated cleanly. In full LEP/SLD fits, non-perturbative shape parameters correlate strongly with $\alpha_s(m_Z)$ and partially absorb slope differences across $[0.06, 0.15]$, which explains why the $+0.0086$ purely perturbative shift from an unsubtracted $N_c = -1.00$ shift maps to a $\sim +0.006$ fitted $\alpha_s(m_Z)$ shift once $(\delta_{\mathrm{NP}}, \sigma_{\mathrm{NP}})$ float.
4. **SCET and recent Dec 2026 literature context:** Our analysis works within the CTTW framework shared by `2502.01570` and `2603.06091` (noting that `2412.15164` SCET reports the same $\sim 4\text{--}5\%$ level of agreement). Parallel December 2026 studies on the $C$-parameter (`2612.11520` by Aglietti et al. and `2612.15376` by Abreu, Buonocore et al.) and Mateu's review (`2612.24985`) confirm that the thrust $N$-vs-$\tau$ discrepancy remained open as of December 2026 and extends to other event shapes where analogous unitarity shifts must be audited with the same consistency criterion.

---

## 7. Reproduction Instructions & Deliverables

All files under `submission/PC-011667/` are self-contained (zero external downloads or `.tmp/` dependencies):
- [thrust_resummation.py](file://thrust_resummation.py): Core CTTW resummation, scale-variation, Borel, saddle-point, theta-approximation, and 40-digit RGE library.
- [run_benchmark.py](file://run_benchmark.py): Single-command benchmark runner producing [benchmark_results.json](file://benchmark_results.json) and all 4 figures.
- [weinzierl_thrust.json](file://data/weinzierl_thrust.json): Parsed Table 0 from Weinzierl (`0904.1077`).
- [published_benchmarks.json](file://data/published_benchmarks.json): Exact PDF vector-extracted curves from `2502.01570` Fig. 1 and `2603.06091` Fig. 7 + Table 1.

**Single-command reproduction (~49s on 1 CPU core, exit code 0, zero warnings):**
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-011667/run_benchmark.py
```

---

## 8. Opened Primary References

1. U. G. Aglietti, G. Ferrera, W.-L. Ju, and J. Miao, *Thrust distribution in electron-positron annihilation at full $\text{N}^3\text{LL}+\text{NNLO}$ (and beyond) in QCD*, Phys. Rev. Lett. **134**, 251904 (2025) [`arXiv:2502.01570`].
2. U. G. Aglietti, G. Ferrera, and W.-L. Ju, *Saddle-point method for resummed form factors in QCD*, Eur. Phys. J. C **86**, 305 (2026) [`arXiv:2506.18707`].
3. L. Buonocore, P. Nason, L. Rottoli, and P. Torrielli, *On Thrust Resummation Ambiguities in $e^+e^-$ Annihilation into Hadrons*, JHEP **10** (2026) 178 [`arXiv:2603.06091`].
4. Event-Shape Task Force, *A Task Force on Strong Coupling Determinations from Event Shapes* [`arXiv:2609.03002`].
5. M. Benitez, A. H. Hoang, V. Mateu, I. W. Stewart, and G. Vita, *On Determining $\alpha_s(m_Z)$ from Dijets in $e^+e^-$ Thrust*, JHEP **07** (2025) 249 [`arXiv:2412.15164`].
6. M. van Beekveld, L. Buonocore et al., *A new suite of Lund-tree observables to resolve jets*, JHEP **06** (2026) 045 [`arXiv:2511.16723`, App. B].
7. S. Weinzierl, *Event shapes and jet rates in electron-positron annihilation at NNLO*, JHEP **06** (2009) 041 [`arXiv:0904.1077`, Table 0].
8. U. G. Aglietti, G. Ferrera, W.-L. Ju, and J. Miao, *The $C$-parameter at high precision in QCD: from the two-jet region to the Sudakov shoulder* [`arXiv:2612.11520`]; S. Abreu, L. Buonocore et al., *The C-parameter in $e^+e^-$ at $\text{N}^4\text{LL}+\mathcal{O}(\alpha_s^3)$* [`arXiv:2612.15376`]; V. Mateu, *Strong Coupling from Effective Field Theory and High-Energy Processes* [`arXiv:2612.24985`].
