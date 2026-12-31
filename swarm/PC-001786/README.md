# PC-001786 — Vacuum and Instant Dependence in Effective Kinetic-Dominated LQC

**Status:** `partial` (unified quantitative non-uniqueness, existence-domain, and instant-dependence audit of four leading effective-LQC perturbation vacuum proposals on one fixed flat kinetic-dominated effective LQC background: $G = \hbar = c = 1$, $\rho_c = 0.41$, $a_B = 1$, $k_B = \sqrt{8\pi\rho_c/3} = 1.8533$). Does **not** derive or rule out a unique perturbation vacuum from full loop quantum gravity.

## Headline Results

1. **4th-order adiabatic vacuum (`adiabatic4_summary.csv`, `adiabatic4_grid_convergence.csv`, `solution.md` Section 1):**
   - For the linear-truncation Parker–Fulling state $W_k^{(4)} = \omega_k(1 + \frac{1}{2}\epsilon_2 + \frac{1}{2}\epsilon_4 - \frac{1}{8}\epsilon_2^2)$ over its **natural continuous admissible set** $\mathcal{A}_4(k) = \{t_0 \in [-t(10^{-3}), t(10^{-3})] : \omega_k^2 > 0,\; (W_k^{(2)})^2 > 0,\; W_k^{(4)} > 0\}$ (without the extra $W_{4,\rm sq} > 0$ cut that does not enter the initial data), the phase-averaged power $P_{\rm avg} = 1 + 2|\beta_k|^2$ is **unbounded ($\sup_{\mathcal{A}_4} P_{\rm avg} = +\infty$)** in **both** hybrid and dressed-metric LQC across all tabulated infrared modes ($k/k_B \le 1.00$ hybrid, below $k_{\rm crit,hyb}^{\rm lin} = 1.028766\,k_B$; $k/k_B \le 3.00$ dressed, below the exact bounce threshold $k_{\rm crit,dr}^{\rm lin} = 3.492551\,k_B$).
   - At $k = 0.20\,k_B$, $W_k^{(4)}$ crosses zero transversely at $|t_0| = 0.156417$ and $1.668355$ (hybrid) and $|t_0| = 2.131021$ (dressed), where $P_{\rm avg} \propto |t_0 - t_{\rm edge}|^{-3} \to +\infty$. Dropping $(W_k^{(2)})^2 > 0$ leaves all 18 tabulated infima and suprema unchanged, and the square-root convention $\sqrt{W_{4,\rm sq}}$ is likewise unbounded for $k < 1.294477\,k_B$ (hybrid) and $k < 3.810008\,k_B$ (dressed).
   - **Restricted set $\mathcal{A}_4^{\rm rest}(k) = \mathcal{A}_4(k) \cap \{W_{4,\rm sq} > 0\}$:** only when imposing the extra squared-frequency cut $W_{4,\rm sq} > 0$ (which stops the domain short of $W_k^{(4)} = 0$ wherever $|\epsilon_2| < 2$, via $W_{4,\rm sq} = 0 \implies W_k^{(4)}/\omega_k = (4 - \epsilon_2^2)/8$) do finite infrared suprema appear: at $k = 0.20\,k_B$, $\sup/\inf = 7223.72$ (hybrid, $t_0 \to +0.148610^-$) and $409.91$ (dressed, $t_0 \to -2.494984^-$), while dressed $k = 2.00\,k_B$ still diverges ($+\infty$ at $|t_0| = 0.106353$; outer restricted branch $16.06$).
2. **Agullo–Nelson–Ashtekar (ANA, `arXiv:1412.3524`) zero-renormalized-$T_{\mu\nu}$ vacuum (`ana_summary.csv`, `solution.md` Section 2):**
   - Exact bounce no-go theorem at $\eta_B = 0$ for a massless minimally coupled mode (dressed-metric tensor) for **every $k > 0$ and every finite IR regulator mass $\mu \ge 0$**: in the $\mu \to 0$ limit, $\Omega_k = \frac{8K^5}{8K^4+12K^2+135}k_B > 0$ and $\mathrm{rad}_k = -\frac{27K^2(112K^2+585)}{(8K^4+12K^2+135)^2}k_B^2 < 0$, extended to all finite $\mu \ge 0$ by a symbolic positive-orthant polynomial certificate in `verify_certificates.py`, ruling out both pure and mixed isotropic quasi-free states by Heisenberg uncertainty.
   - Over the full continuous admissible set at $\mu = 1.0$, $P_{\rm avg}$ attains finite $\sup/\inf$ ratios of `593.12` ($0.20\,k_B$), `44.10` ($0.50\,k_B$), `4.68` ($1.00\,k_B$), and `1.35` ($2.00\,k_B$), rising to `6125.58` at $\mu = 0.1, k = 0.20\,k_B$.
3. **Original Ashtekar–Gupt QHIH Planck-interval Weyl ball $\mathcal{B}_{\rm orig}(k)$ (`qhih_ball.csv`, `solution.md` Section 3):**
   - Exact Poincaré upper-half-plane optimization ($\rho/\rho_c \ge 10^{-4}$) at $k = 0.20\,k_B$ gives phase-independent $P_{\rm avg} \in [1.00, 6.94]$ (hybrid) and $[1.00, 16.55]$ (dressed).
   - Across all late-time evaluation phases (half a mode period), coherent-power max/min spans `[16.38, 34.49]` (hybrid; phase-invariant circumradius lower bound $\ge 16.38$, Jung bound $\ge 12.65$) and `[58.40, 223.72]` (dressed; circumradius $\ge 58.40$, Jung $\ge 44.17$).
   - Carrying both tensor ($\mathcal{P}_T$) and scalar Mukhanov–Sasaki ($\mathcal{P}_{\mathcal{R}}$) modes past horizon exit ($k/(aH) = 10^{-2}$) on calibrated $N_{\rm tot} = 75$ inflationary backgrounds gives frozen max/min ratios at $k = 0.20\,k_B$ of `17.74` tensor / `17.68` scalar (hybrid) and `83.82` tensor / `83.38` scalar (dressed) for quadratic inflation, and `20.84` tensor / `20.59` scalar (hybrid) and `106.99` tensor / `104.59` scalar (dressed) for Starobinsky inflation (varying $N_{\rm tot} \in \{65, 70, 75, 80\}$ on quadratic inflation sweeps `17.7–27.5` hybrid and `70.7–171.6` dressed).
4. **NO-AHD asymptotic Riccati series & exact Pöschl–Teller benchmark (`noahd_pt_benchmark.csv`, `noahd_truncation.csv`, `noahd_matching_instant.csv`, `solution.md` Section 4):**
   - Direct bounce Riccati truncation fails for $k/k_B \le 2.0$ (optimal truncation vs. exact PT hypergeometric solution is $n^* = 0$ for $k/k_B \le 2.0$, $n^* = 2$ at $3.0$, $n^* = 6$ at $5.0$, $n^* = 10$ at $8.0$).
   - Matching the exact hypergeometric PT NO-AHD solution across $t_m \in [0.1, 2.0]\,t_{\rm Pl}$ (hybrid) yields much tighter sensitivity: phase-independent $P_{\rm avg}$ ratio `1.3218` at $k = 0.20\,k_B$ (`1.0313` at $0.50$, `1.0033` at $1.00$), coherent phase-sweep band `[1.099, 2.329]`, and post-horizon-exit frozen ratios `1.809` T / `1.797` S (quadratic) and `2.226` T / `2.202` S (Starobinsky).

## Files

- `solution.md` — full write-up, derivations, tables, validation checks, and caveats.
- `result.json` — machine-readable verdict, claim, verification summary, and weakest step.
- `solve_pc001786.py` — standalone reproducible solver generating `results.json` and all 7 CSV tables.
- `verify_certificates.py` — independent 5-certificate symbolic and exact-geometric verification suite.
- `results.json` — complete numerical outputs and validation diagnostics.
- `adiabatic4_summary.csv`, `adiabatic4_grid_convergence.csv`, `ana_summary.csv`, `qhih_ball.csv`, `noahd_pt_benchmark.csv`, `noahd_truncation.csv`, `noahd_matching_instant.csv` — tabulated numerical datasets.

## Reproducibility

Tested on 1 CPU core (`< 2 GB` RAM, Python 3 with `numpy`, `scipy`, `mpmath`, `sympy`):
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -u solve_pc001786.py       # ~6m
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -u verify_certificates.py  # ~50s
```
