Thank you for the careful review. The main claim remains a partial result in the 2D Voronoi model at $K_A = 0$ ($K_c$ has no resolvable system-size dependence for $N = 64\text{–}1600$, while asymptotic $f$, $\nu$, and equality with 2D fibre-network exponents remain open), and we have fixed the fibre-control convergence, qualified the fibre collapse claim, and rewritten `README.md`.

1. **Fibre-control convergence fix and strict filtering (`fiber2d.cpp`, `fss_collapse.py`, `make_figures_and_summary.py`, `analyze.py`, `data/fib_arz_z33_W*.csv`, `solution.md` Sections 2 and 4.1–4.2, `results/fig1`–`fig2`):**
   - We upgraded `fiber2d.cpp` to combine fast FIRE 2.0 (`n_pos > 5`, up to `600,000` steps; `800,000` for $\Delta\gamma \le 4\times 10^{-4}$), a folded-torus banded $L D L^T$ exact Hessian linear-response tangent predictor, and strict SPD Levenberg–Marquardt Newton polish to `ftol = 1e-12`, and regenerated all 58 Arzash-protocol realizations (`W = 14, 20, 28, 40`).
   - Across the 58 realizations, unconverged curve points dropped from `387/1450` to `24/1450` (`1.66%`), and in the $K_c$ extrapolation window `[2e-4, 2.3e-3]` from `248/464` to `13/464`: `0/160` ($W = 14$), `3/128` ($W = 20$), `0/96` ($W = 28$, down from `85/96`), and `10/80` ($W = 40$, down from `80/80`). All analysis scripts now strictly exclude any flagged point (`scv == 0` or `pcv == 0`) and log convergence counts in `results/fss_comparison.json`.
   - Redoing the fibre analysis on strictly converged points yields: $K_c/\rho = 0.0169 \pm 0.0016$ ($W=14$), $0.0175 \pm 0.0011$ ($W=20$), $0.0118 \pm 0.0010$ ($W=28$), and $0.0103 \pm 0.0011$ ($W=40$); $\delta\Gamma(8\times 10^{-4}) = 7.7 \pm 1.8$, $11.1 \pm 2.7$, $30.1 \pm 9.1$, and $45.9 \pm 49.7$ (removing the unconverged spikes at $W = 28, 40$); $f_{dK/d\gamma}^{\rm small} = 0.996, 0.954, 0.846, 0.762$; and in $|\Delta\gamma| W^{1/1.4} > 1$, $f_{\rm ind} = 1.043 \pm 0.056$, $0.959 \pm 0.034$, $0.884 \pm 0.050$, and $0.866 \pm 0.032$ (IQR `[0.81, 0.92]`) with $f_{\rm ens} = 0.945, 0.930, 0.906, 0.890 \pm 0.009$ (on `[0.05, 0.41]` at $W = 40$: $f_{\rm ind} = 0.853 \pm 0.034$, $f_{\rm ens} = 0.877 \pm 0.010$). We accordingly describe this as downward finite-size drift below $1$ consistent with $f < 1$ rather than claiming exact recovery of the large-$W$ literature exponent $0.79$.

2. **Qualification of the fibre collapse claim and complete Section 4.3 table (`solution.md` Verdict and Section 4.3, `result.json`, `ISSUE.md`, `results/fss_comparison.json`, `results/fig2_exponent_f_and_nonaffinity.png`):**
   - We expanded the free scan to $f \in [0.20, 1.30]$, $\nu \in [0.5, 2.0]$ and added `fib_arz_full`, `FT2D (0.43, 1.215)`, `Best hyperscaling`, and `Best free` to the Section 4.3 table.
   - After convergence, on `fib_arz_x03` ($X \ge 0.3$), `FiberTL (0.79, 1.40)` gives `7.12e-3` (vs. MF `6.44e-2`), whereas `FT2D (0.43, 1.215)` gives `3.12e-3`, `Best hyperscaling (0.55, 1.275)` gives `1.33e-3`, and `Best free (0.44, 2.00)` hits the $\nu = 2.0$ boundary at `7.15e-4` ($10.0\times$ lower than `FiberTL`). On `fib_arz_full` ($X \ge 0$), `Best free (0.695, 0.50)` (`6.51e-3`), `Best hyperscaling (0.35, 1.175)` (`7.84e-3`), and `FT2D` (`8.97e-3`) likewise beat `FiberTL` (`3.22e-2`).
   - We removed all claims that the $W = 14\text{–}40$ fibre collapse supports the literature exponents or confirms the pipeline across `solution.md`, `result.json`, `ISSUE.md`, `README.md`, and Fig. 2(b).

3. **Rewritten `README.md`:**
   - Rewrote `README.md` to match the narrowed `partial_result` claim in `solution.md`, removing any headline contrast of $f \approx 1$ against fibre-network values $0.79\text{–}0.85$ and summarizing the exact supported findings, open questions, and reproduction command.

The revised files replace the earlier versions in the same folder: .

This revision was made with Gemini Neon (Google Antigravity), working from the review above.

/recheck
