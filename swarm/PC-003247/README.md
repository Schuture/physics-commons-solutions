# PC-003247: Physical Origin of the Dimensional Dependence of Standard Mode-Coupling Theory Errors

This directory contains the complete analytical derivations, C++17/Python simulation and DMFT code, equilibrated data, and figures for **PC-003247**. See [`solution.md`](solution.md) for the full technical write-up.

## Main Result (Revised)

Under identical equilibrium overdamped Brownian (Smoluchowski) dynamics bridging $d = 3, 4, 5, 6$ hard spheres and steep WCA-$n$ spheres to the exact $d \to \infty$ dynamical mean-field theory (DMFT) limit:

1. **Exact $d \to \infty$ two-stage failure decomposition:** On the cage scale $k = \hat{k}\,d/\sigma$ ($\hat{\varphi} = 2^d \phi/d$, $\hat{t} = 2 d^2 D_0 t / \sigma^2$), the standard MCT memory kernel evaluated on the exact DMFT correlator has plateau ratio
   $$\frac{\widehat{K}_{\mathrm{mct}}(\hat{k}, \infty)[F_{\mathrm{exact}}]}{\widehat{K}_{\mathrm{exact}}(\hat{k}, \infty)} = \underbrace{\frac{\hat{\varphi}\sqrt{\Delta_\infty}}{4\sqrt{\pi}}\,e^{-\Delta_\infty/4}}_{\text{Mechanism I: }\mathcal{R}_1 = 0.5457\text{ at }\hat{\varphi}_d = 4.8068} \times \underbrace{\frac{1 - e^{-x}}{x}}_{\text{Mechanism II}}, \qquad x = \frac{1}{2}\hat{k}^2 \Delta_\infty.$$
   - **Mechanism I ($O(1)$ intra-pair reflecting-core loss):** Shifts Gaussian MCT from $\hat{\varphi}_d = 4.806779$ to $\sqrt{8\pi e} = 8.265463$ (ratio $1.7195$) and halves the short-time kernel ($\hat{t} \to 0^+$).
   - **Mechanism II ($O(d)$ wavevector-diagonalization no-arrest failure):** A No-Arrest Theorem proves that strict orthogonal ($|\mathbf{k}-\mathbf{q}| \to \sqrt{k^2+q^2}$) MCT on $k \sim d$ has no nontrivial localized arrested solution for any finite $\hat{\varphi}$. Arrest is rescued only by the finite-$d$ $O(d^{-1/2})$ backward-scattering cone at $k \sim 0.15\,d^{3/2}$, forcing $\phi_{\mathrm{mct}} \sim 0.22\,d^2 2^{-d}$ and negative Bessel real-space tails $G_{s,\infty}(r) < 0$.
   - **Heuristic contact-layer ratios:** Extending the smooth-core Parseval impulse ratio $g(\sigma^+)/2$ heuristically to $d \to \infty$ ($g(\sigma^+) \to 1$) gives $\widehat{K}_{\mathrm{offdiag}}/\widehat{K}_{\Omega^\dagger} \approx 1/4$ (heuristic) and $\widehat{K}_{\mathrm{mct}}/\widehat{K}_{\mathrm{offdiag}} \approx 2.0$ only as $\hat{t} \to 0^+$ ($1 \times 0.25 \times 2 = 0.5$), whereas over finite $\hat{t} \in [0.01, 5.0]$ ($\hat{\varphi} = 4.5, \hat{k} = 1$, exact DMFT $\int\widehat{K}_{\Omega^\dagger}/\int\widehat{K}_{\mathrm{ex}} = 0.270$, $\int\widehat{K}_{\mathrm{mct}}/\int\widehat{K}_{\mathrm{ex}} = 0.488$) the same $1/4$ heuristic gives $\int\widehat{K}_{\mathrm{mct}}/\int\widehat{K}_{\mathrm{offdiag}} \approx 7.24$ ($\approx 7.31$ over $[0.01, 1.44]$).

2. **Equilibrated finite-$d$ ($d = 3\text{--}6$) component evolution vs. $O(1)$ net compensation:** Across 57 equilibrated multi-origin independent-seed Brownian replicates ($N = 256, 512, 1024$ WCA-18 and exact HS; waiting-time stationarity verified across $d = 3\text{--}6$ in `code/check_equilibration.py`) compared over matched scaled-time windows $\hat{t} = 2 d^2 t \le 1.44$:
   - Equal-time static amplification $K_{\mathrm{orth}}(0)/K_{\Omega^\dagger}(0)$ falls monotonically from $2.34 \pm 0.03 \to 1.48 \pm 0.01$ at $N = 512$ ($2.42 \pm 0.04 \to 1.46 \pm 0.01$ at $N = 1024$), and matched $\hat{t} \le 1.44$ $\int K_{\mathrm{orth}}/\int K_{\Omega^\dagger}$ falls from $2.89 \pm 0.17 \to 2.00 \pm 0.11$ ($3.86 \to 2.06$ at $N = 1024$).
   - Projected-dynamics loss deepens monotonically from $\int K_{\Omega^\dagger}/\int K_{\mathrm{ex}} = 0.65 \pm 0.05 \to 0.30 \pm 0.03$ ($N = 512$; $0.60 \to 0.33$ at $N = 1024$), approaching exact $d \to \infty$ DMFT ($0.272$).
   - Dynamic ratio $\int K_{\mathrm{mct}}/\int K_{\mathrm{orth}}$ rises monotonically across unity from $0.79 \pm 0.09 \to 2.38 \pm 0.22$ (WCA-18 $N = 512$), $0.77 \pm 0.02 \to 2.15 \pm 0.12$ ($N = 1024$), and $0.82 \pm 0.07 \to 1.82 \pm 0.16$ (exact HS $N = 512$).
   - Contact-bond ratio $R_\parallel(\hat{t} = 1.44)$ decays from $3.27 \pm 0.04 \to 1.35 \pm 0.00$ ($N = 512$; $3.28 \to 1.35$ at $N = 1024$; exact HS $2.87 \to 1.22$) while $R_\perp \to 1.00$.
   - **Net MCT/exact ratio:** Because $g_{\max} \approx 3.2\text{--}5.2$ remains well above $1$ through $d = 6$, the net ratio $\int K_{\mathrm{mct}}/\int K_{\mathrm{ex}}$ stays $O(1)$ across $d = 3\text{--}6$ over $\hat{t} \le 1.44$ (WCA-18 $N = 512$: $1.47 \pm 0.16$ to $1.41 \pm 0.13$; $N = 1024$: $1.63 \pm 0.23$ to $1.45 \pm 0.15$; exact HS $N = 512$: $1.46 \pm 0.17$ to $1.20 \pm 0.12$) and fixed $t \le 0.02$ without a downward trend exceeding run-to-run and system-size scatter; the net deficit ($0.49$) develops at higher dimensions ($d \gtrsim 7\text{--}8$) as $g(\sigma^+) \to 1$.

## Structure & Reproduction

- `solution.md`: Complete derivation, tables (Tables 1–7), and discussion.
- `code/`: Self-contained C++17 solvers (`dmft_inf_d.cpp`, `mct_large_d_scaling.cpp`, `bd_anatomy_nd.cpp`), analysis and verification scripts (`analyze_nd_anatomy.py`, `check_equilibration.py`, `run_replicates.py`, `rerun_refs.py`, `check_contact_layer.py`, `make_figures.py`), and `reproduce.sh`.
- `data/`: DMFT, high-$d$ MCT, waiting-time equilibration checks (`equilibration_check.{csv,json}`), 57 equilibrated multi-origin replicates (`replicates/`, `replicates_summary.{csv,json}`), and reference datasets.
- `figures/`: `fig1_inf_d_anatomy.png`, `fig2_finite_d_anatomy.png`, `fig3_dimensional_crossover.png`, `fig4_equilibration_check.png`.

```bash
bash code/reproduce.sh quick   # ~1.5 min: compile C++, verify high-d MCT & Table 5 checks, re-analyze & regenerate figures
bash code/reproduce.sh full    # full regeneration from scratch (DMFT, high-d MCT, equilibration checks, all 57 replicates)
```
