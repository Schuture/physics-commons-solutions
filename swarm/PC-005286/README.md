# PC-005286: Finite-Size Scaling of the Shear-Modulus Jump in the 2D Voronoi Model at Zero Area Stiffness ($N = 64$ to $1600$)

**Claim status:** `partial_result`

## Main Result

In athermal quasistatic simple-shear simulations of the periodic 2D Voronoi model at zero area stiffness ($K_A = 0$, $p_0 = 3.84$, Poisson initial points, Lees–Edwards periodic boundary conditions, $N = 64$ to $1600$, 111 clean floppy-to-rigid realizations across 121 seeds):

- **Size-independent modulus jump at onset:** The differential shear-modulus jump $K_c$ at $\gamma_c$ has no resolvable system-size dependence ($K_{c,\rm fit} \sim W^{-0.021 \pm 0.043}$, $W = \sqrt{N}$; linear-in-$1/W$ extrapolation $K_c^\infty = 0.1363 \pm 0.0061$).
- **Self-averaging and onset mechanics:** Relative variance decreases as $\mathrm{RV}(K_c) \sim W^{-1.34 \pm 0.39}$ ($0.162$ at $N = 64$ to $0.0176$ at $N = 1600$), perimeter tension is space-filling immediately above onset ($\psi(10^{-4}) = 0.972\text{–}0.980$), non-affinity stays small and flat ($\delta\Gamma(8\times 10^{-4}) = 0.233\text{–}0.408$), and the pre-flip initial stiffening slope is $W$-independent ($c_1 \sim W^{-0.012 \pm 0.034}$).

## Scope and Open Questions

- **Asymptotic exponent $f$ and correlation-length exponent $\nu$ remain open:** Near-onset pre-flip $f_{dK/d\gamma} = 1.010\text{–}1.014$ on $[2\times 10^{-4}, 1.5\times 10^{-2}]$ reflects single-branch finite-size analyticity (also seen at $W = 14, 20$ in 2D fibre networks) and does **not** establish the asymptotic critical exponent $f$. Entering $|\Delta\gamma| W^{1/1.4} > 1$ ($\Delta\gamma \le 0.41$) in 2D Voronoi is obstructed by Delaunay edge flips ($\Delta\gamma_{\rm 1st\,flip} \sim N^{-0.440 \pm 0.058}$, $0\%$ unflipped survival at $W \ge 25$) and plastic re-fluidization avalanches even under strict steps (`dgpost = 2e-3`). The Voronoi $(K - K_c) W^{f/\nu}$ collapse is flat across $\nu \in [0.5, 2.0]$, leaving $\nu$ undetermined.
- **2D fibre-network control ($z = 3.3$, $W = 14\text{–}40$, $n = 58$, strictly converged points only):** In $|\Delta\gamma| W^{1/1.4} > 1$, individual and ensemble slopes drift downward below $1$ ($f_{\rm ind} = 1.043 \to 0.866 \pm 0.032$, $f_{\rm ens} = 0.890 \pm 0.009$ at $W = 40$; $\delta\Gamma(8\times 10^{-4}) = 7.7\text{–}45.9$). However, over $W = 14\text{–}40$ the $(K - K_c) W^{f/\nu}$ collapse does not uniquely select the literature fibre exponents $(0.79, 1.40)$ (its unconstrained minimum hits the scan boundary at $(0.44, 2.00)$ and $(0.43, 1.215)$ also gives a lower residual).
- **Universality, two-step $\kappa_A \to 0^+$ scaling, and $S(k)$:** Whether asymptotic critical exponents of the 2D Voronoi model equal those of 2D fibre networks remains open. Two-step $\kappa_A \to 0^+$ exponents at $N = 144$ match mean-field scaling theory (`arXiv:2504.03200`) and do not separate tissue from fibre networks. Relaxed Voronoi states suppress low-$k$ $S(k_{\min}) = 0.0035\text{–}0.019$ below Poisson without power-law hyperuniform decay $S(k) \sim k^\alpha \to 0$. Fixed-topology vertex models, 3D models, and plastic strain before tearing also remain open.

See `solution.md` for full methods, tables, controls, and literature references.

## Files and Reproduction

- `solution.md`, `result.json`: full report and structured claim summary.
- `voronoi.cpp`, `voronoi_ext.cpp`, `fiber2d.cpp`: self-contained C++17 simulation codes.
- `fss_collapse.py`, `make_figures_and_summary.py`, `analyze.py`, `analyze_ext.py`: deterministic analysis and figure scripts (strictly excluding unconverged points).
- `data/`: 31 raw CSV datasets; `results/`: regenerated `summary.json`, `fss_comparison.json`, and `fig1`–`fig4`.

To compile, run the analytical/FD/Delaunay self-test, and regenerate all JSON summaries and figures from `data/`:

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 bash reproduce.sh
```

Pass `--all` to regenerate all raw CSV datasets from scratch.
