# PC-002493: Nesting and Antinodal Van Hove Effects on the $U = 7t$ Hubbard Pseudogap

Asymptotically box-converged thermodynamic-limit (TDL) Moriyaesque ladder $\lambda$-D$\Gamma$A, TDL TPSC+ Classical, and matched small-cluster ($N_c = 1, 4, 8$ Betts 8A) CT-AUX DCA study of the 2D square-lattice repulsive Hubbard model at $U/t = 7$ (with $U/t = 4, 6, 7.5, 8$ benchmarks), across hole doping $p \in [0.04, 0.22]$, $t'/t \in [-0.30, +0.20]$, and controlled $t''/t \in [-0.20, +0.15]$, under a fixed antinodal spectral-minimum criterion $\mathcal{C}_1$ ($d_{\mathrm{AN}} \ge 0.02$ within $|\omega| \le 0.22t$ and nodal $d_{\mathrm{N}} < 0.02$).

See [`solution.md`](solution.md) for the full quantitative report, derivations, convergence tables, and literature audit, and [`result.json`](result.json) for the structured claim summary.

## Summary of Current (Converged) Results

All $\lambda$-D$\Gamma$A results use `src/ldga.cpp` with exact $K_0$ Schur-complement shell integration for $|\nu| \ge N_\nu$ and exact $\mathbf{q}=0, \omega_m \neq 0$ conservation (eliminating both $O(1/N_\nu)$ box-truncation drift and high-frequency charge-channel $\lambda_c$ breakdowns through $(80, 24)$; optional CLI flag `bare` reproduces bare-box tracks converging to the same $N_\nu \to \infty$ limit).

1. **Two-factor separation of $(\pi,\pi)$ nesting and antinodal VHS proximity (neither alone suffices):**
   - **Controlled $t''$ decoupling** ($U=7, p=0.08, T=0.10t$, constant $\varepsilon_{(\pi,0)} = 4(t'-t'') = -0.80t$): increasing VHS-free geometric nesting $N_{\mathrm{geom}}(\pi,\pi): 0.218 \to 0.379$ ($P_\parallel: 0.113 \to 0.337$) raises $\xi$ from $1.62 \to 5.79$ ($3.58\times$) and deepens $d_{\mathrm{AN}}$ from $0.183 \to 0.566$ ($d_{\mathrm{N}}=0$; $0.182 \to 0.563$ at $(40,24)$) even as $\varepsilon^*_{\mathrm{VHS}}$ moves farther from zero ($+0.181t \to +0.673t$). Weak nesting at $(-0.30, +0.10)$ ($\xi = 0.50$) suppresses the pseudogap ($d_{\mathrm{AN}}=0$) despite proximity to the Hartree/interacting VHS.
   - **Antinodal VHS as momentum-space selector** ($U=7, p=0.10, T=0.10t$): tuning $t'$ from $-0.15 \to +0.20$ increases $\xi$ from $2.34 \to 6.05$ ($2.59\times$), yet closes the antinodal pseudogap ($d_{\mathrm{AN}}: 0.253 \to 0.000$, $\Delta\mathrm{Im}\Sigma_X: -0.156 \to +0.338$) and opens a nodal hot-spot gap ($d_{\mathrm{N}}: 0.000 \to 0.057$; $0.051$ at $(48,24)$). Likewise $(t', t'') = (0.00, -0.20)$ gives $\xi = 3.61$ yet $d_{\mathrm{AN}} = 0$.
2. **Strong-coupling Mott/vertex enhancement:** At $t'=-0.30, p=0.05, T=0.10t$, TPSC+ gives `PG = 0` at $U=4$ ($\xi=0.41$) and $U=7$ ($\xi=1.01$), whereas converged $U=7$ $\lambda$-D$\Gamma$A sustains $\xi = 4.96$, $d_{\mathrm{AN}} = 0.357$ ($d_{\mathrm{AN}}^{\mathrm{alt}} = 0.179$, $d_{\mathrm{N}}=0$, invariant across $(24,16)$–$(40,24)$).
3. **Large-box-converged TDL crossover brackets ($p^* < p_{\mathrm{FS}}$ at $t' < 0$):**
   - At $t' = -0.15$: **$T^*_{\min}(p=0.10) \in (0.12, 0.13)t$** ($T=0.12t$: flat $d_{\mathrm{AN}} = 0.084 \to 0.080$ through $(64,24)$ across all $\eta \in \{0.05, 0.07, 0.10\}t$; $T=0.13t$: metallic $d_{\mathrm{AN}}=0.000$ across all $\eta$ with $\Delta\mathrm{Im}\Sigma_X = +0.010 > 0$). Doping endpoints lie in **$p^*(T=0.10t) \in (0.11, 0.13)$** ($p=0.11$: $d_{\mathrm{AN}}=0.139 \to 0.133$; $p=0.12$: borderline $0.029$ at $\eta=0.07t$, $0.000$ at $\eta=0.10t$ and $L=64$; $p=0.13$: $0.000$) and **$p^*(T=0.07t) \in (0.11, 0.13)$** ($(0.12, 0.13)$ at default $\eta=0.07t$: $p=0.12$ flat at $d_{\mathrm{AN}}=0.048, d_{\mathrm{AN}}^{\mathrm{alt}}=0.042$; $p=0.13$: $0.000$), strictly below the interacting Lifshitz transition $p_{\mathrm{FS}} \approx 0.185\text{--}0.19$ ($\tilde\varepsilon_{(\pi,0)}: -0.014t \to +0.103t$ from $p=0.18 \to 0.20$).
   - At $t' = -0.30$: **$p^*(T=0.07t) \in (0.10, 0.12)$** ($p=0.10$: flat $d_{\mathrm{AN}} = 0.090 \to 0.089$ through $(64,24)$, $d_{\mathrm{AN}}^{\mathrm{alt}}=0.035$; $p=0.11$: $0.038$ at $\eta=0.07t$, $0.009$ at $\eta=0.10t$; $p=0.12$: metallic $d_{\mathrm{AN}} = 0.011 < 0.02$), well below $p_{\mathrm{FS}} > 0.20$.
4. **Matched $N_c = 8$ CT-AUX DCA vs. TDL $\lambda$-D$\Gamma$A at $T = 0.15t$:** Both methods reproduce Gull et al. (`0909.1795`) and **agree on all four matched $T = 0.15t$ points**: metallic at $p=0.1731$, $p=0.1088$ (and $p=0.10$), and $(t'=+0.15, p=0.1243)$, and pure-antinodal `PG = 1` at $p=0.0614$ (TDL: $\xi=4.08$, $d_{\mathrm{AN}} = 0.088 \to 0.087$, $\Delta\mathrm{Im}\Sigma_X = -0.050$; $N_c=8$: $d_{\mathrm{AN}}=0.028$, $\Delta\mathrm{Im}\Sigma_C=-0.163$).

*Withdrawn earlier artifacts:* All earlier bare-box `(16,12)`/`(32,20)` boundary artifacts—the $p=0.10, T=0.15t$ ladder pseudogap and claim that 4- and 8-site clusters miss it, $T^*_{\min}(p=0.10) > 0.13t$, $p^*(T=0.10t) \approx 0.13\text{--}0.14$ and broadening-independent $p^* > 0.12$ bounds at $t'=-0.15$ ($T=0.10t$) and $t'=-0.30$ ($T=0.07t$), and the $t'=-0.30$ extension to $p=0.15, 0.20$—have been withdrawn.

## Repository Contents

- `solution.md` — Complete technical report and convergence tables (Tables 1–7).
- `result.json` — Machine-readable claim, verification, and limitation summary.
- `summary_results.json` — Complete 298-record numerical dataset (all zero $|\lambda_c| > 50$ anomalies).
- `reproduce_all.py` — Single-core end-to-end compilation and verification suite.
- `src/ldga.cpp` — TDL Moriyaesque ladder $\lambda$-D$\Gamma$A solver (ED-DMFT + BLAS `zgemm_` 4-point vertex + Schur-complement $K_0$ asymptotics + Ward-conserving $\lambda$-solver).
- `src/tpsc_plus.cpp` — TDL TPSC+ Classical solver (`2602.06298`, `2610.12339`).
- `src/dca_ctaux.cpp` — $N_c = 1, 4, 8$ (Betts 8A) CT-AUX DCA QMC solver (`0909.1795`).
- `src/analyze_spectra.py` — Causal Pole Expansion (CPE), 40-digit Thiele Padé, and criterion $\mathcal{C}_1$.
- `src/nesting_metrics.py` — Arc-length-weighted VHS-free nesting ($N_{\mathrm{geom}}, P_\parallel$) and VHS diagnostics.

## Reproducing All Results

Requires `g++` (C++17), BLAS/LAPACK, and Python 3 (`numpy`, `scipy`, `mpmath`). Run on 1 CPU core (`< 1 GB` RAM):

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
    python3 reproduce_all.py
```

Optional flags: `--with-nb5` (also re-verifies $N_b = 5$ bath convergence), `--skip-nc8` (skips the 8-site CT-AUX DCA run).
