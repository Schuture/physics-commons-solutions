# PC-002605: Origin of the Quantitative Link Between Structural Relaxation Time and Plateau Shear Modulus Within RFOT

This folder contains the revised solution, C++17 simulation engine, cleaned equilibrium and physical-aging datasets, deterministic analysis/figure script, and verification outputs for **PC-002605** in the 3D non-additive continuously polydisperse soft-sphere glass former ($n=12$, $\epsilon=0.2$, $r_c=1.25\sigma_{ij}$, $\delta\approx 23\%$, $\rho=1.0$, $N=1000$, $T_{\rm MCT}=0.104$; Ninarello, Berthier, & Coslovich, PRX 2017, `arXiv:1704.08864`).

Full derivations, tables, convergence audits, and discussion are in [`solution.md`](solution.md).

## Main Findings (Revised Scope: $T \in [0.200, 0.068]$ Equilibrated; $T = 0.062$ Withdrawn)

1. **Equilibration Audit & Scope ($T \in [0.200, 0.068]$):**
   - Low-temperature equilibrium states ($T = 0.104, 0.090, 0.075, 0.068$) were regenerated across 2–3 independent Swap MC chains with burn-in of $20\text{k}\text{–}250\text{k}$ sweeps ($7.2\text{–}17.1\,\tau_{F_s}^{\rm swap}$, total $35\text{k}\text{–}430\text{k}$ sweeps/chain), reaching stationary inherent-structure energy plateaus ($e_{\rm IS} = 0.2188, 0.2073, 0.1946, 0.1873$; verified two-sided via cold starts at $T=0.075$ and $0.090$; `data/equil_traces/`).
   - At $T = 0.062$, a 370k-sweep diagnostic trace (`data/equil_traces/trace_N1000_T0.062_diag.csv`) gave $\tau_{F_s}^{\rm swap} = 5.06\times 10^4$, $\tau_{Q_s}^{\rm swap} = 8.02\times 10^4$ sweeps with $e_{\rm IS}$ still drifting from $0.1864$ ($31.6\text{k}$) to $0.1800$ ($370\text{k}$). Accordingly, **$T = 0.062$ is withdrawn** from all equilibrium tables, fits, and datasets.

2. **4-Point 100%-Relaxed $T$-Jump Barriers & Direct MD Benchmark:**
   - Every retained low-$T$ state ($T = 0.104, 0.090, 0.075, 0.068$) uses 4 reheating temperatures $T_1$ with 100% relaxation (`12/12` at $0.104, 0.090, 0.075$; `8/8` at $0.068$; zero unrelaxed runs), passing Arrhenius linearity tests over the reheating window ($\chi^2_{\rm red} = 0.09\text{–}1.45$, $|c_{\rm quad}/\sigma_c| \le 0.67$).
   - At $T = T_{\rm MCT} = 0.104$, direct equilibrium MD yields $\tau_{Q05}^{\rm MD} = 974.2$ ($B_{\rm MD} = 0.757$), matching the pure 4-point free-$t_0$ $T$-jump linear extrapolation ($\tau_{Q05} = 994.0$, $B_{\rm free} = 0.759\pm 0.019$) within $2.0\%$, whereas global shared-$t_0$ ($t_0 = 0.366$) underpredicts $\tau_{Q05}^{\rm MD}$ by $35\%$ ($632.0$) and sub-$T_{\rm MCT}$ shared-$t_0$ ($t_0 = 0.117$) overpredicts it by $62\%$ ($1{,}577$).

3. **Equilibrium Barrier Split & Hybrid Exponent $\psi$ Are Analysis-Dependent:**
   - Across $T \in [0.200, 0.068]$, neither the below-$T_{\rm MCT}$ ($0.104 \to 0.068$) shear-modulus share $\Delta\ln G_p / \Delta\ln B$ nor the Hybrid Elastic-RFOT exponent $\psi$ ($B = c\,G_p\,\xi_{\rm PTS}^\psi$) is uniquely fixed across plateau-modulus estimators and fixed-vs-free attempt-time choices:
     - **Free-$t_0$ extrapolated $B_{\rm eff}$** (direct MD for $T \ge 0.104$): finite-$T$ $G_p$ carries **$24.0\text{–}48.5\%$** of below-$T_{\rm MCT}$ $\Delta\ln B_{\rm eff}$ across $G_{\rm step}(1,2,5)$ and $G_{\rm SF}(5,10)$ ($39.1\pm 8.6\%$ for $G_{\rm step}(2)$; **$36.4\text{–}68.5\%$** full range $[0.200, 0.068]$; athermal $G_{\rm IS}$: $14.3\%$ full, $28.2\pm 3.9\%$ below $T_{\rm MCT}$), and $\psi \in [0.72, 1.65]$ across modulus definitions and monotonic $[\xi_{\rm rand}, \xi_{\rm avg}, \xi_{\rm fwd}]$ brackets (for $G_{\rm step}(2)$: $\psi = 1.12\pm 0.09$ on $\xi_{\rm rand}$, $0.85\pm 0.07$ on $\xi_{\rm avg}$, $0.73\pm 0.07$ on $\xi_{\rm fwd}$; free elastic exponent $\gamma_G = 1.01\pm 0.08$).
     - **Shared attempt time ($E_a^{\rm glob}$ or sub-$T_{\rm MCT}$ $E_a^{\rm sc}$):** finite-$T$ $G_p$ carries **$44.6\text{–}99.6\%$** below $T_{\rm MCT}$ ($72.5\pm 23.1\%$ for $G_{\rm step}(2)$ on $E_a^{\rm glob}$; **$57.5\text{–}108.0\%$** full range), and $\psi$ collapses to **$0.05\text{–}0.52$** ($0.14\pm 0.16$ for $G_{\rm step}(2)$ on $\xi_{\rm rand}$, statistically indistinguishable from pure shoving).

4. **Model Ranking & Zero-Parameter Eq $\to$ Aging Transfer ($G_p = G_{\rm step}(2)$):**
   - On equilibrium $B_{\rm eff}$ ($\xi_{\rm rand}$), 2-parameter Hybrid Elastic-RFOT M6 ($R^2 = 0.959$, relRMSE $7.8\%$, $\mathrm{AIC} = 43.6$; joint Eq + Aging $\mathrm{AIC} = 94.4$) outperforms all 1- and 2-parameter competitors (Pure Shoving M2a: $R^2 = 0.705$, relRMSE $16.6\%$, $\mathrm{AIC} = 191.9$, joint $210.5$; Pure RFOT M5: $\mathrm{AIC} = 209.0$, joint $344.5$; Hybrid $G_{\rm IS}$-RFOT M6b: $\mathrm{AIC} = 154.7$, joint $206.7$), while 3-parameter Additive Elastic-RFOT M8 scores slightly lower $\mathrm{AIC} = 39.9$ (relRMSE $7.4\%$; joint $80.6$). On $\xi_{\rm avg}$, M6 gives $R^2 = 0.956$, $\mathrm{AIC} = 57.0$ (M8: $37.8$).
   - On shared-$t_0$ equilibrium $E_a^{\rm glob}$, the model ranking reverses: 1-parameter Pure Shoving M2a achieves the lowest $\mathrm{AIC} = 7.3$ ($R^2 = 0.969$, relRMSE $5.8\%$), ahead of M6 ($\mathrm{AIC} = 8.6$, $\psi = 0.14\pm 0.16$, $\Delta\mathrm{AIC} = +1.3$).
   - On zero-parameter equilibrium-to-aging transfer to $B_{\rm eff}(t_w)$, **Pure Shoving M2a has lower transfer relRMSE ($12.1\%$) than Hybrid Elastic-RFOT M6 ($21.4\%$ on $\xi_{\rm rand}$, $20.1\%$ on $\xi_{\rm avg}$)** (M6b: $18.9\%$, M8: $19.9\%$, M5: $31.8\%$), because rapid bath-$T_{\rm age}$ cavity pinning ($\xi_{\rm PTS}^{\rm rand}/\xi^{\rm eq} = 0.94\text{–}0.98$ at $t_w = 1000\text{–}5000$) causes M6 to overpredict late-aging $B_{\rm eff}$.

5. **Analysis-Robust Physical Aging Decoupling ($T_i = 0.25 \to T_{\rm age} = 0.075$, $t_w \in [1, 5000]$):**
   - Normalized against regenerated equilibrated $T = 0.075$ ($e_{\rm IS} = 0.1946$, $G_{\rm step}(2) = 3.62$, $G_{\rm IS} = 3.71$, $B_{\rm eff} = 1.168$, $E_a^{\rm glob} = 1.003$, $\xi_{\rm PTS}^{\rm rand} = 2.12$), late-aging ($t_w = 300\text{–}5000$) macroscopic moduli reach **$85\text{–}101\%$** of equilibrium for $G_{\rm step}(2)$ ($83\text{–}93\%$ for $G_{\rm step}(1)$, $89\text{–}95\%$ for $G_{\rm IS}$), while the activation barrier stays **$35\text{–}41\%$ below equilibrium** under free $t_0$ ($B_{\rm eff}/B_{\rm eff}^{\rm eq} = 0.59\text{–}0.65$) and **$25\text{–}28\%$ below equilibrium** even under shared $t_0$ ($E_a^{\rm glob}/E_a^{\rm glob,eq} = 0.72\text{–}0.75$), tracking elevated $e_{\rm IS}$ ($0.2315 \to 0.2252$) and depressed local dipolar stiffness $\kappa_{\rm geom}/\kappa^{\rm eq} = 0.53\text{–}0.81$.

## Explicit Limitations

1. **Equilibrium $T$-jump extrapolation gap & $t_0$ ambiguity:** Although all 16 sub-$T_{\rm MCT}$ reheating runs reach 100% relaxation and pass linearity checks within $T_1 \in [0.135, 0.260]$ ($\chi^2_{\rm red} = 0.09\text{–}1.45$, $|c_{\rm quad}/\sigma_c| \le 0.67$) and direct MD validates free-$t_0$ extrapolation across $\Delta(1/T) = 2.21$ at $T = 0.104$, the larger gaps at $T = 0.090$ ($\Delta(1/T) = 4.66$), $T = 0.075$ ($\Delta(1/T) = 7.45$), and $T = 0.068$ ($\Delta(1/T) = 9.15$) remain untested without direct deep-supercooled MD.
2. **Large-$R$ cavity PT bracket:** The smallest 1–3 cavity radii converge within $|q_{\rm fwd} - q_{\rm rand}| \in [0.005, 0.046]$ at every $T$, while large radii ($R \ge 2.1\text{–}2.65$, $N_{\rm mob} \approx 38\text{–}80$, $K \le 18$, $n_{\rm cav} = 5\text{–}6$ for regenerated low-$T$ states) leave $q_{\rm fwd} - q_{\rm rand} = 0.15\text{–}0.44$, handled via the full monotonic bracket $[\xi_{\rm rand}, \xi_{\rm avg}, \xi_{\rm fwd}]$.
3. **Aging trajectory count & bath-$T_{\rm age}$ pinning:** Late-aging $t_w = 3000, 5000$ relies on $M = 1$ extended trajectory ($M = 3$ for $t_w \le 1000$; $n_{\rm cav} = 4$ for aging PTS), and bath-$T_{\rm age}$ cavity thermalization couples bath temperature to boundary pinning, producing the $12.1\%$ (M2a) vs. $21.4\%$ (M6) zero-parameter Eq $\to$ Aging transfer errors.
4. **Finite-size check ($N = 500, 1000, 2000$):** All observables agree within $1\sigma$ at $T = 0.120$; at $T = 0.075$, production $N = 1000$ matches short-run $N = 2000$ within $1.1\sigma$ in $G_{\rm IS}$ and $G_{\rm step}(2)$, while $N = 500$ shows a $-15\%$ suppression in $G_{\rm step}(2)$.

## Exact Reproduction

1. **Reproduce all tables, equilibration convergence audit, 4-point $T$-jump linearity checks, 2D sensitivity matrix, `results_summary.json`, and Figures 1–3 (~6 s, 1 CPU core):**
   ```bash
   OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
       python3 -B reproduce_pc002605.py
   ```
   `reproduce_pc002605.py` enforces the exact 25-file Table 3 equilibrium $T$-jump manifest (`EQ_TJUMP_GRID`) and confirms that no leftover pre-equilibration or withdrawn $T = 0.062$ equilibrium/PTS files are present in `data/eq/` or `data/pts_eq/`.

2. **Compile the C++17 simulation engine and run all 8 analytical & physics self-checks (~25 s, 1 CPU core):**
   ```bash
   OMP_NUM_THREADS=1 g++ -O3 -march=native -fno-math-errno -Wall -Wextra -std=c++17 \
       glass_sim.cpp -o glass_sim && ./glass_sim test
   ```

## Files

- `solution.md` — Full analysis, Tables 1–6, convergence tables, and physical discussion.
- `README.md` — This overview and reproduction guide.
- `result.json` — Structured summary of the revised claim, verification, and limitations.
- `reproduce_pc002605.py` — Deterministic analysis and figure-generation script.
- `glass_sim.cpp` — Self-contained C++17 simulation engine (`Swap MC`, `Langevin MD`, `FIRE/Hessian`, `AQS`, `T-jump`, `PT cavity PTS`).
- `results_summary.json` — Machine-readable summary regenerated deterministically by `reproduce_pc002605.py`.
- `fig1_eq_decomposition.png`, `fig2_aging_disentanglement.png`, `fig3_pts_and_convergence.png` — Figures 1–3 regenerated by `reproduce_pc002605.py`.
- `data/eq/` — Cleaned equilibrium observables (`mod_*`, `md_*`, `md_*.Gt.csv`, and strictly the 25 Table 3 `tjump_*` CSVs for $T \in [0.200, 0.068]$).
- `data/pts_eq/` — Equilibrium cavity PTS profiles for $T \in [0.200, 0.068]$.
- `data/equil_traces/` — Multi-chain Swap MC equilibration convergence traces (including cold-start checks at $T = 0.090, 0.075$ and the 370k-sweep diagnostic trace `trace_N1000_T0.062_diag.csv` documenting the withdrawal of $T = 0.062$).
- `data/aging/` — Physical aging ($T_i = 0.25 \to T_{\rm age} = 0.075$) moduli, two-time dynamics, $T$-jump barriers, and cavity PTS data ($t_w = 1\text{–}5000$).
- `data/conv/` — Finite-size ($N = 500, 2000$), MD timestep ($\Delta t = 0.0025\text{–}0.0125$), and PT thermalization-sweep ($n_{\rm eq} = 500\text{–}6500$) convergence datasets.
