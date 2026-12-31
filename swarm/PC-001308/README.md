# PC-001308: Coupling Local Collisionless Reconnection to Global Flux-Rope Coalescence

**Verdict / Claim:** `partial result` — 2D compressible extended-fluid (resistive MHD, Hall-MHD with electron inertia, and 10-moment ion pressure-tensor) study of the Ng et al. (2015) Fadeev island-coalescence benchmark ($\varepsilon=0.4$, $n_b=0.2$, $\beta_0=1$, $B_g=0$, $L_x \times L_z = 4\pi\lambda \times 2\pi\lambda$, $t_A = 4\pi\lambda/V_A$; **no full kinetic PIC simulations**).

See [solution.md](solution.md) for full equations, verification, tables, and analysis.

---

## Summary of Main Findings (Narrowed Claim)

1. **Exact algebraic local-to-global identity and pileup compensation:** Across all quarter-domain runs, $E_R(t) \equiv R_{\rm loc}(t)\,(B_{m,\rm up}(t)/B')^2/\sqrt{n_X(t)}$ holds to $\le 1.16\times 10^{-5}$ (6-digit CSV rounding). Lowering $R_{\rm loc}$ drives stronger magnetic flux pileup $B_{m,\max}$—from $0.521\,B_0$ (HMHD $\Lambda=2.5$) to $0.689\,B_0$ (`q512` $\Lambda=5$), $0.826\,B_0$ (`q512` $\Lambda=10$), $0.987\,B_0$ (`q256` $\Lambda=20$, grid-limited), $1.043\,B_0$ (`q1024` resistive $S_\lambda=10^3$), and $1.150\,B_0$ (`q512` $S_\lambda=5\times 10^3$, grid-limited)—partially buffering $E_R^{\rm pk}$.
2. **4-ODE closure modes (explicitly distinguished) and calibration:** Six scalars are calibrated on **3 runs** (`q256_hmhd_L2p5`, `q512_hmhd_L10`, `q512_res_S500`; flagging grid-broadened `q256_hmhd_L10` at $\delta/\Delta x=1.07$, noting `q512_hmhd_L10` retains $\delta/\Delta x=1.30 < 2$, and verifying `q512_res_S500` against `q768_res_S500` to $<1.5\%$). Three distinct local-rate input modes are evaluated in `code/coupled_ode.py` and `code/validate_ode.py`:
   - **Mode A:** measured active-window local rate $R_{\rm act}$ supplied uniformly to **all** runs, including resistive MHD (fixing an earlier Sweet–Parker override on resistive runs).
   - **Mode A-SP:** measured $R_{\rm act}$ for Hall/10-moment runs; analytic Sweet–Parker formula $R_{\rm loc}=1.25/\sqrt{\max(10, S_\lambda\max(v_{Am},0.25))}$ for resistive runs.
   - **Mode B (blind, zero HMHD test leakage):** training-only Hall constant $R_{\rm blind}^{\rm hmhd}=0.326$ (median of `q256_hmhd_L2p5` and `q512_hmhd_L10`); Sweet–Parker for resistive runs.
3. **Qualified out-of-sample comparison against simple and amplitude-aware references:**
   - **Fixed perturbation amplitude (`pert = 0.10`):** On the two fixed-amplitude held-out test runs **`pert010_2 = [q512_hmhd_L5, q1024_res_S1e3]`** (where `q1024_res_S1e3`, $\delta/\Delta x=2.18$, replaces marginal `q512_res_S1e3`, $\delta/\Delta x=1.26$), the simple `pert`-blind reference (`Ref-Base`: log-$\Lambda$ interpolation of Hall training runs; copy of `q512_res_S500` for resistive) has **lower RMSE** than Mode A in $t_{\rm pk}$ ($0.029$ vs $0.045\,t_A$; Mode A-SP $0.054$, Mode B $0.053$), $\langle E_R\rangle_{1.0 t_A}$ ($0.019$ vs $0.023$), $E_R^{\rm pk}$ ($0.054$ vs $0.106$), and $\langle E_R\rangle_{1.5 t_A}$ ($0.025$ vs Mode A $0.029$; Mode A-SP/B $0.018$). Mode A improves over `Ref-Base` on `pert010_2` **only** on resistive $S_\lambda$-dependent peak pileup $B_{m,\max}$ ($0.077$ vs $0.097\,B_0$) and pre-merger rebound $\Delta x_{\rm reb}$ ($0.062$ vs $0.259\,\lambda$; Mode A-SP/B $0.157$), both driven by `q1024_res_S1e3`. On `q512_hmhd_L5` alone, Mode A is closer in $t_{\rm pk}$ ($0.004$ vs $0.040\,t_A$) and $\langle E_R\rangle_{1.5 t_A}$ ($0.0003$ vs $0.0185$), while `Ref-Base` is closer in $\langle E_R\rangle_{1.0 t_A}$ ($0.001$ vs $0.021$), $B_{m,\max}$ ($0.016$ vs $0.030\,B_0$), and $E_R^{\rm pk}$ ($0.037$ vs $0.134$); rebound is untested on Hall runs because none rebounds.
   - **Why `clean3_best` and `hall_resolved_2` favored Mode A over `Ref-Base` in $t_{\rm pk}$ and $\langle E_R\rangle_{1.0 t_A}$:** On `clean3_best = [q512_hmhd_L5, q256_hmhd_L5_p005, q1024_res_S1e3]` ($t_{\rm pk}$ $0.037$ vs $0.144\,t_A$; $\langle E_R\rangle_{1.0}$ $0.020$ vs $0.068$) and `hall_resolved_2 = [q512_hmhd_L5, q256_hmhd_L5_p005]` ($t_{\rm pk}$ $0.003$ vs $0.176\,t_A$; $\langle E_R\rangle_{1.0}$ $0.018$ vs $0.081$), that gain comes from `q256_hmhd_L5_p005`, whose changed amplitude `Ref-Base` cannot take as input. On both subsets, `Ref-Base` already beats Mode A on $E_R^{\rm pk}$ ($0.057$ vs $0.200$; Hall-only $0.052$ vs $0.240$) and $\langle E_R\rangle_{1.5 t_A}$ ($0.022$ vs $0.036$; Hall-only $0.015$ vs $0.032$), and on Hall-only $B_{m,\max}$ ($0.021$ vs $0.028\,B_0$).
   - **Multi-run changed-amplitude test (`amp_all_7`) vs amplitude-aware reference (`Ref-LinShift`):** Across **7 changed-amplitude PDE runs** spanning `pert` $\in \{0.02, 0.05, 0.20\}$ at Hall $\Lambda=5$, Hall $\Lambda=2.5$, and resistive $S_\lambda=500$, the 4-ODE outperforms the `pert`-blind `Ref-Base` in timing and mean rates, **but does not robustly outperform a leakage-free amplitude-aware linear-shift reference (`Ref-LinShift`)** that shifts the interpolated/copied `pert=0.10` training trajectory by $\Delta t_{\rm lin}=-\ln(\mathrm{pert}/0.10)/(\gamma_{\rm tr}t_A)$ with exact geometric flux scaling $\phi_0(\mathrm{pert})/\phi_0(0.10)$. Using the full pre-collision training growth rate $\gamma_{\rm tr}[0.15\text{–}0.75\,t_A]=0.237$, `Ref-LinShift` already beats Mode A on `clean3_best` in $t_{\rm pk}$ ($0.025$ vs $0.037\,t_A$), $\langle E_R\rangle_{1.0}$ ($0.020$ vs $0.020$), $\langle E_R\rangle_{1.5}$ ($0.024$ vs $0.036$), and $E_R^{\rm pk}$ ($0.057$ vs $0.200$); using the late pre-collision rate $\gamma_{\rm tr}[0.45\text{–}0.75\,t_A]=0.186$, `Ref-LinShift` outperforms Mode A on **all six metrics** across `amp_all_7` ($t_{\rm pk}$ $0.056$ vs $0.085\,t_A$, $\langle E_R\rangle_{1.0}$ $0.010$ vs $0.016$, $\langle E_R\rangle_{1.5}$ $0.011$ vs $0.020$, $B_{m,\max}$ $0.093$ vs $0.119\,B_0$, $E_R^{\rm pk}$ $0.083$ vs $0.234$, $\Delta x_{\rm reb}$ $0.265$ vs $0.308\,\lambda$). Moreover, the 4-ODE predicts the **wrong sign** for the amplitude dependence of $B_{m,\max}$, $E_R^{\rm pk}$, and resistive rebound (in `q512_res_S500`, PDE rebound grows $0.000 \to 0.118 \to 0.809\,\lambda$ across `pert` $= 0.05, 0.10, 0.20$, while Mode A predicts $0.106 \to 0.107 \to 0.000\,\lambda$).
4. **10-moment heating mechanism and window-dependent apparent scaling:** Ion nongyrotropic pressure heating suppresses bulk $E_{\rm kin}$ by $2.1\text{–}5.6\times$ over $\Lambda=2.5\text{–}10$ ($1.65\times$ at $\Lambda=20$), causing the isotropic 4-ODE to over-predict 10-moment pileup (Mode A $B_{m,\max}$ RMSE $0.184\,B_0$). Window-averaged log-log slopes $\mathrm{d}\ln\langle E_R\rangle_{T_{\rm win}}/\mathrm{d}\ln\Lambda$ shift continuously from $-0.823$ ($0.8\,t_A$) to $-0.003$ ($2.5\,t_A$) on `q256` $\Lambda\in[2.5,20]$ (upper values grid-limited) and from $-0.846$ to $+0.003$ on best-resolved $\Lambda\in[2.5,10]$, governed by shifting onset competing against topological flux ceilings.

---

## Out-of-Sample RMSE Summary (All Primary Subsets)

Boldface marks the lowest RMSE per column within each subset.

| Test subset | Method | $t_{\rm pk}$ ($t_A$) | $\langle E_R\rangle_{1.0}$ | $B_{m,\max}$ ($B_0$) | $\Delta x_{\rm reb}$ ($\lambda$) | $\langle E_R\rangle_{1.5}$ | $E_R^{\rm pk}$ |
|---|---|---:|---:|---:|---:|---:|---:|
| **`pert010_2`** (`q512_hmhd_L5`, `q1024_res_S1e3`; fixed `pert=0.10`) | Mode A (meas. $R_{\rm act}$ all) | 0.045 | 0.023 | **0.077** | **0.062** | 0.029 | 0.106 |
| | Mode A-SP (SP for res) | 0.054 | 0.024 | 0.080 | 0.157 | **0.018** | 0.089 |
| | Mode B (blind, no leakage) | 0.053 | 0.022 | 0.078 | 0.157 | **0.018** | 0.086 |
| | `Ref-Base` (= `Ref-LinShift` at `pert=0.10`) | **0.029** | **0.019** | 0.097 | 0.259 | 0.025 | **0.054** |
| **`hall_pert010_1`** (`q512_hmhd_L5` alone; rebound untested) | Mode A | **0.004** | 0.021 | 0.030 | 0.000* | **0.0003** | 0.134 |
| | `Ref-Base` | 0.040 | **0.001** | **0.016** | 0.000* | 0.0185 | **0.037** |
| **`clean3_best`** (`q512_hmhd_L5`, `q256_hmhd_L5_p005`, `q1024_res_S1e3`) | Mode A | 0.037 | 0.020 | **0.065** | **0.051** | 0.036 | 0.200 |
| | Mode A-SP | 0.045 | 0.020 | 0.066 | 0.128 | 0.031 | 0.182 |
| | Mode B | 0.044 | 0.019 | 0.068 | 0.128 | 0.029 | 0.171 |
| | `Ref-Base` (`pert`-blind) | 0.144 | 0.068 | 0.081 | 0.211 | **0.022** | **0.057** |
| | `Ref-LinShift` ($\gamma_{\rm full}=0.237$) | **0.025** | 0.020 | 0.081 | 0.211 | 0.024 | **0.057** |
| | `Ref-LinShift` ($\gamma_{\rm late}=0.186$) | 0.038 | **0.016** | 0.081 | 0.211 | 0.023 | **0.057** |
| **`hall_resolved_2`** (`q512_hmhd_L5`, `q256_hmhd_L5_p005`; rebound untested) | Mode A | **0.003** | 0.018 | 0.028 | 0.000* | 0.032 | 0.240 |
| | `Ref-Base` (`pert`-blind) | 0.176 | 0.081 | **0.021** | 0.000* | **0.015** | **0.052** |
| | `Ref-LinShift` ($\gamma_{\rm full}=0.237$) | 0.030 | 0.015 | **0.021** | 0.000* | 0.020 | **0.052** |
| | `Ref-LinShift` ($\gamma_{\rm late}=0.186$) | 0.046 | **0.001** | **0.021** | 0.000* | 0.017 | **0.052** |
| **`amp_all_7`** (7 changed-amplitude runs: `pert` $\in\{0.02, 0.05, 0.20\}$) | Mode A | 0.085 | 0.016 | 0.119 | 0.308 | 0.020 | 0.234 |
| | Mode A-SP | 0.094 | 0.016 | 0.121 | 0.313 | 0.023 | 0.222 |
| | Mode B | 0.091 | 0.018 | 0.135 | 0.313 | 0.021 | 0.209 |
| | `Ref-Base` (`pert`-blind) | 0.415 | 0.090 | **0.093** | **0.265** | 0.054 | **0.083** |
| | `Ref-LinShift` ($\gamma_{\rm early}=0.287$) | 0.173 | 0.024 | **0.093** | **0.265** | 0.043 | **0.083** |
| | `Ref-LinShift` ($\gamma_{\rm full}=0.237$) | 0.124 | 0.015 | **0.093** | **0.265** | 0.031 | **0.083** |
| | `Ref-LinShift` ($\gamma_{\rm late}=0.186$) | **0.056** | **0.010** | **0.093** | **0.265** | **0.011** | **0.083** |
| **`tenm_6`** (all 6 unseen 10-moment runs) | Mode A | 0.073 | 0.027 | 0.184 | 0.063 | 0.035 | 0.194 |

*\*No Hall run exhibits pre-merger rebound ($\Delta x_{\rm reb}=0.00$), so rebound is untested on Hall-only subsets.*

---

## Resolution Status Audit

- **Converged / verified runs:** `q512_hmhd_L5` ($d_i/\Delta x=8.15$, $\delta/\Delta x=2.04$, agrees with `q256_hmhd_L5` within $\le 1\%$ in $E_R^{\rm pk}$ and $B_{m,\max}$); `q512_hmhd_L5_p005` ($d_i/\Delta x=8.15$, $\delta/\Delta x=2.12$, verifies `q256_hmhd_L5_p005` to $\le 1.0\%$ across $E_R^{\rm pk}$, $t_{\rm pk}$, $\langle E_R\rangle_{1.0}$, $\langle E_R\rangle_{1.5}$, and $B_{m,\max}$); `q512_res_S500` ($\delta/\Delta x=1.56$, verified against `q768_res_S500` at $\delta/\Delta x=2.25$ to $<1.5\%$ across global/rebound metrics); `q512_res_S500_p005` ($\delta/\Delta x=1.56$, verified against `q768_res_S500_p005` at $\delta/\Delta x=2.24$ to $\le 0.5\%$, rebound $0.000 \to 0.000\,\lambda$); `q512_res_S500_p020` ($\delta/\Delta x=1.58$, verified against `q768_res_S500_p020` at $\delta/\Delta x=2.27$ to $\le 0.6\%$, rebound $0.809 \to 0.813\,\lambda$); `q1024_res_S1e3` ($\delta/\Delta x=2.18$, 5–6.7$\times$ smaller grid increments from `q512`, residual $6\%$ $E_R^{\rm pk}$ / $15\%$ rebound drift).
- **Marginal / flagged runs:** `q512_res_S1e3` ($\delta/\Delta x=1.26$) is **marginal** (not called resolved) and replaced by `q1024_res_S1e3` in `clean3_best` and `pert010_2`. `q256_hmhd_L10` ($\delta/\Delta x=1.07$) is **grid-broadened** and replaced in the training set by `q512_hmhd_L10` ($d_i/\Delta x=4.07$, $\delta/\Delta x=1.30 < 2$ caveat noted). `q256_hmhd_L15/L20/L40`, `q256_tenm_L10/L20`, `q256_res_*`, and `q512_res_S5e3` ($\delta/\Delta x=1.09$) are grid-limited.

---

## Files and Reproduction

- `solution.md`: Complete analysis, equations, tables, and limitations.
- `result.json`, `results_summary.json`: Structured claim metadata and all computed metrics/RMSEs.
- `code/coal2d.cpp`: 2D compressible extended-fluid Fadeev coalescence solver.
- `code/coupled_ode.py`: Two-stage 4-ODE model supporting Mode A, Mode A-SP, and Mode B.
- `code/validate_ode.py`: Reproduces `data/master_table.csv`, `results_summary.json`, and all three figures (`coalescence_coupling.png`, `convergence_and_bounce.png`, `amplitude_scaling.png`).
- `data/master_table.csv`, `data/runs/*.csv`: Full simulation dataset.

```bash
# Compile 2D solver
g++ -O3 -march=native -fopenmp -std=c++17 code/coal2d.cpp -o coal2d

# Reproduce all ODE modes, baseline comparisons, tables, JSON summaries, and figures
OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  python3 code/validate_ode.py
```
