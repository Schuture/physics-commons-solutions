# PC-007010: Field-Level Fisher Information on Primordial Non-Gaussianity in Deeply Nonlinear Structure

**Claim status:** Partial result (restricted to a local quadratic bias forward model with constant-variance Gaussian white noise on small periodic grids, evaluated at $f_{\rm NL}^{\rm fid}=0$ with identical Fourier modes and identical marginalization over $(b_1, b_2, \sigma_\varepsilon)$). Full technical write-up: [solution.md](solution.md).

## Method & Error-Control Validation

In the deeply nonlinear regime $\eta = \sqrt{2}|b_2|\sigma_\delta/|b_1| \ge 1$, the local quadratic map $\delta_g(\mathbf{x}) = \mathrm{Proj}_{\mathbf{k}\neq 0}[b_1\delta(\mathbf{x}) + b_2(\delta^2(\mathbf{x})-\langle\delta^2\rangle)] + \varepsilon(\mathbf{x})$ is 2-to-1 per cell, creating up to $2^N$ posterior basins where single-mode Laplace/saddle-point expansions, naive prior IS, and unflipped HMC fail catastrophically.

We compute the marginalized field-level Fisher matrix $F_{\rm FL}$ via **Branch-Flip Adaptive Tempered SMC (`BF-SMC`)** combining:
- **Approximate-symmetry involution proposals $T_S$** ($|S|=1,2$): exact Jacobian-1, zero-mean-preserving affine involutions on $P_0$ that preserve $g(\delta_u)=b_1\delta_u+b_2\delta_u^2$ on flipped cells $u\in S$ while shifting every unflipped cell $j\notin S$ by $O(1/N)$. Because $T_S$ does **not** preserve the full-map likelihood (inducing nonzero $\Delta\ln\mathcal{L}=O(1/(N\sigma_\varepsilon^2))$, median noiseless $-4.34, -2.41, -1.29, -0.58$ at $N=8,16,32,64$ for $b_1=b_2=1, \mathrm{SNR}=5$), the Metropolis-Hastings step accounts for the exact full-map $\Delta\ln\mathcal{L}$ (verified to $\le 4.0\times 10^{-15}$).
- **Variance reduction & unbiased estimation:** exact $O(1)$ Edgeworth prior score for $f_{\rm NL}$ (local & equilateral), exact $P_0$-subspace damped Gauss-Newton Stein zero-variance control variate for $(b_1, b_2, \sigma_\varepsilon)$ (verified to $\le 9.6\times 10^{-11}$), and an unbiased two-cloud split U-statistic $\hat{F}=\frac{1}{R}\sum_r \frac{1}{2}(\hat{s}_A\hat{s}_B^T+\hat{s}_B\hat{s}_A^T)$.

**Independent coupled-field ground-truth validation (no reliance on SMC or $T_S$ flips):**
- **1D $N=8$** ($\eta=1.0,\mathrm{SNR}=5$ and $\eta=1.5,\mathrm{SNR}=15$): against exhaustive $2^8$-branch multi-mode Student-$t$ importance sampling (`MM-IS`, median $K=41\text{--}56$ modes, $\mathrm{ESS}=2505\text{--}2800/16384$, MC SE $0.5\text{--}1.4\%$), `BF-SMC` agrees to **1.7–4.0%** in $\sigma(f_{\rm NL})$ at $M=512$ ($\mathrm{Fro}=0.071\text{--}0.569$, $\Delta\ln Z=-0.008\text{ to }+0.011$ nats) and **0.1–2.0%** at $M=1536$ ($\mathrm{Fro}=0.064\text{--}0.299$), triangulated by flip-free `PT-HMC` ($1.5\text{--}3.1\%$).
- **1D $N=16$** ($\eta=1.0,\mathrm{SNR}=5$ and $\eta=1.5,\mathrm{SNR}=10$): against 4-chain flip-free Parallel Tempering HMC (`PT-HMC`, swap acc $0.72\text{--}0.75$, MC SE $2.3\text{--}3.0\%$), `BF-SMC` agrees to **2.2–5.1%** at $M=512$ ($\mathrm{Fro}=0.109\text{--}0.302$, $\Delta\ln Z=-0.067\text{ to }-0.003$ nats) and **4.8–5.5%** at $M=1536$ ($\mathrm{Fro}=0.071\text{--}0.193$).
- **3D $3^3=27$ and $4^3=64$** ($\eta=1.0,\mathrm{SNR}=5$): against 4-chain flip-free `PT-HMC`, `BF-SMC` yields $\mathrm{Fro}=0.094\text{--}0.297$, $\sigma/\sigma_{\rm ref}=0.90\text{--}1.11$, and $\Delta\ln Z=-0.13$ nats (vs `std_hmc` $\mathrm{Fro}=13.0\text{--}19.5$ and `laplace_is` $\mathrm{Fro}=87\text{--}115$, $\Delta\ln Z=-5.1\text{ to }-12.5$ nats).
- **Exact Model 0** (independent cells, $N=8, R=1000\text{--}2000, M=1024$): paired `BF-SMC` matches exact quadrature on identical skies to `paired_Fro=0.0024–0.0052` and $F_{ff}/F_{ff}^{\rm paired}=0.998\text{--}1.004$.
- On larger grids (1D $N=32,64$ and 3D $5^3=125$), error control rests on internal split-cloud diagnostics ($\ln Z$ RMSE $0.28\text{--}0.54$ nats) rather than an independent ground truth or proven general-$N$ bound.

## Main $R = \sigma_S(f_{\rm NL}) / \sigma_{\rm FL}(f_{\rm NL})$ Results (Exact $k$-Shells & Bin Convergence)

All correlator-side Fishers use $K=5$-block antithetic CRN pathwise derivatives with Hartlap-corrected U-statistic Fishers and leave-one-block-out jackknife MC SEs, quoted as $R \pm \mathrm{SE}_{\rm corr}\,(\mathrm{SE}_{\rm tot})$ (local / equilateral; `†` flags MC SE $>10\%$ or $\mathrm{cond}>10^6$).

- **1D $\Lambda$CDM ($N=64, k_{\max}=0.40\,h/\mathrm{Mpc}, \eta=1.0, \mathrm{SNR}=5$):**
  - Exact 32 $k$-shells: `P+B` ($D=373$) $= 3.82\pm 0.07\,(0.50)$ / $3.49\pm 0.04\,(0.40)$ (independent bin-scan seed: $3.72\pm 0.07$ / $3.41\pm 0.04$, down from 4-bin $5.39/4.41$ and already converged at $N_{\rm bin}=16$: $3.80/3.41$); `OC_3rd_full` ($D=192$) $= 1.56\pm 0.07\,(0.22)^\dagger$ / $1.49\pm 0.05\,(0.18)^\dagger$ (bin-scan seed $1.58\pm 0.07$ / $1.50\pm 0.05$).
  - Higher-order $N_{\rm bin}$ convergence: `P+B+T` $= 2.32\pm 0.05\,(0.30)$ / $2.23\pm 0.04\,(0.26)$ at $N_{\rm bin}=16$ ($D=2023$, down from 4-bin $2.62/2.52$); `5pt` $= 1.88\pm 0.07\,(0.25)$ / $1.87\pm 0.06\,(0.22)$ at $N_{\rm bin}=8$ ($D=1053$, down from 4-bin $2.06/2.00$).
- **1D $\Lambda$CDM ($N=32, k_{\max}=0.40, \eta=1.0, \mathrm{SNR}=5$, exact 16 $k$-shells):** `P+B` $= 4.83\pm 0.09\,(0.36)$ / $4.28\pm 0.05\,(0.31)$, `P+B+T` ($D=860$) $= 2.32\pm 0.10\,(0.20)$ / $2.28\pm 0.10\,(0.19)$, `OC_3rd_full` $= 1.53\pm 0.11\,(0.15)^\dagger$ / $1.47\pm 0.09\,(0.14)^\dagger$; `5pt` ($N_{\rm bin}=8$) $= 1.59\pm 0.03\,(0.12)$ / $1.59\pm 0.03\,(0.12)$.
- **3D $\Lambda$CDM $4^3$ ($k_{\max}=0.605\,h/\mathrm{Mpc}, \eta=0.99, \mathrm{SNR}\approx 5$, exact 9 spherical $k$-shells):** `P+B` ($D=52$) $= 2.76\pm 0.04\,(0.25)$ / $3.17\pm 0.02\,(0.27)$ (down from 4-bin $3.16/4.17$), `P+B+T` ($D=241$) $= 1.83\pm 0.03\,(0.17)$ / $1.82\pm 0.03\,(0.15)$ (adding exact-shell `P+B+T_exch` [$D=941, \mathrm{rank}=517$] gives $1.79\pm 0.03\,(0.16)$ / $1.76\pm 0.02\,(0.15)$), `OC_3rd_full` ($D=54$) $= 1.55\pm 0.03\,(0.14)^\dagger$ / $1.40\pm 0.02\,(0.12)^\dagger$, and ill-conditioned `OC_4th_full` $= 1.25\pm 0.04\,(0.12)^\dagger$ / $1.14\pm 0.03\,(0.10)^\dagger$.
- **3D $\Lambda$CDM $5^3$ ($k_{\max}=0.485\,h/\mathrm{Mpc}, \eta=0.99, \mathrm{SNR}\approx 5$, exact 9 spherical $k$-shells):** `P+B` ($D=95$) $= 2.42\pm 0.02\,(0.58)$ / $3.55\pm 0.05\,(0.70)$, `P+B+T` ($D=535$) $= 1.69\pm 0.03\,(0.41)$ / $1.83\pm 0.05\,(0.36)$.
- **Still open:** Proven general-$N$ error bounds and extension to non-local gravitational/N-body forward models (2LPT/`F_2`, PM, EFT with cubic/tidal bias and RSD), large survey volumes, and non-Gaussian/density-dependent noise, where local real-space parabola reflection $T_S$ no longer provides even an approximate symmetry of the likelihood.

## Repository Contents & Reproduction

- `solution.md`: full methodology, tables, binning convergence, literature comparison, and limitations.
- `result.json`: machine-readable claim, verification log, and weakest-step summary.
- `cosmology.py`, `solvers.py`, `summaries.py`: shared cosmology/PNG scores, field-level solvers (`BF-SMC`, `MM-IS`, `PT-HMC`, baselines), and 5-block antithetic CRN summary Fishers.
- `exp0_checks.py`: 11 standalone mathematical, gradient, BLAS-summary, and exact $\eta=0$ checks (~4 s).
- `exp1_exact_model0.py` → `data/exp1_exact_model0.json`: exact Model 0 quadrature & 60-digit moment Fishers.
- `exp2_method_benchmark.py` → `data/exp2_method_benchmark.json`: paired Model 0 & independent coupled-field (`MM-IS`, `PT-HMC`) benchmarks.
- `exp3_1d_colored_correlators.py` → `data/exp3_1d_colored.json`: 1D exact-$k$-shell scans & $N_{\rm bin}$-convergence scans (`--summaries-only` recomputes summaries against stored `BF-SMC` errors).
- `exp4_3d_colored_and_extensions.py` → `data/exp4_3d_colored.json`: 3D exact-$k$-shell scans, $4^3$/$5^3$ bin convergence, scale-dependent bias, and 3D `PT-HMC` cross-checks.
- `make_figures.py` → `figures/fig1..fig4.png`: regenerates all four summary figures.

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
python3 -u exp0_checks.py
python3 -u exp1_exact_model0.py
python3 -u exp2_method_benchmark.py
python3 -u exp3_1d_colored_correlators.py        # or --summaries-only
python3 -u exp4_3d_colored_and_extensions.py     # or --summaries-only / --with-f2
python3 -u make_figures.py
```
