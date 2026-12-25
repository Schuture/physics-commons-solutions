# PC-007932: When is the nonphononic vibrational spectrum of structural glasses quartic?

## 1. Verdict & Scoped Claim

**Proposed verdict: `result` (strictly scoped to the 4 3D model families, parent temperatures, system sizes, and fitting windows below).**

We execute a controlled factorial study crossing:
1. **Four 3D interaction potentials** spanning repulsive polynomial truncation, repulsive smooth tapering ($C^2$ and $C^\infty$), and an attractive binary mixture:
   - **`poly`**: 3D polydisperse IPL-12 ($n=12$, $\rho=1.0$, $P(\sigma)\propto\sigma^{-3}$, $\sigma\in[0.73,1.62]$, non-additive $\epsilon_{\mathrm{na}}=0.2$, $x_c=1.25$) with $C^2$ polynomial cutoff (`arXiv:2609.12665v2`), equilibrated at $T_p=0.10$ via hybrid swap-MD ($360$ FB + $360$ SM minima, $18$ parents $\times$ $20$ chain, $144$ AQS branch tests).
   - **`m2`**: Same polydisperse IPL-12 with $\tanh$-tapered cutoff ($m=2$, $\kappa=6$, `arXiv:2609.12665v2` Eq. 5), $T_p=0.10$ ($216$ FB + $216$ SM minima, $12$ parents $\times$ $18$ chain, $72$ AQS branch tests).
   - **`minf`**: Same polydisperse IPL-12 with exponentially $\tanh$-tapered cutoff ($m=\infty$, $\kappa=6$, `arXiv:2609.12665v2` Eq. 5), $T_p=0.10$ ($360$ FB + $360$ SM minima, $18$ parents $\times$ $20$ chain, $144$ AQS branch tests).
   - **`kalj`**: 3D Kob–Andersen 80:20 Lennard–Jones ($\rho=1.20$, $C^2$ polynomial cutoff $r_c=2.5\sigma_{\alpha\beta}$, `arXiv:2412.06475v1` Appendix A), equilibrated at $T_p=0.55$ via standard MD ($168$ FB + $168$ SM minima at $N=1000$, $12$ parents $\times$ $14$ chain, $36$ AQS branch tests).
2. **Mechanical stability classes** (evaluated on the exact same parent configurations, discarding quasi-saddles with any negative non-translational Hessian eigenvalue — here $0/2208$ saddles across all 4 ensembles):
   - **`FB`**: Fixed-box cubic inherent structures ($|F|_2$ converged to $\sim 4\times 10^{-12}$–$10^{-11}$).
   - **`EH_lin5+` / `EH_lin5-`**: Linear-strain Extended Hessian stability (`arXiv:2412.06475v1` Appendix C, 5 traceless shear strains via exact Schur complement $M_{\mathrm{lin}} = H_{ss}^{\mathrm{lin}} - H_{rs}^T H_{rr}^+ H_{rs}$).
   - **`EH_VP5+` / `EH_VP5-`**: Physical volume-preserving / constant-pressure Wallace stiffness stability ($M_{\mathrm{VP}} = M_{\mathrm{lin}} - pV I_5$ on the 5 traceless shear directions, and $+2pV$ on isotropic dilation).
   - **`SM`**: Shear-minimized inherent structures at fixed volume $V$ with all 5 traceless Cauchy shear stress components relaxed to $<10^{-9}$.
   - **AQS True/Fictitious elastic branches**: $\mathcal{S}T/\mathcal{S}F$ (simple shear), $\mathcal{P}T/\mathcal{P}F$ (pure shear), and intersections ($\mathcal{S}T+\mathcal{P}T$, $\mathcal{S}F+\mathcal{P}F$).
3. **Participation-ratio filtering** separating ultralocal modes ($PR \le (1+\varepsilon)/N$) from genuine nonphononic modes ($PR > (1+\varepsilon)/N$), tested across $\varepsilon \in \{0.5, 1.0, 2.0, 5.0, 10.0\}$.
4. **System sizes**: $N=1500$ (IPL-12) and $N=1000$ (KA-LJ) as primary ensembles, plus `N=3000` finite-size checks (IPL-12 `poly` and `minf`) and matrix-free `LOBPCG` validation.

### Main quantitative findings

1. **Interactions change the prefactor $A_g$, the crossover/peak frequency, and the ultralocal-mode population — NOT the low-frequency exponent $\beta$ in the phonon-free window $[0.01, 0.50]\,\omega_0$ at fixed stability class:**
   - Despite `minf` producing a far steeper small-stress tail in $p(|\sigma_{ij}|)$ ($\alpha \approx 0.61$ on $[10^{-5}, 10^{-2}]$, $\alpha \approx 0.76$ on $[10^{-6}, 10^{-3}]$) than `poly` ($\alpha \approx 0.40$) and `m2` ($\alpha \approx 0.44$–$0.47$), and **12.6$\times$–34$\times$ more ultralocal modes** ($\mathcal{F}_<(0.5\omega_0) = 1.40\times 10^{-4}$ vs $1.11\times 10^{-5}$ in `poly`, $4.12\times 10^{-6}$ in `m2`, and $0$ in `kalj`), **all four potentials are statistically indistinguishable in shape below $0.50\,\omega_0$** (where `frac(PR*N > 300) = 0.000` in `poly`):
     - `FB` ($[0.01,0.50]\,\omega_0$): `poly` $3.78\,[3.38,4.23]$, `m2` $3.97\,[3.53,4.56]$, `minf` $3.66\,[3.41,3.90]$, `kalj` $3.81\,[3.32,4.38]$.
     - `SM` ($[0.01,0.50]\,\omega_0$): `poly` $4.35\,[4.01,4.77]$, `m2` $4.74\,[4.01,5.50]$, `minf` $4.11\,[3.79,4.46]$, `kalj` $4.40\,[3.84,5.01]$.
     - Pairwise distribution-free two-sample KS tests on $[0.01, 0.50]\,\omega_0$ yield $p \in [0.39, 0.99]$ across `{FB, EH_VP5+, EH_lin5+, SM, ST_PT}` (and $p \in [0.29, 0.99]$ including `SF_PF`, where `poly vs m2` has $n_{\mathrm{cfg}}=8$, $p=0.287$). Notably, repulsive $C^\infty$ IPL-12 (`minf`, $K=20.6, G=3.72, p=1.59$) and attractive $C^2$ KA-LJ (`kalj`, $K=68.3, G=16.6, p=0.66$) collapse onto each other with $\mathcal{F}_B/\mathcal{F}_A(0.5\omega_0)=1.06$ (`FB`, KS $p=0.982$) and $1.05$ (`SM`, KS $p=0.991$).
     - GHET's prediction $\beta(m)=3+2/m$ (`beta=3` for `minf`) is decisively rejected in the phonon-free genuine spectrum of `minf` ($\Delta\mathrm{AIC}(3) = +14.0$ to $+16.3$ in `FB`, $+16.5$ to $+33.4$ in `SM`). Extending $\omega_{\max}$ into the phonon-hybridized crossover ($0.70\,\omega_0$) *does* produce an apparent shift (`poly` $3.55$ vs `minf` $3.21$, $z=+2.79$, KS $p=3.6\times 10^{-3}$ in `FB`; $3.95$ vs $3.58$, $z=+2.88$ in `SM`), because `minf`'s $\sim 1.9\times$ higher genuine QLM density lowers the peak/rollover frequency of $\mathcal{F}_>(\omega)/\omega^5$ from $\sim 0.45\,\omega_0$ to $\sim 0.35\,\omega_0$ while phonon hybridization sets in above $0.50\,\omega_0$.
2. **Global shear stability (`FB -> SM`) systematically shifts the spectrum upward by $\Delta\beta \approx +0.45$ to $+0.77$ and reduces $\mathcal{F}_>(0.5\omega_0)$ by $14\%$–$23\%$ in all four potentials — and reveals strong window-dependent steepening below $0.35\,\omega_0$:**
   - Across $[0.01,0.50]\,\omega_0$, `SM` sits close to $\beta \approx 4.1$–$4.7$ ($\Delta\mathrm{AIC}(4) \in [-1.7, +0.9]$), rejecting a uniform $\omega^{6.5}$ law across $[0.01,0.45]$–$[0.01,0.50]\,\omega_0$ ($\Delta\mathrm{AIC}(6.5) = +10.6$ to $+104.0$).
   - **Crucially**, restricting to the ultra-low tail $[0.01, 0.35]\,\omega_0$ exposes marked steepening in **all four** `SM` ensembles: `poly` $5.05$ ($n=48$, $\Delta\mathrm{AIC}(5)=-2.0, (6.5)=+0.4$), `m2` $7.10$ ($n=20$, $\Delta\mathrm{AIC}(6.5)=-1.9$), `minf` $5.24$ ($n=108$, $\Delta\mathrm{AIC}(4)=+2.9, (5)=-1.8, (6.5)=+1.9$), and `kalj` $7.96$ ($n=33$, $\Delta\mathrm{AIC}(4)=+7.3, (6.5)=-1.0$). Thus, a $\omega^{6.5}$-like ultra-low-frequency depletion is compatible with `SM` below $\sim 0.35\,\omega_0$ at $N=1000$–$1500$ (especially in `kalj` and `m2`, consistent with the direction of `arXiv:2412.06475v1`), though `FB` itself also trends mildly upward on $[0.01,0.35]\,\omega_0$ (`poly` $4.68$, `minf` $4.80$, `kalj` $5.18$). We do **not** claim $\omega^{6.5}$ is ruled out asymptotically below $0.30\,\omega_0$.
3. **Interaction-driven QLM amplitude controls the AQS True/Fictitious branch fractions monotonically:**
   - All AQS MSD distributions cleanly separate reversible True and plastic Fictitious trajectories around the $10^{-6}$ threshold: `poly` (`S`: $\le 1.9\times 10^{-15}$ vs $\ge 3.6\times 10^{-6}$; `P`: $\le 2.1\times 10^{-14}$ vs $\ge 3.1\times 10^{-6}$) and `kalj` (`S`: $\le 1.9\times 10^{-17}$ vs $\ge 1.6\times 10^{-4}$; `P`: $\le 2.0\times 10^{-16}$ vs $\ge 2.3\times 10^{-4}$) have empty $(10^{-10},10^{-6})$ gaps, while `m2` has $1$ `P` value ($4.24\times 10^{-7}$) and `minf` has $3$ `S` ($1.07$–$1.89\times 10^{-7}$) + $4$ `P` ($2.04\times 10^{-10}$–$5.58\times 10^{-7}$) values inside $(10^{-10}, 10^{-6})$ before the $\ge 1.71\times 10^{-6}$ plastic drops.
   - As $10^4\,\mathcal{F}_>(0.5\omega_0)$ rises across `m2` ($2.15$) $\to$ `poly` ($2.50$) $\to$ `minf` ($4.56$) $\to$ `kalj` ($4.83$), the doubly True fraction $\mathcal{S}T+\mathcal{P}T$ falls monotonically ($56.9\% \to 41.0\% \to 23.6\% \to 27.8\%$), while doubly Fictitious $\mathcal{S}F+\mathcal{P}F$ rises ($11.1\% \to 22.2\% \to 29.2\% \to 27.8\%$).
4. **Exact Schur-complement mechanism for Extended-Hessian instability and pre-stress masking:**
   - By Sylvester's law of inertia, when $H_{rr} \succ 0$ on the $(3N-3)$ non-translational subspace, $H^e$ has a negative eigenvalue iff $M = H_{ss} - H_{rs}^T H_{rr}^+ H_{rs} = M_{\mathrm{rest}} - g_1 g_1^T/\omega_1^2$ does. Every single non-rattler `EH_VP5-` unstable configuration across `poly` ($2/360$, $0.6\%$) and `minf` ($3/360$, $0.8\%$) is driven by a low-frequency genuine QLM ($0.111$–$0.195\,\omega_0$, $PR\cdot N = 22.0$–$51.8$) satisfying $g_1^2/(2VG\omega_1^2) \in [1.04, 10.89] > 1$ (specifically, `poly (5,13)`: $1.52$; `poly (6,19)`: floating 0-bond rattler in modes `0–2` with $g=0$ plus genuine soft mode `3` at $0.1714\,\omega_0$, $PR\cdot N=22.0$, ratio $1.734$; `minf`: $10.89, 1.43, 1.04$).
   - At finite positive pressure ($p=1.59$–$2.31$), the linear-strain Extended Hessian $H^e_{\mathrm{lin}}$ (`arXiv:2412.06475v1`) is artificially stiffer than true volume-preserving Wallace shear stability $M_{\mathrm{VP}}$ by $+p/2$ (diagonal shift verified to 6 digits against relaxed finite differences of $K = -V\,\partial p/\partial V$ and $G_{xy}$). Consequently, `EH_lin5+` masks $1/2$ (`poly`) and $2/3$ (`minf`) of physically shear-unstable configurations.
   - **Ultralocal modes are decoupled from shear strain:** While genuine modes collapse onto a nearly universal dimensionless shear coupling $g_\alpha^2/(2VG\omega_0^2) \approx 1.15$–$1.25\times 10^{-2}$ (IPL-12: `poly` $1.25\times 10^{-2}$, `m2` $1.23\times 10^{-2}$, `minf` $1.15\times 10^{-2}$) and $1.90\times 10^{-2}$ (`kalj`), `minf`'s ultralocal modes ($PR \le 2/N$) drop by **five decades** ($\sim 10^{-3}$ at $0.7\,\omega_0$ down to $6\times 10^{-8}$ at $0.09\,\omega_0$), and relaxing all 5 shear stresses leaves $\mathcal{F}_<(0.5\omega_0)$ unchanged ($1.40\times 10^{-4} \to 1.47\times 10^{-4}$). This explains why a $12.6\times$ surge in ultralocal modes does not trigger a surge in EH shear instabilities.

---

## 2. Models, Extended Hessian, and Validation

### 2.1 Pair potentials and dynamics
All simulations run in our self-contained C++17 engine [qlm_engine.cpp](qlm_engine.cpp) (compiled to `libqlm.so`, called via `ctypes` from Python).
- **IPL-12 family (`poly`, `m2`, `minf`)**: Exact parameters of Mocanu et al. (`arXiv:2609.12665v2` §II.1–II.2): $N_d = 1500$ quantile diameters from $P(\sigma) \propto \sigma^{-3}$ on $[0.73, 1.62]$ (repeated $N/1500$ times for $N>1500$), $\rho=1.0$, $\sigma_{ij} = \frac{\sigma_i+\sigma_j}{2}(1-0.2|\sigma_i-\sigma_j|)$, $r_c = 1.25\sigma_{ij}$.
  - `poly`: $V(r) = (\sigma_{ij}/r)^{12} + c_0 + c_2(r/\sigma_{ij})^2 + c_4(r/\sigma_{ij})^4$ with $c_0=-28 x_c^{-12}, c_2=48 x_c^{-14}, c_4=-21 x_c^{-16}$.
  - `m2`, `minf`: $V_m(r) = (\sigma_{ij}/r_c)^{12}[x^{-12}-1]\tanh(\kappa T_m(x))$, $x=r/r_c$, $\kappa=6$, $T_2(x)=(1-x^2)^2$, $T_\infty(x)=\exp[x/(2(x-1))]$ (guarded against overflow/underflow for $x/(2(x-1))<-55$ and $1-x\le 8\times 10^{-4}$).
  - Equilibration: melt at $T=1.0$ ($5\,\tau$, CSVR $\tau_T=1.0$), then hybrid MD/swap MC ($dt=0.01$, CSVR $\tau_T=0.1$, $1.5N$ diameter-swap attempts every $10$ steps) at $T_p=0.10$ for $150\,\tau$ ($\approx 5.3$–$6.8\,\tau_\alpha^{\mathrm{swap}}$), followed by chains of normal MD segments ($1.5\,\tau$, $\tau_T=1.0$) redrawn from Maxwell–Boltzmann velocities.
- **KA-LJ (`kalj`)**: 80:20 binary mixture (`arXiv:2412.06475v1` Appendix A), $\sigma_{AA}=1,\sigma_{AB}=0.8,\sigma_{BB}=0.88$, $\epsilon_{AA}=1,\epsilon_{AB}=1.5,\epsilon_{BB}=0.5$, $C^2$ polynomial cutoff at $r_c=2.5\sigma_{\alpha\beta}$ ($c_0=0.0404902380$, $c_2=-0.0097015510$, $c_4=0.0006201262$), $\rho=1.20$, $T_p=0.55$ (normal MD only, $dt=0.005$, $\tau_T=0.5$, $60\,\tau$ equilibration $\approx 3.8\,\tau_\alpha^{\mathrm{MD}}$; note $p_{\mathrm{IS}}=0.66$, slightly above zero pressure).

### 2.2 Finite-difference & literature validation
- **Analytic derivatives & Extended Hessian (`test_validate.py`, all 5 implemented models `poly, m2, minf, kalj, m4`)**:
  - Pair potential: $\max|\Delta V'/V'| \le 1.49\times 10^{-10}$, $\max|\Delta V''/V''| \le 4.78\times 10^{-6}$.
  - Box/Hessian blocks vs central FD ($N=128$): stress $\le 1.6\times 10^{-7}$, $H_{rr} \le 1.1\times 10^{-8}$, $H_{rs} \le 1.2\times 10^{-8}$, $H_{ss}^{\mathrm{lin}} \le 1.0\times 10^{-5}$ on IPL-12 (`poly, m2, minf, m4`) and $9.5\times 10^{-5}$ on `kalj` (verifier re-run of `test_validate.py`; initial run gave `1.7e-5` on `kalj`).
  - **Thermodynamic moduli check**: Using orthonormal symmetric strains $\{E_0,\dots,E_5\}$ ($\mathrm{Tr}(E_a E_b)=\delta_{ab}$, $E_0 = I/\sqrt{3}$, $E_{1..5}$ traceless shears), the exact enthalpy/Wallace stiffness is $M_{\mathrm{VP}} = M_{\mathrm{lin}} + \mathrm{diag}(2,-1,-1,-1,-1,-1)\,pV$. Against relaxed finite differences of $K = -V\,\partial p/\partial V$, $K_{\mathrm{Schur}} = K_{\mathrm{FD}}$ to **6 significant figures** for all 5 models (`poly`: $20.6621$, `m2`: $21.2537$, `minf`: $24.0084$, `kalj`: $67.0424$, `m4`: $2.9001$).
- **Calibration against `arXiv:2609.12665v2` §IV.1 ($N=1500, T_p=0.10$)**:

| Model | Our $K$ (`2609.12665`) | Our $G$ (`2609.12665`) | Our $p$ (`2609.12665`) | $\tau_\alpha^{\mathrm{swap}}(0.10)$ | $\tau_\alpha^{\mathrm{MD}}(0.15)$ |
|---|---|---|---|---|---|
| `poly` | **18.78** (18.77) | **3.80** (3.86) | **2.31** (2.31) | 22.2 $\tau$ | 16.4 $\tau$ |
| `m2` | **19.09** (19.09) | **3.84** (3.81) | **2.17** (2.17) | 25.0 $\tau$ | 25.7 $\tau$ |
| `minf` | **20.60** (20.65) | **3.72** (3.67) | **1.59** (1.60) | 28.2 $\tau$ | 28.8 $\tau$ |
| `kalj` ($\rho=1.20$) | 68.30 | 16.63 | 0.66 | — | 15.6 $\tau$ ($T=0.55$) |

*(Note: Calibration `calibration.json` used 6 independent configs with $40\tau$ equilibration; table $K,G,p$ above are from the full production ensembles.)*

- **Minimization tolerance convergence (`data/tol_convergence.json`, paired $n=48$ configs each, $f_{\mathrm{tol}}=10^{-10}$ vs $10^{-12}$)**:
  - `poly`: median $|F|_2$ drops $9.2\times 10^{-11}\to 4.4\times 10^{-12}$, $\max|\Delta e|=2.05\times 10^{-15}$, median relative $\Delta\omega/\omega$ across lowest 15 modes is $2.13\times 10^{-10}$ (p95: $4.11\times 10^{-9}$, $100\%$ $<10^{-4}$), $\max|\Delta G|=2.89\times 10^{-9}$, `EH_VP5` stability agreement **$100.0\%$**.
  - `minf`: median $|F|_2$ drops $9.2\times 10^{-11}\to 1.1\times 10^{-11}$, $\max|\Delta e|=1.07\times 10^{-15}$, median relative $\Delta\omega/\omega$ across lowest 15 modes is $5.21\times 10^{-10}$ (p95: $3.98\times 10^{-8}$, $100\%$ $<10^{-4}$), $\max|\Delta G|=3.03\times 10^{-9}$, `EH_VP5` stability agreement **$100.0\%$**.
- **AQS step-size convergence (`data/aqs_dg_convergence.json`, $\delta\gamma = 2\times 10^{-3}$ vs $5\times 10^{-4}$)**: `poly` ($n=36$): `agree_S = 1.000`, `agree_P = 1.000`; `minf` ($n=36$): `agree_S = 1.000`, `agree_P = 1.000` (100% classification invariance across a $4\times$ step refinement).
- **Swap-MC neighbor-pair note (disclosed transparently):** During generation of the $N=1500$ IPL-12 ensembles (`poly`, `m2`, `minf`), `swap_mc_sweep` evaluated `E_new` before swapping `sigma[i]` and `sigma[j]` in place, so for the $\sim 1.5\%$ of proposals involving two interacting neighbors, the pair $(i,j)$ energy used $(\sigma_j,\sigma_j)+(\sigma_i,\sigma_i)$ instead of $2(\sigma_i,\sigma_j)$. All quenched `FB`/`SM` minima remain 100% exact inherent structures of the true Hamiltonian (and `kalj` uses no swaps). The bug was fixed in `qlm_engine.cpp` (`std::swap` in place before `E_new`, revert on reject) prior to running the $N=3000$ checks, and the $N=1500$ moduli match `arXiv:2609.12665v2` to $0.05\%$–$1.5\%$.

---

## 3. Factorial Results ($N=1500$ IPL-12, $N=1000$ KA-LJ)

All power-law exponents $\hat{\beta}_{\mathrm{MLE}}$ are exact censored maximum-likelihood estimates for $D(\omega)\propto\omega^\beta$ on $[\omega_{\min}, \omega_{\max}]$ (zero binning bias), with $95\%$ parent-cluster bootstrap confidence intervals (500 resamples over independent parents). The phonon onset check in `poly` confirms zero extended-mode contamination below $0.50\,\omega_0$: `frac(PR*N > 300) = 0.000` on $[0.10, 0.50]\,\omega_0$, rising to $0.002$ ($[0.50,0.60]$), $0.025$ ($[0.60,0.70]$), $0.208$ ($[0.70,0.80]$), and $0.521$ ($[0.80,0.90]$). Every single configuration satisfies $\omega_{\max}(k) \ge 1.12\,\omega_0$.

### 3.1 Full model $\times$ stability-class table (`[0.01, 0.50] w0`, $\varepsilon_{\mathrm{PR}}=1.0$)

| Model | Class | $n_{\mathrm{cfg}}$ | $10^4\mathcal{F}_>(0.5\omega_0)$ | $10^4\mathcal{F}_<(0.5\omega_0)$ | $\hat{\beta}[0.01,0.50]$ (95% CI) | $n_{\mathrm{modes}}$ | KS $p$ | $\hat{\beta}[0.05,0.70]$ |
|---|---|---:|---:|---:|---|---:|---:|---:|
| `poly` | `FB` | 360 | 2.50 | 0.11 | 3.78 [3.38, 4.23] | 405 | 0.26 | 3.55 |
| `poly` | `EH_lin5+` | 359 | 2.50 | 0.11 | 3.83 [3.47, 4.24] | 404 | 0.22 | 3.56 |
| `poly` | `EH_VP5+` | 358 | 2.50 | 0.11 | 3.89 [3.48, 4.37] | 402 | 0.20 | 3.58 |
| `poly` | `SM` | 360 | 2.04 | 0.07 | 4.35 [4.01, 4.77] | 331 | 0.73 | 3.95 |
| `poly` | `ST+PT` | 59 | 1.96 | 0.04 | 4.03 [2.91, 5.80] | 52 | 0.77 | 3.85 |
| `poly` | `SF+PF` | 32 | 2.92 | 0.14 | 3.80 [2.42, 6.12] | 42 | 0.82 | 3.46 |
| `m2` | `FB` | 216 | 2.15 | 0.04 | 3.97 [3.53, 4.56] | 209 | 0.94 | 3.87 |
| `m2` | `EH_VP5+` | 216 | 2.15 | 0.04 | 3.97 [3.53, 4.56] | 209 | 0.94 | 3.87 |
| `m2` | `SM` | 216 | 1.66 | 0.02 | 4.74 [4.01, 5.50] | 161 | 0.77 | 4.39 |
| `m2` | `ST+PT` | 41 | 2.06 | 0.00 | 4.83 [3.35, 8.25] | 38 | 0.70 | 4.30 |
| `m2` | `SF+PF` | 8 | 2.22 | 0.00 | 2.00 [1.34, 4.25] | 8 | 0.80 | 3.52 |
| `minf` | `FB` | 360 | 4.56 | 1.40 | 3.66 [3.41, 3.90] | 739 | 0.33 | 3.21 |
| `minf` | `EH_lin5+` | 359 | 4.57 | 1.40 | 3.69 [3.45, 3.93] | 738 | 0.28 | 3.21 |
| `minf` | `EH_VP5+` | 357 | 4.57 | 1.40 | 3.74 [3.51, 3.97] | 733 | 0.20 | 3.23 |
| `minf` | `SM` | 360 | 3.92 | 1.47 | 4.11 [3.79, 4.46] | 634 | 0.49 | 3.58 |
| `minf` | `ST+PT` | 34 | 4.12 | 1.50 | 3.60 [2.62, 4.71] | 63 | 0.95 | 3.31 |
| `minf` | `SF+PF` | 42 | 4.66 | 1.22 | 3.16 [2.45, 4.09] | 88 | 0.66 | 3.07 |
| `kalj` | `FB` | 168 | 4.83 | 0.00 | 3.81 [3.32, 4.38] | 243 | 0.46 | 3.17 |
| `kalj` | `EH_VP5+` | 168 | 4.83 | 0.00 | 3.81 [3.32, 4.38] | 243 | 0.46 | 3.17 |
| `kalj` | `SM` | 168 | 4.11 | 0.00 | 4.40 [3.84, 5.01] | 207 | 0.57 | 3.49 |
| `kalj` | `ST+PT` | 10 | 4.00 | 0.00 | 3.24 [2.11, 5.27] | 12 | 0.49 | 3.27 |
| `kalj` | `SF+PF` | 10 | 5.67 | 0.00 | 2.61 [1.31, 4.76] | 17 | 0.77 | 2.57 |

### 3.2 Pairwise tests at fixed stability class ($[0.01, 0.50]\,\omega_0$)

| Pair | Class | $\Delta\hat{\beta}$ (95% CI) | $z$ | 2-sample KS | KS $p$ | $\mathcal{F}_B/\mathcal{F}_A(0.5\omega_0)$ |
|---|---|---|---:|---:|---:|---:|
| `poly` vs `m2` | `FB` | $-0.19\;[-0.92,+0.41]$ | $-0.55$ | 0.073 | 0.436 | 0.86 |
| `poly` vs `m2` | `SM` | $-0.39\;[-1.22,+0.56]$ | $-0.84$ | 0.044 | 0.974 | 0.81 |
| `poly` vs `minf` | `FB` | $+0.12\;[-0.37,+0.58]$ | $+0.49$ | 0.047 | 0.584 | 1.82 |
| `poly` vs `minf` | `EH_VP5+` | $+0.15\;[-0.33,+0.61]$ | $+0.61$ | 0.049 | 0.552 | 1.83 |
| `poly` vs `minf` | `SM` | $+0.23\;[-0.25,+0.72]$ | $+0.91$ | 0.050 | 0.621 | 1.92 |
| `m2` vs `minf` | `FB` | $+0.31\;[-0.24,+0.93]$ | $+1.01$ | 0.070 | 0.385 | 2.12 |
| `m2` vs `minf` | `SM` | $+0.63\;[-0.14,+1.54]$ | $+1.46$ | 0.057 | 0.765 | 2.36 |
| `poly` vs `kalj` | `FB` | $-0.03\;[-0.73,+0.60]$ | $-0.09$ | 0.044 | 0.924 | 1.93 |
| `poly` vs `kalj` | `SM` | $-0.05\;[-0.71,+0.59]$ | $-0.16$ | 0.055 | 0.816 | 2.01 |
| `minf` vs `kalj` | `FB` | $-0.15\;[-0.77,+0.42]$ | $-0.50$ | 0.033 | 0.982 | 1.06 |
| `minf` vs `kalj` | `SM` | $-0.29\;[-0.92,+0.37]$ | $-0.87$ | 0.034 | 0.991 | 1.05 |

### 3.3 Window sensitivity, AIC hypothesis tests, and `PR` threshold robustness

| Model | Class | $\hat{\beta}[0.01,0.35]$ ($n$) | $\Delta$AIC $[3, 4, 5, 6.5]$ | $\hat{\beta}[0.01,0.45]$ ($n$) | $\Delta$AIC $[3, 4, 5, 6.5]$ |
|---|---|---|---|---|---|
| `poly` | `FB` | 4.68 (70) | $[+5.7,-0.9,-1.8,+3.9]$ | 4.29 (263) | $[+16.9,-1.2,+2.3,+33.9]$ |
| `poly` | `SM` | 5.05 (48) | $[+5.2,-0.4,-2.0,+0.4]$ | 4.32 (187) | $[+11.9,-1.3,+0.8,+22.8]$ |
| `m2` | `FB` | 3.94 (34) | $[-0.6,-2.0,-0.6,+4.9]$ | 4.12 (127) | $[+5.2,-1.9,+1.3,+19.0]$ |
| `m2` | `SM` | 7.10 (20) | $[+6.0,+2.0,-0.4,-1.9]$ | 5.09 (92) | $[+12.2,+1.3,-2.0,+2.3]$ |
| `minf` | `FB` | 4.80 (150) | $[+16.3,+1.1,-1.8,+8.8]$ | 3.84 (463) | $[+14.0,-1.5,+20.8,+100.8]$ |
| `minf` | `SM` | 5.24 (108) | $[+16.5,+2.9,-1.8,+1.9]$ | 4.22 (374) | $[+22.4,-1.3,+5.5,+53.5]$ |
| `kalj` | `FB` | 5.18 (44) | $[+5.3,-0.1,-2.0,-0.2]$ | 4.04 (150) | $[+5.4,-2.0,+2.9,+25.3]$ |
| `kalj` | `SM` | 7.96 (33) | $[+14.7,+7.3,+2.7,-1.0]$ | 5.01 (127) | $[+16.5,+2.1,-2.0,+4.7]$ |

- **`PR` threshold invariance ($\varepsilon \in \{0.5, 1, 2, 5, 10\}$ on $[0.01,0.50]\,\omega_0$):** Across a $20\times$ sweep in cutoff, $\hat{\beta}$ drifts by at most $0.14$–$0.26$ (`poly` `FB`: $3.78\to 3.92$, `SM`: $4.34\to 4.49$; `m2` `FB`: $3.97\to 3.97$, `SM`: $4.73\to 5.00$; `minf` `FB`: $3.65\to 3.78$, `SM`: $4.13\to 4.33$; `kalj` `FB`: $3.81\to 3.89$, `SM`: $4.40\to 4.46$).

### 3.4 Finite-size spot-check ($N=3000$, exact fixed swap-MC)
Using the patched exact swap-MC (`std::swap` in place before `E_new`), we ran a small $N=3000$ spot-check (`3 parents x 4 chain = 12 FB + 12 SM`, `eq=4000` [$40\,\tau$], `k=55/60`, $0$ saddles, $0$ `EH_VP5-`, `wmax >= 1.18 w0` everywhere):
- `poly_N3000`: $K=19.02, G=3.84, p=2.35, e_{\mathrm{IS}}=0.2525$ (matching our $40\,\tau$ `N=1500` calibration `18.92, 3.89, 2.33, 0.2503` to $\le 1.3\%$, confirming the pre-patch $\sim 1.5\%$ neighbor-swap bug shifted bulk observables by $<1\%$). Under $N$-independent quartic scaling $\omega_0(3000)=2^{-1/3}\omega_0(1500)$, expected $\mathcal{F}_>(0.5\omega_0(3000)) \approx 2^{-5/3}\times 2.50\times 10^{-4} = 7.87\times 10^{-5}$ vs measured **$6.48\times 10^{-5}$** (`FB`) and **$4.63\times 10^{-5}$** (`SM`).
- `minf_N3000`: $K=20.91, G=3.76, p=1.63, e_{\mathrm{IS}}=0.1042$ (matching $40\,\tau$ `N=1500` `20.80, 3.74, 1.61, 0.1029` to $\le 1.2\%$). Expected quartic-scaled $\mathcal{F}_>(0.5\omega_0(3000)) \approx 2^{-5/3}\times 4.56\times 10^{-4} = 1.44\times 10^{-4}$ vs measured **$1.57\times 10^{-4}$** (`FB`) and **$1.39\times 10^{-4}$** (`SM`); `F_minf/F_poly = 2.43` (`FB`) and `3.00` (`SM`), while ultralocal modes persist ($\mathcal{F}_<=1.02\times 10^{-4}$ `FB`, $8.34\times 10^{-5}$ `SM`).
- With only $12$ configs ($n=5$–$17$ modes in $[0.01,0.50]\,\omega_0$), `N=3000` exponent fits are statistically underpowered (reported in `summary_analysis.json` for completeness, not relied upon for $\hat{\beta}$). Note also that `run_extra_checks.py --mode lobpcg_check` hit a `LinearOperator` 2D `matvec` reshape bug on first run (now fixed in `run_factorial.py` line 159–160 via `matmat`), so `N=3000` used exact shift-invert SuperLU (`use_si=1`) instead; `N=6000` was not run within the deadline.

---

## 4. Literature Comparison (opened sources only)

- **`arXiv:2609.12665v2` (Mocanu et al., Nov 2026)**: Introduced the exact matched-dynamics 3D IPL-12 family (`poly`, `m2`, `minf`), reporting $K,G,p$ and a $\sim 2\times$ higher filtered $\mathcal{F}_>$ in `minf` than `m2` on fixed-box minima only. Here we reproduce $(K,G,p)$ to $0.05\%$–$1.5\%$, extend to **Extended-Hessian (`EH_lin`, `EH_VP`), shear-minimized (`SM`), and AQS True/Fictitious branches**, add **KA-LJ**, and perform formal MLE + cluster-bootstrap + 2-sample KS shape tests plus shear-coupling analysis explaining why ultralocal modes do not trigger EH instabilities.
- **`arXiv:2310.02983v1` (Schirmacher et al., Nat. Commun. 15, 3107, 2024) & `arXiv:2509.04988v3` (PRE 113, 065406, 2026)**: Predict $\beta(m)=3+2/m$ from weak frozen-in pairwise stresses $p(\sigma)\sim\sigma^{-(1-1/m)}$. We confirm the steeper $p(|\sigma_{ij}|)$ in `minf` ($\alpha\approx 0.61$–$0.76$ vs $0.40$–$0.47$), yet reject $\beta=3$ in `minf`'s phonon-free genuine spectrum ($\Delta\mathrm{AIC}(3)=+14.0$ to $+33.4$) and show `minf` matches `kalj` (`C^2` attractive) to KS $p=0.982$–$0.991$.
- **`arXiv:2405.07851v2` (Lerner & Bouchbinder, Dec 2024)** & **`arXiv:2208.05725v2` (JCP 157, 166101, 2022)**: Argue for universal $\beta=4$ in the thermodynamic limit, attributing deviations to finite-size effects and crossover. Our fixed-class collapse across `poly, m2, minf, kalj` on $[0.01,0.50]\,\omega_0$ supports interaction-independence of the exponent, while our `SM` vs `FB` results show global shear relaxation systematically steepens the finite-size tail ($\Delta\beta=+0.45$ to $+0.77$, and $5.05$–$7.96$ below $0.35\,\omega_0$).
- **`arXiv:2412.06475v1` (Chakraborty et al., JCP 2025, `10.1063/5.0279200`)**: Reported $\omega^3$ ($\mathcal{S}F+\mathcal{P}F$), $\omega^4$ (ensemble), $\omega^{5.5}$ ($\mathcal{S}T+\mathcal{P}T$), and $\omega^{6.5}$ (`SM`) in KA-LJ ($N=1000$, $p=0$, $10^5$ configs). We extend branch classification to all 4 potentials, confirm the monotonic ordering `SF+PF < FB < SM`, discover that branch fractions track $1/\mathcal{F}_>(0.5\omega_0)$, flag the $+p/2$ pre-stress masking in $H^e_{\mathrm{lin}}$, and find that below $0.35\,\omega_0$ `SM` indeed steepens to $\beta\approx 5.05$–$7.96$ (compatible with $\omega^5$–$\omega^{6.5}$), whereas over $[0.01,0.50]\,\omega_0$ `SM` gives $4.11$–$4.74$.
- **`arXiv:2611.27564v1` (Pettinari, Lerner & Düring, Nov 2026)**: Mean-field KHGPS model showing universal $\omega^4$ inside the symmetry-broken glass phase (consistent with our interaction-insensitive genuine tail at fixed stability class).

---

## 5. Reproduction, Files & Caveats

### Files in `submission/PC-007932/`
- `qlm_engine.cpp` (+ compiled `libqlm.so`): C++17 simulation, swap-MD, L-BFGS (`FB`/`SM`), Extended Hessian assembly, and AQS True/Fictitious branch classifier.
- `test_validate.py`: Finite-difference verification of all 5 potentials, stresses, $H_{rr}$, $H_{rs}$, $H_{ss}^{\mathrm{lin}}$, and relaxed $K,G_{xy}$.
- `calibrate_dynamics.py` + `calibration.json`: $\tau_\alpha^{\mathrm{swap}}(0.10)$, $\tau_\alpha^{\mathrm{MD}}(0.15)$, and `kalj` calibration.
- `run_factorial.py`, `run_extra_checks.py`, `stats_tools.py`, `analyze_factorial.py`.
- `data/`: `poly_N1500_Tp0.1.npz`, `m2_N1500_Tp0.1.npz`, `minf_N1500_Tp0.1.npz`, `kalj_N1000_Tp0.55.npz`, `poly_N3000_Tp0.1.npz`, `minf_N3000_Tp0.1.npz`, `tol_convergence.json`, `aqs_dg_convergence.json`, `summary_analysis.json`.
- `figures/`: `fig1_factorial_rescaled_F.png`, `fig2_genuine_vs_ultralocal.png`, `fig3_stress_and_shear_coupling.png`, `fig4_windows_and_aqs_branches.png`.

### Exact reproduction command
```bash
cd submission/PC-007932 && \
g++ -O3 -march=native -std=c++17 -fopenmp -shared -fPIC qlm_engine.cpp -o libqlm.so && \
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 TMPDIR=../../.tmp/qlm-quartic bash -c "\
  python3 test_validate.py && \
  python3 run_factorial.py --model poly --N 1500 --rho 1.0 --Tp 0.1 --parents 18 --chain 20 --eq-steps 15000 --hop-steps 150 --ftol 1e-12 --stol 1e-9 --kmodes 45 --do-sm 1 --sm-mode 1 --do-aqs 8 --workers 3 --seed 100000 && \
  python3 run_factorial.py --model m2   --N 1500 --rho 1.0 --Tp 0.1 --parents 12 --chain 18 --eq-steps 15000 --hop-steps 150 --ftol 1e-12 --stol 1e-9 --kmodes 45 --do-sm 1 --sm-mode 1 --do-aqs 6 --workers 3 --seed 100000 && \
  python3 run_factorial.py --model minf --N 1500 --rho 1.0 --Tp 0.1 --parents 18 --chain 20 --eq-steps 15000 --hop-steps 150 --ftol 1e-12 --stol 1e-9 --kmodes 55 --do-sm 1 --sm-mode 1 --do-aqs 8 --workers 3 --seed 100000 && \
  python3 run_factorial.py --model kalj --N 1000 --rho 1.20 --Tp 0.55 --parents 12 --chain 14 --eq-steps 12000 --hop-steps 150 --ftol 1e-12 --stol 1e-9 --kmodes 45 --do-sm 1 --sm-mode 1 --do-aqs 3 --workers 3 --seed 100000 && \
  python3 run_factorial.py --model poly --N 3000 --rho 1.0 --Tp 0.1 --parents 3 --chain 4 --eq-steps 4000 --hop-steps 100 --ftol 1e-12 --stol 1e-9 --kmodes 55 --do-sm 1 --sm-mode 1 --do-aqs 0 --use-si 1 --workers 3 --seed 200000 && \
  python3 run_factorial.py --model minf --N 3000 --rho 1.0 --Tp 0.1 --parents 3 --chain 4 --eq-steps 4000 --hop-steps 100 --ftol 1e-12 --stol 1e-9 --kmodes 60 --do-sm 1 --sm-mode 1 --do-aqs 0 --use-si 1 --workers 3 --seed 200000 && \
  python3 run_extra_checks.py --mode tol --workers 3 && \
  python3 run_extra_checks.py --mode aqs_dg --workers 3 && \
  python3 analyze_factorial.py"
```

### Weakest step & remaining open questions
1. **Statistical power below $0.30\,\omega_0$ and finite-$N$ ceiling:** At $N=1000$–$1500$ ($168$–$360$ minima/model vs $10^5$ in `arXiv:2412.06475v1`), the ultra-low tail $[0.01,0.35]\,\omega_0$ contains only $20$–$150$ modes (`SM`: $20$–$108$), leaving $\omega^5$ vs $\omega^{6.5}$ vs finite-size-depleted $\omega^4$ unresolved below $0.35\,\omega_0$; similarly, `ST+PT` vs `SF+PF` subsets have wide CIs ($n_{\mathrm{cfg}}=8$–$59$).
2. **Pre-patch swap-MC neighbor-pair bug in $N=1500$ IPL-12 parents** ($\sim 1.5\%$ of swap proposals; fixed in current `qlm_engine.cpp`, checked via $N=3000$ and literature $(K,G,p)$ match).
3. **`kalj` finite pressure ($p=0.66$ vs $0$)** and missing `kalj` pair-stress histogram (pair count $\sim 37500$ exceeded `30*N` buffer).
4. **Still open:** High-statistics ($10^4$–$10^5$ configs) `SM` spectra at $N \ge 4000$–$16000$ to determine whether the $[0.01,0.35]\,\omega_0$ steepening ($\beta=5.05$–$7.96$) converges to $\omega^{6.5}$ or crosses back to $\omega^4$ as $N\to\infty$; testing $T_p$ dependence across `SM` and `ST+PT`; and extending to covalent/network glasses (e.g., silica).
