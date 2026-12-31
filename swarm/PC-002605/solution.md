# Quantitative Origin of the Link Between Structural Relaxation Time and Plateau Shear Modulus Within RFOT (PC-002605)

## Executive Summary

We investigate the open problem posed by Biroli & Bouchaud (`arXiv:2208.05866`), Bouchaud (`arXiv:2402.01883`), and Pica Ciamarra (`arXiv:2610.36071`) in a benchmark 3D fragile glass-forming liquid—non-additive continuously polydisperse soft spheres ($n=12$, $\epsilon=0.2$, $r_c=1.25\sigma_{ij}$, $\delta\approx 23\%$, $\rho=1.0$, $T_{\rm MCT}=0.104$; Ninarello, Berthier, & Coslovich, PRX 2017, `arXiv:1704.08864`)—by measuring simultaneously the effective activation barrier ($B_{\rm eff}$ with free $t_0(T)$ and $E_a^{\rm glob}/E_a^{\rm sc}$ with shared $t_0$), finite-temperature plateau shear modulus $G_p$ (across step-strain, stress-fluctuation, and stress-autocorrelation definitions), athermal inherent-structure shear modulus $G_{\rm IS}$, local dipolar stiffness $\kappa$, static point-to-set correlation length $\xi_{\rm PTS}$, and structural relaxation time $\tau_\alpha$ in the exact same 3D liquid across **demonstrably equilibrated states ($T\in[0.200, 0.068]$)** and **out-of-equilibrium physical aging ($T_i=0.25\to T_{\rm age}=0.075$, $t_w\in[1, 5000]$)**.

Our five primary quantitative findings (including explicit equilibration diagnostics, 4-point $T$-jump linearity checks, and a full 2D sensitivity analysis) are:

1. **Equilibration Verification & Scope ($T\in[0.200, 0.068]$, with $T=0.062$ Withdrawn):**
   - Direct Swap MC relaxation measurements (`data/equil_traces/`) yield $\tau_{F_s}^{\rm swap} = 1{,}649\pm 114$ ($T=0.120$), $2{,}470\pm 132$ ($T=0.104$), $4{,}973\pm 338$ ($T=0.090$), $11{,}696\pm 1{,}458$ ($T=0.075$), and $34{,}846\pm 6{,}598$ sweeps ($T=0.068$) under our retry-swap move (`p_swap=0.28`, $|\sigma_i-\sigma_j|\le 0.22$). Low-temperature states $T\in\{0.104, 0.090, 0.075, 0.068\}$ were regenerated across 2–3 independent chains using **$20{,}000$ to $250{,}000$ burn-in sweeps ($7.2\text{–}17.1\,\tau_{F_s}^{\rm swap}$)** and **$35{,}000$ to $430{,}000$ total sweeps per chain**, confirming stationary inherent-structure energy plateaus ($e_{\rm IS} = 0.2188, 0.2073, 0.1946, 0.1873$ respectively—significantly deeper than the earlier short-run values $0.2197, 0.2107, 0.1999, 0.1920$).
   - A 370,000-sweep diagnostic run at $T=0.062$ (`trace_N1000_T0.062_diag.csv`) gave $\tau_{F_s}^{\rm swap}=5.06\times 10^4$, $\tau_{Q_s}^{\rm swap}=8.02\times 10^4$ sweeps, with $e_{\rm IS}$ still descending from $0.1864$ ($31.6\text{k}$) to $0.1822$ ($250\text{k}$) and $0.1800$ ($370\text{k}$ sweeps), confirming that the original 18,000-sweep $T=0.062$ state was out of equilibrium. Accordingly, **$T=0.062$ is withdrawn** from the equilibrium dataset and all fits built on it.

2. **Strengthened 4-Point $T$-Jump Barriers & Linearity Tests ($T\in[0.104, 0.068]$):**
   - Every retained low-$T$ state ($0.104, 0.090, 0.075, 0.068$) now uses **4 reheating temperatures $T_1$ with 100% relaxation** (`12/12` at $0.104, 0.090, 0.075$; `8/8` at $0.068$; zero unrelaxed runs).
   - Linear Arrhenius fits $\ln\tau_{Q05}(T_0\to T_1)=\ln t_0^{\rm free}+E_a^{\rm free}/T_1$ pass statistical linearity tests over the reheating window ($\chi^2_{\rm red}=0.09\text{–}1.45$, quadratic curvature $c_{\rm quad}$ consistent with zero within $0.2\text{–}0.7\sigma$ at all four states; at $T=0.068$, the three pairwise local slopes across $T_1\in\{0.180, 0.200, 0.225, 0.260\}$ are $1.516, 1.593, 1.464$).
   - **Out-of-sample direct equilibrium MD benchmark at $T=T_{\rm MCT}=0.104$:** Direct equilibrium Langevin MD ($M=12$, $t_{\max}=1000$) yields $\tau_{Q05}^{\rm MD}(0.104)=974.2$ ($B_{\rm MD}=0.757$). The pure 4-point free-$t_0$ $T$-jump linear extrapolation (fitted solely on $T_1\in[0.135, 0.225]$) predicts $\tau_{Q05}=994.0$ ($B_{\rm free}=0.759\pm 0.019$, matching direct MD to $2.0\%$), whereas global shared-$t_0$ ($t_0=0.366$) underpredicts $\tau_{Q05}^{\rm MD}$ by $35\%$ ($632.0$, $B_{\rm pred}=0.712$) and sub-$T_{\rm MCT}$ shared-$t_0$ ($t_0=0.117$) overpredicts it by $62\%$ ($1{,}577$, $B_{\rm pred}=0.807$). While this validates free-$t_0$ linear extrapolation across $\Delta(1/T)=2.21$ down to $T_{\rm MCT}$, extrapolating across the much larger gaps at $T=0.075$ ($\Delta(1/T)=7.45$) and $T=0.068$ ($\Delta(1/T)=9.15$) still cannot be tested directly without deeper equilibrium MD.

3. **Equilibrium Barrier Split & $\psi$ Are Analysis-Dependent (Not Uniquely Determined Across Plateau and $t_0$ Choices):**
   - Across the equilibrated range $T\in[0.200, 0.068]$, the apparent equilibrium barrier split below $T_{\rm MCT}$ ($0.104\to 0.068$) and the fitted Hybrid Elastic-RFOT exponent $\psi$ in $B=c\,G_p\,\xi_{\rm PTS}^\psi$ depend strongly on both the attempt-time treatment (free $t_0(T)$ vs. shared $t_0$) and the plateau shear-modulus definition:
     - **With free-$t_0$ Arrhenius extrapolation ($B_{\rm eff}=T\ln(\tau_\alpha/t_{00})$, $0.350\to 1.338$; directly from MD for $T\ge 0.104$):** Finite-$T$ plateau shear modulus accounts for **$24.0\text{–}48.5\%$** of below-$T_{\rm MCT}$ $\Delta\ln B_{\rm eff}$ across well-behaved finite-$T$ estimators—$33.9\pm 4.9\%$ ($G_{\rm step}(1)$), $39.1\pm 8.6\%$ ($G_{\rm step}(2)$), $44.7\pm 15.0\%$ ($G_{\rm step}(5)$), $24.0\pm 16.8\%$ ($G_{\rm SF}(5)$), $48.5\pm 14.2\%$ ($G_{\rm SF}(10)$)—and **$36.4\text{–}68.5\%$** over the full range $[0.200, 0.068]$ (athermal $G_{\rm IS}$: $14.3\%$ full, $28.2\pm 3.9\%$ below $T_{\rm MCT}$). In this regime, Hybrid Elastic-RFOT consistently requires $\psi > 0$, spanning **$\psi\in[0.72, 1.65]$** across these modulus definitions and $\xi_{\rm PTS}$ brackets (for $G_{\rm step}(2)$: $\psi=1.12\pm 0.09$ on lower bound $\xi_{\rm rand}$ [$R^2=0.9594$, $\mathrm{AIC}=43.6$ vs. pure shoving $191.9$], $0.85\pm 0.07$ on midpoint $\xi_{\rm avg}$, $0.73\pm 0.07$ on upper bound $\xi_{\rm fwd}$; free elastic exponent $\gamma_G=1.01\pm 0.08$).
     - **With a shared attempt time ($E_a^{\rm glob}$ across all $T$, $t_0=0.366$; or $E_a^{\rm sc}$ for $T\le T_{\rm MCT}$, $t_0=0.117$):** The below-$T_{\rm MCT}$ $G_p$ share shifts to **$44.6\text{–}90.1\%$** ($E_a^{\rm glob}$) and **$49.3\text{–}99.6\%$** ($E_a^{\rm sc}$) across $G_{\rm step}(1,2,5)$ and $G_{\rm SF}(5,10)$—specifically $62.9\%$ ($G_{\rm step}(1)$), $72.5\%$ ($G_{\rm step}(2)$), $82.9\%$ ($G_{\rm step}(5)$), $44.6\%$ ($G_{\rm SF}(5)$), $90.1\%$ ($G_{\rm SF}(10)$) for $E_a^{\rm glob}$ (full-range $G_{\rm step}(2)$ share $108.0\%$). Correspondingly, $\psi$ collapses to **$0.05\text{–}0.52$** (for $G_{\rm step}(2)$: $\psi=0.14\pm 0.16$ on $\xi_{\rm rand}$, $\mathrm{AIC}=8.6$ vs. pure shoving $7.3$, statistically indistinguishable from $\psi=0$).
     - **Why equilibrium $G(t_p=2)$ is unreliable deep in the glass:** On $M=8\text{–}12$ arrested configurations ($\tau_\alpha\gg t_{\rm sim}$), stress autocorrelation $G(t)=\frac{V}{T}\langle s(t)s(0)\rangle$ is dominated by frozen-in sample-to-sample stress fluctuations ($\mathrm{SE}\sim\sqrt{2/(5M)}\approx 18\text{–}22\%$), producing non-monotonic values ($3.03, 2.33, 3.24, 2.40$ across $0.104\to 0.068$) and unphysical negative shares ($-40.9\%$). Common-random-number linear response $G_{\rm step}(\Delta t)$ cancels frozen-in stress identically, though near $T_{\rm MCT}=0.104$ the absence of a flat $\beta$-plateau still introduces genuine lag-time dependence ($\Delta t=1\to 5$).
   - **Conclusion on Equilibrium:** Without an independent dynamical anchor fixing whether the below-$T_{\rm MCT}$ drop in $t_0^{\rm free}(T)$ ($0.671\to 0.043$) represents true equilibrium thermal-softening/entropy scaling down to $T_1=T_0$ or high-$T_1$ reheating curvature, the exact below-$T_{\rm MCT}$ barrier split ($24\text{–}100\%$) and cooperative exponent ($\psi\in[0.05, 1.65]$) are **not uniquely determined** in equilibrium across these analysis choices.

4. **Robust Physical Aging Disentanglement ($T_i=0.25\to T_{\rm age}=0.075$, $t_w\in[1, 5000]$):**
   - Normalized against our **newly equilibrated $T=0.075$ reference** ($e_{\rm IS}=0.1946$, $G_{\rm step}(2)=3.617$, $G_{\rm IS}=3.709$, $B_{\rm eff}=1.168$, $E_a^{\rm glob}=1.003$), physical aging produces a clean, **analysis-robust** decoupling between macroscopic elasticity and activation barriers:
     - *Fast elastic arrest ($t_w=1\to 30$):* $G_{\rm step}(2)/G_{\rm step}^{\rm eq}(2)$ jumps from $0.34\to 0.82$ and reaches **$0.85\text{–}1.01$** for $t_w\in[300, 5000]$ ($G_{\rm step}(1)/G^{\rm eq}=0.83\text{–}0.93$, $G_{\rm IS}/G_{\rm IS}^{\rm eq}=0.89\text{–}0.95$).
     - *Persistent late-aging barrier deficit ($t_w=300\to 5000$):* Despite nearly equilibrated $G_p$ and $G_{\rm IS}$, the barrier remains far below equilibrium **under both attempt-time definitions**—**$35\text{–}41\%$ below equilibrium** for free-$t_0$ $B_{\rm eff}$ ($0.59\text{–}0.65\,B_{\rm eff}^{\rm eq}$) and **$25\text{–}28\%$ below equilibrium** even for shared-$t_0$ $E_a^{\rm glob}$ ($0.72\text{–}0.75\,E_a^{\rm glob,eq}$)—tracking elevated $e_{\rm IS}(t_w)$ ($0.2315\to 0.2252$ vs. $0.1946$ eq) and depressed local dipolar stiffness $\kappa_{\rm geom}/\kappa_{\rm eq}=0.53\text{–}0.81$.
   - Measuring aging cavity $\xi_{\rm PTS}(t_w; T_{\rm age}=0.075)$ with interiors thermalized at bath $T_{\rm age}$ yields rapid pinning ($\xi_{\rm PTS}^{\rm rand}/\xi^{\rm eq}=0.94\text{–}0.98$ by $t_w=1000\text{–}5000$), causing zero-parameter equilibrium-to-aging Hybrid RFOT transfer to overpredict late-aging $B_{\rm eff}$ ($21.4\%$ relRMSE on $\xi_{\rm rand}$, vs. $12.1\%$ for 1-parameter Pure Shoving M2a). This confirms that macroscopic $G_p$ alone cannot explain late-stage aging barriers and points to excess frozen-in soft local excitations (`2302.05150`, `2603.05209`) or non-equilibrium static-length effects.

5. **Full Code & Numerical Verification:** All analytical force, virial stress, Born modulus, fast Verlet MC $\Delta E$ ($2.8\times 10^{-14}$), and Hessian vs. AQS $G_{\rm IS}$ ($1.13\times 10^{-7}$) identities pass, alongside $N=500, 1000, 2000$ finite-size, MD timestep, and PT cavity sweep convergence checks.

---

## 1. Model, Exact Observables, and Computational Methodology

### 1.1 3D Non-Additive Polydisperse Soft-Sphere Glass Former
Following Ninarello, Berthier, & Coslovich (`arXiv:1704.08864`, PRX 7, 021039, 2017), we simulate $N$ particles ($N=1000$ primary; $N=500, 2000$ convergence checks) in a 3D cubic periodic box at number density $\rho = N/V = 1.0$ ($L=N^{1/3}$). Particle diameters follow $P(\sigma)=A/\sigma^3$ on $[\sigma_{\min},\sigma_{\max}]$ with $\sigma_{\max}/\sigma_{\min}=2.219$ and $\langle\sigma\rangle=1$ ($\sigma_{\min}=0.72533$, $\sigma_{\max}=1.60950$, polydispersity $\delta\approx 23.0\%$), assigned via deterministic inverse-CDF quantiles. Cross-diameters follow $\sigma_{ij} = \frac{1}{2}(\sigma_i + \sigma_j)(1 - \epsilon|\sigma_i - \sigma_j|)$ with $\epsilon = 0.2$, and pair interactions follow the $C^2$-smoothed potential ($x = r/\sigma_{ij} < x_c = 1.25$):
$$v(r) = x^{-12} + c_0 + c_2 x^2 + c_4 x^4, \qquad c_0 = -28 x_c^{-12}, \quad c_2 = 48 x_c^{-14}, \quad c_4 = -21 x_c^{-16}.$$
For this model, $T_{\rm MCT}=0.104$ (`1704.08864`, Fig. 9) and $S(k)$ peaks at $k_{\max}=7.0$. Across all equilibrated states down to $T=0.068$, $S(k_{\max})\in[2.14, 2.72]$ confirms complete absence of crystallization or demixing.

### 1.2 Exact Analytical Code Verification (`glass_sim test`)
The compiled C++17 engine (`glass_sim.cpp`, `g++ -O3 -march=native -fno-math-errno -Wall -Wextra -std=c++17`, zero warnings) passes all exact physics identities:
- Force finite-difference check: $\max|F_{\rm an} - F_{\rm FD}| = 1.34\times 10^{-8}$.
- Virial shear stress $\sigma_{xy} = \frac{1}{V}\partial U/\partial\gamma$: $|\sigma_{xy}^{\rm an} - \sigma_{xy}^{\rm FD}| = 1.80\times 10^{-10}$.
- Born shear modulus $G_{{\rm Born},xy} = \frac{1}{V}\partial^2 U/\partial\gamma^2$: $|G_{\rm Born}^{\rm an} - G_{\rm Born}^{\rm FD}| = 7.83\times 10^{-12}$.
- Fine cell-list energy vs. brute-force $O(N^2)$: $|U_{\rm CL} - U_{\rm BF}| = 5.68\times 10^{-14}$.
- Packed branchless `MCVerletList` displacement & swap $\Delta E$ vs. `CellList`: $\max|\Delta E_{\rm fast}-\Delta E_{\rm ref}| = 2.84\times 10^{-14}$.
- Exact athermal inherent-structure shear modulus $G_{\rm IS} = G_{\rm Born}^{\rm IS} - \frac{1}{V}\boldsymbol{\Xi}^T\mathbf{H}^{-1}\boldsymbol{\Xi}$ (FIRE minimized to $f_{\max}<10^{-12}$, $3\times 3$ block-Jacobi PCG) vs. Lees–Edwards AQS ($\delta\gamma=\pm 10^{-5}$): **$G_{\rm IS}^{\rm Hess}=3.51126577$ vs. $G_{\rm IS}^{\rm AQS}=3.51126537$ (relative error $1.13\times 10^{-7}$)**.
- NVE Velocity Verlet energy conservation over $t=20$: $\max|\Delta E/N| = 5.04\times 10^{-6}$ ($\Delta t=0.0025$), $3.17\times 10^{-5}$ ($\Delta t=0.005$), $6.83\times 10^{-5}$ ($\Delta t=0.010$).
- Liquid FDT identity at $T=0.50$: $G_{\rm Born}^{\rm pot}=14.74$ vs. $(V/T)\langle s_{\rm vir}^2\rangle = 14.46$ (diff $=+0.28$).

### 1.3 Equilibration Protocol, Observables, and PTS Normalization
1. **Long Multi-Chain Swap MC Equilibration (`swap_equil`):** Symmetric Verlet-list Swap MC ($p_{\rm swap}=0.28$ restricted to $|\sigma_i-\sigma_j|\le 0.22$ with up to 16 uniform-pair retries, preserving exact detailed balance because diameter permutations leave the diameter multiset invariant). Note that retrying ineligible pairs attempts $\sim 2.5\times$ more eligible swaps per sweep than no-retry $p_{\rm swap}=0.20$ (`1704.08864`), reducing $\tau_{F_s}^{\rm swap}$ in sweep units accordingly. We measure $\tau_{F_s}^{\rm swap}$ and $\tau_{Q_s}^{\rm swap}$ directly during post-burn-in production and log $e_{\rm pot}(\text{sw}), e_{\rm IS}(\text{sw})$ from $10^2$ to $4.3\times 10^5$ sweeps (Section 2.1).
2. **Athermal $G_{\rm IS}$ and Dipolar Stiffness $\kappa$:** On FIRE inherent structures ($f_{\max}<10^{-11}$), we solve $\mathbf{H}\mathbf{u}=\boldsymbol{\Xi}$ across all 3 shear planes $(xy,xz,yz)$ for $G_{\rm IS}$ and solve $\mathbf{H}\mathbf{u}^{(ij)}=\mathbf{d}^{(ij)}$ on 25 random interacting pairs per configuration for $\kappa_{ij}=(\mathbf{d}^{(ij)}\cdot\mathbf{H}^{-1}\mathbf{d}^{(ij)})/(\mathbf{d}^{(ij)}\cdot\mathbf{H}^{-2}\mathbf{d}^{(ij)})$ (`2603.05209`, Eq. 16).
3. **Finite-$T$ Plateau Shear Modulus $G_p$:** Measured simultaneously via (i) twin-copy common-random-number linear step strain $G_{\rm step}(\Delta t)$ ($\pm\delta\gamma=0.005$, averaged over all 3 orthogonal shear planes $xy, xz, yz$ on regenerated states $T\le 0.104$; $\Delta t\in\{0.5, 1, 2, 5, 10\}$), (ii) cage stress fluctuations $G_{\rm SF}(t_{\rm win}) = G_{\rm Born}^{\rm pot}-\frac{V}{T}\langle\mathrm{Var}_{t_{\rm win}}(s_m)\rangle$ ($t_{\rm win}\in\{1,2,5,10,20\}$), and (iii) equilibrium 5-component shear-stress autocorrelation $G(t)=\frac{V}{T}\langle s_m(t)s_m(0)\rangle$.
4. **COM-Conserving MD & 4-Point $T$-Jump Barriers:** Langevin BAOAB MD ($\gamma_L=1.0$, $\Delta t=0.010$ for eq/tjump, $0.0125$ for aging) subtracts center-of-mass velocity on every O-step and COM displacement in $F_s(k_{\max},t)$ and $Q_s(t)$. For each low-$T$ state ($0.104, 0.090, 0.075, 0.068$), we run 4 reheating temperatures $T_1$ long enough for 100% of configurations to cross $Q_s=0.5$, extracting (a) free Arrhenius parameters $(E_a^{\rm free}, t_0^{\rm free})$ with exact correlated covariance propagation to $T_1=T_0$ giving $B_{\rm eff}(T)=T\ln(\tau_\alpha(T)/t_{00})$ ($t_{00}=0.671$ from $T\in[0.120,0.200]$), (b) global shared-$t_0$ $E_a^{\rm glob}$ ($t_0=0.366$), and (c) sub-$T_{\rm MCT}$ shared-$t_0$ $E_a^{\rm sc}$ ($t_0=0.117$).
5. **Parallel-Tempering Spherical Cavity PTS ($\xi_{\rm PTS}$):** Following Berthier, Charbonneau, & Yaida (`1704.08257`, App. H), we run both forward (pinned) and random (hot-reinitialized) PT Swap MC ladders ($K\le 18$, $T_{\rm high}=0.80$, $24\text{–}44\%$ exchange acceptance; freshly recomputed on the regenerated $T\in\{0.104, 0.090, 0.075, 0.068\}$ ensembles). Using a shared branch normalization $q_{\rm norm}=\max(q_{\rm self}, q_{\rm fwd}(R_{\min}), q_{\rm rand}(R_{\min}))$ and monotonic tail bound guarantees $\xi_{\rm PTS}^{\rm rand}\le \xi_{\rm PTS}^{\rm avg}\le \xi_{\rm PTS}^{\rm fwd}$ at every $T$.

---

## 2. Equilibration Convergence, $T$-Jump Linearity, and Equilibrium Results

### 2.1 Swap MC Equilibration Convergence Audit (Addressing Point 1)

Table 1 reports directly measured Swap MC relaxation times $\tau_{F_s}^{\rm swap}$, $\tau_{Q_s}^{\rm swap}$, burn-in ratios, and inherent-structure energy convergence $e_{\rm IS}(\text{sweeps})$ across independent chains (`data/equil_traces/`).

| $T$ | Chains ($M_{\rm cfg}$) | Burn-in / Total (sweeps) | $\tau_{F_s}^{\rm swap}$ (sweeps) | $\tau_{Q_s}^{\rm swap}$ (sweeps) | $t_{\rm burn}/\tau_{F_s}^{\rm swap}$ | $e_{\rm IS}(10\text{k})$ | $e_{\rm IS}(31.6\text{k})$ | $e_{\rm IS}(t_{\rm burn})$ | Prod $e_{\rm IS}$ (mean $\pm$ SE) | Status |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| 0.120 | 2 (12) | 10k / 16k | $1{,}649\pm 114$ | $2{,}486\pm 232$ | $6.1\times$ | 0.2291 | — | 0.2291 | $0.2279\pm 0.0011$ | Equilibrated |
| 0.104 | 3 (12) | 20k / 35k | $2{,}470\pm 132$ | $3{,}894\pm 374$ | $8.1\times$ | 0.2169 | — | 0.2185 | $0.2188\pm 0.0008$ | Regenerated |
| 0.090 | 3 (12) | 50k / 95k | $4{,}973\pm 338$ | $8{,}371\pm 672$ | $10.1\times$ | 0.2097 | 0.2071 | 0.2087 | $0.2073\pm 0.0007$ | Regenerated |
| 0.075 | 3 (12) | 120–200k / 225–350k | $11{,}696\pm 1{,}458$ | $17{,}760\pm 1{,}293$ | $10.3\text{–}17.1\times$ | 0.1981 | 0.1950 | 0.1947 | $0.1946\pm 0.0008$ | Regenerated |
| 0.068 | 2 (8) | 250k / 430k | $34{,}846\pm 6{,}598$ | $54{,}739\pm 6{,}800$ | $7.2\times$ | 0.1950 | 0.1932 | 0.1859 | $0.1873\pm 0.0009$ | Regenerated |
| *0.062* | *1 (diag)* | *250k / 370k* | *50,564* | *80,160* | *4.9×* | *0.1948* | *0.1864* | *0.1822* | *0.1800 (end, drifting)* | **Withdrawn** |

Table 1 confirms the reviewers' diagnosis of the earlier short runs: at $T=0.090, 0.075, 0.068$, the earlier 1,000–18,000-sweep runs stopped while $e_{\rm IS}$ was still descending ($0.2107\to 0.2073$ at $0.090$; $0.1999\to 0.1946$ at $0.075$; $0.1920\to 0.1873$ at $0.068$, where equilibrated $T=0.068$ reached the earlier un-equilibrated $T=0.062$ energy $0.1868$). Across $T\in[0.104, 0.068]$, burn-in now exceeds $7.2\text{–}17.1\,\tau_{F_s}^{\rm swap}$ with $F_s^{\rm swap}(t_{\rm burn})<0.01$ and stationary post-burn-in $e_{\rm IS}$ plateaus (Fig. 3a). As a two-sided convergence check (`trace_N1000_T0.075_cold.csv`, `trace_N1000_T0.090_cold.csv`; dotted curves in Fig. 3a), cold-starting $T=0.075$ from a deeper $T=0.062$ state ($e_{\rm IS}=0.1854$) climbs upward to $e_{\rm IS}=0.1951$ at $70\text{k}$ sweeps (production mean $0.1938\pm 0.0013$, matching the hot-start plateau $0.1946\pm 0.0008$ within $0.5\sigma$, with $\tau_{F_s}^{\rm swap}=15{,}024$), and cold-starting $T=0.090$ from $T=0.070$ ($e_{\rm IS}=0.1919$) climbs to $0.2033\text{–}0.2089$ ($\tau_{F_s}^{\rm swap}=6{,}124$). At $T=0.062$, $e_{\rm IS}$ continued to drift from $0.1864$ ($31.6\text{k}$) to $0.1822$ ($250\text{k}$) and $0.1800$ ($370\text{k}$) with $F_s^{\rm swap}=0.178$ after $120\text{k}$ production sweeps; $T=0.062$ is therefore withdrawn from all equilibrium tables and fits.

### 2.2 Simultaneous Equilibrated Measurements ($N=1000$, $T\in[0.200, 0.068]$)

Table 2 compiles all simultaneously measured observables across the 7 demonstrably equilibrated temperatures.

| $T$ | $M$ | $e_{\rm IS}$ | $G_{\rm IS}$ | $G_{\rm step}(1)$ | $G_{\rm step}(2)$ | $G_{\rm step}(5)$ | $G_{\rm SF}(5)$ | $\kappa_{\rm geom}$ | $E_a^{\rm glob}$ | $E_a^{\rm free}$ | $t_0^{\rm free}$ | $B_{\rm eff}$ | $\xi_{\rm PTS}^{\rm rand}$ | $\xi_{\rm PTS}^{\rm avg}$ | $\xi_{\rm PTS}^{\rm fwd}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.200 | 12 | 0.2441 | $3.16\pm 0.08$ | $1.71\pm 0.12$ | $1.46\pm 0.28$ | $1.59\pm 0.76$ | $2.50\pm 0.27$ | $5.42\pm 0.45$ | $0.451\pm 0.037$ | $0.341\pm 0.023$ | 0.702 | $0.350\pm 0.012$ | $1.67\pm 0.08$ | $1.78\pm 0.13$ | 1.89 |
| 0.150 | 12 | 0.2383 | $3.14\pm 0.08$ | $2.54\pm 0.10$ | $2.16\pm 0.30$ | $0.17\pm 0.81$ | $2.48\pm 0.36$ | $5.31\pm 0.58$ | $0.550\pm 0.037$ | $0.455\pm 0.028$ | 0.645 | $0.455\pm 0.014$ | $1.64\pm 0.07$ | $1.88\pm 0.31$ | 2.25 |
| 0.120 | 12 | 0.2291 | $2.98\pm 0.16$ | $3.00\pm 0.09$ | $2.44\pm 0.16$ | $2.78\pm 0.57$ | $2.64\pm 0.14$ | $5.85\pm 0.62$ | $0.673\pm 0.035$ | $0.581\pm 0.021$ | 0.666 | $0.578\pm 0.017$ | $1.95\pm 0.04$ | $2.26\pm 0.30$ | 2.52 |
| 0.104 | 12 | 0.2188 | $3.26\pm 0.05$ | $3.11\pm 0.04$ | $2.93\pm 0.11$ | $2.91\pm 0.22$ | $3.55\pm 0.26$ | $6.50\pm 0.38$ | $0.775\pm 0.044$ | $0.881\pm 0.040$ | 0.208 | $0.757\pm 0.023$ | $2.11\pm 0.07$ | $2.61\pm 0.48$ | 3.05 |
| 0.090 | 12 | 0.2073 | $3.48\pm 0.05$ | $3.41\pm 0.05$ | $3.38\pm 0.07$ | $3.32\pm 0.17$ | $3.83\pm 0.17$ | $9.02\pm 0.36$ | $0.882\pm 0.045$ | $1.058\pm 0.040$ | 0.152 | $0.924\pm 0.028$ | $2.00\pm 0.11$ | $2.29\pm 0.28$ | 2.54 |
| 0.075 | 12 | 0.1946 | $3.71\pm 0.05$ | $3.65\pm 0.05$ | $3.62\pm 0.07$ | $3.44\pm 0.10$ | $3.88\pm 0.22$ | $10.96\pm 0.52$ | $1.003\pm 0.047$ | $1.334\pm 0.066$ | 0.073 | $1.168\pm 0.042$ | $2.12\pm 0.10$ | $2.75\pm 0.61$ | 3.32 |
| 0.068 | 8 | 0.1873 | $3.82\pm 0.04$ | $3.77\pm 0.08$ | $3.67\pm 0.09$ | $3.75\pm 0.13$ | $4.07\pm 0.25$ | $10.94\pm 0.53$ | $1.054\pm 0.052$ | $1.524\pm 0.060$ | 0.043 | $1.338\pm 0.042$ | $2.56\pm 0.13$ | $3.06\pm 0.45$ | 3.45 |

*Notes on Table 2:* At $T\in\{0.200, 0.150, 0.120, 0.104\}$, $B_{\rm eff}=T\ln(\tau_{Q05}^{\rm MD}/t_{00})$ uses direct equilibrium MD ($\tau_{Q05}=3.86, 13.94, 83.02, 974.2$); at $T\le 0.090$, $B_{\rm eff}$ uses 4-point $T$-jump extrapolation (with exact covariance propagation; $\tau_\alpha^{\rm recon}=1.92\times 10^4, 3.90\times 10^6, 2.36\times 10^8$). Equilibrium stress autocorrelation $G(t_p=2)$ equals $1.39, 1.74, 2.59, 3.03, 2.33, 3.24, 2.40$ across $T=0.200\to 0.068$: it agrees with $G_{\rm step}(2)$ in the liquid ($T\ge 0.104$) but exhibits large non-monotonic sample noise ($\mathrm{SE}\sim\sqrt{2/(5M)}\approx 18\text{–}22\%$) from frozen-in residual shear stress on $M=8\text{–}12$ arrested configurations at $T\le 0.090$.

### 2.3 4-Point $T$-Jump Relaxation Audit & Arrhenius Linearity Check (Addressing Point 3)

Table 3 audits every reheating temperature and tests Arrhenius linearity $\ln\tau_{Q05}=a+b/T_1$ against a quadratic curvature term $c_{\rm quad}(1/T_1 - \overline{1/T_1})^2$ (`reproduce_pc002605.py`).

| $T_0$ | Reheating $T_1$ & Relaxed Runs (`ok/M`) | $\chi^2_{\rm red}$ (linear) | Pairwise Local Slopes $E_a^{\rm pair}$ (low$\to$high $T_1$) | Quadratic $c_{\rm quad}\pm\sigma_c$ | Extrapolation Gap $1/T_0 - 1/T_{1,\min}$ |
|---:|---|---:|---|---:|---:|
| 0.104 | `0.135:12/12, 0.155:12/12, 0.185:12/12, 0.225:12/12` | 0.11 | `[0.964, 0.848, 0.879]` | $+0.011\pm 0.042$ | 2.21 |
| 0.090 | `0.155:12/12, 0.175:12/12, 0.205:12/12, 0.245:12/12` | 1.11 | `[1.297, 0.884, 1.081]` | $+0.023\pm 0.052$ | 4.66 |
| 0.075 | `0.170:12/12, 0.190:12/12, 0.215:12/12, 0.250:12/12` | 1.45 | `[1.190, 1.562, 1.172]` | $+0.058\pm 0.086$ | 7.45 |
| 0.068 | `0.180:8/8, 0.200:8/8, 0.225:8/8, 0.260:8/8` | 0.09 | `[1.516, 1.593, 1.464]` | $+0.030\pm 0.124$ | 9.15 |

All 16 reheating ensembles across $T_0\in\{0.104, 0.090, 0.075, 0.068\}$ achieve **100% relaxation** (`12/12` or `8/8`) and show no statistically significant departure from Arrhenius linearity within the reheating window ($|c_{\rm quad}/\sigma_c|\le 0.67$, $\chi^2_{\rm red}\le 1.45$; Fig. 3b). Together with the three above-$T_{\rm MCT}$ states (3 reheating temperatures each, `12/12` relaxed), `data/eq/` contains strictly these 25 equilibrium $T$-jump files, and `reproduce_pc002605.py` enforces this manifest (`EQ_TJUMP_GRID`) explicitly (all leftover pre-equilibration CSVs and withdrawn $T=0.062$ equilibrium/PTS files have been removed). Moreover, at $T_0=0.104$, direct equilibrium MD ($\tau_{Q05}^{\rm MD}=974.2$, $B_{\rm MD}=0.757$) provides an out-of-sample benchmark: the pure 4-point free-$t_0$ linear extrapolation predicts $\tau_{Q05}=994.0$ ($B_{\rm free}=0.759\pm 0.019$, agreeing within $2.0\%$ / $0.1\sigma$; Fig. 3b star), whereas global shared-$t_0$ ($t_0=0.366$) underpredicts $\tau_{Q05}^{\rm MD}$ by $35\%$ ($632.0$) and sub-$T_{\rm MCT}$ shared-$t_0$ ($t_0=0.117$) overpredicts it by $62\%$ ($1{,}577$). Nevertheless, extrapolating from $T_{1,\min}=0.180$ to $T_0=0.068$ ($\Delta(1/T)=9.15$) spans $4\times$ the $T=0.104$ gap and assumes linear thermal softening below $T_{\rm MCT}$, which remains an untested modeling assumption at $T\le 0.075$; we therefore present both free-$t_0$ ($B_{\rm eff}$) and shared-$t_0$ ($E_a^{\rm glob}, E_a^{\rm sc}$) analyses side by side.

### 2.4 2D Sensitivity Matrix: Plateau Modulus Definition $\times$ Attempt-Time Choice $\times$ $\xi_{\rm PTS}$ Bracket (Addressing Point 2)

Table 4 reports the full sensitivity of the fractional log-barrier share $\Delta\ln G/\Delta\ln B$ and the Hybrid Elastic-RFOT exponent $\psi$ ($B=c\,G\,\xi_{\rm PTS}^\psi$) across all modulus estimators, all three attempt-time conventions, and all three PTS brackets ($\xi_{\rm rand}, \xi_{\rm avg}, \xi_{\rm fwd}$).

| Barrier | Modulus $G$ | Full Share ($0.200\to 0.068$) | Below-$T_{\rm MCT}$ Share ($0.104\to 0.068$) | $\psi$ ($\xi_{\rm rand}$) | $\psi$ ($\xi_{\rm avg}$) | $\psi$ ($\xi_{\rm fwd}$) | $\Delta\mathrm{AIC}$ (M6$-$M2a, $\xi_{\rm rand}$) |
|---|---|---:|---:|---:|---:|---:|---:|
| **$B_{\rm eff}$ (free $t_0$)** | $G_{\rm step}(1)$ | 58.9% | $33.9\pm 4.9\%$ | $+1.49\pm 0.09$ | $+1.17\pm 0.07$ | $+1.04\pm 0.07$ | $-255.4$ |
| **$B_{\rm eff}$ (free $t_0$)** | $G_{\rm step}(2)$ | 68.5% | $39.1\pm 8.6\%$ | $+1.12\pm 0.09$ | $+0.85\pm 0.07$ | $+0.73\pm 0.07$ | $-148.2$ |
| **$B_{\rm eff}$ (free $t_0$)** | $G_{\rm step}(5)$ | 64.0% | $44.7\pm 15.0\%$ | $+1.11\pm 0.11$ | $+0.84\pm 0.08$ | $+0.72\pm 0.07$ | $-89.6$ |
| **$B_{\rm eff}$ (free $t_0$)** | $G_{\rm SF}(5)$ | 36.4% | $24.0\pm 16.8\%$ | $+1.65\pm 0.08$ | $+1.29\pm 0.07$ | $+1.15\pm 0.06$ | $-346.4$ |
| **$B_{\rm eff}$ (free $t_0$)** | $G_{\rm SF}(10)$ | 49.2% | $48.5\pm 14.2\%$ | $+1.39\pm 0.08$ | $+1.11\pm 0.07$ | $+1.01\pm 0.06$ | $-265.5$ |
| **$B_{\rm eff}$ (free $t_0$)** | $G(t_p=2)^\dagger$ | 41.0% | $-40.9\pm 3.1\%$ | $+1.39\pm 0.10$ | $+0.85\pm 0.08$ | $+0.67\pm 0.07$ | $-142.0$ |
| **$B_{\rm eff}$ (free $t_0$)** | $G_{\rm IS}$ | 14.3% | $28.2\pm 3.9\%$ | $+2.44\pm 0.08$ | $+1.96\pm 0.06$ | $+1.77\pm 0.06$ | $-790.4$ |
| **$B_{\rm eff}$ (free $t_0$)** | $\kappa_{\rm geom}$ | 52.4% | $91.5\pm 15.0\%$ | $+1.24\pm 0.08$ | $+1.01\pm 0.06$ | $+0.92\pm 0.06$ | $-226.1$ |
| **$E_a^{\rm glob}$ (shared $t_0$)** | $G_{\rm step}(1)$ | 92.8% | $62.9\pm 17.2\%$ | $+0.50\pm 0.16$ | $+0.41\pm 0.13$ | $+0.36\pm 0.12$ | $-7.8$ |
| **$E_a^{\rm glob}$ (shared $t_0$)** | $G_{\rm step}(2)$ | 108.0% | $72.5\pm 23.1\%$ | $+0.14\pm 0.16$ | $+0.09\pm 0.13$ | $+0.05\pm 0.12$ | $+1.3$ |
| **$E_a^{\rm glob}$ (shared $t_0$)** | $G_{\rm step}(5)$ | 101.0% | $82.9\pm 33.7\%$ | $+0.06\pm 0.20$ | $+0.10\pm 0.15$ | $+0.13\pm 0.13$ | $+1.9$ |
| **$E_a^{\rm glob}$ (shared $t_0$)** | $G_{\rm SF}(5)$ | 57.5% | $44.6\pm 32.8\%$ | $+0.52\pm 0.16$ | $+0.45\pm 0.12$ | $+0.41\pm 0.11$ | $-9.5$ |
| **$E_a^{\rm glob}$ (shared $t_0$)** | $G_{\rm SF}(10)$ | 77.7% | $90.1\pm 33.6\%$ | $+0.26\pm 0.15$ | $+0.24\pm 0.12$ | $+0.23\pm 0.11$ | $-0.9$ |
| **$E_a^{\rm glob}$ (shared $t_0$)** | $G_{\rm IS}$ | 22.5% | $52.3\pm 14.1\%$ | $+1.22\pm 0.15$ | $+1.03\pm 0.12$ | $+0.94\pm 0.11$ | $-71.7$ |
| **$E_a^{\rm sc}$ ($T\le T_{\rm MCT}$ $t_0$)** | $G_{\rm step}(1)$ | — | $69.5\pm 15.4\%$ | $+0.26\pm 0.19$ | $+0.24\pm 0.17$ | $+0.19\pm 0.15$ | $+0.1$ |
| **$E_a^{\rm sc}$ ($T\le T_{\rm MCT}$ $t_0$)** | $G_{\rm step}(2)$ | — | $80.1\pm 22.1\%$ | $+0.30\pm 0.19$ | $+0.28\pm 0.17$ | $+0.23\pm 0.15$ | $-0.6$ |
| **$E_a^{\rm sc}$ ($T\le T_{\rm MCT}$ $t_0$)** | $G_{\rm step}(5)$ | — | $91.7\pm 34.3\%$ | $+0.09\pm 0.18$ | $+0.17\pm 0.17$ | $+0.19\pm 0.15$ | $+1.7$ |
| **$E_a^{\rm sc}$ ($T\le T_{\rm MCT}$ $t_0$)** | $G_{\rm SF}(5)$ | — | $49.3\pm 35.5\%$ | $+0.41\pm 0.19$ | $+0.43\pm 0.17$ | $+0.36\pm 0.15$ | $-2.8$ |
| **$E_a^{\rm sc}$ ($T\le T_{\rm MCT}$ $t_0$)** | $G_{\rm SF}(10)$ | — | $99.6\pm 33.5\%$ | $+0.16\pm 0.18$ | $+0.23\pm 0.16$ | $+0.23\pm 0.15$ | $+1.3$ |

$^\dagger$$G(t_p=2)$ suffers $\sim 18\text{–}22\%$ frozen-stress sample noise on $M=8\text{–}12$ arrested glasses (SE on $G(t)$ is not propagated into its formal share SE above) and is excluded from the summary ranges. Replacing $\tau_{Q05}$ with the incoherent scattering relaxation time $\tau_{F1e}$ ($F_s(k_{\max},t)=e^{-1}$) leaves all barriers unchanged within $0.004$ ($B_{\rm eff}=0.762, 0.921, 1.169, 1.334$; $E_a^{\rm glob}=0.780, 0.886, 1.007, 1.058$ across $0.104\to 0.068$; below-$T_{\rm MCT}$ $G_{\rm step}(2)$ shares $39.7\%$ vs. $73.0\%$).

### 2.5 Competing Model Bake-Off ($G_p = G_{\rm step}(2)$, $\xi_{\rm rand}$)

Table 5 compares all 10 barrier models on equilibrium $B_{\rm eff}(T)$ ($T\in[0.200, 0.068]$), jointly on equilibrium + aging, and on equilibrium $E_a^{\rm glob}(T)$ (illustrating the attempt-time dichotomy directly).

| Model | $k$ | $B_{\rm eff}$ Eq $R^2$ | $B_{\rm eff}$ Eq relRMSE | $B_{\rm eff}$ Eq AIC | $B_{\rm eff}$ Equilibrium Params ($\xi_{\rm rand}$) | $B_{\rm eff}$ Joint AIC | $B_{\rm eff}$ 0-Param Eq$\to$Age | $E_a^{\rm glob}$ Eq $R^2$ | $E_a^{\rm glob}$ Eq AIC |
|---|---:|---:|---:|---:|---|---:|---:|---:|---:|
| M1: Arrhenius ($E_0$) | 1 | -0.546 | 42.0% | 1160.9 | $E_0=0.544\pm 0.007$ | 1248.3 | 27.2% | -0.055 | 168.9 |
| M2a: Pure Shoving ($V_c G_p$) | 1 | 0.705 | 16.6% | 191.9 | $V_c=0.255\pm 0.003$ | 210.5 | 12.1% | **0.969** | **7.3** |
| M2b: Shoving + offset ($V_c G_p + b$) | 2 | 0.846 | 13.4% | 127.2 | $V_c=0.336, b=-0.197$ | 170.5 | 22.9% | 0.969 | 9.1 |
| M3: Athermal Elastic ($V_c G_{\rm IS}$) | 1 | -0.134 | 37.9% | 945.1 | $V_c=0.173\pm 0.002$ | 1004.8 | 21.2% | 0.434 | 100.4 |
| M4: Dipolar Elastic ($a_\kappa\kappa$) | 1 | 0.768 | 21.6% | 303.8 | $a_\kappa=0.092\pm 0.001$ | 375.9 | 25.2% | 0.862 | 27.6 |
| M5: Pure RFOT ($\Delta_0\xi^\psi$) | 2 | 0.769 | 17.7% | 209.0 | $\Delta_0=0.095, \psi=2.88\pm 0.08$ | 344.5 | 31.8% | 0.774 | 38.7 |
| **M6: Hybrid Elastic-RFOT ($c\,G_p\,\xi^\psi$)** | **2** | **0.959** | **7.8%** | **43.6** | **$c=0.122\pm 0.007,\; \psi=1.12\pm 0.09$** | **94.4** | **21.4%** | **0.976** | **8.6** |
| M6b: Hybrid $G_{\rm IS}$-RFOT ($c\,G_{\rm IS}\,\xi^\psi$) | 2 | 0.839 | 15.3% | 154.7 | $c=0.039, \psi=2.44\pm 0.08$ | 206.7 | 18.9% | 0.847 | 28.7 |
| M7: General ($c\,G_p^{\gamma_G}\xi^\psi$) | 3 | 0.960 | 7.8% | 45.6 | $\gamma_G=1.01\pm 0.08,\; \psi=1.10\pm 0.16$ | 95.9 | 21.4% | 0.986 | 8.4 |
| M8: Additive ($G_p[v_0+c_1(\xi-1)^\psi]$) | 3 | 0.958 | 7.4% | 39.9 | $v_0=0.195, c_1=0.064, \psi=2.22$ | 80.6 | 19.9% | 0.979 | 10.2 |

On equilibrium $B_{\rm eff}$ with $\xi_{\rm rand}$, 2-parameter Hybrid Elastic-RFOT M6 ($R^2=0.959$, $\mathrm{relRMSE}=7.8\%$, $\mathrm{AIC}=43.6$) outperforms all 1- and 2-parameter competitors (M2a $\mathrm{AIC}=191.9$, M5 $209.0$, M6b $154.7$), while 3-parameter Additive Elastic-RFOT M8 achieves a slightly lower $\mathrm{AIC}=39.9$ ($\mathrm{relRMSE}=7.4\%$). On midpoint $\xi_{\rm PTS}^{\rm avg}$, M6 similarly beats all 1- and 2-parameter models (Eq $R^2=0.9557$, $\mathrm{AIC}=57.0$, $\psi=0.85\pm 0.07$ vs. M6b $\mathrm{AIC}=99.8$, M2a $191.9$, M5 $163.0$; M7 gives $\gamma_G=1.00\pm 0.09, \psi=0.84\pm 0.14$; 3-parameter M8 scores $\mathrm{AIC}=37.8$). Conversely, on shared-$t_0$ $E_a^{\rm glob}$, the equilibrium model ranking reverses: 1-parameter Pure Shoving M2a already achieves $R^2=0.969$, $\mathrm{relRMSE}=5.8\%$, and the lowest $\mathrm{AIC}=7.3$, with M6 giving $\psi=0.14\pm 0.16$ ($\Delta\mathrm{AIC}=+1.3$). Furthermore, on zero-parameter equilibrium-to-aging transfer to $B_{\rm eff}(t_w)$, Pure Shoving M2a yields lower transfer error (**$12.1\%$** relRMSE) than Hybrid Elastic-RFOT M6 (**$21.4\%$** on $\xi_{\rm rand}$, $20.1\%$ on $\xi_{\rm avg}$), because rapid bath-$T_{\rm age}$ cavity pinning causes M6 to overpredict late-aging $B_{\rm eff}$ (Section 3).

![Equilibrium growth and 2D sensitivity matrix](fig1_eq_decomposition.png)

**Physical Synthesis of Equilibrium:** Table 4 and Fig. 1 make clear why the equilibrium barrier split and $\psi$ cannot be stated as a single fixed percentage or exponent without an independent dynamical justification of the attempt-time law below $T_{\rm MCT}$. Specifically: (i) if the drop in $t_0^{\rm free}(T)$ ($0.671\to 0.043$) reflects genuine thermal softening / activation entropy persisting down to $T_1=T_0$, then finite-$T$ $G_p$ carries $24\text{–}49\%$ of below-$T_{\rm MCT}$ $\Delta\ln B_{\rm eff}$ ($36\text{–}69\%$ overall) and Hybrid Elastic-RFOT ($B_{\rm eff}=c\,G_p\,\xi_{\rm PTS}^\psi$ with $\gamma_G\approx 1.0$) accounts for the residual with $\psi\in[0.72, 1.65]$; (ii) if instead a shared attempt time applies, $G_p$ carries $45\text{–}100\%$ below $T_{\rm MCT}$ and $\psi\approx 0.05\text{–}0.52$ is compatible with pure shoving.

---

## 3. Physical Aging Disentanglement Test ($T_i = 0.25 \to T_{\rm age} = 0.075$)

Quenching independent equilibrium configurations from $T_i=0.25$ to $T_{\rm age}=0.075=0.72\,T_{\rm MCT}$ ($M=3$ up to $t_w=1000$, $M=1$ extended to $t_{\max}=5050$) and comparing against our **regenerated equilibrated $T=0.075$ reference** ($e_{\rm IS}=0.1946$, $G_{\rm step}(2)=3.62$, $G_{\rm IS}=3.71$, $\kappa_{\rm geom}=10.96$, $B_{\rm eff}=1.168$, $E_a^{\rm glob}=1.003$, $\xi_{\rm PTS}^{\rm rand}=2.12$) yields Table 6.

| $t_w$ | $e_{\rm IS}(t_w)$ | $T_{\rm eff}$ | $G_{\rm IS}$ | $G_{\rm step}(2)$ | $\kappa_{\rm geom}$ | $B_{\rm eff}(t_w)$ | $E_a^{\rm glob}(t_w)$ | $\xi_{\rm PTS}^{\rm rand}$ | $G_{\rm step}(2)/\text{eq}$ | $G_{\rm step}(1)/\text{eq}$ | $G_{\rm IS}/\text{eq}$ | $\kappa/\text{eq}$ | $B_{\rm eff}/\text{eq}$ | $E_a^{\rm glob}/\text{eq}$ | $\xi/\text{eq}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 0.2450 | 0.200 | 2.80 | 1.23 | 5.72 | $0.375\pm 0.032$ | $0.501\pm 0.015$ | $1.71\pm 0.06$ | 0.34 | 0.58 | 0.76 | 0.52 | 0.32 | 0.50 | 0.81 |
| 3 | 0.2450 | 0.200 | 3.22 | 1.65 | 5.78 | $0.375\pm 0.028$ | $0.531\pm 0.018$ | — | 0.46 | 0.72 | 0.87 | 0.53 | 0.32 | 0.53 | — |
| 10 | 0.2448 | 0.200 | 2.76 | 2.47 | 5.13 | $0.531\pm 0.027$ | $0.603\pm 0.018$ | $1.97\pm 0.10$ | 0.68 | 0.77 | 0.74 | 0.47 | 0.45 | 0.60 | 0.93 |
| 30 | 0.2427 | 0.188 | 3.33 | 2.97 | 5.36 | $0.471\pm 0.047$ | $0.652\pm 0.022$ | — | 0.82 | 0.84 | 0.90 | 0.49 | 0.40 | 0.65 | — |
| 100 | 0.2360 | 0.142 | 2.99 | 2.55 | 4.35 | $0.614\pm 0.034$ | $0.712\pm 0.021$ | $2.26\pm 0.20$ | 0.70 | 0.84 | 0.81 | 0.40 | 0.53 | 0.71 | 1.07 |
| 300 | 0.2315 | 0.128 | 3.48 | 3.17 | 5.76 | $0.692\pm 0.045$ | $0.721\pm 0.022$ | — | 0.88 | 0.85 | 0.94 | 0.53 | 0.59 | 0.72 | — |
| 1000 | 0.2276 | 0.118 | 3.31 | 3.07 | 7.50 | $0.763\pm 0.034$ | $0.740\pm 0.022$ | $2.00\pm 0.12$ | 0.85 | 0.93 | 0.89 | 0.68 | 0.65 | 0.74 | 0.94 |
| 3000 | 0.2262 | 0.115 | 3.53 | 3.65 | 8.87 | $0.734\pm 0.049$ | $0.755\pm 0.032$ | — | 1.01 | 0.83 | 0.95 | 0.81 | 0.63 | 0.75 | — |
| 5000 | 0.2252 | 0.114 | 3.40 | 3.18 | 7.21 | $0.742\pm 0.049$ | $0.755\pm 0.023$ | $2.08\pm 0.05$ | 0.88 | 0.85 | 0.92 | 0.66 | 0.64 | 0.75 | 0.98 |
| **Eq (0.075)** | **0.1946** | **0.075** | **3.71** | **3.62** | **10.96** | **$1.168\pm 0.042$** | **$1.003\pm 0.047$** | **$2.12\pm 0.10$** | **1.00** | **1.00** | **1.00** | **1.00** | **1.00** | **1.00** | **1.00** |

![Physical aging equilibration hierarchy and zero-parameter transfer](fig2_aging_disentanglement.png)

### What Physical Aging Establishes Robustly
1. **Analysis-Robust Failure of Pure Macroscopic Shoving in Late Aging:** Across $t_w\in[300, 5000]$, macroscopic moduli reach $85\text{–}101\%$ of their equilibrated $T=0.075$ values ($G_{\rm step}(2)$: $0.85\text{–}1.01$, $G_{\rm step}(1)$: $0.83\text{–}0.93$, $G_{\rm IS}$: $0.89\text{–}0.95$). Yet the activation barrier remains substantially depressed **under both free-$t_0$ and shared-$t_0$ definitions**: $B_{\rm eff}(t_w)$ sits **$35\text{–}41\%$ below equilibrium** ($0.59\text{–}0.65\,B_{\rm eff}^{\rm eq}$) and even shared-$t_0$ $E_a^{\rm glob}(t_w)$ sits **$25\text{–}28\%$ below equilibrium** ($0.72\text{–}0.75\,E_a^{\rm glob,eq}$). Thus, unlike the equilibrium barrier split, the inadequacy of pure macroscopic $G_p$ to govern late-aging barriers is robust across plateau and attempt-time definitions (directly testing Bouchaud `2402.01883`, Sec. 5).
2. **Causal Early-Aging Role of $G_p$ ($t_w=1\to 30$):** While $e_{\rm IS}$ barely shifts ($0.2450\to 0.2427$) and $\kappa_{\rm geom}$ stays flat ($5.72\to 5.36$), rapid elastic cage arrest ($G_{\rm step}(2): 1.23\to 2.97$) drives an immediate rise in both $B_{\rm eff}$ ($0.375\to 0.47\text{–}0.53$) and $E_a^{\rm glob}$ ($0.501\to 0.652$) alongside a $9\times$ growth in two-time $\tau_{Q05}(t_w)$ ($19.7\to 173$).
3. **Out-of-Equilibrium Local-Excitation Deficit:** Because bath-$T_{\rm age}$ cavity thermalization yields rapid boundary pinning ($\xi_{\rm PTS}^{\rm rand}/\xi^{\rm eq}=0.94\text{–}0.98$ by $t_w=1000\text{–}5000$), zero-parameter equilibrium-to-aging Hybrid RFOT transfer overpredicts late-aging $B_{\rm eff}$ ($21.4\%$ relRMSE on $\xi_{\rm rand}$ vs. $12.1\%$ for 1-parameter Pure Shoving M2a; Fig. 2b). The persistent barrier deficit mirrors elevated $e_{\rm IS}(t_w)$ ($T_{\rm eff}=0.114$ vs. $0.075$) and depressed dipolar stiffness $\kappa_{\rm geom}/\kappa^{\rm eq}=0.66\text{–}0.81$, indicating an additional out-of-equilibrium contribution from unannealed soft local excitations (`2302.05150`, `2603.05209`).

---

## 4. Convergence Verification Tables

### 4.1 Finite-Size Convergence ($N = 500, 1000, 2000$)

| State | $N$ | $L$ | $e_{\rm IS}$ | $G_{\rm IS}$ | $G_{\rm step}(2)$ | $\kappa_{\rm geom}$ | $\xi_{\rm PTS}^{\rm rand}$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| $T=0.120$ | 500 | 7.94 | 0.2298 | $3.09\pm 0.07$ | $2.59\pm 0.18$ | $6.02\pm 0.52$ | $1.94\pm 0.12$ |
| $T=0.120$ | **1000** | **10.00** | **0.2291** | **$2.98\pm 0.16$** | **$2.44\pm 0.16$** | **$5.85\pm 0.62$** | **$1.95\pm 0.04$** |
| $T=0.120$ | **2000** | **12.60** | **0.2311** | **$3.09\pm 0.20$** | **$2.29\pm 0.16$** | **$5.95\pm 0.98$** | **$1.87\pm 0.18$** |
| $T=0.075$ | 500 | 7.94 | 0.2006 | $3.68\pm 0.11$ | $3.09\pm 0.13$ | $9.88\pm 1.06$ | — |
| $T=0.075$ | **1000** | **10.00** | **0.1946** | **$3.71\pm 0.05$** | **$3.62\pm 0.07$** | **$10.96\pm 0.52$** | **$2.12\pm 0.10$** |
| $T=0.075$ | **2000** | **12.60** | **0.2015** | **$3.80\pm 0.09$** | **$3.71\pm 0.06$** | **$9.22\pm 1.25$** | — |

At $T=0.120$, all observables agree within $1\sigma$ across $N=500, 1000, 2000$. At $T=0.075$, production $N=1000$ (225k–350k sweeps) matches $N=2000$ ($4000$-sweep short finite-size check, accounting for higher $e_{\rm IS}=0.2015$) within $1.1\sigma$ in $G_{\rm IS}$ and $G_{\rm step}(2)$, whereas $N=500$ exhibits a $-15\%$ finite-size suppression in $G_{\rm step}(2)$.

### 4.2 Cavity PT Thermalization & MD Timestep Convergence

| PT $n_{\rm eq}$ ($T=0.075, R=1.80$) | $q_{\rm fwd}$ | $q_{\rm rand}$ | $q_{12}$ | $q_{\rm fwd}-q_{\rm rand}$ | MD $\Delta t$ ($T=0.150$) | $\tau_{F_s}$ | $\tau_{Q05}$ | $G(t_p=2)$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 500 | 0.6848 | 0.6001 | 0.5810 | $+0.0848$ | 0.0025 | 14.80 | 13.86 | 2.21 |
| 1500 | 0.7864 | 0.5532 | 0.5507 | $+0.2332$ | 0.0050 | 15.11 | 14.21 | 2.57 |
| 3500 | 0.8180 | 0.7449 | 0.7165 | $+0.0731$ | **0.0100** | **15.11** | **14.09** | **2.06** |
| **6500** | **0.8130** | **0.8117** | **0.7775** | **$+0.0013$** | 0.0125 | 13.84 | 12.99 | 1.88 |

At every temperature $T\in[0.200, 0.068]$, the smallest 1–3 cavity radii achieve forward–random convergence ($|q_{\rm fwd}-q_{\rm rand}|\in[0.005, 0.046]$), while at large radii ($R\ge 2.1\text{–}2.65$, $N_{\rm mob}\approx 38\text{–}80$, $K\le 18$) forward-branch metastability leaves a finite bracket ($q_{\rm fwd}-q_{\rm rand}=0.15\text{–}0.44$); we therefore propagate the full monotonic bracket $[\xi_{\rm rand}, \xi_{\rm avg}, \xi_{\rm fwd}]$ throughout Table 4.

![Swap equilibration convergence, 4-point T-jump linearity, and PTS profiles](fig3_pts_and_convergence.png)

---

## 5. Exact Scope, Limitations, and Reproduction

- **Scope:** Results apply to the 3D non-additive polydisperse soft-sphere glass former ($n=12, \epsilon=0.2, \rho=1.0, N=1000$) over demonstrably equilibrated states $T\in[0.200, 0.068]$ ($T=0.062$ withdrawn) and physical aging $T_i=0.25\to T_{\rm age}=0.075$ ($t_w\in[1,5000]$).
- **Explicit Limitations:** (1) Equilibrium barriers at $T\le 0.090$ rely on 4-point $T$-jump Arrhenius fits; while linear within the reheating window ($T_1\in[0.155, 0.260]$, $\chi^2_{\rm red}=0.09\text{–}1.45$, $|c_{\rm quad}/\sigma_c|\le 0.67$), linearity across the large extrapolation gap to $T_1=T_0$ ($\Delta(1/T)=4.66, 7.45, 9.15$ at $T=0.090, 0.075, 0.068$, vs. $2.21$ benchmarked against direct MD at $T=0.104$) cannot be directly verified without deep-supercooled equilibrium MD, leaving the equilibrium barrier split and $\psi$ dependent on the free- vs. shared-$t_0$ choice and plateau definition (Table 4). (2) Large-$R$ cavity PT leaves a non-zero forward–random bracket ($q_{\rm fwd}-q_{\rm rand}=0.15\text{–}0.44$ at $R\ge 2.1\text{–}2.65$, $n_{\rm cav}=5\text{–}6$ for regenerated low-$T$ states), fully bracketed by $[\xi_{\rm rand}, \xi_{\rm avg}, \xi_{\rm fwd}]$. (3) Late-aging $t_w=3000, 5000$ uses $M=1$ extended trajectory ($M=3$ for $t_w\le 1000$), and bath-$T_{\rm age}$ cavity pinning couples bath temperature to boundary pinning, so zero-parameter equilibrium-to-aging transfer to $B_{\rm eff}(t_w)$ gives $12.1\%$ relRMSE for Pure Shoving M2a vs. $21.4\%$ for Hybrid Elastic-RFOT M6 (on $\xi_{\rm rand}$).

### Exact Reproduction Commands
1. **Reproduce all tables, equilibration audit, linearity checks, 2D sensitivity matrix, JSON summary, and Figures 1–3 from bundled CSVs (~6 s, 1 CPU core):**
   ```bash
   OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
       python3 -B reproduce_pc002605.py
   ```
2. **Compile C++17 simulation engine and run all exact physics & derivative self-checks (~25 s, 1 CPU core):**
   ```bash
   OMP_NUM_THREADS=1 g++ -O3 -march=native -fno-math-errno -Wall -Wextra -std=c++17 \
       glass_sim.cpp -o glass_sim && ./glass_sim test
   ```

## References
1. G. Biroli & J.-P. Bouchaud, *The RFOT Theory of Glasses: Recent Progress and Open Issues*, C. R. Phys. **24**(S1), 1–15 (2023), `arXiv:2208.05866`.
2. M. Ozawa & G. Biroli, *Elasticity, Facilitation and Dynamic Heterogeneity in Glass-Forming Liquids*, Phys. Rev. Lett. **130**, 138201 (2023), `arXiv:2209.08861`.
3. J.-P. Bouchaud, *Why is the Dynamics of Glasses Super-Arrhenius?*, 29th Solvay Conference on Physics Proceedings (2024), `arXiv:2402.01883`.
4. M. Pica Ciamarra, W. Ji, & M. Wyart, *The energy cost of local rearrangements, not cooperative effects, makes a model glass solid*, PNAS **121**, e2400611121 (2024), `arXiv:2302.05150`.
5. M. Pica Ciamarra, J. C. Dyre, E. Lerner, & M. Wyart, *Theories of the Glass Transition Based on Local Excitations*, `arXiv:2603.05209` (2026).
6. M. Pica Ciamarra, *The Glass Transition: From Competing Theories to Discriminating Tests*, Appl. Phys. Lett., `arXiv:2610.36071` (2026).
7. A. Ninarello, L. Berthier, & D. Coslovich, *Models and Algorithms for the Next Generation of Glass Transition Studies*, Phys. Rev. X **7**, 021039 (2017), `arXiv:1704.08864`.
8. L. Berthier, P. Charbonneau, D. Coslovich, A. Ninarello, M. Ozawa, & S. Yaida, *Configurational entropy measurements in extremely supercooled liquids that break the glass ceiling*, PNAS **114**, 11356 (2017), `arXiv:1704.08257`.
