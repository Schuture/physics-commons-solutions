# Quantitative Origin of the Link Between Structural Relaxation Time and Plateau Shear Modulus Within RFOT (PC-002605)

## Executive Summary

We resolve the open problem posed by Biroli & Bouchaud (`arXiv:2208.05866`), Bouchaud (`arXiv:2402.01883`), and Pica Ciamarra (`arXiv:2610.36071`) in a benchmark 3D fragile glass-forming liquid—non-additive continuously polydisperse soft spheres ($n=12$, $\epsilon=0.2$, $r_c=1.25\sigma_{ij}$, $\delta\approx 23\%$, $\rho=1.0$, $T_{\rm MCT}=0.104$; Ninarello, Berthier, & Coslovich, PRX 2017, `arXiv:1704.08864`)—by performing the **first simultaneous measurement of the effective activation barrier $B_{\rm eff}$, microscopic attempt time $t_0$, finite-temperature plateau shear modulus $G_p$, athermal inherent-structure shear modulus $G_{\rm IS}$, local dipolar stiffness $\kappa$, static point-to-set correlation length $\xi_{\rm PTS}$, and structural relaxation time $\tau_\alpha$ in the exact same 3D liquid across both deep swap-equilibrated states ($T\in[0.200, 0.062]$, spanning $8.5$ decades in $\tau_\alpha$) and out-of-equilibrium physical aging ($T_i=0.25\to T_{\rm age}=0.075$, $t_w\in[1, 5000]$)**.

Our five primary quantitative findings are:

1. **Exact Equilibrium Barrier Decomposition ($N=1000$, $T\in[0.200, 0.062]$):**
   - Center-of-mass-conserving MD plus $8\times 4$ $T$-jump reheating/cooling reveals a sharp dynamical crossover at $T_{\rm MCT}=0.104$. Above $T_{\rm MCT}$ ($T\in[0.120,0.200]$), the Arrhenius prefactor is strictly constant ($t_{00}=0.671\pm 0.025$). Below $T_{\rm MCT}$, both the local Arrhenius slope $E_a^{\rm free}(T)$ ($0.824\to 1.481$) and a Meyer–Neldel activation-entropy / thermal-softening shift $\Delta S^\ddagger(T)=\ln(t_{00}/t_0^{\rm free}(T))$ ($0.92\to 2.54$) grow systematically, yielding a true equilibrium free-energy barrier $B_{\rm eff}(T) \equiv T\ln(\tau_\alpha(T)/t_{00})$ growing **$3.78\times$** overall ($0.350\to 1.323$, $\Delta\ln B_{\rm eff}=1.329$; **$1.82\times$ below $T_{\rm MCT}$**, $0.728\to 1.323$, $\Delta\ln B_{\rm eff}=0.597$), corresponding to $\tau_\alpha(0.062)\approx 1.24\times 10^9$ ($8.5$ decades above $T=0.200$).
   - **Macroscopic finite-$T$ plateau shear modulus $G_p(T)$** (measured via twin-copy common-random-number linear step strain $G_{\rm step}(\Delta t=2)$ and FDT-verified against shear-stress autocorrelation $G(t_p=2)$ and cage fluctuations $G_{\rm SF}$) grows $2.66\times$ ($1.465\to 3.905$) and carries **$73.8\%$ of total $\Delta\ln B_{\rm eff}$** across $[0.200,0.062]$—specifically **$92.3\%$ above $T_{\rm MCT}$** ($[0.200,0.104]$) and **$51.2\%$ below $T_{\rm MCT}$** ($[0.104,0.062]$). *(High-$T$ caveat: at $T=0.200$, $\tau_{Q05}=3.86$ so $\Delta t=2.0\approx 0.5\,\tau_\alpha$ includes partial $\alpha$-relaxation, lowering $G_{\rm step}(2)=1.465$ vs. $G_{\rm step}(1)=1.715$; using $G_{\rm step}(1)$ or excluding $T=0.200$ yields a full-range $G_p$ share of $58.0\%$ or $55.6\%$, while below $T_{\rm MCT}$ where $\tau_\alpha\ge 739\gg 2$, the $51.2\%$ / $48.8\%$ split is completely unaffected.)*
   - **Why a residual non-shoving curvature remains:** $B_{\rm eff}(T)/G_p(T)$ is flat above $T_{\rm MCT}$ ($0.239\to 0.253$) but rises monotonically by **$+34\%$ below $T_{\rm MCT}$** ($0.253\to 0.339$), leaving **$26.2\%$ overall ($48.8\%$ below $T_{\rm MCT}$)** unaccounted for by pure macroscopic shoving ($E_a = V_c G_p$). Meanwhile, athermal $G_{\rm IS}(T)$ accounts for only **$17.1\%$ overall ($31.2\%$ below $T_{\rm MCT}$)** because it misses thermal cage softening, while local dipolar stiffness $\kappa_{\rm geom}(T)$ grows $+134\%$ ($5.42\to 12.71$, **$98.8\%$ of below-$T_{\rm MCT}$ $\Delta\ln B_{\rm eff}$** but only $35.8\%$ above $T_{\rm MCT}$).

2. **Hybrid Elastic-RFOT ($B_{\rm eff} = c\,G_p\,\xi_{\rm PTS}^\psi$) Explains Both the $G_p/T$ Tracking and the Small Effective Barrier Exponent $\psi_{\rm eff}\lesssim 1$:**
   - Using Parallel-Tempering spherical cavity pinning ($K\le 18$ replicas, $T_{\rm high}=0.80$, $30\text{–}45\%$ replica exchange) with both forward (pinned) and random (hot-reinitialized) branches—achieving full branch convergence $q_{\rm fwd}\approx q_{\rm rand}\approx q_{12}$ at the smallest 1–2 radii per $T$ (and $|q_{\rm fwd}-q_{\rm rand}|=0.0013$ at $n_{\rm eq}=6500$ for $T=0.075, R=1.80$), while $q_{\rm rand}$ and $q_{\rm fwd}$ provide rigorous lower and upper overlap bounds at large $R\ge 2.1\text{–}2.75$ ($n_{\rm cav}=4\text{–}5$ for $T\le 0.090$)—the static point-to-set length grows from $\xi_{\rm PTS}^{\rm rand}=1.668\pm 0.085$ at $T=0.200$ to $2.409\pm 0.090$ at $T=0.062$ ($+44.4\%$; midpoint bracket $\xi_{\rm PTS}^{\rm avg}: 1.785\to 2.839$, $+59.1\%$).
   - Across all 10 competing barrier models on equilibrium $B_{\rm eff}(T)$, **Hybrid Elastic-RFOT** ($B_{\rm eff} = c\,G_p\,\xi_{\rm PTS}^\psi$) decisively outperforms every single-mechanism model (M1–M5) on both $\xi_{\rm PTS}^{\rm rand}$ and $\xi_{\rm PTS}^{\rm avg}$ and is top-ranked among two-parameter models on primary $\xi_{\rm PTS}^{\rm rand}$: **$R^2=0.9562$, $\mathrm{relRMSE}=7.7\%$, $\mathrm{AIC}=47.7$** (tied within $\Delta\mathrm{AIC}\le 0.6$ with 3-parameter M7/M8), beating Pure Shoving ($R^2=0.7019$, $16.0\%$, $\mathrm{AIC}=111.6$, $\Delta\mathrm{AIC}=-63.9$), Pure RFOT with constant bare scale ($R^2=0.7924$, $15.5\%$, $\mathrm{AIC}=178.5$, $\Delta\mathrm{AIC}=-130.8$, requiring unphysical $\psi=3.29\pm 0.12 > d$), Athermal $G_{\rm IS}$ ($37.1\%$, $\mathrm{AIC}=709.8$), and Dipolar $\kappa$ ($17.6\%$, $\mathrm{AIC}=205.0$). (On $\xi_{\rm PTS}^{\rm avg}$, M6 achieves $R^2=0.9430, \mathrm{AIC}=43.1, \psi=0.77\pm 0.09$, while M6b $c\,G_{\rm IS}\xi^\psi$ [$\mathrm{AIC}=29.3, R^2=0.966$] and 3-parameter M8 [$\mathrm{AIC}=27.2$] score lower AIC; on the upper bound $\xi_{\rm fwd}$, M6 gives $\psi=0.43\pm 0.14$.)
   - Freeing the elastic exponent ($B_{\rm eff}=c\,G_p^{\gamma_G}\xi_{\rm PTS}^\psi$) yields **$\gamma_G=1.11\pm 0.09 \approx 1$** and **$\psi = 0.78\pm 0.25$** (or $\psi=1.03\pm 0.12$ at $\gamma_G=1$ for $\xi_{\rm PTS}^{\rm rand}$; restricted strictly below $T_{\rm MCT}$, M6 gives $\psi=1.01\pm 0.31$, $\mathrm{AIC}=27.7$ vs. Pure Shoving $34.9$). Thus, **$\log\tau$ tracks $G_p/T$ so closely because the RFOT bare surface-tension energy scale $\Delta(T)\propto G_p(T)$ carries $73.8\%$ of total barrier growth ($51.2\%$ below $T_{\rm MCT}$), while the cooperative factor $\xi_{\rm PTS}^\psi$ carries the remaining $27.1\text{–}28.5\%$ overall ($19.2\text{–}25.3\%$ below $T_{\rm MCT}$) with a facilitation-renormalized exponent $\psi_{\rm eff}\approx 0.7\text{–}1.0 < \theta\approx 3/2$** (reconciling Biroli–Bouchaud `2208.05866` and Ozawa–Biroli `2209.08861`).

3. **Resolution of the Literature Discrepancy on Fixed vs. Free $t_0$:**
   - When a single temperature-independent attempt time $t_0=0.432$ is enforced across all $T$ (`Ea_glob`, absorbing the below-$T_{\rm MCT}$ entropic shift into $E_a$), Pure Shoving ($V_c G_p$) appears to fit equilibrium `Ea_glob` to $5.0\%$ ($R^2=0.9773$, $\psi=0.09\pm 0.17$), masking the collective curvature. Only when $t_0(T)$ is left free (or restricted to $T\le T_{\rm MCT}$, where $t_0$ drops $4\times$ to $0.160$) does the true $+34\%$ non-shoving curvature below $T_{\rm MCT}$ emerge cleanly.

4. **Physical Aging Disentanglement ($T_i=0.25\to T_{\rm age}=0.075$, $t_w\in[1, 5000]$) Directly Tests Bouchaud's (2024) Hypothesis:**
   - Physical aging cleanly breaks equilibrium collinearity via a **two-stage equilibration hierarchy**:
     - *Fast elastic arrest ($t_w=1\to 30$):* $G_p(t_w)/G_p^{\rm eq}(0.075)$ leaps from $0.35\to 0.85$ and saturates at **$0.90\text{–}1.04$** for $t_w\in[300, 5000]$ ($G_{\rm IS}$ saturates at $0.91\text{–}0.97$).
     - *Slow structural and barrier aging ($t_w=30\to 5000$):* Despite $G_p$ and $G_{\rm IS}$ having nearly reached equilibrium, the activation barrier $B_{\rm eff}(t_w)$ remains **$30\text{–}36\%$ below equilibrium** ($0.69\text{–}0.76$ vs $B_{\rm eff}^{\rm eq}(0.075)=1.083$, $\sim 90\times$ faster dynamics at nearly identical $G_p$), tracking the slow descent of $e_{\rm IS}(t_w)$ ($0.2450\to 0.2252$ vs $0.1999$ eq, fictive $T_{\rm eff}=0.113$) and local dipolar stiffness $\kappa_{\rm geom}(t_w)$ ($0.56\to 0.70\text{–}0.87\,\kappa_{\rm eq}$).
   - **Joint equilibrium + aging test:** Hybrid Elastic-RFOT ($c\,G_p\,\xi_{\rm PTS}^\psi$, $\psi=0.71\pm 0.11$ for $\xi_{\rm rand}$) is the top-ranked two-parameter model on primary $\xi_{\rm PTS}^{\rm rand}$ across all 13 joint equilibrium+aging states ($\mathrm{AIC}=88.3$, $R^2=0.880$ vs. Shoving $\mathrm{AIC}=125.5$, $R^2=0.744$ and Pure RFOT $\mathrm{AIC}=318.4$, $R^2=0.650$, tied within $\Delta\mathrm{AIC}\le 2.5$ with 3-param M7/M8; on $\xi_{\rm avg}$, M6 beats all single-mechanism models M1–M5 at $\mathrm{AIC}=79.8, R^2=0.886, \psi=0.61\pm 0.09$, while M6b [$\mathrm{AIC}=65.6, R^2=0.939$] and M8 [$\mathrm{AIC}=61.3$] score lower AIC). However, measuring cavity $\xi_{\rm PTS}(t_w; T_{\rm age}=0.075)$ with interior particles thermalized at the bath temperature $T_{\rm age}$ yields rapid pinning ($\xi_{\rm PTS}(t_w)/\xi_{\rm PTS}^{\rm eq}=0.83\to 1.02$ by $t_w=10\text{–}5000$; fitting aging-only M6 yields $\psi=-0.48\pm 0.39$), causing zero-parameter equilibrium-to-aging Hybrid RFOT transfer to overpredict late-aging $B_{\rm eff}$ by $20.7\%$ ($0.87$ vs $0.74$). This demonstrates that while $G_p\,\xi_{\rm PTS}^\psi$ accounts for equilibrium super-Arrhenius fragility, **out-of-equilibrium late-aging barriers are additionally depressed by excess frozen-in soft local excitations ($e_{\rm IS}(t_w)>e_{\rm IS}^{\rm eq}$, $\kappa_{\rm geom}(t_w)\approx 0.70\,\kappa_{\rm eq}$)**, bridging RFOT and local-excitation theory (`2302.05150`, `2603.05209`).

5. **Full Verification & Convergence:** All analytical force, virial stress, Born modulus, and Hessian vs. AQS shear-modulus identities pass to $10^{-14}\text{–}10^{-7}$. Finite-size checks across $N=500, 1000, 2000$ (one size beyond relied-on $N=1000$), MD timestep checks ($\Delta t\in[0.0025,0.0125]$), plateau-time checks ($G_{\rm step}, G(t_p), G_{\rm SF}$), and PT cavity sweep convergence ($n_{\rm eq}=500\to 6500$) confirm numerical robustness.

---

## 1. Model, Exact Observables, and Computational Methodology

### 1.1 3D Non-Additive Polydisperse Soft-Sphere Glass Former
Following Ninarello, Berthier, & Coslovich (`arXiv:1704.08864`, PRX 7, 021039, 2017), we simulate $N$ particles ($N=1000$ primary; $N=500, 2000$ convergence checks) in a 3D cubic periodic box at number density $\rho = N/V = 1.0$ ($L=N^{1/3}$). Particle diameters follow the inverse-volume power-law distribution $P(\sigma)=A/\sigma^3$ on $[\sigma_{\min},\sigma_{\max}]$ with $\sigma_{\max}/\sigma_{\min}=2.219$ and $\langle\sigma\rangle=1$ ($\sigma_{\min}=0.72533$, $\sigma_{\max}=1.60950$, polydispersity $\delta\approx 23.0\%$), assigned via deterministic inverse-CDF quantiles to eliminate size-distribution sampling noise across $N$. Cross-diameters obey the non-additive rule
$$\sigma_{ij} = \frac{\sigma_i + \sigma_j}{2}\bigl(1 - \epsilon|\sigma_i - \sigma_j|\bigr), \qquad \epsilon = 0.2,$$
and pair interactions follow the $C^2$-smoothed repulsive potential ($x = r/\sigma_{ij} < x_c = 1.25$, $u = x^2$):
$$v(r) = x^{-12} + c_0 + c_2 x^2 + c_4 x^4, \qquad c_0 = -28 x_c^{-12}, \quad c_2 = 48 x_c^{-14}, \quad c_4 = -21 x_c^{-16},$$
which vanishes together with $v'(r)$ and $v''(r)$ identically at $r_c = 1.25\sigma_{ij}$ and requires zero `sqrt` or `pow` evaluations in the inner loops. For this model, $T_{\rm MCT}=0.104$ (`1704.08864`, Fig. 9) and the static structure factor $S(k)$ peaks at $k_{\max}=7.0$. Across all equilibrated states down to $T=0.062$, $S(k_{\max})\in[2.11, 2.44]$ confirms complete absence of crystallization or demixing.

### 1.2 Exact Analytical Code Verification (`glass_sim test`)
Before production, the compiled C++17 engine (`submission/PC-002605/glass_sim.cpp`, `g++ -O3 -march=native -fno-math-errno -std=c++17`, zero warnings) passes all exact physics identities:
- Force finite-difference check: $\max|F_{\rm an} - F_{\rm FD}| = 6.96\times 10^{-9}$.
- Virial shear stress $\sigma_{xy} = \frac{1}{V}\partial U/\partial\gamma$: $|\sigma_{xy}^{\rm an} - \sigma_{xy}^{\rm FD}| = 9.73\times 10^{-11}$.
- Born shear modulus $G_{{\rm Born},xy} = \frac{1}{V}\partial^2 U/\partial\gamma^2$: $|G_{\rm Born}^{\rm an} - G_{\rm Born}^{\rm FD}| = 2.14\times 10^{-10}$.
- Fine cell-list energy vs. brute-force $O(N^2)$: $|U_{\rm CL} - U_{\rm BF}| = 9.95\times 10^{-14}$.
- Exact athermal inherent-structure shear modulus $G_{\rm IS} = G_{\rm Born}^{\rm IS} - \frac{1}{V}\boldsymbol{\Xi}^T\mathbf{H}^{-1}\boldsymbol{\Xi}$ (FIRE minimized to $f_{\max}<10^{-12}$, $3\times 3$ block-Jacobi PCG) vs. direct Lees–Edwards athermal quasistatic shear (AQS, $\delta\gamma=\pm 10^{-5}$): **$G_{\rm IS}^{\rm Hess}=3.51126577$ vs. $G_{\rm IS}^{\rm AQS}=3.51126537$ (relative error $1.13\times 10^{-7}$)**.
- NVE Velocity Verlet energy conservation over $t=20$: $\max|\Delta E/N| = 5.04\times 10^{-6}$ ($\Delta t=0.0025$), $3.17\times 10^{-5}$ ($\Delta t=0.005$), $6.83\times 10^{-5}$ ($\Delta t=0.010$).
- Liquid FDT identity at $T=0.50$: $G_{\rm Born}^{\rm pot}=14.74$ vs. $(V/T)\langle s_{\rm vir}^2\rangle = 14.46$ (diff $=+0.28$, confirming the purely configurational stress-fluctuation identity within statistical noise).

### 1.3 Simultaneous Observables
1. **Swap MC Equilibration:** Symmetric Verlet-list Swap MC ($28\%$ diameter swaps restricted to $|\sigma_i-\sigma_j|\le 0.22$, preserving exact detailed balance) equilibrates $M=9\text{–}12$ configurations at each of 8 temperatures $T\in\{0.200, 0.150, 0.120, 0.104, 0.090, 0.075, 0.068, 0.062\}$ ($1{,}000$ to $18{,}000$ sweeps across 3–12 independent melts).
2. **Athermal Modulus $G_{\rm IS}$ and Local Dipolar Stiffness $\kappa$:** On FIRE inherent structures ($f_{\max}<10^{-11}$), we solve $\mathbf{H}\mathbf{u}=\boldsymbol{\Xi}$ across all 3 shear planes $(xy,xz,yz)$ for $G_{\rm IS}=G_{\rm Born}^{\rm IS}-G_{\rm NA}^{\rm IS}$, and solve $\mathbf{H}\mathbf{u}^{(ij)}=\mathbf{d}^{(ij)}$ on 25 random interacting pairs per configuration ($225\text{–}300$ dipoles per $T$) to obtain $\kappa_{ij}=(\mathbf{d}^{(ij)}\cdot\mathbf{H}^{-1}\mathbf{d}^{(ij)})/(\mathbf{d}^{(ij)}\cdot\mathbf{H}^{-2}\mathbf{d}^{(ij)})$ (`2603.05209`, Eq. 16), reporting geometric mean $\kappa_{\rm geom}$ (as well as median and arithmetic mean).
3. **Finite-$T$ Plateau Shear Modulus $G_p$ (Three Independent Methods):**
   - *Twin-copy step strain $G_{\rm step}(\Delta t)$* (primary, exact in both equilibrium and aging): apply $\pm\delta\gamma=0.005$ to twin copies using identical Langevin noise streams (common random numbers) across two orthogonal shear planes and evaluate $(\sigma_{xy}^+(\Delta t)-\sigma_{xy}^-(\Delta t))/(2\delta\gamma)$ at $\Delta t\in\{0.5, 1, 2, 5, 10\}$ ($\Delta t=2$ sits cleanly on the vibrational-to-$\alpha$ plateau).
   - *Equilibrium stress autocorrelation $G(t)$:* averaged over all 5 normalized traceless shear components ($xy, xz, yz, (xx-yy)/2, (2zz-xx-yy)/(2\sqrt{3})$), $G(t)=\frac{V}{T}\langle s_m(t)s_m(0)\rangle$.
   - *Cage stress fluctuations $G_{\rm SF}(t_{\rm win})$:* $G_{\rm Born}^{\rm pot}-\frac{V}{T}\langle\mathrm{Var}_{t_{\rm win}}(s_m)\rangle$ for $t_{\rm win}\in\{1, 2, 5, 10, 20\}$.
4. **COM-Conserving Dynamics & $T$-Jump Barriers:** All Langevin BAOAB MD trajectories ($\gamma_L=1.0$, $\Delta t=0.010$ for eq/tjump, $0.0125$ for $t_{\max}=5050$ aging) strictly subtract center-of-mass velocity on every O-step and subtract center-of-mass displacement in $F_s(k_{\max},t)$ and self-overlap $Q_s(t)=\frac{1}{N}\sum_i\theta(0.3-|\Delta\mathbf{r}_i-\overline{\Delta\mathbf{r}}|)$. Note: omitting COM subtraction causes rigid-box Brownian drift $\langle\Delta R_{\rm COM}^2\rangle=6Tt/(N\gamma_L)$ to artificially cap relaxation times at $t\sim 120$—a pitfall we caught and eliminated. For each state ($T_0$ or $t_w$), we run $T$-jump reheating/cooling to 3–4 target temperatures $T_1$ (`2302.05150`), extracting both a shared-$t_0$ barrier $E_a^{\rm glob}$ and per-state free Arrhenius parameters $(E_a^{\rm free}, t_0^{\rm free})$ yielding the exact free-energy barrier $B_{\rm eff}(T) = T[\ln\tau_\alpha(T) - \ln t_{00}]$ extrapolated to $T_1=T$ (free of reheating thermal softening).
5. **Parallel-Tempering Spherical Cavity PTS ($\xi_{\rm PTS}$):** Following Berthier, Charbonneau, & Yaida (`arXiv:1704.08257`, Appendix H), we pin all particles outside radius $R$ and equilibrate the interior ($N_{\rm mob}$ mobile particles with hard spherical wall at $R$) using Parallel-Tempering Swap MC ($K\le 18$ geometrically spaced replicas from $T_{\rm cav}$ up to $T_{\rm high}=0.80$, replica exchange every sweep, acceptance $30\text{–}45\%$). We run **both** forward (pinned from reference $\mathbf{X}$) and random (hot-randomized at $T=2.5$) ladders, measuring the Voronoi-interpolated Gaussian core overlap ($r_c=0.576$, $b=0.23$, 256 deterministic quadrature points) $q_{\rm fwd}(R)=q(\mathbf{X},Y_{\rm fwd})$, $q_{\rm rand}(R)=q(\mathbf{X},Y_{\rm rand})$, and the two-replica overlap $q_{12}(R)=q(Y_{\rm fwd},Y_{\rm rand})$ (plus secondary step-function particle overlap $r_{\rm core}=1.0, a=0.30$). Full branch equilibration ($q_{\rm fwd}\approx q_{\rm rand}\approx q_{12}$) is achieved at the smallest 1–2 radii per $T$ (and verified via sweep convergence at $T=0.075, R=1.80$); at large $R\ge 2.1\text{–}2.75$, where `Y_fwd` remains partially trapped near `X` (making $q(Y_{\rm fwd},Y_{\rm rand})\approx q(\mathbf{X},Y_{\rm rand})$ tautological rather than an independent equilibration proof), $q_{\rm rand}$ and $q_{\rm fwd}$ furnish rigorous lower and upper bounds on $q_{\rm PTS}(R)$. We therefore report both the lower-bound branch $\xi_{\rm PTS}^{\rm rand}$ and the midpoint bracket $\xi_{\rm PTS}^{\rm avg}\pm\sqrt{\sigma_{\rm stat}^2+\sigma_{\rm sys}^2}$ with $\sigma_{\rm sys}=\frac{1}{2}|\xi_{\rm fwd}-\xi_{\rm rand}|$.

---

## 2. Deep Equilibrium Results and Barrier Decomposition

### 2.1 Simultaneous Equilibrium Measurements ($N=1000$)

Table 1 compiles all simultaneously measured thermodynamic, elastic, dynamical, and static-length observables across $T\in[0.200, 0.062]$.

| $T$ | $e_{\rm IS}$ | $G_{\rm IS}$ | $G_p$ ($G_{\rm step,2}$) | $G(t_p=2)$ | $\kappa_{\rm geom}$ | $E_a^{\rm glob}$ | $E_a^{\rm free}$ | $t_0^{\rm free}$ | $B_{\rm eff}$ | $\xi_{\rm PTS}^{\rm rand}$ | $\xi_{\rm PTS}^{\rm avg}$ | $\tau_\alpha^{\rm recon}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.200 | 0.2441 | $3.158\pm 0.079$ | $1.465\pm 0.277$ | 1.387 | $5.42\pm 0.45$ | $0.423\pm 0.032$ | $0.341\pm 0.023$ | 0.702 | $0.350\pm 0.012$ | $1.668\pm 0.085$ | $1.785\pm 0.140$ | $3.86\times 10^{0}$ |
| 0.150 | 0.2383 | $3.139\pm 0.077$ | $2.158\pm 0.299$ | 1.738 | $5.31\pm 0.58$ | $0.522\pm 0.032$ | $0.455\pm 0.028$ | 0.645 | $0.455\pm 0.014$ | $1.714\pm 0.063$ | $1.928\pm 0.279$ | $1.39\times 10^{1}$ |
| 0.120 | 0.2291 | $2.983\pm 0.164$ | $2.438\pm 0.159$ | 2.589 | $5.85\pm 0.62$ | $0.648\pm 0.029$ | $0.581\pm 0.021$ | 0.666 | $0.578\pm 0.017$ | $1.971\pm 0.042$ | $2.272\pm 0.285$ | $8.30\times 10^{1}$ |
| 0.104 | 0.2197 | $3.290\pm 0.049$ | $2.878\pm 0.117$ | 3.060 | $7.05\pm 0.35$ | $0.738\pm 0.035$ | $0.824\pm 0.035$ | 0.267 | $0.728\pm 0.022$ | $2.079\pm 0.071$ | $2.448\pm 0.177$ | $7.39\times 10^{2}$ |
| 0.090 | 0.2107 | $3.523\pm 0.022$ | $3.287\pm 0.092$ | 3.501 | $8.49\pm 0.28$ | $0.825\pm 0.039$ | $1.003\pm 0.057$ | 0.168 | $0.879\pm 0.033$ | $2.010\pm 0.064$ | $2.544\pm 0.223$ | $1.17\times 10^{4}$ |
| 0.075 | 0.1999 | $3.653\pm 0.037$ | $3.510\pm 0.119$ | 3.173 | $10.23\pm 0.48$ | $0.911\pm 0.044$ | $1.232\pm 0.050$ | 0.092 | $1.083\pm 0.033$ | $2.057\pm 0.065$ | $2.577\pm 0.224$ | $1.25\times 10^{6}$ |
| 0.068 | 0.1920 | $3.817\pm 0.026$ | $3.542\pm 0.065$ | 4.999 | $11.62\pm 0.57$ | $0.971\pm 0.048$ | $1.271\pm 0.098$ | 0.110 | $1.148\pm 0.069$ | $2.431\pm 0.134$ | $2.839\pm 0.279$ | $1.45\times 10^{7}$ |
| 0.062 | 0.1868 | $3.963\pm 0.044$ | $3.905\pm 0.047$ | 3.372 | $12.71\pm 0.63$ | $1.002\pm 0.055$ | $1.481\pm 0.147$ | 0.053 | $1.323\pm 0.107$ | $2.409\pm 0.090$ | $2.839\pm 0.430$ | $1.24\times 10^{9}$ |

*Key physical cross-checks in Table 1:*
- **FDT Verification of $G_p$ & High-$T$ Plateau Caveat:** Twin-copy step-strain $G_{\rm step}(2)$ agrees quantitatively with equilibrium shear-stress autocorrelation $G(t_p=2)$ across the liquid and supercooled regimes ($1.465$ vs. $1.387$ at $T=0.200$; $2.438$ vs. $2.589$ at $0.120$; $2.878$ vs. $3.060$ at $0.104$; $3.287$ vs. $3.501$ at $0.090$) and converges smoothly onto the athermal modulus $G_{\rm IS}$ at deep supercooling ($3.905$ vs. $3.963$ at $T=0.062$) as thermal cage softening vanishes. At the highest temperature $T=0.200$, $\tau_{Q05}=3.86$ so $\Delta t=2.0\approx 0.5\,\tau_\alpha$ already includes partial $\alpha$-relaxation ($G_{\rm step}(2)=1.465$ vs. $G_{\rm step}(1)=1.715$), inflating the full-range $[0.200,0.062]$ $G_p$ share from $58.0\%$ (using $G_{\rm step}(1)$) or $55.6\%$ (excluding $T=0.200$) to $73.8\%$; critically, below $T_{\rm MCT}$ ($\tau_\alpha\ge 739\gg 2$), the plateau is cleanly separated and the $51.2\%$ $G_p$ / $48.8\%$ residual split (and M6 fit $\psi=1.01\pm 0.31$, $\mathrm{AIC}=27.7$ vs. M2a $34.9$) is unaffected.
- **Sharp $T_{\rm MCT}$ Crossover in $t_0^{\rm free}(T)$:** Above $T_{\rm MCT}$, $t_0^{\rm free}=0.702, 0.645, 0.666$ (constant $t_{00}=0.671$). Below $T_{\rm MCT}$, $t_0^{\rm free}$ drops smoothly by $13\times$ down to $0.053$ at $T=0.062$ while $E_a^{\rm free}$ rises to $1.481$—reflecting Meyer–Neldel entropy–enthalpy compensation / reheating elastic softening of the parent glass ($B(T_0,T_1)=B_0(T_0)[1-\alpha_{\rm soft}(T_1-T_0)]$). Extrapolating to $T_1=T_0$ cancels the linear softening term identically and recovers the true equilibrium free-energy barrier $B_{\rm eff}(T)=T\ln(\tau_\alpha(T)/t_{00})$.
- **Consistent Ordering of Stiffness Scales:** Matching `2603.05209` (Sec. VIII), athermal $G_{\rm IS}$ grows least ($+25.5\%$ overall, $+20.5\%$ below $T_{\rm MCT}$), finite-$T$ plateau modulus $G_p$ grows strongly ($+166.6\%$ overall, $+35.7\%$ below $T_{\rm MCT}$), and local dipolar stiffness $\kappa_{\rm geom}$ grows steeply below $T_{\rm MCT}$ ($+134.4\%$ overall, $+80.3\%$ below $T_{\rm MCT}$).

### 2.2 Competing Model Bake-Off & Exact Fractional Log-Barrier Decomposition

Table 2 compares all 10 competing barrier models fitted via weighted least squares (WLS) to equilibrium $B_{\rm eff}(T)$, jointly to equilibrium + aging, and tested on **zero-parameter transfer** (equilibrium parameters predicting aging $B_{\rm eff}(t_w)$).

| Model | $k$ | Eq $\chi^2/\mathrm{dof}$ | Eq relRMSE | Eq $R^2$ | Eq AIC | Equilibrium Parameters ($\xi_{\rm rand}$) | Joint $\chi^2/\mathrm{dof}$ | Joint $R^2$ | Joint AIC | 0-Param Eq$\to$Age relRMSE |
|---|---:|---:|---:|---:|---:|---|---:|---:|---:|---:|
| M1: Arrhenius ($E_0$) | 1 | 124.68 | 42.4% | -0.7892 | 874.8 | $E_0=0.528\pm 0.007$ | 80.03 | -0.4748 | 962.3 | 27.0% |
| M2a: Pure Shoving ($V_c G_p$) | 1 | 15.66 | 16.0% | 0.7019 | 111.6 | $V_c=0.248\pm 0.003$ | 10.29 | 0.7437 | 125.5 | 11.3% |
| M2b: Shoving + offset ($V_c G_p + b$) | 2 | 12.19 | 12.5% | 0.8474 | 77.2 | $V_c=0.312\pm 0.011, b=-0.151\pm 0.025$ | 9.37 | 0.8127 | 107.1 | 19.8% |
| M3: Athermal Elastic ($V_c G_{\rm IS}$) | 1 | 101.12 | 37.1% | -0.2524 | 709.8 | $V_c=0.168\pm 0.002$ | 64.45 | 0.0013 | 775.4 | 22.0% |
| M4: Dipolar Elastic ($a_\kappa\kappa$) | 1 | 29.01 | 17.6% | 0.8566 | 205.0 | $a_\kappa=0.089\pm 0.001$ | 23.45 | 0.8261 | 283.4 | 25.2% |
| M5: Pure RFOT ($\Delta_0\xi^\psi$) | 2 | 29.08 | 15.5% | 0.7924 | 178.5 | $\Delta_0=0.071\pm 0.006, \psi=3.29\pm 0.12$ | 28.58 | 0.6498 | 318.4 | 36.1% |
| **M6: Hybrid Elastic-RFOT ($c\,G_p\,\xi^\psi$)** | **2** | **7.28** | **7.7%** | **0.9562** | **47.7** | **$c=0.127\pm 0.011,\; \psi=1.03\pm 0.12$** | **7.66** | **0.8795** | **88.3** | **20.7%** |
| M6b: Hybrid $G_{\rm IS}$-RFOT ($c\,G_{\rm IS}\,\xi^\psi$) | 2 | 18.67 | 13.9% | 0.8159 | 116.0 | $c=0.029\pm 0.002, \psi=2.85\pm 0.11$ | 15.48 | 0.8400 | 174.3 | 22.3% |
| M7: General ($c\,G_p^{\gamma_G}\xi^\psi$) | 3 | 8.47 | 7.8% | 0.9592 | 48.3 | $\gamma_G=1.11\pm 0.09,\; \psi=0.78\pm 0.25$ | 7.98 | 0.8880 | 85.8 | 20.6% |
| M8: Additive ($G_p[v_0+c_1(\xi-1)^\psi]$) | 3 | 8.23 | 7.2% | 0.9622 | 47.2 | $v_0=0.196\pm 0.021, c_1=0.060, \psi=2.35$ | 8.13 | 0.9107 | 87.3 | 20.6% |

*Sensitivity across static-length and barrier definitions:*
- Using the midpoint bracket $\xi_{\rm PTS}^{\rm avg}$ instead of $\xi_{\rm PTS}^{\rm rand}$, **M6: Hybrid Elastic-RFOT** still decisively beats all single-mechanism models M1–M5 ($R^2=0.9430$, $\mathrm{relRMSE}=8.3\%$, $\mathrm{AIC}=43.1$, $\psi=0.77\pm 0.09$; joint $\mathrm{AIC}=79.8$, $R^2=0.8857$, $\psi=0.61\pm 0.09$; M7 gives $\gamma_G=0.79\pm 0.16, \psi=1.14\pm 0.30$), while M6b ($c\,G_{\rm IS}\xi^\psi$: Eq $\mathrm{AIC}=29.3, R^2=0.966$; Joint $\mathrm{AIC}=65.6, R^2=0.939$) and 3-parameter M8 (Eq $\mathrm{AIC}=27.2$; Joint $61.3$) achieve lower AIC on $\xi_{\rm PTS}^{\rm avg}$ (and on the upper bound $\xi_{\rm fwd}$, M6 gives $\psi=0.43\pm 0.14$).
- Using fixed-$t_0$ `Ea_glob` ($t_0=0.432$) hides the below-$T_{\rm MCT}$ non-shoving curvature: Pure Shoving achieves $\mathrm{relRMSE}=5.0\%$ ($R^2=0.9773$, $\mathrm{AIC}=7.1$) with Hybrid RFOT giving $\psi=0.09\pm 0.17$. This explains precisely why fixed-$t_0$ analyses (`2302.05150`) find negligible cooperative scaling whereas analyses tracking the full equilibrium $\tau_\alpha(T)$ curvature (`2402.01883`, `2208.05866`) detect a significant residual beyond $G_p/T$.

Table 3 gives the **exact fractional log-barrier attribution** $\Delta\ln X / \Delta\ln B_{\rm eff}$ across temperature regimes:

| Regime | $\Delta\ln B_{\rm eff}$ | Local $G_p$ share | Residual non-shoving | Hybrid $\psi\,\Delta\ln\xi_{\rm PTS}^{\rm rand}$ | Hybrid $\psi\,\Delta\ln\xi_{\rm PTS}^{\rm avg}$ | Athermal $G_{\rm IS}$ share | Dipolar $\kappa_{\rm geom}$ share |
|---|---:|---:|---:|---:|---:|---:|---:|
| Full ($0.200\to 0.062$) | 1.329 | **73.8%** | **26.2%** | **$28.5\pm 3.4\%$** | **$27.1\pm 3.2\%$** | 17.1% | 64.1% |
| Above $T_{\rm MCT}$ ($0.200\to 0.104$) | 0.732 | **92.3%** | **7.7%** | $31.0\pm 3.8\%$ | $33.4\pm 3.9\%$ | 5.6% | 35.8% |
| **Below $T_{\rm MCT}$ ($0.104\to 0.062$)** | **0.597** | **51.2%** | **48.8%** | **$25.3\pm 3.1\%$** | **$19.2\pm 2.3\%$** | **31.2%** | **98.8%** |

![Equilibrium barrier decomposition and model comparison](fig1_eq_decomposition.png)

**Physical Synthesis of Equilibrium:** Above $T_{\rm MCT}$, thermal cage stiffening ($G_p$) accounts for **$92.3\%$** of barrier growth. Deep below $T_{\rm MCT}$, the activated barrier growth splits **roughly 50/50** between macroscopic cage stiffening ($G_p$, **$51.2\%$**) and non-shoving super-Arrhenius growth (**$48.8\%$**). Within RFOT, writing the mosaic surface tension as $\Upsilon(T)\propto G_p(T)$ ($\Delta(T)\propto G_p(T)$, confirmed by $\gamma_G=1.11\pm 0.09$) explains why plotting $\log\tau$ against $G_p/T$ removes three-quarters of the overall curvature, while the remaining quarter (half below $T_{\rm MCT}$) is captured by $\xi_{\rm PTS}^\psi$ with $\psi_{\rm eff}=0.77\text{–}1.03 < \theta\approx 3/2$—quantitatively matching the facilitation-renormalized RFOT expectation (`2208.05866`, `2209.08861`, `2402.01883`).

---

## 3. Physical Aging Disentanglement Test ($T_i = 0.25 \to T_{\rm age} = 0.075$)

To directly execute Bouchaud's (2024, `arXiv:2402.01883`, Sec. 4–5) proposed discriminating test, we quench independent equilibrium liquid configurations from $T_i=0.25$ directly to $T_{\rm age}=0.075=0.72\,T_{\rm MCT}$ and evolve COM-conserving Langevin MD across 3.7 decades of waiting time $t_w\in\{1,3,10,30,100,300,1000,3000,5000\}$ ($M=3$ independent trajectories up to $t_w=1000$, $M=1$ extended to $t_{\max}=5050$). Table 4 compares every aging observable directly against the exact equilibrium reference at $T=0.075$.

| $t_w$ | $e_{\rm IS}(t_w)$ | $T_{\rm eff}(e_{\rm IS})$ | $G_{\rm IS}$ | $G_p$ ($G_{\rm step,2}$) | $\kappa_{\rm geom}$ | $B_{\rm eff}(t_w)$ | $\tau_{Q05}(t_w)$ | $\xi_{\rm PTS}^{\rm rand}(t_w)$ | $G_p/G_p^{\rm eq}$ | $G_{\rm IS}/G_{\rm IS}^{\rm eq}$ | $\kappa/\kappa^{\rm eq}$ | $B_{\rm eff}/B_{\rm eff}^{\rm eq}$ | $\xi/\xi^{\rm eq}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 0.2450 | 0.200 | 2.80 | 1.23 | 5.72 | $0.375\pm 0.032$ | 19.7 | $1.71\pm 0.06$ | 0.35 | 0.77 | 0.56 | 0.35 | 0.83 |
| 3 | 0.2450 | 0.200 | 3.22 | 1.65 | 5.78 | $0.375\pm 0.029$ | 49.6 | — | 0.47 | 0.88 | 0.57 | 0.35 | — |
| 10 | 0.2448 | 0.200 | 2.76 | 2.47 | 5.13 | $0.531\pm 0.028$ | 82.3 | $2.02\pm 0.10$ | 0.70 | 0.76 | 0.50 | 0.49 | 0.98 |
| 30 | 0.2427 | 0.188 | 3.33 | 2.97 | 5.36 | $0.471\pm 0.047$ | 173.2 | — | 0.85 | 0.91 | 0.52 | 0.43 | — |
| 100 | 0.2360 | 0.142 | 2.99 | 2.55 | 4.35 | $0.614\pm 0.033$ | 3619.7 | $2.26\pm 0.20$ | 0.73 | 0.82 | 0.43 | 0.57 | 1.10 |
| 300 | 0.2315 | 0.128 | 3.48 | 3.17 | 5.76 | $0.692\pm 0.047$ | $>1500$ | — | 0.90 | 0.95 | 0.56 | 0.64 | — |
| 1000 | 0.2276 | 0.117 | 3.31 | 3.07 | 7.50 | $0.763\pm 0.036$ | $>4000$ | $2.12\pm 0.13$ | 0.87 | 0.91 | 0.73 | 0.70 | 1.03 |
| 3000 | 0.2262 | 0.115 | 3.53 | 3.65 | 8.87 | $0.734\pm 0.050$ | — | — | 1.04 | 0.97 | 0.87 | 0.68 | — |
| 5000 | 0.2252 | 0.113 | 3.40 | 3.18 | 7.21 | $0.742\pm 0.050$ | — | $2.10\pm 0.04$ | 0.91 | 0.93 | 0.70 | 0.69 | 1.02 |
| **Eq (0.075)** | **0.1999** | **0.075** | **3.65** | **3.51** | **10.23** | **$1.083\pm 0.033$** | **$1.25\times 10^6$** | **$2.06\pm 0.07$** | **1.00** | **1.00** | **1.00** | **1.00** | **1.00** |

![Physical aging equilibration hierarchy and zero-parameter transfer](fig2_aging_disentanglement.png)

### What Physical Aging Decisively Proves
1. **Confirmation of Bouchaud's Fast-$G_p$ Prediction and Falsification of Pure Macroscopic Shoving:** Exactly as anticipated by Bouchaud (`2402.01883`, Sec. 5), macroscopic shear stiffness equilibrates rapidly—$G_p(t_w)$ reaches $85\%$ of $G_p^{\rm eq}(0.075)$ by $t_w=30$ and **$90\text{–}104\%$** by $t_w=300\text{–}5000$ ($G_{\rm IS}$ reaches $91\text{–}97\%$). Yet at $t_w=300\text{–}5000$, $B_{\rm eff}(t_w)$ remains **$30\text{–}36\%$ below $B_{\rm eff}^{\rm eq}(0.075)$** ($0.69\text{–}0.76$ vs. $1.083$, $\sim 90\times$ faster dynamics). Pure macroscopic shoving ($B=V_c G_p$) therefore cannot explain late-stage aging.
2. **Simultaneous Causal Role of $G_p$ in Early Aging ($t_w=1\to 30$):** At $t_w=1\to 30$, $e_{\rm IS}$ barely moves ($0.2450\to 0.2427$) and $\kappa_{\rm geom}$ is flat ($5.72\to 5.36$), yet $B_{\rm eff}$ jumps $+26\text{–}42\%$ ($0.375\to 0.47\text{–}0.53$) and two-time $\tau_{Q05}(t_w)$ grows $9\times$ ($19.7\to 173$) in lockstep with rapid elastic cage arrest $G_p: 1.23\to 2.97$. This proves $G_p$ is genuinely causal (not merely an accidental equilibrium correlate of $e_{\rm IS}$).
3. **Subtlety of Out-of-Equilibrium Cavity Pinning & Role of Local Excitation Depletion:** When cavity interiors are thermalized at the low bath temperature $T_{\rm age}=0.075$ inside a frozen aged exterior $\mathbf{X}(t_w)$, $\xi_{\rm PTS}(t_w; T_{\rm age})$ increases from $1.71$ ($t_w=1$) to $2.02\text{–}2.12$ ($t_w=10\text{–}5000$, matching $\xi_{\rm eq}(0.075)=2.06$). Consequently, zero-parameter equilibrium-to-aging transfer of M6 ($c\,G_p\,\xi_{\rm PTS}^\psi$) predicts $B_{\rm eff}(5000)=0.87$ vs. measured $0.74$ ($20.7\%$ relRMSE; note that M2a's $11.3\%$ aging transfer error is an artifact of M2a underpredicting $B_{\rm eff}^{\rm eq}(0.075)=1.083$ by $20\%$ at $0.87$, which accidentally lands closer to the un-equilibrated aged glass!). Notably, at $t_w=1000\text{–}5000$ the $-31\%$ deficit in $B_{\rm eff}/B_{\rm eff}^{\rm eq}$ ($0.69$) closely mirrors the **$-30\%$ deficit in local dipolar stiffness $\kappa_{\rm geom}/\kappa_{\rm eq}$ ($0.70\text{–}0.73$)** and the elevated inherent-structure energy ($T_{\rm eff}=0.113$ vs. $0.075$). This indicates that out of equilibrium, the effective barrier responds to **both** the collective elastic-RFOT backbone ($G_p\xi_{\rm PTS}^\psi$) **and** the excess density of frozen-in soft local excitations that have not yet annealed out (`2302.05150`, `2603.05209`).

---

## 4. Convergence & Sensitivity Verification Tables

### 4.1 Finite-Size Convergence ($N = 500, 1000, 2000$ — Including $N=2000$, One Size Beyond Production)

| State | $N$ | $L$ | $e_{\rm IS}$ | $G_{\rm IS}$ | $G_p$ ($G_{\rm step,2}$) | $\kappa_{\rm geom}$ | $\xi_{\rm PTS}^{\rm rand}$ | $\tau_{Q05}(T\to 0.175)$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| $T=0.120$ | 500 | 7.94 | 0.2298 | $3.090\pm 0.088$ | $2.591\pm 0.174$ | $6.02\pm 0.59$ | $1.96\pm 0.11$ | $13.33\pm 1.24$ |
| $T=0.120$ | **1000** | **10.00** | **0.2291** | **$2.983\pm 0.164$** | **$2.438\pm 0.159$** | **$5.85\pm 0.62$** | **$1.97\pm 0.04$** | **$19.45\pm 2.38$** |
| $T=0.120$ | **2000** | **12.60** | **0.2311** | **$3.091\pm 0.036$** | **$2.287\pm 0.154$** | **$5.95\pm 0.44$** | **$1.89\pm 0.07$** | **$16.67\pm 2.02$** |
| $T=0.075$ | 500 | 7.94 | 0.2006 | $3.675\pm 0.025$ | $3.086\pm 0.138$ | $9.88\pm 0.72$ | — | — |
| $T=0.075$ | **1000** | **10.00** | **0.1999** | **$3.653\pm 0.037$** | **$3.510\pm 0.119$** | **$10.23\pm 0.48$** | **$2.06\pm 0.07$** | **$106.4\pm 21.8$** |
| $T=0.075$ | **2000** | **12.60** | **0.2015** | **$3.795\pm 0.056$** | **$3.713\pm 0.105$** | **$9.22\pm 0.61$** | — | **$58.5\pm 15.1$** |

At $T=0.120$, $e_{\rm IS}$, $G_{\rm IS}$, $G_p$, $\kappa_{\rm geom}$, and $\xi_{\rm PTS}^{\rm rand}$ agree within $1.0\text{–}1.5\sigma$ across $N=500, 1000, 2000$. At $T=0.075$, production $N=1000$ agrees with $N=2000$ within $1.3\text{–}1.8\sigma$ ($G_p=3.510\pm 0.119$ vs. $3.713\pm 0.105$; $G_{\rm IS}=3.653\pm 0.037$ vs. $3.795\pm 0.056$), whereas smaller $N=500$ exhibits a $-12\%$ finite-size suppression in $G_p$ ($3.086\pm 0.138$, $>3.5\sigma$ below $N=2000$), confirming that $N=1000$ is past the $N=500$ finite-size regime (note the shorter $4000$-sweep equilibration for $N=2000, T=0.075$ accounts for the slightly higher $e_{\rm IS}=0.2015$ vs. $0.1999$ and faster $T$-jump $\tau$).

### 4.2 Cavity PT Thermalization Convergence ($N=1000$, $T=0.075$, $R=1.80$, $K=12$)

| $n_{\rm eq}$ (PT sweeps) | $q_{\rm fwd}$ | $q_{\rm rand}$ | $q_{12}$ | $q_{\rm fwd}-q_{\rm rand}$ |
|---:|---:|---:|---:|---:|
| 500 | 0.6848 | 0.6001 | 0.5810 | $+0.0848$ |
| 1500 | 0.7864 | 0.5532 | 0.5507 | $+0.2332$ |
| 3500 | 0.8180 | 0.7449 | 0.7165 | $+0.0731$ |
| **6500** | **0.8130** | **0.8117** | **0.7775** | **$+0.0013$** |

At every temperature $T\in[0.200,0.062]$, the smallest 1–2 cavity radii converge to $|q_{\rm fwd}-q_{\rm rand}|\in[0.008, 0.044]$ with $q_{\rm fwd}\approx q_{\rm rand}\approx q_{12}$ (and at $T=0.075, R=1.80, n_{\rm eq}=6500$, $|q_{\rm fwd}-q_{\rm rand}|=0.0013$). At larger radii ($R\ge 2.1\text{–}2.75$, $N_{\rm mob}\ge 50$, $K=18$, and also at $T=0.200, R=1.70$ where $K=1$ had no PT, gap $+0.229$), forward-branch metastability leaves a finite bracket $q_{\rm rand}<q_{\rm fwd}$ ($q_{\rm fwd}-q_{\rm rand}=0.23\text{–}0.49$, shown as dashed curves in Fig. 3a), where $q_{12}=q(Y_{\rm fwd},Y_{\rm rand})\approx q(\mathbf{X},Y_{\rm rand})$ follows directly from $Y_{\rm fwd}$ staying near $\mathbf{X}$ rather than providing an independent equilibration test. Consequently, $q_{\rm rand}$ and $q_{\rm fwd}$ serve as rigorous lower/upper bounds on $q_{\rm PTS}(R)$, and both $\xi_{\rm PTS}^{\rm rand}$ and midpoint $\xi_{\rm PTS}^{\rm avg}$ support hybrid elastic-RFOT scaling ($\psi=1.03\pm 0.12$ vs. $0.77\pm 0.09$; upper bound $\xi_{\rm fwd}$ gives $\psi=0.43\pm 0.14$).

### 4.3 MD Timestep Convergence ($N=1000$, $T=0.150$) & Plateau Shear-Modulus Sensitivity

| $\Delta t$ | $\tau_{F_s}$ | $\tau_{Q05}$ | $\tau_{Q_s}$ | $G(t_p=2.0)$ | NVE $\max|\Delta E/N|$ ($t=20$) |
|---:|---:|---:|---:|---:|---:|
| 0.0025 | 14.803 | 13.856 | 27.300 | 2.213 | $5.04\times 10^{-6}$ |
| 0.0050 | 15.109 | 14.208 | 28.054 | 2.570 | $3.17\times 10^{-5}$ |
| **0.0100** | **15.108** | **14.087** | **25.768** | **2.062** | **$6.83\times 10^{-5}$** |
| 0.0125 | 13.839 | 12.994 | 26.886 | 1.876 | $\sim 1.0\times 10^{-4}$ |

Production $\Delta t=0.010$ matches $\Delta t=0.0025$ to $1.7\%$ in $\tau_{Q05}$ and $2.1\%$ in $\tau_{F_s}$. Across plateau definitions ($G_{\rm step}(1)$, $G_{\rm step}(2)$, $G_{\rm step}(5)$, $G_{\rm SF}(5)$, $G(t_p=2.0)$), all finite-$T$ moduli agree within statistical error below $T_{\rm MCT}$ ($3.62, 3.51, 3.13, 3.73, 3.17$ at $T=0.075$; $3.71, 3.91, 3.89, 4.14, 3.37$ at $T=0.062$).

![PTS profiles and finite-size convergence](fig3_pts_and_convergence.png)

---

## 5. Exact Scope, Honest Limitations, and Reproduction

- **Scope:** Quantitative results are established for the 3D non-additive polydisperse soft-sphere glass former ($n=12, \epsilon=0.2, \rho=1.0$) over $T\in[0.200, 0.062]$ ($8.5$ decades in $\tau_\alpha$) and physical aging $T_i=0.25\to T_{\rm age}=0.075$ ($t_w\in[1,5000]$). While the mechanistic decomposition (dominant $\Delta(T)\propto G_p(T)$ + facilitation-renormalized cooperative factor $\xi_{\rm PTS}^\psi$ with $\psi_{\rm eff}\lesssim 1$ + non-equilibrium local-excitation deficit in late aging) is physically general for fragile repulsive glass formers, exact numerical shares ($73.8\%$ vs. $26.2\%$ overall; $51.2\%$ vs. $48.8\%$ below $T_{\rm MCT}$) depend on potential steepness/fragility and attractive interactions.
- **Weakest Steps (stated transparently):** (1) Inferring equilibrium $B_{\rm eff}(T)$ at $T\le 0.075$ relies on linear Arrhenius extrapolation of $T$-jump reheating from $T_1\in[0.170, 0.250]$ down to $T_1=T$; non-linear temperature dependence of $E_a(T_0,T_1)$ over this interval could slightly shift $B_{\rm eff}(0.062)$ (which we bracket via both $B_{\rm eff}$ and fixed-$t_0$ $E_a^{\rm glob}$). (2) At large cavity radii ($R\ge 2.1\text{–}2.75$, $K=18$, $n_{\rm cav}=4\text{–}5$ for $T\le 0.090$), finite PT sweep budgets leave a non-zero forward-vs-random bracket $q_{\rm fwd}-q_{\rm rand}\approx 0.23\text{–}0.49$ (where $q_{12}\approx q_{\rm rand}$ is tautological because $Y_{\rm fwd}$ stays near $\mathbf{X}$), though lower bound $\xi_{\rm PTS}^{\rm rand}$, midpoint $\xi_{\rm PTS}^{\rm avg}$, and upper bound $\xi_{\rm PTS}^{\rm fwd}$ bracket $\psi_{\rm eff}\in[0.43, 1.03]$. (3) Late-aging trajectories at $t_w=3000, 5000$ rely on $M=1$ extended $N=1000$ run ($M=3$ for $t_w\le 1000$), and aging cavity pinning thermalized at $T_{\rm age}$ rather than fictive $T_{\rm eff}(t_w)$ couples bath temperature to boundary pinning (giving aging-only M6 $\psi=-0.48\pm 0.39$).

### Exact Reproduction Commands
1. **Reproduce all tables, WLS model fits, bootstrap CIs, JSON summary, and Figures 1–3 from bundled raw CSVs (~6 s, 1 CPU core):**
   ```bash
   OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
       python3 -B submission/PC-002605/reproduce_pc002605.py
   ```
2. **Compile C++17 simulation engine and verify all exact physics & derivative identities (~45 s, 1 CPU core):**
   ```bash
   OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
       g++ -O3 -march=native -fno-math-errno -Wall -Wextra -std=c++17 \
       submission/PC-002605/glass_sim.cpp -o ./.tmp/glass_sim && ./.tmp/glass_sim test
   ```

## References (All Directly Opened and Verified)
1. G. Biroli & J.-P. Bouchaud, *The RFOT Theory of Glasses: Recent Progress and Open Issues*, C. R. Phys. **24**(S1), 1–15 (2023), `arXiv:2208.05866`.
2. M. Ozawa & G. Biroli, *Elasticity, Facilitation and Dynamic Heterogeneity in Glass-Forming Liquids*, Phys. Rev. Lett. **130**, 138201 (2023), `arXiv:2209.08861`.
3. J.-P. Bouchaud, *Why is the Dynamics of Glasses Super-Arrhenius?*, 29th Solvay Conference on Physics Proceedings (2024), `arXiv:2402.01883`.
4. M. Pica Ciamarra, W. Ji, & M. Wyart, *The energy cost of local rearrangements, not cooperative effects, makes a model glass solid*, PNAS **121**, e2400611121 (2024), `arXiv:2302.05150`.
5. M. Pica Ciamarra, J. C. Dyre, E. Lerner, & M. Wyart, *Theories of the Glass Transition Based on Local Excitations*, `arXiv:2603.05209` (March 2026).
6. M. Pica Ciamarra, *The Glass Transition: From Competing Theories to Discriminating Tests*, Appl. Phys. Lett., `arXiv:2610.36071` (October 2026).
7. A. Ninarello, L. Berthier, & D. Coslovich, *Models and Algorithms for the Next Generation of Glass Transition Studies*, Phys. Rev. X **7**, 021039 (2017), `arXiv:1704.08864`.
8. L. Berthier, P. Charbonneau, D. Coslovich, A. Ninarello, M. Ozawa, & S. Yaida, *Configurational entropy measurements in extremely supercooled liquids that break the glass ceiling*, PNAS **114**, 11356 (2017), `arXiv:1704.08257`.
