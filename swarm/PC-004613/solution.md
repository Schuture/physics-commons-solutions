# PC-004613: Barotropic Drag Screening, RG Power Counting, Patch-Decay Statistics, and Coarse-Grained Lag-Scaling Diagnostics in Planar Waleffe Flow

## Executive Summary

We investigate the fluid-dynamical mechanism connecting planar Waleffe flow (Chantry, Tuckerman & Barkley 2017, `arXiv:1704.03567`; Benavides & Barkley 2025/2026, `arXiv:2309.12879v3`) to $(2+1)$D Reggeon Field Theory (RFT) / directed percolation (DP) as a **partial result**, combining:
1. **Exact symbolic baroclinic elimination and Gaussian Martin–Siggia–Rose–Janssen–De Dominicis (MSRJD) RG power counting** ([sympy_rg_check.py](file://sympy_rg_check.py), [rg_derivation.json](file://rg_derivation.json)) for an assumed stochastic activity equation;
2. **Direct pseudospectral 4-wall-normal-mode 3D Waleffe PDE simulations** ([waleffe4_sim.c](file://waleffe4_sim.c)) with grid/timestep/domain convergence ($N = 96 \to 128 \to 192$, $\Delta t = 0.025 \to 0.0125$, $L = 64 \to 80 \to 128$), a direct Ekman-drag toggle ($\alpha_0 = 0.01$ vs. $\alpha_0 = 0$), a completed and expanded 224-run isolated turbulent patch ensemble ($Re \in [60,84]$, 32 complete seeds per $Re$ to $T = 300$), and multi-lag / 1-field and 2-field $(q, u_1)$ drift-residual coarse-graining diagnostics ([analyze_noise_lags.py](file://analyze_noise_lags.py)) across $\Delta\tau \in [1, 256]$;
3. **Exact square-root-noise $(2+1)$D RFT simulations with FFT-coupled 2D barotropic vorticity** ([rft_dp.c](file://rft_dp.c), $L = 128 \to 256 \to 512$), directly testing the $\alpha_0 > 0$ vs. $\alpha_0 = 0$ RG dichotomy and serving as a genuine white-noise benchmark for our coarse-graining diagnostics.

### Main Quantitative Findings

1. **Exact Barotropic Screening & Gaussian RG Power Counting ($\alpha_0 > 0$ vs. $\alpha_0 = 0$):**
   Eliminating the linearly damped baroclinic shear modes $(\delta u_1, v_1, w_1, p_1)$ in Benavides & Barkley's wall-normal projected Waleffe system (`arXiv:2309.12879v3`, Eqs. 20a–20f) yields zero divergence residual (`div1_residual = 0`), stabilizing local shear-depletion saturation $\widehat{\delta u}_1(0,0) = -\frac{\beta\,\text{Re}}{\alpha_1\text{Re}+\beta^2}\hat{A}$ (producing a positive effective cubic vertex $\Delta u_{\text{eff}} > 0$), and an exact quadrupolar barotropic vorticity source $\hat{G}_\omega(\mathbf{k}) = -\frac{\beta\,\text{Re}}{\alpha_1\text{Re}+\beta^2} k_x k_z \hat{A}(\mathbf{k}) + O(k^4)$.
   - **With Ekman/wall drag $\alpha_0 > 0$** (the standard planar Waleffe model of Chantry et al. 2017 and Benavides & Barkley 2025/2026): the barotropic streamfunction is screened as $\hat{\psi}_0(\mathbf{k}) = -\frac{\beta\,\text{Re}}{\alpha_0(\alpha_1\text{Re}+\beta^2)}\frac{k_x k_z}{k^2}\hat{A}(\mathbf{k})$ ($|\mathbf{u}_0(\mathbf{r})| \sim (\alpha_0 r^3)^{-1}$), giving an advective coupling Gaussian canonical dimension at $d=2$ of
     $$[g_{\text{adv}}(\alpha_0 > 0)] = -\frac{d}{2} = -1 < 0 \quad \text{(RG-irrelevant at the Gaussian fixed point)}.$$
   - **Without Ekman drag $\alpha_0 = 0$** (unscreened stress-free barotropic mode): $\omega_0$ becomes a gapless diffusive mode ($\omega = -i k^2/\text{Re}$, static $|\mathbf{u}_0(\mathbf{r})| \sim \text{Re}/r$), with Gaussian canonical dimension at $d=2$ (both via static elimination and in the full 2-field dynamic MSRJD action where $[c_{\text{flow}}] = 0$ is marginal):
     $$[g_{\text{adv}}(\alpha_0 = 0)] = 2 - \frac{d}{2} = +1 > 0 \quad \text{(RG-relevant)}.$$
   - For an assumed $(2+1)$D stochastic activity equation at the Gaussian fixed point, demographic noise ($\Gamma_1 \tilde{q}^2 q$) has $[\Gamma_1] = 2 - d/2 = +1$ while quadratic multiplicative noise ($\Gamma_2 \tilde{q}^2 q^2$) is marginal ($[\Gamma_2] = 2 - d = 0$).

2. **Coarse-Grained Lag-Scaling & Noise-Separation Diagnostic (Withdrawal of the $\alpha \approx 2$ Noise-Scaling Claim):**
   In the initial version of this study, short-lag conditional variance $M_2^{\text{var}}(q_\ell) = \text{Var}(\Delta q_\ell \mid q_\ell)/\Delta\tau$ at $\Delta\tau \in \{2, 4, 8\}$ ($\ell = 6, Re = 74, L = 80$) yielded $M_2^{\text{var}} \propto q_\ell^{1.968 \pm 0.020}$ and was interpreted as an intra-patch multiplicative noise amplitude. **We withdraw that noise-scaling claim and all conclusions about measured intra-patch noise resting on it.** Extending the 4-mode Waleffe simulations (`wf_L80_Re74_long`, $T = 2200$, 2001 snapshots at $\Delta t_s = 1$; `wf_L80_Re77_long`, $T = 1800$; and larger-domain `wf_L128_N192_Re75_long`, $L=128, N=192, T=950$) across lags $\Delta\tau \in [1, 256]$, Gaussian widths $\ell \in \{0, 2, 4, 6, 8, 12, 16\}$, and non-overlapping top-hat boxes $B \in [5, 32]$ shows that:
   - At $\Delta\tau \in \{2, 4, 8\}$, $\text{Var}(\Delta q_\ell \mid q_0) \propto (\Delta\tau)^\gamma$ has $\gamma = 1.99, 1.98, 1.91$ in the active core and $2.03, 2.07, 2.13$ in front bins ($\ell = 6, Re = 74$), reflecting **smooth correlated short-time change** ($\tau_R(1/e) = 12.0$) rather than white noise.
   - Across all $\Delta\tau \in [1, 256]$, **no diffusive plateau ($\text{Var} \propto \Delta\tau$, $\gamma \approx 1$) appears**—neither in raw $\text{Var}(\Delta q_\ell \mid q_0)$ nor in the integrated residual $\text{Var}(W_\ell \mid q_0)$ obtained after subtracting either a one-field deterministic closure $f(q_\ell) + D\nabla^2 q_\ell - c_{\text{adv}}\mathbf{u}_{0,\ell}\cdot\nabla q_\ell$ (global $R^2 = 0.0097$ at $\ell = 6$, front $R^2 = 0.239$ with $c_{\text{adv}} = +0.879$ and causal $D_{\text{joint}} = +0.204$) or a two-field $(q_\ell, u_{1,\ell})$ closure adding Benavides & Barkley's baroclinic shear field $u_1$ (global $R^2 = 0.0817$ at $L = 80$, $0.1074$ at $L = 128$; front $R^2 = 0.261\text{–}0.284$ at $\ell = 6$). Because the residual autocorrelation retains a pronounced negative lobe ($\min C_R = -0.186$ to $-0.270$ for 1-field; $-0.163$ to $-0.168$ for 2-field), $\gamma$ rolls monotonically from $\approx 2$ straight to saturation ($\approx 0$) while the apparent $q$-slope $\alpha(\Delta\tau)$ drifts continuously from $\approx 2$ to $\approx 0$.
   - By contrast, the exact same diagnostic applied to 2D white-noise RFT snapshots (`rft_dp`, $\alpha_{\text{true}} = 1$) and live offline synthetic SDE controls ([analyze_noise_lags.py](file://analyze_noise_lags.py)) cleanly isolates a flat diffusive plateau ($\gamma = 0.96\text{–}1.03$ across $\Delta\tau = 0.4\text{–}9.6$ in 2D RFT; $\alpha = 0.989, \gamma = 0.99$ for white $\alpha=1$ SDE; $\alpha = 1.985, \gamma = 0.99$ for white $\alpha=2$ SDE), while also revealing that Gaussian spatial filtering of exact $\alpha = 1$ white noise lifts apparent low-$q$ slopes to $\alpha \approx 1.38\text{–}1.53$ via kernel squaring $[G_\ell]^2 \propto G_\ell^2$. Extracting a genuine diffusive noise amplitude $\Gamma(q)$ directly from Waleffe PDE trajectories therefore remains open.

3. **Completed and Expanded Isolated Turbulent Patch Decay Ensemble ($Re \in [60, 84]$):**
   The previously truncated file `data/patch_Re84_s7_ts.csv` (stopped at $t = 5$) has been completed to $t = 300$ (`seed = 8407`, matching the original $t = 0, 5$ rows bit-for-bit; survives with $F_t(300) = 0.982$), the missing 8th seed `patch_Re84_s8` (`seed = 8408`, survives with $F_t(300) = 0.968$) has been added, and all seven Reynolds numbers $Re \in \{60, 64, 68, 72, 76, 80, 84\}$ have been expanded uniformly to 32 complete seeds each ($224$ runs total, all asserted $t_{\text{end}} = 300$ in [compile_results.py](file://compile_results.py)).
   - Excluding incomplete `s7` from the original files ($54$ complete runs) gives $\lambda_d = (4.57 \pm 2.29)\times 10^{-3}$ at $Re = 84$ ($2/6$ survive, above $3.89\times 10^{-3}$ at $Re = 80$, $5.65\times$ drop from $Re = 60$).
   - Completing `s7` and adding `s8` (balanced 8 seeds/$Re$, $56$ runs) gives $\lambda_d = (2.71 \pm 1.36)\times 10^{-3}$ at $Re = 84$ ($4/8$ survive, $9.5\times$ drop from $2.58\times 10^{-2}$ at $Re = 60$).
   - In the expanded balanced 32-seed/$Re$ ensemble ($224$ runs), survival fraction at $T = 300$ rises from $0/32$ ($Re \le 72$) to $1/32$ ($Re = 76$), $11/32$ ($Re = 80$), and $20/32$ ($Re = 84$; Fisher exact $p = 0.0446$ vs. $Re = 80$), mean decay time of collapsing patches rises monotonically from $37.2$ to $84.6$, and the right-censored ($T = 300$) effective decay hazard $\lambda_d = n_{\text{dec}} / T_{\text{tot}}$ drops monotonically by **$15.7\times$** from $(2.69 \pm 0.48)\times 10^{-2}$ ($Re = 60$) to $(4.20 \pm 0.92)\times 10^{-3}$ ($Re = 80$) and $(1.71 \pm 0.49)\times 10^{-3}$ ($Re = 84$; exact two-sided conditional Poisson $p = 0.0127$, $2.39\sigma$ vs. $Re = 80$). We note explicitly that $\lambda_d$ is a horizon-$T=300$ effective decay hazard rather than a horizon-independent asymptotic single-puff Poisson rate because surviving patches at $Re \ge 76$ grow to fill the $L = 48$ periodic box by $T = 300$.

4. **Direct PDE & Coupled-RFT Verification of the $\alpha_0 > 0$ vs. $\alpha_0 = 0$ Dichotomy:**
   - **In the 4-mode Waleffe PDE ($Re = 74, L = 80, N = 128$):** setting $\alpha_0 = 0$ while keeping $\alpha_{1,2,3} = 0.01$ unchanged increases total barotropic energy $E_{u0}$ by **$1.80\times$** ($1.460 \to 2.624 \times 10^{-2}$), fundamental-shell barotropic power $E_{u0}(k_1 = 0.0785)$ by **$2.73\times$**, TKE-normalized transfer $E_{u0}(k_1)/S_q(k_1)$ by **$1.89\times$** ($5.30 \to 10.03$), and turbulent fraction $F_t$ from **$0.7191 \to 0.9264$** (consistent with screening wavenumber $k_* = \sqrt{\alpha_0 \text{Re}} = 0.860 \gg k_1$).
   - **In $(2+1)$D RFT + barotropic vorticity (`rft_dp.c`):** uncoupled RFT reproduces $(2+1)$D DP scaling near $r_c \approx 0.360$ ($\delta = 0.4589 \pm 0.0017$, late-window $0.454$, vs. exact $0.4505$; $L = 128 \to 256 \to 512$ converges within $2.5\%$ in $q_{\text{late}}$ at $r = 0.400$ and $\delta = 0.4768$ at $L = 512, r = 0.361$; supercritical $\beta = 0.606\text{–}0.640$ at $r_c = 0.360\text{–}0.361$ vs. exact $0.5834$). With barotropic coupling ($c_{\text{flow}} = 4.0, \nu_0 = 0.015$): at $r = 0.280$, $\alpha_0 = 0.01$ remains subcritical ($q_{\text{late}} = 0.00000, E_{u0} = 1.0\times 10^{-5}$) whereas $\alpha_0 = 0$ jumps to a supercritical barotropic-condensate state ($q_{\text{late}} = 0.02567, E_{u0} = 0.2516$, **$25{,}160\times$ larger $E_{u0}$**); at $r = 0.320$, $\alpha_0 = 0.01$ stays subcritical ($q_{\text{late}} = 0.00199, E_{u0} = 0.01356$) while $\alpha_0 = 0$ reaches $q_{\text{late}} = 0.12363$ (**$62\times$ higher**) and $E_{u0} = 0.7475$ (**$55.1\times$ higher**).

---

## 1. Theoretical Derivation: Baroclinic Elimination & Gaussian MSRJD/RG Power Counting

### 1.1 Wall-Normal Projected Planar Waleffe Equations
Following Chantry, Tuckerman & Barkley (2017, `arXiv:1704.03567`) and Benavides & Barkley (2025/2026, `arXiv:2309.12879v3`, Eqs. 1–3 & 20a–20f), planar Waleffe flow satisfies the 3D incompressible Navier–Stokes equations in $y \in [-1, 1]$ with stress-free boundaries ($\partial_y u = v = \partial_y w = 0$ at $y = \pm 1$), body forcing $f_x(y) = (\frac{\beta^2}{\text{Re}} + \alpha)\sin(\beta y)$ ($\beta = \pi/2$), and linear wall-drag damping $-\alpha(u, 0, w)$ maintaining the laminar solution $\mathbf{u}_{\text{lam}} = (\sin(\beta y), 0, 0)$. In the 4-mode Galerkin basis $\phi_m(y) \in \{1, \sin(\beta y), \cos(2\beta y), \sin(3\beta y)\}$ for $(u, w, p)$ and $\psi_m(y) \in \{0, \cos(\beta y), \sin(2\beta y), \cos(3\beta y)\}$ for $v$, mode $m = 0$ is the strictly 2D incompressible **barotropic large-scale flow** $(u_0(x,z,t), 0, w_0(x,z,t))$ with streamfunction $\psi_0$ ($u_0 = \partial_z \psi_0, w_0 = -\partial_x \psi_0$, $\omega_0 = -\nabla_\perp^2 \psi_0$) and linear drag $\alpha_0$ (default $\alpha_0 = \alpha = 0.01$).

### 1.2 Exact Baroclinic Elimination (`sympy_rg_check.py`)
Linearizing Benavides & Barkley's reduced baroclinic momentum equations (`arXiv:2309.12879v3`, Eqs. 20b, 20c, 20e) around the laminar shear $u_1 = 1 + \delta u_1$ forced by turbulent Reynolds stress $A(\mathbf{x}, t) \ge 0$ in Fourier–frequency space $(\mathbf{k}, \omega)$ ($k^2 = k_x^2 + k_z^2$):
$$\left(-i\omega + \frac{k^2+\beta^2}{\text{Re}} + \alpha_1\right)\widehat{\delta u}_1 + ik_x \hat{p}_1 = -\beta \hat{A}, \qquad \left(-i\omega + \frac{k^2+\beta^2}{\text{Re}}\right)\hat{v}_1 + \beta \hat{p}_1 = i k_x \hat{A},$$
$$\left(-i\omega + \frac{k^2+\beta^2}{\text{Re}} + \alpha_1\right)\hat{w}_1 + ik_z \hat{p}_1 = 0, \qquad i k_x \widehat{\delta u}_1 - \beta \hat{v}_1 + i k_z \hat{w}_1 = 0.$$

Exact symbolic solution in [sympy_rg_check.py](file://sympy_rg_check.py) (verified in [rg_derivation.json](file://rg_derivation.json), `div1_residual = 0`) gives under diffusive scaling $(k_x, k_z) \sim \varepsilon$, $\omega \sim \varepsilon^2$:
1. **Local shear depletion (cubic saturation):**
   $$\widehat{\delta u}_1(\mathbf{0}, 0) = -\frac{\beta\,\text{Re}}{\alpha_1\text{Re}+\beta^2}\,\hat{A}(\mathbf{0}, 0).$$
   Substituting into the shear-production term $\frac{1}{2}\beta u_1 A \approx \frac{1}{2}\beta(1 + \delta u_1) A$ generates a strictly positive local cubic saturation vertex $\Delta u_{\text{eff}} = +\frac{\beta^2\,\text{Re}}{2(\alpha_1\text{Re}+\beta^2)}a_{\text{eff}}^2 > 0$.
2. **Quadrupolar barotropic vorticity source:**
   Taking the curl of the linearized baroclinic advective forcing $F_x^{(1)} = -\frac{1}{2}(i k_x \widehat{\delta u}_1 + \beta \hat{v}_1)$, $F_z^{(1)} = -\frac{1}{2}i k_x \hat{w}_1$ into the $m=0$ vorticity equation $(-i\omega + k^2/\text{Re} + \alpha_0)\hat{\omega}_0 = \hat{G}_\omega$ gives:
   $$\hat{G}_\omega(\mathbf{k}, \omega) = -\frac{\beta\,\text{Re}}{\alpha_1\text{Re}+\beta^2}\,k_x k_z\,\hat{A}(\mathbf{k}, \omega) + O(\varepsilon^4).$$
   (At $\alpha_1 = 0$, the coefficient reduces cleanly to $-\text{Re}/\beta$.)
3. **Streamfunction screening dichotomy ($\alpha_0 > 0$ vs. $\alpha_0 = 0$):**
   Since $\hat{\omega}_0 = k^2 \hat{\psi}_0$,
   - For **$\alpha_0 > 0$**:
     $$\hat{\psi}_0(\mathbf{k}, \omega) = -\frac{\beta\,\text{Re}}{\alpha_0(\alpha_1\text{Re}+\beta^2)}\,\frac{k_x k_z}{k^2}\,\hat{A}(\mathbf{k},\omega) + O(k^2) \implies \hat{\mathbf{u}}_0(\mathbf{k}) \sim O(k^1)\hat{A}(\mathbf{k}),$$
     yielding real-space algebraic decay $\psi_0(\mathbf{r}) \sim \frac{\sin(2\phi)}{\alpha_0 r^2}$ and $|\mathbf{u}_0(\mathbf{r})| \sim \frac{1}{\alpha_0 r^3}$ beyond the viscous–Ekman crossover wavenumber $k_* = \sqrt{\alpha_0 \text{Re}}$.
   - For **$\alpha_0 = 0$** (static/slow limit $\omega \ll k^2/\text{Re}$):
     $$\hat{\psi}_0(\mathbf{k}, 0) = -\frac{\beta\,\text{Re}^2}{\alpha_1\text{Re}+\beta^2}\,\frac{k_x k_z}{k^4}\,\hat{A}(\mathbf{k},0) \implies \hat{\mathbf{u}}_0(\mathbf{k}) \sim O(k^{-1})\hat{A}(\mathbf{k}),$$
     yielding long-range flow $|\mathbf{u}_0(\mathbf{r})| \sim \text{Re}/r$ plus a gapless diffusive pole $\omega = -i k^2/\text{Re}$.

### 1.3 Gaussian MSRJD Power Counting at $d = 2$
For an **assumed** coarse-grained $(2+1)$D stochastic activity PDE with barotropic advection and absorbing-state/multiplicative noise,
$$\partial_t q + \mathbf{u}_0\cdot\nabla q = D\nabla^2 q + r q - u q^2 + \sqrt{\Gamma_1 q + \Gamma_2 q^2}\,\eta(\mathbf{x}, t), \qquad \langle\eta(\mathbf{x},t)\eta(\mathbf{x}',t')\rangle = \delta^{(2)}(\mathbf{x}-\mathbf{x}')\delta(t-t'),$$
the MSRJD response-field action $S[\tilde{q}, q]$ evaluated at the Gaussian diffusive fixed point ($[x]=-1, [t]=-z=-2, [\tilde{q}]=[q]=d/2=1$; upper critical dimension $d_c = 4$, classical RFT framework) has the following canonical scaling dimensions (all symbolically asserted in [sympy_rg_check.py](file://sympy_rg_check.py) and [rg_derivation.json](file://rg_derivation.json)):

| Operator in MSRJD Action | Symbolic Scaling Dimension | Value at $d=2$ | Gaussian RG Classification ($d=2$) |
| :--- | :---: | :---: | :--- |
| Cubic saturation $u\int d^dx\,dt\,\tilde{q}q^2$ | $2 - d/2$ | **$+1$** | **Relevant** (DP fixed point) |
| Demographic noise $\Gamma_1\int d^dx\,dt\,\tilde{q}^2 q$ | $2 - d/2$ | **$+1$** | **Relevant** (DP fixed point) |
| Quadratic multiplicative noise $\Gamma_2\int d^dx\,dt\,\tilde{q}^2 q^2$ | $2 - d$ | **$0$** | **Marginal** (subdominant to $\Gamma_1$ at Gaussian FP) |
| Screened barotropic advection ($\alpha_0 > 0$, $\hat{\mathbf{u}}_0 \sim k^1 \hat{q}$) | $-d/2$ | **$-1$** | **Strictly irrelevant** |
| Unscreened barotropic advection ($\alpha_0 = 0$, static $\hat{\mathbf{u}}_0 \sim k^{-1}\hat{q}$) | $2 - d/2$ | **$+1$** | **Strictly relevant** |
| Unscreened 2-field dynamic source $c_{\text{flow}}\int \tilde{\omega}_0 \partial_x\partial_z q$ | $0$ | **$0$** | **Marginal** |
| Unscreened 2-field dynamic advection $g_{\text{dyn}}\int \tilde{q}(\nabla^\perp\nabla^{-2}\omega_0)\cdot\nabla q$ | $2 - d/2$ | **$+1$** | **Strictly relevant** (matches static $+1$) |

*Scope note:* These canonical dimensions apply to an assumed local stochastic activity PDE at the Gaussian fixed point; they do not by themselves derive $\Gamma_1$, $r$, or $u$ from the 3D Navier–Stokes equations, nor do they compute anomalous dimensions at the interacting $d=2$ DP fixed point.

---

## 2. Numerical Solvers, Validation & Convergence

### 2.1 Solver Architecture
1. **4-Mode 3D Waleffe Pseudospectral PDE Solver (`waleffe4_sim.c`):** Solves the 4-wall-normal-mode Galerkin truncation ($m=0,1,2,3$) of 3D incompressible Waleffe flow using exact 8-point midpoint $y$-quadrature (exact for all 4-mode triple products up to harmonic degree 9, verified to $< 8.9\times 10^{-16}$), $2/3$-dealiased FFTW3 horizontal transforms in $(x,z) \in [0,L_x)\times[0,L_z)$, second-order ETD2–AB2 time-stepping, and exact per-mode Helmholtz divergence projection ($i k_x \hat{u}_m - m\beta\hat{v}_m + i k_z \hat{w}_m = 0$). Inline diagnostics compute horizontally Gaussian-filtered TKE $q_\ell(x,z,t)$, causal pre-point Laplacian diffusivity (updated with `qlap_hist` to eliminate the previous endpoint-Laplacian artifact), isotropic spectra $E_{u0}(k), S_q(k), S_{\text{res}}(k)$, and optional float32 `(q, u0, w0)` snapshot dumps (`--dump`) for extended multi-lag and drift-residual analysis via [analyze_noise_lags.py](file://analyze_noise_lags.py).
2. **$(2+1)$D Stochastic RFT + Barotropic Vorticity Solver (`rft_dp.c`):** Implements the Dornic–Chaté–Muñoz (2005) Poisson–Gamma split-step propagator for absorbing-state square-root noise $\sqrt{\Gamma q}\,\eta$ (preserving $q \ge 0$ and the exact absorbing state $q=0$), coupled via FFTW3 to the 2D barotropic vorticity PDE $(\partial_t + \alpha_0 - \nu_0\nabla^2)\omega_0 = c_{\text{flow}}\partial_x\partial_z q$ with upwind advection $-\mathbf{u}_0\cdot\nabla q$, plus optional `--dump` / `--t_burn` / `--t_samp` flags for white-noise coarse-graining benchmarks.

### 2.2 Exact Limiting-Case Benchmarks
All benchmarks run cleanly via [reproduce.sh](file://reproduce.sh):
- **Inviscid 3D energy conservation (`waleffe4_sim --test inviscid`, $32^2, T=2.0$):** max relative energy drift $1.059\times 10^{-9}$ at $\Delta t = 0.005$ and $2.645\times 10^{-10}$ at $\Delta t = 0.0025$ at $L_x=L_z=64$ (`results_summary.json`; `reproduce.sh` runs the same test at $L_x=L_z=16$, giving $4.609\times 10^{-9} \to 1.151\times 10^{-9}$) — exact **$4.004\times$ second-order $O(\Delta t^2)$ convergence**.
- **Linear stability of laminar absorbing state (`waleffe4_sim --test laminar`, $32^2, T=200$, $\text{amp}=10^{-6}$, $E_p(0) = 1.919\times 10^{-14}$):** decays monotonically to $E_p(200) = 1.505\times 10^{-16}$ (ratio $7.84\times 10^{-3}$) at $Re=70$ and $8.086\times 10^{-16}$ (ratio $4.21\times 10^{-2}$) at $Re=130$, confirming strict subcriticality.
- **Deterministic RFT logistic ODE limit (`rft_dp --test_det`, $\Gamma=0, r=0.25, u=1.5, q_0=0.4, T=5.0$):** relative error vs. exact solution $2.139\times 10^{-3}$ at $\Delta t = 0.02$ and $1.070\times 10^{-3}$ at $\Delta t = 0.01$ — exact **$1.999\times$ first-order operator-splitting convergence**.

### 2.3 Grid, Timestep & Domain Convergence (4-Mode Waleffe PDE)
With matched physical initialization (`amp` scaled proportionally to $N/96$ so $E_p(0) \in [6.79, 8.01]\times 10^{-3}$) at $L = 64, Re = 80, \alpha_0 = 0.01$:

| Run Tag | $L$ | $N_x \times N_z$ | $\Delta t$ | $Re$ | $\alpha_0$ | $E_p(0)$ | $F_t$ (`Ft_01`) | $E_p$ | $E_{u0}$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `conv_Re80_N96_dt025` | 64 | $96^2$ | 0.025 | 80 | 0.01 | $6.79\times 10^{-3}$ | 0.9665 | $5.809\times 10^{-2}$ | $1.889\times 10^{-2}$ |
| `conv2_Re80_N128_dt025` | 64 | $128^2$ | 0.025 | 80 | 0.01 | $7.79\times 10^{-3}$ | 0.9469 | $5.671\times 10^{-2}$ | $2.028\times 10^{-2}$ |
| `conv2_Re80_N128_dt0125` | 64 | $128^2$ | 0.0125 | 80 | 0.01 | $7.79\times 10^{-3}$ | 0.9420 | $5.776\times 10^{-2}$ | $2.043\times 10^{-2}$ |
| `conv2_Re80_N192_dt020` | 64 | $192^2$ | 0.020 | 80 | 0.01 | $8.01\times 10^{-3}$ | 0.9630 | $5.809\times 10^{-2}$ | $1.910\times 10^{-2}$ |

Halving $\Delta t$ ($0.025 \to 0.0125$) shifts $F_t$ by $0.52\%$, $E_p$ by $1.85\%$, and $E_{u0}$ by $0.77\%$; refining spatial resolution $2\times$ ($96^2 \to 192^2$) keeps $E_p$ within $0.003\%$ and $F_t$ within $0.36\%$.

---

## 3. Direct 4-Mode Waleffe PDE Measurements

### 3.1 Transitional Threshold & Barotropic Screening ($\alpha_0 = 0.01$ vs. $\alpha_0 = 0$)
At $L = 80, N = 128, \alpha = 0.01$, sustained turbulence undergoes a subcritical threshold bracketed in **$Re_c \in (72, 74)$**:

| Run Tag | $L$ | $N$ | $Re$ | $\alpha_0$ | $t_{\max}$ | $F_t$ | $E_p$ | $E_{u0}$ | $E_{u0}(k_1)$ | $E_{u0}(k_1)/S_q(k_1)$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `wf_L80_Re66` | 80 | $128^2$ | 66 | 0.01 | 1000 | 0.0000 | $4.90\times 10^{-7}$ | $4.90\times 10^{-7}$ | — | — |
| `wf_L80_Re70` | 80 | $128^2$ | 70 | 0.01 | 1200 | 0.0000 | $5.38\times 10^{-7}$ | $5.38\times 10^{-7}$ | — | — |
| `wf_L80_Re72` | 80 | $128^2$ | 72 | 0.01 | 850 | 0.0000 | $5.19\times 10^{-6}$ | $4.04\times 10^{-6}$ | — | — |
| `wf_L80_Re74` | 80 | $128^2$ | 74 | 0.01 | 1200 | **0.7191** | $3.538\times 10^{-2}$ | $1.460\times 10^{-2}$ | $9.616\times 10^{-4}$ | **5.30** |
| `wf_L80_Re77` | 80 | $128^2$ | 77 | 0.01 | 850 | **0.8505** | $4.703\times 10^{-2}$ | $1.761\times 10^{-2}$ | $1.289\times 10^{-3}$ | 5.29 |
| `wf_L80_Re80` | 80 | $128^2$ | 80 | 0.01 | 1000 | **0.9662** | $5.657\times 10^{-2}$ | $1.808\times 10^{-2}$ | $4.643\times 10^{-4}$ | 5.93 |
| `wf_L80_Re74_a0zero` | 80 | $128^2$ | 74 | **0.00** | 950 | **0.9264** | $6.019\times 10^{-2}$ | $2.624\times 10^{-2}$ | $2.622\times 10^{-3}$ | **10.03** |
| `wf_L128_N256_Re74` | 128 | $256^2$ | 74 | 0.01 | 450 | **0.1353** | $6.910\times 10^{-3}$ | $3.111\times 10^{-3}$ | $5.388\times 10^{-4}$ | 3.50 |

Comparing `wf_L80_Re74` ($\alpha_0 = 0.01$) directly against `wf_L80_Re74_a0zero` ($\alpha_0 = 0$, keeping $\alpha_1 = \alpha_2 = \alpha_3 = 0.01$ identical) confirms the barotropic screening prediction: below $k_* = \sqrt{\alpha_0 \text{Re}} = 0.860$, removing $\alpha_0$ boosts $E_{u0}(k_1 = 0.0785)$ by **$2.73\times$**, the TKE-normalized barotropic transfer ratio $E_{u0}(k_1)/S_q(k_1)$ by **$1.89\times$** ($5.30 \to 10.03$), total $E_{u0}$ by **$1.80\times$**, and $F_t$ from $0.7191$ to $0.9264$.

### 3.2 Lag-Scaling & Noise-Separation Diagnostic (Withdrawal of the $\alpha \approx 2$ Noise-Scaling Claim)
In our original submission, $M_2^{\text{var}}(q_\ell) = \text{Var}(\Delta q_\ell \mid q_\ell)/\Delta\tau$ at $\Delta\tau \in \{2, 4, 8\}$ gave $M_2^{\text{var}} \propto q_\ell^{1.968 \pm 0.020}$ ($\ell = 6, \Delta\tau = 2$), while its prefactor grew roughly linearly with $\Delta\tau$ ($\approx 4.5\times$ from $\Delta\tau = 2$ to $8$). As rightly pointed out in review, linear growth of $\text{Var}(\Delta q)/\Delta\tau$ with $\Delta\tau$ means $\text{Var}(\Delta q) \propto (\Delta\tau)^2$—the signature of smooth short-time evolution ($\Delta q \approx \dot{q}\,\Delta\tau$) rather than a diffusive stochastic noise amplitude ($\text{Var}(\Delta q) \propto \Delta\tau$).

To test directly whether a genuine diffusive noise regime ($\text{Var} \propto \Delta\tau$) can be separated at longer lags or after subtracting resolved deterministic drift, we ran three extended snapshot-dumping 4-mode Waleffe simulations (`wf_L80_Re74_long`, $L=80, N=128, Re=74, T=2200$, 2001 snapshots at $\Delta t_s = 1.0$; `wf_L80_Re77_long`, $T=1800$, 1601 snapshots; and larger-domain `wf_L128_N192_Re75_long`, $L=128, N=192, Re=75, T=950$, 801 snapshots) and analyzed both:
1. **Raw conditional increment variance** $V(q_0, \Delta\tau) = \text{Var}(q_\ell(t+\Delta\tau) - q_\ell(t) \mid q_\ell(t) = q_0)$ and its local lag-scaling exponent $\gamma_{\text{lag}}(\Delta\tau) = d\log V / d\log \Delta\tau$ across $\Delta\tau \in [1, 256]$;
2. **Deterministic-drift-subtracted Green–Kubo residual** $W_\ell(\mathbf{x}, t; \Delta\tau) = \sum_{j=0}^{m-1} \delta R_\ell(\mathbf{x}, t + j\Delta t_s)$, where $\delta R_\ell = \Delta q_\ell - [f(q_\ell) + D\nabla^2 q_\ell - c_{\text{adv}}\mathbf{u}_{0,\ell}\cdot\nabla q_\ell]\Delta t_s$ removes a fitted cubic local drift, diffusion, and barotropic advection;
3. **Non-overlapping top-hat box averages** $q_B(t)$ of physical cell width $B \in [5, 32]$;
4. **White-noise and colored-noise benchmarks** using the exact same script ([analyze_noise_lags.py](file://analyze_noise_lags.py)) on 2D RFT snapshots (`rft_dp`, $L=128, r=0.380, \Delta t_s = 0.2$ and $1.0$, exact $\alpha_{\text{true}} = 1$) and live offline synthetic SDE controls (`white_alpha1`, `white_alpha2`, `colored_tau10_alpha2`).

**Table 3.2a — Lag-scaling exponent $\gamma = d\log\text{Var}/d\log\Delta\tau$ and apparent $q$-slope $\alpha(\Delta\tau)$ in 4-mode Waleffe PDE (`wf_L80_Re74_long`, $\ell = 6.0, T = 2000$) vs. white-noise 2D RFT control (`rft_dp`, $\ell = 6.0, \Delta t_s = 0.2, \alpha_{\text{true}} = 1$):**

| Waleffe `wf_L80_Re74_long` ($\ell = 6$) $\Delta\tau$ | $\alpha_{\text{raw}}$ | $\gamma_{\text{core}}$ ($q \approx 0.04$) | $\gamma_{\text{front}}$ ($q \approx 5\times 10^{-3}$) | $\gamma_{W,\text{tot}}$ (residual) | 2D RFT Control ($\ell = 6$) $\Delta\tau$ | $\alpha_{\text{raw}}$ | $\gamma_{\text{core}}$ | $\gamma_{W,\text{tot}}$ |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 2.0 | 1.973 | **1.99** | **2.03** | **1.99** | 0.4 | 1.519 | **0.98** | **0.98** |
| 4.0 | 1.972 | **1.98** | **2.07** | **1.97** | 0.8 | 1.527 | **0.98** | **0.98** |
| 8.0 | 1.974 | **1.91** | **2.13** | **1.89** | 1.6 | 1.466 | **0.96** | **0.96** |
| 16.0 | 1.997 | 1.65 | 2.25 | 1.63 | 3.2 | 1.383 | **0.99** | **0.99** |
| 32.0 | 2.050 | 1.15 | 2.26 | 1.22 | 4.8 | 1.292 | **0.95** | **1.00** |
| 48.0 | 2.044 | 0.73 | 2.17 | 0.90 | 6.4 | 1.236 | **0.95** | **1.03** |
| 64.0 | 1.933 | 0.26 | 2.23 | 0.49 | 9.6 | 1.047 | 0.80 | **1.00** |
| 96.0 | 1.642 | 0.00 | 2.54 | 0.18 | 12.8 | 0.759 | 0.50 | **0.99** |
| 128.0 | 0.969 | 0.13 | 1.82 | 0.18 | 19.2 | 0.382 | 0.63 | 1.07 |
| 192.0 | 0.244 | 0.10 | 0.50 | 0.51 | 25.6 | 0.170 | 0.45 | 1.10 |

**Four quantitative findings from this test:**
1. **No diffusive ($\text{Var} \propto \Delta\tau$) regime exists at mesoscopic scales in 4-mode Waleffe flow:** Across all filter widths $\ell \in \{0, 2, 4, 6, 8, 12\}$ in `wf_L80_Re74_long`, all $\ell \in \{0, 4, 6, 8\}$ in `wf_L80_Re77_long`, and all $\ell \in \{4, 6, 8, 12, 16\}$ in `wf_L128_N192_Re75_long`, $\gamma_{\text{core}}$ and $\gamma_{W,\text{tot}}$ roll monotonically from $\approx 2.0$ (smooth ballistic at $\Delta\tau \le 8$) through a single rounded turnover ($\Delta\tau \approx 32\text{–}48$) directly to stationary saturation ($\gamma \to 0$ at $\Delta\tau \ge 64\text{–}96$), with **no flat $\gamma \approx 1$ plateau**. Meanwhile, in the front bins ($q \approx 5\times 10^{-3}$) where $\alpha$ was fitted, $\gamma_{\text{front}}$ stays super-ballistic ($2.0\text{–}2.5$) up to $\Delta\tau = 96$ (as turbulent fronts invade initially quiescent points) before plunging to $\le 0.5$ as $\alpha(\Delta\tau)$ drifts monotonically from $\approx 2$ to $\approx 0$. Non-overlapping top-hat boxes show the identical ballistic-to-saturation rollover with no diffusive plateau (e.g., $L = 128, B = 32.0$: $\gamma_{\text{tot}} = 1.99 \to 1.89 \to 1.66 \to 1.34 \to 1.10 \to 0.78 \to 0.50 \to 0.34$).
2. **Coherent internal dynamics dominate $\partial_t q_\ell$ (even in a 2-field $(q, u_1)$ closure):** Globally, a one-field deterministic closure $f(q_\ell) + D\nabla^2 q_\ell - c_{\text{adv}}\mathbf{u}_{0,\ell}\cdot\nabla q_\ell$ explains only $R^2 = 0.0097$ of $\partial_t q_\ell$ variance at $\ell = 6, Re = 74$ ($0.0067$ at $Re = 77$, $0.0245$ at $L = 128, Re = 75$; $0.071$ unfiltered at $\ell = 0$). Adding Benavides & Barkley's baroclinic shear field $u_{1,\ell}$ (terms $u_1, u_1 q, u_1 q^2, u_1^2 q$ via `--dump4` and `--two_field_u1` on `wf_L80_Re74_u1` and `wf_L128_N192_Re74_u1`) boosts global $R^2$ substantially—from $0.0137 \to 0.0817$ at $L = 80, \ell = 6$ ($0.0413 \to 0.1074$ at $L = 128, \ell = 6$; front $R^2$: $0.236 \to 0.261$ at $L = 80$ and $0.206 \to 0.284$ at $L = 128$)—but still leaves $\sim 90\%$ of global $\partial_t q_\ell$ variance unexplained. Because unresolved 3D streak/roll/band oscillations persist, the residual autocorrelation $C_R(s)$ retains a strong negative anti-correlation lobe ($\min C_R = -0.186$ at $\ell = 6, Re = 74$; $-0.227$ at $Re = 77$; $-0.270$ at $\ell = 16, L = 128$; $-0.163$ to $-0.168$ even in the 2-field $(q, u_1)$ residual; and $-0.21$ to $-0.25$ across Fourier shells $k = 0.079\text{–}1.257$), preventing the Green–Kubo integral $\text{Var}(W_\ell)/\Delta\tau$ from forming a diffusive plateau ($\gamma_{W2} = 1.99 \to 1.89 \to 1.62 \to 1.22 \to 0.96 \to 0.69 \to 0.57$ at $L = 80, \ell = 6$).
3. **Positive causal front diffusivity & barotropic advection in fronts (separate from noise):** Conditioning on laminar–turbulent front bins ($q_\ell \in [3\times 10^{-4}, 1.5\times 10^{-2}]$) at $\ell = 6, Re = 74$ (`deep_diagnostics.json`), the joint causal regression $\Delta q_\ell/\Delta\tau \sim c_0 + c_1 q_\ell + c_2 q_\ell^2 + D_{\text{joint}}\nabla^2 q_\ell - c_{\text{adv}}\mathbf{u}_{0,\ell}\cdot\nabla q_\ell$ explains $R^2 = 0.239$ of front variance with strong barotropic advection ($c_{\text{adv}} = +0.879$; $+0.798$ at $\ell = 4$, $+1.005$ at $\ell = 8$) and positive diffusivity $D_{\text{joint}} = +0.204$ (univariate causal $D_{\text{uni}} = +0.499$; in core bins $q_\ell \ge 0.035$, causal univariate $D_{\text{uni}} = +0.024$ removes the negative endpoint-Laplacian artifact $D_{\text{endpt}} = -0.098$, while $D_{\text{joint}} = -0.039$ with $R^2 = 0.009$).
4. **White-noise vs. colored-noise controls & Gaussian-tail bias:** In the 2D RFT white-noise control ($\alpha_{\text{true}} = 1$, Table 3.2a), $\gamma_{W,\text{tot}} = 0.96\text{–}1.03$ forms a crisp diffusive plateau over more than a decade in $\Delta\tau$; likewise, our live synthetic SDE controls ([analyze_noise_lags.py](file://analyze_noise_lags.py)) recover $\alpha = 0.989, \gamma = 0.99$ for white $\alpha = 1$ noise and $\alpha = 1.985, \gamma = 0.99$ for white $\alpha = 2$ noise, whereas smooth colored noise with $\tau_c = 10 \sim \tau_{\text{rel}} \approx 17$ reproduces the ballistic-to-rollover curve ($\gamma = 1.98 \to 1.85 \to 1.44 \to 1.02$ with drifting $\alpha$). In addition, the 2D RFT control exposes a methodological artifact of Gaussian filtering: even for exact $\alpha_{\text{true}} = 1$ white noise, Gaussian filtering at $\ell = 4\text{–}6$ lifts apparent low-$q$ exponents to $\alpha \approx 1.38\text{–}1.53$ because squaring the Gaussian kernel in front tails scales as $[G_\ell]^2 \propto G_\ell^2$, whereas non-overlapping top-hat boxes avoid tail squaring ($B = 16$: $\alpha = 0.90\text{–}0.92$, $\gamma = 0.90\text{–}0.92$).
5. **Binary turbulent area-fraction coarse-graining (`ρ = 1[q > q_th]`):** To test whether continuous core amplitude oscillations masked a diffusive regime in the actual DP order parameter, we also coarse-grained the binary active indicator $\rho(\mathbf{x}, t) = \mathbf{1}[q(\mathbf{x}, t) > q_{\text{th}}]$ ($q_{\text{th}} \in \{0.005, 0.01\}$, Gaussian $\ell \in \{4, 6, 8\}$ and top-hat boxes $B \in \{5, 10, 20\}$ on `wf_area_Re74`, $L = 80, T = 1200$, `analyze_noise_lags.py --area_fraction`). Thresholding removes internal core streak-roll oscillations, eliminating the negative derivative autocorrelation lobe ($\min C_{\dot{\rho}}$ drops from $-0.186$ for continuous $q_\ell$ to $-0.021$ at $\ell = 6, q_{\text{th}} = 0.01$) and shortening $\tau_{\dot{\rho}}(1/e)$ from $12.0$ to $5.0$. Even so, short lags ($\Delta\tau = 2\text{–}16$) remain super-diffusive ($\gamma = 1.46\text{–}1.84$) due to smooth front motion, and by the lag window where unconditional $\gamma_{\text{tot}}$ nears $1.0\text{–}1.1$ ($\Delta\tau = 48\text{–}128$), local conditional variance at $\rho \approx 0.25$ is already saturating ($\gamma_{0.25}: 1.16 \to -0.15$) while apparent $\alpha(\Delta\tau)$ drops through $0$ to negative values ($-0.02$ to $-0.57$), in contrast to the white-noise RFT binary indicator control (`rft_area_ctrl`, where $\gamma = 0.88\text{–}0.97$ with positive $\alpha \approx 0.8\text{–}1.0$ at $\Delta\tau = 0.8\text{–}4.8$).

**Conclusion on noise scaling:** Because no diffusive ($\text{Var} \propto \Delta\tau$) regime is separated in these simulations, **we withdraw the $\alpha \approx 2$ noise-scaling claim and all conclusions about measured intra-patch stochastic noise.** Direct extraction of an effective white-noise amplitude $\Gamma(q)$ from planar Waleffe PDEs remains an open problem requiring much larger spatial cells and domains than $L \le 128$.

### 3.3 Completed and Expanded Isolated Turbulent Patch Decay Ensemble
To probe discrete localized-patch collapse and proliferation ($L = 48, N = 64$, `amp = 0.55`, horizon $T = 300$, $\alpha_0 = \alpha = 0.01$), we corrected the truncated run `patch_Re84_s7_ts.csv` (which originally stopped at $t = 5$ without a summary file and had been mistakenly counted as surviving to $t = 300$):
- **Audit of original files (excluding incomplete `s7`, 54 complete runs):** at $Re = 84$, $2/6$ seeds survive, giving $\lambda_d = (4.57 \pm 2.29)\times 10^{-3}$ (above $(3.89 \pm 1.74)\times 10^{-3}$ at $Re = 80$, $5.65\times$ drop from $Re = 60$).
- **Completing `patch_Re84_s7` and adding `patch_Re84_s8` (balanced 8 seeds/$Re$, 56 complete runs):** re-running `seed = 8407` reproduces the original $t = 0, 5$ rows bit-for-bit and survives to $t = 300$ ($F_t(300) = 0.982$, $E_p(300) = 6.01\times 10^{-2}$); `seed = 8408` also survives ($F_t(300) = 0.968$). On the balanced 8-seed/$Re$ set, $Re = 84$ yields $4/8$ surviving and $\lambda_d = (2.71 \pm 1.36)\times 10^{-3}$ ($9.5\times$ drop from $(2.58 \pm 0.91)\times 10^{-2}$ at $Re = 60$; the exact original 55-run indices with `s7` completed yield $3/7$, $\lambda_d = (3.40 \pm 1.70)\times 10^{-3}$, $dF_t/dt = +4.16\times 10^{-3}$).
- **Expanded balanced 32-seed/$Re$ ensemble (224 complete runs, `s1..s32` at every $Re$, all strictly asserted $t_{\text{end}} = 300$ in `compile_results.py`):**

| $Re$ | Surviving ($T=300$) | Surv. Frac. (95% Wilson CI) | Mean / Max Decay Time | $T=300$ Effective Hazard $\lambda_d \pm \text{SE}$ | Surviving Growth $dF_t/dt$ |
| :---: | :---: | :---: | :---: | :---: | :---: |
| 60 | 0 / 32 | 0.000 [0.000, 0.107] | 37.2 / 50.0 | $(2.689 \pm 0.475)\times 10^{-2}$ | — |
| 64 | 0 / 32 | 0.000 [0.000, 0.107] | 44.5 / 70.0 | $(2.246 \pm 0.397)\times 10^{-2}$ | — |
| 68 | 0 / 32 | 0.000 [0.000, 0.107] | 52.0 / 75.0 | $(1.922 \pm 0.340)\times 10^{-2}$ | — |
| 72 | 0 / 32 | 0.000 [0.000, 0.107] | 57.5 / 90.0 | $(1.739 \pm 0.307)\times 10^{-2}$ | — |
| 76 | 1 / 32 | 0.031 [0.006, 0.157] | 68.2 / 205.0 | $(1.284 \pm 0.231)\times 10^{-2}$ | $+3.562\times 10^{-3}$ |
| 80 | 11 / 32 | 0.344 [0.204, 0.517] | 80.7 / 140.0 | $(4.204 \pm 0.917)\times 10^{-3}$ | $+3.931\times 10^{-3}$ |
| 84 | 20 / 32 | 0.625 [0.453, 0.771] | 84.6 / 140.0 | $(1.711 \pm 0.494)\times 10^{-3}$ | $+4.194\times 10^{-3}$ |

**Important statistical and physical caveats:**
1. Across $Re \in [60, 84]$, the $T=300$ effective decay hazard drops monotonically by **$15.7\times$** ($2.69\times 10^{-2} \to 1.71\times 10^{-3}$), mean decay time of collapsing patches climbs monotonically from $37.2$ to $84.6$, and survival fraction climbs from $0/32$ ($Re \le 72$) to $1/32$ ($Re = 76$), $11/32$ ($Re = 80$), and $20/32$ ($Re = 84$). With 32 seeds per $Re$, the decrease from $Re = 80$ to $Re = 84$ is statistically resolved (exact two-sided conditional Poisson test on $\lambda_d$: $p = 0.0127$, $2.39\sigma$; exact Fisher test on survival fraction: $p = 0.0446$), though intermediate adjacent subcritical pairs ($Re = 60, 64, 68, 72$) still have overlapping error bars.
2. All observed collapses occur during $t \in [25, 205]$, whereas every surviving run at $Re \ge 76$ proliferates to fill the $L = 48$ box by $T = 300$ ($F_t(300) \in [0.717, 0.996]$). Even conditioned strictly on patches surviving past the initial transient $t_0 = 80$, post-$t_0$ collapse fractions still drop cleanly with $Re$ ($3/3$ at $Re = 72$, $3/4$ at $Re = 76$, $9/20$ at $Re = 80$, $4/24$ at $Re = 84$). Extending four surviving $L = 48$ seeds (`Re = 76 s1`, `Re = 80 s4, s7`, `Re = 84 s7`) to $T = 600$ confirms zero late decays once box-filled ($F_t(600) = 0.948\text{–}0.987$), and a 4$\times$-area domain check ($L = 96, N = 128$, matched $\Delta x = 0.75$, 6 seeds at $Re = 76, 80, 84$) confirms localized proliferation without box-filling (`Re = 84 s1` reaches $F_t(300) = 0.553$ while $5/6$ collapse). Accordingly, $\lambda_d = n_{\text{dec}} / (\sum t_{\text{dec}} + n_{\text{surv}} T)$ is explicitly a **horizon-$T=300$ right-censored effective decay hazard** combining initial patch collapse and early decay, rather than a horizon-independent asymptotic single-puff Poisson rate.

---

## 4. $(2+1)$D RFT Verification & Direct Coupled Barotropic Flow Test

### 4.1 Pure $(2+1)$D RFT Criticality & Finite-Size Convergence ($L = 128 \to 256 \to 512$)
In dimensionless RFT units ($D = 1, u = 1, \Gamma = 1, \Delta x = 1, \Delta t = 0.2$), our scan over $r \in [0.320, 0.480]$ at $L = 256$ (`ens = 6, T = 600`) brackets the critical point between $r = 0.356$ ($\delta = 0.6245 \pm 0.0022$, curvature $-0.0062$, subcritical) and $r = 0.360$:

| $r$ ($L=256, \Delta t=0.2$) | $\delta_{[40,550]} \pm \text{SE}$ | $\delta_{\text{early}} / \delta_{\text{late}}$ | Log-Log Curv. | $q_{\text{late}}$ | Active Frac. |
| :---: | :---: | :---: | :---: | :---: | :---: |
| 0.340 | $2.3602 \pm 0.0364$ | $1.055 / 3.522$ | $-1.082$ | 0.00021 | 0.0012 |
| 0.352 | $0.9499 \pm 0.0082$ | $0.700 / 1.193$ | $-0.230$ | 0.00457 | 0.0257 |
| 0.356 | $0.6245 \pm 0.0022$ | $0.622 / 0.629$ | $-0.0062$ | 0.01007 | 0.0558 |
| 0.359 | $0.4773 \pm 0.0033$ | $0.550 / 0.367$ | $+0.0849$ | 0.01523 | 0.0841 |
| **0.360** | **$0.4589 \pm 0.0017$** | **$0.493 / 0.454$** | **$+0.0094$** | 0.01766 | 0.0972 |
| 0.361 | $0.3743 \pm 0.0035$ | $0.510 / 0.268$ | $+0.0881$ | 0.02051 | 0.1119 |
| 0.380 | $0.0846 \pm 0.0021$ | $0.197 / 0.029$ | $+0.0607$ | 0.05606 | 0.2902 |
| 0.400 | $0.0232 \pm 0.0014$ | $0.083 / -0.005$ | $+0.0338$ | 0.08836 | 0.4290 |
| 0.480 | $-0.0031 \pm 0.0004$ | $-0.007 / -0.003$ | $-0.0021$ | 0.19069 | 0.7307 |

- **Critical decay exponent $\delta$:** At $r = 0.360$, $\delta = 0.4589 \pm 0.0017$ (late window $0.454$), matching $(2+1)$D DP $\delta_{\text{DP}} = 0.4505$ within $1.9\%$ ($0.8\%$ late).
- **Supercritical order-parameter exponent $\beta$:** Fitting $q_{\text{late}} \propto (r - r_c)^\beta$ for $r \ge r_c + 0.004$ ($r \le 0.480$) yields $\beta = 0.640 \pm 0.023$ ($R^2 = 0.9949$) at $r_c = 0.360$ and $\beta = 0.606 \pm 0.029$ ($R^2 = 0.9912$) at $r_c = 0.361$ (vs. exact $(2+1)$D DP $\beta_{\text{DP}} = 0.5834$; using $r_c = 0.356$ gives $\beta = 0.697 \pm 0.019$).
- **Finite-size & timestep convergence:** Across $L = 128 \to 256 \to 512$ ($\Delta t = 0.2$): at $r = 0.361$, $q_{\text{late}} = 0.02057 \to 0.02051 \to 0.02029$ and $\delta = 0.5015 \to 0.3743 \to \mathbf{0.4768}$ ($L = 512$); at $r = 0.400$, $q_{\text{late}} = 0.08696 \to 0.08836 \to \mathbf{0.08917}$ ($2.5\%$ spread across $16\times$ area). Halving $\Delta t$ ($0.2 \to 0.1$) in the first-order Dornic split-step scheme shifts the non-universal bare critical point $r_c(\Delta t)$ downward by $O(\Delta t)$, moving fixed $r = 0.361$ supercritical ($q_{\text{late}} = 0.1163$).

### 4.2 Direct Coupled Barotropic Flow Test ($\alpha_0 = 0.01$ vs. $\alpha_0 = 0$)
Coupling the 2D barotropic vorticity PDE $(\partial_t + \alpha_0 - \nu_0\nabla^2)\omega_0 = c_{\text{flow}}\partial_x\partial_z q$ ($\nu_0 = 0.015, L = 256, \Delta t = 0.2$) into `rft_dp.c` directly tests the $\alpha_0 > 0$ vs. $\alpha_0 = 0$ dichotomy:

| Coupling ($c_{\text{flow}}$) | $r$ | $\alpha_0 = 0.01$: $\delta$ | $\alpha_0 = 0.01$: $q_{\text{late}}$ | $\alpha_0 = 0.01$: $E_{u0}$ | $\alpha_0 = 0.0$: $\delta$ | $\alpha_0 = 0.0$: $q_{\text{late}}$ | $\alpha_0 = 0.0$: $E_{u0}$ | $E_{u0}$ Ratio |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 4.0 | **0.280** | **4.524** (sub) | **0.00000** | $1.0\times 10^{-5}$ | **$-0.318$** (super) | **0.02567** | **0.2516** | **$25{,}160\times$** |
| 4.0 | **0.320** | **1.457** (sub) | **0.00199** | 0.01356 | **$-0.486$** (super) | **0.12363** | **0.7475** | **$55.1\times$** |
| 4.0 | 0.356 | $+0.0001$ | 0.06760 | 0.26125 | $-0.232$ | 0.14416 | 0.7567 | $2.90\times$ |
| 4.0 | 0.361 | $-0.056$ | 0.07621 | 0.28281 | $-0.251$ | 0.14672 | 0.7475 | $2.64\times$ |
| 4.0 | 0.380 | $-0.030$ | 0.09864 | 0.33257 | $-0.174$ | 0.15612 | 0.7427 | $2.23\times$ |
| 2.0 | 0.361 | $+0.314$ | 0.02996 | 0.04378 | $+0.078$ | 0.04405 | 0.1610 | $3.68\times$ |

With $\alpha_0 = 0.01$, barotropic coupling shifts $r_c$ modestly ($0.360 \to \sim 0.33\text{–}0.34$ at $c_{\text{flow}} = 4.0$), leaving $r = 0.280$ and $r = 0.320$ subcritical. Setting $\alpha_0 = 0$ removes the IR cutoff, shifts the transition well below $r = 0.280$, and pumps an $O(1)$ macro-scale barotropic condensate ($E_{u0} = 0.25\text{–}0.76$), consistent with $[g_{\text{adv}}(\alpha_0 = 0)] = +1$ vs. $[g_{\text{adv}}(\alpha_0 > 0)] = -1$. *(Numerical disclosure: at strong coupling `cflow = 4.0`, the pointwise upwind positivity clamp $|v| \le 1.0$ in `rft_dp.c` activates frequently, introducing upwind numerical diffusivity $D_{\text{num}} \sim O(0.5)$ and clamped velocity divergence that contribute to the downward $r_c$ shift for both $\alpha_0$, while the $55\times\text{–}25{,}160\times$ $E_{u0}$ condensate jump at $\alpha_0 = 0$ comes directly from the exact unclamped spectral IR barotropic vorticity equation.)*

---

## 5. Literature & Honest Scope

### 5.1 Primary Sources
- **Chantry, Tuckerman & Barkley (2017)**, *Universal continuous transition to turbulence in a planar shear flow*, J. Fluid Mech. 824, R1 (`arXiv:1704.03567`): established the 4-mode planar Waleffe model and numerically measured $(2+1)$D DP exponents in large-domain DNS ($L \sim O(10^3)$).
- **Benavides & Barkley (2025/2026)**, *Model for transitional turbulence in a planar shear flow*, Proc. R. Soc. A 481:20250391 (`arXiv:2309.12879v3`, Eqs. 1–3, 20a–20f, §6): derived the deterministic wall-normal projected barotropic–baroclinic closure used as the starting point for our symbolic elimination and Gaussian RG power counting, and left the stochastic / DP-universality closure open.
- **Eyink & Goldenfeld (2025)**, *Beyond chaos: fluctuations, anomalies and spontaneous stochasticity in fluid turbulence*, Phil. Trans. R. Soc. A (`arXiv:2512.24469`): reviews effective stochastic field theories and RFT in transitional turbulence.
- **Ayats, Klotz & Hof (2025)** (`arXiv:2501.08014`) & **Kashyap et al. (2024)** (`arXiv:2407.04993`): related transitional shear-flow front/band dynamics.
- *Classical framework attributions:* MSRJD functional formalism, $(2+1)$D Reggeon Field Theory / DP universality exponents ($\delta_{\text{DP}} = 0.4505, \beta_{\text{DP}} = 0.5834$), and Dornic–Chaté–Muñoz (2005) square-root-noise split-step integration.

### 5.2 Scope, Weakest Steps & What Remains Open
- **Scope:** Our PDE simulations use the 4-wall-normal-mode Galerkin truncation of planar Waleffe flow (Chantry et al. 2017), not un-truncated 3D no-slip Couette/Poiseuille DNS, and our RG analysis is Gaussian power counting for an assumed stochastic activity PDE rather than a first-principles derivation of that SPDE from Navier–Stokes.
- **Weakest steps:**
  1. **No separated diffusive noise regime in mesoscopic PDE coarse-graining:** As demonstrated in Section 3.2, at $L \le 128$, $\ell \le 16$, and top-hat boxes $B \le 32$, $\text{Var}(\Delta q_\ell \mid q_0)$ and the drift-subtracted Green–Kubo residual $\text{Var}(W_\ell \mid q_0)$ transition directly from ballistic ($\propto \Delta\tau^2$) to stationary saturation without a $\text{Var} \propto \Delta\tau$ plateau; thus we do **not** measure an effective noise amplitude or noise exponent $\alpha$ from the Waleffe PDE.
  2. **Horizon-dependent box-filling in the patch ensemble:** Surviving isolated patches at $Re \ge 76$ grow to fill the $L = 48$ box by $T = 300$, so $\lambda_d$ is a right-censored $T = 300$ effective decay hazard rather than a horizon-independent single-puff Poisson rate.
  3. **Coupled-RFT upwind clamp:** At `cflow = 4.0`, the pointwise CFL clamp $|v| \le 1.0$ in `rft_dp.c` adds numerical diffusivity $D_{\text{num}} \sim O(0.5)$ and clamped divergence contributing to the downward $r_c$ shift, and halving $\Delta t$ shifts bare $r_c(\Delta t)$ by $O(\Delta t)$.
- **Still open:** Controlled coarse-graining derivation of the decay rate, reproduction rate, and effective demographic noise amplitude $\Gamma_1$ directly from the fluid equations; observing a genuine diffusive ($\text{Var}(\Delta q) \propto \Delta\tau$) noise scaling in ultra-large-domain planar Waleffe DNS ($L \gtrsim 500\text{–}2000$); and settling the exact asymptotic universality class (or condensate/first-order behavior) of the unscreened $\alpha_0 = 0$ coupled system as $\Delta t \to 0, L \to \infty$.

---

## 6. Offline Reproduction

All symbolic derivations, C validation benchmarks, live synthetic white-vs-colored SDE controls, and offline summary/assertion checks reproduce cleanly on 1 core in `< 40 s`:
```bash
bash reproduce.sh --offline
```
Full regeneration of extended lag-scaling dumps uses:
```bash
./waleffe4_sim --Nx 128 --Nz 128 --Lx 80 --Lz 80 --Re 74 --alpha 0.01 --dt 0.025 --t_burn 200 --t_total 2200 --t_samp 1.0 --seed 42 --out wf_L80_Re74_long --dump wf_L80_Re74_long.bin
python3 analyze_noise_lags.py wf_L80_Re74_long.bin --Nx 128 --Nz 128 --Lx 80 --Lz 80 --dt_samp 1.0 --ells 0,2,4,6,8,12 --out data/wf_L80_Re74_long_lags.json
```
and each isolated patch seed uses:
```bash
./waleffe4_sim --test patch --Nx 64 --Nz 64 --Lx 48 --Lz 48 --Re <Re> --alpha 0.01 --dt 0.025 --t_burn 20 --t_total 300 --t_samp 5 --amp 0.55 --seed $((Re*100 + s)) --out data/patch_Re${Re}_s${s}
```
Files included: `sympy_rg_check.py`, `rg_derivation.json`, `waleffe4_sim.c`, `rft_dp.c`, `analyze_noise_lags.py`, `compile_results.py`, `results_summary.json`, `reproduce.sh`, `solution.md`, `result.json`, `ISSUE.md`, `RESPONSE.md`, and `data/` (compact CSV/JSON summaries).
