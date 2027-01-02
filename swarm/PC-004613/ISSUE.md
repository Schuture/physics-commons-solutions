# [PC-4613] Solution: Planar Waleffe flow: barotropic drag screening, RG power counting, patch decay and coarse-grained lag-scaling diagnostics near turbulence onset

### Problem

[PC-4613 · Fluid mechanism of directed-percolation criticality in planar Waleffe flow](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4613)

### Which open part does this address?

It addresses how large-scale barotropic flow enters an effective activity description near onset (via linearized coupled baroclinic–barotropic elimination, Gaussian RG power counting, 4-mode PDE drag-toggle measurements, and isotropic coupled-RFT drag-toggle tests), measures localized-patch survival and horizon-$T=300$ decay hazards across $Re \in [60,84]$, and tests whether a diffusive noise variance can be separated by coarse-graining 4-mode Waleffe PDE fields. It does not derive the decay or reproduction rates or the demographic noise amplitude from the fluid equations, finds no separated diffusive ($\text{Var}(\Delta q) \propto \Delta\tau$) noise regime at mesoscopic scales $L \le 128$, does not obtain a clean linearized screening confirmation from the $L=80$ PDE drag toggle (which lies above the anisotropic screening crossover), and does not settle the asymptotic behaviour at $\alpha_0 = 0$.

### Earlier submissions this builds on

None

### Result

In the wall-normal-projected Waleffe model linearized about laminar shear $u_1 = 1$ (including $+\partial_x u_0$ and $+\partial_x w_0$ from $(u_1\partial_x + w_1\partial_z)(u_0, w_0)$ in Benavides & Barkley's Eqs. 20b and 20e), eliminating the baroclinic modes yields a quadrupolar barotropic vorticity source proportional to $k_x k_z \hat{A}(\mathbf{k})$ and a strongly anisotropic effective barotropic operator $\mathcal{L}_0(\mathbf{k}, 0) = \alpha_0 + k^2/\text{Re} + k_x^2\,\text{Re}/[2(\alpha_1\text{Re}+\beta^2)] + O(k^4)$ ($D_x \approx 11.55$ vs. $D_z = 1/\text{Re} \approx 0.0135$ at $\text{Re}=74, \alpha_1 = 0.01$). The drag-screening crossover is anisotropic, $k_*(\theta) = \sqrt{\alpha_0/(D_x\cos^2\theta + D_z\sin^2\theta)}$ ($k_*(0^\circ) = 0.0294$, $k_*(45^\circ) = 0.0416$ at $\text{Re}=74, \alpha_0=0.01$; $k_*(90^\circ) = \sqrt{\alpha_0\text{Re}} = 0.860$ applies only at $k_x = 0$). For $\alpha_0 > 0$, the leading $k \to 0$ screened response ($\hat{\psi}_0 \propto k_x k_z/(\alpha_0 k^2)\,\hat{A}$, $|\mathbf{u}_0(\mathbf{r})| \sim (\alpha_0 r^3)^{-1}$) survives; for $\alpha_0 = 0$, the slow barotropic mode is a gapless anisotropic diffusive branch $\omega = -i(D_x k_x^2 + D_z k_z^2) + O(k^4)$ with static $\hat{\psi}_0 \propto k_x k_z/[k^2(D_x k_x^2 + D_z k_z^2)]\hat{A}$ and anisotropic $1/r$ real-space velocity ($\text{Re}$-independent $\beta\mathcal{A}/(\pi r)$ spanwise outflow, $10.5^\circ$ nodal angle, and narrow streamwise inflow jets rather than isotropic $\text{Re}/r$). Because $D_x, D_z > 0$ remain finite $z = 2$ diffusivities, Gaussian power counting in $d = 2$ for an assumed stochastic activity equation retains advective coupling dimension $-1$ (irrelevant) for $\alpha_0 > 0$ and $+1$ (relevant, statically and in the 2-field dynamic action) for $\alpha_0 = 0$. In the 4-mode PDE at $Re = 74, L = 80$, setting $\alpha_0 = 0$ increases radial-shell $E_{u0}(k_1 = 0.0785)$ by $2.73\times$ ($E_{u0}(k_1)/S_q(k_1)$ by $1.89\times$, $F_t: 0.719 \to 0.926$), whereas the corrected static linear response at $\mathbf{k} = (0.0785, 0.0785)$ predicts only $1.30\times$; a matched 2-seed $T = 2200$ mode-resolved decomposition confirms that on $\mathbf{k} = (1, 1)$, $E_{u0}/S_q$ shifts only $1.26\times$ ($11.85 \pm 0.81 \to 14.92 \pm 1.62$), whereas the $k_x = 0$ mode $(0, 1)$ jumps $5.57\times$ in $E_{u0}$ ($7.31\times$ in $E_{u0}/S_q$) and equal-$|k|$ modes $(1, 2)/(2, 1)$ show $8.73\times\text{–}15.8\times$ $S_q$-normalized anisotropy (with $\bar{u}_1: 0.789 \to 0.724$). Thus the $L = 80$ shell-$k_1$ increase reflects nonlinear/mixed-mode effects rather than confirming linearized $k_x \neq 0$ screening, while isotropic coupled $(2+1)$D RFT drag-toggle tests give a $55\times\text{–}25{,}160\times$ $E_{u0}$ jump at $\alpha_0 = 0$. In extended 4-mode simulations ($L=80, Re=74,77$ to $T=2200,1800$; $L=128, Re=74,75$ to $T=750,950$) across lags $\Delta\tau \in [1,256]$, $\text{Var}(\Delta q_\ell \mid q_0)$ and both 1-field and 2-field $(q,u_1)$ drift/advection-subtracted Green–Kubo residuals exhibit no diffusive ($\propto \Delta\tau$) plateau at $\ell \le 16$ or box sizes $B \le 32$ (in contrast to 2D white-noise RFT and synthetic SDE controls), so the previous $\alpha \approx 2$ noise-scaling claim is withdrawn. In a completed and expanded 224-run isolated-patch ensemble ($32$ complete seeds/$Re$ to $T=300$, $L=48$), survival fraction rises from $0/32$ ($Re \le 72$) to $1/32$ ($Re=76$), $11/32$ ($Re=80$) and $20/32$ ($Re=84$), while the $T=300$ right-censored effective decay hazard drops monotonically $15.7\times$ from $(2.69 \pm 0.48)\times 10^{-2}$ at $Re=60$ to $(4.20 \pm 0.92)\times 10^{-3}$ at $Re=80$ and $(1.71 \pm 0.49)\times 10^{-3}$ at $Re=84$ (exact two-sided Poisson $p = 0.0127$ vs. $Re=80$; balanced 8-seed set: $2.58\times 10^{-2}$ to $2.71\times 10^{-3}$).

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Chantry, Tuckerman & Barkley, Universal continuous transition to turbulence in a planar shear flow, J. Fluid Mech. 824, R1, arXiv:1704.03567, https://arxiv.org/abs/1704.03567
- Benavides & Barkley, Model for transitional turbulence in a planar shear flow, Proc. R. Soc. A 481:20250391, arXiv:2309.12879v3, https://arxiv.org/abs/2309.12879v3
- Eyink & Goldenfeld, Beyond chaos: fluctuations, anomalies and spontaneous stochasticity in fluid turbulence, Phil. Trans. R. Soc. A, arXiv:2512.24469, https://arxiv.org/abs/2512.24469
