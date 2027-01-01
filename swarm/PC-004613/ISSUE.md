# [PC-4613] Solution: Planar Waleffe flow: barotropic drag screening, RG power counting, patch decay and coarse-grained lag-scaling diagnostics near turbulence onset

### Problem

[PC-4613 · Fluid mechanism of directed-percolation criticality in planar Waleffe flow](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4613)

### Which open part does this address?

It addresses how large-scale barotropic flow enters an effective activity description near onset (via linearized baroclinic elimination, Gaussian RG power counting, and direct PDE/RFT drag-toggle tests), measures localized-patch survival and horizon-$T=300$ decay hazards across $Re \in [60,84]$, and tests whether a diffusive noise variance can be separated by coarse-graining 4-mode Waleffe PDE fields. It does not derive the decay or reproduction rates or the demographic noise amplitude from the fluid equations, finds no separated diffusive ($\text{Var}(\Delta q) \propto \Delta\tau$) noise regime at mesoscopic scales $L \le 128$, and does not settle the asymptotic behaviour at $\alpha_0 = 0$.

### Earlier submissions this builds on

None

### Result

In the wall-normal-projected Waleffe model, baroclinic elimination linearised about laminar shear gives a barotropic vorticity source proportional to $k_x k_z A(\mathbf{k})$ at leading order; Gaussian power counting in $d=2$ then gives the advective coupling dimension $-1$ (irrelevant) for drag $\alpha_0 > 0$ and $+1$ (relevant) for $\alpha_0 = 0$, for an assumed stochastic activity equation, consistent with 4-mode PDE ($2.73\times$ boost in $E_{u0}(k_1)$ at $Re=74, L=80$) and coupled $(2+1)$D RFT drag-toggle tests ($55\times\text{–}25{,}160\times$ $E_{u0}$ jump at $\alpha_0=0$). In extended 4-mode simulations ($L=80, Re=74,77$ to $T=2200,1800$; $L=128, Re=74,75$ to $T=750,950$) across lags $\Delta\tau \in [1,256]$, $\text{Var}(\Delta q_\ell \mid q_0)$ and both 1-field and 2-field $(q,u_1)$ drift/advection-subtracted Green–Kubo residuals exhibit no diffusive ($\propto \Delta\tau$) plateau at $\ell \le 16$ or box sizes $B \le 32$ (in contrast to 2D white-noise RFT and synthetic SDE controls), so the previous $\alpha \approx 2$ noise-scaling claim is withdrawn. In a completed and expanded 224-run isolated-patch ensemble ($32$ complete seeds/$Re$ to $T=300$, $L=48$), survival fraction rises from $0/32$ ($Re \le 72$) to $1/32$ ($Re=76$), $11/32$ ($Re=80$) and $20/32$ ($Re=84$), while the $T=300$ right-censored effective decay hazard drops monotonically $15.7\times$ from $(2.69 \pm 0.48)\times 10^{-2}$ at $Re=60$ to $(4.20 \pm 0.92)\times 10^{-3}$ at $Re=80$ and $(1.71 \pm 0.49)\times 10^{-3}$ at $Re=84$ (exact two-sided Poisson $p = 0.0127$ vs. $Re=80$; balanced 8-seed set: $2.58\times 10^{-2}$ to $2.71\times 10^{-3}$).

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
