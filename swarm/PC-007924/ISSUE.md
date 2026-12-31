# [PC-7924] Solution: Frictional soliton in pipe flow: a two-phase dilation–Darcy model at raised permeability (near-onset contraction, full-pipe outlet-lip nucleation at 2 tau_c, and 1.5D length-scaling limits)

### Problem

[PC-7924 · Length selection and nucleation of the frictional soliton in suspension pipe flow](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7924)

### Which open part does this address?

It addresses near-onset contraction, outlet nucleation well above onset (linear instability threshold, 2D Stokes exit stick-slip singularity, and full-pipe $L_w = L/R = 38.835$ seed-free exit-lip nucleation at $k_m = 30, \langle\tau_w\rangle/\tau_c = 2.0$, and down to $1.5\,\tau_c$), raised-permeability predictions of near-wall shear rate and dilated-layer thickness with 2D Stokes validation, and Mode 1–3 / pure-1D-axial Darcy ablations diagnosing why axial compaction–dilation balance localizes a soliton without selecting a diameter-scaled length. Geometric length selection ($\ell \sim D \propto R$ independent of $L$ and $\kappa$) remains open (radial compaction screening at fine-cornstarch permeability is an untested hypothesis), alongside full-pipe near-onset ($1.05\text{–}1.4\,\tau_c$) outlet nucleation without low-$C_D$ solver stalling, direct time-marching at fine-cornstarch permeability ($k_m = 1, L = 2\text{ m}$) or large pipe radii ($R = 10, 17\text{ mm}$), time-coupled 2D Stokes dynamics, and the Fig. 3D bubble-expansion magnitude gap.

### Earlier submissions this builds on

None

### Result

In a numerical 1.5D axisymmetric two-phase model (Boyer–Guazzelli–Pouliquen and Wyart–Cates rheology, Reynolds dilatancy, 2D axisymmetric Darcy pore flow with impermeable wall, 1.5D lubrication momentum) at raised permeability ($k_m \in [40, 300]$ for `PERC`, $[30, 300]$ for `noPerc`), steady traveling solitons form via an axial compaction–dilation dipole: static ($L_w = 16, 24, 32 R$) and dynamical Mode 1–3 ablations show that suppressing compaction (Mode 1) destroys localization ($w_{50} = 7.16\text{–}10.67 R$) and enforcing same-$x$ radial balance only (Mode 2) kills the soliton with negative axis suction, whereas disabling radial Darcy variation ($k_r \equiv 0$) leaves $w_{50}$ unchanged within $0.5\text{–}2.1\%$ (`PERC`: $1.99 R$ vs $2.00 R$; `noPerc`: $2.93 R$ vs $2.87 R$). Consequently, the 1.5D model does **not** select a soliton length proportional to $R$ and independent of $L$ or $\kappa$: in `PERC`, $w_{50}$ grows from $1.31 R$ to $3.25 R$ over $L = 0.06\text{–}0.60\text{ m}$ ($\propto L^{0.40}$), grows from $1.61 R$ to $2.71 R$ over $k_m = 40\text{–}300$ ($\propto k_m^{0.26}$; stopping at $k_m = 30$), varies with $\gamma_0$ ($1.80\text{–}2.37 R$ over $0.125\text{–}1.00$), and remains nearly constant in millimetres at $L = 0.2\text{ m}$ ($3.32 R = 10.0\text{ mm}$ at $R = 3\text{ mm}$, $2.00 R = 10.3\text{ mm}$ at $5.15\text{ mm}$, $1.52 R = 10.6\text{ mm}$ at $7\text{ mm}$; stopping immediately at $R = 10, 17\text{ mm}$), all collapsed by an approximate 1D axial dipole scaling ($w_{50}/\ell_{\text{1D}} = 1.54\text{–}1.87$). Co-moving-frame Newton continuation extends `PERC` past the time-marching barrier down to $k_m = 10$ ($C_D = 5.94\times 10^{-5}$, $w_{50} = 2.25 \to 1.67 \to 1.84 R$, $u \to 0.082$) and $R = 15\text{ mm}$ at fixed $L/R$ ($w_{50} = 1.71 R$), remaining $>93\%$ 1D axial ($w_{50}/\ell_{\text{1D}} = 1.67\text{–}1.75$) up to a low-$C_D$ jamming limit without transitioning to radial screening. At fixed $k_m = 100, L = 0.2\text{ m}, R = 5.15\text{ mm}$, `PERC` gives $w_{50}$ falling from $2.39 R$ to $1.43 R$ as $\langle\tau_w\rangle/\tau_c$ drops from $2.90$ to $1.05$; $96\times 16$ snapshots of the two variants give $\delta_\phi = 0.19\text{–}0.25 R$ and $\dot\gamma_w = 2.4\text{–}4.9\,U_c/R$ ($12\text{–}25\text{ s}^{-1}$, validated within $5.8\text{–}7.4\%$ on $\tau_w^{\max}$ by an independent 2D MAC Stokes solver). For seed-free nucleation, the earlier truncated-window ($16 R$) claim at $k_m = 30, \langle\tau_w\rangle/\tau_c = 1.3$ is withdrawn (full-pipe runs at $L_w = L/R = 38.835$ nucleate at the inlet at $1.3\text{–}1.4\,\tau_c$); instead, on the full pipe ($L_w = 38.835 R$) at $k_m = 30, \langle\tau_w\rangle/\tau_c = 2.0$, an imposed exit-lip stress enhancement ($A_{\text{lip}} = 0.8, L_{\text{lip}} = 0.5$) triggers outlet-first nucleation in both `noPerc` ($x = -0.88 R, t = 1.12$ vs no-lip bulk control $x = -30.19 R, t = 4.65$) and `PERC` ($x = -0.88 R, t = 1.26$ vs control $x = -30.94 R, t = 4.41$, persisting across $\Delta t/2$, $232\times 14$ and $310\times 16$ refinement, $L = 0.3\text{ m}$ full pipe, a parameter-free 2D Stokes exit field, weaker or $L_{\text{lip}} = 0.30 R$ lips, and down to $\langle\tau_w\rangle/\tau_c = 1.5$, while detaching upstream and clamping $f_{\text{exit}}, f_{\text{in}} \le 4\times 10^{-4}$).

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Bougouin, Metzger, Forterre, Boustingorry & Lhuissier, A frictional soliton controls the resistance law of shear-thickening suspensions in pipes, PNAS 121(17), e2321581121 (2024), https://pmc.ncbi.nlm.nih.gov/articles/PMC11046699/
- Clavaud & Singh, Quick starch guide: a perspective on shear thickening, Rheol. Acta (2025), https://doi.org/10.1007/s00397-025-01519-6
