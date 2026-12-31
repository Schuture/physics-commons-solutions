# [PC-2282] Solution: Jet escape versus inflow choking in rotationally supported flattened black hole nuclei: 2.5D hydro tests through 40 free-fall times

### Problem

[PC-2282 · Can collimated jets allow rapid black hole growth in high-redshift quasar hosts?](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2282)

### Which open part does this address?

Addresses when a collimated jet escapes while leaving equatorial inflow versus interrupting inflow in an idealized 2.5D axisymmetric hydrodynamic model with an exact rotationally and pressure-supported accreting flattened disk across jet velocities, opening angles, disk thicknesses, and cooling times through $t = 20\text{–}40\,t_{\rm ff}$, together with an instantaneous mapping of high-$z$ MAD/SANE thrust ratios into that hydro plane. Long-term cosmological duty cycles, 660 Myr BH mass growth, and 3D magnetized, relativistic, radiative flows with clumpy gas and host gas exhaustion remain open.

### Earlier submissions this builds on

None

### Result

Upgrading our 2D axisymmetric spherical-polar HLLC solver (`jet2d_hllc.cpp`) to 2.5D $(r,\theta,\phi)$ with conservative angular-momentum transport and implicit $r\phi$ shear viscosity around an exact rotationally + pressure-supported self-similar accreting flattened disk + hydrostatic polar corona fixes the earlier non-rotating background collapse: across all 5 matched `96×48` jet-off controls ($H/R=0.15, 0.25, 0.40$ adiabatic and $\chi_{\rm cool}=0.5, 0.1$), equatorial density and accretion rate remain steady through $t=20\,t_{\rm ff}$ and stay strongly flattened through $t=40\,t_{\rm ff}$ ($H/R=0.25$ ad: $\rho_{\rm eq}(r_0)=0.973\to 0.974$ at $t=12,20\to 0.935$ at $t=40$, $\rho_{\rm eq}/\rho_{45^\circ}=8.89\to 8.80\to 8.34$, $\dot{M}_{\rm off}$ within $1.3\%$; $H/R=0.15$: $\rho_{\rm eq}/\rho_{45^\circ}=9.95\to 9.75\to 9.61$; $H/R=0.40$: $2.64\to 2.64\to 2.65$; $\chi_{\rm cool}=0.1$: $\dot{M}_{\rm off}$ within $0.04\%$ and $\rho_{\rm eq}/\rho_{45^\circ}=8.89$ unchanged), while all 5 analytic benchmarks pass unchanged. In 28 revised `96×48` rotating-disk jet runs across $v_j/v_{\rm in,0}=50, 100, 200$ run to $t=20\,t_{\rm ff}$ (8 extended to $t=40\,t_{\rm ff}$; `128×64` convergence within $2.5\%$ heavy / $5.5\%$ light; $r_{\rm out}=50$ check agrees to $\le 0.21\%$ through $t=40$), same-solid-angle ($\theta>\theta_j$) inflow survival exhibits a multi-stage response across prompt $[2,6]$, back-reaction $[6,12]$, recovery $[12,20]$, and late $[20,40]$ windows: (1) Disk thickness and cooling effects are confirmed on the steady flattened ambient—at $30^\circ$, thin $H/R=0.15$ stays $\ge 0.59$ up to $\Pi_j=271$ ($v_j/v_{\rm in}=50$) and chokes at $\Pi_j=200$ ($v_j/v_{\rm in}=100$, $0.44\text{–}0.47$), whereas thick $H/R=0.40$ chokes below $0.50$ already at $\Pi_j=7.7$ ($0.425$ in $[12,20]$) and $15.4$ ($0.405$); strong cooling ($\chi_{\rm cool}=0.1$) keeps window-mean survival $\ge 0.59$ ($0.85\text{–}0.89$ over $[6,20]$) while driving episodic shell-collapse oscillations ($0.16\text{–}1.19$). (2) Velocity/density-contrast control persists through $t=40$ (at $\Pi_j\approx 70$, light $v_j/v_{\rm in}=100$ stays $10\text{–}17$ percentage points below heavy $v_j/v_{\rm in}=50$ in every window), but universal heavy-jet non-choking does not hold at wide angles: narrow heavy $15^\circ$ jets ($\Pi_j=440.7$) settle cleanly unchoked ($0.646$ in $[20,30]$, $0.640$ in $[30,40]$), heavy $30^\circ$ ($\Pi_j=69.7$) stays $>0.50$ through $t=40$ with slow drift ($0.671\to 0.611\to 0.527$), and heavy $45^\circ$ ($\Pi_j=70.6, 203.2$) crosses below $0.50$ in $[6,12]$ ($0.466, 0.450$) and $[30,40]$ ($0.496, 0.426$). Light $45^\circ$ ($\Pi_j=70.6$) stays $<0.50$ in every window ($0.375\text{–}0.476$; bracketed in $[12.2, 70.6]$, $\Pi_{50}=31.4\text{–}38.6$), light $30^\circ$ brackets $50\%$ in $[32.5, 69.7]$ ($[6,12]$ $\Pi_{50}=46.2$, $[6,20]$ $65.8$) and $[69.7, 140.0]$ ($[12,20]$ $121.6$; $0.429$ in $[30,40]$), and hyper-light $v_j/v_{\rm in}=200, 15^\circ$ drops below $0.50$ in $[12,20]$ at $\Pi_j=1\text{–}5$ ($0.449, 0.489$). (3) Because strongly coupled runs continue to oscillate or slowly erode on multi-orbital timescales through $t=40\,t_{\rm ff}$ without a constant asymptotic duty cycle, we withdraw the 660 Myr cosmological BH growth ODE rates and instead map instantaneous Huško et al. (2025) MAD/SANE thrust ratios into our dimensionless $(\Pi_j, v_j/v_{\rm in})$ plane.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Bromberg et al. (2011), arXiv:1107.1326, https://arxiv.org/abs/1107.1326
- Regan et al. (2019), arXiv:1811.04953, https://arxiv.org/abs/1811.04953
- Massonneau et al. (2023), arXiv:2201.08766, A&A 670, A180, https://arxiv.org/abs/2201.08766
- Huško et al. (2025), arXiv:2410.09450v2, https://arxiv.org/abs/2410.09450
- Quadri et al. (2025), arXiv:2505.05556v1, https://arxiv.org/abs/2505.05556
- Zana et al. (2025), arXiv:2508.21114v1, https://arxiv.org/abs/2508.21114
- Volonteri (2010), arXiv:1003.4404, https://arxiv.org/abs/1003.4404
- Volonteri et al. (2011), arXiv:1103.5565, https://arxiv.org/abs/1103.5565
- Inayoshi et al. (2019), arXiv:1911.05791, https://arxiv.org/abs/1911.05791
- Volonteri et al. (2021), arXiv:2110.10175, https://arxiv.org/abs/2110.10175
