# Size Selection of Traveling Droplets in the 2D Nonreciprocal Cahn–Hilliard Model (PC-007409)

## Executive Summary

We study the noiseless two-dimensional (2D) minimal Brauns–Marchetti nonreciprocal Cahn–Hilliard (NRCH) system (arXiv:2306.08868v4, *Phys. Rev. X* **14**, 021014, 2024) in rescaled units $D_{11} = -1$, $\kappa = 1$, cubic coefficient $1$, and anti-reciprocal cross-diffusion $D_{12} = \tilde{D} < 0$, $D_{21} = -\tilde{D} > 0$:
$$\partial_t \phi = \nabla^2\!\left(-\phi + \phi^3 - \nabla^2\phi + \tilde{D}\psi\right), \qquad \partial_t \psi = \nabla^2\!\left(-\tilde{D}\phi + D_{22}\psi\right), \qquad \theta := \frac{D_{12}D_{21}}{D_{22}^2} = -\frac{\tilde{D}^2}{D_{22}^2} < -1.$$

Our main results are fourfold:

1. **Exact sharp-interface theory of isolated 2D droplets** (derived from Gomez, Mori & Strikwerda, arXiv:2509.21706v1, Eqs. 1.12/1.15):
   - All sharp-interface scales collapse onto the capillary–diffusion length $\ell_0 = \gamma/D_{22}$, time $t_0 = \gamma^2/D_{22}^3$, and speed $v_0 = D_{22}^2/\gamma$ ($\gamma = \sqrt{2}/3$), leaving only $\theta = -\tilde{D}^2/D_{22}^2$ and area fraction $f$.
   - An isolated circular droplet of rescaled radius $\hat R = R/\ell_0$ obeys the exact azimuthal dispersion relation
     $$\frac{m^2-1}{\hat R^3} + \hat s\!\left[\frac{1}{m} + 2\theta\,I_m(\hat R\sqrt{\hat s})K_m(\hat R\sqrt{\hat s})\right] = 0 \qquad (m = 1, 2, 3, \dots),$$
     yielding universal drift onset $\theta_c^{(1)} = -1$ and exact minimum breakup radii $\hat R_{c,m}(\theta)$ for $m \ge 2$ (plus the exact planar marginal transverse wavenumber $\hat k_{\max}(\theta) = a|\theta|-1$, $a = (|\theta|+\sqrt{\theta^2+8})/4$).
   - An exact Oseen–Graf Bessel series for the 2D advection–diffusion equation $\hat\Delta\hat v + \mathrm{Pe}\,\partial_{\hat x}\hat v = 0$ yields the circular-droplet Péclet number $\mathrm{Pe}(\theta) = c_0 R/D_{22}$ via $1 + \theta C(\mathrm{Pe}) = 0$, predicting **with zero free parameters**
     $$v_{\mathrm{SI}}(A) = \frac{D_{22}\sqrt{\pi}\,\mathrm{Pe}(\theta)}{\sqrt{A}}.$$
     Across $\tilde D = -0.18, -0.20, -0.22, -0.25$ ($D_{22}=0.10, \bar\phi=-0.50, L=288$) and $D_{22}=0.05, \tilde D=-0.125$ ($L=576$), this matches in-situ mean droplet speed $v(d)$ within ~4–12% (Table 2, Fig. 1b), with finite-width flattening at small $d$ and crescent deformation at large $d$ (effective exponent $\alpha_v \in [0.55, 0.79]$).

2. **Mass-conserving kinetic population balance equation (PBE) and extended multi-seed stationarity assessment** built from PDE-derived/measured rates (unbinned Poisson MLE for breakup $B(A)=b_0 A^p$, U-shaped satellite shedding $K_{\mathrm{frag}}(z)=\mathrm{Beta}(a,a)$, ballistic coalescence kernel $K_{\mathrm{SI}}(A_1,A_2) = (2\eta/\sqrt{\pi})(d_1+d_2)\sqrt{(v_1-v_2)^2 + \sigma_\perp^2(v_1^2+v_2^2)}$ vs constant kernel $K_0$, and sub-critical Ostwald evaporation $D(A)=d_0 e^{-A/A_d}$ balanced by area-conserving perimeter growth):
   - Exact analytic baseline: for constant $K_0$, linear $B(A)=b_0 A$, and uniform binary splitting, $n_{\mathrm{ss}}(A) = (f/A_*^2)e^{-A/A_*}$ with $A_* = \sqrt{K_0 f/(2b_0)}$ gives a Rayleigh distribution in $d=\sqrt{A}$ ($\alpha_{\mathrm{MoM}}=\pi/(4-\pi)=3.660$). For $B(A)=b_0 A^p$, balance yields $\langle d\rangle \propto (f K_0/b_0)^{1/(2(p+1))}$.
   - **Original $[15\mathrm{k}, 45\mathrm{k}]$ single-seed (`seed=0`) averages (evolving windows at $\tilde D=-0.18,-0.20,-0.22$):** Over $t\in[15\mathrm{k},45\mathrm{k}]$, the PBE reproduces the window-averaged $P(\sqrt{A})$ across $\tilde D = -0.18\text{ to }-0.25$ ($D_{22}=0.10, L=288$) with $W_1=0.97\text{–}2.50$ (2.6–7.7% of $\langle d\rangle$) and $\mathrm{KS}=0.050\text{–}0.131$ (Table 2a). However, split-half tests reveal that the $t\in[15\mathrm{k},45\mathrm{k}]$ targets for $\tilde D=-0.18, -0.20, -0.22$ were **still evolving** ($\mathrm{KS}_{1/2}=0.208, 0.191, 0.288$, exceeding the PBE errors; only $\tilde D=-0.25$ had small $\mathrm{KS}_{1/2}=0.061$ on that window). Those fits therefore demonstrate quasi-stationary self-consistency of the PBE with finite-window rates rather than convergence to an asymptotic stationary target.
   - **Extended multi-seed runs through $t=135{,}000$** (seeds 0 and 1 to $t=135\mathrm{k}$ for all four couplings, plus seed 2 to $t=105\mathrm{k}$ at $\tilde D=-0.22, -0.25$; Table 2b, Figs. 2 and 5) resolve the late-time behavior directly:
     - **$\tilde D = -0.25$**: Even here the distribution broadens gradually past $t=45\mathrm{k}$ ($\alpha_{\mathrm{MoM}}: 4.4\text{–}5.4 \to 3.18$, $\langle d\rangle: 28.4 \to 31.5$) into a stationary chaotic droplet gas over $t\in[75\mathrm{k}, 135\mathrm{k}]$ ($\mathrm{KS}_{1/2}=0.059$ [s0], $0.027$ [s1]; $W_{1,1/2}=2.06, 0.64$; inter-seed $\mathrm{KS}=0.077$, $W_1=2.26$, tightening to $\mathrm{KS}=0.055, W_1=1.59$ on $[90\mathrm{k}, 135\mathrm{k}]$). `Const-K + disG` matches the pooled late chaotic target with $W_1=3.60$ (11.4% of $\langle d\rangle$, per-seed $3.21, 4.03$) and $\mathrm{KS}=0.114$ (per-seed $0.096, 0.134$; $1.50\times$ KS and $1.30\times$ $W_1$ better than Rayleigh $4.67 / 0.171$; on 3-seed $[60\mathrm{k},105\mathrm{k}]$, $W_1=3.11$ [10.3%], $\mathrm{KS}=0.096$ with inter-seed spread $\mathrm{KS}=0.038\text{–}0.154$).
     - **$\tilde D = -0.22$**: Over $[60\mathrm{k}, 135\mathrm{k}]$, runs become genuinely stationary ($\mathrm{KS}_{1/2}=0.028$ [s0], $0.038$ [s1]; $W_{1,1/2}=0.40, 0.97$), **but bifurcate spontaneously from random spinodal noise into two coexisting attractors** (inter-seed $\mathrm{KS}=0.593, W_1=15.00$): `s0` locks into an ordered 8-droplet traveling crystal ($N=8.57, \langle d\rangle=46.77\pm 10.42, \alpha=20.15$, where well-mixed PBE fails with $W_1=14.29, \mathrm{KS}=0.725$), whereas `s1` and `s2` reach a reproducible chaotic droplet gas (inter-seed $\mathrm{KS}=0.034, W_1=1.08$ on $[60\mathrm{k},105\mathrm{k}]$; `s1` on $[60\mathrm{k},135\mathrm{k}]$: $N=12.10, \langle d\rangle=35.65\pm 18.10, \alpha=3.88$), where `Const-K + disG` yields $W_1=2.50$ (7.0% of $\langle d\rangle$), $\mathrm{KS}=0.091$ (vs Rayleigh $4.30 / 0.143$; pooled chaotic `s1+s2` $[60\mathrm{k},105\mathrm{k}]$: $W_1=2.85$ [8.1%], $\mathrm{KS}=0.113$).
     - **$\tilde D = -0.20$**: Relaxes slowly past $t\approx 75\mathrm{k}\text{–}90\mathrm{k}$ ($N: 15\text{–}18 \to 8\text{–}9$, $\langle d\rangle: 31\text{–}34 \to 41\text{–}43$, $\alpha: 7.6 \to 3.3\text{–}5.0$); on $[75\mathrm{k},135\mathrm{k}]$, $\mathrm{KS}_{1/2}=0.064$ [s0], $0.165$ [s1] ($0.087$ on $[90\mathrm{k},135\mathrm{k}]$) and inter-seed $\mathrm{KS}=0.138, W_1=4.33$, comparable to `Const-K + disG` ($W_1=3.43$ [8.3%], $\mathrm{KS}=0.106$ vs Rayleigh $6.01 / 0.158$).
     - **$\tilde D = -0.18$**: Continues slowly coarsening through $t=135\mathrm{k}$ ($N: 13.4\text{–}14.4 \to 6.8\text{–}7.7$, $\langle d\rangle: 35 \to 45\text{–}50$) with persistent split-half drift ($\mathrm{KS}_{1/2}=0.215$ [s0], $0.137$ [s1]; $W_{1,1/2}=6.18, 4.65$; inter-seed $\mathrm{KS}=0.076, W_1=2.48$), so its distribution at $L=288$ remains an evolving-window average (`Const-K + disG` $W_1=2.14$ [4.9%], $\mathrm{KS}=0.065$ vs Rayleigh $5.10 / 0.132$).
     - Across the broad late-time chaotic distributions (droplets reaching $d\sim 70\text{–}90$), `Const-K + disG` systematically outperforms `SI-ball + disG` ($W_1=2.14\text{–}3.60, \mathrm{KS}=0.065\text{–}0.114$ vs $2.47\text{–}6.44, 0.099\text{–}0.194$) because large deformed crescents flatten $v(d)$ relative to the circular $d^{-1}$ scaling.
   - We identify two essential physical mechanisms absent from naive coalescence–breakup models: **(i) strongly U-shaped satellite shedding** ($\mathrm{Beta}(a,a)$ with $a\approx 0.48\text{–}0.82$, not equal fission), and **(ii) forward Ostwald evaporation of small satellites** ($d<16$ shrinks at $G<0$ and dissolves; $d>46$ grows at $G>0$; verified by passive control $\tilde D=0$ vs active $\tilde D=-0.25$).

3. **Spontaneous polar flocking and breakdown of universal IC-independence**:
   - **Answer to the IC-independence question: NOT universally independent in 2D, even in the chaotic regime!**
   - At $D_{22}=0.10, \tilde D=-0.25, \bar\phi=-0.50, L=288$: disordered/unaligned ICs (`spinodal`, `lattice_large` $3\times 3$, `bimodal`, `lattice_small` $6\times 6$, `counter_bands`, and slowly shattering `single_drop` and `slab`) evolve toward a single **chaotic, polar-flocked traveling-droplet gas** ($N/L^2 = 2.40\text{–}2.42\times 10^{-4}$ over $[15\mathrm{k},45\mathrm{k}]$ across $L=288\text{–}480$, $P_{\mathrm{pol}} = 0.83\text{–}0.85$ persisting to $L=480, N=55.2$, broadening further to $\langle d\rangle\approx 31.5\pm 17.7, \alpha\approx 3.2, P_{\mathrm{pol}}\approx 0.79$ by $[75\mathrm{k},135\mathrm{k}]$ at $L=288$). Counter-propagating bands spontaneously polarize ($P_{\mathrm{pol}}: 0.37\to 0.40\to 0.62\to 0.86$).
   - **However**, coherently aligned traveling lattices coexist at the *exact same parameters*: an aligned $6\times 6$ lattice stays $N=36.0$, $\langle d\rangle=22.5\pm 2.7$ ($\alpha=68.4$, merger rate $R_M = 0.13\times 10^{-3}$, $54\times$ below spinodal) for $t\le 30{,}000$, then restructures into a robust **ordered $N\approx 20$ traveling crystal** ($N=19.7$, $\langle d\rangle=30.4\pm 5.5$, $\alpha=30.6$, $P_{\mathrm{pol}}=0.963$, $v=0.0408$, merger rate $R_M=1.10\times 10^{-3}$ — **$6.5\times$ fewer mergers per unit time** and **$8.7\times$ fewer breakups per unit time** than the spinodal chaotic gas $R_M=7.17\times 10^{-3}, R_S=11.37\times 10^{-3}$) — and **survives a 10% uniform noise kick** ($N=20.1$, $\langle d\rangle=30.1\pm 5.3$, $\alpha=32.9$, $P_{\mathrm{pol}}=0.960$, $R_M=0.80\times 10^{-3}$ — **$9.0\times$ fewer mergers per unit time** and **$10.0\times$ fewer breakups per unit time**). An aligned $5\times 5$ lattice similarly persists ($N=25.8$, $\langle d\rangle=26.6\pm 3.8$, $\alpha=48.7$, $\mathrm{KS}_{1/2}=0.050$, $R_M=1.00\times 10^{-3}$, **$7.2\times$ fewer mergers per unit time**).
   - **Moreover, at $\tilde D=-0.22, L=288$, multistability arises spontaneously from random spinodal noise**: `seed=0` locks into a stationary ordered 8-droplet traveling crystal ($N=8.57, \alpha=20.15, \mathrm{KS}_{1/2}=0.028$) while `seed=1, 2` enter a stationary chaotic droplet gas ($N=12.1\text{–}12.4, \alpha=3.88\text{–}3.94$, $\mathrm{KS}_{1/2}=0.038$; Fig. 5c–d). At weak nonreciprocity ($\tilde D=-0.16, L=192$), five ICs yield distinct long-lived droplet counts ($N=2.1\text{–}10.6$, $\langle d\rangle=27.4\text{–}58.0$).

4. **Sharp-interface scaling limit & comparison to Brauns & Marchetti Fig. 12**:
   - Halving $D_{22}$ from $0.10\to 0.05$ at fixed $\theta=-6.25$ and $L/\ell_0=61.1$ (`L=288` vs `L=576`) keeps the rescaled speed invariant to 6% ($v\langle d\rangle/D_{22} = 14.57$ vs $15.49$, vs exact SI $\sqrt{\pi}\mathrm{Pe}=13.79$; and $14.55$ at $L=480$) and Gamma shape constant over the moderate window ($\alpha_{\mathrm{MoM}}=4.30$ vs $4.36$ at $L=480,576$; $\alpha_{\mathrm{MLE}}=3.78$ vs $3.82$), while lowering $P_{\mathrm{pol}}$ from $0.843\to 0.387$ and shifting $\langle \hat d\rangle$ from $5.96\to 4.01$ due to finite bulk shift $|\theta|D_{22}$ ($0.625\to 0.313$) and $\ell_{\mathrm{int}}/\lambda_{\min}$ ($0.93\to 0.46$).
   - Extended integration at $D_{22}=0.10, \tilde D=-0.25, L=288$ through $t\in[75\mathrm{k},135\mathrm{k}]$ lowers $\alpha_{\mathrm{MLE}}$ from $4.41$ to $2.74$ ($\Gamma_{\mathrm{MLE}}(2.74, 11.48)$), moving closer to—though still narrower than—Brauns & Marchetti's empirical Fig. 12 fit $\Gamma(2, 14.0)$ measured over $t\in[60\mathrm{k},200\mathrm{k}]$. Note that arXiv:2306.08868 omits the exact $(D_{22}, \tilde D, L)$ used in Fig. 12 (and has a sign typo $\exp[+\sqrt{A}/14.0]$ in its caption; the plotted curve is $\exp[-\sqrt{A}/14.0]$).

**Scope caveat:** Because breakup rates $B(A)=b_0 A^p$, capture efficiency $\eta$ (or $K_0$), fragmentation shape $a$, evaporation $D(A)$, and polar order $P_{\mathrm{pol}}$ are extracted from the 2D PDE rather than derived purely in closed form from the chaotic nonlinear PDE, this work establishes a sharp-interface-guided **semi-analytical kinetic theory** plus a definite IC-dependence/multistability finding.

---

## 1. Literature & Prior-Work Check

Exact search queries and API calls are logged in `searches.txt`. Primary sources opened and read:
- **Brauns & Marchetti (2024)**, *Phys. Rev. X* **14**, 021014 (`arXiv:2306.08868v4`, HTML + LaTeX source + `droplet-coarsening.png` Fig. 12). Sec. V poses 2D droplet kinetic theory and IC-independence; Appendix E Fig. 12 gives one empirical fit $\Gamma(2, 14.0)$ for $\sqrt{A}$ at $\bar\phi=-0.5$, $N\approx 42$, $t\in[0.6,2]\times 10^5$, omitting exact $L, D_{22}, \tilde D$.
- **Gomez, Mori & Strikwerda (2025)**, `arXiv:2509.21706v1` (HTML). Derives the sharp-interface modified Mullins–Sekerka system (Eqs. 1.12/1.15) and planar wave-train speed/transverse stability (Sec. 3, Eq. 3.7–3.11); droplet statistics are explicitly left open.
- **2025 Motile Active Matter Roadmap**, `PMC11836640` (HTML). Restates NRCH arrested coarsening / nonlinear pattern selection as open.
- **Fruchart & Vitelli (2026)**, *Nonreciprocal many-body physics* (`arXiv:2602.11111v1`, HTML). Sec. IV.4.3 describes qualitative breakup–coalescence phase-space loops (citing de Wit et al. and Girotto et al.); no kinetic theory of 2D BM NRCH traveling droplets.
- Abstracts checked on arXiv: `2612.35708` (1D conserved-Hopf wave selection), `2605.23425` (nonreciprocal surface tension/defects), `2604.17539` (chemically active emulsions/AMB+), `2603.23856` (3-variable lipid–protein), `2602.06928` (2D NRCHNS turbulence), `2508.02814` (Nonreciprocal Model B), `2503.07579` (state diagram/symmetry). Semantic Scholar citations (top 50 of `2306.08868` through Dec 2026; 0 for `2509.21706`) contain no kinetic theory of 2D BM NRCH traveling droplet size selection.

---

## 2. Numerical Method & Validation (`nrch2d.py`, `reproduce_verify.py`)

We solve the 2D periodic BM NRCH equations with a stabilized pseudospectral **ETDRK2** integrator (`stab=2.0` Eyre linear splitting, $2/3$ dealiasing cross-checked against exact cubic $1/2$ dealiasing). The $2\times 2$ matrix exponential $\exp(\mathbf{L}(\mathbf{q})\Delta t)$ and $\varphi_{1,2}$ operators are evaluated analytically via traceless $\cosh/\sinh/\cos/\sin$ splitting with Taylor/Gauss–Legendre fallback near $\mathbf{q}=0$ and exceptional points, ensuring exact conservation of $\bar\phi$ and $\bar\psi$.

Validation results (all reproduced by `reproduce_verify.py` on 1 CPU core):
- **Linear dispersion** ($L=100, N=64, D_{22}=0.1, \tilde D=-0.2, \Delta t=0.05, T=10$): real and complex oscillatory modes match exact eigenvalues $\sigma_+(\mathbf{q})$ to $1.2\times 10^{-10}$ ($m=1$), $4.8\times 10^{-7}$ ($m=4$), $3.15\times 10^{-4}$ ($m=17$, oscillatory), and $3.7\times 10^{-8}$ ($m=4, \phi_0=0.5$, oscillatory); halving $\Delta t$ reduces error by exact factor 4 ($1.18\times 10^{-3}\to 3.15\times 10^{-4}\to 8.16\times 10^{-5}\to 2.08\times 10^{-5}$ for $\Delta t=0.1, 0.05, 0.025, 0.0125$).
- **Mass conservation & independent solver cross-check** ($64^2, \Delta t=0.01$): $|\Delta\bar\phi| = 1.11\times 10^{-16}$, $|\Delta\bar\psi| = 1.08\times 10^{-19}$; $\|\phi_{\mathrm{ETDRK2}} - \phi_{\mathrm{CN\text{-}AB2}}\|_\infty = 6.607\times 10^{-6}$ at $T=10$.
- **1D drift-pitchfork & GMS sharp-interface wave speed** ($\xi + \theta\tanh\xi = 0$, $c_{\mathrm{sharp}} = 4 D_{22}\xi/L$, vs $c_{\mathrm{BM}}$):
  - $D_{22}=0.10, L=100, |\tilde D|/D_{22}=0.9$ ($\theta=-0.81$): decays to $v=3.26\times 10^{-5}$ (expected $0$).
  - $D_{22}=0.10, L=100, |\tilde D|/D_{22}=1.5$ ($\theta=-2.25$): $v_{\mathrm{num}}=8.03\times 10^{-3}$ vs $v_{\mathrm{GMS}}=8.78\times 10^{-3}$ ($0.914$, closer than $v_{\mathrm{BM}}=7.02\times 10^{-3}$).
  - $D_{22}=0.05, L=100, |\tilde D|/D_{22}=1.5$: $v_{\mathrm{num}}=4.05\times 10^{-3}$ vs $v_{\mathrm{GMS}}=4.39\times 10^{-3}$ ($0.922$).
  - $D_{22}=0.10, L=100, |\tilde D|/D_{22}=2.0$ ($\theta=-4.00$): $v_{\mathrm{num}}=1.31\times 10^{-2}$ vs $v_{\mathrm{GMS}}=1.60\times 10^{-2}$ ($0.818$, expected finite-$\varepsilon$ trend from GMS Fig. 9).

Droplets are segmented on $\{\phi > 0\}$ (minimum area $4.0$) with **periodic union-find** across all box seams (`droplets.py`), and frame-to-frame bipartite pixel-overlap matching classifies 1-to-1 tracks (speed $v$, area drift $dA/dt$, polar order $P_{\mathrm{pol}} = |\langle \hat{\mathbf{v}}_i\rangle|$), binary/multi coalescence, binary/multi breakup, nucleation, dissolution, and complex events.

---

## 3. Exact Sharp-Interface Theory for 2D Traveling Droplets (`sharp_interface.py`)

Starting from GMS (2025) Eq. (1.12) for $f(\phi)=\phi^3-\phi$ (where $Q(\eta)=\tanh(\eta/\sqrt{2})$ and $\gamma = \frac{1}{2}\int |Q'|^2\,d\eta = \sqrt{2}/3 \approx 0.471405$), rescale coordinates and fields by $\ell_0 = \gamma/D_{22}$, $t_0 = \gamma^2/D_{22}^3$, $v_0 = D_{22}^2/\gamma$, $w = D_{22}\hat w$, $\psi = (D_{21}/D_{22})(-\phi + \hat v)$:
$$\hat\Delta\hat w = 0, \qquad \partial_{\hat t}\hat v = \hat\Delta\hat v \quad (\Omega\setminus\Gamma), \qquad \hat w - \theta\hat v = \hat\kappa_\Gamma, \qquad \llbracket\hat w\rrbracket = \llbracket\hat v\rrbracket = 0, \qquad \llbracket\hat\nabla\hat w\rrbracket\cdot\hat n = -\llbracket\hat\nabla\hat v\rrbracket\cdot\hat n = -2\hat c_n.$$
Finite-$D_{22}$ corrections are governed by $\varepsilon_{\mathrm{int}} = \ell_{\mathrm{int}}/\ell_0 = 3D_{22}$ and the stationary bulk binodal shift $\delta_{\mathrm{bulk}} = |\theta|D_{22} = \tilde D^2/D_{22}$ ($\phi_\pm^{\mathrm{stat}} = \pm\sqrt{1 - \tilde D^2/D_{22}}$; in traveling waves, $\psi$ lags and $\phi$ recovers toward $\pm 1$ and overshoots slightly, e.g., $[-1.10, +1.09]$ at $\tilde D=-0.25$).

**Table 1: Exact sharp-interface predictions vs $|\tilde D|/D_{22}$** ($\ell_0 = \gamma/D_{22}$).

| $|\tilde D|/D_{22}$ | $\theta$ | $\mathrm{Pe}(\theta)$ | $\hat R_{c,2}$ | $\hat R_{c,3}$ | $\hat\lambda_{\min}$ | $d_{c,2}\,(D_{22}=0.1)$ |
|---:|---:|---:|---:|---:|---:|---:|
| 1.15 | $-1.322$ | 0.912 | 34.80 | 58.12 | 13.38 | 290.7 |
| 1.25 | $-1.562$ | 1.353 | 11.46 | 19.56 | 7.20 | 95.8 |
| 1.50 | $-2.250$ | 2.432 | 2.426 | 4.251 | 2.733 | 20.3 |
| 1.80 | $-3.240$ | 3.819 | 0.810 | 1.436 | 1.230 | 6.77 |
| 2.00 | $-4.000$ | 4.838 | 0.472 | 0.839 | 0.795 | 3.95 |
| 2.20 | $-4.840$ | 5.945 | 0.300 | 0.534 | 0.540 | 2.51 |
| 2.50 | $-6.250$ | 7.781 | 0.169 | 0.301 | 0.322 | 1.41 |

**Derivation of $\mathrm{Pe}(\theta)$:** For a circular droplet of radius $\hat R$ moving at $\hat c_0\hat{\mathbf{e}}_x$, $\mathrm{Pe}=\hat c_0\hat R$ is the sole parameter in $\Delta_\rho v + \mathrm{Pe}\,\partial_{\rho_x} v = 0$, $\llbracket\partial_n v\rrbracket = -2\mathrm{Pe}\cos\varphi$, $\llbracket\partial_n w\rrbracket = +2\mathrm{Pe}\cos\varphi$. Using the Oseen Green's function $G(\mathbf{r}) = \frac{1}{2\pi}e^{-ax}K_0(ar)$ ($a=\mathrm{Pe}/2$), Graf's addition theorem, and $e^{\pm a\cos\varphi}\cos\varphi$ Bessel expansions, the $\cos\varphi$ projection of $\hat w - \theta\hat v = 0$ yields $1 + \theta C(\mathrm{Pe}) = 0$ with the exact series
$$C(\mathrm{Pe}) = -4 I_1(a)^2 I_0(a) K_0(a) + 8\sum_{k=1}^{\infty} (-1)^{k+1} \bigl[I_k'(a)\bigr]^2 I_k(a) K_k(a), \qquad C(0^+) = 1.$$
Cross-checked against 2D midpoint quadrature: `M*(series - quad) = 1.3863 = 2 ln 2` identically for $M=128,256,512,1024$ (`reproduce_verify.py`). Higher azimuthal harmonics ($m\ge 2$) are unbalanced on a circle, physically explaining the crescent/boomerang deformation of traveling droplets (Fig. 3b–c, Fig. 5c–d).

**Circular stability:** Perturbing $r = \hat R + \delta e^{im\varphi + \hat s\hat t}$ gives the Bessel Wronskian dispersion relation quoted above; for $m=1$, $2I_1(0)K_1(0)=1$ gives universal drift onset $\theta_c^{(1)}=-1$; for $m\ge 2$, $-z^2[1/m + 2\theta I_m(z)K_m(z)]$ has a unique positive maximum defining $\hat R_{c,m}(\theta)$. For a planar stationary interface, $\hat k^3 + \hat s(1 + \theta\hat k/\sqrt{\hat k^2+\hat s})=0$ gives exact marginal traveling-undulation cutoff $\hat k_{\max}(\theta)=a|\theta|-1$ (Fig. 1a).

---

## 4. Controlled & In-Situ Rate Measurements, Stationarity Assessment & Kinetic PBE (`pbe_solver.py`, `pbe_master.py`, `long_stationarity.py`)

Controlled single-droplet runs (`controlled_single.py`, $L=160, \Delta x=1.25$) confirm:
- At $D_{22}=0.10, \tilde D=-0.18$: droplets with $R=4\text{–}12$ relax into stable traveling crescents (aspect ratio $1.9\text{–}3.8$, $v\approx 0.018\text{–}0.027$), while $R=15$ breaks at $t_{\mathrm{brk}}=3175\text{–}3325$ (near-equal split $z\approx 0.51\text{–}0.61$) and $R=22,28$ break in $t_{\mathrm{brk}}=975\text{–}1350$ (satellite shedding $z\approx 0.85\text{–}0.90$ and multi-fragmentation). Motion-induced crescent elongation pushes the PDE breakup threshold above the stationary-circle $\hat R_{c,2}$.
- At $D_{22}=0.10, \tilde D=-0.25$: every isolated circular droplet $R=3\text{–}28$ breaks up ($t_{\mathrm{brk}}=1600\text{–}1825$ for $R=3\text{–}4$, $75\text{–}125$ for $R=8\text{–}28$ from initial circular transient overshoot).
- **Controlled Ostwald test** ($\tilde D=0$ vs $\tilde D=-0.25$, $L=128$, pair $(6,12)$ and $(5,15)$): passive $\tilde D=0$ shrinks the smaller droplet ($88\to 32$, $52\to 24$), while isolated traveling $\tilde D=-0.25$ droplets stay constant ($232\to 232$, $210\to 210$ after background equilibration). **Yet inside the chaotic droplet gas**, binned $\langle dA/dt\rangle$ reveals systematic **evaporation of small satellites** ($d<16$: $G=-0.22\pm 0.01$ at $d<10$, $-0.04\pm 0.01$ at $d\in[10,16)$) and growth of large droplets ($d\in[46,65)$: $G=+0.23\pm 0.02$ at $\tilde D=-0.25$).

**Mass-conserving Smoluchowski PBE:** Using vectorized fixed-pivot discretization (`FastSmoluchowskiPBE`, exact area conservation $|\Delta f|/f < 5\times 10^{-15}$, verified against the exact analytic Rayleigh solution and independent finite-$L$ Gillespie MC):
$$\partial_t n(A) = \frac{1}{2}\!\int_0^A\!\!K(A',A-A')n(A')n(A-A')\,dA' - n(A)\!\int_0^\infty\!\!K(A,A')n(A')\,dA' - B(A)n(A) + \!\int_A^\infty\!\!B(A')K_{\mathrm{frag}}(A|A')n(A')\,dA' - D(A)n(A) - \partial_A\!\left[c_{\mathrm{sat}}\sqrt{A}\,n(A)\right],$$
where $c_{\mathrm{sat}}(t)$ is fixed instantaneously to return all dissolved area $J_{\mathrm{evap}}=\int A D(A)n(A)\,dA$ onto surviving droplets (conserving $f$ to machine precision).

### 4.1 Original Moderate-Window Single-Seed Runs ($t\in[15\mathrm{k},45\mathrm{k}]$) and Stationarity Caveat

**Table 2a: Single-seed ($s=0$) PDE window averages ($t\in[15\mathrm{k},45\mathrm{k}]$ unless noted) vs kinetic PBE predictions** (`pbe_master.py`, `summary_results.json`). Note $\mathrm{KS}_{1/2}$ (first-half vs second-half KS distance): for $\tilde D = -0.18, -0.20, -0.22$ (and the shorter $\bar\phi=-0.42,-0.35$ runs), $\mathrm{KS}_{1/2}$ **exceeds** the PBE error, demonstrating that these $t\in[15\mathrm{k},45\mathrm{k}]$ distributions are averages over still-evolving coarsening transients rather than converged stationary targets.

| Run ($D_{22}, \tilde D, \bar\phi, L$) | $N_{\mathrm{PDE}}$ | $\langle d\rangle\pm\sigma_d$ | $\alpha_{\mathrm{MoM}}$ ($\alpha_{\mathrm{MLE}}$) | $P_{\mathrm{pol}}$ | $\mathbf{\mathrm{KS}_{1/2}}$ | $\eta_{\mathrm{SI}}$ | $B_{\mathrm{pow}}(A)$ | $\beta_a$ | Rayleigh $W_1$/KS | Const-$K$+disG $W_1$/KS | SI-ball+disG $W_1$/KS |
|---|---:|---:|---:|---:|---:|---:|---|---:|---:|---:|---:|
| `0.10, -0.18, -0.50, 288` (evolving) | 12.0 | $37.63\pm 13.66$ | 7.59 (6.75) | 0.898 | **0.208** | 0.671 | $9.89{\times}10^{-14}A^{2.69}$ | 0.82 | 5.21 / 0.205 | 1.35 / 0.075 | **0.97 / 0.050** |
| `0.10, -0.20, -0.50, 288` (evolving) | 14.9 | $33.77\pm 12.23$ | 7.62 (6.77) | 0.881 | **0.191** | 0.681 | $8.21{\times}10^{-13}A^{2.54}$ | 0.68 | 4.70 / 0.202 | 1.86 / 0.086 | **1.07 / 0.058** |
| `0.10, -0.22, -0.50, 288` (evolving) | 16.1 | $32.36\pm 11.56$ | 7.84 (6.29) | 0.889 | **0.288** | 0.668 | $4.83{\times}10^{-11}A^{2.12}$ | 0.66 | 5.57 / 0.204 | 2.87 / 0.115 | **2.50 / 0.131** |
| `0.10, -0.25, -0.50, 288` (`15–45k`) | 20.1 | $28.11\pm 12.44$ | 5.11 (4.41) | 0.843 | 0.061 | 0.723 | $6.82{\times}10^{-10}A^{1.92}$ | 0.64 | 3.66 / 0.138 | **1.07 / 0.067** | 2.11 / 0.105 |
| `0.10, -0.25, -0.50, 384` (`15–33k`) | 35.6 | $28.30\pm 12.18$ | 5.40 (4.75) | 0.849 | 0.044 | 0.610 | $2.04{\times}10^{-9}A^{1.75}$ | 0.62 | 4.03 / 0.175 | **1.34 / 0.065** | 2.03 / 0.087 |
| `0.10, -0.25, -0.50, 480` (`15–30k`) | 55.2 | $27.87\pm 13.44$ | 4.30 (3.78) | 0.827 | 0.131 | 0.625 | $7.18{\times}10^{-9}A^{1.61}$ | 0.60 | 4.05 / 0.144 | **1.91 / 0.102** | 3.06 / 0.144 |
| `0.10, -0.25, -0.42, 288` (`15–35k`) | 18.2 | $32.72\pm 13.10$ | 6.23 (4.87) | 0.893 | **0.146** | 1.053 | $7.30{\times}10^{-10}A^{1.86}$ | 0.64 | 4.66 / 0.188 | **2.21 / 0.107** | 2.62 / 0.135 |
| `0.10, -0.25, -0.35, 288` (`15–35k`) | 18.1 | $34.77\pm 14.21$ | 5.99 (4.89) | 0.911 | **0.183** | 1.458 | $2.03{\times}10^{-9}A^{1.71}$ | 0.76 | 3.82 / 0.153 | **1.62 / 0.084** | 2.19 / 0.103 |
| `0.05, -0.125, -0.50, 576` (`40–80k`) | 45.3 | $37.84\pm 18.13$ | 4.36 (3.82) | 0.387 | 0.076 | 0.580 | $1.05{\times}10^{-8}A^{1.32}$ | 0.82 | 5.20 / 0.138 | **2.90 / 0.088** | 4.65 / 0.139 |

*(Independent Gillespie finite-$L$ MC cross-check for `ballSI_powB_betaF` matches the deterministic PBE closely: `Dt=-0.20` MC $34.02\pm 11.62$ vs PBE $33.18\pm 12.58$; `Dt=-0.25` MC $25.60\pm 10.82$ vs PBE $26.11\pm 10.77$. In the $\bar\phi$ sweep at $\tilde D=-0.25$, $\langle d\rangle$ grows as $f^{0.71}$ — steeper than constant-rate $f^{1/(2(p+1))}=f^{0.17}$ because crowding and higher $P_{\mathrm{pol}}$ raise $K_{\mathrm{eff}}$ from $3.05\to 3.91\to 5.29$.)*

### 4.2 Extended Multi-Seed Stationarity & Late-Time PBE Analysis ($t\le 135{,}000$)

To test whether the four $D_{22}=0.10, \bar\phi=-0.50, L=288$ couplings reach genuine stationarity and quantify seed-to-seed spread, we integrated independent spinodal seeds (`s0`, `s1` to $t=135{,}000$ at all four couplings; plus `s2` to $t=105{,}000$ at $\tilde D=-0.22, -0.25$; $\Delta t_{\mathrm{frame}}=40$; `long_stationarity.py`, `analyze_long_and_plots.py`).

First, on the original $[15\mathrm{k}, 45\mathrm{k}]$ window, the extra seeds confirm strong drift and seed spread at $\tilde D=-0.22$ (`s0`: $N=16.14, \langle d\rangle=32.36\pm 11.55, \alpha=7.85, \mathrm{KS}_{1/2}=0.288$; `s1`: $N=20.43, \langle d\rangle=28.07\pm 12.06, \alpha=5.42, \mathrm{KS}_{1/2}=0.135$, drifting from $N=23.0$ in $[25\mathrm{k},30\mathrm{k}]$ to $18.9$ in $[40\mathrm{k},45\mathrm{k}]$; `s2`: $N=14.29, \langle d\rangle=34.17\pm 13.18, \alpha=6.72, \mathrm{KS}_{1/2}=0.142$; inter-seed $\mathrm{KS}=0.080\text{–}0.245$, $W_1=2.25\text{–}6.14$).

**Table 2b: Extended late-time multi-seed diagnostics and PBE comparison** ($D_{22}=0.10, \bar\phi=-0.50, L=288, \Delta t=0.4, \Delta t_{\mathrm{frame}}=40$; Fig. 2 and Fig. 5).

| Coupling & Regime (window) | $N_{\mathrm{mean}}$ | $\langle d\rangle\pm\sigma_d$ | $\alpha_{\mathrm{MoM}}$ | $P_{\mathrm{pol}}$ | $\mathrm{KS}_{1/2}$ ($W_{1,1/2}$) | Inter-seed KS ($W_1$) | Rayleigh $W_1$/KS | Const-$K$+disG $W_1$/KS | SI-ball+disG $W_1$/KS |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **`Dt=-0.18` evolving** (`[75k,135k]`) | | | | | | | | | |
|   `s0` | 8.99 | $43.04\pm 17.53$ | 6.03 | 0.883 | **0.215** (6.18) | — | 6.09 / 0.150 | **2.88 / 0.093** | 3.17 / 0.138 |
|   `s1` | 8.62 | $43.69\pm 18.44$ | 5.61 | 0.890 | **0.137** (4.65) | — | 4.73 / 0.132 | 2.09 / 0.077 | **1.94 / 0.064** |
|   pooled (`s0,s1`) | 8.80 | $43.35\pm 17.98$ | 5.81 | 0.887 | 0.137–0.215 | 0.076 (2.48) | 5.10 / 0.132 | **2.14 / 0.065** | 2.47 / 0.099 |
| **`Dt=-0.20` slow relax.** (`[75k,135k]`) | | | | | | | | | |
|   `s0` | 9.19 | $41.93\pm 18.84$ | 4.95 | 0.885 | 0.064 (2.09) | — | 6.94 / 0.201 | **4.26 / 0.126** | 6.21 / 0.183 |
|   `s1` ($0.087$ on `[90k,135k]`) | 9.04 | $40.68\pm 22.25$ | 3.34 | 0.882 | **0.165** (5.75) | — | 5.23 / 0.165 | **3.62 / 0.125** | 6.75 / 0.199 |
|   pooled (`s0,s1`) | 9.11 | $41.31\pm 20.61$ | 4.02 | 0.884 | 0.064–0.165 | **0.138** (4.33) | 6.01 / 0.158 | **3.43 / 0.106** | 6.44 / 0.186 |
| **`Dt=-0.22` bistable** (`[60k,135k]`) | | | | | | | | | |
|   `s0` **spontaneous crystal** | 8.57 | $46.77\pm 10.42$ | **20.15** | 0.909 | **0.028** (0.40) | **0.593** (15.00) | 19.66 / 0.799 | 14.29 / 0.725 | 14.01 / 0.760 |
|   `s1` **stationary chaotic** | 12.10 | $35.65\pm 18.10$ | 3.88 | 0.803 | **0.038** (0.97) | — | 4.30 / 0.143 | **2.50 / 0.091** | 4.65 / 0.153 |
|   chaotic `s1,s2` (`[60k,105k]`) | 12.35 | $35.33\pm 17.80$ | 3.94 | 0.849 | 0.066–0.118 (1.89–2.45) | **0.034** (1.08) | 4.89 / 0.162 | **2.85 / 0.113** | 4.84 / 0.174 |
| **`Dt=-0.25` stationary** (`[75k,135k]`) | | | | | | | | | |
|   `s0` | 15.74 | $30.48\pm 17.05$ | 3.20 | 0.771 | **0.059** (2.06) | — | 4.23 / 0.151 | **3.21 / 0.096** | 5.08 / 0.167 |
|   `s1` | 13.85 | $32.59\pm 18.23$ | 3.19 | 0.813 | **0.027** (0.64) | — | 5.24 / 0.194 | **4.03 / 0.134** | 6.66 / 0.224 |
|   pooled (`s0,s1`; `[90k,135k]` $\Delta$KS 0.055) | 14.79 | $31.47\pm 17.65$ | 3.18 | 0.792 | 0.027–0.059 | **0.077** (2.26) | 4.67 / 0.171 | **3.60 / 0.114** | 5.84 / 0.194 |
|   3-seed (`s0,s1,s2`, `[60k,105k]`) | 16.11 | $30.25\pm 16.67$ | 3.29 | 0.790 | 0.059–0.098 (1.90–2.33) | 0.038–0.154 (1.23–4.72) | 4.08 / 0.143 | **3.11 / 0.096** | 4.67 / 0.155 |

Four physical findings emerge from Table 2b and Fig. 5:
1. **Long coarsening/broadening timescales**: Across all four couplings, $t\in[15\mathrm{k},45\mathrm{k}]$ is still evolving from spinodal coarsening. Even at $\tilde D=-0.25$, the upper tail broadens gradually until $t\gtrsim 60\mathrm{k}\text{–}75\mathrm{k}$ ($\alpha_{\mathrm{MoM}}: 5.1\to 3.18$, $\langle d\rangle: 28.1\to 31.5$, $N: 20.1\to 14.8$), consistent with Brauns & Marchetti's own choice of $t\in[60\mathrm{k}, 200\mathrm{k}]$. At $\tilde D=-0.18$, both seeds continue slowly coarsening through $t=135\mathrm{k}$ ($N\approx 6.8\text{–}7.7$ in $[120\mathrm{k},135\mathrm{k}]$), so stationarity is not yet reached at $L=288$.
2. **Spontaneous spinodal bistability at $\tilde D=-0.22$**: Over $[60\mathrm{k},135\mathrm{k}]$, `s0` locks into a rock-solid stationary 8-droplet traveling crystal ($\mathrm{KS}_{1/2}=0.028$, $d\in[47.8,52.7]$ at $t=135\mathrm{k}$, only 25 mergers vs 150 satellite-shedding splits and 173 dissolutions in 75k; Fig. 5c), whereas `s1` and `s2` reach a reproducible stationary chaotic droplet gas ($\mathrm{KS}_{1/2}=0.038$, inter-seed $\mathrm{KS}=0.034, W_1=1.08$ on $[60\mathrm{k},105\mathrm{k}]$; Fig. 5d). Well-mixed PBE fails on the crystal (`KS=0.725`), as expected whenever spatial ordering suppresses collisions, while `Const-K + disG` captures the chaotic branch to $W_1=2.50$ (7.0%), $\mathrm{KS}=0.091$.
3. **Coalescence kernel hierarchy in the broad late-time regime**: Once large deformed crescents ($d\sim 60\text{–}90$) populate the stationary tail, `Const-K + disG` consistently outperforms `SI-ball + disG` ($W_1=2.50\text{–}3.60, \mathrm{KS}=0.091\text{–}0.114$ on the stationary chaotic branches at $\tilde D=-0.22, -0.25$, improving over Rayleigh by $1.3\times\text{–}1.7\times$ in $W_1$ and $1.5\times\text{–}1.6\times$ in KS), whereas the circular-droplet $v_{\mathrm{SI}}\propto d^{-1}$ kernel over-concentrates probability near the peak (`SI-ball+disG` $W_1=4.65\text{–}6.44$).
4. **Honest target-spread vs model-error comparison**: On the genuinely stationary chaotic targets ($\tilde D=-0.22$ `s1`/`s1+s2`, $\tilde D=-0.25$ `s0,s1`), `Const-K + disG` errors ($W_1=2.50\text{–}3.60, \mathrm{KS}=0.091\text{–}0.114$) genuinely exceed the internal non-stationarity ($\mathrm{KS}_{1/2}=0.027\text{–}0.059, W_{1,1/2}=0.64\text{–}2.06$) and are comparable to or slightly larger than inter-seed spread ($\mathrm{KS}=0.034\text{–}0.077, W_1=1.08\text{–}2.26$). On $\tilde D=-0.18$ and $-0.20$, split-half drift and finite-$N$ seed spread ($\mathrm{KS}_{1/2}$ up to $0.215$, inter-seed $\mathrm{KS}=0.138$) remain comparable to or larger than the PBE discrepancy.

---

## 5. Initial-Condition Independence & Coexisting Traveling Crystals (`ic_and_conv.py`, `continue_ics.py`)

**Table 3: IC test at strong nonreciprocity** ($D_{22}=0.10, \tilde D=-0.25, \bar\phi=-0.50, L=288, N_{\mathrm{grid}}=192, \Delta t=0.4$). Because measurement windows $T_{\mathrm{meas}}$ differ across runs, we report both raw counts $M/S$ and **per-unit-time rates** $R_M = M/T_{\mathrm{meas}}$ and $R_S = S/T_{\mathrm{meas}}$ (in $10^{-3}$ per unit time).

| Initial Condition (window, $T_{\mathrm{meas}}$) | $N_{\mathrm{mean}}$ | $f$ | $\langle d\rangle\pm\sigma_d$ | $\alpha_{\mathrm{MoM}}$ | $P_{\mathrm{pol}}$ | $M / S$ | $R_M / R_S$ ($\times 10^{-3}$) | $\mathrm{KS}_{\mathrm{vs\ spin}}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `spinodal` ($15\text{–}45\mathrm{k}$, $30\mathrm{k}$) | 20.1 | 0.229 | $28.11\pm 12.44$ | 5.11 | 0.843 | 215 / 341 | **7.17 / 11.37** | 0.000 |
| `lattice_large` $3{\times}3$ ($15\text{–}30\mathrm{k}$, $15\mathrm{k}$) | 21.3 | 0.229 | $27.36\pm 12.09$ | 5.12 | 0.788 | 124 / 184 | 8.27 / 12.27 | **0.041** |
| `bimodal` ($15\text{–}30\mathrm{k}$, $15\mathrm{k}$) | 19.7 | 0.230 | $27.19\pm 15.22$ | 3.19 | 0.844 | 101 / 188 | 6.73 / 12.53 | 0.121 |
| `lattice_small` $6{\times}6$ unal. ($15\text{–}30\mathrm{k}$, $15\mathrm{k}$) | 23.5 | 0.228 | $26.64\pm 9.71$ | 7.52 | 0.853 | 95 / 139 | 6.33 / 9.27 | 0.128 |
| `counter_bands` ($15\text{–}30\mathrm{k}$ $\to$ `c2` $25\text{–}40\mathrm{k}$, $15\mathrm{k}$) | $24.7\to 14.2$ | 0.231 | $24.44\to 32.35$ | 3.42 | $0.563\to\mathbf{0.858}$ | 91 / 148 | 6.07 / 9.87 | 0.179 |
| `single_drop` ($15\text{–}30\mathrm{k}$ $\to$ `c2` $30\text{–}45\mathrm{k}$, $15\mathrm{k}$) | $8.0\to 12.3$ | 0.235 | $34.79\to 29.47$ | 1.20 | $0.784\to 0.659$ | 58 / 157 | 3.87 / 10.47 | 0.187 |
| `slab` ($15\text{–}30\mathrm{k}$ $\to$ `c2` $30\text{–}45\mathrm{k}$, $15\mathrm{k}$) | $6.8\to 10.3$ | 0.233 | $45.96\to 34.02$ | 1.61 | $0.898\to 0.656$ | 45 / 147 | 3.00 / 9.80 | 0.267 |
| `lattice_aligned` $6{\times}6$ ($15\text{–}30\mathrm{k}$, $15\mathrm{k}$) | **36.0** | 0.223 | $22.53\pm 2.72$ | **68.39** | 0.835 | **2 / 2** | **0.13 / 0.13** ($54\times / 85\times$) | **0.461** |
| `lattice_aligned_c2` ($35\text{–}55\mathrm{k}$, $20\mathrm{k}$) | **19.7** | 0.227 | $30.38\pm 5.49$ | **30.61** | **0.963** | **22 / 26** | **1.10 / 1.30** (**$6.5\times / 8.7\times$**) | **0.301** |
| `lat6_kick10` (+10% noise, $+15\text{–}30\mathrm{k}$, $15\mathrm{k}$) | **20.1** | 0.227 | $30.11\pm 5.25$ | **32.93** | **0.960** | **12 / 17** | **0.80 / 1.13** (**$9.0\times / 10.0\times$**) | **0.278** |
| `lat5_aligned` $5{\times}5$ ($15\text{–}30\mathrm{k}$, $15\mathrm{k}$) | **25.8** | 0.225 | $26.64\pm 3.82$ | **48.74** | 0.724 | **15 / 24** | **1.00 / 1.60** (**$7.2\times / 7.1\times$**) | **0.337** |
| `lat7_aligned` $7{\times}7$ ($15\text{–}30\mathrm{k}$, $15\mathrm{k}$) | 25.9 | 0.226 | $25.75\pm 7.84$ | 10.79 | 0.917 | 61 / 69 | 4.07 / 4.60 | 0.188 |
| `lat8_aligned` $8{\times}8$ ($15\text{–}30\mathrm{k}$, $15\mathrm{k}$) | 19.5 | 0.229 | $29.34\pm 10.55$ | 7.73 | 0.902 | 76 / 120 | 5.07 / 8.00 | 0.114 |

Relative to the spinodal chaotic gas ($R_M = 7.17\times 10^{-3}, R_S = 11.37\times 10^{-3}$), the restructured ordered traveling crystals suppress **per-unit-time merger rates by $6.5\times$** (`lattice_aligned_c2`), **$7.2\times$** (`lat5_aligned`), and **$9.0\times$** (`lat6_kick10`), and **per-unit-time breakup rates by $7.1\times$–$10.0\times$** (with $54\times$ merger / $85\times$ breakup suppression in the initial un-restructured $6\times 6$ crystal over $t\in[15\mathrm{k},30\mathrm{k}]$).

**Weak-nonreciprocity contrast** ($D_{22}=0.10, \tilde D=-0.16, \bar\phi=-0.50, L=192$): `spinodal` ($N=7.0, \langle d\rangle=34.0, M/S=2/1$), `single_drop` ($2.1, 58.0, 3/5$), `slab` ($3.7, 45.0, 0/3$), `lattice_aligned` ($10.6, 27.4, 4/0$), `lattice_large` ($7.5, 32.3, 5/0$). And as shown in Section 4.2, at $\tilde D=-0.22, L=288$, multistability between an ordered traveling crystal and a chaotic gas appears spontaneously even across random spinodal seeds (`s0` vs `s1, s2`).

---

## 6. Convergence Tables (`L`, $\Delta x$, $\Delta t$, Dealiasing, Segmentation Threshold)

**Table 4: Convergence at anchor $D_{22}=0.10, \tilde D=-0.25, \bar\phi=-0.50$** (moderate measurement windows $t\in[15\mathrm{k}, 27\text{–}45\mathrm{k}]$).

| Test | $L$ | $\Delta x$ | $\Delta t$ | Dealias | $N_{\mathrm{mean}}$ ($N/L^2{\times}10^4$) | $f$ | $\langle d\rangle\pm\sigma_d$ | $\alpha_{\mathrm{MoM}}$ | $P_{\mathrm{pol}}$ | $v$ |
|---|---:|---:|---:|---|---:|---:|---:|---:|---:|---:|
| `conv_L144` | 144 | 1.5 | 0.4 | 2/3 | 4.8 (2.31) | 0.229 | $28.64\pm 12.70$ | 5.09 | 0.892 | 0.0527 |
| `conv_L192` | 192 | 1.5 | 0.4 | 2/3 | 9.6 (2.60) | 0.227 | $28.23\pm 8.73$ | 10.46 | 0.918 | 0.0469 |
| `ss_D10_Dt25_p50` | 288 | 1.5 | 0.4 | 2/3 | 20.1 (2.42) | 0.229 | $28.11\pm 12.44$ | 5.11 | 0.843 | 0.0518 |
| `conv_L384` | 384 | 1.5 | 0.4 | 2/3 | 35.6 (2.41) | 0.229 | $28.30\pm 12.18$ | 5.40 | 0.849 | 0.0502 |
| `conv_L480` | 480 | 1.5 | 0.4 | 2/3 | 55.2 (2.40) | 0.229 | $27.87\pm 13.44$ | 4.30 | 0.827 | 0.0522 |
| `conv_dx200` (s=1) | 288 | 2.0 | 0.4 | 2/3 | 20.2 (2.44) | 0.228 | $27.96\pm 12.45$ | 5.05 | 0.851 | 0.0498 |
| `conv_dx100` (s=1) | 288 | 1.0 | 0.25 | 2/3 | 25.1 (3.03) | 0.226 | $25.82\pm 8.96$ | 8.31 | 0.907 | 0.0521 |
| `conv_dt080` (s=1) | 288 | 1.5 | 0.8 | 2/3 | 23.8 (2.87) | 0.227 | $26.33\pm 9.90$ | 7.07 | 0.898 | 0.0514 |
| `conv_dt020` (s=1) | 288 | 1.5 | 0.2 | 2/3 | 25.2 (3.04) | 0.226 | $25.69\pm 9.25$ | 7.70 | 0.876 | 0.0519 |
| `conv_dl12` (s=1) | 288 | 1.5 | 0.4 | 1/2 | 22.7 (2.74) | 0.228 | $26.26\pm 11.99$ | 4.79 | 0.854 | 0.0532 |

*Discretization vs flocking-variance honesty:* Across the single-seed (`s=1`) checks at $\Delta x=1.0, 1.5, 2.0$, $\Delta t=0.2, 0.4, 0.8$, and dealiasing $1/2$ vs $2/3$, both $v = 0.0518\pm 0.0011$ (<2%) and $f = 0.227\pm 0.001$ (<0.5%) converge tightly, while $N_{\mathrm{mean}}$ varies up to **+25%** ($20.1\text{–}25.2$), $\langle d\rangle$ shifts by $\pm 1.2$ ($25.69\text{–}28.11$), and $\alpha_{\mathrm{MoM}}$ varies up to **+63%** ($4.79\text{–}8.31$). This spread is non-monotonic in $\Delta t$ and correlates with slow wandering of $P_{\mathrm{pol}}\in[0.843, 0.907]$ and finite-window broadening at $L=288$ (Section 4.2). At $L=288,384,480$, $N/L^2$ is constant to 0.8% and $\langle d\rangle$ to 1.5% over comparable moderate windows.

**Segmentation threshold sensitivity (`conv_L480` final snapshot):** `thresh=-0.2`: $N=51, f=0.245, \langle d\rangle=28.59\pm 16.95$; `thresh=0.0`: $N=52, f=0.231, \langle d\rangle=27.31\pm 16.61$; `thresh=+0.2`: $N=52, f=0.217, \langle d\rangle=26.34\pm 16.38$ (minimal $\pm 4\%$ shift; `min_area=4` vs `16` identical on `ss_D10_Dt25_p50` and shifts `conv_L480` `<d>` by only $1.7\%$).

---

## 7. Honest Limitations & What Remains Open

1. **Semi-analytical rather than purely a priori PBE:** Breakup rate $B(A)=b_0 A^p$, coalescence scale $K_0/\eta$, fragmentation shape $a$, evaporation $D(A)$, and polar order $P_{\mathrm{pol}}$ are measured in situ from the 2D PDE rather than derived purely analytically from the chaotic nonlinear PDE. Moreover, in the broad late-time chaotic regime ($t\ge 60\mathrm{k}\text{–}75\mathrm{k}$), large deformed droplets flatten $v(d)$ so that constant-$K$ outperforms the circular $v_{\mathrm{SI}}\propto d^{-1}$ ballistic kernel.
2. **Very slow relaxation and finite-$N$ fluctuations at weaker couplings ($\tilde D=-0.18, -0.20$):** Even through $t=135{,}000$, $\tilde D=-0.18$ continues slowly coarsening ($N\approx 7\text{–}9$ in $L=288$, $\mathrm{KS}_{1/2}=0.137\text{–}0.215$), and $\tilde D=-0.20$ exhibits slow relaxation and inter-seed spread ($\mathrm{KS}=0.138, W_1=4.33$) comparable to the PBE discrepancy. Much larger domains ($L\ge 576$) and $t\gtrsim 3\times 10^5$ are needed to reach low-variance stationary distributions at weaker couplings.
3. **Sharp-interface limit not fully reached at $\theta=-6.25$:** $D_{22}=0.05$ still has $|\theta|D_{22}=0.313$; going to $D_{22}\le 0.02$ ($L\ge 1200$) is needed to confirm the asymptotic collapse of $\langle\hat d\rangle(\theta)$ and test whether $P_{\mathrm{pol}}$ vanishes as $D_{22}\to 0$ or $L\to\infty$.
4. **Long-time stability of coexisting traveling crystals:** At $\tilde D=-0.25$, `lat6_kick10`, `lattice_aligned_c2`, and `lat5_aligned` survived $15\text{–}35\times 10^3$ time units with per-unit-time merger rates suppressed $6.5\text{–}9.0\times$ and breakup rates suppressed $7.1\text{–}10.0\times$; at $\tilde D=-0.22$, `seed=0` remained an ordered 8-droplet crystal for $75{,}000$ time units ($t\in[60\mathrm{k},135\mathrm{k}]$). Determining whether these crystals have strictly infinite or exponentially long finite lifetimes—and whether spontaneous crystallization persists at $L\gg 288$—remains open. Similarly, `single_drop_c2` and `slab_c2` were still climbing toward $N=20$ at $t=45{,}000$.
5. **BM Fig. 12 comparison:** Extending $\tilde D=-0.25, L=288$ to $t\in[75\mathrm{k},135\mathrm{k}]$ lowers $\alpha_{\mathrm{MLE}}$ from $4.41$ to $2.74$ ($\Gamma_{\mathrm{MLE}}(2.74, 11.48)$), closer to BM Fig. 12's $\Gamma(2, 14.0)$, but exact reproduction remains open because arXiv:2306.08868 omits the exact $(D_{22}, \tilde D, L)$ used in Fig. 12.

## 8. Reproducibility

All files are self-contained inside this submission folder:
- `reproduce_verify.py` — fast standalone check (<20 s, 1 CPU core): `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 reproduce_verify.py`
- `nrch2d.py`, `droplets.py`, `sharp_interface.py`, `pbe_solver.py`, `pbe_master.py`, `measure_ss.py`, `long_stationarity.py`, `analyze_long_and_plots.py`, `ic_and_conv.py`, `continue_ics.py`, `controlled_single.py`
- `summary_results.json`, `explore_2d.json`, `diag_snapshots.json`, `single_D22_0.10_Dt_0.180.json`, `single_D22_0.10_Dt_0.250.json`, `searches.txt`
- Figures: `fig1_theory_and_rates.png`, `fig2_pbe_vs_pde.png`, `fig3_ic_and_bistability.png`, `fig4_scaling_and_conv.png`, `fig5_stationarity_multiseed.png`.
