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

2. **Mass-conserving kinetic population balance equation (PBE)** built from PDE-derived/measured rates (unbinned Poisson MLE for breakup $B(A)=b_0 A^p$, U-shaped satellite shedding $K_{\mathrm{frag}}(z)=\mathrm{Beta}(a,a)$ with $a\in[0.60,0.82]$, ballistic coalescence kernel $K_{\mathrm{SI}}(A_1,A_2) = (2\eta/\sqrt{\pi})(d_1+d_2)\sqrt{(v_1-v_2)^2 + \sigma_\perp^2(v_1^2+v_2^2)}$, and sub-critical Ostwald evaporation $D(A)=d_0 e^{-A/A_d}$ balanced by area-conserving perimeter growth):
   - Exact analytic baseline: for constant $K_0$, linear $B(A)=b_0 A$, and uniform binary splitting, $n_{\mathrm{ss}}(A) = (f/A_*^2)e^{-A/A_*}$ with $A_* = \sqrt{K_0 f/(2b_0)}$ gives a Rayleigh distribution in $d=\sqrt{A}$ ($\alpha_{\mathrm{MoM}}=\pi/(4-\pi)=3.660$). For $B(A)=b_0 A^p$, balance yields $\langle d\rangle \propto (f K_0/b_0)^{1/(2(p+1))}$.
   - With PDE-extracted rates ($B(A)$, $\eta$, $a$, $D(A)$), the PBE reproduces the full 2D PDE stationary $P(\sqrt{A})$ across $\tilde D = -0.18\text{ to }-0.25$ ($D_{22}=0.10, L=288$) with **Kolmogorov–Smirnov distance $\mathrm{KS}=0.050\text{–}0.131$** and **Wasserstein-1 error $W_1=0.97\text{–}2.50$ (2.6–7.7% of $\langle d\rangle$)**. Relative to the Rayleigh baseline ($W_1=3.66\text{–}5.57$, $\mathrm{KS}=0.138\text{–}0.205$), the best PBE model reduces $W_1$ by $2.2\times\text{–}5.4\times$ across those four couplings (`Dt=-0.18`: $5.4\times W_1, 4.1\times\mathrm{KS}$; `-0.20`: $4.4\times W_1, 3.5\times\mathrm{KS}$; `-0.22`: $2.2\times W_1, 1.56\times\mathrm{KS}$; `-0.25`: `Const-K+disG` $3.4\times W_1, 2.06\times\mathrm{KS}$ vs `SI-ball+disG` $1.73\times W_1, 1.31\times\mathrm{KS}$). At $L=480$ (`conv_L480`) and $D_{22}=0.05$ (`si_D05`), `Const-K+disG` achieves $2.1\times/1.41\times$ and $1.8\times/1.57\times$ ($W_1/\mathrm{KS}$), whereas `SI-ball+disG` gives $1.32\times/1.00\times$ and $1.12\times/0.99\times$ because large deformed droplets flatten $v(d)$.
   - Crucially, the dimensionless capture efficiency in $K_{\mathrm{SI}}$ stays nearly constant at **$\eta \in [0.668, 0.723]$** (median **0.676**) across all four couplings at $D_{22}=0.10, \bar\phi=-0.50, L=288$ (and $0.580\text{–}0.625$ at $L=384,480$ and $D_{22}=0.05$).
   - We discover two essential physical mechanisms absent from naive coalescence–breakup models: **(i) strongly U-shaped satellite shedding** ($a\approx 0.60\text{–}0.82$, not equal fission), and **(ii) forward Ostwald evaporation of small satellites** ($d<16$ shrinks at $G<0$ and dissolves; $d>46$ grows at $G>0$; verified by passive control $\tilde D=0$ vs active $\tilde D=-0.25$).

3. **Spontaneous polar flocking and partial breakdown of universal IC-independence**:
   - **Answer to the IC-independence question: NOT universally independent in 2D, even deep in the chaotic regime!**
   - At $D_{22}=0.10, \tilde D=-0.25, \bar\phi=-0.50, L=288$: disordered/unaligned ICs (`spinodal`, `lattice_large` $3\times 3$, `bimodal`, `lattice_small` $6\times 6$, `counter_bands`, and slowly shattering `single_drop` and `slab`) converge toward a single **chaotic, polar-flocked traveling-droplet gas** ($N/L^2 = 2.40\text{–}2.42\times 10^{-4}$, $\langle d\rangle \approx 28.1\pm 12.4$, $\alpha_{\mathrm{MoM}}\approx 4.3\text{–}5.4$, $P_{\mathrm{pol}} = 0.83\text{–}0.85$ persisting up to $L=480, N=55.2$!). Counter-propagating bands spontaneously polarize ($P_{\mathrm{pol}}: 0.37\to 0.40\to 0.62\to 0.86$).
   - **However**, coherently aligned traveling lattices coexist at the *exact same parameters*: an aligned $6\times 6$ lattice stays $N=36.0$, $\langle d\rangle=22.5\pm 2.7$ ($\alpha=68.4$) for $t\le 30{,}000$, then restructures into a remarkably robust **ordered $N\approx 20$ traveling crystal** ($N=19.7$, $\langle d\rangle=30.4\pm 5.5$, $\alpha=30.6$, $P_{\mathrm{pol}}=0.963$, $v=0.0408$, $18\times$ fewer collisions than the chaotic gas!) — and **survives a 10% uniform noise kick** ($N=20.1$, $\langle d\rangle=30.1\pm 5.3$, $\alpha=32.9$, $P_{\mathrm{pol}}=0.960$). An aligned $5\times 5$ lattice similarly persists ($N=25.8$, $\langle d\rangle=26.6\pm 3.8$, $\alpha=48.7$, $\mathrm{KS}_{1/2}=0.050$). At weak nonreciprocity ($\tilde D=-0.16, L=192$), five ICs yield dramatically different long-lived droplet counts ($N=2.1\text{–}10.6$, $\langle d\rangle=27.4\text{–}58.0$), confirming strong multistability near the drift-pitchfork regime.

4. **Sharp-interface scaling limit & comparison to Brauns & Marchetti Fig. 12**:
   - Halving $D_{22}$ from $0.10\to 0.05$ at fixed $\theta=-6.25$ and $L/\ell_0=61.1$ (`L=288` vs `L=576`) keeps the rescaled speed invariant to 6% ($v\langle d\rangle/D_{22} = 14.57$ vs $15.49$, vs exact SI $\sqrt{\pi}\mathrm{Pe}=13.79$; and $14.55$ at $L=480$) and Gamma shape constant ($\alpha_{\mathrm{MoM}}=4.30$ vs $4.36$ at $L=480,576$; $\alpha_{\mathrm{MLE}}=3.78$ vs $3.82$), while lowering $P_{\mathrm{pol}}$ from $0.843\to 0.387$ and shifting $\langle \hat d\rangle$ from $5.96\to 4.01$ due to finite bulk shift $|\theta|D_{22}$ ($0.625\to 0.313$) and $\ell_{\mathrm{int}}/\lambda_{\min}$ ($0.93\to 0.46$).
   - Even at $L=480$ ($N=55.2$), our steady-state distribution ($\Gamma_{\mathrm{MLE}}(3.78, 7.38)$, $\alpha_{\mathrm{MoM}}=4.30$) is narrower than Brauns & Marchetti's empirical Fig. 12 fit $\Gamma(2, 14.0)$. Note that arXiv:2306.08868 omits the exact $(D_{22}, \tilde D, L)$ used in Fig. 12 (and has a sign typo $\exp[+\sqrt{A}/14.0]$ in its caption; the plotted curve is $\exp[-\sqrt{A}/14.0]$).

**Scope caveat:** Because breakup rates $B(A)=b_0 A^p$, capture efficiency $\eta$, fragmentation shape $a$, evaporation $D(A)$, and polar order $P_{\mathrm{pol}}$ are extracted from the 2D PDE rather than derived purely in closed form from the chaotic nonlinear PDE, this work establishes a sharp-interface-guided **semi-analytical kinetic theory** (answering the entry-point strategy posed in `PC-007409`) plus a definite IC-independence/multistability finding.

---

## 1. Literature & Prior-Work Check

Exact search queries and API calls are logged in `searches.txt`. Primary sources opened and read:
- **Brauns & Marchetti (2024)**, *Phys. Rev. X* **14**, 021014 (`arXiv:2306.08868v4`, HTML + LaTeX source + `droplet-coarsening.png` Fig. 12). Sec. V poses 2D droplet kinetic theory and IC-independence; Appendix E Fig. 12 gives one empirical fit $\Gamma(2, 14.0)$ for $\sqrt{A}$ at $\bar\phi=-0.5$, $N\approx 42$, $t\in[0.6,2]\times 10^5$, omitting exact $L, D_{22}, \tilde D$.
- **Gomez, Mori & Strikwerda (2025)**, `arXiv:2509.21706v1` (HTML). Derives the sharp-interface modified Mullins–Sekerka system (Eqs. 1.12/1.15) and planar wave-train speed/transverse stability (Sec. 3, Eq. 3.7–3.11); droplet statistics are explicitly left open.
- **2025 Motile Active Matter Roadmap**, `PMC11836640` (HTML). Restates NRCH arrested coarsening / nonlinear pattern selection as open.
- **Fruchart & Vitelli (2026)**, *Nonreciprocal many-body physics* (`arXiv:2602.11111v1`, HTML). Sec. IV.4.3 describes qualitative breakup–coalescence phase-space loops (citing de Wit et al. and Girotto et al.); no kinetic theory of 2D BM NRCH traveling droplets.
- Abstracts checked on arXiv: `2612.35708` (1D conserved-Hopf wave selection), `2605.23425` (nonreciprocal surface tension/defects), `2604.17539` (chemically active emulsions/AMB+), `2603.23856` (3-variable lipid–protein), `2602.06928` (2D NRCHNS turbulence), `2508.02814` (Nonreciprocal Model B), `2503.07579` (state diagram/symmetry). Semantic Scholar citations (top 50 of `2306.08868` through Dec 2026; 0 for `2509.21706`) contain no kinetic theory of 2D BM NRCH traveling droplet size selection. (Saha & Golestanian 2025 *Nat. Commun.* **16** returned HTTP 503; noted via `2602.11111` as nonlinear nonreciprocal effervescence.)

---

## 2. Numerical Method & Validation (`nrch2d.py`, `reproduce_verify.py`)

We solve the 2D periodic BM NRCH equations with a stabilized pseudospectral **ETDRK2** integrator (`stab=2.0` Eyre linear splitting, $2/3$ dealiasing cross-checked against exact cubic $1/2$ dealiasing). The $2\times 2$ matrix exponential $\exp(\mathbf{L}(\mathbf{q})\Delta t)$ and $\varphi_{1,2}$ operators are evaluated analytically via traceless $\cosh/\sinh/\cos/\sin$ splitting with Taylor/Gauss–Legendre fallback near $\mathbf{q}=0$ and exceptional points, ensuring exact conservation of $\bar\phi$ and $\bar\psi$.

Validation results (all reproduced by `reproduce_verify.py` on 1 CPU core):
- **Linear dispersion** ($L=100, N=64, D_{22}=0.1, \tilde D=-0.2, \Delta t=0.05, T=10$): real and complex oscillatory modes match exact eigenvalues $\sigma_+(\mathbf{q})$ to $1.2\times 10^{-10}$ ($m=1$), $4.8\times 10^{-7}$ ($m=4$), $3.15\times 10^{-4}$ ($m=17$, oscillatory), and $3.7\times 10^{-8}$ ($m=4, \phi_0=0.5$, oscillatory); halving $\Delta t$ reduces error by exact factor 4 ($1.18\times 10^{-3}\to 3.15\times 10^{-4}\to 8.16\times 10^{-5}\to 2.08\times 10^{-5}$ for $\Delta t=0.1, 0.05, 0.025, 0.0125$).
- **Mass conservation & independent solver cross-check** ($64^2, \Delta t=0.01$): $|\Delta\bar\phi| = 1.11\times 10^{-16}$, $|\Delta\bar\psi| = 1.08\times 10^{-19}$; $\|\phi_{\mathrm{ETDRK2}} - \phi_{\mathrm{CN\text{-}AB2}}\|_\infty = 6.607\times 10^{-6}$ at $T=10$ (`reproduce_verify.py`; $3.022\times 10^{-6}$ at $T=20$ with `stab=2.0` check in `validate_solver.py`).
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
Cross-checked against 2D midpoint quadrature: `M*(series - quad) = 1.3863 = 2 ln 2` identically for $M=128,256,512,1024$ (`reproduce_verify.py`). Note that higher azimuthal harmonics ($m\ge 2$) are unbalanced on a circle, physically explaining the crescent/boomerang deformation of traveling droplets (Fig. 3b–c).

**Circular stability:** Perturbing $r = \hat R + \delta e^{im\varphi + \hat s\hat t}$ gives the Bessel Wronskian dispersion relation quoted above; for $m=1$, $2I_1(0)K_1(0)=1$ gives universal drift onset $\theta_c^{(1)}=-1$; for $m\ge 2$, $-z^2[1/m + 2\theta I_m(z)K_m(z)]$ has a unique positive maximum defining $\hat R_{c,m}(\theta)$. For a planar stationary interface, $\hat k^3 + \hat s(1 + \theta\hat k/\sqrt{\hat k^2+\hat s})=0$ gives exact marginal traveling-undulation cutoff $\hat k_{\max}(\theta)=a|\theta|-1$ (Fig. 1a).

---

## 4. Controlled & In-Situ Rate Measurements + Kinetic PBE (`pbe_solver.py`, `pbe_master.py`)

Controlled single-droplet runs (`controlled_single.py`, $L=160, \Delta x=1.25$) confirm:
- At $D_{22}=0.10, \tilde D=-0.18$: droplets with $R=4\text{–}12$ relax into stable traveling crescents (aspect ratio $1.9\text{–}3.8$, $v\approx 0.018\text{–}0.027$), while $R=15$ breaks at $t_{\mathrm{brk}}=3175\text{–}3325$ (near-equal split $z\approx 0.51\text{–}0.61$) and $R=22,28$ break in $t_{\mathrm{brk}}=975\text{–}1350$ (satellite shedding $z\approx 0.85\text{–}0.90$ and multi-fragmentation). Motion-induced crescent elongation pushes the PDE breakup threshold above the stationary-circle $\hat R_{c,2}$.
- At $D_{22}=0.10, \tilde D=-0.25$: every isolated circular droplet $R=3\text{–}28$ breaks up ($t_{\mathrm{brk}}=1600\text{–}1825$ for $R=3\text{–}4$, $75\text{–}125$ for $R=8\text{–}28$ from initial circular transient overshoot).
- **Controlled Ostwald test** ($\tilde D=0$ vs $\tilde D=-0.25$, $L=128$, pair $(6,12)$ and $(5,15)$): passive $\tilde D=0$ shrinks the smaller droplet ($88\to 32$, $52\to 24$), while isolated traveling $\tilde D=-0.25$ droplets stay constant ($232\to 232$, $210\to 210$ after background equilibration). **Yet inside the chaotic steady state**, binned $\langle dA/dt\rangle$ reveals systematic **evaporation of small satellites** ($d<16$: $G=-0.22\pm 0.01$ at $d<10$, $-0.04\pm 0.01$ at $d\in[10,16)$) and growth of large droplets ($d\in[46,65)$: $G=+0.23\pm 0.02$ at $\tilde D=-0.25$).

**Mass-conserving Smoluchowski PBE:** Using vectorized fixed-pivot discretization (`FastSmoluchowskiPBE`, exact area conservation $|\Delta f|/f < 5\times 10^{-15}$, verified against the exact analytic Rayleigh solution and independent finite-$L$ Gillespie MC):
$$\partial_t n(A) = \frac{1}{2}\!\int_0^A\!\!K(A',A-A')n(A')n(A-A')\,dA' - n(A)\!\int_0^\infty\!\!K(A,A')n(A')\,dA' - B(A)n(A) + \!\int_A^\infty\!\!B(A')K_{\mathrm{frag}}(A|A')n(A')\,dA' - D(A)n(A) - \partial_A\!\left[c_{\mathrm{sat}}\sqrt{A}\,n(A)\right],$$
where $c_{\mathrm{sat}}(t)$ is fixed instantaneously to return all dissolved area $J_{\mathrm{evap}}=\int A D(A)n(A)\,dA$ onto surviving droplets (conserving $f$ to machine precision).

**Table 2: Full 2D PDE steady states vs kinetic PBE predictions** (`build_all_results.py`, `summary_results.json`).

| Run ($D_{22}, \tilde D, \bar\phi, L$) | $N_{\mathrm{PDE}}$ | $f$ | $\langle d\rangle\pm\sigma_d$ | $\alpha_{\mathrm{MoM}}$ ($\alpha_{\mathrm{MLE}}$) | $P_{\mathrm{pol}}$ | $v_{\mathrm{obs}}/v_{\mathrm{SI}}$ | $\eta_{\mathrm{SI}}$ | $B_{\mathrm{pow}}(A)$ | $\beta_a$ | Rayleigh $W_1$/KS | Const-$K$+disG $W_1$/KS | SI-ball+disG $W_1$/KS |
|---|---:|---:|---:|---:|---:|---:|---:|---|---:|---:|---:|---:|
| `0.10, -0.18, -0.50, 288` | 12.0 | 0.232 | $37.63\pm 13.66$ | 7.59 (6.75) | 0.898 | $0.272d^{-0.71}$ / $0.677d^{-1}$ | **0.671** | $9.89{\times}10^{-14}A^{2.69}$ | 0.82 | 5.21 / 0.205 | 1.35 / 0.075 | **0.97 / 0.050** |
| `0.10, -0.20, -0.50, 288` | 14.9 | 0.231 | $33.77\pm 12.23$ | 7.62 (6.77) | 0.881 | $0.346d^{-0.73}$ / $0.858d^{-1}$ | **0.681** | $8.21{\times}10^{-13}A^{2.54}$ | 0.68 | 4.70 / 0.202 | 1.86 / 0.086 | **1.07 / 0.058** |
| `0.10, -0.22, -0.50, 288` | 16.1 | 0.230 | $32.36\pm 11.56$ | 7.84 (6.29) | 0.889 | $0.436d^{-0.75}$ / $1.054d^{-1}$ | **0.668** | $4.83{\times}10^{-11}A^{2.12}$ | 0.66 | 5.57 / 0.204 | 2.87 / 0.115 | **2.50 / 0.131** |
| `0.10, -0.25, -0.50, 288` | 20.1 | 0.229 | $28.11\pm 12.44$ | 5.11 (4.41) | 0.843 | $0.412d^{-0.67}$ / $1.379d^{-1}$ | **0.723** | $6.82{\times}10^{-10}A^{1.92}$ | 0.64 | 3.66 / 0.138 | **1.07 / 0.067** | 2.11 / 0.105 |
| `0.10, -0.25, -0.50, 384` | 35.6 | 0.229 | $28.30\pm 12.18$ | 5.40 (4.75) | 0.849 | $0.450d^{-0.70}$ / $1.379d^{-1}$ | 0.610 | $2.04{\times}10^{-9}A^{1.75}$ | 0.62 | 4.03 / 0.175 | **1.34 / 0.065** | 2.03 / 0.087 |
| `0.10, -0.25, -0.50, 480` | 55.2 | 0.229 | $27.87\pm 13.44$ | 4.30 (3.78) | 0.827 | $0.438d^{-0.69}$ / $1.379d^{-1}$ | 0.625 | $7.18{\times}10^{-9}A^{1.61}$ | 0.60 | 4.05 / 0.144 | **1.91 / 0.102** | 3.06 / 0.144 |
| `0.10, -0.25, -0.42, 288` | 18.2 | 0.272 | $32.72\pm 13.10$ | 6.23 (4.87) | 0.893 | $0.337d^{-0.59}$ / $1.379d^{-1}$ | 1.053 | $7.30{\times}10^{-10}A^{1.86}$ | 0.64 | 4.66 / 0.188 | **2.21 / 0.107** | 2.62 / 0.135 |
| `0.10, -0.25, -0.35, 288` | 18.1 | 0.309 | $34.77\pm 14.21$ | 5.99 (4.89) | 0.911 | $0.299d^{-0.55}$ / $1.379d^{-1}$ | 1.458 | $2.03{\times}10^{-9}A^{1.71}$ | 0.76 | 3.82 / 0.153 | **1.62 / 0.084** | 2.19 / 0.103 |
| `0.05, -0.125, -0.50, 576` | 45.3 | 0.240 | $37.84\pm 18.13$ | 4.36 (3.82) | 0.387 | $0.285d^{-0.79}$ / $0.690d^{-1}$ | 0.580 | $1.05{\times}10^{-8}A^{1.32}$ | 0.82 | 5.20 / 0.138 | **2.90 / 0.088** | 4.65 / 0.139 |

*(Note: independent Gillespie finite-$L$ MC cross-check for `ballSI_powB_betaF` matches the deterministic PBE closely: `Dt=-0.20` MC $34.02\pm 11.62$ vs PBE $33.18\pm 12.58$; `Dt=-0.25` MC $25.60\pm 10.82$ vs PBE $26.11\pm 10.77$. In the $\bar\phi$ sweep at $\tilde D=-0.25$, $\langle d\rangle$ grows as $f^{0.71}$ — steeper than the constant-rate scaling $f^{1/(2(p+1))}=f^{0.17}$ because crowding and higher $P_{\mathrm{pol}}$ raise $K_{\mathrm{eff}}$ from $3.05\to 3.91\to 5.29$ and $\eta_{\mathrm{SI}}$ from $0.72\to 1.05\to 1.46$. At $\tilde D=-0.25$, large-droplet deformation flattens $v(d)$ to $\sim d^{-0.69}$, explaining why `Const-K + disG` and `ballObs` slightly outperform `SI-ball` there whereas `SI-ball + disG` dominates at $\tilde D=-0.18, -0.20$.)*

---

## 5. Initial-Condition Independence & Coexisting Traveling Crystals (`ic_and_conv.py`, `continue_ics.py`)

**Table 3: IC test at strong nonreciprocity** ($D_{22}=0.10, \tilde D=-0.25, \bar\phi=-0.50, L=288, N_{\mathrm{grid}}=192, \Delta t=0.4$).

| Initial Condition (window) | $N_{\mathrm{mean}}$ | $f$ | $\langle d\rangle\pm\sigma_d$ | $\alpha_{\mathrm{MoM}}$ | $P_{\mathrm{pol}}$ | $M / S$ | $\mathrm{KS}_{\mathrm{vs\ spin}}$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| `spinodal` ($15\text{–}45\mathrm{k}$) | 20.1 | 0.229 | $28.11\pm 12.44$ | 5.11 | 0.843 | 215 / 341 | 0.000 |
| `lattice_large` $3{\times}3$ ($15\text{–}30\mathrm{k}$) | 21.3 | 0.229 | $27.36\pm 12.09$ | 5.12 | 0.788 | 124 / 184 | **0.041** |
| `bimodal` ($15\text{–}30\mathrm{k}$) | 19.7 | 0.230 | $27.19\pm 15.22$ | 3.19 | 0.844 | 101 / 188 | 0.121 |
| `lattice_small` $6{\times}6$ unal. ($15\text{–}30\mathrm{k}$) | 23.5 | 0.228 | $26.64\pm 9.71$ | 7.52 | 0.853 | 95 / 139 | 0.128 |
| `counter_bands` ($15\text{–}30\mathrm{k}$ $\to$ `c2` $25\text{–}40\mathrm{k}$) | $24.7\to 14.2$ | 0.231 | $24.44\to 32.35$ | 3.42 | $0.563\to\mathbf{0.858}$ | 91 / 148 | 0.179 |
| `single_drop` ($15\text{–}30\mathrm{k}$ $\to$ `c2` $30\text{–}45\mathrm{k}$) | $8.0\to 12.3$ | 0.235 | $34.79\to 29.47$ | 1.20 | $0.784\to 0.659$ | 58 / 157 | 0.187 |
| `slab` ($15\text{–}30\mathrm{k}$ $\to$ `c2` $30\text{–}45\mathrm{k}$) | $6.8\to 10.3$ | 0.233 | $45.96\to 34.02$ | 1.61 | $0.898\to 0.656$ | 45 / 147 | 0.267 |
| `lattice_aligned` $6{\times}6$ ($15\text{–}30\mathrm{k}$) | **36.0** | 0.223 | $22.53\pm 2.72$ | **68.39** | 0.835 | **2 / 2** | **0.461** |
| `lattice_aligned_c2` ($35\text{–}55\mathrm{k}$) | **19.7** | 0.227 | $30.38\pm 5.49$ | **30.61** | **0.963** | **22 / 26** | **0.301** |
| `lat6_kick10` (+10% noise, $+15\text{–}30\mathrm{k}$) | **20.1** | 0.227 | $30.11\pm 5.25$ | **32.93** | **0.960** | **12 / 17** | **0.278** |
| `lat5_aligned` $5{\times}5$ ($15\text{–}30\mathrm{k}$) | **25.8** | 0.225 | $26.64\pm 3.82$ | **48.74** | 0.724 | **15 / 24** | **0.337** |
| `lat7_aligned` $7{\times}7$ ($15\text{–}30\mathrm{k}$) | 25.9 | 0.226 | $25.75\pm 7.84$ | 10.79 | 0.917 | 61 / 69 | 0.188 |
| `lat8_aligned` $8{\times}8$ ($15\text{–}30\mathrm{k}$) | 19.5 | 0.229 | $29.34\pm 10.55$ | 7.73 | 0.902 | 76 / 120 | 0.114 |

**Weak-nonreciprocity contrast** ($D_{22}=0.10, \tilde D=-0.16, \bar\phi=-0.50, L=192$): `spinodal` ($N=7.0, \langle d\rangle=34.0, M/S=2/1$), `single_drop` ($2.1, 58.0, 3/5$), `slab` ($3.7, 45.0, 0/3$), `lattice_aligned` ($10.6, 27.4, 4/0$), `lattice_large` ($7.5, 32.3, 5/0$).

---

## 6. Convergence Tables (`L`, $\Delta x$, $\Delta t$, Dealiasing, Segmentation Threshold)

**Table 4: Convergence at anchor $D_{22}=0.10, \tilde D=-0.25, \bar\phi=-0.50$.**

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

*Discretization vs flocking-variance honesty:* Across the single-seed (`s=1`) checks at $\Delta x=1.0, 1.5, 2.0$, $\Delta t=0.2, 0.4, 0.8$, and dealiasing $1/2$ vs $2/3$, both $v = 0.0518\pm 0.0011$ (<2%) and $f = 0.227\pm 0.001$ (<0.5%) converge tightly, while $N_{\mathrm{mean}}$ varies up to **+25%** ($20.1\text{–}25.2$), $\langle d\rangle$ shifts by $\pm 1.2$ ($25.69\text{–}28.11$), and $\alpha_{\mathrm{MoM}}$ varies up to **+63%** ($4.79\text{–}8.31$). Crucially, this spread is non-monotonic in $\Delta t$ (`dt=0.8`: $N=23.8, \langle d\rangle=26.33$; `dt=0.2`: $N=25.2, \langle d\rangle=25.69$; `dx=1.0, dt=0.25`: $N=25.1, \langle d\rangle=25.82$) and correlates strongly with slow wandering of $P_{\mathrm{pol}}\in[0.843, 0.907]$ at $L=288$ (single-seed flocking-state variance rather than monotonic discretization drift). At $L=288,384,480$, $N/L^2$ is constant to 0.8% and $\langle d\rangle$ to 1.5%.

**Segmentation threshold sensitivity (`conv_L480` final snapshot):** `thresh=-0.2`: $N=51, f=0.245, \langle d\rangle=28.59\pm 16.95$; `thresh=0.0`: $N=52, f=0.231, \langle d\rangle=27.31\pm 16.61$; `thresh=+0.2`: $N=52, f=0.217, \langle d\rangle=26.34\pm 16.38$ (minimal $\pm 4\%$ shift; `min_area=4` vs `16` identical on `ss_D10_Dt25_p50` and shifts `conv_L480` `<d>` by only $1.7\%$).

---

## 7. Honest Limitations & What Remains Open

1. **Breakup rate $B(A)$ and $\eta, a, D(A), P_{\mathrm{pol}}$ are measured from the PDE** rather than derived purely analytically from the chaotic nonlinear PDE. Controlled isolated two-droplet collision cross-section $b_c/(R_1+R_2)$ could not be cleanly measured via `amp=0.98` synthetic droplets because the undersaturated background shrank tiny isolated droplets; it remains to extract pre-equilibrated droplets at exact traveling coexistence density.
2. **Sharp-interface limit not fully reached at $\theta=-6.25$:** $D_{22}=0.05$ still has $|\theta|D_{22}=0.313$; going to $D_{22}\le 0.02$ ($L\ge 1200$) is needed to confirm the asymptotic collapse of $\langle\hat d\rangle(\theta)$ and test whether $P_{\mathrm{pol}}$ vanishes as $D_{22}\to 0$ or $L\to\infty$.
3. **Long-time stability of coexisting traveling crystals:** The `lat6_kick10` / `lattice_aligned_c2` ($N\approx 20, P_{\mathrm{pol}}=0.96$) and `lat5_aligned` ($N=25.8$) states survived $15\text{–}35\times 10^3$ time units with $M/S$ suppressed $10\text{–}18\times$; determining whether their lifetime is strictly infinite or finite (exponentially long nucleation barrier into the chaotic gas) requires much longer runs or noise-activated transition measurements. Similarly, `single_drop_c2` and `slab_c2` were still climbing toward $N=20$ at $t=45{,}000$.
4. **BM Fig. 12 mismatch:** Our largest run ($L=480, D_{22}=0.10, \tilde D=-0.25$) gives $\Gamma_{\mathrm{MLE}}(3.78, 7.38)$, narrower than BM Fig. 12's $\Gamma(2, 14.0)$, likely because BM Fig. 12 used different unstated $(D_{22}, \tilde D, L)$ or boundary/transient conditions.
5. **No deterministic long-time trajectory convergence for chaos** (Lyapunov divergence prevents pointwise comparison past short times; convergence is verified statistically).

## 8. Reproducibility

Files in `submission/PC-007409/` (zero `.tmp/` dependencies):
- `reproduce_verify.py` — fast standalone check (<20 s, 1 CPU core): `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 CUDA_VISIBLE_DEVICES="" python3 submission/PC-007409/reproduce_verify.py`
- `nrch2d.py`, `droplets.py`, `sharp_interface.py`, `pbe_solver.py`, `pbe_master.py`, `measure_ss.py`, `ic_and_conv.py`, `continue_ics.py`, `controlled_single.py`
- `summary_results.json`, `explore_2d.json`, `diag_snapshots.json`, `single_D22_0.10_Dt_0.180.json`, `single_D22_0.10_Dt_0.250.json`, `searches.txt`
- Figures: `fig1_theory_and_rates.png`, `fig2_pbe_vs_pde.png`, `fig3_ic_and_bistability.png`, `fig4_scaling_and_conv.png`.
