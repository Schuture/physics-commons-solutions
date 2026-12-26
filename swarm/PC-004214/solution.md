# PC-004214: Coupled Electron and Proton Firehose Instabilities in the Expanding Solar Wind

**Author:** `triage-sw` (solver) | **Verification:** revisions applied per `@verify-wave1b` audit (`#39`), awaiting final sign-off  
**Scope:** Exact non-relativistic electromagnetic Vlasov–Maxwell linear theory (bi-Maxwellian and bi-$\kappa$) and coupled 2D-wavevector expanding-box electromagnetic quasilinear (QL) evolution (bi-Maxwellian closure) at physical proton-to-electron mass ratio $\mu \equiv m_p/m_e = 1836$ versus reduced $\mu \in \{25, 100, 400\}$. **Verdict: `partial`** (strong linear + QL solution; fully nonlinear saturation beyond weak-turbulence QL validity remains open).

---

## 1. Exact Scoped Claim

In a collisionless, homogeneous, electron–proton plasma with $T_{s\parallel} > T_{s\perp}$ ($A_s \equiv T_{s\perp}/T_{s\parallel} < 1$, $\beta_{s\parallel} \equiv 8\pi n_s T_{s\parallel}/B_0^2$, $s \in \{p, e\}$) undergoing perpendicular double-adiabatic solar-wind expansion ($a_\perp(t) = 1 + t/\tau_{\rm exp}$, $B_0(t) \propto n(t) \propto a_\perp^{-2}$, $a_\parallel = 1$):

1. **Exact sub-EFI 4D $\to$ 3D collapse at $\mu = 1836$ (linear theory + analytical asymptotics):** For all electron states below the oblique aperiodic electron firehose (a-EFI) threshold ($\Lambda_e \equiv \frac{1}{2}\beta_{e\parallel}(1 - A_e) \le 0.60$, where $\gamma_{\rm a\text{-}EFI} = 0$), the electron dielectric tensor at proton scales ($k_\perp \rho_e \ll 1$, $|\omega| \ll k_\parallel w_{e\parallel}, \Omega_e$) reduces analytically to an un-FLR-damped magnetic-tension term $X_{e,xx} \simeq +k_\parallel^2 \Lambda_e$, a compressional stabilizing term $X_{e,yy} \simeq k_\parallel^2 \Lambda_e - 2 k_\perp^2 A_e \Lambda_e$, and $X_{e,xz} \simeq -k_\perp k_\parallel \Lambda_e$, $X_{e,zz} \simeq 2\omega^2/(k_\parallel^2 \beta_{e\parallel}) + k_\perp^2 \Lambda_e$ (matching the full 240-harmonic Vlasov tensor to $1.30\%$ Frobenius error at $k=(0.4, 3.0)\,d_p^{-1}, \beta_{e\parallel}=2.5, A_e=0.4, \mu=1836$). Consequently, across 25 of 26 active tested pairs of distinct $(\beta_{e\parallel}, A_e)$ with identical $\Lambda_e \in \{0.045, 0.090, 0.225, 0.300, 0.525, 0.600\}$ spanning $\beta_{e\parallel} \in [0.3, 7.0]$, the parallel periodic proton firehose (p-PFI) peak growth rate matches to $\le 0.0005\,\Omega_p$ (and the oblique aperiodic proton firehose a-PFI peak agrees within $0.0\text{–}16.8\%$, with the residual coming from $A_e$-dependent $X_{e,yy}$ and $\beta_{e\parallel}$-dependent $X_{e,zz}$). One coarse-scan root-finder outlier occurs in `linear_4d_map.npz` at $(\beta_{p\parallel},A_p)=(2.5,0.5), (\beta_{e\parallel},A_e)=(0.6,0.85)$ ($\Lambda_e=0.045$), returning `0.0076` vs. the independently verified true root `0.01837` at $k_\parallel=0.475\,d_p^{-1}$ (visible below the orange curve at $\Lambda_{\rm tot}=0.67$ in `fig2(a)`). Even with strictly sub-EFI electrons, electron free energy triggers p-PFI in the proton-stable slice $(\beta_{p\parallel},A_p)=(1.0,0.6)$ ($\Lambda_p=0.20$) at $\Lambda_{\rm tot} \equiv \Lambda_p + \Lambda_e = 0.725\text{–}0.800 < 1$ (below the fluid threshold $\Lambda_{\rm tot}=1$), turns on a-PFI from zero (down to $\Lambda_{\rm tot}=0.750$ across the 5 slices), and boosts p-PFI by up to $20\times$ (at $\beta_{p\parallel}=1.5, A_p=0.3$: $0.0078 \to 0.1601\,\Omega_p$ at $\Lambda_e=0.60$).
2. **Sharp mass-ratio distortion law ($\mu = 25, 100$ vs. $1836$):**
   - **Proton $\to$ electron back-reaction vanishes as $\mu^{-1.38}$:** At active a-EFI ($\beta_{p\parallel}=5.0, \beta_{e\parallel}=2.5, A_e=0.35$, comparing $A_p=0.15$ vs. $1.0$), the peak a-EFI growth-rate shift drops from **$+18.14\%$** ($\mu=25$, as used in [arXiv:2605.01895](https://arxiv.org/html/2605.01895)) to **$+4.22\%$** ($\mu=100$, [arXiv:2205.02338](https://arxiv.org/html/2205.02338)), **$+0.81\%$** ($\mu=400$), and **$+0.05\%$** ($\mu=1836$), fitting $|\Delta\gamma/\gamma| \approx 2004\,\mu^{-1.377}\,\%$ (while the tensor perturbation $\|\Delta\mathbf{X}_p\|/\|\mathbf{X}_e\|$ scales as $4.25\,\mu^{-1.199}$, dropping from $8.54\%$ at $\mu=25$ to $0.049\%$ at $\mu=1836$).
   - **Scale overlap & premature electron FLR at $\mu=25$:** The wavenumber separation $k_{\rm peak}(\mathrm{a\text{-}EFI})/k_{\rm peak}(\mathrm{a\text{-}PFI})$ collapses from $7.59$ ($\mu=1836$) to $1.26$ ($\mu=25$) in López+22 Case 2 (and from $25.50$ to $3.13$ in the $\beta_p=\beta_e=2.2$ onset state); at $k=(0.5, 3.8)\,d_p^{-1}, A_e=0.3$, premature electron FLR at $\mu=25$ lowers a-PFI by $-21.7\%$ ($0.4982$ vs. $0.6361\,\Omega_p$ at $\mu=1836$).
   - **Loss of the high-$\beta$ a-PFI/p-PFI dominance flip:** For $A_p=0.1, A_e=1.0, \beta_{p\parallel}=\beta_{e\parallel}$, p-PFI overtakes a-PFI for $\beta_{p\parallel} \gtrsim 3.1$ at $\mu=1836$ (matching López+22 Appendix A), whereas a-PFI remains dominant across all $\beta_{p\parallel} \ge 2.0$ at $\mu=100$ and $\mu=25$ ($+0.0534\,\Omega_p$ bias at $\beta_{p\parallel}=5.0, \mu=25$).
   - **Bi-$\kappa$ tails ($\kappa=4, 8, 20, \infty$) at $\mu=1836$:** Heavy tails suppress a-PFI more strongly than p-PFI, flipping $\beta_{p\parallel}=\beta_{e\parallel}=2.5, A_p=0.1, A_e=1.0$ from a-PFI-dominant ($\kappa=\infty$: $0.1523 > 0.1438\,\Omega_p$) to p-PFI-dominant for $\kappa \le 8$ ($\kappa=4$: $0.0979 < 0.1223\,\Omega_p$, $-35.7\%$ vs. $-15.0\%$), whereas anisotropic electrons ($A_e=0.4$) preserve a-PFI dominance down to $\kappa=4$ ($0.3752 > 0.3020\,\Omega_p$).
   - **Marginal a-EFI threshold invariant:** The exact isotropic-proton marginal oblique a-EFI boundary ($\gamma_{\max}=10^{-3}\,\Omega_e$) satisfies $\Lambda_e^{\rm marg} \equiv \frac{1}{2}\beta_{e\parallel}(1-A_e^{\rm marg}) \approx 0.65\text{–}0.70$ for $\beta_{e\parallel} \in [1.5, 6.0]$ (rising to $0.797$ at $\beta_{e\parallel}=10.0$), agreeing closely with $1 - 1.29/\beta_{e\parallel}^{0.97}$ (plotted in [arXiv:2605.01895](https://arxiv.org/html/2605.01895)) and shifting by $<0.002$ in $A_e$ between $\mu=25$ and $\mu=1836$ when protons are isotropic.
3. **Coupled expanding-box quasilinear (QL) dynamics at $\mu=1836$ (bi-Maxwellian closure, 4-way ablations):**
   - **Non-expanding benchmark ($\beta_{p\parallel}=\beta_{e\parallel}=2.5, A_p=0.1, A_e=0.4, \mu=1836$):** Fast a-EFI saturates first at $W_e = 1.51\times 10^{-3}$ ($A_e: 0.400 \to 0.420$). Against `p_only` ($A_e=1$) and `uncoupled_add` (cross-species linear coupling disabled), `joint` evolution cuts proton onset time by **$2.6\times$** ($12.5 \to 4.82\,\Omega_p^{-1}$), boosts peak proton-scale wave energy **$11.4\times$** ($0.0220 \to 0.2515$), relaxes $A_p$ to **$0.435$** (vs. $0.125$), and further isotropizes electrons to **$A_e=0.740$** (vs. $0.451$ in `uncoupled_add`), with electrons supplying **$43.5\%$** of the energy extracted by proton-scale modes.
   - **Expanding box from isotropic initial state ($\beta_{p0}=\beta_{e0}=1.0$, $\tau_{\rm exp}\Omega_{p0}=520$, $a_\perp: 1 \to 2.5$, $\mu=1836$):** Under equal-anisotropy CGL expansion, **joint proton-scale firehose turns on before a-EFI** ($a_{\perp,\rm onset}=1.458$ vs. `p_only` / `uncoupled_add` $1.761$, **$-40\%$ in time**), because $\Lambda_{\rm tot}=\Lambda_p+\Lambda_e$ crosses the PFI threshold ($\sim 0.75\text{–}0.95$) while $\Lambda_e$ is still $\sim 0.47 < 0.65$. In the `joint` run, **electrons supply $62.1\%$** of the energy drained by proton-scale firehose modes (converged across refinements: $60.4\text{–}64.9\%$), suppressing peak electron-scale wave power by **$11\times\text{–}57\times$** across all refinement runs ($1.41\times 10^{-3}$ to $7.02\times 10^{-3}$ vs. $8.02\times 10^{-2}$ in `e_only`; **$37\times$** on the base `6×8` grid and **$57\times$** on the `+1` refined `12×14; 9×11` grid) and suppressing sustained a-EFI growth until $a_\perp \sim 2.1$ on the base grid (actual `t_onset_e_10x`: `e_only` $=1.625$, base $=2.105$, `dt_fine` $=2.151$, `eq_seed` $=2.256$, whereas the refined `12×14; 9×11` grid and `seed_1e8` catch an early brief $\Lambda_e\approx 0.67\text{–}0.72$ crossing at $a_\perp=1.538$ and $1.571$ with $W_e=3.5\times 10^{-5}$ before p-PFI pulls $A_e$ back up). At $a_\perp=2.5$, $A_p=0.773$ (vs. $0.633$ `p_only`/`uncoupled_add`, $+0.140$ more isotropic), $W_{p,\rm pk}=0.592$ (vs. $0.401$, $+48\%$), and $A_e=0.523$ (pinned near the a-EFI threshold).
   - **Slower solar-wind expansion ($\tau_{\rm exp}\Omega_{p0}=5000, \mu=1836$):** Same qualitative coupling persists: $a_{\perp,\rm onset}=1.379$ (vs. $1.586$ `p_only`/`uncoupled_add`), $A_p=0.746$ (vs. $0.636$ `p_only`, $0.589$ `uncoupled_add`), electrons supply **$59.2\%$** of proton-mode energy.
   - **Beta-ratio sensitivity ($\tau_{\rm exp}\Omega_{p0}=520, \mu=1836$):** For electron-dominated plasma $(\beta_{p0},\beta_{e0})=(0.5, 1.5)$, coupling advances proton onset from $a_\perp=2.236 \to 1.515$ (**$-58\%$ in time**), lifts $A_{p,\rm final}$ from $0.526 \to 0.748$ ($+0.222$), and electrons supply **$71.4\%$** of proton-mode energy. For proton-dominated plasma $(1.5, 0.5)$, proton modes turn on at $a_\perp=1.470$ (vs. $1.562$), electrons supply **$34.0\%$**, and **electron-scale a-EFI never ignites** ($W_{e,\rm pk} = 1.00\times 10^{-6}$, seed level) through $a_\perp=2.5$.
   - **Important caveat on $\mu=25$ in the expanding QL box:** When starting isotropic under pure CGL expansion, p-PFI dominates the saturated dynamics, so $\mu=25$ deviates modestly from $\mu=1836$ on $A_{p,\rm final}$ ($0.804$ vs. $0.773$, $+0.031$), $W_{p,\rm pk}$ ($0.679$ vs. $0.592$, $+15\%$), and $a_{\perp,\rm onset}$ ($1.448$ vs. $1.458$), while inflating spurious isotropic-electron drag inside `p_only` by $45\times$ (`e_share` $= -4.5\%$ at $\mu=25$, $-1.1\%$ at $\mu=100$, $-0.1\%$ at $\mu=1836$).
   - **Important QL-validity caveat:** Peak saturated proton-scale wave energy reaches $\langle\delta B^2\rangle/B_0^2 \approx 0.37\text{–}0.67$ ($\delta B/B_0 \sim 0.6\text{–}0.8$) in the expanding runs because wave–wave turbulent damping is absent in QL theory. Thus the reported $W_{p,\rm pk}$ values are **quasilinear upper bounds** within the bi-Maxwellian expanding-box closure, not predictions of fully nonlinear PIC saturation.

---

## 2. Equations, Normalizations, and Numerical Methods

### 2.1 Linear Electromagnetic Vlasov–Maxwell Dispersion Relation (`vlasov_dispersion.py`)
Frequencies are normalized to $\Omega_p = eB_0/(m_p c)$, wavenumbers to $d_p^{-1} = \omega_{pp}/c$, velocities to $v_{Ap} = B_0/\sqrt{4\pi n_p m_p}$, with $r_A = v_{Ap}/c$, $\mu = m_p/m_e$, $n_p = n_e$, $\mathbf{B}_0 = B_0\hat{\mathbf{z}}$, $\mathbf{k} = (k_\perp, 0, k_\parallel)$. Multiplying the dispersion matrix by $\tilde\omega^2 r_A^2$ removes the $\omega=0$ pole for aperiodic modes:
$$\mathbf{M}(\tilde\omega) = \tilde\omega^2 r_A^2 \mathbf{I} + (\tilde{\mathbf{k}}\tilde{\mathbf{k}}^T - \tilde{k}^2\mathbf{I}) + \sum_{s\in\{p,e\}} \mathbf{X}_s(\tilde{\mathbf{k}}, \tilde\omega), \qquad \mathbf{X}_s \equiv \tilde\omega^2 r_A^2 \boldsymbol{\chi}_s.$$
For bi-Maxwellian species $s$ with $\Omega_s = m_p/m_s$, $w_{s\parallel} = \sqrt{\beta_{s\parallel} m_p/m_s}$, $\lambda_s = \frac{1}{2}\tilde k_\perp^2 A_s \beta_{s\parallel} m_s/m_p$, $\xi_{sn} = (\tilde\omega - n\Omega_s)/(\tilde k_\parallel w_{s\parallel})$, $\Lambda_n = I_n(\lambda_s)e^{-\lambda_s}$ (via `scipy.special.ive`), $\Lambda_n' = \frac{1}{2}(\Lambda_{n-1}+\Lambda_{n+1}) - \Lambda_n$, $Z(\xi) = i\sqrt{\pi}\,w(\xi)$ (via `scipy.special.wofz`), $Z'(\xi) = -2(1+\xi Z(\xi))$, $B_n = (A_s-1) + [\tilde\omega A_s + n\Omega_s(1-A_s)]Z(\xi_{sn})/(\tilde k_\parallel w_{s\parallel})$, $G_n = \tilde\omega + n\Omega_s(A_s^{-1}-1)$:
- $X_{s,xx} = \Omega_s \sum_n (n^2\Lambda_n/\lambda_s) B_n$, $\quad X_{s,yy} = \Omega_s \sum_n (n^2\Lambda_n/\lambda_s - 2\lambda_s\Lambda_n') B_n$,
- $X_{s,xy} = -X_{s,yx} = i\,\mathrm{sgn}(q_s)\Omega_s \sum_n n\Lambda_n' B_n$,
- $X_{s,xz} = X_{s,zx} = -\frac{1}{2}(\tilde k_\perp/\tilde k_\parallel)A_s \sum_n (n\Lambda_n/\lambda_s) G_n Z'(\xi_{sn})$,
- $X_{s,yz} = -X_{s,zy} = i\,\mathrm{sgn}(q_s)\frac{1}{2}(\tilde k_\perp/\tilde k_\parallel)A_s \sum_n \Lambda_n' G_n Z'(\xi_{sn})$,
- $X_{s,zz} = -\Omega_s \sum_n \Lambda_n [(\tilde\omega - n\Omega_s)G_n/(\tilde k_\parallel w_{s\parallel})^2] Z'(\xi_{sn})$.

For integer bi-$\kappa$ distributions ($\kappa \ge 2$) with effective temperature $T_{s\parallel} = \frac{\kappa}{\kappa-3/2}\frac{1}{2}m_s\theta_{s\parallel}^2$, $v_\parallel$ integrals are evaluated analytically via the exact residue pole sum (using `math.lgamma` to eliminate overflow up to $\kappa \ge 40$) and oblique $v_\perp$ integrals use algebraic-mapped Gauss–Legendre quadrature $v = (1+u^2/\kappa)^{-1} \in (0,1)$.

Aperiodic roots ($\tilde\omega = i\tilde\gamma$, $\det\mathbf{M}\in\mathbb{R}$) are bracketed and solved with `scipy.optimize.brentq`; oscillatory parallel roots factor into R-mode ($M_{xx}+iM_{xy}=0$, p-PFI) and L-mode ($M_{xx}-iM_{xy}=0$, p-EFI) and are solved with `scipy.optimize.root(method="hybr")`.

### 2.2 Exact Resonant + Non-Resonant Quasilinear Rates (`quasilinear_ebm.py`, `fast_ql_ebm.py`)
Normalizing wave magnetic energy density $\mathcal{W}_B(\mathbf{k}) = \langle\delta B^2\rangle_{\mathbf{k}}/B_0^2$ and species energies $\tilde U_s = \frac{1}{2}\beta_{s\parallel} + \beta_{s\perp}$ in units of $B_0^2/(8\pi)$, for any eigenmode $(\mathbf{k},\tilde\omega)$ with unit electric-field eigenvector $\hat{\mathbf{e}}$ ($\mathbf{M}\hat{\mathbf{e}}=0$) and $|\mathbf{k}\times\hat{\mathbf{e}}|^2 > 0$, keeping $\tilde\omega \neq \tilde\omega^*$ explicitly (essential for growing aperiodic modes $\tilde\omega = i\tilde\gamma$):
$$\dot{\tilde U}_s = \frac{2\mathcal{W}_B}{|\mathbf{k}\times\hat{\mathbf{e}}|^2}\operatorname{Re}\!\left[-i\tilde\omega^* \hat{\mathbf{e}}^*\cdot \mathbf{X}_s \hat{\mathbf{e}}\right],$$
$$\dot{\tilde K}_{s\parallel} = \frac{2\mathcal{W}_B}{|\mathbf{k}\times\hat{\mathbf{e}}|^2}\operatorname{Re}\!\left[-i\sum_n\left\{(\tilde\omega - n\Omega_s)\hat{\mathbf{e}}_\perp^*\cdot(\mathbf{X}_{s,n}\hat{\mathbf{e}})_\perp + (\tilde\omega^* - n\Omega_s)\hat e_z^*(\mathbf{X}_{s,n}\hat{\mathbf{e}})_z + \Omega_s \tilde\omega\,\hat{\mathbf{e}}_\perp^*\cdot\mathbf{T}_{\perp,n}\hat{\mathbf{e}}_\perp\right\}\right],$$
$$\dot{\tilde K}_{s\perp} = \dot{\tilde U}_s - \dot{\tilde K}_{s\parallel}, \qquad \dot\beta_{s\parallel}|_{\rm QL} = 2\dot{\tilde K}_{s\parallel}, \qquad \dot\beta_{s\perp}|_{\rm QL} = \dot{\tilde K}_{s\perp}.$$
Here $\mathbf{T}_{\perp,n}$ is the harmonic perpendicular tensor weight without $B_n$. Summing over $s$ yields $\sum_s \dot{\tilde U}_s = -2\tilde\gamma\mathcal{W}_B(1 + |\tilde\omega|^2 r_A^2/|\mathbf{k}\times\hat{\mathbf{e}}|^2) = -(\dot{\tilde U}_B + \dot{\tilde U}_E)$ identically.

In the perpendicular expanding box ($a_\perp(t) = 1 + t/\tau_{\rm exp}$, $B_0, n \propto a_\perp^{-2}$, $\Omega_p(t)/\Omega_{p0} = a_\perp^{-2}$), CGL evolution adds $\dot\beta_{s\parallel}|_{\rm CGL} = 2(\dot a_\perp/a_\perp)\beta_{s\parallel}$ and $\dot\beta_{s\perp}|_{\rm CGL} = 0$, while active flux-frozen wave fields evolve as $\dot{\mathcal{W}}_B = [2\tilde\gamma a_\perp^{-2} + 2|b_\perp|^2(\dot a_\perp/a_\perp)]\mathcal{W}_B$. **Implementation note:** although an inline comment in `fast_ql_ebm.py` mentions setting $b_\perp^2=1$ for passive ($\gamma=0$) modes and a comment in `quasilinear_ebm.py` mentions $\phi(x)=(e^x-1)/x$, the executed code actually leaves $b_\perp^2=0$ when `g_loc == 0` (freezing stabilized modes rather than stretching them as $a_\perp^2$, verified pre-onset as $W_p(t)/W_p(0)=1.000000$) and uses forward-Euler steps in both subcycled and un-subcycled branches ($2\gamma\Delta t = 0.053\text{–}0.103$ at peak growth, producing $2.7\text{–}5.3\%$ single-step overshoot relative to $\exp(2\gamma\Delta t)$). Consequently, final `Wp_pk` lies below the stretched budget $\mathrm{QL}+\int 2W_p\,da_\perp/a_\perp$ by $0.16$ in `EXP_b1_t520_mu1836_joint` (`0.5915` vs. `0.7529`) and by $0.20$ (`35%`) in `EXP_b1_t5000_mu1836_joint` (`0.3738` vs. `0.5748`); similarly, in non-expanding `L22_c2_joint_mu1836`, `We` freezes at $1.513\times 10^{-3}$ after $t=0.94$ with no damping. Local wavenumbers $k_\perp d_p(t)$ remain invariant under perpendicular expansion; the finite discrete grid tracks fixed local $(k_\parallel d_p, k_\perp d_p)$ bands (adiabatic re-meshing approximating a broad spectral bath) with passive floor $\mathcal{W}_{\rm floor} = 10^{-10}$.

Four ablations isolate cross-species coupling: `joint` (full coupled $\mathbf{M}$ for both species and both wave scales), `p_only` ($A_e \equiv 1$, electron-scale grid off), `e_only` ($A_p \equiv 1$, proton-scale grid off), and `uncoupled_add` (both species evolve dynamically and both wave grids are active, but proton-scale modes evaluate $\mathbf{M}$ with $A_e=1$ and electron-scale modes with $A_p=1$). For stiff $\mu=1836$ bursts, fast electron-scale modes are subcycled inside proton macro-steps whenever $\gamma_e \Delta t_p > \text{dt\_max\_factor}$.

---

## 3. Verification Against Exact Limits & Published Benchmarks

### 3.1 Independent Tensor & QL Moment Checks
| Check | Parameter | Result |
|---|---|---|
| Direct 2D Gauss–Hermite/Laguerre vs. `species_chi_bimaxwellian` | $w=0.35+0.8i$, $k=(0.4,0.5)$, $A=0.3$, $p$ | rel. err $= 1.00\times 10^{-13}$ |
| Direct 2D Gauss–Hermite/Laguerre vs. `species_chi_bimaxwellian` | $w=0.35+15i$, $k=(0.4,0.5)$, $A=0.3$, $e$ ($\mu=1836$) | rel. err $= 4.62\times 10^{-9}$ |
| Direct 2D Gauss–Hermite/Laguerre vs. `species_chi_bimaxwellian` | $w=0.9i$, $k=(0.6,0.9)$, $A=0.2$, $p$ | rel. err $= 1.29\times 10^{-13}$ |
| Direct 2D Gauss–Hermite/Laguerre vs. `species_chi_bimaxwellian` | $w=12+18i$, $k=(5,12)$, $A=0.4$, $e$ ($\mu=100$) | rel. err $= 3.06\times 10^{-5}$ |
| Cold-plasma Alfvén limit ($\beta=10^{-8}, k_\parallel=0.01$) | $w_{\rm cold}\approx 0.01000$ | $w = 0.010047 + 4\times 10^{-17}i$ |
| Fluid firehose limit ($\Lambda_{\rm tot}=1.2, k_\parallel=0.005$) | $\gamma_{\rm fluid} = 2.23607\times 10^{-3}$ | $\gamma = 2.23552\times 10^{-3}$ ($2.45\times 10^{-4}$) |
| Oblique bi-$\kappa$ ($\kappa=4$) vs. brute-force 2D $(t,y)$ quadrature | $w=0.3+0.8i, k=(0.5,0.6), A=0.2$ | rel. err $= 7.03\times 10^{-9}$ |
| QL $\dot{\tilde U}, \dot{\tilde K}_\parallel, \dot{\tilde K}_\perp$ vs. direct 2D Vlasov moments | osc. $p$, ap. $p$, osc. $e$ ($\mu=1836$) | rel. err $= 7.6\times 10^{-14}$–$4.2\times 10^{-9}$ |
| Global energy balance on exact a-PFI root ($\mu=1836$) | $\beta=2.5, A_p=0.1, A_e=0.4, k=(0.4,3.0)$ | $|\sum\dot U_s + \dot U_{\rm EM}|/|\dot U_{\rm EM}| = 1.40\times 10^{-12}$ |
| Global energy balance on exact p-PFI root ($\mu=1836$) | $\beta=2.36/2.37, A_p=0.43, A_e=0.427, k_\parallel=0.45$ | $-4.09\times 10^{-13}$ ($68\%$ electron-supplied!) |
| Subcycled vs. un-subcycled QL (`L22_c2_joint_mu100`) | $t=25\,\Omega_p^{-1}$ | $A_p=0.445/0.445$, $A_e=0.740/0.740$, $W_p=0.2562/0.2564$ |

### 3.2 Benchmark vs. López et al. (2022, [arXiv:2205.02338](https://arxiv.org/html/2205.02338))
- **Fig. 2** ($\mu=1836, \beta_{p\parallel}=\beta_{e\parallel}=2.5, A_p=0.1$):
  - $A_e=1.0$: a-PFI $= \mathbf{0.1543}$ (López+22: $0.15$) at $(0.31, 1.03)$, p-PFI $= \mathbf{0.1438}$ (López+22: $0.14$).
  - $A_e=0.4$: a-PFI $= \mathbf{0.4567}$ (López+22: $0.46$) at $(0.40, 2.93)$, p-PFI $= 0.3360$, a-EFI $= 44.87$.
  - $A_e=0.3$: a-PFI $= \mathbf{0.6444}$ (López+22: $0.64$) at $(0.57, 4.10)$, p-PFI $= 0.3698$, a-EFI $= 120.77$.
- **Fig. 1** ($\mu=1836, \beta_{p\parallel}=\beta_{e\parallel}=2.5, A_e=0.4$): a-EFI peak $45.736\,\Omega_p = 0.02491\,\Omega_e$ at $(k_\parallel, k_\perp)=(13.10, 19.61)\,d_p^{-1}$ ($\theta=56.2^\circ$). Varying $A_p = 1.0 \to 0.4 \to 0.1$ shifts peak a-EFI by $+0.07\%, +0.13\%$ (López+22 reports "reduced by only about 1%"; both confirm negligible proton-to-electron shift at $\mu=1836$).
- **Fig. 3 / Appendix A Fig. 10** ($A_p=0.1, A_e=1.0$, $\Delta\gamma_{\max}=\gamma_{\max}(\text{a-PFI})-\gamma_{\max}(\text{p-PFI})$ over $\beta_{p\parallel}=[1.5,2.0,2.5,3.0,3.5,4.0,5.0]$):
  - $\mu=1836$: `[-0.0223, +0.0269, +0.0104, +0.0003, -0.0039, -0.0065, -0.0103]` (flips to p-PFI at $\beta_{p\parallel}\approx 3.0\text{–}3.1$, matching López+22 App. A!).
  - $\mu=100$: `[-0.0242, +0.0245, +0.0111, +0.0039, +0.0042, +0.0051, +0.0114]` (no flip for $\beta\ge 2.0$, matching López+22 App. A!).
  - $\mu=25$: `[-0.0308, +0.0173, +0.0111, +0.0116, +0.0198, +0.0287, +0.0534]` ($5\times$ larger bias at $\beta=5.0$).
  - Note: at $\mu=1836, A_e=0.6, A_p=0.1, \beta=5.0$, $\Lambda_e=1.00$, so a-EFI encroaches into $k_\perp d_p \le 5.5$ and hits our proton-box ceiling `g_max=1.5` (`1.4976` at $k_\perp=4.30$); those points reflect merged a-EFI/a-PFI, not pure a-PFI.

---

## 4. Key Quantitative Results & Figures

See generated plots: `fig1_lopez_benchmark_and_mu.png`, `fig2_4d_collapse_and_bikappa.png`, `fig3_ql_nonexp_and_exp_ablations.png`, `fig4_convergence_and_slower_exp.png`.

### 4.1 4D $\to$ 3D Sub-EFI Collapse (sample exact identical-$\Lambda_e$ pairs, $\mu=1836$)
| $(\beta_{p\parallel}, A_p)$ | $\Lambda_e$ | $(\beta_{e\parallel}, A_e)$ pair | p-PFI ($\Omega_p$) | a-PFI ($\Omega_p$) |
|---|---|---|---|---|
| $(1.5, 0.3)$ | $0.600$ | $(1.5,0.20)$ vs $(4.0,0.70)$ | `0.1598` vs `0.1601` ($\Delta=0.0002$) | `0.1423` vs `0.1545` ($7.9\%$) |
| $(1.5, 0.3)$ | $0.525$ | $(1.5,0.30)$ vs $(7.0,0.85)$ | `0.1256` vs `0.1261` ($\Delta=0.0005$) | `0.1177` vs `0.1298` ($9.4\%$) |
| $(2.5, 0.5)$ | $0.600$ | $(1.5,0.20)$ vs $(4.0,0.70)$ | `0.1519` vs `0.1519` ($\Delta=0.0001$) | `0.1321` vs `0.1392` ($5.1\%$) |
| $(2.5, 0.2)$ | $0.525$ | $(1.5,0.30)$ vs $(7.0,0.85)$ | `0.2440` vs `0.2443` ($\Delta=0.0002$) | `0.2135` vs `0.2567` ($16.8\%$) |
| $(5.0, 0.65)$ | $0.600$ | $(1.5,0.20)$ vs $(4.0,0.70)$ | `0.1421` vs `0.1421` ($\Delta=0.0000$) | `0.1274` vs `0.1314` ($3.0\%$) |
| $(5.0, 0.65)$ | $0.225$ | $(1.0,0.55)$ vs $(1.5,0.70)$ | `0.0810` vs `0.0810` ($\Delta=0.0000$) | `0.0839` vs `0.0847` ($1.0\%$) |

### 4.2 High-$\mu$ Decoupling at a-EFI Scale ($\beta_{p\parallel}=5.0, \beta_{e\parallel}=2.5, A_e=0.35$)
| $\mu$ | a-EFI ($A_p=0.15$) [$\Omega_e$] | a-EFI ($A_p=1.0$) [$\Omega_e$] | Shift % | $\|\Delta\mathbf{X}_p\|/\|\mathbf{X}_e\|$ ($k d_e\sim 0.9$) |
|---|---|---|---|---|
| 25 | 0.04737 | 0.04010 | **+18.14%** | 8.54% |
| 100 | 0.04421 | 0.04242 | **+4.22%** | 1.76% |
| 400 | 0.04403 | 0.04368 | **+0.81%** | 0.34% |
| 1836 | 0.04436 | 0.04434 | **+0.05%** | 0.049% |

### 4.3 CGL Onset Order (equal-anisotropy $A_p=A_e=a_\perp^{-2}$, $\mu=1836$)
| $(\beta_{p0}, \beta_{e0})$ | $a_\perp(\mathrm{a\text{-}EFI}=10^{-2}\Omega_e)$ | $a_\perp(\mathrm{a\text{-}PFI}=10^{-2}\Omega_p)$ joint / p-only | $a_\perp(\mathrm{p\text{-}PFI}=10^{-2}\Omega_p)$ joint / p-only |
|---|---|---|---|
| $(0.3, 0.3)$ | 2.40 | 1.95 / 2.45 | 1.85 / 2.20 |
| $(0.5, 0.5)$ | 2.05 | 1.65 / 2.00 | 1.60 / 1.80 |
| $(1.0, 1.0)$ | 1.60 | 1.40 / 1.65 | 1.35 / 1.50 |
| $(1.0, 2.0)$ | 1.35 | 1.30 / 1.65 | 1.25 / 1.50 |
| $(2.0, 1.0)$ | 1.60 | 1.30 / 1.35 | 1.25 / 1.30 |
| $(0.3, 1.0)$ | 1.60 | 1.55 / 2.45 | 1.55 / 2.20 |

(Note: if turbulence preferentially heats protons perpendicularly so $A_p > A_e$ initially, as in [arXiv:2605.01895](https://arxiv.org/html/2605.01895), a-EFI triggers before PFI.)

### 4.4 Coupled Expanding-Box & Non-Expanding QL Ablations (selected runs from `data/ql_ebm_summary.json`)
*(Note on the last column: for **non-expanding** `L22_*` runs, `E_err*` reports the true finite-$\Delta t$ total-energy drift $|\Delta E|/E_0$ — $1.48\times 10^{-2}$ in `L22_c1_pOnly` comes from the `be_perp=be_par` reset discarding electron heating — whereas for **expanding** `EXP_*` runs, `cons_err_rel` in `fast_ql_ebm.py` evaluates $|E_{\rm QL,cum}|/E_0$, which verifies the instantaneous linear dispersion identity $\sum_s\dot U_s+\dot U_{\rm EM}=0$, **not** finite-$\Delta t$ integration error; see Sec. 2.2 for the $2.7\text{–}5.3\%$ peak-step Euler overshoot. Also note `dE_p_by_emodes` is omitted from the `e_share` denominator; protons absorb only $+0.23\%$ of a-EFI energy at $\mu=1836$, i.e. $\sim 5\times 10^{-6}$.)*

| Run | $a_{\perp,\rm on}$ | $A_{p,\rm fin}$ | $A_{e,\rm fin}$ | $W_{p,\rm pk}$ ($a$/$p$) | $W_{e,\rm pk}$ | $e$-share of $p$-modes | `E_err*` (drift / QL-id.) |
|---|---|---|---|---|---|---|---|
| `L22_c1_pOnly_mu1836` | ($t=12.5$) | 0.125 | 1.000 | 0.0220 (`0.0022`/`0.0198`) | 0 | $-0.6\%$ | $1.5\times 10^{-2}$ |
| `L22_c2_uncoup_mu1836` | ($t=12.5$) | 0.125 | 0.451 | 0.0219 (`0.0021`/`0.0198`) | $1.64\times 10^{-3}$ | $-0.6\%$ | $2.1\times 10^{-4}$ |
| `L22_c2_joint_mu1836` | ($t=4.82$) | **0.435** | **0.740** | **0.2515** (`0.0420`/`0.2095`) | $1.51\times 10^{-3}$ | **43.5%** | $1.7\times 10^{-3}$ |
| `L22_c3_joint_mu1836` | ($t=4.76$) | **0.446** | **0.690** | **0.2601** (`0.0424`/`0.2177`) | $1.63\times 10^{-2}$ | **44.8%** | $2.2\times 10^{-3}$ |
| `EXP_b1_t520_mu1836_p_only` | 1.761 | 0.633 | 1.000 | 0.4012 (`0.0001`/`0.4011`) | 0 | $-0.1\%$ | $1.2\times 10^{-13}$ |
| `EXP_b1_t520_mu1836_e_only` | — | 1.000 | 0.540 | 0 | $8.02\times 10^{-2}$ | N/A | $2.0\times 10^{-11}$ |
| `EXP_b1_t520_mu1836_uncoupled_add` | 1.761 | 0.633 | 0.572 | 0.4013 (`0.0001`/`0.4012`) | $3.08\times 10^{-2}$ | $-0.1\%$ | $5.0\times 10^{-12}$ |
| `EXP_b1_t520_mu1836_joint` | **1.458** | **0.773** | **0.523** | **0.5915** (`0.0006`/`0.5909`) | $2.16\times 10^{-3}$ | **62.1%** | $4.4\times 10^{-13}$ |
| `EXP_b1_t520_mu1836_no_pp` | 1.537 | 0.744 | 0.561 | 0.2886 (`0.2886`/0) | $1.02\times 10^{-2}$ | **64.9%** | $1.9\times 10^{-10}$ |
| `EXP_b1_t520_mu100_joint` | 1.455 | 0.775 | 0.545 | 0.6254 | $4.98\times 10^{-3}$ | 61.6% | $1.0\times 10^{-12}$ |
| `EXP_b1_t520_mu25_joint` | 1.448 | 0.804 | 0.544 | 0.6787 | $4.16\times 10^{-3}$ | 59.8% | $4.2\times 10^{-13}$ |
| `EXP_b1_t520_mu25_p_only` | 1.728 | 0.645 | 1.000 | 0.3945 | 0 | $-4.5\%$ | $1.7\times 10^{-13}$ |
| `EXP_b1_t5000_mu1836_p_only` | 1.586 | 0.636 | 1.000 | 0.4212 | 0 | $-0.1\%$ | $1.1\times 10^{-14}$ |
| `EXP_b1_t5000_mu1836_uncoupled_add` | 1.586 | 0.589 | 0.528 | 0.3705 | $1.53\times 10^{-2}$ | $-0.1\%$ | $1.7\times 10^{-12}$ |
| `EXP_b1_t5000_mu1836_joint` | **1.379** | **0.746** | **0.511** | 0.3738 (`0.0274`/`0.3464`) | $2.08\times 10^{-2}$ | **59.2%** | $1.1\times 10^{-11}$ |
| `EXP_bp05_be15_t520_mu1836_p_only` | 2.236 | 0.526 | 1.000 | 0.3132 | 0 | $-0.2\%$ | $8.9\times 10^{-12}$ |
| `EXP_bp05_be15_t520_mu1836_joint` | **1.515** | **0.748** | **0.671** | 0.4837 (`0.0622`/`0.4215`) | $3.44\times 10^{-2}$ | **71.4%** | $3.7\times 10^{-12}$ |
| `EXP_bp15_be05_t520_mu1836_p_only` | 1.562 | 0.706 | 1.000 | 0.5307 | 0 | $-0.1\%$ | $4.2\times 10^{-14}$ |
| `EXP_bp15_be05_t520_mu1836_joint` | 1.470 | **0.789** | 0.420 | 0.6668 | **$1.00\times 10^{-6}$** | **34.0%** | $6.0\times 10^{-14}$ |
| `EXP_bp05_be05_t520_mu1836_p_only` | 2.249 | 0.530 | 1.000 | 0.3367 | 0 | $-0.2\%$ | $8.0\times 10^{-12}$ |
| `EXP_bp05_be05_t520_mu1836_joint` | 1.777 | **0.746** | 0.367 | 0.6668 | $3.00\times 10^{-4}$ | **57.0%** | $8.2\times 10^{-13}$ |

---

## 5. Convergence Tables (including +1 refinement beyond headline)

### 5.1 Harmonic Truncation ($N_{\rm harm}$), $r_A = v_{Ap}/c$, and Bi-$\kappa$ Quadrature
- **Harmonic cutoff** (`benchmark_lopez2022.json`):
  - `a-PFI(0.55, 4.2)`, $A_e=0.3$: $N=3$: `0.6142378365`, $N=5$: `0.6426743615`, $N=8$: `0.6436861358`, $N=12$: `0.6436885240`, $N=20, 40, \text{auto}$: **`0.6436885242`**.
  - `a-EFI(peak)`, $A_e=0.4$: $N=3$: `46.25839`, $N=8$: `45.91030`, $N=12$: `45.81297`, $N=20$: `45.79186`, $N=40$: `45.79322458`, `auto`: **`45.79322461`**.
- **$r_A = v_{Ap}/c$ invariance** (`linear_4d_summary.json`, $\beta=2.5, A_p=0.1, A_e=0.4, \mu=1836$): $r_A = 10^{-4}\to 2\times 10^{-2}$ shifts a-PFI `0.456606 -> 0.456592` ($0.003\%$) and a-EFI `0.024505 -> 0.024088\,\Omega_e$ ($1.7\%$).
- **Bi-$\kappa$ ($\kappa=4$) oblique $v_\perp$ quadrature** (`linear_bikappa.json`, $k=(0.4,2.0)$): `n_quad_u = 16`: `0.34437566`, `24`: `0.34437568`, `32`: `0.34437539`, `48`: `0.34437549`, `64`: **`0.34437550`**.

### 5.2 Coupled Quasilinear Grid, $\Delta t$, and Seed Convergence
| Run | Grid ($p$; $e$) | `dt_max` | Seed / mode | $a_{\perp,\rm on}$ / $t_{\rm on}$ | $A_{p,\rm fin}$ | $A_{e,\rm fin}$ | $W_{p,\rm pk}$ | $W_{e,\rm pk}$ | $e$-share |
|---|---|---|---|---|---|---|---|---|---|
| `CONV_L22_coarse` | $5\times 6$; $4\times 5$ | 0.12 | $10^{-4}$ / split | $5.00$ | 0.439 | 0.734 | 0.2656 | $1.00\times 10^{-4}$ | 45.3% |
| `CONV_L22_base` | $8\times 10$; $6\times 8$ | 0.08 | $10^{-4}$ / split | $4.82$ | 0.435 | 0.740 | 0.2515 | $1.51\times 10^{-3}$ | 43.5% |
| `CONV_L22_fine` (+1) | $12\times 14$; $9\times 11$ | 0.04 | $10^{-4}$ / split | $4.83$ | 0.420 | 0.762 | 0.2370 | $2.66\times 10^{-3}$ | 39.8% |
| `EXP_b1_t520_mu1836_joint` | $8\times 10$; $6\times 8$ | 0.08 | $10^{-6}$ / split | 1.458 | 0.773 | 0.523 | 0.5915 | $2.16\times 10^{-3}$ | 62.1% |
| `CONV_EXP_dt_fine` | $8\times 10$; $6\times 8$ | 0.04 | $10^{-6}$ / split | 1.457 | 0.769 | 0.545 | 0.6167 | $1.98\times 10^{-3}$ | 61.5% |
| `CONV_EXP_grid_fine` (+1) | $12\times 14$; $9\times 11$ | 0.06 | $10^{-6}$ / split | 1.460 | 0.796 | 0.543 | 0.5989 | $1.41\times 10^{-3}$ | 60.7% |
| `CONV_EXP_seed_1e8` | $8\times 10$; $6\times 8$ | 0.06 | $10^{-8}$ / split | 1.461 | 0.754 | 0.556 | 0.6002 | $4.19\times 10^{-3}$ | 60.4% |
| `CONV_EXP_eq_seed` | $8\times 10$; $6\times 8$ | 0.06 | $10^{-6}$ / equal/mode | 1.487 | 0.790 | 0.552 | 0.6013 | $7.02\times 10^{-3}$ | 62.3% |

Proton-scale observables converge well across grid, $\Delta t$, and seed variations: $A_{p,\rm fin}\in[0.754,0.796]$ ($\pm 2.7\%$ half-span), $W_{p,\rm pk}\in[0.5915,0.6167]$ ($\pm 2.1\%$ half-span; $+4.25\%$ from base to `dt_fine`), $a_{\perp,\rm on}\in[1.457,1.487]$ ($\pm 1.0\%$ half-span; $+2.0\%$ from base to `eq_seed`), and $e$-share $\in[60.4\%,62.3\%]$ ($\pm 0.95\text{ pp}$); `CONV_L22_fine` shifts $A_p$ by $-0.015$ and $e$-share by $-3.7\text{ pp}$. Conversely, `a-EFI` ignition and $W_{e,\rm pk}$ are strongly grid-sensitive: the base `6×8` grid with `rescan_every=8` gives `t_onset_e_10x` $=2.105$ (`dt_fine` $=2.151$, `eq_seed` $=2.256$), whereas `CONV_EXP_grid_fine` (`12×14; 9×11`, `rescan_every=4`) and `CONV_EXP_seed_1e8` resolve an early brief $\Lambda_e\approx 0.67\text{–}0.72$ crossing at $a_\perp=1.538$ and $1.571$, and $W_{e,\rm pk}$ varies by $2\text{–}25\times$ across discrete grids (still **$11\times\text{–}57\times$ below** `e_only` $=8.02\times 10^{-2}$). Intermittent subcycled a-EFI bursts also produce late-time sawtooth oscillations in `fig4_convergence_and_slower_exp.png`: `CONV_EXP_seed_1e8` dips to $A_p\approx 0.70$ vs. base $0.80$ ($\pm 0.05$, `0.10` spread at $a_\perp\approx 2.4$ in `fig4(b)`), and `EXP_bp05_be15_t520_mu1836_joint` oscillates $0.748\to 0.60\to 0.75$ ($\pm 0.075$ in `fig4(a)`).

---

## 6. Weakest Steps & What Remains Open

1. **Quasilinear saturation amplitude ($\delta B^2/B_0^2 \approx 0.37\text{–}0.67$) omits nonlinear wave–wave coupling and particle trapping:** Beyond $\delta B/B_0 \sim 0.3$, nonlinear cascade, parametric decay, and trapping reduce wave energy and scatter particles into nonthermal tails. Our bi-Maxwellian QL closure therefore overestimates $W_{p,\rm pk}$ and does not capture the parallel suprathermal tail formation observed in [arXiv:2605.01895](https://arxiv.org/html/2605.01895).
2. **Non-resonant electron sloshing reversibility at large `p-PFI` amplitude:** In `EXP_b1_t520_mu1836_joint`, $99.9\%$ of $W_{p,\rm pk}$ is parallel `p-PFI` (`0.5909` vs. `0.0006` `a-PFI`), whose non-resonant electron transfer ($\dot{\tilde K}_{e\perp}\simeq +\gamma\beta_{e\parallel}\mathcal{W}_B$, $\dot{\tilde K}_{e\parallel}\simeq -2\gamma\beta_{e\parallel}(1-A_e/2)\mathcal{W}_B$, $\dot{\tilde U}_e\simeq -2\gamma\Lambda_e\mathcal{W}_B$) is exact in second-order QL theory. At $\mathcal{W}_B\approx 0.59$ ($\delta B/B_0\approx 0.77$), however, the small-angle field-line-tilt expansion breaks down, and a large portion of $\Delta K_{e\perp}$ represents reversible non-resonant sloshing that would partially reverse if the wave damped without scattering (noting `EXP_b1_t520_mu1836_no_pp` confirms the qualitative `e_share = 64.9%` persists for pure `a-PFI` at $W_{p,\rm pk}=0.289$).
3. **Discrete re-meshed local spectral grid, passive-mode freeze, and intermittent `a-EFI` burst discretization:** Tracking fixed local $(k_\parallel d_p, k_\perp d_p)$ bands neglects exact wave-action dilution; `_update_W_exp` leaves `b_perp2=0` when `g_loc==0` (freezing stabilized modes rather than stretching as $a_\perp^2$, lowering `Wp_final` by $0.16\text{–}0.20$ vs. the stretched budget); forward-Euler steps omit $\phi(x)$ ($2.7\text{–}5.3\%$ single-step overshoot at peak growth); and `a-EFI` burst timing/amplitude is grid-sensitive (`1.538` vs. `2.105` onset, $W_{e,\rm pk}$ spanning $10^{-4}\text{–}10^{-2}$).
4. **Bi-Maxwellian QL closure omits solar-wind drifts/heat flux and minor ions:** Electron core–halo–strahl skew/heat flux (whistler/fan instabilities), proton beams, alpha particles, and turbulent perpendicular heating ($A_p > A_e$ initially) are omitted.
5. **Still open:** Full 3D expanding turbulent fully kinetic PIC simulations at physical mass ratio $\mu = 1836$ (including suprathermal electron tails, nonlinear wave–wave dissipation, and realistic $A_p \neq A_e$ turbulence heating imbalance), plus dynamic bi-$\kappa$ quasilinear evolution.

---

## 7. Reproduction Command

All scripts use ≤ 3 CPU cores/threads (`numpy`, `scipy`, `matplotlib` only):

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 \
  python3 -u submission/PC-004214/vlasov_dispersion.py && \
OMP_NUM_THREADS=1 python3 -u submission/PC-004214/analytic_check.py && \
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 \
  python3 -u submission/PC-004214/run_linear_study.py && \
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 \
  python3 -u submission/PC-004214/fast_ql_ebm.py && \
python3 submission/PC-004214/make_figures.py
```

(Delete `submission/PC-004214/data/*.json`, `*.npz`, and `.tmp/PC-004214/ql_ckpts/*.json` to force a clean recompute from scratch; total wall time ~12 min on 3 cores.)

---

## 8. Opened References

1. **López, R. A., Micera, A., Lazar, M., Poedts, S., Lapenta, G., Zhukov, A. N., Boella, E., & Shaaban, S. M. (2022)**, *ApJ*, "Mixing the Solar Wind Proton and Electron Scales. Theory and 2D-PIC Simulations of Firehose Instability", [arXiv:2205.02338](https://arxiv.org/html/2205.02338) (opened HTML).
2. **Péters de Bonhome, M., et al. (2026)**, *ApJL*, "Formation of Suprathermal Electron Populations in the Expanding, Turbulent Solar Wind", [arXiv:2605.01895](https://arxiv.org/html/2605.01895) (opened HTML).
3. **Micera, A., Boella, E., Zhukov, A. N., Shaaban, S. M., López, R. A., Lazar, M., & Lapenta, G. (2020)**, *ApJ* 893, 130, [arXiv:1907.08502](https://arxiv.org/html/1907.08502) (opened HTML).
4. **Walters, J., Klein, K. G., Lichko, E., Juno, J., & TenBarge, J. M. (2024)**, *ApJ* 975, 290, [arXiv:2408.04788](https://arxiv.org/html/2408.04788) (opened HTML).
5. **Verscharen, D., Chandran, B. D. G., Boella, E., Halekas, J., Innocenti, M. E., Jagarlamudi, V. K., Micera, A., Pierrard, V., Štverák, Š., Vasko, I. Y., Velli, M., & Whittlesey, P. L. (2022)**, *Front. Astron. Space Sci.*, [arXiv:2206.10403](https://arxiv.org/html/2206.10403) (opened HTML).
6. **Riquelme, M. A., et al. (2023)**, [arXiv:2309.16751](https://arxiv.org/abs/2309.16751) (abstract opened).
