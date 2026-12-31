# Asymptotic Coarsening of Active Model B(+) with Forward Ostwald Ripening (PC-011849)

## Executive Summary

We investigate the sharp-interface kinetics underlying the disagreement on the asymptotic forward-ripening coarsening law of deterministic two-dimensional Active Model B (AMB, $\zeta = 0$) and Active Model B+ (AMB+, $\zeta \neq 0$) between:
- **Yadav, Mishra & Puri (YMP, *Phys. Rev. E* 112, 035412, 2025; `arXiv:2506.14548v2`)** and **Pattanayak, Mishra & Puri (*Phys. Rev. E* 104, 014606, 2021; `arXiv:2101.10626` abstract)**, who report an asymptotic $L(t) \sim t^{1/4}$ law at $\nu = 0$ ($N=512, \Delta x = 0.5, L=256, \Delta t = 0.01$, central-difference Euler), attributed in YMP to circulating interfacial current loops acting like surface diffusion; and
- **Bhowmick & Mohanty (BM, *Phys. Rev. E* 114, 024134, 2026; `arXiv:2604.07247v1`)**, who fit $L(t) \sim t^{1/3}(1 + c/\ln t)$ at $\nu = 0.5$ ($\Delta x = 1.0, \Delta t = 0.01$, pseudo-spectral Euler, $L=256$ for AMB, $L=1024$ for AMB+), attributing the logarithmic term to marginal active couplings cited from Fejős, Szép & Yamamoto (`arXiv:2508.12065v2`).

Through direct application of known sharp-interface theory (**Tjhung, Nardini & Cates, *Phys. Rev. X* 8, 031080, 2018; `arXiv:1801.07687`** and **Cates & Nardini, *Rep. Prog. Phys.* 88, 056601, 2025; `arXiv:2412.02854`**) together with controlled 2D PDE simulations across key YMP and BM parameter sets, we obtain a **partial result** verifying the sharp-interface bulk-diffusion Ostwald ripening law ($-\dot{R} \propto \sigma_{\rm ne} R^{-2}$) in single- and two-domain geometries ($R \le 48\text{--}64$) and separating discretization artifacts for **deterministic ($D=0$), constant-mobility 2D AMB/AMB+** — while explicitly leaving the asymptotic multi-domain coarsening exponent ($t^{1/3}$ vs $t^{1/4}$) open until resolved large-box spinodal collapses or a multi-droplet coarsening theory are established:

1. **Divergence-free circulating currents and discretization artifacts (applying Tjhung–Nardini–Cates 2018):** As already noted via Helmholtz decomposition in Tjhung, Nardini & Cates (*Phys. Rev. X* 8, 031080, 2018, Sec. I and Eqs. (12)–(13)), the rotational part $\mathbf{J}_{\rm sol}$ of $\mathbf{J}_\zeta = \zeta(\nabla^2\phi)\nabla\phi$ is divergence-free and drops out identically from $\partial_t\phi = -\nabla\cdot\mathbf{J}$; only its gradient part $-\nabla\mu_\zeta$ (a nonlocal effective chemical potential) enters the evolution of $\phi$. On a periodic torus $\mathbb{T}^d$, integration by parts further shows that the harmonic mean vanishes identically ($\int_{\mathbb{T}^d} (\nabla^2\phi)\nabla\phi\,d\mathbf{r} = \mathbf{0}$), so $\partial_t\phi = \nabla^2\mu_{\rm tot}$ and $\mathbf{J}_{\rm sol}$ cancels identically from the Rankine–Hugoniot normal-velocity balance. On a curved 2D interface, $(\nabla\times\mathbf{J}_\zeta)_z \approx -\zeta(\partial_s\kappa)(\varphi')^2$ produces a vortex sheet scaling as $R^{-2}$. Numerically, central-difference finite differences (FD) at $\Delta x = 0.5$ induce spurious interfacial currents $|\mathbf{J}_{\rm FD}-\mathbf{J}_{\rm spec}|_{\max} \approx 0.035\text{--}0.057$ even on a passive Model B circle ($0.041$, comparable to YMP's reported $J_m = 0.022$).
2. **Exponential tension contrast at $\lambda=\nu=0$ (direct corollary of Tjhung–Nardini–Cates 2018 Eqs. (20)–(22)) and grid-error amplification:** Setting $\lambda = 0$ in the $\nu = 0$ pseudo-tension formula of Tjhung, Nardini & Cates (PRX 2018, Eqs. (20)–(22), normalized by $\Delta\phi/\Delta\psi$ as in Cates & Nardini, RoPP 2025) and applying their $(\phi,\lambda,\zeta)\to -(\phi,\lambda,\zeta)$ duality shows directly that both droplet and bubble tensions remain strictly positive for all finite $\xi \equiv \zeta$ along YMP's primary family ($\lambda=\nu=0$), with the ratio
   $$\frac{\sigma_B}{\sigma_D} = e^{|\xi|\Delta\phi} \qquad (\xi \le 0),$$
   verified numerically to $2.2\times 10^{-16}\text{--}1.3\times 10^{-13}$ for $\xi = -1\dots -6$. Consequently, $\sigma_D$ collapses exponentially ($\sigma_D = 0.2881, 0.0670, 0.0137, 0.00265, 9.36\times 10^{-5}$ at $\xi = -1, -2, -3, -4, -6$) while the capillary/bicontinuous tension $\sigma_{\rm cw} = (\sigma_D + \sigma_B)/2$ increases ($1.20 \to 3.32$), producing a huge tension contrast $\sigma_{\rm cw}/\sigma_D = 4.1 \to 3.54\times 10^4$. This near-cancellation strongly amplifies spatial discretization errors:
   - In radial FD at $R=24, \xi=-3$, $\Delta r = 0.50$ suppresses $\sigma_D$ by $2.5\times$ ($0.00552$ vs exact $0.01368$), converging quadratically via $\Delta r = 0.25$ ($0.01257$) and $\Delta r = 0.125$ ($0.01420$).
   - In 1D 2/3-dealiased pseudo-spectral at $\Delta x = 1.0$ for $\lambda=0, \xi=-2$, the flat-interface binodal error $|\delta\phi_1|_{\max} = 2.80\times 10^{-3}$ (sub-grid phase span $1.24\times 10^{-3}$) exceeds the actual Laplace vapor supersaturation $\delta_{\rm out}(R) = 0.0276/R$ ($1.15\text{--}0.58\times 10^{-3}$ for $R = 24\text{--}48$), whereas refining to $\Delta x = 0.5$ cuts $|\delta\phi_1|_{\max}$ by $188\times$ to $1.49\times 10^{-5}$ (phase span $7.64\times 10^{-6}$).
3. **Controlled 2D sharp-interface PDE tests (single-domain and droplet-2-excluding two-droplet kinetics):**
   - *Axisymmetric 2D radial Ostwald ripening* ($R = 16\text{--}64$, $R_{\max}/R = 4$, exact discrete flat-interface binodal BC, $\Delta r = 0.25$): across 9 regimes (passive MB, YMP AMB $\lambda=1,2$, YMP AMB+ $\lambda=0,\xi=-1,-2,-3$ and $\lambda=2,\xi=-2$, BM AMB $\lambda=2,\nu=0.5$, BM AMB+ $\lambda=-1,\nu=0.5,\zeta=1$ bubbles), eight of nine match the exact Cates–Nardini $\sigma_{\rm ne}$ within `0.07%–1.85%` at $R=64$; the ninth ($\lambda=0,\xi=-3$) is $10.6\%$ low at $R=64,\Delta r=0.25$ and converges to within $+3.8\%$ at $R=24,\Delta r=0.125$. Fine-grid $\Delta r=0.125$ scans ($R=16\text{--}48$) show a smooth continuum $O(1/R)$ finite-interface excess whose coefficient grows with $\sigma_B/\sigma_D$ ($+0.45/R$ for passive MB, $+1.17/R$ for $\xi=-1$, $+1.18\text{--}1.54/R$ for $\xi=-2$). The droplet interior Laplace density shift is governed by $\sigma_B$.
   - *Full 2D elliptical ($m=2$) droplet relaxation* ($R=12\text{--}32$, $L=5R$, $\Delta x=0.5$, nonzero grid-resolved circulating currents with $|J_{\rm sol}| > |J_{\rm pot}|$): $\gamma_2(R)$ agrees with the bulk-diffusion law $12 M\sigma_{\rm cw}/(\Delta\phi^2 R^3)$ (within `0.7%–2.2%` for $\lambda=0,\xi=-2,-3$ at $R=32$; finite-box factor $\sim 1.15\text{--}1.20$ for MB/AMB), while $\gamma_2 R^4$ grows linearly with $R$, inconsistent with $R^{-4}$ surface diffusion.
   - *Full 2D periodic self-similar two-droplet ripening excluding droplet 2* (`two_drop_convergence.py`, $\Delta x = 0.5$, exact MFS harmonic initialization): In a narrow $L=6R$ box, droplet 2 ($R_2=1.5R$ at $+1.5R$) touches and extends across $x=0$ ($\phi(0,0)=+0.09\text{--}+0.16$), so integrating over $X<0$ lowers $-\dot{M}_1$ by $8\%\text{--}25\%$ (making passive MB read $0.385\text{--}0.396$ instead of $0.43100$ and artificially cancelling positive $O(1/R)$ corrections for $\lambda=0,\xi=-2$). Measuring droplet 1 cleanly via the non-touching $L=8R$ box (gap $=1.5R$, exact MFS $C_{\rm geom}=0.23108$, boundary residual $2.4\times 10^{-12}$, mid-gap strip $x\in[-3.75R,-0.25R]$ agreeing with $X<0$ to $0.1\%\text{--}0.5\%$) and via the corrected $L=6R$ mid-gap strip $x\in[-2.75R,-0.25R]$ (exact MFS $C_{\rm geom}=0.43100$, extended to $R=64$) establishes monotonic $O(1/R)$ approach from above toward $C_{\rm geom}$ across all tested regimes, while $-\dot{R}_1 R_1^3$ increases linearly with $R$:
     - In $L=8R$ ($C_{\rm geom}=0.23108$): at $R=16, 24, 32, 48$, `MB` gives `0.2426, 0.2384, 0.2363, 0.2344` ($+1.43\%$ at $R=48$, Richardson `0.2306`, $-0.19\%$); `AMB l=2` gives `0.2408, 0.2360, 0.2344, 0.2330` ($+0.81\%$, Richardson `0.2302`, $-0.39\%$); `AMB+ BM l=-1,z=1` gives `0.2515, 0.2435, 0.2402, 0.2368` ($+2.48\%$, Richardson `0.2301`, $-0.42\%$); `AMB+ l=0,z=-1` ($R=16\text{--}32$) gives `0.2606, 0.2499, 0.2445` ($+5.82\%$, Richardson `0.2285`, $-1.13\%$); `AMB+ l=0,z=-2` gives `0.2746, 0.2583, 0.2506, 0.2434` ($+5.32\%$ at $R=48$, Richardson `0.2289`, $-0.97\%$, quadratic $1/R$ `0.2301`, $-0.41\%$; $\Delta x=0.25$ at $R=16$ agrees to $0.43\%$, while $\Delta x=1.0$ drifts non-convergently from $-5.2\%$ to $+22.4\%$); and `AMB+ l=2,z=-2` ($R=16\text{--}32$) gives `0.2566, 0.2449, 0.2407` ($+4.16\%$, Richardson `0.2282`, $-1.24\%$).
     - In $L=6R$ clean mid-gap strip $x\in[-2.75R,-0.25R]$ ($C_{\rm geom}=0.43100$): at $R=16, 24, 32, 48, 64$, `MB` converges `0.4829 -> 0.4641 -> 0.4551 -> 0.4467 -> 0.4425` ($+2.66\%$ at $R=64$, Richardson `0.4299`, $-0.25\%$) and `AMB+ l=0,z=-2` converges `0.6325 -> 0.5486 -> 0.5132 -> 0.4824 -> 0.4681` ($+8.61\%$ at $R=64$, Richardson `0.4250`, $-1.38\%$, quadratic $1/R$ `0.4322`, $+0.28\%$; $\Delta x=0.25$ at $R=16$ gives `0.6342`), whereas contaminated $X<0$ drops below $C_{\rm geom}$ (`0.4257` at $R=48$, `0.4200` at $R=64$).
4. **Spinodal coarsening diagnostics (narrowed claim) and literature check on BM's FRG citation:** Because $\alpha = \lambda + \nu - \zeta/2 \neq 0$ breaks $\phi\leftrightarrow -\phi$ symmetry, a $\phi_0 = 0$ quench becomes asymmetric ($A_{\min} = 0.441$ at $\xi=-2$). In $L=256, \Delta x=1.0$ spinodal runs at $\lambda=0,\xi=-2$, $dL_C^3/dt$ drops strongly after pinch-off and $1/z_{\rm eff}$ dips well below $1/4$, but $dL_C^3/dt$ continues declining without reaching an asymptotic plateau (`0.1115, 0.0819, 0.0637` over the last 90%, 75%, and 50% of $t \le 68{,}737$ in seed 1). Furthermore, our multi-seed and larger-box passive off-critical controls ($\phi_0=-0.118, A_+=0.437$ at $L=256$ [$n=4$] and $L=512$ [$n=3$]) show that the single-seed $L=256$ passive collapse to $0.14$ was a finite-size artifact, while giving a lower area-matched passive reference rate than symmetric critical MB. Combined with our finding that $\Delta x=1.0$ introduces spectral binodal/aliasing bias for $\lambda=0,\xi=-2$ at $R \gtrsim 20$, **we do not claim quantitative agreement between our finite-time spinodal slowdown and the sharp-interface droplet prediction**, nor do our non-plateaued spinodal runs determine the asymptotic coarsening exponent. Finally, direct inspection of `arXiv:2508.12065v2` (BM ref. [41]) confirms it contains zero occurrences of "coarsening", "marginal", "1/3", or "1/4" (only two qualitative introduction sentences citing Tjhung et al. 2018 plus the bibliography entry) and treats critical-point MSR-FRG ($r=0, D>0$) rather than deterministic ($D=0, r=-1$) sharp-interface coarsening.

**Scope / What Remains Open:** Our numerical results verify the **deterministic ($D=0$), constant-mobility 2D sharp-interface $R^{-2}$ bulk-diffusion Ostwald ripening kinetics** for isolated domains ($R\le 64$) and periodic two-droplet pairs ($R\le 48\text{--}64$, where raw rates still retain a $+1\%\text{--}+9\%$ $O(1/R)$ finite-interface excess in the highest-contrast cases and approach $C_{\rm geom}$ smoothly in $1/R$). They are **not** a proof or direct measurement of the asymptotic multi-domain coarsening exponent ($t^{1/3}$ vs $t^{1/4}$): single-domain tests (radial and $m=2$ ellipse) and non-plateaued finite-time spinodal runs do not by themselves establish the asymptotic coarsening law, and even clean two-droplet verification does not rule out collective multi-droplet effects. Still open: multi-seed ($N \ge 50$) spinodal scaling collapses at $L \ge 1024$ with resolved grid spacing ($\Delta x \le 0.5$ when $\sigma_D \ll \sigma_B$) out to $t \gg t^*$, noisy ($D > 0$) AMB/AMB+ coarsening (Dikshit et al., `arXiv:2402.18977v1`), 3D coarsening, non-constant mobility $M(\phi)$, a rigorous multi-droplet 2D coarsening homogenization theory, and possible subleading $O(1/\ln t)$ corrections.

---

## 1. Model Definition and Conventions

We study the dimensionless 2D Active Model B+ (AMB+) PDE ($M = 1, u = 1, \kappa = 1, r = -1$, matching Tjhung, Nardini & Cates PRX 2018 Eq. (5)–(6) up to $A=1$ vs $1/4$, YMP Eq. (7) with $\nu = 0, \zeta \equiv \xi$, and BM Eq. (1)):
$$\partial_t \phi = -\nabla \cdot \mathbf{J}, \qquad \mathbf{J} = -\nabla \mu_\lambda + \zeta (\nabla^2 \phi)\nabla\phi,$$
$$\mu_\lambda = r\phi + u\phi^3 - \kappa \nabla^2\phi + \lambda |\nabla\phi|^2 + \frac{\nu}{2}\nabla^2(\phi^2).$$
(Both YMP Eq. (7) and BM Eq. (1) use the same sign $+\zeta(\nabla^2\phi)\nabla\phi$, confirmed by YMP Eq. (9) $\alpha = \lambda - \xi/2$ and BM Eq. (15) $\tilde\lambda = \lambda + \nu - \zeta/2$.)

---

## 2. Divergence-Free Circulating Currents and Discretization Artifacts

As already established in **Tjhung, Nardini & Cates (*Phys. Rev. X* 8, 031080, 2018; `arXiv:1801.07687`, Sec. I p. 4 and Sec. II Eqs. (12)–(13))**, Helmholtz decomposition splits the active current $\mathbf{J}_\zeta = \zeta(\nabla^2\phi)\nabla\phi$ into a gradient part $-\nabla\mu_\zeta$ (with nonlocal effective potential $\nabla^2\mu_\zeta = -\nabla\cdot\mathbf{J}_\zeta$) and a divergence-free rotational part $\mathbf{J}_{\rm sol} = \nabla\wedge\mathbf{A}$; because $\nabla\cdot\mathbf{J}_{\rm sol} = 0$, the circulating component does not enter the evolution equation $\partial_t\phi = -\nabla\cdot\mathbf{J}$.

On a periodic domain $\mathbb{T}^d$, the full Hodge–Helmholtz decomposition $\mathbf{J} = -\nabla\mu_{\rm tot} + \mathbf{J}_{\rm sol} + \bar{\mathbf{J}}$ ($\mu_{\rm tot} = \mu_\lambda + \mu_\zeta$) also has an identically vanishing harmonic mean $\bar{\mathbf{J}} = \mathbf{0}$ for every smooth periodic field $\phi$, since integration by parts gives
$$\int_{\mathbb{T}^d} (\nabla^2\phi)\,\partial_i\phi\,d\mathbf{r} = -\int_{\mathbb{T}^d} (\partial_j\phi)(\partial_j\partial_i\phi)\,d\mathbf{r} = -\frac{1}{2}\int_{\mathbb{T}^d} \partial_i\big(|\nabla\phi|^2\big)\,d\mathbf{r} = 0.$$
Consequently, $\partial_t\phi = \nabla^2 \mu_{\rm tot}$ globally on $\mathbb{T}^d$, and $\mathbf{J}_{\rm sol}$ cancels identically from the Rankine–Hugoniot normal-velocity jump across any closed interface ($\int_{n_-}^{n_+}(\nabla\cdot\mathbf{J}_{\rm sol})\,dn = 0$). Thus circulating current loops cannot directly act as a surface-diffusion mechanism replacing $t^{1/3}$ with $t^{1/4}$; all effects of $\zeta$ on $\partial_t\phi$ enter strictly through the nonlocal potential $\mu_\zeta$ (which modifies the sharp-interface Ostwald tensions $\sigma_D, \sigma_B, \sigma_{\rm cw}$).

In 2D Frenet coordinates $(n, s)$ around a smooth interface with curvature $\kappa(s)$, $\phi \approx \varphi(n)$ yields
$$(\nabla\times\mathbf{J}_\zeta)_z = \zeta \big(\nabla(\nabla^2\phi)\times\nabla\phi\big)_z \approx -\zeta (\partial_s\kappa)\,(\varphi'(n))^2.$$
This is a vortex sheet localized at the interface with integrated strength $\Gamma(s) \approx -\zeta \sigma_{\rm eq}\,\partial_s\kappa \sim \zeta R^{-2}$ (identically zero for a perfect circle, $\partial_s\kappa = 0$, and alternating in sign around an ellipse or deformed droplet). Numerically (`reproduce_summary.py`, smooth elliptical field), $\max|\nabla\cdot\mathbf{J}_{\rm sol}| = 6.35\times 10^{-17}$ and $\mathrm{mean}(\mathbf{J}_\zeta) = (-6.8, 6.5)\times 10^{-20}$.

**Discretization artifacts in interfacial currents** (`kink_fd_error.py`, $N=256, \Delta x = 0.5$, $R_0 = 24$, relaxed $t=5$):
- On a **passive Model B circle**, spectral gives $|\mathbf{J}_{\rm sol}|_{\max} = 3.0\times 10^{-19}$, while central-difference FD at $\Delta x = 0.5$ gives $|\mathbf{J}_{\rm FD}|_{\max} = 4.05\times 10^{-2}$ and $|\mathbf{J}_{\rm FD}-\mathbf{J}_{\rm spec}|_{\max} = 4.10\times 10^{-2}$.
- On an **AMB $\lambda=2$ circle**, $|\mathbf{J}_{\rm FD}-\mathbf{J}_{\rm spec}|_{\max} = 3.45\times 10^{-2}$.
- On an **AMB+ ($\lambda=0,\xi=-2$) circle**, $|\mathbf{J}_{\rm FD}-\mathbf{J}_{\rm spec}|_{\max} = 5.67\times 10^{-2}$ (comparable to YMP Fig. 5's reported $J_m = 0.022$ at $t=10^5$).
- On an **AMB+ ($\lambda=0,\xi=-2$) ellipse** ($\mathrm{ecc}=1.4$), spectral gives $|\mathbf{J}_{\rm sol}|_{\max} = 2.65\times 10^{-3}$ ($\max|\nabla\cdot\mathbf{J}_{\rm sol}| = 3.1\times 10^{-19}$), $|\mathbf{J}_{\rm pot}|_{\max} = 1.74\times 10^{-2}$, while FD gives $|\mathbf{J}_{\rm FD}|_{\max} = 7.29\times 10^{-2}$ (`|J_FD - J_spec|_max = 5.67e-2`).
- In 2/3-dealiased pseudo-spectral two-droplet runs at $\lambda=0,\xi=-2, R=16$ in the non-touching $L=8R$ box (`two_drop_convergence.py`), refining $\Delta x: 1.0 \to 0.5 \to 0.25$ reduces $|\mathbf{J}_{\rm sol}|_{\max}$ by $2116\times$ ($4.93\times 10^{-3} \to 8.35\times 10^{-5} \to 2.33\times 10^{-6}$; $|\mathbf{J}_{\rm sol}|/|\mathbf{J}_{\rm pot}| = 91.4 \to 2.20 \to 0.06$), showing that coarse $\Delta x=1.0$ spectral grids generate large aliasing-induced $\mathbf{J}_{\rm sol}$ on nearly circular droplets (and even at $\Delta x=0.5$ residual square-cutoff anisotropy dominates $|\mathbf{J}_{\rm sol}|$ when droplets are nearly circular).

---

## 3. Sharp-Interface Tensions at $\nu = 0$ (Corollary of Tjhung–Nardini–Cates 2018) and Binodal Table

From the 1D flat-interface reduction ($K(\phi) = \kappa - \nu\phi$, $\tilde\lambda = \lambda + \nu - \zeta/2$, $b = 2\lambda + \nu - \zeta$), the pseudodensity satisfies $K\psi'' = -b\psi'$, with binodals $(\phi_1, \phi_2, \mu_0)$ solving $f'(\phi_1) = f'(\phi_2) = \mu_0$ and $g(\phi_2) - g(\phi_1) = \mu_0(\psi(\phi_2) - \psi(\phi_1))$ ($g' = f'\psi'$; Solon et al. 2018; Tjhung, Nardini & Cates PRX 2018, Sec. II). In the normalization of Cates & Nardini (RoPP 2025, Sec. II.5), the nonequilibrium Ostwald tensions for liquid droplets ($\sigma_D$) and vapor bubbles ($\sigma_B$) are
$$\sigma_D = \frac{\Delta\phi}{\Delta\psi}\int_{\phi_1}^{\phi_2} \Big\{K(\phi)\psi'(\phi) - \zeta[\psi(\phi)-\psi(\phi_2)]\Big\}\varphi'(z)\,d\phi,$$
$$\sigma_B = \frac{\Delta\phi}{\Delta\psi}\int_{\phi_1}^{\phi_2} \Big\{K(\phi)\psi'(\phi) - \zeta[\psi(\phi)-\psi(\phi_1)]\Big\}\varphi'(z)\,d\phi, \qquad \sigma_{\rm cw} = \frac{\sigma_D + \sigma_B}{2}.$$
Here $\Delta\phi = \phi_2 - \phi_1$, $\Delta\psi = \psi(\phi_2)-\psi(\phi_1)$, and $\varphi' = \sqrt{2W/(K\psi')}$ with $W(\phi) = g(\phi)-g(\phi_1)-\mu_0(\psi(\phi)-\psi(\phi_1))$. (For passive Model B, $\sigma_{\rm eq} = 2\sqrt{2}/3 = 0.942809$.)

### Direct Corollary of Tjhung, Nardini & Cates (2018) at $\lambda = \nu = 0$
For $\nu = 0$ ($K(\phi) = \kappa = \text{const}$), **Tjhung, Nardini & Cates (*Phys. Rev. X* 8, 031080, 2018, Eqs. (20)–(22))** already derived the closed-form pseudo-tension
$$\sigma = \frac{\kappa}{\zeta - 2\lambda}\big[\zeta\mathcal{S}_0 - 2\lambda\mathcal{S}_1\big], \qquad \mathcal{S}_0 = e^{\frac{\zeta - 2\lambda}{\kappa}\phi_2}\int (\varphi')^2\,dz, \qquad \mathcal{S}_1 = \int (\varphi')^2 e^{\frac{\zeta - 2\lambda}{\kappa}\phi}\,dz,$$
which relates to Cates & Nardini's droplet tension by $\sigma_D = (\Delta\phi/\Delta\psi)\sigma$ (using $\psi'(\phi) = e^{(\zeta-2\lambda)\phi/\kappa}$, and with $\sigma_B$ given by the duality $(\phi,\lambda,\zeta)\to -(\phi,\lambda,\zeta)$, which replaces $\phi_2$ by $\phi_1$ in $\mathcal{S}_0$). Setting $\lambda = 0$ directly eliminates $\mathcal{S}_1$, giving for YMP's primary family ($\lambda = \nu = 0, \kappa = 1, \zeta \equiv \xi \in \mathbb{R}$):
$$\sigma_D(0,\xi) = \frac{\Delta\phi}{\Delta\psi}\,e^{\xi\phi_2} \int_{-\infty}^\infty (\varphi')^2\,dz > 0, \qquad \sigma_B(0,\xi) = \frac{\Delta\phi}{\Delta\psi}\,e^{\xi\phi_1} \int_{-\infty}^\infty (\varphi')^2\,dz > 0 \qquad (\forall\,\xi\in\mathbb{R}),$$
and therefore the exact ratio
$$\frac{\sigma_B(0,\xi)}{\sigma_D(0,\xi)} = e^{-\xi\Delta\phi} = e^{|\xi|\Delta\phi} \qquad (\xi \le 0).$$
Thus Ostwald ripening never reverses anywhere along $\lambda=\nu=0$, but as $|\xi|$ increases, $\sigma_D$ is suppressed exponentially while $\sigma_B$ and $\sigma_{\rm cw}$ increase, creating extreme tension contrasts $\sigma_{\rm cw}/\sigma_D \gg 1$.

### Exact Table of Binodals, Minority Area Fraction, and Tensions (from `exact_tables.json`)

| Case | $\lambda$ | $\nu$ | $\zeta$ | $\phi_1$ | $\phi_2$ | $A_{\min}(\phi_0=0)$ | Type | $\sigma_D$ | $\sigma_B$ | $\sigma_{\rm cw}$ | $\sigma_D/\Delta\phi^2$ | $\sigma_{\rm cw}/\sigma_D$ |
|---|---:|---:|---:|---:|---:|---:|---|---:|---:|---:|---:|---:|
| MB (passive) | 0 | 0 | 0 | -1.0000 | +1.0000 | 0.500 | sym | 0.9428 | 0.9428 | 0.9428 | 0.2357 | 1.0 |
| AMB YMP | 0.5 | 0 | 0 | -0.9298 | +1.0579 | 0.468 | drop(+) | 0.8418 | 0.8418 | 0.8418 | 0.2131 | 1.0 |
| AMB YMP | 1.0 | 0 | 0 | -0.8637 | +1.0956 | 0.441 | drop(+) | 0.6419 | 0.6419 | 0.6419 | 0.1672 | 1.0 |
| AMB YMP | 2.0 | 0 | 0 | -0.7712 | +1.1299 | 0.406 | drop(+) | 0.3437 | 0.3437 | 0.3437 | 0.0951 | 1.0 |
| AMB+ YMP | 0 | 0 | -1.0 | -0.9298 | +1.0579 | 0.468 | drop(+) | 0.2881 | 2.1024 | 1.1952 | 0.0729 | 4.1 |
| AMB+ YMP | 0 | 0 | -2.0 | -0.8637 | +1.0956 | 0.441 | drop(+) | 0.0670 | 3.3728 | 1.7199 | 0.0175 | 25.7 |
| AMB+ YMP | 0 | 0 | -3.0 | -0.8108 | +1.1174 | 0.421 | drop(+) | 0.0137 | 4.4513 | 2.2325 | 0.0037 | 163.1 |
| AMB+ YMP | 0 | 0 | -4.0 | -0.7712 | +1.1299 | 0.406 | drop(+) | 0.00265 | 5.3151 | 2.6589 | — | 1003.9 |
| AMB+ YMP | 0 | 0 | -6.0 | -0.7195 | +1.1419 | 0.387 | drop(+) | $9.36\times10^{-5}$ | 6.6317 | 3.3159 | — | 35418 |
| AMB+ YMP | 2.0 | 0 | -2.0 | -0.7195 | +1.1419 | 0.387 | drop(+) | 0.1369 | 2.3474 | 1.2421 | 0.0395 | 9.1 |
| AMB+ YMP | 2.0 | 0 | -3.0 | -0.7023 | +1.1449 | 0.380 | drop(+) | 0.0948 | 3.1673 | 1.6311 | 0.0278 | 17.2 |
| AMB+ YMP ($\mu$PS) | -4.0 | 0 | -1.0 | -1.1449 | +0.7023 | 0.380 | bub(-) | **-0.8345** | 0.1896 | **-0.3224** | -0.2446 | — |
| AMB BM | 2.0 | 0.5 | 0 | -0.7676 | +1.1309 | 0.404 | drop(+) | 0.3566 | 0.3566 | 0.3566 | 0.0989 | 1.0 |
| AMB+ BM | -0.5 | 0.5 | 1.0 | -1.0834 | +0.8877 | 0.450 | bub(-) | 2.0532 | 0.2672 | 1.1602 | 0.5285 | — |
| AMB+ BM | -1.0 | 0.5 | 1.0 | -1.1132 | +0.8222 | 0.425 | bub(-) | 1.8633 | 0.2667 | 1.0650 | 0.4974 | — |
| AMB+ BM | -2.0 | 0.5 | 1.0 | -1.1385 | +0.7360 | 0.393 | bub(-) | 1.4382 | 0.1673 | 0.8028 | 0.4093 | — |
| AMB+ BM ($\mu$PS) | 1.0 | 0.5 | 1.0 | -0.8960 | +1.0788 | 0.454 | drop(+) | 1.1350 | **-0.6033** | 0.2659 | 0.2911 | — |
| AMB+ TNC ($\mu$PS) | 1.0 | 0 | 4.0 | -1.0956 | +0.8637 | 0.441 | bub(-) | 6.1037 | **-0.5079** | 2.7979 | 1.5901 | — |

Identity checks: `id_err` ($|\sigma_D - \sigma_B - \Delta\phi\,\zeta\int(\varphi')^2 dz|$) is $\le 5\times 10^{-11}$ (and $0$ to $10^{-14}$ on all key cases). At $\lambda = 0, \nu = 0$, $|\sigma_B/\sigma_D / e^{|\xi|\Delta\phi} - 1| = 2.2\times 10^{-16}, 4.4\times 10^{-16}, 2.0\times 10^{-15}, 4.4\times 10^{-16}, 1.3\times 10^{-14}, 1.25\times 10^{-13}$ for $\xi = -1, -2, -3, -4, -5, -6$. BM's $\lambda > 0.25$ ($\zeta=1,\nu=0.5$) saturation corresponds to $\sigma_B < 0$ (reverse Ostwald ripening of bubbles), while BM's $\lambda < 0$ has $\sigma_B = 0.167\text{--}0.267 > 0$.

---

## 4. Controlled 2D Sharp-Interface Verification ($R^{-2}$ vs $R^{-3}$)

### 4.1 Axisymmetric 2D Radial Ostwald Ripening (`radial_ostwald_v3.py`)
A circular droplet (or bubble) of radius $R$ sits in a disk $r \in [0, R_{\max}]$ ($R_{\max} = 4R$) with outer boundary held at the **exact discrete 1D flat-interface binodal** $(p_{\rm out}^{\rm disc}, \mu_0^{\rm disc})$ on the same staggered finite-volume stencil. Quasi-static 2D bulk diffusion predicts
$$\sigma_{\rm eff}(R) \equiv -(\Delta\phi)^2 \dot{R}\,R^2 \ln(R_{\max}/R) = \pm \Delta\phi\,(r J_r)\,R \ln(R_{\max}/R) \xrightarrow{R\to\infty} \sigma_{\rm ne} > 0$$
for $t^{1/3}$ scaling, vs $\propto R^{-1}\to 0$ for $t^{1/4}$ scaling. We initialize with pre-shifted bulk densities $\delta_{\rm in} = \pm \sigma_{\rm in}/(R\Delta\phi f''(\phi_{\rm in}))$ and $\delta_{\rm out}\ln(R_{\max}/r)/\ln(R_{\max}/R)$, verifying relaxation across $t_{\rm end}/R^2 = 1, 2, 4$.

**Selected converged results at $R=64$ ($\Delta r = 0.25, t_{\rm end} = 2R^2, R_{\max}/R = 4$):**

| Regime | $\sigma_{\rm flux}$ | $\sigma_{\dot{R}}$ | Exact $\sigma_{\rm ne}$ | Rel. err ($\sigma_{\rm flux}$) | `flat` ($\mathrm{std}(rJ_r)/|rJ_r|$) |
|---|---:|---:|---:|---:|---:|
| MB passive | +0.94811 | +0.94885 | +0.94281 | +0.56% | $2.35\times 10^{-4}$ |
| AMB YMP $\lambda=1$ | +0.64238 | +0.63897 | +0.64193 | +0.07% | $4.16\times 10^{-4}$ |
| AMB YMP $\lambda=2$ | +0.34180 | +0.34674 | +0.34370 | -0.55% | $7.26\times 10^{-5}$ |
| AMB+ YMP $\lambda=0,\xi=-1$ | +0.29282 | +0.29572 | +0.28807 | +1.65% | $4.43\times 10^{-4}$ |
| AMB+ YMP $\lambda=0,\xi=-2$ | +0.06642 | +0.06585 | +0.06702 | -0.90% | $6.65\times 10^{-4}$ |
| AMB+ YMP $\lambda=0,\xi=-3$ | +0.01224 | +0.01154 | +0.01368 | -10.6%* | $1.34\times 10^{-2}$ |
| AMB+ YMP $\lambda=2,\xi=-2$ | +0.13725 | +0.13861 | +0.13686 | +0.28% | $1.99\times 10^{-3}$ |
| AMB BM $\lambda=2,\nu=0.5$ | +0.35413 | +0.35596 | +0.35657 | -0.68% | $8.68\times 10^{-5}$ |
| AMB+ BM $\lambda=-1,\nu=0.5,\zeta=1$ (B) | +0.27161 | +0.27403 | +0.26668 | +1.85% | $1.80\times 10^{-3}$ |

*\*Grid convergence at $\lambda=0,\xi=-3, R=24, t_{\rm end}=4R^2$ (`dt_and_dr_check.py`):* $\Delta r = 0.500 \to \sigma_{\rm flux}=+0.00552$ ($\sigma_{\dot R}=+0.00498$, **60% low / $2.5\times$ suppression**), $\Delta r = 0.250 \to +0.01257$ ($+0.01220$), $\Delta r = 0.125 \to +0.01420$ ($+0.01389$, `flat=9.0e-4`), showing quadratic $O(\Delta r^2)$ convergence to the continuum $\sigma_D = +0.01368$ (plus $+3.8\%$ $O(1/R)$ shift at $R=24$). At fine resolution $\Delta r = 0.125$ ($t_{\rm end}=2R^2$, $R=16, 24, 32, 48$), isolated droplets also quantify the continuum $O(1/R)$ finite-interface excess $\sigma_{\rm flux}/\sigma_D - 1 \approx c_r/R$: $c_r = +0.49 \to +0.45$ for passive MB ($+3.05\% \to +0.93\%$), $+1.23 \to +1.17$ for $\lambda=0,\xi=-1$ ($+7.70\% \to +2.45\%$), and $+1.54 \to +1.18$ for $\lambda=0,\xi=-2$ ($+9.60\% \to +2.45\%$, with $\sigma_{\dot R}/\sigma_D = 1.082 \to 1.024$). (The earlier bubble display sign typo in `radial_ostwald_v3.py` has been fixed directly in the script so `sig_Rdot` now prints positive for shrinking bubbles.)

We also confirmed the interior droplet density shift directly (`diag_radial.py`, `radial_ostwald_v3.py`): at $\lambda=0,\xi=-3, R=24$, $\phi(0) = +1.15283$ vs flat $p_2 = 1.11716$ ($\delta_{\rm in} = +0.0357$), matching the $\sigma_B$-controlled prediction $+1.15221$ (not $\sigma_D$, which would predict $+0.00011$).

### 4.2 Full 2D Non-Axisymmetric Elliptical Droplet ($m=2$) Relaxation (`bench_and_quad.py`, `two_drop_followup.py`)
An elliptical droplet ($r_{\rm ell}=\sqrt{(x/(1+\epsilon_0))^2 + (y(1+\epsilon_0))^2}, \epsilon_0=0.12$) in a periodic box $L = 5R$ ($\Delta x = 0.5$, 2/3-dealiased pseudo-spectral ETD2RK) develops genuine alternating 4-lobe circulating currents $\mathbf{J}_{\rm sol} \neq 0$ with $|\mathbf{J}_{\rm sol}| > |\mathbf{J}_{\rm pot}|$ scaling as $R^{-2}$. Bulk diffusion predicts quadrupole decay rate $\gamma_2 = 12 M\sigma_{\rm cw}/(\Delta\phi^2 R^3)$ (up to a finite-box factor $\sim 1.15\text{--}1.20$ at $L=5R$), whereas surface diffusion ($t^{1/4}$) predicts $\gamma_2 \propto R^{-4}$ ($\gamma_2 R^4 = \text{const}$).

| Regime | $R$ | $R_{\rm eff}$ | $\gamma_2$ | $\sigma_{\rm cw,eff}$ | Exact $\sigma_{\rm cw}$ | Ratio | $\gamma_2 R_{\rm eff}^4$ | $|J_{\rm sol}|_{\max}$ | $|J_{\rm pot}|_{\max}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| MB passive | 16 / 24 / 32 | 15.56 / 23.60 / 31.67 | $9.48\text{e-}4 / 2.62\text{e-}4 / 1.03\text{e-}4$ | 1.191 / 1.150 / 1.086 | 0.9428 | 1.26 / 1.22 / 1.15 | 55.6 / 81.4 / 103.2 | $5\text{e-}20$ | $8.8\text{e-}4 / 4.5\text{e-}4 / 4.1\text{e-}4$ |
| AMB YMP $\lambda=2$* | 16 / 24 | 15.63 / 23.66 | — | 0.3917 / 0.4112 | 0.3437 | 1.140 / 1.196 | — | $2\text{e-}20$ | $3.2\text{e-}4 / 2.2\text{e-}4$ |
| AMB+ YMP $\lambda=0,\xi=-2$ | 12 / 16 / 24 / 32 | 11.82 / 15.85 / 23.80 / 31.81 | $3.33\text{e-}3 / 1.38\text{e-}3 / 4.01\text{e-}4 / 1.66\text{e-}4$ | 1.763 / 1.758 / 1.732 / **1.708** | 1.7199 | 1.025 / 1.022 / 1.007 / **0.993** | 65.2 / 87.1 / 128.9 / **169.8** | $5.26\text{e-}4$ ($R=32$) | $4.82\text{e-}4$ ($R=32$) |
| AMB+ YMP $\lambda=2,\xi=-2$* | 16 / 24 | 15.78 / 23.76 | — | 1.1742 / **1.2150** | 1.2421 | 0.945 / **0.978** | — | $4.60\text{e-}4$ ($R=24$) | $4.65\text{e-}4$ ($R=24$) |
| AMB+ YMP $\lambda=0,\xi=-3$ | 12 / 16 / 24 / 32 | 11.82 / 15.84 / 23.78 / 31.80 | $4.25\text{e-}3 / 1.78\text{e-}3 / 5.24\text{e-}4 / 2.19\text{e-}4$ | 2.179 / 2.192 / 2.183 / **2.184** | 2.2325 | 0.976 / 0.982 / 0.978 / **0.978** | 83.2 / 112.0 / 167.6 / **224.2** | $6.85\text{e-}4$ ($R=32$) | $5.82\text{e-}4$ ($R=32$) |

*\*From `two_drop_followup.py` with $t_{\rm rel} = 1.5 R^2/D_{\rm out}$.* Even at $\xi=-3$ ($\sigma_{\rm cw}/\sigma_D = 163$) with $|J_{\rm sol}| > |J_{\rm pot}|$, $\gamma_2$ matches $12\sigma_{\rm cw}/(\Delta\phi^2 R^3)$ within $2.2\%$ while $\gamma_2 R^4$ grows linearly with $R$.

### 4.3 Full 2D Periodic Self-Similar Two-Droplet Ripening: Clean Droplet-2-Excluding Size & Grid Study (`two_drop_convergence.py`)
Two droplets ($R_1 = R$ at $(-L/4,0)$, $R_2 = 1.5 R$ at $(+L/4,0)$) in a periodic box $L = \beta R$ ($\beta \in \{6, 8\}$) evolve in a self-similar geometry. Solving the exact 2D periodic steady-state Laplace equation outside fixed circular disks of radii $1$ and $1.5$ in $[0,\beta)^2$ with Dirichlet conditions $u = 1/R_i$ via the Method of Fundamental Solutions (MFS, $M=48$) yields the exact sharp-interface dimensionless ripening constant $C_{\rm geom} \equiv -\dot{R}_1 R_1^2 (\Delta\phi)^2/(M\sigma_{\rm ne})$:
- **Non-touching box $L = 8R$ (minimum gap $= 1.5R$):** $C_{\rm geom} = 0.23108415$, $c_0 = 0.79097902$ (boundary residual $2.37\times 10^{-12}$). Here $x = 0$ and $x = \pm 4R$ sit strictly in the vapor ($0.5R$ from droplet 2, $1.0R$ from droplet 1), eliminating boundary contact.
- **Narrow-gap box $L = 6R$ (minimum gap $= 0.5R$):** $C_{\rm geom} = 0.43099697$, $c_0 = 0.76853312$ (boundary residual $3.30\times 10^{-8}$). Here droplet 2 ($R_2 = 1.5R$ centered at $+1.5R$) touches $x = 0$ and $x = \pm 3R$ and expands slightly across them ($\phi(0,0) = +0.09\text{--}+0.16$, up to $+0.25$ with uniform background initialization).

**Why $X<0$ in $L=6R$ is contaminated by droplet 2:** Measuring droplet 1's mass over $X<0$ in $L=6R$ includes the growing interface tail of droplet 2 spilling across $x=0$ and $x=-3R$, reducing $-\dot{M}_1$ by $8\%\text{--}25\%$. That contamination makes passive Model B read `0.385–0.396` instead of `0.43100`, and for $\lambda=0,\xi=-2$ artificially cancels the positive $O(1/R)$ finite-interface correction (crossing below $C_{\rm geom}$ to `0.4257` at $R=48$ and `0.4200`, $-2.55\%$, at $R=64$). We therefore measure droplet 1 cleanly via the exact mid-gap strip excluding droplet 2, $x \in [-L/2 + 0.25R,\, -0.25R]$ (i.e. $[-2.75R, -0.25R]$ in $L=6R$ and $[-3.75R, -0.25R]$ in $L=8R$), cross-checked by the instantaneous spectral flux across the strip edges (`norm_fl`), measurement-window halves ($w_1/w_2$), and exact MFS harmonic vapor initialization ($u_{\rm MFS}(x,y)$).

**Why $\Delta x = 1.0$ fails to converge at $\lambda = 0, \xi = -2$:** In 1D 2/3-dealiased pseudo-spectral flat-interface tests (`two_drop_convergence.py --part ref`), $\Delta x = 1.0$ exhibits a binodal shift $|\delta\phi_1|_{\max} = 2.80\times 10^{-3}$ (sub-grid phase span $1.24\times 10^{-3}$), exceeding the Laplace vapor supersaturation $\delta_{\rm out}(R) = 0.0276/R$ ($1.15\text{--}0.58\times 10^{-3}$ for $R = 24\text{--}48$). Refining to $\Delta x = 0.5$ cuts $|\delta\phi_1|_{\max}$ by **$188\times$** to $1.49\times 10^{-5}$ (phase span $7.64\times 10^{-6}$), and $\Delta x = 0.25$ cuts it to $1.83\times 10^{-6}$. Even in the clean non-touching $L=8R$ box, $\Delta x=1.0$ at $\lambda=0,\xi=-2$ drifts non-convergently (`norm_win` $= 0.2191, 0.2524, 0.2559, 0.2828$ at $R = 16, 24, 32, 48$, from $-5.2\%$ to $+22.4\%$, with $|J_{\rm sol}|/|J_{\rm pot}| = 49\text{--}91\times$).

**Primary clean study — non-touching $L = 8R$ box (gap $= 1.5R$, $C_{\rm geom} = 0.23108$, $\Delta x = 0.50$, `two_drop_convergence.json`):**

| Regime ($L=8R, \Delta x=0.50$) | $R$ ($N$) | $-\dot{R}_1 R_1^2$ | $-\dot{R}_1 R_1^3$ | `norm_win` (rel. err vs `0.23108`) | `norm_fl` / `left` | $1/R$ extrap. ($C_\infty$ lin / Rich / quad) |
|---|---:|---:|---:|---:|---:|---|
| MB passive | 16 / 24 / 32 / 48 | 0.05719 / 0.05619 / 0.05569 / 0.05525 | 0.912 / 1.345 / 1.779 / 2.650 | 0.24262 (+4.99%) / 0.23841 (+3.17%) / 0.23627 (+2.24%) / **0.23439 (+1.43%)** | 0.2346 / 0.2339 ($R=48$) | `0.2303` (-0.32%) / `0.2306` (-0.19%) / `0.2314` (+0.15%) |
| MB passive ($\Delta x=0.25$) | 16 (512) | 0.05716 | 0.913 | **0.24253 (+4.95%)** (agrees to 0.04%) | 0.2433 / 0.2410 | — |
| AMB YMP $\lambda=2$ | 16 / 24 / 32 / 48 | 0.02290 / 0.02245 / 0.02229 / 0.02216 | 0.366 / 0.538 / 0.712 / 1.063 | 0.24080 (+4.21%) / 0.23601 (+2.13%) / 0.23436 (+1.42%) / **0.23297 (+0.81%)** | 0.2330 / 0.2350 ($R=48$) | `0.2299` (-0.52%) / `0.2302` (-0.39%) / `0.2310` (-0.05%) |
| AMB+ BM $\lambda=-1,\nu=0.5,\zeta=1$ (B) | 16 / 24 / 32 / 48 | 0.01790 / 0.01734 / 0.01710 / 0.01686 | 0.286 / 0.415 / 0.547 / 0.809 | 0.25147 (+8.82%) / 0.24354 (+5.39%) / 0.24015 (+3.92%) / **0.23681 (+2.48%)** | 0.2369 / 0.2372 ($R=48$) | `0.2301` (-0.44%) / `0.2301` (-0.42%) / `0.2303` (-0.35%) |
| AMB+ YMP $\lambda=0,\xi=-1$ | 16 / 24 / 32 | 0.01900 / 0.01822 / 0.01783 | 0.304 / 0.436 / 0.570 | 0.26058 (+12.77%) / 0.24988 (+8.14%) / **0.24453 (+5.82%)** | 0.2449 / 0.2436 ($R=32$) | `0.2285` (-1.13%) / `0.2285` (-1.13%) / — |
| AMB+ YMP $\lambda=0,\xi=-2$ | 16 / 24 / 32 / 48 | 0.00480 / 0.00451 / 0.00438 / 0.00425 | 0.077 / 0.108 / 0.140 / 0.204 | 0.27464 (+18.85%) / 0.25833 (+11.79%) / 0.25064 (+8.46%) / **0.24337 (+5.32%)** | 0.2436 / 0.2428 ($R=48$) | `0.2284` (-1.18%) / `0.2289` (-0.97%) / `0.2301` (-0.41%) |
| AMB+ YMP $\lambda=0,\xi=-2$ ($\Delta x=0.25$) | 16 (512) | 0.00477 | 0.077 | **0.27347 (+18.34%)** (agrees to 0.43%) | 0.2741 / 0.2747 | — |
| AMB+ YMP $\lambda=2,\xi=-2$ | 16 / 24 / 32 | 0.01014 / 0.00967 / 0.00951 | 0.163 / 0.232 / 0.304 | 0.25658 (+11.03%) / 0.24487 (+5.97%) / **0.24071 (+4.16%)** | 0.2405 / 0.2447 ($R=32$) | `0.2282` (-1.24%) / `0.2282` (-1.24%) / — |

**Corrected narrow-gap $L = 6R$ study — clean mid-gap strip $x \in [-2.75R, -0.25R]$ vs contaminated $X < 0$ ($C_{\rm geom} = 0.43100$, $\Delta x = 0.50$, extended to $R = 64$):**

| Regime ($L=6R$) | $R$ ($N$) | $-\dot{R}_1 R_1^2$ | $-\dot{R}_1 R_1^3$ | Clean `norm_win` ($w_1/w_2$) | Rel. err vs `0.43100` | `norm_fl` | Contaminated `left` ($X<0$) | $\phi(0,0)$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| MB passive | 16 (192) | 0.11382 | 1.811 | 0.48289 (0.4828/0.4830) | +12.04% | 0.4827 | 0.3847 (-10.7%) | +0.128 |
| MB passive | 24 (288) | 0.10939 | 2.616 | 0.46410 (0.4640/0.4642) | +7.68% | 0.4641 | 0.3859 (-10.5%) | +0.118 |
| MB passive | 32 (384) | 0.10727 | 3.424 | 0.45511 (0.4551/0.4552) | +5.59% | 0.4553 | 0.3881 (-10.0%) | +0.113 |
| MB passive | 48 (576) | 0.10528 | 5.046 | 0.44665 (0.4466/0.4467) | +3.63% | 0.4467 | 0.3925 (-8.9%) | +0.098 |
| MB passive | 64 (768) | 0.10429 | 6.666 | **0.44247** (0.4424/0.4425) | **+2.66%** | 0.4425 | 0.3958 (-8.2%) | +0.091 |
| AMB+ $\lambda=0,\xi=-2$ | 16 (192) | 0.01104 | 0.177 | 0.63250 (0.6325/0.6325) | +46.75% | 0.6308 | 0.4758 (+10.4%) | +0.158 |
| AMB+ $\lambda=0,\xi=-2$ ($\Delta x=0.25$) | 16 (384) | 0.01107 | 0.178 | 0.63424 (0.6342/0.6343) | +47.16% | 0.6340 | 0.4726 (+9.7%) | +0.154 |
| AMB+ $\lambda=0,\xi=-2$ | 24 (288) | 0.00958 | 0.230 | 0.54858 (0.5485/0.5486) | +27.28% | 0.5485 | 0.4598 (+6.7%) | +0.140 |
| AMB+ $\lambda=0,\xi=-2$ | 32 (384) | 0.00896 | 0.287 | 0.51321 (0.5131/0.5133) | +19.07% | 0.5134 | 0.4409 (+2.3%) | +0.136 |
| AMB+ $\lambda=0,\xi=-2$ | 48 (576) | 0.00842 | 0.404 | 0.48244 (0.4823/0.4826) | +11.94% | 0.4827 | 0.4257 (-1.2%) | +0.132 |
| AMB+ $\lambda=0,\xi=-2$ | 64 (768) | 0.00817 | 0.523 | **0.46809** (0.4680/0.4682) | **+8.61%** | 0.4682 | 0.4200 (-2.6%) | +0.130 |

*Extrapolations in $L=6R$ ($R\in\{24,32,48,64\}$):* Passive MB gives linear $1/R$ $C_\infty = 0.42939$ ($-0.37\%$), Richardson $(48,64) = 0.42992$ ($-0.25\%$), quadratic $1/R$ $= 0.43078$ ($-0.05\%$); $\lambda=0,\xi=-2$ gives linear $1/R$ $C_\infty = 0.41864$ ($-2.87\%$), Richardson $(48,64) = 0.42503$ ($-1.38\%$), quadratic $1/R$ $= 0.43222$ ($+0.28\%$).

**Physical origin of the positive $O(1/R)$ excess and scope of conclusion:** Across every tested regime in both $L=8R$ and $L=6R$, `norm_win` matches `norm_fl` to $< 0.3\%$, is steady between window halves ($w_1/w_2$ within $0.4\%$), agrees with $\Delta x=0.25$ at $R=16$ to $\le 0.43\%$, and decreases monotonically toward $C_{\rm geom}$ as $O(1/R)$ while $-\dot{R}_1 R_1^3$ grows linearly with $R$ (inconsistent with $R^{-3}$). The amplitude of the positive $O(1/R)$ finite-interface correction grows systematically with the tension contrast $\sigma_{\rm cw}/\sigma_{\rm ne}$ ($c_1/C_{\rm geom} \approx 0.63\text{--}0.84$ for AMB $\lambda=2$/MB, $1.40$ for BM, $1.73$ for $\lambda=2,\xi=-2$, $2.22$ for $\xi=-1$, $3.11$ for $\xi=-2$ in $L=8R$) and is $\sim 3\times$ larger in narrow-gap $L=6R$ than in $L=8R$ for two quantitative reasons: (i) in the two-droplet Gibbs–Thomson difference $\mu(R_1)-\mu(R_2) \propto (R_1^{-1}-R_2^{-1})[1+\ell_2(R_1^{-1}+R_2^{-1})]$, the isolated-droplet $O(1/R^2)$ curvature shift measured at $\Delta r=0.125$ in Sec. 4.1 (amplified when $\sigma_B \gg \sigma_D$ cancels 90% of the leading $O(1/R)$ term) is multiplied by $R_1^{-1}+R_2^{-1}=(5/3)/R$; and (ii) MFS sensitivity to an effective diffusive boundary radius shift $\delta_{\rm eff}$ is $3.9\times$ stronger in $L=6R$ ($d\ln C_{\rm geom}/d(\delta_{\rm eff}/R)=+2.25$) than in $L=8R$ ($+0.58$). Because raw finite-$R$ rates at $\lambda=0,\xi=-2$ remain $+5.32\%$ ($L=8R, R=48$) and $+8.61\%$ ($L=6R, R=64$) above $C_{\rm geom}$, our data establish smooth $O(1/R)$ approach to $C_{\rm geom}$ in the two-droplet PDE rather than raw $<1\%$ convergence at finite $R$ for the highest-contrast case, and do not by themselves establish the asymptotic multi-domain coarsening exponent.

---

## 5. Spinodal Coarsening Diagnostics, Discretization Checks, and Literature Assessment

### 5.1 ETD2RK Time-Step Accuracy (`dt_and_dr_check.py`, $L=128, \Delta x=1.0, t=50\to 250$)
Relative error in $L_S$ between $\Delta t = 0.05$ (reference) and $\Delta t = 0.20 / 0.50 / 1.00$:
- `MB`: $-8.7\times10^{-4} / -4.2\times10^{-3} / -8.0\times10^{-3}$
- `AMB l=2`: $+1.7\times10^{-4} / +6.8\times10^{-4} / +1.7\times10^{-3}$
- `AMB+ l=0,x=-2`: $-3.2\times10^{-5} / +7.8\times10^{-5} / +3.1\times10^{-3}$
- `AMB+ l=0,x=-3`: $+1.4\times10^{-4} / +1.3\times10^{-3} / +2.0\times10^{-3}$
- `AMB+ l=2,x=-2`: $+1.9\times10^{-4} / +1.2\times10^{-3} / +4.6\times10^{-3}$
- `AMB BM l=2,nu=0.5`: $+2.1\times10^{-4} / +9.8\times10^{-4} / +2.7\times10^{-3}$
- `AMB+ BM l=-1,z=1`: $+5.8\times10^{-6} / +2.7\times10^{-4} / -1.8\times10^{-3}$
All 7 models are stable up to $\Delta t = 2.0$, and mass drift across all spinodal runs is $\le 4.2\times 10^{-17}$.

### 5.2 Spectral ($\Delta x=1.0, 0.5$) vs YMP Central-Difference FD ($\Delta x=0.5, \Delta t=0.01$) at $L=128$
From `exact_tables.json` (identical initial condition `seed=7`):

| Run | $t_{\rm end}$ | $dL_C^3/dt$ ($t\in[300,1000]$) | $dL_C^3/dt$ (last 90% / 75% / 50%) | $L_C(938)$ | $L_C(3168)$ | $1/z_{\rm eff}(3168)$ |
|---|---:|---:|---:|---:|---:|---:|
| `cmp_fd_dx05_l0x-2` (YMP FD) | 5000 | 1.798 | 0.696 / 0.493 / 0.340 | 12.10 | 15.19 | **0.110** |
| `cmp_spec_dx05_l0x-2` | 5000 | 1.980 | 0.932 / 0.724 / 0.398 | 12.42 | 16.38 | **0.159** |
| `cmp_spec_dx1_l0x-2` | 5000 | 1.538 | 0.510 / 0.226 / 0.125 | 12.02 | 14.60 | **0.047** |
| `cmp_fd_dx05_l2x0` (YMP FD) | 2007 | 0.672 | 0.622 / 0.592 / 0.659 | 8.96 | — | (0.239 @ 938) |
| `cmp_spec_dx05_l2x0` | 5000 | 0.682 | 0.604 / 0.614 / 0.591 | 9.00 | 12.77 | **0.303** |
| `cmp_spec_dx1_l2x0` | 5000 | 0.697 | 0.476 / 0.500 / 0.562 | 8.78 | 11.76 | **0.343** |

At $\lambda=2,\xi=0$, $1/z_{\rm eff}$ dips briefly to $0.230\text{--}0.239$ around $t\approx 938$ and recovers to $0.303$ (`dx=0.5`) / $0.343$ (`dx=1.0`) by $t\approx 3168$. For $\lambda=0,\xi=-2$, note two important resolution effects: FD at $\Delta x=0.5$ is slower than spectral $\Delta x=0.5$ (`0.696` vs `0.932` on `[500,5000]`), and coarse spectral $\Delta x=1.0$ is even slower (`0.510`, dropping to `0.125` on the last 50%), directly mirroring the $\Delta x=1.0$ spectral binodal/aliasing suppression identified in Sec. 4.3.

### 5.3 Spinodal Coarsening Ensembles and Box-Size Diagnostics ($L=256$ and $L=512$, $\Delta x=1.0$)

In the original single-seed $L=256$ ($\Delta x = 1.0$) runs, `s256_l0x-2_s1` ($\lambda=0,\xi=-2, A_+=0.437, t_{\rm end}=68{,}737$) showed $dL_C^3/dt$ falling continuously across the late window (`0.1115`, `0.0819`, and `0.0637` over the last 90%, 75%, and 50% of the time range), while the single-seed area-matched passive off-critical control `s256_MB_off118_s1` ($\phi_0=-0.118, A_+=0.437, t_{\rm end}=54{,}117$) also collapsed (`0.708`, `0.505`, `0.138` over its last 90%, 75%, and 50%). To separate single-seed finite-size effects from real kinetics, we added multi-seed ensembles at $L=256$ (`s256_MB_off118_s1..4` to $t=30{,}000$; `s256_l0x-2_s1..3` to $t=15{,}000$) and larger-box passive off-critical runs at $L=512$ (`s512_MB_off118_s1..3` to $t=15{,}000$, all with mass drift $\le 4.2\times 10^{-17}$).

**Ensemble summary of $dL_C^3/dt$ (mean $\pm$ SEM across seeds, from `exact_tables.json`):**

| Ensemble ($\Delta x=1.0$) | $L$ | Seeds | $t_{\rm max}$ | $dL_C^3/dt$ $[300,10^3]$ | $dL_C^3/dt$ $[10^3,5\times 10^3]$ | $dL_C^3/dt$ $[5\times 10^3,1.5\times 10^4]$ | $dL_C^3/dt$ $[1.5\times 10^4,3\times 10^4]$ | $L_C(t_{\rm max})$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `s512_MB_sym_s1` ($\phi_0=0$, sym) | 512 | 1 | $10{,}000$ | $1.446$ | $1.624$ | $1.961$ ($[5\text{k},10\text{k}]$) | — | $25.49$ |
| `s512_MB_off118` ($\phi_0=-0.118$) | 512 | 3 | $15{,}000$ | $1.415 \pm 0.047$ | $1.264 \pm 0.040$ | $0.867 \pm 0.057$ | — | $24.72 \pm 0.33$ |
| `s256_MB_off118` ($\phi_0=-0.118$) | 256 | 4 | $30{,}000$ | $1.421 \pm 0.045$ | $1.137 \pm 0.084$ | $1.189 \pm 0.144$ | $0.770 \pm 0.158$ | $31.31 \pm 0.90$ |
| `s256_l0x-2` ($\lambda=0,\xi=-2$) | 256 | 3 | $15{,}000$ | $1.794 \pm 0.029$ | $1.075 \pm 0.111$ | $0.437 \pm 0.156$ | — | $21.98 \pm 1.24$ |

**Single-seed long runs at $L=256$ ($\Delta x = 1.0$, `seed=1`):**

| Run | $\phi_0, (\lambda,\nu,\xi)$ | $t_{\rm end}$ | $L_C(t_{\rm end})$ | $A_+$ | $dL_C^3/dt$ $[300,10^3]$ | $dL_C^3/dt$ (last 90% / 75% / 50%) | `free_pow` $\theta$ (rms, last dec.) |
|---|---|---:|---:|---:|---:|---:|---:|
| `s256_MB_sym_s1` | $0, (0,0,0)$ | $100{,}000$ | 55.99 | 0.500 | 1.343 | 1.763 / 1.934 / 2.181 | 0.362 (0.0223) |
| `s256_MB_off118_s1` | $-0.118, (0,0,0)$ | $54{,}117$ | 33.12 | 0.437 | 1.383 | 0.708 / 0.505 / 0.138 | 0.280 (0.0410) |
| `s256_l0x-1_s1` | $0, (0,0,-1)$ | $39{,}811$ | 38.08 | 0.466 | 1.381 | 1.391 / 1.393 / 1.346 | 0.312 (0.0092) |
| `s256_l0x-2_s1` | $0, (0,0,-2)$ | $68{,}737$ | 23.99 | 0.437 | 1.810 | **0.1115 / 0.0819 / 0.0637** | **0.105** (0.0070) |

Three clear diagnostic conclusions follow — and we explicitly narrow our spinodal claim accordingly:
1. **The passive off-critical $L=256$ late collapse was a finite-size effect, and the area-matched passive rate is smaller than symmetric critical MB:** Across $n=4$ seeds at $L=256$, $dL_C^3/dt$ on $[1.5\times 10^4, 3\times 10^4]$ exhibits wide seed-to-seed scatter ($0.334\text{--}1.066$, mean $0.770 \pm 0.158$) once $L_C \sim 30 \approx L/8$, showing that seed 1's drop to $0.138$ at $t \le 54{,}117$ reflects small-box few-droplet arrest. At $L=512$ ($n=3$, $L/L_C > 20$), `s512_MB_off118` does not collapse, instead transitioning smoothly from $1.415 \pm 0.047$ ($[300,10^3]$) to $0.980 \pm 0.040$ ($[1.5\times 10^3, 1.5\times 10^4]$) and $0.867 \pm 0.057$ ($[5\times 10^3, 1.5\times 10^4]$), with effective exponent $\theta = 0.281$ (`BM_log` $c = +6.56$) on its mean $L_C$ over $[1.5\times 10^3, 1.5\times 10^4]$ — more than $2\times$ slower than the same-box symmetric critical control `s512_MB_sym_s1` ($1.446 \to 1.624 \to 1.961$ on $[5\times 10^3, 10^4]$, $\theta=0.357$). Thus even in pure passive Model B at $A_+ = 0.435$, off-critical breakup produces transient apparent exponents well below $1/3$.
2. **Reproducible post-pinch-off slowing in $\lambda=0,\xi=-2$, but no verified asymptotic plateau:** Across $n=3$ seeds at $L=256$, `s256_l0x-2` starts faster than passive MB ($1.794 \pm 0.029$ vs $1.42$ on $[300,10^3]$, consistent with $\sigma_{\rm cw} = 1.720 > \sigma_{\rm eq} = 0.943$), then drops steeply to $0.437 \pm 0.156$ on $[5\times 10^3, 1.5\times 10^4]$ with ensemble-mean $1/z_{\rm eff}$ falling to $0.138$ at $t \approx 10^4$ (`free_pow` $\theta = 0.202$, well below $1/4$). However, seed-to-seed variance is large (`0.233, 0.334, 0.745`), and in seed 1 extended to $t=68{,}737$, $dL_C^3/dt$ continues declining (`0.1115 -> 0.0819 -> 0.0637`).
3. **Withdrawal of quantitative spinodal-to-droplet prefactor agreement:** Comparing `s256_l0x-2_s1` against symmetric critical MB ($A_+=0.500$, which gave $0.124\text{--}0.131$) was mismatched in morphology; using the $L=512$ area-matched passive control ($0.867 \pm 0.057$ on $[5\times 10^3, 1.5\times 10^4]$) instead gives an indicative rescaled value $0.867 \times (0.01746/0.2357) \approx 0.064 \pm 0.004$. Moreover, neither the $L=512$ passive off-critical runs nor the $L=256$ AMB+ runs have yet reached a stationary $dL_C^3/dt$ plateau, and our grid-convergence study (Sec. 4.3) shows that $\Delta x = 1.0$ already introduces appreciable spectral binodal/aliasing error for $\lambda=0,\xi=-2$ at droplet radii $R \gtrsim 20$. We therefore withdraw the earlier claim that the spinodal slowdown quantitatively matches and is explained by the sharp-interface droplet prediction: establishing the asymptotic late-time spinodal prefactor requires multi-seed ensembles at $L \ge 512$ with $\Delta x \le 0.5$ ($N \ge 1024$) out to $t \gg t^*$, which remains open.

### 5.4 Assessment of Bhowmick & Mohanty (`arXiv:2604.07247v1`)
BM fit $L(t) = L_0 t^{1/3}(1 + c/\ln t)$ with $c > 0$ and attribute this form to Fejős, Szép & Yamamoto (`arXiv:2508.12065v2`, BM ref. [41]) predicting $\lambda(\ell),\nu(\ell),\zeta(\ell) \sim 1/\ln\ell$. Direct inspection of `arXiv:2508.12065v2` confirms it contains **zero** occurrences of "coarsening", "marginal", "1/3", or "1/4" (only two qualitative introduction sentences citing Tjhung et al. 2018 for Ostwald ripening, plus the bibliography entry, with no coarsening-law or sharp-interface analysis) and studies only critical-point MSR-FRG fixed points ($r=0, D>0$). Physically, critical-point marginality at $r=0, D>0$ does not govern deterministic zero-temperature ($D=0, r=-1$) sharp-interface Ostwald ripening, where $\phi = O(1)$ and $\lambda,\nu,\zeta$ enter directly as $O(1)$ parameters in $\sigma_{\rm ne}$. Whether any weak subleading $O(1/\ln t)$ correction arises in multi-droplet 2D coarsening from screening/area-fraction effects remains open.

---

## 6. Reproducibility & Files

All files in this folder are self-contained:
- `reproduce_summary.py` (~3 s): recomputes all exact binodals, tensions, $\sigma_B/\sigma_D = e^{|\xi|\Delta\phi}$ checks, 2D Helmholtz check, exact MFS two-droplet constant $C_{\rm geom}$, and all single-run and ensemble CSV coarsening analyses into `exact_tables.json`.
  ```bash
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 reproduce_summary.py
  ```
- `sharp_interface.py`: 1D binodal, pseudodensity, and sharp-interface tension solver.
- `amb2d_solver.py`: 2D pseudo-spectral ETD2RK (2/3-dealiased) + YMP central-difference FD solver + exact Helmholtz decomposition.
- `radial_ostwald_v3.py`: axisymmetric 2D radial Ostwald verification with exact discrete binodal BC.
- `dt_and_dr_check.py`: $\Delta r$ convergence at $\xi=-3$ and $\Delta t$ ETD2RK stability/accuracy checks.
- `kink_fd_error.py`: Helmholtz decomposition & FD-vs-spectral current comparison on circles/ellipses.
- `bench_and_quad.py`: FFT benchmark and elliptical ($m=2$) droplet relaxation.
- `two_drop_convergence.py`, `two_drop_convergence.json`: MFS exact sharp-interface 2D Laplace references ($L=6R$ and $L=8R$), 1D spectral grid-phase binodal sensitivity test, and clean droplet-2-excluding two-droplet size ($R=16\text{--}48$ in non-touching $L=8R$, $R=16\text{--}64$ in $L=6R$ mid-gap window $x\in[-2.75R,-0.25R]$) and grid-spacing ($\Delta x = 1.0, 0.5, 0.25$) convergence study with $1/R$ extrapolations.
- `two_drop_scaling.py`, `two_drop_followup.py`: earlier $\Delta x=1.0$ two-droplet scans (superseded by `two_drop_convergence.py`, which excludes droplet 2 cleanly) and clean quadrupole $m=2$ relaxation.
- `spinodal_runner.py`, `analyze_coarsening.py`, `data/*.csv`, `triage_notes.md`: spinodal runs (including $L=256$ and $L=512$ ensembles), model comparisons, and literature search log.

## 7. References (All Opened Directly)

1. E. Tjhung, C. Nardini, and M. E. Cates, *Cluster Phases and Bubbly Phase Separation in Active Fluids: Reversal of the Ostwald Process*, Phys. Rev. X **8**, 031080 (2018) [`arXiv:1801.07687`, full LaTeX source and PDF opened, Secs. I–III, Eqs. (5)–(6), (12)–(13), (20)–(22), App. D].
2. M. E. Cates and C. Nardini, *Active phase separation: new phenomenology from non-equilibrium physics*, Rep. Prog. Phys. **88**, 056601 (2025) [`arXiv:2412.02854`, full HTML opened, Secs. II.5–II.8].
3. P. K. Yadav, S. Mishra, and S. Puri, *Coarsening Kinetics in Active Model B+: Macroscale and Microscale Phase Separation*, Phys. Rev. E **112**, 035412 (2025) [`arXiv:2506.14548v2`, full HTML opened].
4. A. Bhowmick and P. K. Mohanty, *Critical scaling and supercritical coarsening in Active Model B+*, Phys. Rev. E **114**, 024134 (2026) [`arXiv:2604.07247v1`, full HTML opened].
5. G. Fejős, Z. Szép, and N. Yamamoto, *Scaling Behaviors in Active Model B+ via the Functional Renormalization Group*, Phys. Rev. E **113**, 014130 (2026) [`arXiv:2508.12065v2`, full HTML opened].
6. S. Dikshit, S. Pattanayak, S. Mishra, and S. Puri, *Domain growth kinetics of active model B with thermal fluctuations*, `arXiv:2402.18977v1` (2024; opened setup/abstract/discussion).
7. S. Pattanayak, S. Mishra, and S. Puri, *Ordering kinetics in the active model B*, Phys. Rev. E **104**, 014606 (2021) [`arXiv:2101.10626`, abstract opened].
8. A. Bhowmick and P. K. Mohanty, *Active model B+ from run-and-tumble particles on a triangular lattice*, `arXiv:2611.08296v1` (2026, abstract opened).
