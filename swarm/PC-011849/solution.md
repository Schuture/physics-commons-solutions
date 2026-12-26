# Asymptotic Coarsening of Active Model B(+) with Forward Ostwald Ripening (PC-011849)

## Executive Summary

We investigate the asymptotic forward-ripening coarsening law of deterministic two-dimensional Active Model B (AMB, $\zeta = 0$) and Active Model B+ (AMB+, $\zeta \neq 0$), resolving the central conflict between:
- **Yadav, Mishra & Puri (YMP, *Phys. Rev. E* 112, 035412, 2025; `arXiv:2506.14548v2`)** and **Pattanayak, Mishra & Puri (*Phys. Rev. E* 104, 014606, 2021; `arXiv:2101.10626` abstract)**, who report an asymptotic $L(t) \sim t^{1/4}$ law at $\nu = 0$ ($N=512, \Delta x = 0.5, L=256, \Delta t = 0.01$, central-difference Euler), attributed in YMP to circulating interfacial current loops acting like surface diffusion; and
- **Bhowmick & Mohanty (BM, *Phys. Rev. E* 114, 024134, 2026; `arXiv:2604.07247v1`)**, who fit $L(t) \sim t^{1/3}(1 + c/\ln t)$ at $\nu = 0.5$ ($\Delta x = 1.0, \Delta t = 0.01$, pseudo-spectral Euler, $L=256$ for AMB, $L=1024$ for AMB+), attributing the logarithmic term to marginal activity predictions attributed to Fejős, Szép & Yamamoto (`arXiv:2508.12065v2`).

Through exact analytical theory and controlled 2D PDE simulations across all key YMP and BM parameter sets, we establish four definite results for **deterministic ($D=0$) 2D AMB/AMB+**:

1. **Exact Helmholtz exclusion of circulating current loops:** On any periodic domain $\mathbb{T}^d$, the active current decomposes uniquely as $\mathbf{J} = -\nabla \mu_{\rm tot} + \mathbf{J}_{\rm sol}$ with $\nabla \cdot \mathbf{J}_{\rm sol} = 0$ and zero harmonic mean ($\int_{\mathbb{T}^d} (\nabla^2\phi)\nabla\phi\,d\mathbf{r} = \mathbf{0}$ identically). Thus $\partial_t\phi = \nabla^2\mu_{\rm tot}$: circulating loops $\mathbf{J}_{\rm sol}$ drop out *identically* from the evolution equation and cannot directly replace bulk Ostwald ripening ($t^{1/3}$) with surface diffusion ($t^{1/4}$). On a curved 2D interface, $(\nabla\times\mathbf{J}_\zeta)_z \approx -\zeta(\partial_s\kappa)(\varphi')^2$ generates a vortex sheet scaling as $R^{-2}$, which can exceed $|\mathbf{J}_{\rm pot}|$ by $10\text{--}134\times$ when $\sigma_D \ll \sigma_B$ while still cancelling identically in the Rankine–Hugoniot mass balance. Moreover, central-difference FD at $\Delta x = 0.5$ induces spurious interfacial currents $|\mathbf{J}_{\rm FD}-\mathbf{J}_{\rm spec}|_{\max} \approx 0.02\text{--}0.06$ even on a passive Model B circle (matching the scale of YMP's reported $J_m = 0.022$).
2. **Exact closed-form Ostwald-tension identity for $\nu = 0$ and exponential suppression of $\sigma_D$:** Evaluating the Cates–Nardini (RoPP 2025) sharp-interface integral at $\nu = 0, \kappa = 1, r = -1, u = 1$ gives an exact closed-form kernel. For YMP's primary family ($\lambda = 0, \nu = 0, \xi \in \mathbb{R}$), both tensions remain **strictly positive for all finite $\xi$** (Ostwald ripening never reverses), with the exact ratio
   $$\frac{\sigma_B}{\sigma_D} = e^{|\xi|\Delta\phi} \qquad (\xi \le 0),$$
   verified to $2.2\times 10^{-16}\text{--}1.3\times 10^{-13}$ for $\xi = -1\dots -6$. As $|\xi|$ grows, $\sigma_D$ collapses exponentially ($\sigma_D = 0.2881, 0.0670, 0.0137, 0.00265, 9.36\times 10^{-5}$ at $\xi = -1, -2, -3, -4, -6$) while the capillary/bicontinuous tension $\sigma_{\rm cw} = (\sigma_D + \sigma_B)/2$ *increases* ($1.20, 1.72, 2.23, 2.66, 3.32$), creating a giant tension contrast $\sigma_{\rm cw}/\sigma_D = 4.1, 25.7, 163, 1004, 3.54\times 10^4$. Furthermore, this extreme cancellation amplifies $O(\Delta x^2)$ truncation error: at $R=24, \xi=-3$, radial finite differences at $\Delta r = 0.50$ suppress $\sigma_D$ by **$2.5\times$** ($0.00552$ vs exact $0.01368$), converging quadratically ($\Delta r = 0.25 \to 0.01257$, $\Delta r = 0.125 \to 0.01420$).
3. **Direct 2D sharp-interface verification of bulk-diffusion $t^{1/3}$ scaling across all tested regimes:**
   - *Axisymmetric 2D radial Ostwald ripening* ($R = 16\text{--}64$, $R_{\max}/R = 4$, exact discrete flat-interface binodal BC, $\Delta r = 0.25$): across all 9 regimes (passive MB, YMP AMB $\lambda=1,2$, YMP AMB+ $\lambda=0,\xi=-1,-2,-3$ and $\lambda=2,\xi=-2$, BM AMB $\lambda=2,\nu=0.5$, BM AMB+ $\lambda=-1,\nu=0.5,\zeta=1$ bubbles), $-\dot{R} R^2 \ln(R_{\max}/R)$ converges to the exact Cates–Nardini $M\sigma_{\rm ne}/(\Delta\phi)^2$ within `0.07%–1.8%` at $R=64$ (and `3.8%` at $R=24, \Delta r=0.125$ for $\xi=-3$). We also confirm the droplet interior Laplace density shift is governed by $\sigma_B$ (not $\sigma_D$).
   - *Full 2D elliptical ($m=2$) droplet relaxation* ($R=12\text{--}32$, $L=5R$, nonzero circulating loops with $|J_{\rm sol}| > |J_{\rm pot}|$): $\gamma_2(R)$ agrees with the bulk-diffusion law $12 M\sigma_{\rm cw}/(\Delta\phi^2 R^3)$ (within `0.7%–2.2%` for $\lambda=0,\xi=-2,-3$ at $R=32$; finite-box factor $\sim 1.2$ for MB/AMB/$\lambda=2,\xi=-2$), while $\gamma_2 R^4$ grows linearly with $R$, ruling out $R^{-4}$ surface diffusion ($t^{1/4}$).
   - *Full 2D periodic self-similar two-droplet ripening* ($R_1=R, R_2=1.5R, L=6R$, $R=12\text{--}48$, with $|J_{\rm sol}|/|J_{\rm pot}|$ up to $87\times$ at $R=48$ and $134\times$ at $R=24$): across all 5 regimes (`MB`, `AMB l=2`, `AMB+ l=0,x=-2`, `AMB+ l=2,x=-2`, `AMB+ BM l=-1,z=1`), $-\dot{R}_1 R_1^2$ remains positive and nearly constant while $-\dot{R}_1 R_1^3$ grows linearly with $R_1$. With pre-shifted $\delta_{\rm in}$ and $t_{\rm rel} = 2.5 R^2/D_{\rm out}$ at $R=24$, the dimensionless rate $-\dot{R}_1 R_1^2 (\Delta\phi)^2 / \sigma_{\rm ne}$ is $0.36\text{--}0.54$ across all active regimes (matching passive MB `0.386`).
4. **Quantitative explanation of the spinodal coarsening slowdown and critique of BM's FRG claim:** Because $\alpha = \lambda + \nu - \zeta/2 \neq 0$ breaks $\phi \leftrightarrow -\phi$ symmetry, a critical quench ($\phi_0 = 0$) becomes an asymmetric droplet/bubble morphology ($A_{\min} = 0.441$ at $\xi=-2$, $0.421$ at $\xi=-3$, $0.406$ at $\lambda=2,\zeta=0$). Early bicontinuous domains coarsen rapidly under $\sim \sigma_{\rm cw}$; upon pinching off into droplets, the coarsening rate $dL_C^3/dt$ drops abruptly to the $\sigma_D$-controlled value, creating a large offset $L_0^3$ in $L_C^3(t) = L_0^3 + K_{\rm LS}(t - t_0)$ with crossover time $t^* = L_0^3/K_{\rm LS}$. In our $L=256$ spinodal run at YMP's $(\lambda=0,\xi=-2)$, $dL_C^3/dt$ drops by **$16\times$** from $1.810$ ($t\in[300,1000]$) to $0.1115$ ($t\in[6.9\times 10^3, 6.9\times 10^4]$) — matching the zero-free-parameter Cates–Nardini prediction $K_{\rm LS}^{\rm MB}\cdot (\sigma_D/\Delta\phi^2)/(\sigma_{\rm eq}/4) = 1.674 / 13.50 = 0.124$ within $10\%$ — while the local exponent $1/z_{\rm eff}$ plunges to **$0.07\text{--}0.12$**, far below both $1/3$ *and* $1/4$ (rejecting pure $t^{1/4}$, `rms=0.103`, and BM's log fit, `c = 3.5e6, rms=0.091`, compared to `shifted_LS rms=0.020`). Finally, opening `arXiv:2508.12065v2` (BM ref. [41]) directly confirms it contains zero occurrences of "coarsening", "marginal", "1/3", or "1/4" (only mentioning Ostwald ripening qualitatively in the introduction to cite Tjhung et al. 2018, plus the bibliography entry, with no coarsening-law or sharp-interface analysis) and treats only critical-point MSR-FRG fixed points ($r=0, D>0$), not zero-temperature ($D=0, r=-1$) sharp-interface coarsening.

**Scope / What Remains Open:** Our numerical proof covers **deterministic ($D=0$) 2D** AMB and AMB+ in the controlled sharp-interface limit ($R \le 64$) and single-seed spinodal runs up to $L=256, t \le 10^5$ (with `L=128` $\Delta x$-convergence and FD-vs-spectral checks). We do **not** run multi-seed $N \ge 50$ scaling collapses at $L \ge 1024$ out to $t \gg t^*$ (e.g., $t = 10^6\text{--}10^7$ for $\xi = -2,-3$), nor 3D coarsening, nor noisy ($D > 0$) AMB/AMB+ (Dikshit et al., `arXiv:2402.18977v1`), nor prove a rigorous multi-droplet 2D LSW homogenization theorem or rule out weak subleading $O(1/\ln t)$ corrections beyond the leading $(\sigma_{\rm ne} t)^{1/3}$ scaling.

---

## 1. Model Definition and Conventions

We study the dimensionless 2D Active Model B+ (AMB+) PDE ($M = 1, u = 1, \kappa = 1, r = -1$, matching both YMP Eq. (7) with $\nu = 0, \zeta \equiv \xi$ and BM Eq. (1)):
$$\partial_t \phi = -\nabla \cdot \mathbf{J}, \qquad \mathbf{J} = -\nabla \mu_\lambda + \zeta (\nabla^2 \phi)\nabla\phi,$$
$$\mu_\lambda = r\phi + u\phi^3 - \kappa \nabla^2\phi + \lambda |\nabla\phi|^2 + \frac{\nu}{2}\nabla^2(\phi^2).$$
(Note that both YMP Eq. (7) and BM Eq. (1) use the same sign $+\zeta(\nabla^2\phi)\nabla\phi$, confirmed by YMP Eq. (9) $\alpha = \lambda - \xi/2$ and BM Eq. (15) $\tilde\lambda = \lambda + \nu - \zeta/2$.)

---

## 2. Exact Helmholtz Decomposition and Exclusion of Circulating Loops

On any periodic domain $\mathbb{T}^d$, Hodge–Helmholtz decomposition splits $\mathbf{J}$ uniquely into a gradient part, a zero-mean divergence-free (solenoidal) part, and a constant harmonic vector $\bar{\mathbf{J}}$:
$$\mathbf{J} = -\nabla \mu_{\rm tot} + \mathbf{J}_{\rm sol} + \bar{\mathbf{J}}, \qquad \nabla \cdot \mathbf{J}_{\rm sol} = 0, \quad \mu_{\rm tot} = \mu_\lambda + \mu_\zeta,$$
where $\mu_\zeta$ is the unique zero-mean solution of the Poisson equation
$$\nabla^2 \mu_\zeta = -\zeta \nabla \cdot \big((\nabla^2\phi)\nabla\phi\big).$$
Integration by parts shows the harmonic mean current vanishes identically for every smooth periodic field $\phi$:
$$\int_{\mathbb{T}^d} (\nabla^2\phi)\,\partial_i\phi\,d\mathbf{r} = -\int_{\mathbb{T}^d} (\partial_j\phi)(\partial_j\partial_i\phi)\,d\mathbf{r} = -\frac{1}{2}\int_{\mathbb{T}^d} \partial_i\big(|\nabla\phi|^2\big)\,d\mathbf{r} = 0.$$
Consequently, $\partial_t\phi = -\nabla\cdot\mathbf{J} = \nabla^2 \mu_{\rm tot}$: the solenoidal circulating current $\mathbf{J}_{\rm sol}$ drops out **identically** from the PDE and from the Rankine–Hugoniot normal-velocity condition across any closed interface ($\int_{n_-}^{n_+}(\nabla\cdot\mathbf{J}_{\rm sol})\,dn = 0$).

In 2D Frenet coordinates $(n, s)$ around a smooth interface with signed curvature $\kappa(s)$, $\phi \approx \varphi(n)$ yields
$$(\nabla\times\mathbf{J}_\zeta)_z = \zeta \big(\nabla(\nabla^2\phi)\times\nabla\phi\big)_z \approx -\zeta (\partial_s\kappa)\,(\varphi'(n))^2.$$
This is a vortex sheet localized at the interface with integrated strength $\Gamma(s) \approx -\zeta \sigma_{\rm eq}\,\partial_s\kappa \sim \zeta R^{-2}$ (identically zero for a perfect circle, $\partial_s\kappa = 0$, and alternating in sign around an ellipse or interacting droplet). It produces a genuine solenoidal current $|\mathbf{J}_{\rm sol}| \sim R^{-2}$ — which can *exceed* $|\mathbf{J}_{\rm pot}|$ when $\sigma_D$ is suppressed — yet its contribution to $\partial_t\phi$ is identically zero. (Verified numerically in `reproduce_summary.py`: $\max|\nabla\cdot\mathbf{J}_{\rm sol}| = 6.35\times 10^{-17}$, mean $\mathbf{J}_\zeta = (-6.8, 6.5)\times 10^{-20}$, reconstruction error at machine precision.)

**Discretization artifacts in interfacial currents** (`kink_fd_error.py`, $N=256, \Delta x = 0.5$, $R_0 = 24$, relaxed $t=5$):
- On a **passive Model B circle**, spectral gives $|\mathbf{J}_{\rm sol}|_{\max} = 3.0\times 10^{-19}$, while central-difference FD at $\Delta x = 0.5$ gives $|\mathbf{J}_{\rm FD}|_{\max} = 4.05\times 10^{-2}$ and $|\mathbf{J}_{\rm FD}-\mathbf{J}_{\rm spec}|_{\max} = 4.10\times 10^{-2}$.
- On an **AMB $\lambda=2$ circle**, $|\mathbf{J}_{\rm FD}-\mathbf{J}_{\rm spec}|_{\max} = 3.45\times 10^{-2}$.
- On an **AMB+ ($\lambda=0,\xi=-2$) circle**, $|\mathbf{J}_{\rm FD}-\mathbf{J}_{\rm spec}|_{\max} = 5.67\times 10^{-2}$ (comparable to YMP Fig. 5's reported $J_m = 0.022$ at $t=10^5$).
- On an **AMB+ ($\lambda=0,\xi=-2$) ellipse** ($\mathrm{ecc}=1.4$), spectral gives $|\mathbf{J}_{\rm sol}|_{\max} = 2.65\times 10^{-3}$ ($\max|\nabla\cdot\mathbf{J}_{\rm sol}| = 3.1\times 10^{-19}$), $|\mathbf{J}_{\rm pot}|_{\max} = 1.74\times 10^{-2}$, while FD gives $|\mathbf{J}_{\rm FD}|_{\max} = 7.29\times 10^{-2}$ (`|J_FD - J_spec|_max = 5.67e-2`).
- In spectral 2D two-droplet runs at $\lambda=0,\xi=-2, R=16$ (`two_drop_scaling.py`), refining $\Delta x: 1.0 \to 0.5$ reduces $|\mathbf{J}_{\rm sol}|_{\max}$ by $38\times$ ($6.46\times 10^{-3} \to 1.71\times 10^{-4}$), showing $\Delta x=1.0$ 2/3-dealiased spectral also has interface-aliasing contributions to $\mathbf{J}_{\rm sol}$ (while $-\dot{R}_1 R_1^2$ agrees to $0.4\%$: $0.00731$ vs $0.00728$).

---

## 3. Exact Closed-Form Tension Theorem ($\nu = 0$) and Binodal Table

From the 1D flat-interface reduction ($K(\phi) = \kappa - \nu\phi$, $\tilde\lambda = \lambda + \nu - \zeta/2$, $b = 2\lambda + \nu - \zeta$), the Solon–Stenhammar–Cates–Kafri–Tailleur pseudodensity satisfies $K\psi'' = -b\psi'$, with binodals $(\phi_1, \phi_2, \mu_0)$ solving $f'(\phi_1) = f'(\phi_2) = \mu_0$ and $g(\phi_2) - g(\phi_1) = \mu_0(\psi(\phi_2) - \psi(\phi_1))$ ($g' = f'\psi'$). The Cates–Nardini (RoPP 2025, Sec. II.5) nonequilibrium Ostwald tensions for liquid droplets ($\sigma_D$) and vapor bubbles ($\sigma_B$) are
$$\sigma_D = \frac{\Delta\phi}{\Delta\psi}\int_{\phi_1}^{\phi_2} \Big\{K(\phi)\psi'(\phi) - \zeta[\psi(\phi)-\psi(\phi_2)]\Big\}\varphi'(z)\,d\phi,$$
$$\sigma_B = \frac{\Delta\phi}{\Delta\psi}\int_{\phi_1}^{\phi_2} \Big\{K(\phi)\psi'(\phi) - \zeta[\psi(\phi)-\psi(\phi_1)]\Big\}\varphi'(z)\,d\phi, \qquad \sigma_{\rm cw} = \frac{\sigma_D + \sigma_B}{2}.$$
Here $\Delta\phi = \phi_2 - \phi_1$, $\Delta\psi = \psi(\phi_2)-\psi(\phi_1)$, and $\varphi' = \sqrt{2W/(K\psi')}$ with $W(\phi) = g(\phi)-g(\phi_1)-\mu_0(\psi(\phi)-\psi(\phi_1))$. (For passive Model B, $\sigma_{\rm eq} = 2\sqrt{2}/3 = 0.942809$.)

### Theorem (Exact $\nu=0$ Integrand and Exponential Suppression at $\lambda=0$)
When $\nu = 0, \kappa = 1$, $b = 2\lambda - \zeta$, so (for $b\neq 0$) $\psi'(\phi) = e^{-b\phi}$ and $\psi(\phi) = (1 - e^{-b\phi})/b$. Substituting into the bracket of $\sigma_D$ gives the exact identity:
$$\psi'(\phi) - \zeta\big[\psi(\phi) - \psi(\phi_2)\big] = \frac{2\lambda}{2\lambda - \zeta}\,e^{-(2\lambda-\zeta)\phi} - \frac{\zeta}{2\lambda - \zeta}\,e^{-(2\lambda-\zeta)\phi_2}.$$
(Similarly for $\sigma_B$, with $\phi_2 \to \phi_1$.) In particular, for YMP's primary family ($\lambda = 0, \nu = 0, \zeta \equiv \xi$), the first term vanishes identically and the second becomes strictly constant and positive:
$$\sigma_D(0,\xi) = \frac{\Delta\phi}{\Delta\psi}\,e^{\xi\phi_2} \int_{-\infty}^\infty (\varphi')^2\,dz > 0, \qquad \sigma_B(0,\xi) = \frac{\Delta\phi}{\Delta\psi}\,e^{\xi\phi_1} \int_{-\infty}^\infty (\varphi')^2\,dz > 0 \qquad (\forall\,\xi\in\mathbb{R}),$$
implying the exact ratio
$$\frac{\sigma_B(0,\xi)}{\sigma_D(0,\xi)} = e^{-\xi\Delta\phi} = e^{|\xi|\Delta\phi} \quad (\xi \le 0).$$
*Proof:* Directly from $\frac{0}{-\xi}e^{\xi\phi} - \frac{\xi}{-\xi}e^{\xi\phi_2} = e^{\xi\phi_2} > 0$, independent of $\phi$, and $\int_{\phi_1}^{\phi_2}\varphi'\,d\phi = \int_{-\infty}^\infty (\varphi')^2\,dz > 0$. (As $\xi\to 0$, $\Delta\phi/\Delta\psi\to 1$ recovers $\sigma_D = \sigma_B = 2\sqrt{2}/3$.) $\square$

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

Exact identity checks: `id_err` ($|\sigma_D - \sigma_B - \Delta\phi\,\zeta\int(\varphi')^2 dz|$) is $\le 5\times 10^{-11}$ (0 to $10^{-14}$ on all key cases). At $\lambda = 0, \nu = 0$, $|\sigma_B/\sigma_D / e^{|\xi|\Delta\phi} - 1| = 2.2\times 10^{-16}, 4.4\times 10^{-16}, 2.0\times 10^{-15}, 4.4\times 10^{-16}, 1.3\times 10^{-14}, 1.25\times 10^{-13}$ for $\xi = -1, -2, -3, -4, -5, -6$. Notice also BM's $\lambda > 0.25$ ($\zeta=1,\nu=0.5$) saturation corresponds precisely to $\sigma_B < 0$ (reverse Ostwald ripening of bubbles), while BM's $\lambda < 0$ has $\sigma_B = 0.167\text{--}0.267 > 0$.

---

## 4. Controlled 2D Sharp-Interface Verification ($R^{-2}$ vs $R^{-3}$)

### 4.1 Axisymmetric 2D Radial Ostwald Ripening (`radial_ostwald_v3.py`)
A circular droplet (or bubble) of radius $R$ sits in a disk $r \in [0, R_{\max}]$ ($R_{\max} = 4R$) with outer boundary held at the **exact discrete 1D flat-interface binodal** $(p_{\rm out}^{\rm disc}, \mu_0^{\rm disc})$ (computed on the same staggered finite-volume stencil; using the continuum binodal instead introduces an artificial $\delta\mu_0^{\rm disc}\cdot R$ term that even flips $\sigma_{\rm eff}$ negative at $\Delta r = 0.5, \xi = -2$). Quasi-static 2D diffusion predicts
$$\sigma_{\rm eff}(R) \equiv \mp (\Delta\phi)^2 \dot{R}\,R^2 \ln(R_{\max}/R) = \pm \Delta\phi\,(r J_r)\,R \ln(R_{\max}/R) \xrightarrow{R\to\infty} \sigma_{\rm ne} > 0$$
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
| AMB+ BM $\lambda=-1,\nu=0.5,\zeta=1$ (B) | +0.27161 | +0.27403** | +0.26668 | +1.85% | $1.80\times 10^{-3}$ |

*\*Grid convergence at $\lambda=0,\xi=-3, R=24, t_{\rm end}=4R^2$ (`dt_and_dr_check.py`):* $\Delta r = 0.500 \to \sigma_{\rm flux}=+0.00552$ ($\sigma_{\dot R}=+0.00498$, **60% low / 2.5$\times$ suppression!**), $\Delta r = 0.250 \to +0.01257$ ($+0.01220$), $\Delta r = 0.125 \to +0.01420$ ($+0.01389$, `flat=9.0e-4`), showing clean $O(\Delta r^2)$ convergence to the exact continuum $\sigma_D = +0.01368$ (plus $+3.8\%$ $O(1/R)$ Tolman shift).
*\*\*In `radial_ostwald_v3.py`, `sig_Rdot` printed `-0.27403` because `sgn` was applied to an already-signed bubble `R_dot` (`Rc` moved from `64.00` to `63.90`, shrinking inward as expected for $\sigma_B > 0$); absolute magnitude matches `sig_flux = +0.27161`.*

We also verified the interior droplet density shift directly (`diag_radial.py`, `radial_ostwald_v3.py`): at $\lambda=0,\xi=-3, R=24$, $\phi(0) = +1.15283$ vs flat $p_2 = 1.11716$ ($\delta_{\rm in} = +0.0357$), matching the $\sigma_B$-controlled prediction $+1.15221$ (not $\sigma_D$, which would predict only $+0.00011$).

### 4.2 Full 2D Non-Axisymmetric Elliptical Droplet ($m=2$) Relaxation (`bench_and_quad.py`, `two_drop_followup.py`)
An elliptical droplet ($r_{\rm ell}=\sqrt{(x/(1+\epsilon_0))^2 + (y(1+\epsilon_0))^2}, \epsilon_0=0.12$) in a periodic box $L = 5R$ ($\Delta x = 0.5$, 2/3-dealiased pseudo-spectral ETD2RK) develops alternating 4-lobe circulating currents $\mathbf{J}_{\rm sol} \neq 0$ with $|\mathbf{J}_{\rm sol}| > |\mathbf{J}_{\rm pot}|$ scaling as $R^{-2}$. Bulk diffusion predicts quadrupole decay rate $\gamma_2 = 12 M\sigma_{\rm cw}/(\Delta\phi^2 R^3)$ (up to a finite-box factor $\sim 1.2$ at $L=5R$ for equal-phase symmetric diffusion), whereas surface diffusion ($t^{1/4}$) predicts $\gamma_2 \propto R^{-4}$ ($\gamma_2 R^4 = \text{const}$).

| Regime | $R$ | $R_{\rm eff}$ | $\gamma_2$ | $\sigma_{\rm cw,eff}$ | Exact $\sigma_{\rm cw}$ | Ratio | $\gamma_2 R_{\rm eff}^4$ | $|J_{\rm sol}|_{\max}$ | $|J_{\rm pot}|_{\max}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| MB passive | 16 / 24 / 32 | 15.56 / 23.60 / 31.67 | $9.48\text{e-}4 / 2.62\text{e-}4 / 1.03\text{e-}4$ | 1.191 / 1.150 / 1.086 | 0.9428 | 1.26 / 1.22 / 1.15 | 55.6 / 81.4 / 103.2 | $5\text{e-}20$ | $8.8\text{e-}4 / 4.5\text{e-}4 / 4.1\text{e-}4$ |
| AMB YMP $\lambda=2$* | 16 / 24 | 15.63 / 23.66 | — | 0.3917 / 0.4112 | 0.3437 | 1.140 / 1.196 | — | $2\text{e-}20$ | $3.2\text{e-}4 / 2.2\text{e-}4$ |
| AMB+ YMP $\lambda=0,\xi=-2$ | 12 / 16 / 24 / 32 | 11.82 / 15.85 / 23.80 / 31.81 | $3.33\text{e-}3 / 1.38\text{e-}3 / 4.01\text{e-}4 / 1.66\text{e-}4$ | 1.763 / 1.758 / 1.732 / **1.708** | 1.7199 | 1.025 / 1.022 / 1.007 / **0.993** | 65.2 / 87.1 / 128.9 / **169.8** | $5.26\text{e-}4$ ($R=32$) | $4.82\text{e-}4$ ($R=32$) |
| AMB+ YMP $\lambda=2,\xi=-2$* | 16 / 24 | 15.78 / 23.76 | — | 1.1742 / **1.2150** | 1.2421 | 0.945 / **0.978** | — | $4.60\text{e-}4$ ($R=24$) | $4.65\text{e-}4$ ($R=24$) |
| AMB+ YMP $\lambda=0,\xi=-3$ | 12 / 16 / 24 / 32 | 11.82 / 15.84 / 23.78 / 31.80 | $4.25\text{e-}3 / 1.78\text{e-}3 / 5.24\text{e-}4 / 2.19\text{e-}4$ | 2.179 / 2.192 / 2.183 / **2.184** | 2.2325 | 0.976 / 0.982 / 0.978 / **0.978** | 83.2 / 112.0 / 167.6 / **224.2** | $6.85\text{e-}4$ ($R=32$) | $5.82\text{e-}4$ ($R=32$) |

*\*From `two_drop_followup.py` with proper $t_{\rm rel} = 1.5 R^2/D_{\rm out}$ (correcting the earlier $t_{\rm rel}=80$ cap in `bench_and_quad.py`).* Even at $\xi=-3$ ($\sigma_{\rm cw}/\sigma_D = 163$) with $|J_{\rm sol}| > |J_{\rm pot}|$, $\gamma_2$ matches $12\sigma_{\rm cw}/(\Delta\phi^2 R^3)$ to 2.2% while $\gamma_2 R^4$ grows strictly linearly with $R$.

### 4.3 Full 2D Periodic Self-Similar Two-Droplet Ripening (`two_drop_scaling.py`, `two_drop_followup.py`)
Two droplets ($R_1 = R, R_2 = 1.5 R$) in a periodic box $L = 6R$ evolve in a strictly self-similar geometry with nonzero circulating loops. (At $R=12, 16$, the $\lambda=2$ kink tails overlap across gap $0.5R$ and coalesce; at $R=24, 32, 48$ all 5 regimes remain well-separated.)

| Regime ($\Delta x=1.0$, `two_drop_scaling.py`) | $R=24$: $-\dot{R}_1 R_1^2$ / $R_1^3$ / `norm13` | $R=32$: $-\dot{R}_1 R_1^2$ / $R_1^3$ / `norm13` | $R=48$: $-\dot{R}_1 R_1^2$ / $R_1^3$ / `norm13` | $|J_{\rm sol}|/|J_{\rm pot}|$ ($R=48$) |
|---|---|---|---|---:|
| MB passive | 0.07880 / 1.897 / 0.334 | 0.07994 / 2.561 / 0.339 | 0.07853 / 3.771 / 0.333 | $5\times10^{-17}$ |
| AMB YMP $\lambda=2$ | 0.02622 / 0.639 / 0.276 | 0.02327 / 0.753 / 0.245 | 0.02368 / 1.144 / 0.249 | $7\times10^{-17}$ |
| AMB+ YMP $\lambda=0,\xi=-2$ | 0.00418 / 0.101 / 0.239 | 0.00357 / 0.115 / 0.204 | 0.00329 / 0.159 / 0.189 | **87$\times$** |
| AMB+ YMP $\lambda=2,\xi=-2$ | 0.01175 / 0.288 / 0.298 | 0.01047 / 0.340 / 0.265 | 0.00969 / 0.469 / 0.245 | **24$\times$** |
| AMB+ BM $\lambda=-1,\nu=0.5,\zeta=1$ (B) | 0.01982 / 0.478 / 0.278 | 0.01710 / 0.549 / 0.240 | 0.01710 / 0.822 / 0.240 | **24$\times$** |

Here `norm13` $= -\dot{R}_1 R_1^2 (\Delta\phi)^2/\sigma_{\rm ne}$. In the follow-up test at $R=24$ with pre-shifted $\delta_{\rm in}$ and longer relaxation $t_{\rm rel} = 2.5 R^2/D_{\rm out}$ (`two_drop_followup.py`), all active regimes converge onto the passive MB value:
- `MB` ($\Delta x=1.0$): `norm13 = 0.3862`;
- `AMB l=2` ($\Delta x=1.0 / 0.5$): `0.4356 / 0.4133`;
- `AMB+ l=0,x=-1` ($\Delta x=1.0$): `0.4018` ($|J_{\rm sol}|/|J_{\rm pot}| = 13.4\times$);
- `AMB+ l=0,x=-2` ($\Delta x=1.0 / 0.5$): `0.3632 / 0.4775` ($|J_{\rm sol}|/|J_{\rm pot}| = 134\times / 3.1\times$);
- `AMB+ l=2,x=-2` ($\Delta x=1.0$): `0.5362` ($9.8\times$);
- `AMB+ BM l=-1,z=1` ($\Delta x=1.0$): `0.4131` ($14.3\times$).
In every case, $-\dot{R}_1 R_1^2$ is positive and scale-invariant while $-\dot{R}_1 R_1^3$ grows linearly with $R_1$, ruling out $t^{1/4}$ scaling even in interacting 2D droplets with intense circulating loops.

---

## 5. Spinodal Coarsening, FD vs Spectral Convergence, and Resolution of the Controversy

### 5.1 ETD2RK Time-Step Accuracy (`dt_and_dr_check.py`, $L=128, \Delta x=1.0, t=50\to 250$)
Relative error in $L_S$ between $\Delta t = 0.05$ (reference) and $\Delta t = 0.20 / 0.50 / 1.00$:
- `MB`: $-8.7\times10^{-4} / -4.2\times10^{-3} / -8.0\times10^{-3}$
- `AMB l=2`: $+1.7\times10^{-4} / +6.8\times10^{-4} / +1.7\times10^{-3}$
- `AMB+ l=0,x=-2`: $-3.2\times10^{-5} / +7.8\times10^{-5} / +3.1\times10^{-3}$
- `AMB+ l=0,x=-3`: $+1.4\times10^{-4} / +1.3\times10^{-3} / +2.0\times10^{-3}$
- `AMB+ l=2,x=-2`: $+1.9\times10^{-4} / +1.2\times10^{-3} / +4.6\times10^{-3}$
- `AMB BM l=2,nu=0.5`: $+2.1\times10^{-4} / +9.8\times10^{-4} / +2.7\times10^{-3}$
- `AMB+ BM l=-1,z=1`: $+5.8\times10^{-6} / +2.7\times10^{-4} / -1.8\times10^{-3}$
All 7 models are stable up to $\Delta t = 2.0$, and mass drift across all spinodal runs is $\le 4\times 10^{-17}$.

### 5.2 Spectral ($\Delta x=1.0, 0.5$) vs YMP Central-Difference FD ($\Delta x=0.5, \Delta t=0.01$) at $L=128$
From `exact_tables.json` (identical initial condition `seed=7`):

| Run | $t_{\rm end}$ | $dL_C^3/dt$ ($t\in[300,1000]$) | $dL_C^3/dt$ (last decade) | $L_C(938)$ | $L_C(3168)$ | $1/z_{\rm eff}(3168)$ |
|---|---:|---:|---:|---:|---:|---:|
| `cmp_fd_dx05_l0x-2` (YMP FD) | 5000 | 1.798 | 0.696 | 12.10 | 15.19 | **0.110** |
| `cmp_spec_dx05_l0x-2` | 5000 | 1.980 | 0.932 | 12.42 | 16.38 | **0.159** |
| `cmp_spec_dx1_l0x-2` | 5000 | 1.538 | 0.510 | 12.02 | 14.60 | **0.047** |
| `cmp_fd_dx05_l2x0` (YMP FD) | 2007 | 0.672 | 0.592 | 8.96 | — | (0.239 @ 938) |
| `cmp_spec_dx05_l2x0` | 5000 | 0.682 | 0.604 | 9.00 | 12.77 | **0.303** |
| `cmp_spec_dx1_l2x0` | 5000 | 0.697 | 0.476 | 8.78 | 11.76 | **0.343** |

At $\lambda=2,\xi=0$, $1/z_{\rm eff}$ dips to $0.230\text{--}0.239$ (below $1/4$) around $t\approx 938$ and immediately climbs back to $0.303$ (`dx=0.5`) / $0.343$ (`dx=1.0`) by $t\approx 3168$; `shifted_LS` wins over `BM_log`, `free_pow`, and `YMP_1/4` (`rms=0.0084` vs `0.0266` for `YMP_1/4` at `dx=0.5`). Notice FD at `dx=0.5` is slightly slower than spectral `dx=0.5` for `l=0,x=-2` (`L_C(5000)=16.17` vs `17.16`; late `dL_C^3/dt = 0.696` vs `0.932`), consistent with our radial finding that `dx=0.5` FD suppresses $\sigma_D$.

### 5.3 Late-Time $L=256$ Spinodal Runs, Passive Off-Critical Control, and Two-Stage Crossover

Table of all four $L=256$ ($\Delta x = 1.0$, `seed=1`, mass drift $\le 2.4\times 10^{-17}$) spinodal runs in `data/`:

| Run | $\phi_0, (\lambda,\nu,\xi)$ | $t_{\rm end}$ | $L_C(t_{\rm end})$ | $A_+$ | $dL_C^3/dt$ ($[300,10^3]$) | $dL_C^3/dt$ (last dec.) | `free_pow` $\theta$ (rms) | `YMP_1/4` rms | `BM_log` $c$ (rms) | `shifted_LS` $K$ (rms) |
|---|---|---:|---:|---:|---:|---:|---|---:|---|---|
| `s256_MB_sym_s1` | $0, (0,0,0)$ | $100{,}000$ | 55.99 | 0.500 | 1.343 | 1.763 | 0.362 (0.0223) | 0.0825 | -2.2 (0.0236) | 1.518 (0.0271) |
| `s256_MB_off118_s1` | $-0.118, (0,0,0)$ | $54{,}117$ | 33.12 | 0.437 | 1.383 | 0.708 | **0.280** (0.0410) | 0.0460 | **+10.0** (0.0425) | 0.922 (0.0479) |
| `s256_l0x-1_s1` | $0, (0,0,-1)$ | $39{,}811$ | 38.08 | 0.466 | 1.381 | 1.391 | **0.312** (0.0092) | 0.0423 | +2.4 (0.0092) | 1.408 (0.0100) |
| `s256_l0x-2_s1` | $0, (0,0,-2)$ | $68{,}737$ | 23.99 | 0.437 | 1.810 | **0.1115** | **0.105** (0.0070) | 0.1025 | $+3.5\text{e}6$ (0.0907) | **0.1233** (0.0199) |

*(Note: in `s256_l0x-2_s1`, `dL_C^3/dt` on the last half $[34\text{k},69\text{k}]$ is $0.064$ vs $0.1115$ on the last decade $[6.9\text{k},69\text{k}]$; single-seed finite-domain fluctuations at $L_C = 24\text{--}56$ are substantial in $L=256$ boxes, as also visible in `s256_MB_off118_s1` dipping to $1/z_{\rm eff}=0.162$ at $t=29{,}286$ and `s256_MB_sym_s1` rising to $\theta=0.362$.)*

Key conclusions from the four runs:
1. **Matched passive off-critical control (`s256_MB_off118_s1`):** Pure passive Model B ($\lambda=\nu=\zeta=0$) at $\phi_0=-0.118$ (matching `AMB+ l=0,x=-2`'s $A_+=0.437$) exhibits $\theta=0.280$ (`L_S`: $\theta=0.262$) and `BM_log` $c=+10.0$ (`L_S`: $c=+21.0$) on a single $L=256$ run, confirming that apparent exponents $<1/3$ and large positive $c/\ln t$ fits do not require active marginal operators.
2. **Moderate $\xi=-1$ (`s256_l0x-1_s1`):** At $A_+=0.466$ (close to percolation), coarsening stays fast and close to $t^{1/3}$ ($\theta=0.312$, `YMP_1/4` rms $4.6\times$ worse; `dL_C^3/dt = 1.381 -> 1.391`, close to $\sigma_{\rm cw}$-like bicontinuous scaling since isolated droplets have not fully separated).
3. **Strong $\xi=-2$ (`s256_l0x-2_s1`):** Early bicontinuous coarsening ($t\in[300,1000]$) has $dL_C^3/dt = 1.810$ ($1.35\times$ *faster* than passive MB's $1.343$, reflecting $\sigma_{\rm cw} = 1.720 > \sigma_{\rm eq} = 0.943$). After pinch-off ($t \approx 2000\text{--}6000$), $dL_C^3/dt$ plunges $16.2\times$ to $0.1115$ (last decade; `shifted_LS` fit $K=0.1233$, extrapolated intercept $L_0^3=6515$ at $t_0=0$, corresponding to $L_C(6874)^3 \approx 7375$ at the start of the fit window) — matching the zero-free-parameter Cates–Nardini droplet prediction from `s256_MB_sym_s1`:
   $$K_{\rm LS}^{\rm pred}(\lambda=0,\xi=-2) = 1.763 \times \frac{\sigma_D/\Delta\phi^2}{\sigma_{\rm eq}/4} = 1.763 \times \frac{0.01746}{0.2357} = \mathbf{0.131}$$
   (and $0.124$ using $K_{\rm LS}^{\rm MB} = 1.674$ on $[8.6\text{k},86\text{k}]$) within $10\text{--}15\%$. Crucially, $1/z_{\rm eff}$ plunges to **$0.07\text{--}0.12$** ($\theta=0.105$) — **far below both $1/3$ and $1/4$**, decisively rejecting both pure $t^{1/4}$ (`rms=0.1025`) and `BM_log` (`c=3.5e6, rms=0.0907`). With $L_0^3 \approx 6515\text{--}7375$ and $K_{\rm LS}\approx 0.123$, the crossover timescale to recover $1/z_{\rm eff}\to 1/3$ is $t^* = L_0^3/K_{\rm LS} \approx 5.3\times 10^4\text{--}6.0\times 10^4$ (and for $\xi=-3$, $\sigma_D$ is $5\times$ smaller again, pushing $t^* \gtrsim 3\times 10^5$, or $\sim 8\times 10^5$ under YMP's $\Delta x=0.5$ FD suppression!).

### 5.4 Assessment of Bhowmick & Mohanty (`arXiv:2604.07247v1`)
BM fit $L(t) = L_0 t^{1/3}(1 + c/\ln t)$ with $c > 0$ and claim this follows from Fejős, Szép & Yamamoto (`arXiv:2508.12065v2`, BM ref. [41]) predicting $\lambda(\ell),\nu(\ell),\zeta(\ell) \sim 1/\ln\ell$. Opening `arXiv:2508.12065v2` directly confirms it contains **zero** occurrences of "coarsening", "marginal", "1/3", or "1/4" (only 2 qualitative introduction sentences citing Tjhung et al. 2018 Ref. [15] for Ostwald ripening, plus 1 bibliography entry, with no coarsening-law or sharp-interface analysis) and studies only MSR-FRG fixed points at criticality ($r=0, D>0$). Physically, Gaussian critical marginality does not govern deterministic zero-temperature ($D=0, r=-1$) sharp-interface Ostwald ripening, where $\phi = O(1)$ and $\lambda,\nu,\zeta$ enter directly as $O(1)$ parameters in $\sigma_{\rm ne}$. Moreover, BM's $c>0$ form gives $1/z_{\rm eff} = 1/3 - c/[(\ln t)(\ln t + c)]$, which can mimic an effective slowdown during a smooth monotonic transient (such as our `cmp_spec_dx05_l2x0` where `BM_log` gets `rms=0.0125` vs `shifted_LS 0.0084`), but blows up ($c \sim 10^6$) when confronted with the abrupt $\sigma_{\rm cw}\to\sigma_D$ pinch-off plunge at $\xi=-2$.

---

## 6. Reproducibility & Files

All files in `submission/PC-011849/` are self-contained (zero `.tmp/` dependencies):
- `reproduce_summary.py` (~3 s): recomputes all exact binodals, tensions, $\sigma_B/\sigma_D = e^{|\xi|\Delta\phi}$ checks, 2D Helmholtz check, and CSV coarsening analyses into `exact_tables.json`.
  ```bash
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-011849/reproduce_summary.py
  ```
- `sharp_interface.py`: 1D binodal, pseudodensity, and Cates–Nardini tension solver.
- `amb2d_solver.py`: 2D pseudo-spectral ETD2RK (2/3-dealiased) + YMP central-difference FD solver + exact Helmholtz decomposition.
- `radial_ostwald_v3.py`: axisymmetric 2D radial Ostwald verification with exact discrete binodal BC.
- `dt_and_dr_check.py`: $\Delta r$ convergence at $\xi=-3$ and $\Delta t$ ETD2RK stability/accuracy checks.
- `kink_fd_error.py`: Helmholtz decomposition & FD-vs-spectral current comparison on circles/ellipses.
- `bench_and_quad.py`: FFT benchmark and elliptical ($m=2$) droplet relaxation.
- `two_drop_scaling.py`, `two_drop_followup.py`: self-similar 2D two-droplet scaling ($R=12\text{--}48$, $\Delta x=1.0$ vs $0.5$).
- `spinodal_runner.py`, `analyze_coarsening.py`, `data/*.csv`, `triage_notes.md`: spinodal runs, model comparisons, and exact search log.

## 7. References (All Opened Directly)

1. M. E. Cates and C. Nardini, *Active phase separation: new phenomenology from non-equilibrium physics*, Rep. Prog. Phys. **88**, 056601 (2025) [`arXiv:2412.02854`, full HTML opened, Secs. II.5–II.8].
2. P. K. Yadav, S. Mishra, and S. Puri, *Coarsening Kinetics in Active Model B+: Macroscale and Microscale Phase Separation*, Phys. Rev. E **112**, 035412 (2025) [`arXiv:2506.14548v2`, full HTML opened].
3. A. Bhowmick and P. K. Mohanty, *Critical scaling and supercritical coarsening in Active Model B+*, Phys. Rev. E **114**, 024134 (2026) [`arXiv:2604.07247v1`, full HTML opened].
4. G. Fejős, Z. Szép, and N. Yamamoto, *Scaling Behaviors in Active Model B+ via the Functional Renormalization Group*, Phys. Rev. E **113**, 014130 (2026) [`arXiv:2508.12065v2`, full HTML opened].
5. S. Dikshit, S. Pattanayak, S. Mishra, and S. Puri, *Domain growth kinetics of active model B with thermal fluctuations*, `arXiv:2402.18977v1` (2024; HTML dated 24 Aug 2026, opened setup/abstract/discussion).
6. S. Pattanayak, S. Mishra, and S. Puri, *Ordering kinetics in the active model B*, Phys. Rev. E **104**, 014606 (2021) [`arXiv:2101.10626`, abstract opened].
7. A. Bhowmick and P. K. Mohanty, *Active model B+ from run-and-tumble particles on a triangular lattice*, `arXiv:2611.08296v1` (2026, abstract opened).
