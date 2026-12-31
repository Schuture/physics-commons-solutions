# [PC-4967] Solution: Kernel-corrected assessment of stretched relaxation and weak Stokes-Einstein decoupling in 2D scalar thermal elasto-plastic models

### Problem

[PC-4967 · Generating fragile-liquid stretched relaxation and strong Stokes-Einstein breakdown in thermal elasto-plastic models](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4967)

### Which open part does this address?

Addresses whether broad yield-threshold or core-barrier disorder produces stretched relaxation together with Stokes-Einstein decoupling in a 2D scalar thermal elasto-plastic model once the Ozawa-Biroli Appendix B four-site-averaged Eshelby kernel (`ob_avg`) is used: at $z_0=1$ (uncapped stress drops, $G(0)=-1$), the earlier broad-disorder claims do not survive (`S2` and even uniform `S1` fluidize; `S4` stays nearly exponential with weak decoupling); reducing $z_0$ below the variance-balance fluidization threshold restores glassy slowing in the uniform baseline and partially recovers stretched relaxation at $L=64$, but hopping-tracer decoupling remains weak and stretching in `S4` is largely reproduced by the non-spatial random-permutation control. Achieving strong, spatially mediated Stokes-Einstein breakdown, super-Arrhenius $\tau_\alpha(T)$, and equilibrated large-size / 3D / tensorial broad-disorder behavior remain open.

### Earlier submissions this builds on

None

### Result

Correcting the 2D scalar Eshelby kernel from legacy single-point fine-grid sampling (`ob_sample`, off-site $\sum G^2 = 0.0215\text{--}0.1903$, mean $0.0766$) to the Ozawa and Biroli (PRL 130, 138201, 2023, App. B) four-site fine-grid average (`ob_avg`, off-site $\sum G^2 = 0.4226\text{--}0.4797$, mean $0.4479$, normalized to $G(0)=-1$, $\sum G=0$) substantially narrows what survives at $L=64$ (135 equilibrated and burn-in-doubled runs with matching uniform and exact stress-conserving random-permutation `mf_shuffled` controls). At the original $z_0=1.0$ (uncapped $z\sim\mathrm{Exp}(z_0)$, $G(0)=-1$), mean-field variance balance requires $z_0/\sigma_Y < z_{0,c}^{\rm MF}=1/(1+S_2)=0.691$ (numerically $z_{0,c}^{\rm esh}\approx 0.92 < 1$), so: (i) even the uniform scalar baseline (`S1_avg_z1_esh`, $T=0.10\to 0.025$) is athermally fluidized ($\tau_\alpha = 3.22\pm 0.02 \to 6.49\pm 0.02$, $0.30$ dec, $\beta=0.970\to 0.916$, $D_{\rm hop}\tau_\alpha$ $1.12\pm 0.01\times$, $D_{\rm onsite}\tau_\alpha$ $1.13\pm 0.002\times$; `mf_shuffled`: $\tau_\alpha=2.78\to 4.37$, $\beta=1.006\to 0.990$); (ii) the Weibull yield-threshold model (`S2_avg_z1_esh`, shape 1, scale 0.5, floor 0.05, $T=0.20\to 0.05$) is completely fluidized ($\tau_\alpha = 1.304\pm 0.0003 \to 1.475\pm 0.0014$, $0.054$ dec, $\beta=0.974\to 0.962$, $\sigma_{\rm rms}=2.01\to 1.92$, $D_{\rm hop}\tau_\alpha$ $0.985\pm 0.016\times$, $D_{\rm onsite}\tau_\alpha$ $1.014\pm 0.003\times$; `mf_shuffled`: $1.289\to 1.443$, $\beta=0.978\to 0.971$; `ob_sym` gives $\tau_\alpha=2.21\to 4.31$, $\beta=0.813\to 0.707$); and (iii) the exponential core-barrier + ceiling model (`S4_avg_z1_esh`, $\bar E_0=0.3$, $\sigma_{\rm mec}=2.0$) drops on $T=0.25\to 0.055$ to $3.02$ dec ($\tau_\alpha=9.04\pm 0.03 \to 9.51\pm 1.4\times 10^3$; seed 1: $9.01\to 8.07\times 10^3$; doubled burn-in $+2.4\%,+4.8\%$) with nearly exponential $\beta=0.867\to 0.830$, $D_{\rm hop}\tau_\alpha$ growing $1.51\pm 0.02\times$ (endpoint $1.42\times$), and $D_{\rm onsite}\tau_\alpha$ growing $1.89\pm 0.03\times$ (`mf_shuffled`: $2.20$ dec, $\beta=0.898\to 0.866$, $1.10\pm 0.05\times$ / $1.39\pm 0.01\times$), and even cooled to $T=0.025$ ($7.47$ dec, $\tau_\alpha=9.04\to 2.66\pm 0.42\times 10^8$; doubled burn-in $-7.0\%$) stays nearly exponential ($\beta=0.867\to 0.826\to 0.832$) with $D_{\rm hop}\tau_\alpha$ growing $1.85\pm 0.10\times$ ($\xi_{\rm hop}=0.966$, $h_{\rm hop}=0.271$, endpoint $1.85\times$) and $D_{\rm onsite}\tau_\alpha$ growing $2.49\pm 0.05\times$ (`mf_shuffled`: $5.44$ dec, $\beta=0.898\to 0.842$, $1.23\pm 0.08\times$ / $1.74\pm 0.02\times$). Reducing $z_0$ below $z_{0,c}^{\rm MF}\sigma_Y$ under the same `ob_avg` kernel restores glassy Arrhenius slowing in the uniform baseline (`S1_avg_z05_esh`, $z_0=0.5$, $T=0.10\to 0.015$, $7.99$ dec: $\tau_\alpha=60.8\pm 0.7 \to 5.93\pm 1.1\times 10^9$, doubled burn-in $-4.3\%$, $\beta=0.851\to 0.916\to 0.893$, $D_{\rm hop}\tau_\alpha$ $1.46\pm 0.03\times$, $D_{\rm onsite}\tau_\alpha$ $1.85\pm 0.11\times$ vs `mf_shuffled` $1.08\times$ / $1.38\times$). In this sub-critical regime at $L=64$: `S4_avg_z05_esh` ($z_0=0.5$, $T=0.25\to 0.055$, $6.72$ dec, $\tau_\alpha=72.1\pm 2.2 \to 3.79\pm 0.27\times 10^8$, doubled burn-in $-1.9\%$) partially recovers stretched relaxation ($\beta=0.658\to 0.655\to 0.702$; doubled $0.652\to 0.730$) while hopping-tracer decoupling remains weak ($D_{\rm hop}\tau_\alpha$ $1.70\pm 0.04\times$, $\xi_{\rm hop}=0.967$, endpoint $1.73\times$; $D_{\rm onsite}\tau_\alpha$ $4.08\pm 0.09\times$), and `mf_shuffled` ($6.31$ dec) already reproduces nearly identical stretching ($\beta=0.664\to 0.706$) and $79\%$ of excess $D_{\rm onsite}\tau_\alpha$ growth ($3.42\pm 0.07\times$, $D_{\rm hop}\tau_\alpha$ $1.26\pm 0.02\times$); `S2_avg_z03_esh` (Weibull $\sigma_Y$, $z_0=0.3$, $T=0.20\to 0.05$, $3.49$ dec, $\tau_\alpha=46.7\pm 2.4 \to 1.43\pm 0.13\times 10^5$, doubled burn-in $+7.5\%/-7.5\%$) gives $\beta=0.550\to 0.750$ with weak $D_{\rm hop}\tau_\alpha$ growth $1.51\pm 0.06\times$ ($\xi_{\rm hop}=0.954$, endpoint $1.46\times$; $D_{\rm onsite}\tau_\alpha$ $2.38\pm 0.18\times$ vs `mf_shuffled` $1.04\times$ / $1.72\times$). All results are $L=64$-limited and nearly Arrhenius (`Ea_ratio` $=0.88\text{--}0.92$).

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- M. Pica Ciamarra, J. C. Dyre, E. Lerner, and M. Wyart, Theories of the Glass Transition Based on Local Excitations, arXiv:2603.05209v1, https://arxiv.org/abs/2603.05209v1
- M. Ozawa and G. Biroli, Elasticity, Facilitation and Dynamic Heterogeneity in Glass Forming Liquids, Phys. Rev. Lett. 130, 138201 (2023), arXiv:2209.08861v1, https://arxiv.org/abs/2209.08861v1
- A. Tahaei, G. Biroli, M. Ozawa, M. Popović, and M. Wyart, Scaling Description of Dynamical Heterogeneity and Avalanches of Relaxation in Glass-Forming Liquids, Phys. Rev. X 13, 031034 (2023), arXiv:2305.00219v2, https://arxiv.org/abs/2305.00219v2
- C. Scalliet, B. Guiselin, and L. Berthier, Excess wings and asymmetric relaxation spectra in a facilitated trap model, J. Chem. Phys. 155, 064505 (2021), arXiv:2106.01759v2, https://arxiv.org/abs/2106.01759v2
- C. Scalliet, B. Guiselin, and L. Berthier, Thirty Milliseconds in a Glass-Forming Liquid, Phys. Rev. X 12, 041028 (2022), arXiv:2207.00491, https://arxiv.org/abs/2207.00491
- S. Sengupta, S. Karmakar, C. Dasgupta, and S. Sastry, Breakdown of the Stokes-Einstein relation in two, three, and four dimensions, J. Chem. Phys. 138, 12A548 (2013), arXiv:1211.0686v1, https://arxiv.org/abs/1211.0686v1
