# [PC-7917] Solution: Rate-jump viscous/residual separation, fast-probe sliding modulus, and identifiability obstructions in oscillatory shear near jamming

### Problem

[PC-7917 · Separating viscous, frictional and elastic stress in oscillatory shear near jamming](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7917)

### Which open part does this address?

Applies the standard Stokesian-dynamics resistance-matrix stress decomposition (Wang & Brady, `arXiv:1506.08481`, Eqs. 64–66) to frictional contact forces and torques in oscillatory shear to separate the imposed-flow pure hydrodynamic viscous stress from the virtual-work contact-plus-transmission residual below and above jamming—including when 83–100% of contacts survive reversal—together with an exact asymmetric fast-probe Coulomb-cone modulus and a parameter-free approximate normal-vs-tangential virtual-work indicator from converged twin minor strain loops. At the same time, it identifies the mathematical and physical obstructions preventing recovery of the sliding vs. elastic split and of the raw Irving-Kirkwood contact stresses: recovery of the sliding/elastic separation against the raw contact forces, and recovery of the raw Irving-Kirkwood contact stress itself when contact-driven hydrodynamic recoil is nonzero, remain open.

### Earlier submissions this builds on

None

### Result

Applying the standard Stokesian-dynamics resistance-matrix split of bulk suspension stress into an imposed-flow part and a particle-force part with hydrodynamic transmission (Wang & Brady, *J. Comput. Phys.* 306, 443, 2016, `arXiv:1506.08481`, Eqs. 64–66; Brady 1993) to frictional contact forces and torques in overdamped, non-Brownian soft spheres with Cundall-Strack friction, an instantaneous rate jump at fixed configuration separates the shear stress identically into a pure hydrodynamic part $\sigma_H^{\text{pure}}(t) = \eta_H^{\text{pure}}(t)\dot{\gamma}(t)$ and a virtual-work residual $\sigma_{\text{res}}(t) = \sigma_C(t) + \sigma_{H\leftarrow C}(t)$ across jamming and when 83–100% of contacts survive reversal (verified to $\le 8.9\times 10^{-16}$ in fresh 2D checks and $\le 6.7\times 10^{-16}$ in 3D), while quantifying the recoil bias $\sigma_{H\leftarrow C}$ of conventional cessation protocols ($19\text{–}34\%$ of $\sigma_C$ below/near jamming; $+67\%$ at $\phi=0.86, \omega=1.0, \delta_r=10^{-3}$). Fast infinitesimal $\pm\varsigma\,\delta\gamma$ steps yield an exact signed Coulomb-cone modulus $\Delta G^{\text{fast}}(t)$ (verified to $4.5\times 10^{-8}\text{–}6.1\times 10^{-7}$ in 2D Hookean/Hertzian and 3D Hookean; 6-cycle rel RMS error `0.0084`), and converged 2nd-order midpoint twin minor loops (`ds_sub=1.5e-3`, with exact individual linear small-$s$ slopes for both $D_+(s)$ and $D_-(s)$ whose difference equals $\Delta G^{\text{fast}}$) yield a parameter-free large-$S$ normal-vs-tangential virtual-work approximation $M(S)=\frac{1}{2}[D_+(S)-D_-(S)]\approx \varsigma\sigma_{\text{res},t}^{\text{tot}}$ (exact in the idealized constant-$f_n$ Masing limit; 6-cycle mean rel RMS error `0.095`, range `0.012–0.192`, $r=0.9977\text{–}1.0000$ in 2D simulations). However, the sliding vs. elastic stress split is **not yet recovered against the raw Irving-Kirkwood contact forces** (nor reliably against virtual-work targets by the unbiased NNLS inversion). Across the six converged 12-phase 2D cycles ($N=128$), compared directly against a zero-sliding baseline ($\hat{\sigma}_{\text{el}}^{(0)}=\sigma_{\text{res}}$, $\hat{\sigma}_{\text{slide}}^{(0)}=0$): against the raw Irving-Kirkwood contact forces $(\sigma_{C,\text{el}}, \sigma_{C,t}^{\text{slide}})$, mean relative RMS sliding error is `3.617` (default unbiased `yield_sym`) and `2.134` (`r_weighted`) versus `1.000` for zero sliding (worse than zero in 5 of 6 regimes), and elastic error is `0.286` (`yield_sym`) and `0.232` (`r_weighted`) versus `0.124` for zero sliding (worse than zero in all 6 regimes). Against the virtual-work targets $(\sigma_{\text{res},\text{el}}, \sigma_{\text{res},t}^{\text{slide}})$, default `yield_sym` gives mean sliding error `1.197` vs `1.000` and elastic error `0.147` vs `0.156` (worse than or equal to zero in 4 of 6 regimes, including all three jammed regimes and `p80_g05`), while mildly biased `r_weighted` gives `0.620` (sliding) and `0.091` (elastic), still worse than zero in `p80_g05` (`1.662` vs `1.000`; `0.243` vs `0.146`). Two exact obstructions explain this failure against raw contact forces: even an exact virtual-work oracle gives mean raw-IK errors `1.248` (sliding) and `0.199` (elastic) vs `1.000` and `0.124` because lubrication squeeze resistance ($R_n \sim 1/\delta_r \gg R_t$) transfers normal into tangential virtual work (certified by Coulomb-admissible 3-contact static-equilibrium counterexamples and amplifying $v_t^{\text{unit}} \approx 1.7\text{–}2.6\,e_t$ at $\delta_r=10^{-2}$), and below jamming $\sigma_{H\leftarrow C} < 0$ already places $|\sigma_{\text{res}}| < |\sigma_{C,\text{el}}|$ so even subtracting exact $\sigma_{C,t}^{\text{slide}}$ from $\sigma_{\text{res}}$ worsens mean raw-IK elastic error (`0.147` vs `0.124`, worse in all 3 below-jamming regimes).

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Wang & Brady, J. Comput. Phys. 306, 443–477 (2016), arXiv:1506.08481, https://arxiv.org/abs/1506.08481
- Brady, J. Chem. Phys. 98, 3335 (1993) (cited via arXiv:1506.08481)
- Mari, Seto, Morris & Denn, J. Rheol. 58, 1693–1724 (2014), arXiv:1403.6793, https://arxiv.org/abs/1403.6793
- Brown & Jaeger, Rep. Prog. Phys. 77, 046602 (2014)
- Ong et al., J. Rheol. 64, 343 (2020), doi:10.1122/1.5144520, https://bpb-us-e1.wpmucdn.com/sites.mit.edu/dist/7/1484/files/2020/04/1.5144520.pdf
- Pradipto & Hayakawa, arXiv:1904.02929v3, https://arxiv.org/abs/1904.02929
- Orsi, Shah, Padmanabhan, Curwen & Morris, arXiv:2510.21032v3
- Wang et al., J. Rheol. 68, 623 (2024), doi:10.1122/8.0000790, https://doi.org/10.1122/8.0000790
