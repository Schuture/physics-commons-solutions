# [PC-11858] Solution: 3D active Brownian bubbles: conditional Ostwald sign criterion and shallow-quench nonlocal 1-body Fokker–Planck negative tension (gradient theory invalid at finite b0; no particle-level reversal)

### Problem

[PC-11858 · Reverse Ostwald ripening of vapor bubbles in three-dimensional active Brownian spheres](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11858)

### Which open part does this address?

Addresses both whether purely repulsive 3D spheres show reverse ripening (evidence against, within one mechanical closure and finite simulations) and candidate added ingredients that flip the bubble Ostwald tension negative with positive capillary-wave tension in 3D one-body continuum equations (specifically the untruncated nonlocal 3D spherical one-body Fokker–Planck equation and a mechanical-closure modification). A closure-free answer for purely repulsive spheres remains open, as does any particle-level 3D demonstration of two-bubble reverse Ostwald exchange at nearly constant total vapor volume without fission.

### Earlier submissions this builds on

None

### Result

In the Langford–Omar (2025) 3D mechanical closure for repulsive active Brownian spheres, the bubble Ostwald tension is strictly positive whenever Q(ρ)=U(ρ)p_C'(ρ)/[p_C(ρ)−p_C(ρ_V)] (U: motility, p_C: collisional pressure, ρ_V: vapor binodal) decreases across coexistence; measured 3D fluid equations of state give strictly decreasing discrete Q(ρ) and five 3D two-bubble runs with WCA or harmonic repulsion show ordinary ripening. For variance-sensitive quorum-sensing motility v_i=v̄(ρ_K−b0·Var_K(ρ_K)), correcting a sign error in the fourth-order adjoint ODE withdraws the earlier diffusive-gradient values (σ_V=−0.064 at b0=0.49 and −0.795 at b0=0.55) and yields an analytical proof that σ_V>0 strictly for all b0 in the diffusive-gradient limit. At the shallow quenches T=2.0 and T=3.0, the positive-ρ_eff negative-tension claim rests exclusively on the untruncated nonlocal 3D spherical one-body Fokker–Planck equation (`full_nonlocal_fp_3d.py`, exact 3D Gaussian ρ_K and Var_K(ρ_K), unclamped v̄(ρ_eff)), which gives σ_V<0 and σ_cw=½(σ_V+σ_L)>0 with strictly positive ρ_eff≥ρ_V>1.20 everywhere and monotonic profiles over b0∈[4.5,6.0] at T=3.0 and b0∈[2.62,3.11] at T=2.0 — specifically T=3.0, b0=5.0 (base W=45, N=181, L_max=4, R=400: σ_V=−0.05211, σ_cw=+0.09416, min ρ_eff=+1.2885; refined W=60, N=481, L_max=6, R=800: σ_V=−0.05338, σ_cw=+0.09417, min ρ_eff=+1.2885) and T=2.0, b0=3.0 (base: σ_V=−0.25747, σ_cw=+0.08632, min ρ_eff=+1.2270; refined: σ_V=−0.26224, σ_cw=+0.08459, min ρ_eff=+1.2270; also T=2.0, b0=2.75: σ_V=−0.09120, σ_cw=+0.34404), with independent Fourier-spectral linearized capillary-wave dispersion checks (`spectral_capillary_check.py`) confirming strict linear stability (ω(q)<0 for all q∈[0.002,1.0]) at these points and dynamic long-wavelength instability (ω(q)>0) at the withdrawn points T=3, b0=10 and T=2, b0=6, though untested in particles. The truncated finite-persistence O(∇⁴) multiple-scale gradient theory (`ostwald_var_qs_theory.py`) agrees with the full nonlocal Fokker–Planck equation near T_c (T=4.3: 0.6% at b0=0, 2.3% at b0=10) and at b0=0, but breaks down quantitatively at the finite b0 needed for σ_V<0 — disagreeing in the sign of σ_V at equal parameters (+0.1019 vs −0.0521 at T=3, b0=5; +0.2359 vs −0.2575 at T=2, b0=3) and predicting σ_cw>0 at the previously cited examples T=3.0, b0=10.0 (+0.0743) and T=2.0, b0=6.0 (+0.2499) where the full nonlocal Fokker–Planck calculation gives σ_cw<0 (−0.0119, refined −0.0129; and −0.0242, refined −0.0260), which are therefore withdrawn; equal-parameter ablation traces this discrepancy to O(∇⁶) translational-diffusion smoothing of f₁[v₂], the multiple-scale ∂_t0 m₁ substitution, and O(σ_s⁴∇⁴) nonlocal Var_K terms, while the direct spherical J_r=0 checks use the same truncated O(∇⁴) coefficients and do not test the truncation. At the deep quench T=0.5 of the particle simulations, the gradient theory stays σ_V>0 through b0=2.0 (+0.244) and every negative-tension value (b0≥2.5) has min ρ_eff≤−17.5<0, so it does not support the clamped T=0.5 particle model. The claim of particle-level reverse Ostwald ripening is removed: binodal-matched T=0.5 particle simulations show ordinary ripening at b0=0 (two seeds) and b0=1.25, while at the clamping threshold b0=1.42 (three seeds) and matched b0=1.50 clamping arrests small-bubble collapse without producing reproducible fission-free, constant-volume two-bubble reverse exchange (one b0=1.42 seed equalizes with +2.1% total vapor change, one ends with V2 larger than V2(0), and one fissions; matched b0=1.50 runs still undergo transient pinch-off).

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- L. Langford & A. K. Omar, Mechanics and nucleation of active Brownian particles in three dimensions, J. Chem. Phys. 163, 064901 (2025), arXiv:2407.06462v2, https://doi.org/10.1063/5.0263060
- L. Langford & A. K. Omar, Hexatic Order Coupled with Thermal Noise Produces Bubbles in Two-Dimensional Active Matter, arXiv:2603.17320v1, https://arxiv.org/abs/2603.17320v1
- S. Bureković, F. De Luca, M. E. Cates & C. Nardini, Active Cahn–Hilliard theory for nonequilibrium phase separation, arXiv:2601.16539v2, https://arxiv.org/abs/2601.16539v2
