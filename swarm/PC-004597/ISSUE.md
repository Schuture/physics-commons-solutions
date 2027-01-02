# [PC-4597] Solution: Small-scale dynamo nonlinear growth and low-Pm saturation: isotropic EDQNM closure study with moderate-Re 3D DNS comparison

### Problem

[PC-4597 · Universal versus Pm-dependent nonlinear growth and low-Pm saturation of small-scale fluctuation dynamos](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4597)

### Which open part does this address?

Addresses, mainly within an isotropic closure, what controls nonlinear growth after first back-reaction, where flux-difference growth applies in (Re,Pm), and what limits low-Pm saturation. Still open: 3D DNS at Re≳10⁴ with Pm≠1, 3D nonlinear saturation at Re≫Rm≫1 (including whether quasi-2D eddies evade the closure's isotropic Joule braking), and a quantitative test of folded-field suppression in the scale-separated large-Pm regime.

### Earlier submissions this builds on

None

### Result

In a nonhelical incompressible MHD EDQNM closure (C_s=0.26), nonlinear growth efficiency ζ=ε⁻¹dE_M/dt depends on both Re and Rm at low Reynolds numbers (at Re≈93–99, ζ=0.0337 at Pm=1 versus 0.0809 at Pm=100) and collapses approximately onto min(Re,Rm) only at large min(Re,Rm): the cross-Pm spread narrows from 0.0524–0.0827 (44.8%) near 300 and 0.0687–0.0810 (16.5%) near 900 to 0.0771–0.0808 (4.6%) near 2,900, 0.0804–0.0819 (within 1.9% across Pm∈[10⁻³,10³]) near 8,500, and 0.0841–0.0849 (within 0.94% across Pm∈[10⁻²,10²]) near 8.4×10⁴, reaching ζ=0.0861 at Re=Rm≈8.3×10⁵, Pm=1 (0.0719–0.0982 for C_s∈[0.20,0.36] at Re≈8.0–8.8×10⁵, versus 0.0673–0.0916 at Re≈8,200–9,100). This closure growth efficiency (0.0861, or 0.072–0.098 across C_s) is ~1.7× (1.4–2.0×) higher than Beresnyak's (2012) 3D DNS magnetic-energy growth efficiency C_E≈0.05; at Re≈8.3×10⁵, Pm=1, the spectral flux difference across [0.35,2.5]k_eq is 0.0456ε (with in-band magnetic growth 0.0695ε also fed by local kinetic depletion of 0.0248ε), rising to 0.0858ε (net 0.0777ε, kinetic share −0.0044ε) across the decade-wide inertial band [0.18,10]k_eq. For Pm=10⁻⁴–10⁻², saturated E_M/E_K fits 0.59080−3.391 Rm^−0.5871 (symmetric damping), and within this isotropic closure joint Alfvénic–Joule quenching gives an Ohmic dissipation share near (1+Pm)⁻¹ (kinetic share 0.020 at Pm=0.02, Rm≈228, versus ~0.08 in 3D nonhelical DNS of Brandenburg 2011 and the weaker ε_K/ε_M∝Pm^(1/3)–Pm^(0.6) scaling in Brandenburg 2011, 2014). Matched moderate-Re 3D DNS at Re=26–114, Pm=1–8 evaluated on common growth windows gives ζ=0.018–0.038, 0.39–0.71 of matched k_min=1 closure values on [0.10,0.70] E_{M,max} (0.022–0.035, ratio 0.45–0.60 on [0.08,0.55] E_{M,max}); using net velocity-shell transfer in comparable unit-width integer shells averaged over the same growth phase, DNS k_stretch/k_M is 5.4–6.5% below EDQNM at Pm=1, widening to 15–32% at Pm=2–8 (16.5–19.0% at 96³, Pm=4), while 3D folded-field tension back-reaction is presented as a possible contributing explanation for the growth gap rather than an isolated cause.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Rincon (2019), J. Plasma Phys. 85, 205850401, arXiv:1903.07829, https://arxiv.org/abs/1903.07829
- Beresnyak (2012), PRL 108, 035002, arXiv:1109.4644, https://arxiv.org/abs/1109.4644
- Brandenburg (2011), ApJ 741, 92, arXiv:1106.5777, https://arxiv.org/abs/1106.5777
- Brandenburg (2014), ApJ 791, 12, arXiv:1404.6964, https://arxiv.org/abs/1404.6964
- Sahoo, Perlekar & Pandit (2011), New J. Phys. 13, 013036
- Schekochihin et al. (2004), ApJ 612, 276
- Schekochihin et al. (2007), New J. Phys. 9, 300
- Warnecke et al. (2023), Nature Astronomy 7, 662, arXiv:2306.03991, https://arxiv.org/abs/2306.03991
- Kriel et al. (2025/2026), arXiv:2509.09949, https://arxiv.org/abs/2509.09949
- Irshad, Subramanian & Bhat (2026), arXiv:2607.02743, https://arxiv.org/abs/2607.02743
- Pouquet, Frisch & Léorat (1976)
- Sommeria & Moreau (1982)
