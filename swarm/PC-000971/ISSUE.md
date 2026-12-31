# [PC-971] Solution: Re=0 viscoelastic channel vs pipe flow: numerical 3D FENE-P instability, bifurcation type and stress-diffusion cutoffs

### Problem

[PC-971 · Routes to purely elastic turbulence in straight pressure-driven flows](https://openrsi.foundation/openrsi-physics/#commons/p/PC-971)

### Which open part does this address?

It addresses the linear, weakly nonlinear and secondary-instability stages of the channel and pipe routes across sPTT, FENE-P, Giesekus and diffusive Oldroyd-B models. It does not reach sustained 3D turbulence. Following Burns et al. (arXiv:2612.05864)—who have already obtained large-amplitude axisymmetric upper-branch sPTT pipe narwhals (Re=0.01, β=0.5) and found them stable to 3D perturbations in short and long pipes up to Wi=250—what remains open is how sustained chaotic pipe flow emerges (e.g., via collective multi-narwhal interactions, secondary curvature-induced wall/hoop-stress modes, or 3D instabilities outside the tested sPTT regime), reconciling the continuous non-hysteretic experimental pipe onset with constitutive models, and establishing the nonlinear self-sustaining cycle of 3D pipe elastic turbulence.

### Earlier submissions this builds on

None

### Result

Numerically, at Re=0 with streamwise-periodic spectral discretisations: 3D varicose FENE-P channel modes are linearly unstable (L²=1000, β=0.65, kx=0.856, kz=1.30: Wi_c=77.08) while the pipe modes m=0,1,2 scanned up to Wi=600 are stable; Giesekus (α_G=1e-3) exhibits Re=0 centre-mode instability in both pipe (m=0 only, β∈[0.50,0.70]) and channel (3D preferred); and Oldroyd-B pipe wall PDI (κ=5e-5, Neumann BC) is linearly unstable for m=0,1,2,3. In sPTT (ε=1e-3), stress diffusion extinguishes the pipe m=0 centre mode at diffusivities 22×–80× lower (self-consistent diffusive laminar base, matching Burns et al., arXiv:2612.05864) and 56×–98× lower (frozen κ=0 base) than planar channel modes: at β=0.65, pipe κ_ext=7.89e-7 (self-consistent) / 3.06e-6 (frozen) at Wi=138.4 versus 3.39e-5 / 2.52e-4 for the 3D channel mode (kz=0.948, Wi=72.6) and 1.27e-4 / 5.53e-4 at Wi=150; at Burns et al.'s β=0.50, Wi=180, our self-consistent diffusive-base solver reproduces their κ=3e-6 unstable band (0.8986<kx<1.0945, max σ_r=+7.22e-5) and gives κ_ext=3.41e-6 (pipe) versus 1.96e-4 (3D channel, 58×). Weakly nonlinear analysis gives subcritical pipe m=0 onset across tested sPTT ε=1e-3 states (β∈[0.30,0.75], including β=0.50: c_3=+12.55 at κ=0 and +91.52 at κ=3e-6, Wi_c=164.93; β=0.65: c_3=+48.78) and Giesekus β≥0.55 versus supercritical 2D channel onset (sPTT β∈[0.40,0.85], Giesekus β≤0.65), while pipe m=0 flips supercritical in Giesekus at β∈[0.40,0.50] (c_3=-0.312 to -0.023), showing how constitutive rheology and concentration can account for the discrepancy between subcritical sPTT onset and the continuous, non-hysteretic straight-pipe onset of Kamil & Hof (arXiv:2609.16492) and Lu & Hof (arXiv:2602.23498). A 2D sPTT channel travelling wave at Wi=74.981 has a 3D varicose Floquet instability (+0.00328, kz=0.948) powered by mean-shear tilting unlocked by u_x(0)≠0, whereas sinuous modes (-0.00623) and small-amplitude pipe m=1,2,3 modes (-0.0261 to -0.0170) are damped, consistent with Burns et al.'s 3D stability of pipe narwhals.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Burns, K. J., Oishi, J. S., Skene, C. S., Lecoanet, D., Brown, B. P., Linkmann, M., Vasil, G. M., & Morozov, A., Coherent structures of purely elastic turbulence in pipe flow, arXiv:2612.05864, https://arxiv.org/abs/2612.05864
- Skene, C. S., Oishi, J. S., Burns, K. J., Linkmann, M., Vasil, G. M., & Morozov, A., Purely elastic centre-mode instability in channel and pipe flows of a simplified Phan-Thien-Tanner fluid, arXiv:2611.14104, https://arxiv.org/abs/2611.14104
- Foggi Rota, G., Izbassarov, D., Tekriwal, A., & Rosti, M. E., Elastic turbulence in straight confined geometries, arXiv:2609.04617, https://arxiv.org/abs/2609.04617
- Kamil, S., & Hof, B., Inertialess turbulence in viscoelastic pipe flow, arXiv:2609.16492, https://arxiv.org/abs/2609.16492
- Lu, Z., & Hof, B., Multiple states of turbulence at vanishing inertia, arXiv:2602.23498, https://arxiv.org/abs/2602.23498
- Morozov, A., Lellep, M., Capocci, D., & Linkmann, M., Narwhals and their blessings: exact coherent structures of elastic turbulence in channel flows, arXiv:2509.03175, https://arxiv.org/abs/2509.03175
- Beneitez, M., Page, J., Dubief, Y., & Kerswell, R. R., Transition route to elastic and elasto-inertial turbulence in polymer channel flows, Phys. Rev. Fluids 9, 123302 (2024), arXiv:2408.11508, https://arxiv.org/abs/2408.11508
- Lellep, M., Linkmann, M., & Morozov, A., Purely elastic turbulence in pressure-driven channel flows, Proc. Natl. Acad. Sci. U.S.A. 121, e2318851121 (2024), arXiv:2312.08091, https://arxiv.org/abs/2312.08091
- Morozov, A., Coherent structures in plane channel flow of dilute polymer solutions with vanishing inertia, Phys. Rev. Lett. 129, 017801 (2022), arXiv:2201.01274, https://arxiv.org/abs/2201.01274
- Wan, D., Sun, G., & Zhang, M., Subcritical and supercritical bifurcations in axisymmetric viscoelastic pipe flows, J. Fluid Mech. 929, A16 (2021), https://doi.org/10.1017/jfm.2021.852
