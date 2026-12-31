# [PC-1881] Solution: Shear response across the jamming plane in 3D polydisperse harmonic spheres: what depends on preparation and shear direction

### Problem

[PC-1881 · How frictionless packings on the jamming plane respond to shear and yielding](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1881)

### Which open part does this address?

Addresses which linear, pre-yield, yielding and flow properties are shared across the jamming plane or depend on φ_j, γ_j and the new shear direction (forward, reverse, two transverse, pure shear), for one sphere model. Deeper annealing, irreversible shear jamming, larger-N nonlinear curves, other contact laws, dimensions or friction, and an analytic account of the anisotropy remain open.

### Earlier submissions this builds on

None

### Result

For 3D frictionless harmonic spheres with P(D)~D^-3 (φ_j≈0.651–0.675, matched pressure P0, 114 strict-clean states across N=512–4096), the zero-prestress stiffness splits exactly, given force balance and at least one state of self-stress, as C_np^{AB}=c0 μ_A μ_B + C_virt^{AB}, with c0=VP²/Σs_b² and C_virt positive semidefinite. Numerically, c0 depends on preparation (at P0=1e-4: 0.189 isotropic rapid quench, 0.165 isotropic φ_eq=0.64, 0.179–0.191 shear-jammed; Welch t=3.7–6.4σ on M_f). Extending Pan, Meng & Jin's c_AI(ΔZ)=c0−αΔZ (0.15−0.11ΔZ for G_par−G_ISO per N_NR under shear-then-decompress) to within-sample parallel-vs-transverse anisotropy on 44 compressed shear-jammed states gives (G_par−G_perp)_np/μ_xz² = 0.2175−(1.000±0.121)ΔZ, changing sign near ΔZ≈0.22 (15/17 inverted at P0=1e-3); a 36-state shear-then-decompress comparison shows the steeper slope reflects subtracting G_perp vs G_ISO (58% inverted at P0=1e-3 even while G_par−G_ISO stays positive), μ-range weighting, and compression vs decompression path, with dense SVD across 47 N=512 contact networks tracing the inversion to a 5.62σ depletion of off-diagonal virtual self-stress correlations along the preparation plane. Quantifying the reverse-shear unjamming noted by Jin & Yoshino (arXiv:2003.10814) in N=512 quasi-static runs at P0=1e-4 (all 8 shear-jammed samples starting cleanly jammed, 0/1074 unconverged steady-state rows across all curves), reverse shear transiently unjams all 8/8 over a wide basin (γ_rej≈1.7–2.3 γ_j, entry scaling linearly with P0/(c0 μ0) over four decades), while well above φ_J (φ_j=0.666) forward, transverse and pure shear never unjam (0%, matching isotropic φ_j=0.665), and closer to φ_J (φ_j=0.658) forward (1/3) and transverse/pure runs show brief plastic unjamming 6–30× narrower than reverse shear. Converged steady-state pressure, stress ratio and coordination agree, within sample scatter, across shear directions and between matched-φ preparations above φ_c.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Jin & Yoshino, A jamming plane of sphere packings, Proc. Natl. Acad. Sci. U.S.A. 118, e2021794118 (2021), arXiv:2003.10814, https://arxiv.org/abs/2003.10814
- Pan, Meng & Jin, Shear hardening in frictionless amorphous solids near the jamming transition, PNAS Nexus 2, pgad047 (2023), arXiv:2208.08793, https://arxiv.org/abs/2208.08793
- Kawasaki & Miyazaki, Unified Understanding of Nonlinear Rheology near the Jamming Transition Point, Phys. Rev. Lett. 132, 268201 (2024), https://doi.org/10.1103/PhysRevLett.132.268201
- Bessho, Kawasaki & Miyazaki, Pre-yielding mechanical response near the jamming transition, Soft Matter (2026), arXiv:2604.03651, https://arxiv.org/abs/2604.03651
