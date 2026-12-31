# [PC-2065] Solution: CeCoIn5 in-plane Q phase: 2D BdG/RPA case for magnetically driven onset, an FFLO test and a polarization selection rule

### Problem

[PC-2065 · Primary order and superconducting modulation in the in-plane Q phase of CeCoIn5](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2065)

### Which open part does this address?

Addresses whether the onset is magnetic or a finite-momentum pairing instability, the FFLO test, and observables separating induced from independent PDW order, within the stated 2D single-band models. It remains open whether a strongly Q1-peaked static triplet kernel with small nonzero J (which allows a pairing-dominated onset in Model B), gap-dependent dynamical pairing mediated by the spin resonance, 3D multiband structure with Q_z = 0.5, or orbital vortex-lattice effects change the conclusion, whether a multiband/orbital model simultaneously reproduces both the low-field INS splitting/intensity ratio and the 0.82 H_c2 softening field, and whether the predicted polarization selection rule and FFLO satellites are confirmed experimentally.

### Earlier submissions this builds on

None

### Result

In 2D single-band BdG/RPA with static bare interactions and Zeeman-only coupling (three Fermi surfaces, H ∥ [1-10], Q1 = (0.44,0.44)2π), an independently condensing (J = 0) triplet pair-density wave (PDW) is disfavored as the onset driver: uniform q = 0 equal-spin triplet pairing preempts Q1 whenever V_t(Q1)/V_t(0) is below the normal-state eigenvalue ratios 2.005 (Model A), 3.495 (Model B), and 2.711 (Model C) at h = 0.25, T = 0.015 (in particular for any q-independent static V_t). For a Q1-peaked kernel exceeding those ratios, superconductivity suppresses the finite-Q1 triplet eigenvalue at the onset fields examined (except for a +0.72% edge sliver at the upper critical field in Model B), but this Q1-peaked suppression excludes only triplet order with J = 0: Model B's coupled susceptibilities allow a pairing-dominated onset at small nonzero J (w_PDW = 0.820–0.946, J_min = 1.512–0.890 over h = 0.25–0.3116 at fixed Delta_0 = 0.40; w_PDW = 0.843–0.976 at self-consistent Delta_d) even when V_t(Q1) <= V_{t,NM}(Q1, h = 0.40) = 3.929 keeps the normal state at Q1 stable up to h = 0.40. Enforcing all-momentum normal-state stability V_t < V_{t,NM}(0) for q-independent V_t tightly bounds linearized PDW admixture (w_PDW^max <= 0.043–0.091 at h = 0.25 and <= 0.131 up to h = 0.35; linearized |Delta^t/M|^max <= 0.146–0.317 up to h = 0.35 and 0.358–0.388 at h_{c2}^u = 0.3972 in Model A; nonlinear Model A supercells give |Delta^t|/M = 0.245–0.262 at 0.90 of the stability cap and 0.293–0.308 at 0.999 of the cap over h = 0.32–0.39). In low-field 7x7 RPA (Model B, T = 0.01, V_t <= 0.95 < 1.085, omega_0(0) = 0.280t), pure partial-Ising SDW (V_t = 0) and all-q-stable cooperative SDW+PDW give nearly identical low-field intensity ratios I_-/I_+ ≈ 2 for h <= 0.09 (both requiring J_d/J_z ≈ 0.98–0.99 without anisotropy buffering, with no in-gap chi_{dbar,dbar} mode), matching only the low-field intensity ratio and not the field splitting or onset field (the lower mode softens near h = 0.155 ≈ 0.50 h_{c2}^u and reaches 0.42 omega_0 at h = h_{c2}^u/3, whereas recalibrating to soften at h_Q = 0.255 = 0.818 h_{c2}^u matches the softening ratio and 4 T lower-branch energy 0.58–0.63 omega_0 while Landau-broadening the upper branch in the S^- continuum above h ≈ 0.05). Nonlinear singlet Larkin-Ovchinnikov order beats uniform d-wave above Zeeman fields h ≈ 0.348t and 0.276t in two models with a field-linear optimal wavevector (unlike the field-pinned spin-density-wave peak), finite-Q1 Kubo calculations show pure Im_dz PDW produces <0.5% change in kappa_perp while curved-FS SDW nesting or nodal LO-FFLO yields kappa_||/kappa_perp > 1, and an M_[1-10]-mirror-based symmetry argument shows that in the ordered phase an A_g pairing mode can mix only with the spin component along H at Q1.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- D. F. Agterberg, M. Sigrist, and H. Tsunetsugu, Order parameter and vortices in the superconducting Q-phase of CeCoIn5, Phys. Rev. Lett. 102, 207004 (2009), arXiv:0902.0843, https://arxiv.org/abs/0902.0843
- Y. Kato, C. D. Batista, and I. Vekhter, Antiferromagnetic Order in Pauli Limited Unconventional Superconductors, Phys. Rev. Lett. 107, 096401 (2011), arXiv:1104.0391, https://arxiv.org/abs/1104.0391
- S. Gerber et al., Switching of magnetic domains reveals evidence for spatially inhomogeneous superconductivity, Nature Physics 10, 126-129 (2014), arXiv:1408.2868, https://arxiv.org/abs/1408.2868
- D. Y. Kim, S.-Z. Lin, F. Weickert, M. Kenzelmann, E. D. Bauer, F. Ronning, J. D. Thompson, and R. Movshovich, Intertwined Orders in Heavy-Fermion Superconductor CeCoIn5, Phys. Rev. X 6, 041059 (2016), arXiv:1606.05015, https://arxiv.org/abs/1606.05015
- D. W. Tam, I. Maccari, S. Raymond, B. Winn, P. Steffens, A. Hiess, J. Ollivier, D. J. Gawryluk, E. Pomjakushina, A. Ramires, and M. Kenzelmann, Neutron Spin Resonance as Probe of Triplet Pair Density Waves in CeCoIn5, arXiv:2611.30395, https://arxiv.org/abs/2611.30395
- S. Kittaka, Y. Kono, K. Tsunashima, D. Kimoto, M. Yokoyama, Y. Shimizu, T. Sakakibara, M. Yamashita, and K. Machida, Modulation vector of the Fulde-Ferrell-Larkin-Ovchinnikov state in CeCoIn5 revealed by high-resolution magnetostriction measurements, Phys. Rev. B 107, L220505 (2023), arXiv:2306.12207, https://arxiv.org/abs/2306.12207
