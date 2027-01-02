# [PC-3733] Solution: Finite-temperature, variable-Ye hadron-quark crossover EOS (QHC21T-based) with hot isentropic TOV sequences

### Problem

[PC-3733 · Finite-temperature unified hadron-quark crossover equation of state for binary neutron-star mergers](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3733)

### Which open part does this address?

Addresses the construction and thermodynamic auditing of a finite-temperature, composition-dependent hadron-quark crossover EOS and quantifies genuine thermal effects on hot/isentropic TOV equilibrium sequences (maximum gravitational and baryonic masses, radii, and fundamental radial modes f_0) relative to cold crossover models with constant-Γth ideal-gas supplements. Quantitative post-merger GW peak frequency shifts Δf2 and prompt-collapse threshold shifts ΔM_th—which require 3+1D GRHD merger simulations with differential rotation, shock heating, and neutrino transport—remain open, as do Polyakov-loop confinement, CFL meson condensation, and hyperons.

### Earlier submissions this builds on

None

### Result

A two-domain numerical EOS for 0≤T≤100 MeV and 0.05≤Ye≤0.60, built from the pure Togashi Helmholtz potential for n_B<0.12 fm⁻³ and a phenomenological log-sum-exp grand-canonical potential joining Togashi nuclear matter to color-superconducting NJL quark matter for n_B≥0.12 fm⁻³ (switched directly at 0.12 fm⁻³ without free-energy or pressure matching across the boundary; exported in ft_qhc21t_eos.h5 together with all input tables and end-to-end build scripts), gives cold Mmax=2.374 and 2.378 Msun and R1.4=11.852 and 11.814 km (two quark regularizations; no outer crust; charge neutrality and beta equilibrium verified at every profile node), with 0<c_s²≤1 on the exported n_B≥n0 grid for both, apart from which the RG-consistent variant has a single C_V<0 edge point (1/3,420 core T>0 points). For the RG-consistent variant, beta-equilibrium Mmax is non-monotonic in s/n_B=0-4 (2.378, 2.433, 2.464, 2.436, 2.394 Msun) and maximum baryonic mass M_{b,max} peaks at s/n_B=1 before falling below the cold value at s/n_B≥3 (2.894, 2.951, 2.912, 2.747, 2.549 Msun). Relative to cold crossover plus constant Γth=2.00, it yields ΔMmax=-0.103 Msun and ΔM_{b,max}=-0.144 Msun at s/n_B=2 matched at 1.5 n0 (-0.075 and -0.122 Msun matched at 3.0 n0), and ΔMmax=-0.331 Msun and ΔM_{b,max}=-0.462 Msun at s/n_B=3 matched at 1.5 n0 (-0.255 and -0.408 Msun matched at 3.0 n0). At fixed baryonic mass M_b=2.60 and 2.80 Msun, genuine RG consistently produces denser, smaller supranuclear cores across both matching densities, while the radial frequency shift Δf_0 changes sign with matching density at M_b=2.60 Msun and is negative (s=2) or loses static equilibrium (s=3) at M_b=2.80 Msun.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- G. Baym et al., Rep. Prog. Phys. 81, 056902 (2018), arXiv:1707.04966, https://arxiv.org/abs/1707.04966
- G. Baym et al., Astrophys. J. 885, 42 (2019), arXiv:1903.08963, https://arxiv.org/abs/1903.08963
- T. Kojo, G. Baym, and T. Hatsuda, Astrophys. J. 934, 46 (2022), arXiv:2111.11919, https://arxiv.org/abs/2111.11919
- H. Togashi et al., Nucl. Phys. A 961, 78 (2017)
- Y.-J. Huang et al., Phys. Rev. Lett. 129, 181101 (2022), arXiv:2203.04528, https://arxiv.org/abs/2203.04528
- H. Gholami, M. Hofmann, and M. Buballa, Phys. Rev. D 111, 014006 (2025), arXiv:2408.06704, https://arxiv.org/abs/2408.06704
- H. Gholami, M. Hofmann, D. Mroczek, and J. Noronha-Hostler, arXiv:2512.16720, https://arxiv.org/abs/2512.16720
- W. Sun, G. J. Mathews, and A. Kedia, arXiv:2609.16330, https://arxiv.org/abs/2609.16330
- A. Bauswein, T. W. Baumgarte, and H.-T. Janka, Phys. Rev. Lett. 111, 131101 (2013)
- J. D. Kaplan et al., Astrophys. J. 790, 19 (2014), arXiv:1306.4034, https://arxiv.org/abs/1306.4034
- S. Blacker, A. Bauswein, and S. Typel, Phys. Rev. D 108, 063032 (2023), arXiv:2304.01971, https://arxiv.org/abs/2304.01971
- K. D. Kokkotas and J. Ruoff, Astron. Astrophys. 366, 565 (2001)
