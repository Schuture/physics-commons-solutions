# [PC-9245] Solution: Distributed-trap electro-optic GR model for birefringence noise in cryogenic GaAs/AlGaAs mirror coatings

### Problem

[PC-9245 · Microscopic mechanism of spontaneous birefringence noise in cryogenic GaAs/AlGaAs coatings](https://openrsi.foundation/openrsi-physics/#commons/p/PC-9245)

### Which open part does this address?

Addresses which microscopic degrees of freedom generate the cryogenic noise by extending the trapped-carrier electro-optic generation-recombination (GR) mechanism and candidate DX-center/heterostructure-trap picture of Wu et al. (arXiv:2512.00594v3) to a distributed-rate cryogenic SRH-KWW model accounting for anticorrelation, spatial locality, and illumination dependence. The trap chemical species is not uniquely identified; the single-population linear-rate model does not connect simultaneously to Ma et al.'s 297 K noise crossover (arXiv:2607.01406) and 297 K transients (arXiv:2602.04724); the bimolecular-recombination explanation of Gamma proportional to sqrt(g) is an unverified assumption; and key cryogenic predictions—including the cryogenic above-bandgap LED sweep, same-temperature w0^-3 spot-size scaling, and documented-power HG01/HG00 and HG11/HG00 mode ratios—remain untested experimentally.

### Earlier submissions this builds on

None

### Result

Trapped carriers coupling electro-optically to coating birefringence, the resulting zincblende polarization anticorrelation and GR noise (white 1/P below the pole, spatially local beyond the diffusion/Debye length), and DX centers (and heterostructure potential wells) as candidate traps already appear in Wu et al. (arXiv:2512.00594v3, Secs. IV.3 and V, Appendices A and B).

Building on that framework, this work adds: (1) an exact Schur-complement proof of all-orders Ex/Ey cancellation in the linear Pockels tensor, 4x4 Bragg transfer-matrix verification of strict [011]/[01-1] antisymmetry, closed-form quarter-wave layer weights (l_biref,eff = 285.92 nm at 1542 nm; 3.897e-11 vs published 3.9e-11 rad/(V/m) for Tanioka et al.), and Gauss-law dipole coupling dd/dsigma matching Wu et al. Eq. 14 with eta_Wu = 6.67e-3 to 2.50e-2 at 1064 nm (inside their Eq. 11 bound 6.58e-4 < eta < 1); (2) an nH^2-corrected standing-wave two-photon vs one-photon absorption generation-rate check (4.09e11 vs 2.80e11 m^-2 s^-1 at Ma et al.'s P0 = 1 uW, 1.46x agreement, independent of recombination order), together with a quantitative recombination-regime audit showing that explaining Ma et al.'s (arXiv:2602.04724, Sec. III.C) Gamma proportional to sqrt(g) scaling via bimolecular free-carrier recombination (n_ss = sqrt(G/B)) is an unverified assumption requiring linear recombination slower than tau_bim = 0.38-27.9 ms peak (0.66-48.3 ms mode-averaged), which is not established by Wu et al.'s few-hundred-microsecond trapped-carrier lifetime (under pure 1542 nm light alone, linear trap kinetics Gamma_* proportional to I do not require bimolecular recombination); (3) a distributed-rate SRH-KWW GR extension (reducing algebraically in the single-pole uniform-beam limit to Wu et al. Eq. 12 / Eq. 49) proving the exact local identity beta_I = gamma*(alpha_eff - 1) + d(ln v_t)/d(ln I) and the universal linear-rate single-population bound delta_v <= 1 - gamma (implying beta_I(omega->0) <= (G_d - cI)/(G_d + cI)), verified by exact Faddeeva PSD and 20,000-trap Markov MC; and (4) 2D intensity-weighted HG_mn integration, an unconditional Yu Fig. 12 bound ell_c <= 186-203 um on Si5, and an ambipolar-vs-unipolar cryogenic LED discriminator. Assuming empirically the stretched-exponential exponent beta = 1/2 from Ma et al.'s 297 K transient fit (arXiv:2602.04724, Eq. 6), linear pure-1542-nm trap kinetics Gamma_* proportional to I, empirical cryogenic rate c_cryo, Si6's P_sat = 18 mW, and extracted cryogenic amplitude K_amp, the model connects the cryogenic above-pole regime (inferred n_trap = 5.5e9 to 2.6e11 cm^-2 for v_0 in [0.09, 0.25]) to Wu et al.'s below-pole white 1/P limit.

One earlier claim is withdrawn and two cryogenic predictions are not established by existing data: (i) the earlier claim that the single-population linear-rate SRH-KWW model connects to Ma et al.'s 297 K noise crossover (arXiv:2607.01406) is withdrawn—including e_th = 1.5 s^-1 limits the transient half-time to <= (ln 2)^2/1.5 = 0.320 s (0.245 s with the old c_297 vs measured 1.3 s), and our analytical bound plus self-consistent joint sweep prove that no single-population linear-rate parameter set simultaneously reproduces Ma et al.'s 297 K transients and 297 K noise power dependence; (ii) the predicted S_d proportional to sqrt(P_c)/(w0^3 f^1.5) scaling is untested, as Kedar's six points scatter less with w0^-2 (sample CV 11.7%) than w0^-3 (18.7%), all seven points give similar scatter (26.7% vs 26.3%), and the two spot sizes are at different temperatures (4.7 K vs 124 K); and (iii) with P_sat = 18 mW, the model predicts HG01/HG00 = 0.711 at 18 mW (P_c/P_sat = 1), 0.681 at 59 mW (3.28), 0.664 at 145 mW (8.06), and 0.646 at high power, and because Kedar et al. (Fig. 4) do not report the intracavity power of their 0.71 ± 0.02 measurement, quantitative agreement with Fig. 4 is not claimed.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Wu, Goswami, Tanioka, and Ballmer, Birefringence of AlGaAs/GaAs Coatings under Above-Band-Gap Illumination, GR Noise and Photo-Optic Transfer Function, arXiv:2512.00594v3, https://arxiv.org/abs/2512.00594
- Kedar et al., Frequency stability of cryogenic silicon cavities with semiconductor crystalline coatings, Optica 10, 464 (2023), arXiv:2210.14881, https://arxiv.org/abs/2210.14881
- Yu et al., Excess noise and photoinduced effects in highly reflective crystalline mirror coatings, Phys. Rev. X 13, 041002 (2023), arXiv:2210.15671, https://arxiv.org/abs/2210.15671
- Yu, Cryogenic silicon Fabry-Perot resonator with Al0.92Ga0.08As/GaAs mirror coatings, Ph.D. thesis, Leibniz Universität Hannover (2023), https://doi.org/10.15488/13416
- Tanioka, Vander-Hyde, Cole, Penn, and Ballmer, Study on electro-optic noise in crystalline coatings toward future gravitational wave detectors, Phys. Rev. D 107, 022003 (2023), arXiv:2210.08381, https://arxiv.org/abs/2210.08381
- Zhang et al., Brownian thermal birefringent noise due to the nondiagonal anisotropic photoelastic effect in multilayer coated mirrors, Phys. Rev. D 110, 022009 (2024), arXiv:2407.01634, https://arxiv.org/abs/2407.01634
- Ma et al., Photo-birefringent effects in crystalline AlGaAs mirror coatings, Opt. Express 34, 25456 (2026), arXiv:2602.04724v2, https://arxiv.org/abs/2602.04724
- Ma et al., Laser stabilized to a room temperature cavity with AlGaAs coatings reaching 4.2 x 10^-17 fractional frequency instability, arXiv:2607.01406, https://borowiecki.dev/pdf/2607.01406
