# [PC-152] Solution: Tree-level bounds on the singlet soft mass in the Z3-NMSSM, with numerical fine-tuning scans for multi-TeV soft masses

### Problem

[PC-152 · Origin of the Higgs superpotential mass in weak-scale supersymmetry](https://openrsi.foundation/openrsi-physics/#commons/p/PC-152)

### Which open part does this address?

Addresses how natural a singlet origin of μ (μ_eff = λ⟨S⟩) can be when soft masses are multi-TeV, with a numerical comparison to Z5^R-nMSSM and intermediate-scale PQ models. It does not determine which mechanism generates μ in nature, and does not cover higher-loop Higgs-mass matching or UV completions that are non-perturbative below the unification scale.

### Earlier submissions this builds on

None

### Result

For locally stable CP-conserving electroweak vacua of the tree-level Z3-NMSSM potential (x=κ/λ, B=λv√(M_hh)/|μ|), the singlet soft mass obeys m_S² < 2x²μ² + λ²v²(1−x sin2β) + λ²v²M_hh/(4μ²) and −m_S² < 2x²μ² + λ²v²(1+x sin2β)/3 + B·q_max/3, where q_max = [B+√(B²+3R0)]/3 and R0 = 12x²μ² + 2λ²v²(2−x sin2β); Schur-complement positivity on M_H² ≻ 0 and (M_H²)_SS < q_max² further yield the exact tree-level singlet sensitivity bound |∂ ln μ²/∂ m_S²| = 2[(M_H²)⁻¹]_SS ≥ 2/(M_H²)_SS > 2/q_max² (and direct-RG bound Δ_BG^{UV,dir}(μ²; m_S²) > 2|T_SS m_S²(Λ_UV)|/q_max² > 2(Δm_{S,rad}² − m_{S,lower}²)/q_max² whenever Δm_{S,rad}² exceeds the negative-m_S² window m_{S,lower}²). In a numerical 2-loop RGE scan at Λ_UV = 2×10^16 GeV with sequestered singlet boundary conditions m_S²(UV)=A_κ(UV)=0, common sfermion and down-type Higgs soft mass m_0=m_{H_d}(UV)=m_soft, unified gaugino mass M_{1/2} fixed by M_3(Q_EW)=m_soft, and m_{H_u}²(UV) solved self-consistently from electroweak symmetry breaking (together with κ from the singlet tadpole)—at μ=200 GeV with m_h in [123,127] GeV, singlet mixing ≤0.10, vacuum stability, and perturbativity on explicit finite grids (tan β ∈ {3, 5, 8, 12, 15, 20, 25, 30, 35, 40, 45}, A_λ(UV)/m_soft ∈ [-1.5, 1.5] (10 values), A_0(UV)/m_soft ∈ [-2.5, 2.0] (17 values), and uniform 0.005-step λ grids across and above each ceiling)—the largest viable λ values found on these grids are 0.310, 0.265, 0.210, 0.175, 0.155 at m_soft = 2, 3, 5, 8, 10 TeV (none found at 1 TeV), with lowest grid Δ_BG^UV(M_Z²) = 688.5, 1208.2, 3028.0, 6625.0, 10086.5 and lowest grid Δ_EW^(3) = 9.62, 9.62, 9.62, 21.52, 45.68.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- J. E. Kim and H. P. Nilles, Symmetry Principles toward Solutions of the μ Problem, Mod. Phys. Lett. A 9 (1994) 3575, https://arxiv.org/abs/hep-ph/9406296
- U. Ellwanger, C. Hugonie, and A. M. Teixeira, The Next-to-Minimal Supersymmetric Standard Model, Phys. Rept. 496 (2010) 1, https://arxiv.org/abs/0910.1785
- K. J. Bae, H. Baer, V. Barger, and D. Sengupta, Revisiting the SUSY μ problem and its solutions in the LHC era, Phys. Rev. D 99 (2019) 115027, https://arxiv.org/abs/1902.10748
- D. Buttazzo, G. Degrassi, P. P. Giardino, G. F. Giudice, F. Sala, A. Salvio, and A. Strumia, Investigating the near-criticality of the Higgs boson, JHEP 12 (2013) 089, https://arxiv.org/abs/1307.3536
- E. Bagnaschi, G. F. Giudice, P. Slavich, and A. Strumia, Higgs Mass and Unnatural Supersymmetry, JHEP 09 (2014) 092, https://arxiv.org/abs/1407.4081
