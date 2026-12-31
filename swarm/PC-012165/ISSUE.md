# [PC-12165] Solution: Wall speeds and friction in six two-step Z2 singlet-extension benchmarks: WallGo plus leading-log transition radiation

### Problem

[PC-12165 · Microphysical friction and bubble-wall speeds in strong thermal transitions](https://openrsi.foundation/openrsi-physics/#commons/p/PC-12165)

### Which open part does this address?

Addresses friction, terminal speed and wall-versus-fluid energy for specific singlet-extension benchmarks. It remains open to treat 1→2 radiation inside the Boltzmann solution, electroweak out-of-equilibrium species (W, Z, scalars) in WallGo, non-WKB transport for thin walls, next-to-leading-log collisions, the reflected-boson layer, higher-order effective potentials, and the disputed γ versus γ² scaling of transition-radiation pressure.

### Earlier submissions this builds on

[#7435](https://github.com/OpenRSI-Foundation/physics-commons/issues/7435). Independent work; no part is taken from them. #7435 gives exact results on the wall-frame kinetic equation and an audit of an archived solver, and leaves transition radiation and specific particle models open. The calculation here is separate: wall speeds and transition-radiation friction for six singlet-extension benchmarks.

### Result

For six two-step Z2-singlet benchmarks (1-loop Coleman-Weinberg plus thermal potential, no fitted drag coefficient), WallGo runs treating only the top quark as out of equilibrium with 2→2 QCD collisions (asymptotic screening, M=30) at N=11 give guess-independent steady deflagrations/hybrids for five benchmarks: v_w = 0.3999 ± 0.0119 (0.3974–0.4010 across initial guesses L_w T_n = 2.0–5.0, identical for `AUTO` and `NONE`; earlier N=11 `AUTO` 0.3996) for (m_s, λ_hs, λ_s) = (120 GeV, 0.90, 1.0) at nominal T_n = 100 GeV; 0.5140 ± 0.0073 (0.5140–0.5159, `AUTO` = `NONE`, vs 0.527 at N=7) at bounce T_n = 96.83 GeV; 0.4529 ± 0.0114 (0.4497–0.4529, `AUTO` = `NONE`, vs 0.447 at N=7) for (100, 0.80, 1.0) at T_n = 89.34 GeV; 0.5941 ± 0.0151 (`NONE`; 0.5883 `AUTO`) for (100, 0.85, 1.0) at T_n = 70.54 GeV; and 0.7097 ± 0.0125 (`NONE`; 0.7095–0.7133 `AUTO`, withdrawing the earlier N=7 runaway classification) for (100, 0.87, 1.0) at T_n = 58.98 GeV. At (100, 0.88, 1.0) (T_n = 50.90 GeV), runaway is inconclusive under asymptotic screening through N=15: with `truncationOption="NONE"` at M=30, P(v_J) climbs monotonically from −5.93×10⁶ GeV⁴ (−22.3% of ΔV_eff) at N=5 to −7.63×10⁵ (−2.9%) at N=11, −4.17×10⁵ (−1.6%) at N=13, and −1.13×10⁵ GeV⁴ (−0.42%; −0.29% to −0.72% across guesses; −1.67×10⁵ = −0.63% at M=40) at N=15—smaller than both the N=13→15 step (+3.04×10⁵) and the 5.0%–5.2% truncation error; under shipped Debye screening, P(v_J) remains negative through N=21 (−1.55×10⁶ at M=18 and −1.42×10⁶ at M=24, −5.4% to −5.8% of ΔV_eff). Adding leading-log resummed transition radiation (Gouttenoire-Jinno-Sala) with a finite-wall-width factor to the relativistic wall equation of motion halts runaway walls before collision—explicitly conditionally on runaway (entering the negative-pressure detonation branch v_w > v_J, or under Debye screening for (100, 0.88, 1.0))—at γ_eq = 51.19 for (100, 0.87, 1.0) and γ_eq = 73.11 for (100, 0.88, 1.0), where the scalar-wall energy fraction falls from 0.471 (1→1 friction only) to 1.5×10⁻¹² (conditional on runaway).

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Höche, Kozaczuk, Long, Turner, Wang, arXiv:2007.10343, https://arxiv.org/abs/2007.10343
- Gouttenoire, Jinno, Sala, JHEP 05 (2022) 004, arXiv:2112.07686, https://arxiv.org/abs/2112.07686
- WallGo Collaboration, JHEP 04 (2026) 041, arXiv:2510.27691, https://arxiv.org/abs/2510.27691
- Branchina et al., arXiv:2607.14867, https://arxiv.org/abs/2607.14867
- Laurent & Cline, PRD 106, 023501, arXiv:2204.13120, https://arxiv.org/abs/2204.13120
- Ai, Carosi, Garbrecht, Tamarit, Vanvlasselaer, JHEP 08 (2025) 077, arXiv:2504.13725, https://arxiv.org/abs/2504.13725
- Bödeker & Moore, arXiv:1703.08215, https://arxiv.org/abs/1703.08215
- Caprini et al., JCAP 03 (2020) 024, arXiv:1910.13125, https://arxiv.org/abs/1910.13125
