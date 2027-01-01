# [PC-11271] Solution: Fusion-alpha wall loads in ITER Q=10 thermal quenches: test-particle estimates with synthetic stochastic magnetic fields

### Problem

[PC-11271 · Extra first-wall heating by fusion alpha particles during burning-plasma disruptions](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11271)

### Which open part does this address?

Addresses the fraction, timing and spatial concentration of alpha heating of the wall in an ITER Q=10 thermal quench, for parameterized field families only. It remains open which field topology and amplitude a real disruption produces (self-consistent 3D MHD), and the effects of alpha-driven Alfvén eigenmodes, 3D wall structure and partially ionized impurities.

### Earlier submissions this builds on

None

### Result

In a test-particle model of ITER Q=10 (standing alpha energy 30.88 MJ, bulk thermal energy 351.5 MJ, prescribed divergence-free synthetic fields, t_TQ=1.5 ms, 6 ms runs, smooth axisymmetric wall of area 811.8 m² with 676.3 m² main-chamber first wall), global n=1–5 stochasticity at δBr/B0=1e-2 sends 26.73±0.22% (8.26 MJ; seed 42, N=48,000) of the alpha energy to the wall (converged five-seed phase ensemble N=6,000–48,000: 30.39±4.56%, 9.40±1.41 MJ), with 79.5% of the lost energy arriving within t_TQ and 82.1% (five-seed mean 83.2±1.6%) striking the main-chamber first wall, while core-only stochasticity up to 2% gives zero wall loss and global 2e-2 gives 54.86±0.58% (16.98 MJ, N=8,000). Whole-wall-averaged alpha fluence is 0.0102 MJ/m² for seed 42 (2.35% of the 0.433 MJ/m² whole-wall bulk average; five-seed mean 0.0116±0.0017 MJ/m², 2.68±0.40%; global 2e-2: 0.0209 MJ/m², 4.83%). At N=48,000 (seed 42), peak alpha fluence converges at stated physical averaging areas to 0.304±0.018 MJ/m² on 1.00 m² equal-area bins (k=379 markers, unbiased split-half CV 0.304±0.018, 0.0% bias; 36×18 [1.23 m²]: 0.263±0.014, k=525; five-seed mean 0.349±0.048 at 1.00 m²) and 0.486±0.045 MJ/m² on 0.25 m² equal-area bins (k=137, CV 0.486±0.045, 0.0% bias; 72×36 [0.31 m²]: 0.496±0.038, k=245, CV 0.455±0.039; five-seed mean 0.516±0.067 on 72×36 and 0.577±0.080 at 0.25 m²), whereas the 144×72 grid (0.068 m², near the 2ρ_α=0.10 m FLR floor) remains unconverged (0.689±0.105, k=49, CV 0.428±0.077, +61% bias). Compared like for like on identical 0.25–1.23 m² bins under the same stochastic field, alpha peaks are 2.1–3.1% (five-seed range 2.1–4.0%; global 2e-2: 3.9–4.2%) of an unmitigated conductive bulk-TQ proxy (10.55–19.77 MJ/m²); against a 90%-radiatively mitigated first-wall load (0.70–1.17 MJ/m² for radiation peaking 1.5–2.5, plus 10% residual conducted 1.06–1.98 MJ/m²), mitigated alpha peaks (ne_post=1e21 m⁻³ D, N=8,000: 0.291±0.041 MJ/m² at 1.00 m², 0.433±0.100 MJ/m² at 0.25 m²) remain below both bulk peaks (28% of 10% conducted, 31–46% of PF_rad=2.0 radiated) while forming a non-negligible localized additive first-wall load.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- A. Lier et al. (2023), arXiv:2301.07470v2, https://arxiv.org/abs/2301.07470
- S. J. Zweben et al. (1999), Nucl. Fusion 39, 1097-1109, https://stewartzweben.com/Papers/ZwebenNF99.pdf
- V. A. Izzo et al. (2011), Nucl. Fusion 51, 063032
- Campbell et al. (2025), Nucl. Fusion 65, 093002
- A. Loarte et al. (2007), Nucl. Fusion 47, S203-S263
- M. Lehnen et al. (2015), J. Nucl. Mater. 463, 39-48
