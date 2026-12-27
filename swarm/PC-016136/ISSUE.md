# [PC-16136] Solution: Heating-induced length scales in 2D simulated glasses: none mesoscopic for MD liquid-cooled states; liquid pockets in deeper states

### Problem

[PC-16136 · Mesoscopic transformation length scales when conventional liquid-cooled glasses are heated into the liquid](https://openrsi.foundation/openrsi-physics/#commons/p/PC-16136)

### Which open part does this address?

It addresses whether liquid-cooled glasses transform with a mesoscopic length, giving a negative answer only for MD-accessible cooling rates in this 2D model, plus a conditional extrapolation (not simulation or measurement) of pocket spacings of about 5.5-138 nm for indomethacin and toluene at T_g+40 K under flash heating. The answer for real laboratory liquid-cooled glasses remains open, including 3D simulations and direct experimental measurement.

### Earlier submissions this builds on

None

### Result

In MD of a 2D polydisperse soft-disk model (pressure 2.31, no swaps on cooling or heating), glasses cooled at rates 3e-5 to 1e-2 and heated isothermally or by linear ramps (heating-to-cooling rate ratio up to 100) showed no mesoscopic transformation length: isothermal chord lengths were 3.76-4.98 particle diameters (σ) (0.93-1.06× equilibrium, isothermal Avrami n_av = 0.92-1.39), ramp chord lengths were 3.80-4.88σ (1.07-1.21× equilibrium, apparent n_av = 4.93-7.83 from non-isothermal acceleration), matched common-x_l pocket spacings (x_l = 0.05, 0.10, 0.20) matched equilibrium (0.89-1.17×) and uncorrelated dilution controls, and at N=16384 (T_h=0.14) multi-seed averages matched or stayed near N=16384 equilibrium across all four S_4(q) fit choices (cooling rate 1e-3, 3 seeds: 2.10-3.39σ vs 2.05-3.16σ, 1.02-1.13×; cooling rate 1e-4, 2 seeds: 2.58-4.34σ, 1.25-1.45×; original single-seed 1e-3 log DP 2.11±0.27σ vs 2.71±0.27σ, linear DP 3.28±0.75σ vs 4.49±0.54σ). Deeper glasses prepared with swap Monte Carlo (not liquid-cooled) and heated by pure MD showed a crossover to separated liquid pockets near t_99/τ_B = 10-11 (all three crossover states resolved at N=16384 with 2.0-4.9× equilibrium four-point lengths across all four fits), with N=16384 enhancement at fictive temperature 0.035 and T_h=0.16 surviving all finite S_4(q) fit choices (original: log DP 14.66±2.63σ vs 2.01±0.17σ [7.3×], linear DP 10.75±0.73σ vs 2.33±0.20σ [4.6×], linear OZ 20.22±2.89σ vs 3.41±0.32σ [5.9×]; 3-seed verification: log DP 13.01±2.36σ [6.9×], linear DP 6.67±0.63σ [2.7×], linear OZ 9.88±1.46σ [2.7×], cage-relative 9.1-11.0×) and matched-x_l pocket spacings of 16.70σ, 15.68σ, and 14.56σ at x_l = 0.05, 0.10, and 0.20 (1.54×, 2.04×, and 2.54× equilibrium).

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Hocky, Berthier & Reichman, J. Chem. Phys. 141, 224503 (2014), arXiv:1409.6730, https://arxiv.org/abs/1409.6730
- Rodríguez-Tinoco, Ràfols-Ribé, González-Silveira & Rodríguez-Viejo, Sci. Rep. 6, 35607 (2016), PMC5073287, https://pmc.ncbi.nlm.nih.gov/articles/PMC5073287/
- Vila-Costa, Gonzalez-Silveira, Rodríguez-Tinoco, Rodríguez-López & Rodríguez-Viejo, Nat. Phys. 19, 114 (2023), arXiv:2301.03506, https://arxiv.org/abs/2301.03506
- Ruiz-Ruiz, Vila-Costa, Bar et al., Nat. Phys. 19, 1509 (2023), arXiv:2301.08458, https://arxiv.org/abs/2301.08458
- Herrero, Scalliet, Ediger & Berthier, PNAS 120, e2220824120 (2023), arXiv:2210.04775, https://arxiv.org/abs/2210.04775
- Herrero, Ediger & Berthier, J. Chem. Phys. 159, 114504 (2023), arXiv:2304.12039, https://arxiv.org/abs/2304.12039
- Chacko, Landes, Biroli, Dauchot, Liu & Reichman, Phys. Rev. X 14, 031012 (2024), arXiv:2312.15069, https://arxiv.org/abs/2312.15069
- Berthier et al., J. Stat. Mech. (2019), arXiv:1811.12837, https://arxiv.org/abs/1811.12837
