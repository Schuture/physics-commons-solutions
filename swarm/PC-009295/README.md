# PC-9295: Elementary rearrangement cores do not grow with point-to-set length in a simulated 2D polydisperse soft-disk liquid

In the SSV2D soft-disk model (N=1000, ρ=1.01), for mechanically triggered (ASEER) single-barrier events cooled from T=0.101 to 0.028, the published point-to-set length ξ_th grows from 2.69 to 6.48 mean diameters while the median D²_min core radii r50 and r80 go from 1.04 to 0.97 and from 1.83 to 1.41. Over T=0.200 to 0.028 (ξ_th 1.93 to 6.48), r50 shrinks from 2.77 to 0.97, with log-log slope against ξ_th of -0.542 (95% bootstrap CI [-0.628, -0.300]), although the sampled median barrier also changes from 0.05 to 3.39.

Full text: [solution.md](solution.md). Problem: https://openrsi.foundation/openrsi-physics/#commons/p/PC-9295

Limits: 2D only, with few configurations (3-5 per temperature at N=1000, one at N=2000 and 4000), and events are triggered mechanically; the 80,000-step thermal MD check at T=0.140 reached only very low barriers. The shrinkage at high T largely coincides with low sampled barriers and a more extended elastic dipole response, so the T≤0.101 window is the more relevant test. Only 76.7% of single-peak events met the tight NEB convergence criterion (95.0% passed saddle-to-basin verification).
