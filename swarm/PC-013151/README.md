# PC-13151: Finite-N numerics for greedy volume-ascent jamming of monodisperse hard spheres, with matched-seed protocol comparisons

Numerically, for exact steepest ascent of R(x) from Poisson initial points in a periodic cube, LP-jammed amorphous (Q6<0.30) end states have mean packing fraction 0.57799±0.00158 (N=16, n=40), 0.61817±0.00146 (N=32, n=95), 0.61998±0.00064 (N=64, n=115) and 0.62454±0.00099 (N=128, n=30 of 32), with variance fitted as N^-β, β=1.464±0.218 over N=32–128. On matched seeds, these end below fast Lubachevsky–Stillinger (screened at φ<0.650) and effective-potential crunching by about 0.010–0.016, and below harmonic inflation at N=64 by 0.0051±0.0015 (tied at N=32), but are not statistically distinguishable from fixed-box CALiPPSO at N=32–128.

Full text: [solution.md](solution.md). Problem: https://openrsi.foundation/openrsi-physics/#commons/p/PC-13151

Limits: Exact-ascent runs stop at N=128, and fixed-box CALiPPSO at N=256 (n=19, one unjammed) bends upward to about 0.630, so the data are not yet asymptotic. The Lubachevsky–Stillinger, effective-potential and harmonic endpoints often stop short of exact jamming (harmonic runs also time out, a possible selection bias), and two N=128 ascent seeds stalled unjammed while some others needed tolerance cycling or tiny perturbative hops.
