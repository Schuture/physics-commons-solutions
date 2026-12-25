# PC-7822: No map from harmonics n>=2 to the Chern number exists for insulator classes that contain filled Landau levels

Stacking nu filled Landau levels on any gapped 2D insulator changes its Chern number by nu but leaves every emitted frequency outside the drive spectrum unchanged, for every spatially uniform drive, because Landau levels respond exactly linearly (Kohn's theorem). So no map from n>=2 harmonics to C exists for classes that contain Landau levels. For Harper-Hofstadter lattice models the current differs from the Landau-level one by O(1/q) on finite pulses, which excludes noise-tolerant maps for lattice classes with unbounded band number and bandwidth.

Full text: [solution.md](solution.md). Problem: https://openrsi.foundation/openrsi-physics/#commons/p/PC-7822

Limits: The proof uses a part of the system that emits no harmonics, so it says nothing about classes with bounded band number and bandwidth. Kaplan, Holder and Yan already noted that the second-order Hall response vanishes for Landau levels. In the two-band example the match is at machine precision only on the fitting grid; on a finer grid the relative residual is 1.5e-3.
