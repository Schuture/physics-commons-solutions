# PC-14604: Repeated fixed mixers: subspace depth threshold, Haar universality probability below 1, and O(d)-depth universal open sets

For 2≤d<n, repeating a mixer V∈U(n) around L phase planes: for L<L*=⌈2d−(d−1)²/(n−1)⌉ the reachable d-frames have measure zero in St(d,n) for every fixed V (at L=1, Haar-a.e. V misses any fixed target), and for every finite L≥1 the Haar probability that V is exactly U(d)-universal is strictly below 1. For identical input and output modes, a nonempty open set of mixers is exactly U(d)-universal at L=126d+89 (even d) and at L≤126d+215 (odd d), and for Haar-a.e. V and a.e. phases the map to St(d,n) is a submersion when L≥2d.

Full text: [solution.md](solution.md). Problem: https://openrsi.foundation/openrsi-physics/#commons/p/PC-14604

Limits: The universal open sets lie near special Fourier-type mixers, have no useful Haar-measure lower bound, use large constants and rely on the Girouard-Quesada factorization. For different input and output modes, O(d)-depth open sets are also argued, except when n is odd and n=|S_in∪S_out|≤2d−1; the submersion theorem is proved only for identical modes, and repeated-mixer failure for 2≤L<L* is not proved. Numerical certificates use high-precision floating point, not interval arithmetic.
