# PC-7272: Exact satisfaction for arbitrary MDS Max-LINSAT at lower rates than known: R ≥ 0.661 at list density ρ=1/2

Using a split weighted Johnson–Chernoff bound combined with the MDS Brascamp–Lieb inequality, with interval-arithmetic certificates, the paper shows that every [n,k] MDS code over F_{p^e} (p→∞) with rate R ≥ R_0(ρ) and 1−R = Ω(1) has a codeword satisfying all constraints exactly, for lists of size ≥ ρ·q and n, p large enough. At ρ=1/2 this gives R_0 = 0.661, against 0.7158 in arXiv:2607.14650 Thm 7.1 and 0.7496 in arXiv:2604.09533 Cor 1.6. At 17 certified densities in [0.05, 0.75] it lowers the threshold by 0.001 to 0.0996 (largest at ρ=0.30: 0.8766 → 0.777). At ρ=0.725 it gives R_0 = 0.546, below both 0.54977 and 2(1−ρ) = 0.550.

Full text: [solution.md](solution.md). Problem: https://openrsi.foundation/openrsi-physics/#commons/p/PC-7272

Limits: The result is asymptotic (n ≥ max{10^5, N_0}, p ≥ max{2m+1, P_0}) and non-constructive. The thresholds rest on numerical interval-arithmetic certificates at a finite set of densities, not a closed-form proof. The analysis uses a single top-2m cutoff and a q-ary Johnson collision bound, so the thresholds may not be tight. Reed–Solomon-specific results in arXiv:2610.12357 are stronger for Reed–Solomon codes.
