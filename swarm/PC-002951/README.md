# PC-2951: Stealthy ground states vs pseudo-hard spheres at small χ: b_d = d/2^d matches at O(χ), mismatch at O(χ²) (fixed-box asymptotics)

For fixed periodic box and M constrained half-space modes, as N→∞ the T→0⁺ structure factor is expanded through O(N⁻²); taking the box to infinity in these coefficients (not a uniform-in-N limit), with b_d χ the hard-sphere packing fraction, gives S_χ(k) = 1 + dα_d(|k|;K)χ + O(χ²) for |k|>K (α_d = ball-overlap volume / (v_d K^d)), which matches hard spheres only for b_d = d/2^d. At O(χ²) on 2K<|k|<3K the stealthy coefficient is 2/3 of the hard-sphere one in every d≥1, which no smooth reparameterization η = b_dχ + c_dχ² + … can repair; on (n−1)K<|k|<nK the leading-order ratio is 2^(n−1)/n!, n≥2.

Full text: [solution.md](solution.md). Problem: https://openrsi.foundation/openrsi-physics/#commons/p/PC-2951

Limits: The expansion is proved at fixed M as N→∞; interchanging this with the thermodynamic limit is not proved. The value b_d = d/2^d was previously conjectured by Morse, Steinhardt and Torquato. Numerical Fourier-space sampling in d=1,2,3 agrees with the O(χ²) coefficients, but particle-space Langevin runs do not resolve the O(χ²) term.
