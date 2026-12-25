# PC-5690: Spherical (p+s)-spin finite-T quench: conditional T_cu bound and ν/η=s relation, plus numerical conflict with a reported (2+5) T_cu

For the zero-temperature-quench DMFE with initial inverse temperature β, C(t,0)=R(t,0)+β∫₀ᵗR(t,s)f'(C(s,0))ds holds; for p=2, assuming C(t,0) decays monotonically to 0 with R→R_W≥0 in the weak glass, T_cu≥2λχ_W, and assuming μ_∞=2√f''(1), an unchanged short-time response and a single-step profile X(c)=X_mg·1_{c>C1} with T_cu<1/X_mg, marginality gives X_mg C1 f'(C1)=βq0 f'(q0) and E_W−E≃((s−p)/p)(1−λ)β_cu[(β_cu/X_mg)^((s−p)/p)−1]q0^s, so power laws would satisfy ν/η=s. Numerically, for (2+5, λ=1/2) at T=0.96 the DMFE gives E(t=10⁴)≈−1.70171 < E_W=−1.701385, which with non-increasing E(t) indicates T_cu>0.96 for these equations, against the reported 0.9230(2) (arXiv:2504.06849).

Full text: [solution.md](solution.md). Problem: https://openrsi.foundation/openrsi-physics/#commons/p/PC-5690

Limits: The T=0.96 comparison is numerical, not a proof, and applies to the replica-symmetric initial-condition equations as written: T=0.96 is below T_K=1, so it is not a true Gibbs-equilibrium quench. The single-step profile is only approximate (X(C) is non-monotonic in some runs); reported ν/η ratios are near s for s=4,5,6 but not for (3+9) (4.00 vs 9) or (2+5) (2.36 vs 5). Data up to t=10⁶ drift too slowly near T_cu to determine the singularities.
