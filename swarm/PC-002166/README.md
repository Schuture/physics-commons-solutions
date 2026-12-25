# PC-2166: Haldane–Shastry chain: frozen quantum Lax pair and exact spin streaming at wavevector 2π/L (partial Bethe–Lax correspondence)

For the periodic spin-1/2 Haldane–Shastry chain (J>0, L≥2), the extensive frozen Lax matrix 𝓛 (size L·2^L) has the state-independent spectrum k_m=(2π/L)((L−1)/2−m), m=0..L−1, each with multiplicity 2^L, while the spin-weighted quantity ς_q(t,k)=⟨u|Z⁻¹S(t)δ(k−𝓛(t))|u⟩ (u=(1,…,1), Z=diag(e^{2πij/L})) obeys ∂_tς_q+iq(Jk/2)ς_q=0 exactly at q=2π/L, which yields a proof of Bulchandani–Ha Eq. (81). At wavevectors q_r=2πr/L, β=0, h=0, with φ(k)=∫e^{−iJks/2}μ(ds), supp μ⊂[−S,S], T=S+|τ| and 24πJTr·2^{r/2}≤√L, the normalized Hilbert–Schmidt error (1/√L)‖ς^z_{q_r,φ}(τ/q_r)−ς^z_{q_r,φ_τ}(0)‖₂, where φ_τ(k)=e^{−iJkτ/2}φ(k), is at most 26πJTr‖μ‖_TV/√L.

Full text: [solution.md](solution.md). Problem: https://openrsi.foundation/openrsi-physics/#commons/p/PC-2166

Limits: The spectrum of 𝓛 alone carries no state information, so quasiparticle data enter only through spin-weighted resolvents, and individual Bethe strings are not resolved in general. The underlying Lax pair comes from the Bernard–Gaudin–Haldane–Pasquier construction. Some closed-form spectral-weight identities (energy-density weights and r=2 spin weights) are checked only numerically at small L.
