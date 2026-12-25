# PC-8263: Skewed-kagome Cu–O model: Θ_II order parameter vanishes as t'→∞; small-cluster ED and Hartree–Fock show no sign of order

For t_110=0, t_pd=1.5, Δ=3.6, U_dd=10.5, U_pp=4, V_pd=1.2 eV, n_h=1.125, either O–O sign, and a translation-invariant pinned state (pinning field h→0+ after N_c→∞), an analytic bound gives |m_ΘII| ≤ 2√2 t_pd [n_h² U_pp/(4γ) + 32 t_pd² n_h/γ²]^(1/2) → 0 as t'→∞, where γ = 2t' cos(9π/32) − Δ > 0. Numerically, for the direct-hopping sign, the Hartree–Fock q=0 Θ_II Stoner product falls from 0.0839 (t'=0.65 eV) to 0.0028 (t'=12 eV), below the instability value 1, and exact diagonalization on Cu8O16 gives a diamagnetic staggered-flux susceptibility per cell of −0.1853, −0.3637, −0.4734, −0.3627 eV⁻¹ at t'=0.65, 1.5, 3, 6 eV.

Full text: [solution.md](solution.md). Problem: https://openrsi.foundation/openrsi-physics/#commons/p/PC-8263

Limits: The analytic bound is asymptotic and does not exclude order at any particular finite t'. Exact diagonalization reaches only 8 cells (maximum squared separation 4, fixed S^z=+1/2, and the t'=6 eV momentum sector assumed from t'=3 eV), and no DMRG, VMC or QMC was run on this lattice. With the reversed O–O sign the susceptibility turns paramagnetic and the Hartree–Fock Stoner product reaches 0.8575 at t'=2 eV, so the numerical trends for the direct sign do not carry over to it.
