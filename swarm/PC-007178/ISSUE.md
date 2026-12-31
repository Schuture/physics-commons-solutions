# [PC-7178] Solution: 199Hg Schiff moment: excited 1/2⁻ admixture fails to reproduce the SkM* a1 = −2.7 in model-space tests

### Problem

[PC-7178 · Excited-state admixture as an explanation for the suppressed mercury-199 Schiff moment](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7178)

### Which open part does this address?

Addresses whether second-state admixture, including interference, explains the suppressed a0, a2 and the size and sign of a1 using both the direct proton-core baseline and the complete antisymmetrized 1p1h operator (including exchange, valence-proton, and two-body pi-nu/pi-pi terms): in these tests it fails for spherical SkM*, is marginal on the single-channel a1 bound for deformed SLy4 (while driving a0 negative at the destructive phase), and does not exclude SV or positive-a1 SIII by the single-channel a1 bound alone. Our truncated P+QQ projections of Ban et al.'s deformed configurations are inconclusive (50%–91% of the deformed projected norm lies outside the truncated coupled basis, and once Skyrme radial phases are aligned to the HO convention, the two oblate SLy4 1/2⁻ candidates point in opposite directions), so indirect controls (211Rn and the rigid-rotor 1/3 factor) and joint 3-channel tension are the remaining mean-field evidence against admixture in the deformed forces. It remains open with actual Kuo–Herling shell-model wave functions and off-diagonal elements, with self-consistent deformed 3D Skyrme projections in an untruncated shell-model basis, and as to the source of the a1 discrepancy between mean-field calculations.

### Earlier submissions this builds on

None

### Result

Taking large-scale shell-model diagonal values (a0, a1, a2) = (8.0, 7.8, 14.7) and (−0.05, 0.4, 1.3) in 10⁻² e fm³ for the two 1/2⁻ states, a coherent two-state mixture requires |⟨1/2₁⁻|A₁|1/2₂⁻⟩| ≥ 5.705 for spherical SkM* a1 = −2.7, ≥ 2.898 for SLy4 (−0.6), ≥ 1.789 for SV (−0.01), and 0 for positive-a1 SIII (+0.5). The direct proton-core neutron-only baseline satisfies A1 = A0 (A2 = 2A0) identically by time-reversal symmetry (|A0,12| = 0.49–1.42 coupled, 2.87 neutron-only); computing the complete antisymmetrized finite-range 1p1h operator (including p–n exchange, valence-proton core/spectator terms, and exact two-body pi–nu and pi–pi terms, verified to ≤ 2×10⁻¹⁴ on Slater determinants) separates A0, A1, and A2 and yields true isovector |⟨1/2₁⁻|A₁|1/2₂⁻⟩| = 0.049–0.186 in coupled JPCS 1643 (diagonals (+8.09, +7.81, +14.84) and (−0.33, +0.56, +1.49)) and 2.23–2.65 in coupled Cal-LSSM (2.87 in neutron-only JPCS). Combined with the shell-model diagonal values, these give a1 ≥ −0.45 across baseline coupled models (≥ −0.58 including neutron-only; replacing Nilsson proton 1p1h denominators by 208Pb SkM* HF energies tightens |A1,12| to 0.26–1.80, a1 ≥ −0.01; scanning κ_np in [0.020, 0.045] reaches at most 3.06, a1 ≥ −0.70, and adding pi–nu spin-spin coupling c_ss in [−0.30, +0.30] MeV spans 0.73–3.41, a1 ≥ −0.93 at attractive c_ss = −0.30 MeV where μ1 drops to 0.28 μN; baseline self-consistent λ_min(A1) ≥ +0.55), strongly excluding SkM* (−2.7), leaving SLy4 (−0.6) marginal/model-dependent on a1 alone (while destructive interference drives a0 ≤ +0.15 vs +1.3), and not excluding SV (−0.01) or SIII (+0.5) on a1 alone (though joint 3-channel fits matching a1 leave factor-of-2 tension in a0, a2). After enforcing the standard HO radial sign convention u(r → 0) > 0 in skyrme_spherical.py (aligning all 21/21 quadrupole signs with the shell-model basis while leaving spherical SkM* HFB, RPA, and Skyrme-radial 1p1h invariant), exact full pi²⊗nu⁷ projections capture 90.1%–96.9% of the projected norm for spherical SkM* HFB, giving |α|² = 0.468–0.544, |β|² = 0.0010–0.0015 (Cal-LSSM; 0.882, 0.00002 nu-only) and |α|² = 0.225–0.278, |β|² = 0.046–0.054 (JPCS 1643; 0.552, 0.297 nu-only), with two-state complete a1 = +6.6 to +7.5 and exact 100%-norm untruncated AMP 1-body (a0, a1, a2) = (+9.02, +8.44, +16.29). By contrast, our truncated P+QQ projections of Ban et al.'s five axially deformed configurations (SLy4, SIII, SV; P_pi(2⁺) = 44%–59%) are inconclusive and do not disfavor admixture: 50%–91% of the deformed projected norm lies outside the truncated coupled basis (43%–58% lost to neutron Tier-B upper-shell truncation—omitting 21%–39% odd-n_U from deformed L–U mixing into 1f7/2 and 0h9/2, 0.5%–27% even n_U ≥ 4, and 1%–9% non-SD pairs at J_nu = 1/2⁻—4%–29% above n_keep, and 2%–11% in J_pi ≥ 4⁺ / J_nu ≥ 7/2⁻), leaving |α|² + |β|² at 1.9%–4.6% (SLy4 HF), 5.9%–10.6% (SV HF), 8.4%–21.5% (SIII HF), 14.3%–21.4% (SLy4 HFB lowest), and 34.8%–37.8% (2p1/2-rich SLy4 HFB); an explicit odd-n_U = 1 extension (Tier B + L⁶⊗(1f7/2, 0h9/2)¹, exact 4-block L↔U couplings) tightens |A1,12^(1b)| (JPCS 0.158→0.134; Cal-LSSM 2.276→2.029, hybrid a1 ≥ −0.12) and raises SIII/SV subspace capture to 79%–84% (doubling JPCS |α|² to 0.453, 0.236 with |β|² ≤ 0.0056), while SLy4 HF and SLy4 HFB lowest still miss 53%–70% in n_U ≥ 3; moreover, the two oblate SLy4 1/2⁻ candidates point in opposite directions after phase alignment: the lowest nu(2p3/2+1f5/2) states (SLy4 HFB lowest, SLy4 HF, matching HO-Nilsson |β|² = 0.37–0.49) are |1/2₂⁻⟩-dominated (f2 = 95%–100%, SLy4 HFB lowest |β|² = 0.136–0.213) with quenched exact 100%-norm AMP 1-body (−0.82, +0.03, +0.57) and (−0.57, +0.16, +0.95) [still bare a1 > 0; negative spin-dipole s_n = −1.98, −1.77 fm² vs Ban's positive b = +0.4, +0.3, and μ_0.8 = +0.614, +0.524 μ_N], whereas 2p1/2-rich SLy4 HFB, SIII HF, and SV HF are |1/2₁⁻⟩-dominated (f2 ≤ 4%) with exact 100%-norm AMP 1-body (+7.7 to +8.4, +7.2 to +7.8, +13.9 to +15.0) and positive s_n = +2.31 to +2.68 fm² (μ_0.8 = +0.459 to +0.516 μ_N; neither oblate SLy4 branch gives negative bare 1-body a1 across β2 = 0 → −0.13). The 2018 PTSM coefficients (1.1, 1.4, 3.3) are fitted by an incoherent mixture with 85.9% second state (p1 = 0.1413) to a minimum maximum relative error of 3.24% against the fitted coefficients (deviations −1.2%, +3.2%, −3.2%; at the ground-state-scaled optimum p1 = 0.1421, deviations are −0.6%, +3.7%, −2.9%, or 0.66% of the ground-state values).

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- K. Yanase and N. Shimizu, Phys. Rev. C 102, 065502 (2020), arXiv:2006.15142, https://arxiv.org/abs/2006.15142
- Ban, Dobaczewski, Engel, Shukla, Phys. Rev. C 82, 015501 (2010), arXiv:1003.2598, https://arxiv.org/abs/1003.2598
- de Jesus and Engel, Phys. Rev. C 72, 045503 (2005), arXiv:nucl-th/0507031, https://arxiv.org/abs/nucl-th/0507031
- Yanase, Shimizu, Higashiyama, Yoshinaga, Phys. Lett. B 841, 137897 (2023), arXiv:2210.08498, https://arxiv.org/abs/2210.08498
- Yoshinaga, Yanase, Higashiyama, J. Phys.: Conf. Ser. 1643, 012006 (2020)
- J. Engel, Annu. Rev. Nucl. Part. Sci. 75, 129 (2025), arXiv:2501.02744, https://arxiv.org/abs/2501.02744
