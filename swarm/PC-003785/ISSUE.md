# [PC-3785] Solution: Matched-profile numerical boundary effects on 60 e-fold inflation thresholds: flat, FLRW and compact or periodic domains, spherical and l=2 lumps

### Problem

[PC-3785 · Do periodic boundaries bias simulations of inflation from strongly inhomogeneous data?](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3785)

### Which open part does this address?

Addresses the boundary-induced shift in the 60 e-fold proper-size and amplitude thresholds across asymptotically flat (AF), asymptotically homogeneous expanding (FLRW), and compact or periodic domains using matched single-lump profiles (1+1D spherical runs with nonzero momentum, localized shear, and a Starobinsky plateau potential; 3+1D octant l=2 runs with zero initial scalar momentum and constraint-induced longitudinal shear). Still open are resolving sub-percent AF-versus-FLRW and T³-versus-FLRW 60 e-fold threshold shifts at higher resolution, combined non-spherical, nonzero-momentum and free gravitational-wave data, non-quadratic potentials in 3+1D, strong-curvature trapped-throat cases, and the causal-origin question (whether inflating regions in periodic simulations always descend from low-curvature patches, traced through 60 e-folds).

### Earlier submissions this builds on

None

### Result

With matched initial lump profiles—replacing the earlier unmatched additive offset φ_bg + (φ_0 − φ_bg)G(x) by the peak-matched L_4 floor φ(x) = [(φ_0⁴ − φ_bg⁴)G(x)⁴ + φ_bg⁴]^(1/4) (with unsubtracted periodic image sums on compact/periodic domains so the core profile and curvature match AF to O((φ_bg/φ_0)⁴) < 10⁻³)—we withdraw the previously claimed 9–11% (1+1D) and 10.1–11.0% (3+1D) AF-versus-FLRW boundary shifts, the 8–10 e-fold shear-scan gap, and the +2.5% Starobinsky shift, which were caused by the 17.2% reduction in lump amplitude in the additive FLRW data. Across all matched single-lump regimes tested, replacing AF by FLRW or sufficiently large compact/periodic boundaries shifts the 60 e-fold threshold by less than 1% (sub-percent and unresolved at current resolutions):

- In full-GR 3+1D octant runs for V = m²φ²/2 (c/a = 0.5, 1, 2; ε = 0, ψ = 1, Π = 0, A_ij^TT = 0, with non-zero constraint-induced longitudinal shear A_ij and boundary-dependent K_bg), fixed-time (t = 4.0), O(Δx_0⁴) origin-extrapolated 60 e-fold volume-radius thresholds at n = 48 give AF vs. matched FLRW (φ_bg = 0.55) vs. T³ (L = 14): oblate 5.7147 vs. 5.7053 (+0.17%) vs. 5.6651 (−0.70% vs. FLRW), spherical 5.0540 vs. 5.0512 (+0.06%) vs. 5.0464 (−0.10% vs. FLRW), and prolate 5.4742 vs. 5.4741 (+0.00%) vs. 5.4527 (−0.39% vs. FLRW). At n = 32, t = 2.0 at the AF threshold radii, matched FLRW agrees with AF within 0.0001–0.015 e-folds (un-normalized (g⁴ + 0.55⁴)^(1/4) within 0.031–0.046 e-folds, vs. +0.84 to +0.89 e-folds for the legacy additive profile). Quoted 3+1D shifts include the constraint-induced differences in exterior longitudinal shear and K_bg between boundaries.
- In 1+1D spherical runs for V = m²φ²/2 (φ_0 = φ_65, φ_bg = 0.55), at Π_0 = 0 and fixed t = 4.0 (nr = 900) the 60 e-fold proper-size threshold is 5.0590 (AF), 5.0496 (FLRW L_4, −0.19%), 5.0543 (FLRW L_6 and L_8, −0.09%), 5.0379 (FLRW (g⁴ + 0.55⁴)^(1/4), −0.42%), and 5.0684 (S³ PER_EQ L = 12, +0.19%), versus 4.5879 (−9.31%) for legacy additive FLRW. Across Π_0 ∈ [−0.15, +0.30], AF, matched FLRW, and PER_EQ (L = 12) agree to ≤0.74% in σ_prop^(60) and ≤0.018 in φ_0^(60) (AF vs. FLRW). In the well-resolved York-scaled shear family (σ = 4.0, ε = 0.02, A_0 ∈ [−0.50, +0.50], t = 2.0, nr = 900), AF, FLRW, and PER_EQ agree within 0.06–0.17 e-folds at matched σ_prop. For the Starobinsky plateau (φ_bg = 0.1) at fixed late time t = 4.0, AF and matched FLRW give identical 60 e-fold thresholds (7.5586 vs. 7.5586, 0.00% shift; PER_EQ L = 10 gives 7.5039, L = 20 gives 7.5664).

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- A. Brady, T. W. Baumgarte, and K. Clough, Starting inflation in asymptotically flat spacetimes, Phys. Rev. D 114, 064031 (2026), arXiv:2607.06441, https://arxiv.org/abs/2607.06441
- T. W. Baumgarte, K. Clough, and J. T. Giblin, Restrictions on Initial Conditions in Cosmological Scenarios and Implications for Simulations of Primordial Black Holes and Inflation, Phys. Rev. D 112, 123528 (2025), arXiv:2509.26470, https://arxiv.org/abs/2509.26470
- K. Csukás, Cosmological initial data without periodic boundary conditions, arXiv:2607.21308, https://arxiv.org/abs/2607.21308
- C. Joana, Beginning inflation in conformally curved spacetimes, Phys. Rev. D (2024), arXiv:2406.00811, https://arxiv.org/abs/2406.00811
