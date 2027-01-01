# [PC-2427] Solution: Overlap scaling of streamwise velocity moments: within-profile fits and audits in pipe, channel and boundary-layer data

### Problem

[PC-2427 · Asymptotic wall-normal scaling of high-order streamwise velocity moments in turbulent wall flows](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2427)

### Which open part does this address?

Addresses empirical discrimination between logarithmic and Y^{1/4} overlap behaviour in all three geometries, mainly for q=1, with channel data also for q=2,3 and boundary-layer DNS at Re_τ≈1989 for q=1 to 5; it also audits the published derivation and moment postulate behind the bounded-dissipation law. The Re_τ→∞ asymptote for all q≥1 remains undetermined in every geometry, and no Navier-Stokes derivation is given.

### Earlier submissions this builds on

None

### Result

For q=1 data with Y≤0.30, the fitted overlap exponent γ in a - b(Y^γ - 1)/γ - D/(y+)^p depends strongly on the assumed inner term and the lower y+ cut, so these datasets do not robustly favour a near-logarithmic overlap over Y^{1/4}. At y+≥400 with -D/y+ (p=1), γ = 0.084 [0.03, 0.14] (pipe DNS, Re_τ=12055), 0.086 [0.05, 0.13] (channel DNS, Re_τ=10049), 0.022 [-0.06, 0.11] (Superpipe, Re_τ=98190) and 0.037 [-0.10, 0.17] (boundary layer, Re_τ=19680), with 95% intervals adjusted for correlated residuals. Replacing -D/y+ by -D/(y+)^2 shifts the DNS exponents to 0.196 [0.15, 0.24] (pipe) and 0.220 [0.19, 0.25] (channel, where Y^{1/4} lies inside the interval; Superpipe 0.085 [0.04, 0.14], boundary layer 0.125 [0.04, 0.21]), and raising the cut to y+≥1000 shifts channel DNS to 0.257–0.279 (0.253–0.300 using P10k.txt, across no inner term, -D/(y+)^2, and -D/y+) while pipe DNS turns negative under -D/y+ (-0.154 [-0.39, 0.08]) and the experimental -D/y+ intervals also widen to include 0.25. Across all 19 profiles (y+≥400, Y≤0.30), γ(+invyp) decreases monotonically only within Pirozzoli pipe DNS (2k→12k) and is non-monotonic in Superpipe C4–C9 (-0.075 to +0.022), channel DNS, and Melbourne boundary-layer data. Adding a linear outer term, widening the window, or pooling Reynolds numbers likewise changes the preferred form. Separately, an audit of Chen and Sreenivasan (2026) documents that their 1/4-power derivation relies on evaluating the Reynolds-stress deviation solely at its peak y_p+ = (Re_τ/κ)^{1/2} (underestimating DNS overlap 1-<-uv>+ by 2.0×–34.0×), a subdominant large-y+ viscous balance, and a 13%–20% component-collapse approximation.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Chen and Sreenivasan (2025), Bounded dissipation law and profiles of turbulent velocity moments in wall flows, PNAS 122(17), e2502265122; arXiv:2406.18711v2, https://arxiv.org/abs/2406.18711v2
- Chen and Sreenivasan (2026), The 1/4-power law for bounded variation of wall turbulence, arXiv:2611.20578v1, https://arxiv.org/abs/2611.20578v1
