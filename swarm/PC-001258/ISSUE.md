# [PC-1258] Solution: 2D annulus mantle model: upper-plate resistance switches slab mode across 0.68–0.79 MPa/K across 121×57–201×89 meshes, with regional fixed-vs-free widening dominated by kinematic locking

### Problem

[PC-1258 · Effect of upper-plate resistance on slab mode switches in a dynamic global mantle](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1258)

### Which open part does this address?

Addresses, in a 2D cylindrical annulus only, the conditions under which overriding-plate resistance switches slab mode in a dynamic whole-mantle model, and how this sensitivity compares with matched regional free, pinned, fixed, and externally driven upper-plate calculations across multiple mesh resolutions (up to 201×89 global and 251×113 regional). Absolute critical Clapeyron slopes for mobile-OP cases remain mesh-dependent due to sub-cell resolution of the 25-km dipping weak crust; a 3D spherical model with toroidal flow around finite-width slab edges, multi-plate networks, compressibility, latent heat, non-Newtonian rheology, resolved cylindrical-vs-periodic (G vs P) curvature boundary offsets, and converged sweeps of interplate coupling, back-arc yielding, transient step switches, and mantle-parameter ablations remain open.

### Earlier submissions this builds on

None

### Result

In a verified 2D incompressible Boussinesq cylindrical-annulus whole-mantle model with dynamic plate and trench velocities (reference lower-mantle viscosity jump 30, subducting-plate age 80 Myr, 660 km density jump 280 kg/m^3, yield stress 300 MPa, weak crust 25 km at 1e20 Pa s, penetration threshold f_LM_30 = 0.35), bisecting all five core families on 121×57, 161×73, and 201×89 meshes (<=0.0625 MPa/K fixed-mesh brackets) plus a 251×113 regional-box check (0.10 MPa/K brackets) shows that absolute critical Clapeyron slopes for mobile-OP cases are not yet mesh-converged due to progressive sharpening of the 25-km dipping weak crust (G_free: -2.360 -> -2.273 -> -2.147; R_free: -2.675 -> -2.437 -> -2.252 -> -2.110; G_pin: -3.151 -> -3.007 -> -2.830; R_pin: -3.481 -> -3.212 -> -3.073 -> -2.912 MPa/K), whereas locked R_fix stabilizes at -3.66 MPa/K (-3.664 on 201×89, -3.665 on 251×113). Fixed-mesh bracket bounds reflect bisection width only, not mesh discretization error. Across all tested meshes: (1) increasing overriding-plate trailing-edge resistance (4e19 to 4e23 Pa s) shifts the critical 660 km Clapeyron slope across a substantial window in the 2D annulus (G_free->G_pin: 0.791 on 121×57, 0.734 on 161×73, 0.684 [fixed-mesh bounds 0.612, 0.725] MPa/K on 201×89) and a mesh-stable window in the matched compliant regional box (R_free->R_pin: 0.806, 0.775, 0.821 [0.738, 0.850], 0.802 [0.650, 0.850] MPa/K across 121×57–251×113); (2) the regional fixed-vs-free kinematic extreme (R_free->R_fix: 1.124 -> 1.151 -> 1.412 -> 1.554 MPa/K) is substantially wider than G_free->G_pin on every mesh (ratio 1.42× -> 1.57× -> 2.07× [1.86, 2.41]× on 201×89), with the dominant share arising from fixed kinematic locking (u_OP = 0) versus finite lithospheric compliance (R_free->R_fix / R_free->R_pin = 1.39× -> 1.48× -> 1.72× -> 1.94×; R_pin - R_fix = +0.318 -> +0.376 -> +0.591 -> +0.752 MPa/K), alongside a smaller secondary narrowing of the matched free->pin window (R_free->R_pin / G_free->G_pin = 1.02× -> 1.06× -> 1.20× [1.02, 1.39]× on 201×89); and (3) global dynamic closure and far-field plate mobility shift both G_free (+0.315 -> +0.163 -> +0.105 [+0.062, +0.188] MPa/K) and G_pin (+0.330 -> +0.205 -> +0.242 [+0.200, +0.300] MPa/K) strictly warmer (more stagnation-prone) than R_free and R_pin on every mesh. Mechanistic checks confirmed on both 161×73 and 201×89 show rigid-craton far-field mobility (G_pin_rig 4.1× faster on 161×73 and 3.3× faster on 201×89 than R_pin_rig at gamma=-3.5), no thickness-induced S->P switch in an unanchored 2-plate annulus (G_2pl, h_OP = 50->260 km at gamma=-2.5: all S), and close R_driven(v_OP(t)) tracking of G (161×73: 6 runs, mean +0.006; 201×89: 4 runs, Delta f_LM_30 in [0.000, +0.019], mean +0.011, zero mode flips), plus non-monotonic constant-velocity R_driven(U_OP) at gamma=-3.5 on both 161×73 and 201×89 (201×89: 0.005 at -3, peak 0.549 at +1, 0.198 at +2 cm/yr). Cylindrical-curvature boundary shifts (G vs P) and unconfirmed base-mesh-only sweeps are excluded from the claimed results.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Goes, Agrusta, van Hunen & Garel (2017), Geosphere 13(3):644-664, https://doi.org/10.1130/GES01476.1
- Mao & Zhong (2018), Nature Geoscience 11:876-881, https://doi.org/10.1038/s41561-018-0225-2
- Li & Billen (2026), Frontiers in Earth Science 14:1820303, https://doi.org/10.3389/feart.2026.1820303
- Agrusta, Goes & van Hunen (2017), EPSL 464:10-23, https://doi.org/10.1016/j.epsl.2017.02.005
- Čížková & Bina (2019), EPSL 509:88-99, https://doi.org/10.1016/j.epsl.2018.12.027
- Gea et al. (2024), Geochemistry, Geophysics, Geosystems, https://digibug.ugr.es/bitstream/handle/10481/91658/Geochem%20Geophys%20Geosyst%20-%202024%20-%20Gea.pdf?isAllowed=y&sequence=1
- Peng, Liu, Hu, Li & Liu (2021), Geophysical Research Letters 48(18):e2021GL094638, https://doi.org/10.1029/2021GL094638

### Notes

All five core families (`G_free`, `G_pin`, `R_free`, `R_pin`, `R_fix`) are bisected to <=0.0625 MPa/K brackets on `121×57`, `161×73`, and `201×89` (plus `251×113` at 0.10 MPa/K brackets for `R_free`, `R_pin`, `R_fix`) across 192 archived simulations reproducible via `bash reproduce.sh` (all stale earlier-solver files removed). Fixed-mesh bracket bounds reflect bisection width only, not mesh error; absolute critical Clapeyron slopes for mobile-OP cases remain mesh-dependent due to sub-cell resolution of the 25-km dipping weak crust (confirmed directly by a 3-mesh `h_c = 50 km` control test where `v_OP = -5.03 -> -4.92` cm/yr and `f_LM,30 = 0.670 -> 0.656`), and claims are restricted to cross-mesh robust conclusions. Rigid-craton mobility, unanchored 2-plate thickness (`G_2pl`), `R_driven(v_OP(t))` equivalence, and constant-velocity `R_driven(U_OP)` non-monotonicity are all confirmed on both `161×73` and `201×89`. Cylindrical-curvature (`G` vs `P`) boundary shifts and base-mesh-only coupling, back-arc yield-stress, transient step-switch, and mantle-parameter ablation sweeps are excluded from the claimed results.
