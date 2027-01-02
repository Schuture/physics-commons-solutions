# [PC-6659] Solution: Test-particle study of magnetic-moment breaking and energization in prescribed MMS-calibrated turbulent magnetotail reconnection fields

### Problem

[PC-6659 · Non-adiabatic wave-particle energization kicks in turbulent collisionless magnetic reconnection](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6659)

### Which open part does this address?

Addresses which turbulent fluctuation bands break magnetic-moment conservation and how full-orbit versus guiding-center single-particle trajectories respond to prescribed, undamped reconnection and wave fields; it also extends the single-kick analysis of arXiv:2509.05518v2 to oblique wavepackets with arbitrary perpendicular polarization (under explicit field assumptions), carrier frequency, and three envelope shapes. It does not determine the self-consistent division of released reconnection energy among bulk flow, thermal heating, and nonthermal particles (particle energy gain in the prescribed fields exceeds the available upstream magnetic enthalpy), which remains open for self-consistent kinetic turbulence with particle back-reaction, wave damping, and coherent structures.

### Earlier submissions this builds on

None

### Result

In a prescribed-field 3D test-particle model (random-phase waves calibrated to three MMS events, no particle back-reaction or wave damping, guide field 0.1), all results measure the single-particle response to imposed fields and are not interpreted as a division of released reconnection energy or a match to MMS energy shares. Analytically, Theorem 1 gives the exact arbitrary-polarization first-order kick formula with complex circular polarization coefficients inside Re[...] and explicit oblique field assumptions (verified against 3D Boris to ≤3.0e-5, including Maxwell-consistent oblique dA_perp pulses), and Theorem 2 reports both the fundamental-harmonic (n=1) zero-carrier broadband concentration in k_perp rho_s ∈ [0.3, 3.0] (88.9%–99.5% on the tested subset α_E ∈ [1.2, 1.8], ν=2, η_0 ∈ {0.15, 0.30, 0.60}) and the full odd-harmonic sum where higher harmonics lower that fraction (e.g., at α_E=1.5, ν=2, η_0=0.15: 90.7% [n=1] → 65.0% [n=1,3] → 46.1% [all odd n≤99], while K* stays ~2.2). In our upstream normalization, reconnection supplies at most 1.00 m_i v_A² per ion-electron pair in electromagnetic enthalpy (B_0²/(μ_0 n_0); upstream magnetic energy 0.50 m_i v_A²) and the imposed baseline Band I+II magnetic fluctuations hold 0.168 m_i v_A² per particle at z=0 (0.153 Band I + 0.0155 Band II), whereas the baseline full-orbit proton gain is 6.77 ± 0.51 m_i v_A² (8 seeds; paired 8-seed Boris vs. guiding-center on the same seeds: 6.76 ± 0.51 vs. 3.28 ± 0.42, ratio 2.22 ± 0.25; seed=42: 6.555 vs. 1.937; laminar: 1.365 vs. 0.533). Proton magnetic-moment breaking is driven by MHD (Band I) and ion-kinetic (Band II) fluctuations, while Band III (LH/whistler) produces negligible net proton energization across the entire claimed band 42.85–1836.15 Ω_ci (43–80 Ω_ci: 1.3610 vs. paired laminar 1.3574; full 42.85–1836.15 Ω_ci at Δt=1.8e-4: 1.3895 vs. matched laminar 1.3935, W_band3=-3.78e-5, 3-seed shift -0.12% ± 0.13%, confirmed at Δt=1.0e-4; paired Band I+II+full Band III vs. identical Band I+II only: 6.1593 vs. 6.1441 [+0.25%]; upper sub-bands 81–394 and 406–1808 Ω_ci within 0.2% of laminar). Frame and smooth ramp-off reversibility diagnostics confirm that 99.5% of the apparent jump in total-v_E rms(ln μ_E) (1.873 vs. 1.430) is a high-frequency v_E-frame artifact (background-v_E0 rms(ln μ_bg)=1.4325 vs. laminar 1.4304, W_μ,bg=0.0671 vs. 0.0651) and that both the v_E-frame offset and small physical quiver reverse cleanly upon wave ramp-off (contrasting with irreversible Band II). Because baseline Band I δB/B_0 = 0.553 uses mean-removed MMS time series where reversing B_x carries ~50–66% of Band I power, we map the Band I amplitude dependence: reducing only Band I δB tenfold (to 0.0553, δE'_⊥,I = 0.428 fixed, shifting Band I power to electrostatic potential) lowers seed=42 proton Boris/GC from 3.38 to 1.99 (4.620 vs. 2.326; 8-seed: 5.50 ± 0.34 vs. 2.38 ± 0.17, ratio 2.42 ± 0.26), whereas scaling both (δB_I, δE'_⊥,I) to zero Band I leaves clean Band II proton μ-breaking (8-seed: 4.49 ± 0.07 vs. 0.76 ± 0.07, ratio 6.12 ± 0.38, W_μ = 3.40 ± 0.34) with far-exhaust bulk share 55.9% ± 1.5% (baseline 8-seed: 50.9% ± 4.9%). At mass ratio 1836.15, electron μ-breaking is driven by Band II and Band III (single-seed W_μ = 0.027 and 0.025); removing Band I cuts seed scatter tenfold (0.553 ± 0.028 vs. GC 0.448 ± 0.040, 4 seeds) and slightly increases inner-slab (<5 d_i) Boris/GC from 1.322 ± 0.049 to 1.402 ± 0.044. In a weak-drive check staying below 1 m_i v_A² (E_rec = 0.05, turbulence scale 0.25, zero Band I: proton 0.502 + electron 0.122 = 0.624 m_i v_A²), proton band selectivity (including full-band 42.85–1836.15 Ω_ci Band III: 0.3483 vs. laminar 0.3485) and non-adiabatic μ-breaking persist (W_μ = 0.222 vs. laminar 0.027), inner-slab electron Boris/GC stays 1.28, and far-exhaust proton bulk share jumps to 63.3%, confirming slab shares are drive-dependent.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- See solution.md
