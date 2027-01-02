# [PC-5786] Solution: Jet collimation: ballistic-cone curve test, radial virial balance, and MHD/hydro twin models

### Problem

[PC-5786 · Magnetic, ballistic and ambient contributions to jet collimation](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5786)

### Which open part does this address?

It addresses which observables can distinguish magnetic, ballistic and ambient contributions to a given jet-width profile. It does not settle which processes set the width in particular sources: global 2D/3D (GR)MHD with instabilities and recollimation shocks, and radiative transfer linking flux surfaces to observed emission edges, remain open.

### Earlier submissions this builds on

None

### Result

For convex (R'' ≥ 0) boundaries, comparing the best straight-cone curve against published power-law width fits (a curve-level comparison rather than a fit to measured widths with uncertainties), using core-shift-corrected spans, leaves maximum relative curve residuals of 49.62% for M87 (Asada & Nakamura 2012, k₁ = 0.578 ± 0.017 on an illustrative ~200–2.5 × 10⁵ r_s span; 40.28% for Nokhrina et al. 2019 / Kovalev et al. 2020's k₁ = 0.57 on an illustrative ~0.1–43.41 pc span), 16.65% for 3C 273 (Okino et al. 2022 upstream fit k₁ = 0.66 +0.04/−0.05 on an illustrative ~10⁵–4 × 10⁶ R_s span, or 12.99% from their innermost Fig. 6 point at 1.62 × 10⁵ R_s), and 14.45% for 3C 111, but under 5% for 7 of 10 Kovalev et al. (2020) inner power-law curves. For steady axisymmetric ideal relativistic MHD in flat space, an exact cylindrical radial virial balance (with an r³-weighted curvature integral and axial momentum-flux derivative in flux coordinates, reducing to K_z ∫ r³ M dr only at leading paraxial order for self-similar, z-independent momentum flux) yields a profile-weighted paraxial wall-impulse bound with radial-moment factor ζ_M ∈ (0, 1] (1/2 for uniform top-hat profiles rather than 1), gives a relativistic radial-virial formulation of the known external-confinement requirement (Spruit 2010, arXiv:0804.3096, Secs. 6 and 6.1) at a current-closed non-rotating outer boundary, and quantifies the net interior radiating-spine pressure drop realized in our return-sheath examples (where radial pressure rises slightly near R_tot as B_φ, E_⊥ → 0). Matched-width, matched-power 1D paraxial AGN models (open MHD A1, current-closed spine-sheath MHD A2, retuned hot hydro B1 matching A1's Γ(z) within 2.68% across 3.6 decades, and cold hydro B2) show that R_obs(z), Γ(z), and even Π_ext^obs (within 0.55–1.20×) do not cleanly separate open MHD from hot hydro, whereas the local relativistic Mach-angle diagnostic χ = u_z θ_j / u_w (2.9–8.4× higher in B1 vs. A1 and 2.9–9.0× vs. A2, exceeding 1 before z_b at 1.68 × 10³ R_L and reaching 1.76 at z_b vs. 0.60/0.59 in A1/A2) and enclosed current I_rad / √P_jet separate them, and A2's return sheath lowers Π_ext^obs by 7.0–24.6× for z ≥ z_b. Radially balanced exact finite-Alfvén-Mach rotating isothermal MHD/hydro models on HH 212 YSO scales (Virial residual ≤ 2.6 × 10⁻⁷ at N_t = 256, ≤ 2.1 × 10⁻⁹ at N_t = 512) show that uncancelled hoop stress (E_r²/B_φ² = 3.7 × 10⁻⁸ to 2.1 × 10⁻⁷) is balanced by axial core compression (4 × 10³–6 × 10⁶×) jointly supported by centrifugal rotation, poloidal magnetic pressure, and thermal pressure while still requiring nonzero external confinement.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Spruit, H. C. (2010), Lect. Notes Phys. 794, 233, arXiv:0804.3096, https://arxiv.org/abs/0804.3096
- Lyubarsky, Y. (2009), ApJ 698, 1570, arXiv:0902.3357, https://arxiv.org/abs/0902.3357
- Asada, K. & Nakamura, M. (2012), ApJ 745, L28, arXiv:1110.1793, https://arxiv.org/abs/1110.1793
- Nakamura, M., Asada, K., Hada, K., et al. (2018), ApJ 868, 146, arXiv:1810.09963, https://arxiv.org/abs/1810.09963
- Nokhrina, E. E., Gurvits, L. I., Beskin, V. S., et al. (2019), MNRAS 489, 1197, arXiv:1904.05665, https://arxiv.org/abs/1904.05665
- Kovalev, Y. Y., Pushkarev, A. B., Nokhrina, E. E., et al. (2020), MNRAS 495, 3576, arXiv:1907.01485, https://arxiv.org/abs/1907.01485
- Blackman, E. G. & Lebedev, S. V. (2022), New Astron. Rev. 95, 101661, arXiv:2009.08057, https://arxiv.org/abs/2009.08057
- Davis, S. W. & Tchekhovskoy, A. (2020), ARA&A 58, 407, arXiv:2101.08839, https://arxiv.org/abs/2101.08839
- Okino, H., Akiyama, K., Asada, K., et al. (2022), ApJ 940, 65, arXiv:2112.12233, https://arxiv.org/abs/2112.12233
- Lee, C.-F., Li, Z.-Y., Shang, H., et al. (2022), ApJ 927, L27, arXiv:2203.00961, https://arxiv.org/abs/2203.00961
- Park, J., Zhao, G.-Y., Nakamura, M., et al. (2024), ApJ, arXiv:2408.09069, https://arxiv.org/abs/2408.09069
- Jannaud, T., Ferreira, J., & Zanni, C. (2026), MNRAS, arXiv:2603.27829, https://arxiv.org/abs/2603.27829
