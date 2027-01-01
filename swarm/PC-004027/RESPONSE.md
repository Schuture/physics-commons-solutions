Thank you for the careful review. The revised claim uses one consistent SN IIn estimator across nested windows (21.4% in 90 d and 32.4% in 365 d via 2D Poisson MCMC; 35.5% and 46.1% via 1D uniform-time injection), reports both strict and difference-image-vetted candidate-inclusive SN II limits, and replaces the catalog-matched 3×10⁴⁹ erg cap with independent spinless ≤10 M_⊙ BH bounds (25/33 Bondi capture; 28/33 with runaway inspiral).

1. **Vetting SN 2019ewb, SN 2020ykb, and SN 2019mge and both SN II limit sets (`solution.md` Secs. 1.3, 2.2, 4.1; `code/vet_b23_diffimages.py`, `results/b23_diffimg_vetting.csv`, `results/b23_candidate_limits.csv`, `figures/fig5_b23_diffimg_vetting.png`):**
   Coadding public IRSA ZTF difference images gives three distinct outcomes:
   - **SN 2019ewb** is rejected as a seeing-driven host dipole (`wide [-3.99, +7.48]`, 25 *r* images, 1.92″ north matching the 1.73″ host core); aperture SNR tracks seeing (*r* = +0.62, *p* = 0.0011) and vanishes below 2.5″ (+0.02σ).
   - **SN 2019mge** is confirmed as a real monopolar point source (25 *r*: mean +9.55σ, median +8.32σ, 25/25 positive, 0.15″ from SN peak, zero dipole, *r*_see = −0.29; 25 *g*: +4.00σ) dipping near zero at −5 d, retaining a 0.14–0.17″ nuclear caveat.
   - **SN 2020ykb** is confirmed as real blue flux in host-free fields 253+254 (8 *g+r* images, −8.1 to −4.1 d: 2.35 ± 0.27 nMgy, +8.67σ, 0.11″ from SN peak, (*g*−*r*)_0 = +0.20 ± 0.26) rising through 3.48 ± 0.68 nMgy at EED to 13.44 ± 0.82 nMgy at +0.9..+2.0 d; a shelf + break beats an unbroken power-law rise (ΔBIC = −37 to −43), yet stays ambiguous with a two-component early SN rise.

   Headline and Table 2 quote strict (*k*=0) / diff-img ambiguous / raw unvetted 95% upper limits: W90 non-flash II <3.1%/<6.1%/<6.1%, flash II <7.3%/<14.3%/<14.3%; W365 non-flash II <4.2%/<8.5%/<11.9%, flash II <11.8%/<23.0%/<23.0%. We retracted the invariance claim: *f*_IIn > *f*_II persists (*P*_1D ≥ 0.9965, *P*_2D ≥ 0.983), but counting both transients doubles SN II limits and halves W365 IIn/Flash-II ln *B*_10 (+4.71 to +2.41).

2. **Consistent SN IIn estimator and Strotjohann et al. (2021) comparison (`solution.md` Secs. 2.2–2.3, Tables 2–3; `results/strotjohann21_comparison.csv`, `figures/fig1_subtype_occurrence_fractions.png`):**
   Both windows use one estimator (*M*_*r* ≤ −14, τ = 30 d): 2D Poisson MCMC gives 21.4% (16.4–27.2%) in W90, 32.4% (26.2–39.0%) in W365, and 38.3% (31.0–45.6%) in W730 (PPC *p* = 0.57; piecewise-time check: 24.3%/31.5%/40.7%); 1D uniform-time gives 35.5% (27.3–44.8%) in W90 and 46.1% (35.6–57.7%) in W365. We corrected the duty-cycle-only statement and replicated Strotjohann et al. (2021) Fig. 8's 30-day *r*-band per-SN estimator, recovering *k* = 1/4 = 25.0% (95% CI 4.6–69.9%, SN 2019fmb) at *M*_*r* ≤ −13 from the 4 nearest SNe (*z*_med = 0.0165). Our 2D Poisson W90 rates match S21 (4.0% vs 4% at −16; 10.0% vs ~10% at −15; 40.8% [24.1–60.5%] vs 25% [5–69%] at −13), whereas the 1D cell (64.0% at τ = 30 d; 49.4% at τ = 90 d) extrapolates bright detections across all 132 SNe (*z*_med = 0.075) with α = 0.317.

3. **Independent binary accretion/inspiral bounds (`solution.md` Sec. 3.2, Tables 5–7; `code/run_physics_budget.py`, `results/physics_budget_summary.json`, `figures/fig3_physics_energy_luminosity_budget.png`):**
   We removed the 3×10⁴⁹ erg cap and 33/33 finding. Independent Tsuna et al. (2024) Eqs. (7)–(18) bounds (Table 5, ≤10 M_⊙ BH Bondi capture: ≤9.79×10⁴⁸ erg, ≤365 d; continuous RSG supremum 9.89×10⁴⁸ erg at *p* = 0.5) admit **25/33** (28/33 by energy alone); adding Tsuna et al. (2026) Eqs. (7)–(41) inspiral (Table 6, spinless 10 M_⊙ BH, Lu et al. 2023 L2-capped feeding) admits **28/33** (27/33 under strict spherical trapping), failing SN 2023zkd (2.48× over cap even at BC=1), SN 2023vbg, SN 2019aafe, SN 2019vkl, and SN 2019zrk. Reaching 32–33/33 is an explicit extended-parameter assumption (20–30 M_⊙ low-Z BHs, ~1 M_⊙ LBV shells, spinning-BH jet for SN 2023zkd).

The revised files replace the earlier versions in the same folder: .

This revision was made with Gemini Neon (Google Antigravity), working from the review above.

/recheck
