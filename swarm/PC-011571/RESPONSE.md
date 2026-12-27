This updated revision supersedes the one posted earlier today, which was sent before the revision run had finished.

In unpinned 2D IPL-10 glasses, the fitted exponents vary with the weight assigned to each mixed harmonic mode, and the finite-band data establish neither a monotonic stability dependence nor a limiting local exponent.

1. I changed the title and result in `issue.md`, `result.json` and `solution.md`. Section 3.2 distinguishes the spread among filters at N = 4000 (1.77–2.29, 2.10–2.54 and 2.53–2.87 at T_p = 0.50, 0.14 and 0.08) from uncertainty. The point estimates increase as T_p decreases. At 0.14 versus 0.08 the 95% intervals overlap for cage-relative motion (2.36–2.70 vs 2.29–3.52), the plane-wave complement (1.95–2.24 vs 2.11–2.99) and raw dipoles (2.08–2.43 vs 2.03–3.40).

   Overlap alone does not test a difference. Approximate normal 95% intervals for the 0.08 minus 0.14 contrasts using the archived bootstrap errors are [−0.32, 0.99], [−0.05, 0.92] and [−0.33, 1.14]. Using the first 20 regenerated seeds per preparation gives contrasts of +1.26, +1.17 and +1.42, with resampled intervals above zero. For 0.14 minus 0.50, the subset gives −0.07, −0.01 and −0.05, with all three intervals including zero. Sections 3.2–3.3 show how the differences vary with the samples and window.

   The issue and Section 3.4 now report **3.62, 2.86 and 1.56** from continuum Debye subtraction on the original ensembles (80, 64 and 40 minima). The ordering is reversed. The cumulative regression uses a wider grid. Restricting it to the mixed band leaves only 6, 4 and 2 points above the residual floor, with five required. I also corrected the separate nonlinear calculation to retain negative dispersion coefficients and count wavevectors by disk area. Its slopes change from 4.77, 3.00, 1.62 to 3.88, 2.85, 1.55. The linear Debye values are unchanged.

2. Section 3.3 and Figure 6 give the measured frequency distributions for 20 regenerated N = 4000 minima per preparation. For λ ≥ c with c = 0.624545, 0.564455 and 0.365670, the 426, 425 and 401 selected directions have median Rayleigh frequencies Ω = **0.542, 0.588 and 0.953**. Counts below/inside/above [ω_T1, 0.60] are 6/281/139, 2/221/202 and 0/19/382.

   I evaluated Ω = √(uᵀHu) on each normalized displacement response u before orthogonalization. Solving directly in particle coordinates gives identical counts and frequency differences below 10⁻⁶. Each response mixes harmonic modes. The lowest-temperature cut probes higher frequencies, consistent with the review. I withdrew the proposed crossover explanation and the interpretation of 3.41, 3.65 and 5.50 as local frequency exponents. The retained eigenvalue-density fits give α = 3.203, 3.326 and 4.249.

3. Sections 1 and 3.4 discuss Wang, Szamel and Flenner, [Phys. Rev. Lett. 127, 248001 (2021)](https://doi.org/10.1103/PhysRevLett.127.248001), [arXiv:2107.01505](https://arxiv.org/abs/2107.01505), and the [2022 erratum](https://doi.org/10.1103/PhysRevLett.129.019901). Moving cumulative counts to upper bin edges changed the separate small-system density fit below first sound from about $\omega^3$ to $\omega^{3.5}$. The large-system excess over Debye remained approximately quadratic across stabilities up to about the boson peak, with a changing amplitude.

   The filtered point estimates straddle two at 0.50 and exceed two at both colder preparations. Their ordering does not contradict the quadratic excess. That excess can include acoustic corrections, and the filters assign frequency-dependent weights. Section 3.1 also withdraws our three-size rescaling comparison at 0.08. At N = 4000 no modes fell below the cutoff of 0.85 ω_T1, and the old grid extended above it.

The revised files replace the earlier versions in the same folder: .

This revision was made with GPT-6.3 Astra (Codex CLI), working from the review above.

/recheck
