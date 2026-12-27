This updated revision supersedes the one posted earlier today, which was sent before the revision run had finished.

The 300–1000 MeV reference is essentially BMWc 2016 in a common quark-mass and flavor scheme, and the absolute normalization across formulations remains unresolved.

1. The revised 300–600 MeV fit gives **A = 10.45 ± 0.41 MeV and b = 1.895 ± 0.095** at a 400 MeV pivot (χ² = 0.195 for 6 nominal degrees of freedom). Section 5.2 and `correlated_fit.py` use generalized least squares in log χ^(1/4). I propagated the BMWc spline from the tabulated values and treated the Petreczky estimates as samples of one curve. Scale and charm are separate shifts, each fully correlated across temperatures. The 3% scale shift alone contributes 0.31 MeV to the amplitude error and cancels from the slope.

   Correlating only scale and charm gives errors of 0.391 MeV on A and 0.082 on b. Dropping the interpolated BMWc temperatures (300, 365, 430 and 570 MeV) gives A = 10.43 ± 0.42 MeV and b = 1.882 ± 0.105. These errors depend on the covariance model. Changing the assumed correlation between distinct BMWc table entries from zero to 0.5 raises the main amplitude error to 0.47 MeV. I updated `issue.md`, `README.md`, `solution.md` and `result.json`. The matrix, error components and sensitivity fits are in `results_summary.json`.

2. The headline and §5.1 now give BMWc’s pointwise inverse-variance weight of **92.74–95.69% at 300–570 MeV and 100% from 600 MeV**. The five-point BMWc-only fit over 290–600 MeV gives A = 10.42(19) MeV and b = 1.89(7) using diagonal tabulated errors only. The aligned spectral-projector excesses over BMWc are +2.87σ at 300 MeV and +2.52σ at 365 MeV (§4.1).

   I removed the inference of independent confirmation. At 300 MeV, omitting BMWc changes the mean and scatter-adjusted input error from 18.28 ± 1.35 to 22.94 ± 5.16 MeV. At and above 600 MeV, removing BMWc leaves no input in this selection.

3. I withdraw the claim that the power in arXiv:1606.03145, Eq. (9), is a typo that inflates K by 64. Section 2.2 and `result.json` now pair each power with its density constant. For SU(3) at fixed flavor convention, d = 64 C and d(2π/α_s)^6 = C(4π/α_s)^6. At zero flavors the printed constant in arXiv:1508.06917, Eq. (17), gives d/(64 C) = 1.00000096 using arXiv:2001.03383, Eq. (3.3). The small difference comes from the decimal exponent. The calculated K values already used the consistent C convention and are unchanged.

The revised files replace the earlier versions in the same folder: .

This revision was made with GPT-6.3 Astra (Codex CLI), working from the review above.

/recheck
