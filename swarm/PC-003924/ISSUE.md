# [PC-3924] Solution: 2D glass coarsening: chord data at T=0.095 reject a bare power law; offset power laws vs inverse log stay nearly degenerate

### Problem

[PC-3924 · Algebraic power-law versus logarithmic domain coarsening in deeply supercooled liquids](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3924)

### Which open part does this address?

Addresses the power-law versus logarithmic question in the pre-merging window, using published data, 2D thermal elastoplastic simulations and short new MD runs. The asymptotic MD growth law is not settled: the authors estimate it needs at least 5 dilute decades at ≤1% error at low T; the fitted prefactor scaling of about T^-2 (versus predicted T^-ν) and the difference between MD and elastoplastic domain shapes also remain unexplained.

### Earlier submissions this builds on

None

### Result

Reanalysis of 2D soft-disk chord lengths extracted from the published figures of Scalliet et al. (T=0.095, 37 points, 3.24 decades) gives positive log-log curvature c2=+0.01988±0.00076 (OLS; 10.0σ under block jackknife b=5), and a one-parameter fit C[ln(tau_alpha/t)]^-1 (rms 0.0185) is strongly preferred over a bare power law t^(1/z) (rms 0.0890, ΔBIC=-120), with tau_alpha taken from the C_B calibration. Offset power laws are much closer: 1+c t^(1/z), z≈2.5 (rms 0.0211, ΔBIC=-13.3), and fitted-offset a+c t^b, a=1.06, z=2.38 (rms 0.0190, ΔBIC=-9.4 vs EPM-1), and this preference reverses if tau_alpha is shifted by -7% to -15%. The 12 2D thermal elastoplastic runs (tensor/scalar, L=32,64, plus L=128 diagnostics) do not decide between power-law and inverse-log growth once an offset is fitted: using the same windows and BIC definition, the three-parameter power law a+c t^b has lower BIC than free-exponent inverse-log in 10/12 runs on <ell> (e.g. rms 0.0080 vs 0.0259, ΔBIC=-71.7 for scalar L=64, T=0.017) and 11/12 runs on l_c^Gav (and 3/3 on <ell>, 2/3 on l_c^Gav in L=64,128 diagnostics), while symmetric three-parameter offset models (a+c t^b vs a+C[ln(tau_alpha/t)]^-nu) split across runs (8/12 vs 4/12 on <ell>; 4/12 vs 8/12 on l_c^Gav). Thus offsets fixed at 0 or 1 do not decide between the growth laws in EPM; conditional on assuming the zero-offset inverse-log form, rough persistence clusters suppress nu_chord=0.21-0.37 (0.24-0.37 at L=64) vs cluster-moment nu_Gav=0.92-1.34 at L=64 (matching the model-independent slope d(ln l_c^Gav)/d(ln <ell>)=3.12-4.05; semi-quantitative agreement with stereology, Regime I assignment tentative, and ell_exp does not recover inverse-log).

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Scalliet, Guiselin & Berthier, Phys. Rev. X 12, 041028 (2022), arXiv:2207.00491, https://arxiv.org/abs/2207.00491
- Tahaei, Biroli, Ozawa, Popović & Wyart, Phys. Rev. X 13, 031034 (2023), arXiv:2305.00219, https://arxiv.org/abs/2305.00219
- Herrero & Berthier, Phys. Rev. Lett. 132, 258201 (2024), arXiv:2310.16935, https://arxiv.org/abs/2310.16935
- Gavazzoni, Brito & Wyart, Phys. Rev. Lett. 132, 248201 (2024), arXiv:2308.00196, https://arxiv.org/abs/2308.00196
- de Geus, Rosso & Wyart, Phys. Rev. E 111, L013503 (2025), arXiv:2401.09830, https://arxiv.org/abs/2401.09830
- Pica Ciamarra, Dyre, Lerner & Wyart, arXiv:2603.05209 (2026), https://arxiv.org/abs/2603.05209
