# [PC-7012] Solution: Partial sensitivity budget for the Galacticus–Symphony projected subhalo discrepancy at 10¹³ M☉, z=0.5, from SatGen runs and published benchmarks

### Problem

[PC-7012 · Projected CDM subhalo abundance near strong lenses and the simulation discrepancy](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7012)

### Which open part does this address?

It quantifies the expected statistical precision of a 49-host sample (with a caveated secondary check on the published unmatched Gannon et al. 2025 Fig. 5 comparison) and estimates the size of individual candidate effects (cosmology and host mass, host selection, halo finder, artificial disruption, SatGen sensitivity to the He et al. 2025 DASH/BO18-vs-HBT+ unbinding offset, and separated parent-halo vs. outside-R_vir pre-infall stripping). It does not establish formal statistical significance on matched host catalogs, does not measure Galacticus's own calibration uncertainty or isolate the Yang et al. (2020) vs. Du et al. (2024) switch in Galacticus, does not combine non-orthogonal effects into a reconciled band or Σ_sub estimate, and does not reach the requested <0.1 dex uncertainty; those require direct analysis of the access-restricted SymphonyGroup catalogs and controlled Galacticus runs.

### Earlier submissions this builds on

None

### Result

For a 10¹³ M☉ host at z=0.5 (Planck 2018), 224 SatGen merger trees with two-stage parent-halo stripping (verified to +3.78% at ≥10⁸ M☉ and -0.61% at ≥9.9×10⁸ M☉ against an expanded 48-tree ψ_res=10⁻⁵·³ run) give f_sΣ_sub = (11.46 ± 0.32 SE)×10⁻³ kpc⁻² at 10–20 kpc (Gannon et al. Table 2: 10.7 ± 3.81 host scatter) and (10.99 ± 0.26 SE)×10⁻³ kpc⁻² within 50 kpc. Under SatGen's host-to-host scatter (35.5% in <50 kpc at m_b ≥ 10⁸ M☉, 45.1% at ≥ 9.9×10⁸ M☉; 16.8%/19.7% in <R_vir), a 49-host ensemble mean has expected sampling precision 5.07% (6.44% at 9.9×10⁸) in <50 kpc and 2.41% (2.81%) in <R_vir; separately, a caveated two-sample Welch check on the published unmatched Gannon et al. Fig. 5 curves (N=224 vs 49) yields t = 11.64 at m/M_h = 1.84×10⁻⁴ in <50 kpc (ratio 0.444) and t = 21.38 in <R_vir (where Fig. 5 plots ratio 0.60–0.63 rather than 0.40). Pure cosmology (Planck 2018 vs Chinchilla at 10¹³·⁰ M☉) is negligible (1.016× in <50 kpc, 1.023× in <R_vir at ≥ 9.9×10⁸ M☉), whereas using SymphonyGroup's actual z=0.5 host mass (10¹²·⁸⁶ M☉, Nadler et al. 2023 Table 1 note & Sec. 2.2.3) gives base/matched = 1.217× (<50 kpc) and 1.398× (<R_vir) at fixed m_b ≥ 9.9×10⁸ M☉ (0.988× <R_vir and 0.893× raw N_50 at fixed m_b/M_h). Separating pre-infall stripping mechanisms: parent-halo stripping of indirect infallers (SatGen twostage/w=0 = 0.493 ± 0.029 in <50 kpc) is already modeled in full Galacticus (Du et al. 2025) and does not reduce Gannon et al.'s amplitude, whereas outside-R_vir stripping/accretion shutoff (Behroozi et al. 2014; Nadler et al. 2023 M_peak ≈ 1.30 M_acc, omitted in Galacticus) gives 0.982 ± 0.007× from smooth extended-NFW host tides (2 R_vir) and 0.825 ± 0.007× (outer-shell track; 0.832 ± 0.008× with σ=0.15 scatter) to 0.780 ± 0.009× (full shutoff rescaling) at M_acc/M_peak = 0.77 in <50 kpc. Attributing the increase from Nadler et al.'s ~25% (Sym/Gal = 0.803 at z=0, matched hosts, <R_vir, Yang et al. 2020) to Gannon et al.'s ~1.67–2× (z=0.5, unmatched hosts, <R_vir and <50 kpc, Du et al. 2024) to the Galacticus calibration switch remains an untested hypothesis, since no Galacticus run isolates it and redshift, host matching, higher-order substructure treatment, and aperture also differ; in fact, an exact zero-extrapolation 2D Abel projection of Nadler et al. Fig. 19 shows inner-halo radial depletion already yielded a 0.740 (1.35×) projection factor inside R_proj < 0.1172 R_vir (total 2D excess 1.68×; 1.64–1.73× over 0.10–0.25 R_vir) under Yang et al. (2020) with matched hosts at z=0 — matching Gannon et al. Fig. 5's <50 kpc/<R_vir ratio (0.444/0.599 = 0.741) and leaving a residual 1.28–1.34× virial-volume shift. Separately, applying He et al. (2025) Eq. 4 raises SatGen <50 kpc by 1.58–1.83× (to 17.24–19.97×10⁻³ kpc⁻²), illustrating sensitivity within DASH-calibrated SatGen to the BO18-vs-HBT+ unbinding offset rather than measuring Galacticus's calibration uncertainty. Because non-orthogonal factors (also including Symfind/Rockstar at 1.15–2.20× in MW at fixed m_peak, smaller at fixed m_bound, and artificial disruption) pull in competing directions and SymphonyGroup catalogs remain access-gated, no reconciled band or derived Σ_sub is claimed.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Gannon et al. (2025), arXiv:2501.17362, https://arxiv.org/abs/2501.17362
- Nadler et al. (2023), arXiv:2209.02675, https://arxiv.org/abs/2209.02675
- Yang et al. (2020), arXiv:2003.10646, https://arxiv.org/abs/2003.10646
- Behroozi et al. (2014), arXiv:1310.2239, https://arxiv.org/abs/1310.2239
- Mansfield et al. (2024), arXiv:2308.10926, https://arxiv.org/abs/2308.10926
- Benson & Du (2022), arXiv:2206.01842, https://arxiv.org/abs/2206.01842
- Du et al. (2024), arXiv:2403.09597, https://arxiv.org/abs/2403.09597
- He, Han & Li (2025), arXiv:2408.04470, https://arxiv.org/abs/2408.04470
- Du et al. (2025), arXiv:2503.07728, https://arxiv.org/abs/2503.07728
- Gilman et al., arXiv:2511.07513, https://arxiv.org/abs/2511.07513
- Keeley/Gilman et al., arXiv:2606.05277, https://arxiv.org/abs/2606.05277
- Zhang et al., arXiv:2610.31881, https://arxiv.org/abs/2610.31881
