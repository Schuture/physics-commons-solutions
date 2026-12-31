# [PC-1000] Solution: Cosmic-ray halo models compared on non-redundant AMS-02 nuclear ratios and 10Be/9Be, with matched halo-extent bounds and a finite-Péclet analysis of two-zone grammage

### Problem

[PC-1000 · What sets the Milky Way’s cosmic-ray confinement halo?](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1000)

### Which open part does this address?

Addresses which vertical transport profiles can account for non-redundant stable secondary ratios and published 10Be/9Be under matched halo-extent bounds, and how 10Be/9Be measurements (including an unfitted comparison with provisional AMS-02 data over 0.34–18.2 GeV/n and higher-energy forecasts) separate the competing candidates. It does not identify the physical mechanism or fix the halo extent: matched small-halo and two-zone outflow models tie under correlated systematics and in cross-section-profiled data χ², while converged self-generated turbulence trails both; cross-section uncertainties, peer-reviewed AMS-02 Be isotope tables and covariance matrices, higher-energy Be isotope data, reacceleration, and anisotropic 3D transport remain open.

### Earlier submissions this builds on

None

### Result

In steady-state isotropic-diffusion models without reacceleration, with force-field modulation, fixed DRAGON2/Evoli2019 fragmentation cross-sections, and matched inner-halo extent bounds (H, H1 ≤ 25 kpc), fits to a non-redundant 283-point CRDB v4.2 spanning tree (7-year AMS-02 Be/C, B/O, C/O, N/O + 17 published pre-AMS 10Be/9Be; excluding redundant B/C and Be/B) give χ²/dof = 201.7/275 (broken-diffusion small halo, interior H = 20.8 kpc, AIC = 217.7), 217.3/275 (matched two-zone outflow, H2 = 30 kpc, interior H1 = 21.9 kpc, AIC = 233.3; 217.2 at H2 = 40 kpc; vs geometry-limited 242.3 at H2 = 14 kpc, H1 ≤ 13.5 kpc, and 220.3 for H ≤ 13.5 kpc small halo), 293.3/276 (converged conservative-FV+BDF2 self-generated turbulence with Evoli+2018 R_d = 10 kpc flux-tube dilution, H_box = 70 kpc, AIC = 307.3; grid-refined ≤ 1.04%, direct refined refit 295.5, direct H_box = 120 kpc refit 293.2, box-height invariant ≤ 0.015% across 70–120 kpc and ≤ 0.19% down to 25 kpc; free n0: 293.1/275; R_d = 20 kpc check: 264.5/276; free l0 ∈ [5, 150] pc check: 243.9/275, B0 = 3.23 μG, AIC = 259.9; strictly planar R_d = ∞ diverges by 32.1% across 25–120 kpc via streaming saturation), and 678.9–852.0/276 (pure-diffusion giant CGM halo, dropping to 285.5/275 with disk advection u1 = 36.3 km/s + break and to 88.0/201 for R ≥ 10 GV vs 96.9–108.8 for 1D models). Alternative non-redundant spanning trees and shared-species statistical covariance preserve the modest diagonal gap (Δχ² = 9.4–15.6). Under correlated systematic errors (ℓ = 0.5–2.0 dec), matched small-halo (198.4/260.3/349.8, AIC 214.4/276.3/365.8) and two-zone H2 = 30 kpc (200.3/260.9/347.9, AIC 216.3/276.9/363.9) statistically tie (remaining competitive under joint 2D energy × species covariance and wider H, H1 ≤ 40 kpc bounds where B leads by −1.4/−3.5/−5.8), whereas refitted converged self-generated turbulence (210.8/271.6/360.4, AIC 224.8/285.6/374.4, k = 7) narrows its diagonal gap yet remains +8.5 to +10.5 AIC behind the leader at every ℓ. Profiling five cross-section nuisances collapses small-halo (138.8 + 16.8 = 155.6 at H = 11.91 kpc) and two-zone H2 = 30 and 14 kpc (138.9 + 21.1/21.2 = 160.0 at H1 = 12.50/12.40 kpc) to Δχ²_data = 0.1 (Δχ²_tot = 4.4, ~3σ pulls), while converged self-generated turbulence pulls strictly interior (B0 = 2.05 μG, z_gas = 1.17 kpc, ξ_W = 1.19×10⁻⁴, vA,max = 22.8 km/s) to 161.9 + 14.1 = 176.0 (+20.4 total / +23.1 data behind small-halo; +16.0 total behind two-zone) and does not tie. In 10Be/9Be benchmarks marginalized over 10% normalization uncertainty, matched H2 = 30 kpc two-zone outflow (r(10/0.5) = 1.910) separates from converged self-generated turbulence (r = 3.006; HELIX 5%: 90.1, AMS-02-band 3%: 393.3) and giant-CGM (r = 2.607; HELIX 5%: 57.2, AMS-02-band 3%: 191.4)—with curvature-driven inner- vs extended-halo separation surviving ±5% energy-dependent XS slope uncertainty (Δχ² = 18.2–33.6 at AMS-02-band 3%, 121–238 at 50 GeV/n 3%)—while B vs small-halo separation (19.3 at AMS-02-band 3%, 40.5 at 50 GeV/n 3%) drops to 1.4–1.9 under ±3% XS slope uncertainty. Comparing unfitted model curves against 17 digitized provisional AMS-02 10Be/9Be points over 0.34–18.2 GeV/n (PoS(ECRS2026)015, doi:10.22323/1.528.0015; empirical r(10/0.5) = 1.905; diagonal errors without unreleased covariance) provisionally favors the flatter inner-halo shapes of two-zone (pure-shape χ² = 15.1–15.8) and small-halo (19.7) over steeper giant-CGM (46.7) and converged self-generated turbulence (91.5) stably across φ = 500–700 MV, though at current 6–11% provisional errors ±5% XS slope uncertainty absorbs extended-halo tension (46.7→13.9, 91.5→18.0). Taking the stable-nucleus limit of Schroer (2026) Appendix A Eqs. (3) and (13)–(15) (of which main-text Eq. 2 is a stated approximation) yields the finite-Péclet outer conductance [D2/(H2−H1)] Pe2/(exp(Pe2)−1), Pe2 = u2(H2−H1)/D2: for u1 = 0, γH = 1 this gives exact u2/(1−exp(−Pe2)) vs Eq. (2)'s 26.65% difference relative to Eq. (2) at 10 TV; for u1 = 9 km/s, γH = 2.7, replacing u2 by the adiabatic effective speed u2,eff = u1 + (2+γH)(u2−u1)/3 = 558.9 km/s in both formulas reduces the 10 TV error relative to Eq. (15) from −15.11% to +0.16%, whereas literal u2 = 360 km/s leaves Eq. (2) as printed +9.70% off and literal u2/(1−exp(−Pe2)) +38.94% off.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Evoli, Blasi, Morlino & Aloisio (2018), PRL 121, 021102, arXiv:1806.04153, https://arxiv.org/html/1806.04153
- Schroer (2026), arXiv:2604.01815, https://arxiv.org/html/2604.01815
- Li & Taylor (2026), arXiv:2606.23317, https://arxiv.org/html/2606.23317
- Maurin, Ferronato Bueno & Derome (2022), A&A 667, A25, arXiv:2203.07265, https://arxiv.org/abs/2203.07265
- Maurin (2026), EPJC 86, 1446, arXiv:2609.07630, https://arxiv.org/abs/2609.07630
- Chernyshov, Ivlev & Dogiel (2024), A&A 686, A165, arXiv:2309.04772, https://arxiv.org/abs/2309.04772
- Di Mauro, Korsmeier & Cuoco (2024), PRD 109, 123003, arXiv:2311.17150, https://arxiv.org/abs/2311.17150
- Zhao, Bi, Fang & Yin (2024), PRD 109, 083036, arXiv:2402.04659, https://arxiv.org/abs/2402.04659
- Zhang et al. (2024), arXiv:2401.17308
- Ocampo-Peleteiro (for the AMS Collaboration) (2026), PoS(ECRS2026)015, doi:10.22323/1.528.0015, https://pos.sissa.it/528/015/pdf
