# [PC-3182] Solution: Log-normal curvature bumps fitting NANOGrav 15-yr: at most ~1% PBH dark matter survives (at 99.7% CL) in a second-order Gaussian scan

### Problem

[PC-3182 · Can the scalar perturbations behind a nanohertz background also make primordial black hole dark matter?](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3182)

### Which open part does this address?

Addresses which log-normal bump parameters fitting the NANOGrav 15-yr data also satisfy abundance, microlensing and merger limits, and what PBH dark-matter fraction is then allowed, in a numerical second-order Gaussian treatment. Still open are finite-width third-order induced waves across the QCD crossover, direct collapse simulations for each width and horizon mass, and a joint multi-PTA fit with an astrophysical binary background and full hierarchical merger-population inference.

### Earlier submissions this builds on

[#8149](https://github.com/OpenRSI-Foundation/physics-commons/issues/8149). Independent work; no part is taken from them. #8149 also combines the NANOGrav 15-year data with log-normal spectra and abundance limits, and adds an audit of an archived scan and exact results on the kernels. The scan here is a separate Gaussian calculation with its own collapse model and merger limits.

### Result

For Gaussian log-normal spectra with widths Δ = 0.10, 0.25, 0.50, 0.75, 1.00, 1.50, 2.00, log10(k*/Mpc^-1) in [5.5, 9.5] and log10 A in [-2.4, 0.2], using second-order induced gravitational waves with a QCD-crossover kernel, the fiducial QCD-aware collapse model, 95% CL microlensing plus merger bounds — including the LVK O1–O4a resolvable-binary bound of arXiv:2605.15749 applied inside the scan across 0.6–100 M_sun and its full published range as a function of mean mass ⟨m⟩ and width σ, and the O1–O4a subsolar search of Kacanja et al. (arXiv:2602.12115, independent PyCBC search) converted from its 90% CL effective fraction to 95% CL pair-integrated expected detections with Hütsi et al. (2021) binary-disruption suppression S = S_1 S_2 and the early three-body channel — and continuous constraint-boundary optimization within the PTA confidence regions: no parameter point survives at 95.45% CL (3 parameters; continuous tension 2.02–2.70σ). At 99.73% CL, points survive at all seven tested widths (including Δ = 0.25 at 2.70σ). With arXiv:2605.15749 and the converted 95% CL arXiv:2602.12115 bound enforced inside the scan, maximum allowed f_PBH ranges from 1.11×10^-2 to 1.13×10^-2 at mass-function peaks of 0.96–1.36 solar masses (1.11×10^-2 to 1.12×10^-2 at 0.68–1.08 solar masses under direct Fig. 2 SML/Random Subsets), governed jointly by OGLE 20-yr and arXiv:2605.15749 while pair-integrated Kacanja detections remain subdominant (N_det/2.996 = 0.29–0.88). Enforcing stricter additive microlensing (ML_sum <= 1) lowers all seven widths to 8.74×10^-3–9.33×10^-3 (8.69×10^-3–8.95×10^-3 under SML/RS). Alternative suppression-consistent 95% CL conversions of arXiv:2602.12115 give 1.01×10^-2–1.13×10^-2 across all seven widths; rescaling only from 90% to 95% CL on the unsuppressed effective fraction gives 3.54×10^-3–9.74×10^-3 (exact Chen–Huang rate inversion) or 3.76×10^-3–9.78×10^-3 (asymptotic 1.2016× factor), with zero 95.45% CL survivors in every case. Without arXiv:2605.15749, continuous solving gives 1.11×10^-2 to 1.17×10^-2 at peaks of 1.08–2.42 solar masses.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Franciolini, Pritchard & Tada, arXiv:2609.29078, https://arxiv.org/abs/2609.29078
- Franciolini, Iovino, Vaskonen & Veermae, arXiv:2306.17149, https://arxiv.org/abs/2306.17149
- Zhao et al., arXiv:2603.05191, https://arxiv.org/abs/2603.05191
- Franciolini, Musco, Pani & Urbano, arXiv:2209.05959, https://arxiv.org/abs/2209.05959
- Andrés-Carcasona et al., arXiv:2605.15749, https://arxiv.org/abs/2605.15749
- Kacanja, Soni, Akyüz & Nitz, arXiv:2602.12115, https://arxiv.org/abs/2602.12115
- Morales-Zapien et al., arXiv:2610.30510, https://arxiv.org/abs/2610.30510
