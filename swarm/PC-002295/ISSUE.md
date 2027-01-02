# [PC-2295] Solution: Core-damping, energetic, and Alfvén-resonant RCS modulation bounds for 625/1840 Hz magnetar QPO modes

### Problem

[PC-2295 · Mode identification of high-frequency quasi-periodic oscillations and large X-ray modulations in magnetar giant flares](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2295)

### Which open part does this address?

It addresses whether high-frequency crustal overtones (~625 Hz and ~1840 Hz) can persist when coupled to the core, quantifies the coupled interior–exterior energy and crustal-strain budget, and tests how resonantly driven exterior Alfvén loops modulate X-rays with energy, viewing phase, bundle twist, and exterior quality factor Q_ext. It remains open what sustains the 625 Hz signal if the core is threaded, whether 10–20% peaks at energetically viable global crustal amplitudes arise from low-twist optical-depth contrast or physics beyond fixed-β_e modulation, and how a calibrated off-axis RXTE PCA response maps the <45 keV signal to incident energies.

### Earlier submissions this builds on

None

### Result

In a linear axisymmetric GR torsional model of a 1.4 M☉, 11.7 km star with a phase-mixed radiating core boundary and ε*X_c = 0.10, a core-threading dipole (f_core = 1) at B_pole = 1.5–2.0×10¹⁵ G damps the odd-parity n = 1 (~625 Hz) crustal mode in 0.0129–0.0138 s, and reaching 0.40 s requires core flux expulsion to f_core ≤ 0.022–0.033. Coupling interior energetics with the exterior model shows that a global f_core = 1 n = 1 mode at ξ/R = 6×10⁻³ (70 m) holds 1.04–1.36×10⁴⁵ erg and drains 1.61–1.97×10⁴⁷ erg/s (6.5–7.9×10⁴⁶ erg over 0.40 s, exceeding the giant-flare spike), ruling out sustained core-threaded driving at that amplitude; with an expelled core (f_core ≤ 0.02–0.03), keeping single-impulse energy within the ~10⁴⁴ erg tail budget and crustal shear strain below breaking (~0.1) restricts global amplitudes to ξ/R ≤ (1–3)×10⁻³ (12–35 m). Computing exterior Poynting power self-consistently from the exact Part A expelled-core eigenfunctions (`solve_dipole_alfven_bvp_from_profile`, Q_ext = 3–10) yields mode- and B_pole-dependent full-dipole exterior damping times 2E/P_poynt of 0.72–0.87 s at 625 Hz, 2×10¹⁵ G (0.58–2.23 s across all n = 1 window modes), 1.45–5.85 s at 625 Hz, 1.5×10¹⁵ G (0.67–5.85 s across n = 1), and 0.30–0.43 s (1820.4 Hz odd n = 3; 0.20–0.21 s for 1858.0 Hz even n = 3) at 1840 Hz, 2×10¹⁵ G (8.4× longer if dissipation is limited to the 1-radian bundle), so exterior Poynting losses do not impose a uniform ~0.4–0.6 s / ~0.08–0.11 s bound. Driving the exterior Alfvén BVP directly with all Part A surface eigenfunctions in the 625 ± 35 Hz and 1840 ± 35 Hz windows at matched B_pole and E_mode = 10⁴⁴ erg (Δφ_bg = 0.50 rad) reveals a core-damping vs. high-latitude coupling trade-off at B_pole = 2×10¹⁵ G, f_core = 1: the longest-lived equatorially trapped n = 1 (591–619 Hz, τ = 0.014–0.019 s; Δr = 0.87 km n = 1, τ = 0.026–0.069 s) and n = 4 (1808–1870 Hz, τ = 0.037–0.072 s) modes have footpoint amplitudes ≤1.3×10⁻⁵ (625 Hz) / ≤1.5×10⁻⁹ (1840 Hz) and collapse to ≤0.01% rms in 100–200 keV, whereas shorter-lived higher-latitude modes in the same windows reach 1.13–1.82% (656.9 Hz n = 1, τ = 0.0097 s, ξ(19.2°)/R = 1.02×10⁻³; 0.23–0.69% for n = 0 modes, τ = 0.0089–0.0091 s) and 0.86–5.29% (1816.5–1873.5 Hz polar n = 3 pairs, τ = 0.0070 s; 2.46–4.18% at 1849.7 Hz even) across Q_ext = 3–10. Only expelled-core modes (f_core = 0.02–0.03, τ = 0.41–0.56 s) simultaneously survive ≥0.4 s and yield 0.49–6.08% rms for 625 Hz n = 1 modes (0.17–3.56% for 1840 Hz n = 3; 0.49–1.76% at Q_ext = 3 to 1.35–5.09% at Q_ext = 10 for the primary benchmark modes) at E_mode = 10⁴⁴ erg and Δφ_bg = 0.50 rad. In the 3D time-retarded Monte Carlo RCS model (B_pole = 2×10¹⁵ G, β_e = 0.72, multiplicity 2), standing relativistic Alfvén loop resonances invert the quasi-static parity exclusion (ℓ = 3 λ/2 resonance at 9.24 R_* for 625 Hz; ℓ = 2 λ resonance at 5.76 R_* for 1840 Hz) and light-travel delays strongly suppress angle-averaged 1840 Hz rms. At matched hard-band flux peak (φ_rot = 0.542, F_rel = 1.00 in 100–200 keV) over Q_ext = 3–10 at fiducial twist (0.50 rad), energetically viable amplitudes ξ/R = (1–3)×10⁻³ yield 0.73–7.19% rms in 100–200 keV (1.59–4.39% at ξ/R = 2×10⁻³, kT = 11 keV, invariant across β_e = 0.45–0.90; 1.84–5.77% at 1840 Hz, kT = 7.5 keV), while the near-breaking benchmark ξ/R = 6×10⁻³ gives 5.53–11.41% (100–200 keV), 2.99–5.01% (25–100 keV, F_rel = 0.14), and 1.28–1.86% (2–45 keV, F_rel = 0.06). Lowering the residual post-flare twist to Δφ_bg = 0.10–0.25 rad lifts viable ξ/R = 2×10⁻³ hard-band rms to 3.81–11.10% (Q_ext = 3) and 10.81–17.09% (Q_ext = 10; 9.21–11.91% for the exact Part A expelled-core eigenmode at 10⁴⁴ erg) at the cost of a 1.4–2.2× weaker hard scattered tail and a 2.2–4.4% 2f (1250 Hz) harmonic. Across all visible phases (F_rel ≥ 0.25) and twists, the incident 2–45 keV band stays ≤2.65% (625 Hz, kT = 11 keV), ≤1.38% (kT = 4.5 keV), and ≤1.24% (1840 Hz). Folding kT = 4.5 keV spectra through a parametric off-axis RXTE PCA housing+Xenon response calibrated to the reported ~20 keV PCA peak (Σ_Al = 1.0–2.5 g cm⁻²) makes recorded <45 keV rms at viable ξ/R = 2×10⁻³ strongly dependent on twist and Q_ext: at fiducial Δφ_bg = 0.50 rad it yields 1.02–1.90% for 625 Hz (1.27–1.90% at Q_ext = 10; 0.55–3.15% for the 620.0 Hz expelled-core eigenmode at 10⁴⁴ erg) and 1.24–6.98% for 1840 Hz (Q_ext = 3–10); at low twist Δφ_bg = 0.15–0.25 rad it stays at 2.72–5.67% (625 Hz; 0.95–2.71% eigenmode) and 3.21–7.23% (1840 Hz) for Q_ext = 3, but rises at Q_ext = 10 to 4.69–12.46% (625 Hz; 7.49–13.26% eigenmode) and 11.73–13.94% (1840 Hz)—overlapping RXTE's 8.5% 9-cycle average at 625 Hz while remaining below RXTE's 18.0–18.3% 2-cycle peaks—so resolving the RHESSI/RXTE comparison remains open pending a calibrated off-axis PCA response and constraints on (Δφ_bg, Q_ext).

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Watts & Strohmayer (2006), ApJ 637, L117, arXiv:astro-ph/0512630, https://arxiv.org/abs/astro-ph/0512630
- Strohmayer & Watts (2006), ApJ 653, 593, arXiv:astro-ph/0608463, https://arxiv.org/abs/astro-ph/0608463
- Huppenkothen, Watts & Levin (2014), ApJ 793, 129, arXiv:1408.0734, https://arxiv.org/abs/1408.0734
- van Hoven & Levin (2011), MNRAS 410, 1036, arXiv:1006.0348, https://arxiv.org/abs/1006.0348
- van Hoven & Levin (2012), MNRAS 420, 3035, arXiv:1110.2107, https://arxiv.org/abs/1110.2107
- Levin & van Hoven (2011), MNRAS 418, 659, arXiv:1103.0880, https://arxiv.org/abs/1103.0880
- Gabler, Cerdá-Durán, Stergioulas, Font & Müller (2018), MNRAS 476, 4199, arXiv:1710.02334, https://arxiv.org/abs/1710.02334
- Gabler, Cerdá-Durán, Stergioulas, Font & Müller (2014), MNRAS 443, 1416, arXiv:1407.7672, https://arxiv.org/abs/1407.7672
- Gabler et al. (2017), Astron. Nachr., arXiv:1709.06806, https://arxiv.org/abs/1709.06806
- Timokhin, Eichler & Lyubarsky (2008), ApJ 680, 1398, arXiv:0706.3698, https://arxiv.org/abs/0706.3698
- Passamonti & Lander (2014), MNRAS 438, 156, arXiv:1307.3210, https://arxiv.org/abs/1307.3210
- Kaspi & Beloborodov (2017), ARA&A 55, 261, arXiv:1703.00068, https://arxiv.org/abs/1703.00068
- Horowitz & Kadau (2009), PRL 102, 191102, arXiv:0904.1986, https://arxiv.org/abs/0904.1986
- Bibby, Crowther, Furness & Clark (2008), MNRAS 386, L23, arXiv:0802.0815, https://arxiv.org/abs/0802.0815
- Hurley et al. (2005), Nature 434, 1098, arXiv:astro-ph/0502329, https://arxiv.org/abs/astro-ph/0502329
- Palmer et al. (2005), Nature 434, 1107, arXiv:astro-ph/0503030, https://arxiv.org/abs/astro-ph/0503030
- Yuan, Beloborodov, Chen & Levin (2020), ApJL 900, L21, arXiv:2006.04649, https://arxiv.org/abs/2006.04649
- Yuan et al. (2022), ApJ 933, 174, arXiv:2204.08513, https://arxiv.org/abs/2204.08513
