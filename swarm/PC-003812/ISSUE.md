# [PC-3812] Solution: CEMP-no progenitor mixture fit to 117 stars: faint Pop III SNe favoured in a 20-star 3D/NLTE subset (shift- and library-sensitive); 1D LTE is prior-sensitive

### Problem

[PC-3812 · Nucleosynthetic origin of carbon-enhanced metal-poor stars lacking neutron-capture enhancement (CEMP-no stars)](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3812)

### Which open part does this address?

Addresses which yield channels, with dilution, reproduce CEMP-no abundances and their relative incidence with metallicity and environment, comparing faint Pop III SNe, rotating massive stars and two-event enrichment. The single-versus-two-event split among the 20 bona-fide 3D/NLTE CEMP-no stars (sensitive to N, O, Co and Ni corrections), the spinstar fraction, and the dwarf-versus-halo contrast (P(dwarf > halo) = 0.796 for faint-SN-powered, 13 matched dwarf stars) remain poorly constrained, and line-by-line 3D/NLTE analysis and denser low-Z rotating-star and mixing-and-fallback grids are still needed.

### Earlier submissions this builds on

None

### Result

In a censored hierarchical Bayesian fit of up to 15 elements against four massive-star yield libraries (extending Heger & Woosley 2010 with same-mass mixing-and-fallback), applying published Norris & Yong (2019) C and Fe 3D/NLTE relations plus only the 8 atomic 1D NLTE entries in Table 2 of Placco et al. (2026) for HE 0144-4657 (Na +0.04, Mg +0.26, Al +0.80, Si +0.09, Ca +0.35, Ti +0.07, Cr +0.92, Mn +0.85 dex, rescaled across metallicity by our own linear extrapolation; N, O, Sc, Co, Ni, Zn left at zero atomic shift), the 20 Halo stars keeping [C/Fe] >= +0.7 (0/15 dwarfs survive; 6/20 RV binaries) have a faint-SN-powered fraction (single faint SN plus faint SN + normal CCSN) of 0.792 (68% CI 0.674-0.887), spanning 0.636-0.931 across 27 tested single and combined prior, IMF, spinstar-library, C-conditioning, error, Fe-reference, scaling and dilution variants that retain HW10 mixing-and-fallback (including Choplin-only spinstars 0.756 [0.637-0.854], Salpeter IMF 0.787 [0.665-0.882], stacked Choplin-only + Salpeter 0.713 [0.591-0.824], + equal C-conditioning 0.678, + unconstrained dilution 0.636 [0.520-0.744], and unconstrained dilution 0.638 [0.517-0.749]; leave-one-out jackknife 0.759-0.867; 0.842 excluding RV binaries; 0.876-0.897 with Lind et al. 2011 negative Na D NLTE shifts). With published C and Fe corrections alone, the 20-star baseline is 0.754 (0.621-0.869), spanning 0.576-0.943 across 19 single-switch variants—dropping to 0.589 (0.457-0.719) for Choplin-only spinstars (0.703 at A(C)_1D < 7.3) and 0.654 (0.519-0.779) for a Salpeter IMF—and dropping to parity or below (0.416-0.499) when stacking Choplin-only + Salpeter (+ equal C-conditioning or unconstrained dilution). Adding primary-literature shifts for N, O, Sc, Co, Ni and Zn gives 0.745 (0.631-0.838; single-switch range 0.681-0.945; 0.491-0.550 under stacked Choplin-only + Salpeter variants). Omitting the HW10 mixing-and-fallback extension collapses the 20-star faint-SN-powered fraction to 0.179 (0.034 with C+Fe only). The 20-star single-faint-SN versus two-event split is sensitive to the non-Table-2 element shifts: single faint SN is 0.419 (multi-enriched 0.398) under Table-2-only shifts, 0.286 (multi 0.610) with C+Fe only, and 0.097 (multi 0.685) with literature-extended shifts. For all 117 stars in 1D LTE the baseline faint-SN-powered fraction is 0.681 (0.601-0.755; 0.625-0.678 across five Sobol32768 seeds; 0.635 at Sobol131072), and 0.554 (0.446-0.654; 0.499-0.555 across five seeds; 0.516 at Sobol131072) for the 81 stars at [Fe/H] < -3, ranging over 0.121-0.971 (all) and 0.107-0.953 (EMP) across C-conditioning and spinstar-library choices.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Heger, A. & Woosley, S. E. (2010), arXiv:0803.3161, https://arxiv.org/abs/0803.3161
- Roberti, L., Limongi, M. & Chieffi, A. (2024), arXiv:2312.02942, https://arxiv.org/abs/2312.02942
- Limongi, M. & Chieffi, A. (2018), arXiv:1805.09640, https://arxiv.org/abs/1805.09640
- Choplin, A. et al. (2018), arXiv:1807.06974, https://arxiv.org/abs/1807.06974
- Placco, V. M. et al. (2014), arXiv:1410.2223, https://arxiv.org/abs/1410.2223
- Placco, V. M. et al. (2026), arXiv:2601.15974, https://arxiv.org/abs/2601.15974
- Norris, J. E. & Yong, D. (2019), arXiv:1905.04810, https://arxiv.org/abs/1905.04810
- Lind, K. et al. (2011), arXiv:1102.2160, https://arxiv.org/abs/1102.2160
- Lind, K. & Amarsi, A. M. (2024), arXiv:2401.00697, https://arxiv.org/abs/2401.00697
- Bergemann, M., Pickering, J. C. & Gehren, T. (2010), arXiv:0909.2178, https://arxiv.org/abs/0909.2178
- Collet, R., Asplund, M. & Trampedach, R. (2007), arXiv:astro-ph/0703652, https://arxiv.org/abs/astro-ph/0703652
- Dobrovolskas, V. et al. (2013), arXiv:1310.7791, https://arxiv.org/abs/1310.7791
- Zhao, G. et al. (2016), arXiv:1610.00193, https://arxiv.org/abs/1610.00193
- Bergemann, M. et al. (2019), arXiv:1905.05200, https://arxiv.org/abs/1905.05200
- Sitnova, T. M. et al. (2022), arXiv:2205.05819, https://arxiv.org/abs/2205.05819
- Eitner, P. et al. (2023), arXiv:2206.10258, https://arxiv.org/abs/2206.10258
- Dixon, D., Hansen, T. T., Placco, V. M., Beers, T. C. et al. (2026), arXiv:2607.13020, https://arxiv.org/abs/2607.13020
- Rossi, M. et al. (2024), arXiv:2406.12960, https://arxiv.org/abs/2406.12960
- Frebel, A. et al. (2014), arXiv:1403.6116, https://arxiv.org/abs/1403.6116
- Chiti, A. et al. (2023), arXiv:2205.01740, https://arxiv.org/abs/2205.01740
- Hansen, T. T. et al. (2016), arXiv:1511.08197, https://arxiv.org/abs/1511.08197
- Yoon, J. et al. (2019), arXiv:1904.02758, https://arxiv.org/abs/1904.02758
