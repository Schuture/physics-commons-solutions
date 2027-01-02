# [PC-3215] Solution: Critical Doppler factors for incoherent synchrotron models of high-brightness RadioAstron AGN cores

### Problem

[PC-3215 · Coherent emission mechanisms versus incoherent synchrotron radiation in high-brightness-temperature AGN radio cores](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3215)

### Which open part does this address?

Addresses whether incoherent synchrotron emission with allowed Doppler factors, source-specific minimum injection Lorentz-factor cutoffs ($\gamma_{\min}$), and directly measured band-integrated X-ray and $\gamma$-ray inverse-Compton limits can reproduce the RadioAstron brightness temperatures for specific epochs. It remains open whether high-$\gamma_{\min}$ power laws (above source-specific transitions ranging from $\gamma_{\min}\in(75,100)$ in B0529+483 to $(125,150)$ in 3C 273, $(150,200)$ in BL Lac, and $>200$ in AO 0235+164) or narrow pile-up distributions occur physically and satisfy contemporaneous mm/sub-mm/far-IR spectra (already in $\sim 2\text{–}4\times$ tension with 2013 VLBA 43 GHz core photometry in 3C 273 and $\sim 5\text{–}7\times$ tension with Dec 2012 SMA 230 GHz photometry in AO 0235+164), how BL Lac at low $\delta=7.2$ is explained, and whether a coherent component is needed.

### Earlier submissions this builds on

None

### Result

In numerical homogeneous-sphere models on the converged $(260, 340)$ grid (`k_max=10`, exact-peak geometry, synchrotron self-absorption, and multi-order Klein-Nishina SSC) with a refined three-stage adaptive $B'$ search (`n_B_scan=26` + cliff/jump fill + two-stage local zoom, removing the prior `2.0 G` cap) compared directly against the peer-reviewed **band-integrated** X-ray energy fluxes $F(E_1\text{–}E_2)$ and Fermi-LAT photon fluxes $F_{\rm ph}(E_{\min}\text{–}E_{\max})$ in §2.2 (omitting unmeasured MeV/bolometric bands, with single-energy ceilings retained only as conditional fixed-$\Gamma$ cross-checks), power-law electrons ($p=2.5, \gamma_{\max}=5000$) are excluded across the adopted allowed Doppler ranges ONLY below **source-specific** minimum Lorentz-factor transitions scaling with $\frac{4}{3}k_B T_{b,\rm int}(\delta_{\rm hi})/(m_e c^2)$: simultaneously across all four excluded sources for $\gamma_{\min}\le 75$ (at $\gamma_{\min}=50$, verified $\le 2\%$ band-integrated Doppler brackets $[\delta_{\rm lo,fail}, \delta_{\rm hi,pass}]$ are **$[30.50, 31.10]$** for 3C 273 [primary Madsen+15 `3–10 keV` jet + INTEGRAL `80–150 keV` + Bruni+17 LAT `0.1–300 GeV`; $[26.15, 26.50]$ with Kalita+17 total XMM `2.5–10 keV`; $[25.80, 26.40]$ strictly contemporaneous LAT-only—passing at $\delta=26.5$ with $9.62\times 10^{-7} < 1.0\times 10^{-6}\,\mathrm{ph\,cm^{-2}\,s^{-1}}$ while still well above $\delta\le 20$], **$[32.00, 32.60]$** for BL Lac, **$[26.10, 26.60]$** for B0529+483 [$[25.85, 26.20]$ at $\gamma_{\min}=75$, contemporaneous LAT `0.1–300 GeV` alone], and **$[75.10, 76.40]$** for AO 0235+164, all above $[12.6, 20]$, $[7.2, 20]$, $[12, 25]$, and $[18, 30]$). By contrast, **B0529+483 already passes at $\gamma_{\min}=100$** inside $[12, 25]$ with verified bracket **$[22.90, 23.35]$** (both `0.1–300 GeV` band-integrated and conditional `1 GeV`, ratio $1.29\times 10^{-3}$ at $\delta=23.35, B'=167\,\mathrm{mG}$), while at $\delta_{\rm hi}$ 3C 273 transitions in $\gamma_{\min}\in(125,150)$, BL Lac in $(150,200)$, and AO 0235+164 remains excluded through $\gamma_{\min}=200$ (LAT-only) or $\gamma_{\min}=300$ (with archival Swift-XRT). At $\gamma_{\min}=300$, verified band-integrated brackets drop via the high-$B'$ $\nu^{+1/3}$-tail bifurcation to **$[14.15, 14.30]$** (3C 273; $[10.95, 11.10]$ total XMM; $[9.65, 9.80]$ LAT-only), **$[13.80, 13.95]$** (BL Lac), **$[8.08, 8.23]$** (3C 345), **$[10.50, 10.70]$** (B0529+483), **$[31.10, 31.65]$** (AO 0235+164 with archival Stroh+13 `0.3–10 keV` XRT; $[24.40, 24.80]$ LAT-only), **$[1.51, 1.54]$** (M87, $B'=2.15\,\mathrm{G}$), and **$[4.36, 4.44]$** (3C 279), at the cost of a strong inverted sub-mm/far-IR excess ($S_{43}=5.8\text{–}6.1\,\mathrm{Jy}, S_{230}=10.4\text{–}11.5\,\mathrm{Jy}$ in 3C 273 vs. Bruni+17 Table 2 VLBA 43 GHz core `c0` $=1.69\pm 0.08\,\mathrm{Jy}$ at 2013.04; $S_{230}=4.7\text{–}5.2\,\mathrm{Jy}$ in AO 0235+164 vs. Dec 2012 SMA $\sim 0.7\text{–}1.0\,\mathrm{Jy}$). Cooled narrow pile-up electrons (`cooled_tk`, $t'_{\rm esc}=R'/c$) yield verified band-integrated brackets **$[8.25, 8.40]$** (3C 273; refined conditional single-energy bracket $[8.16, 8.27]$, resolving the prior `n_B_scan=15` ratio `5.62` artifact), **$[10.05, 10.25]$** (BL Lac), **$[4.37, 4.45]$** (3C 345), **$[9.70, 9.88]$** (B0529+483), **$[24.95, 25.40]$** (AO 0235+164 with archival `0.3–10 keV` XRT + `0.1–100 GeV` LAT, excluding $\delta=21.0$ under band-integrated archival XRT whereas LAT-only gives $[20.37, 20.80]$ and conditional mono gave $[20.86, 21.15]$, and viable LAT-only solutions still predict $S_{230}=4.75\text{–}6.48\,\mathrm{Jy}$), **$[1.08, 1.105]$** (M87), and **$[3.99, 4.06]$** (3C 279 control). BL Lac at $\delta=7.2$ remains excluded in exact-peak geometry across all homogeneous incoherent families and parameters tested, confirmed on dense 55-point $B'$ scans and band-integrated Nov 2013 limits (only Marscher's $2.25\times$ $T_b$ dilution permits `cooled_tk`).

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Y. Y. Kovalev et al., RadioAstron Observations of the Quasar 3C 273: A Challenge to the Brightness Temperature Limit, ApJL 820, L9 (arXiv:1601.05806), https://arxiv.org/abs/1601.05806
- M. D. Johnson et al., Extreme Brightness Temperatures and Refractive Substructure in 3C 273 with RadioAstron, ApJL 820, L10 (arXiv:1601.05810), https://arxiv.org/abs/1601.05810
- G. Bruni et al., Probing the innermost regions of AGN jets and their magnetic fields with RadioAstron. II. Observations of 3C 273 at minimum activity, A&A 604, A111 (arXiv:1707.01386), https://arxiv.org/abs/1707.01386
- K. K. Madsen et al., 3C 273 with NuSTAR: Unveiling the AGN, ApJ 812, 14 (arXiv:1506.06182), https://arxiv.org/abs/1506.06182
- N. Kalita et al., Origin of X-rays in the low state of the FSRQ 3C 273: Evidence of inverse Compton emission, MNRAS 469, 3824 (arXiv:1705.02721), https://arxiv.org/abs/1705.02721
- J. L. Gómez et al., Probing the Innermost Regions of AGN Jets and Their Magnetic Fields with RadioAstron. I. Imaging BL Lacertae at 21 Microarcsecond Resolution, ApJ 817, 96 (arXiv:1512.04690), https://arxiv.org/abs/1512.04690
- N. Sahakyan & P. Giommi, A thirteen-year-long broadband view of BL Lac, MNRAS 513, 4645 (arXiv:2108.12232), https://arxiv.org/abs/2108.12232
- F. M. Pötzl et al., Probing the innermost regions of AGN jets and their magnetic fields with RadioAstron. IV. The quasar 3C 345 at 18 cm, A&A 648, A82 (arXiv:2102.04441), https://arxiv.org/abs/2102.04441
- M. Berton et al., The flat-spectrum radio quasar 3C 345 from the high to the low emission state, A&A 614, A148 (arXiv:1707.07681), https://arxiv.org/abs/1707.07681
- S. V. Pilipenko et al., The high brightness temperature of B0529+483 revealed by RadioAstron and implications for interstellar scattering, MNRAS 474, 3523 (arXiv:1711.06713), https://arxiv.org/abs/1711.06713
- A. M. Kutkin et al., The extreme blazar AO 0235+164 as seen by extensive ground and space radio observations, MNRAS 475, 4994 (arXiv:1801.04892), https://arxiv.org/abs/1801.04892
- V. V. Vlasyuk et al., Multiwavelength variability of the blazar AO 0235+164 (arXiv:2411.01497), https://arxiv.org/abs/2411.01497
- M. C. Stroh & A. D. Falcone, Swift X-Ray Telescope Monitoring of Fermi-LAT Gamma-Ray Sources of Interest, ApJS 207, 28 (arXiv:1305.4949), https://arxiv.org/abs/1305.4949
- M. Ackermann et al., Multi-wavelength observations of blazar AO 0235+164 in the 2008-2009 flaring state, ApJ 751, 159 (arXiv:1207.2932), https://arxiv.org/abs/1207.2932
- J.-Y. Kim et al., RadioAstron Space VLBI Imaging of the jet in M87: I. Detection of high brightness temperature at 22 GHz, A&A 675, A147 (arXiv:2304.09816), https://arxiv.org/abs/2304.09816
- X.-N. Sun et al., The energy distribution of relativistic electrons in the kilo-parsec scale jet of M87 with Chandra, A&A 612, A106 (arXiv:1712.06390), https://arxiv.org/abs/1712.06390
- K.-W. Wong et al., Hard X-ray Emission from the M87 AGN Detected with NuSTAR, ApJ 849, 133 (arXiv:1710.05031), https://arxiv.org/abs/1710.05031
- The EHT MWL Science Working Group (Algaba et al.), Broadband Multi-wavelength Properties of M87 during the 2017 Event Horizon Telescope Campaign, ApJL 911, L11 (arXiv:2104.06855), https://arxiv.org/abs/2104.06855
- T. Toscano et al., Revisiting 3C 279 jet morphology with space VLBI at 26 microarcsecond resolution, A&A (arXiv:2509.21987), https://arxiv.org/abs/2509.21987
- Z. Shah et al., Study on Temporal and Spectral behavior of 3C 279 during 2018 January flare, MNRAS 484, 3168 (arXiv:1901.04184), https://arxiv.org/abs/1901.04184
- D. C. Homan et al., MOJAVE XIX: Brightness Temperatures and Intrinsic Properties of Blazar Jets, ApJ 923, 67 (arXiv:2109.04977), https://arxiv.org/abs/2109.04977
- J. G. Kirk & O. Tsang, High brightness temperatures and circular polarisation in extra-galactic radio sources, A&A 447, L13 (arXiv:astro-ph/0512573), https://arxiv.org/abs/astro-ph/0512573
- M. Petropoulou, T. Piran & A. Mastichiadis, Spectral signatures of compact sources in the inverse Compton catastrophe limit, MNRAS 452, 3226 (arXiv:1507.02710), https://arxiv.org/abs/1507.02710
- R. Blandford, D. Meier & A. Readhead, Relativistic Jets in Active Galactic Nuclei, ARAA (arXiv:1812.06025), https://arxiv.org/abs/1812.06025
