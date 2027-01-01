# [PC-3215] Solution: Critical Doppler factors for incoherent synchrotron models of high-brightness RadioAstron AGN cores

### Problem

[PC-3215 · Coherent emission mechanisms versus incoherent synchrotron radiation in high-brightness-temperature AGN radio cores](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3215)

### Which open part does this address?

Addresses whether incoherent synchrotron emission with allowed Doppler factors, injection Lorentz-factor cutoffs ($\gamma_{\min}$), and measured high-energy inverse-Compton limits can reproduce the RadioAstron brightness temperatures for specific epochs. It remains open whether high-$\gamma_{\min}$ ($\gtrsim 200\text{–}300$) power laws or narrow pile-up distributions occur physically and satisfy contemporaneous mm/sub-mm/far-IR spectra (already in $\sim 2\text{–}4\times$ tension with 2013 VLBA 43 GHz core photometry in 3C 273 and $\sim 5\text{–}7\times$ tension with Dec 2012 SMA 230 GHz photometry in AO 0235+164), how BL Lac at low $\delta=7.2$ is explained, and whether a coherent component is needed.

### Earlier submissions this builds on

None

### Result

In numerical homogeneous-sphere models on the converged $(260, 340)$ grid (exact-peak geometry, synchrotron self-absorption, and multi-order Klein-Nishina SSC) constrained solely by peer-reviewed measured X-ray and $\gamma$-ray fluxes (omitting unmeasured MeV/bolometric bands), power-law electrons ($p=2.5, \gamma_{\max}=5000$) are excluded across the adopted allowed Doppler ranges ONLY when the injection extends to low $\gamma_{\min} \lesssim 100$: at $\gamma_{\min}=50$, $\delta_{\rm crit}^{\rm PL} = 28.68$ (3C 273; $27.35$ under total X-ray or strictly contemporaneous Bruni+17 Fermi-LAT alone), $33.38$ (BL Lac), $25.74$ (B0529+483, contemporaneous Fermi-LAT alone), and $75.38$ (AO 0235+164, 22 GHz), above the allowed ranges $\delta = 12.6\text{–}20$, $7.2\text{–}20$, $12\text{–}25$, and $18\text{–}30$. Scanning $\gamma_{\min}\in[10,1000]$ with unrestricted $B'$ reveals a U-shaped minimum near $\gamma_{\min}=200\text{–}300$ via a high-$B'$ $\nu^{+1/3}$-tail bifurcation: at $\gamma_{\min}=300$, $\delta_{\rm crit}^{\rm PL}$ drops to $13.41$ (3C 273; $9.61$ Fermi-only), $14.04$ (BL Lac), $8.39$ (3C 345), $10.68$ (B0529+483, Fermi-only), $35.06$ (AO 0235+164 with archival low-state Swift-XRT + contemporaneous Fermi-LAT; $24.97$ Fermi-only), and $2.25$ (M87), making high-$\gamma_{\min}$ power laws high-energy-viable inside the allowed $\delta$ ranges at the cost of a strong inverted sub-mm/far-IR excess ($S_{43}=5.8\text{–}6.1\,\mathrm{Jy}, S_{230}=10.4\text{–}11.5\,\mathrm{Jy}$ in 3C 273 vs. contemporaneous Bruni+17 Table 2 VLBA 43 GHz core `c0` $=1.69\pm 0.08\,\mathrm{Jy}$ at 2013.04; $S_{230}=4.7\text{–}5.2\,\mathrm{Jy}$ in AO 0235+164 vs. contemporaneous Dec 2012 SMA $\sim 0.7\text{–}1.0\,\mathrm{Jy}$). Cooled narrow pile-up electrons ($t'_{\rm esc}=R'/c$) yield $\delta_{\rm crit}^{\rm TKc} = 8.33$ (3C 273), $9.58$ (BL Lac), $4.30$ (3C 345), $9.75$ (B0529+483), $20.62$ (AO 0235+164, marginally high-energy-viable at $\delta=21$ with $S_{230}=4.75\text{–}6.48\,\mathrm{Jy}$), $1.09$ (M87), and $3.76$ (3C 279 control). BL Lac at $\delta=7.2$ remains excluded in exact-peak geometry across all homogeneous incoherent families and parameters tested (only Marscher's $2.25\times$ $T_b$ dilution below the Gaussian peak permits `cooled_tk` while still excluding Marscher $\gamma_{\min}=300$).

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
