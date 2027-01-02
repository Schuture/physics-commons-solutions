# [PC-3218] Solution: Proton–helium slope difference: five-decade diagonal-error transport comparison of 21 models leaves three competitive descriptions (M3c, M2e, M3d)

### Problem

[PC-3218 · Origin of the spectral slope discrepancy between Galactic cosmic-ray protons and helium nuclei](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3218)

### Which open part does this address?

Addresses the discrimination among A/Z-dependent injection at evolving Mach number (M1), inhomogeneous superbubble/wind-cavity He (M2), superposed universal-DSA populations (M3a–M3c), and phenomenological species-broken SNR + PeVatron models (M3d) under a specified diagonal-error ($\sigma_{\mathrm{stat}} \oplus \sigma_{\mathrm{sys}}$) multi-species comparison across 15 GV–11.2 PV: the tested spallation-only (`M0`), evolving-Mach (`M1`), WC/uniform-metal cavity (`M2b`–`M2d`), fitted two-class universal-DSA (`M3a`–`M3b`), locked-O (`M3d_Ctrl_AZ26`), and single-cutoff (`M3d_FreeO_SharedCut`) forms all incur large relative $\Delta\chi^2$ fit penalties across all three LHAASO hadronic models. Three five-decade descriptions reach diagonal $\chi^2/\mathrm{dof} < 0.70$ across all three hadronic models—three universal-DSA populations with cutoffs (`M3c_Univ3_Cut`, lowest $\chi^2$ and AIC, requiring only moderate He enrichment $\mathcal{E}_{\mathrm{He}} \gtrsim 3\text{–}4$ and working with two cutoffs $R_{c,A} = R_{c,B}$), a WN He-enriched wind cavity plus a universal PeVatron (`M2e_WN_PeVatron`, lowest BIC), and a phenomenological two-class species-broken model with free O/C index and separate p/He cutoffs (`M3d_FreeO_SepCut`, leading on Regime I direct space)—while discriminating among them, performing full-covariance statistical exclusions with experiment-supplied covariance matrices, and identifying a microphysical basis for separate p, He, O/C indices and $R_{c,\mathrm{He}} \gg R_{c,p}$ remain open.

### Earlier submissions this builds on

None

### Result

In a 1D slab-halo transport network calibrated to AMS-02 B/C, 3He/4He, C/O and O ($X_{\mathrm{esc}}(10/100/1000\text{ GV}) = 9.63/2.90/1.16\text{ g/cm}^2$), spallation with identical power-law sources gives $\Delta\gamma(p-\mathrm{He}_{\mathrm{tot}}) = +0.0519$ at 50 GV and $+0.0089$ at 1 TV (bracket $[+0.0071, +0.0104]$), while O spallation favors He injected harder than O by $\Delta\gamma(\mathrm{He}-\mathrm{O},\mathrm{src}) = -0.056 \pm 0.008$ ($\Delta\chi^2 = 3.84$ interval $[-0.064, -0.048]$)—confirming Evoli, Aloisio & Blasi (2019)'s AMS-02 finding that protons, helium, and heavier nuclei require separate injection spectra. Across 21 source models compared under a specified diagonal-error ($\sigma_{\mathrm{stat}} \oplus \sigma_{\mathrm{sys}}$ plus profiled DAMPE/LHAASO energy-scale nuisances, without bin-to-bin systematic covariance or AMS-02 inter-series covariance) fit metric on 317 points (15 GV–11.2 PV; EPOS-LHC / QGSJet-II-04 / SIBYLL-2.3d; two-bin diagonal-error LHAASO endpoint rise $3.87 / 3.45 / 3.53\sigma$ from 178 TV to 5.62 PV; plus 279 direct-space points 15 GV–126 TV), three models reach diagonal $\chi^2/\mathrm{dof} < 0.70$ across all three LHAASO hadronic models under symmetric converged optimization: (1) three universal-DSA populations with cutoffs (`M3c_Univ3_Cut`, 15 parameters: lowest $\chi^2$ and lowest AIC on all three models, $\chi^2 = 181.3 / 176.4 / 182.7$, deep-polished $181.2 / 174.8 / 181.8$; AIC $= 211.3 / 206.4 / 212.7$, deep $211.2 / 204.8 / 211.8$; BIC $= 267.7 / 262.8 / 269.1$, deep $267.6 / 261.2 / 268.1$; Regime I: $144.9$, AIC $174.9$), which does not require extreme He enrichment or three distinct cutoffs—moderate enrichment already fits well ($\mathcal{E}_{\mathrm{He}} = 4.0$ yields $187.2 / 179.4 / 187.2$, including the explicit EPOS-LHC point at $\chi^2 = 192.21$ with $\mathrm{He/O}_B = 117.4$; $\mathcal{E}_{\mathrm{He}} = 3.0$ gives $197.9 / 189.8 / 196.1$; flat plateau above $\mathcal{E}_{\mathrm{He}} \approx 6$; $\mathrm{He/O}_B = 70\text{–}120$ gives $193.2\text{–}184.9$ vs $324.0$ at $28$) and two-cutoff `M3c` ($R_{c,A} = R_{c,B}$, 14 parameters, nesting `M2e`) already reaches $194.2 / 184.5 / 196.5$ ($215.3 / 204.0 / 198.0$ on EPOS-LHC at fixed $\mathcal{E}_{\mathrm{He}} = 4 / 6 / 10$); (2) a radially stratified Wolf–Rayet WN He-enriched cavity with one shared cutoff ($R_{\mathrm{cut}} = 142.6\text{–}149.7\text{ TV}$) plus a universal PeVatron (`M2e_WN_PeVatron`, 12 parameters: lowest BIC on all three models and 2nd in $\chi^2$/AIC, $\chi^2 = 194.2 / 184.5 / 196.5$, AIC $= 218.2 / 208.5 / 220.5$, BIC $= 263.3 / 253.6 / 265.6$); and (3) a phenomenological two-class species-broken model with free O/C source index and separate p and He rigidity cutoffs plus a universal PeVatron (`M3d_FreeO_SepCut`, 13 parameters: leads on Regime I at $\chi^2 = 141.7$, AIC $167.7$, and ranks 3rd on Regime II at $\chi^2 = 212.4 / 201.1 / 205.4$, AIC $= 238.4 / 227.1 / 231.4$, BIC $= 287.3 / 275.9 / 280.3$, with $R_{c,p,A} = 26.6\text{–}38.7\text{ TV}$ and $R_{c,\mathrm{He},A} = 497\text{–}629\text{ TV}$). Within this two-class exponential-cutoff `M3d` form, enforcing one shared cutoff (`M3d_FreeO_SharedCut`, 12 parameters; Regime I $145.2$) incurs $\Delta\chi^2 = +81\text{ to }+96$ ($308.3 / 282.3 / 301.6$ globally; $318.6 / 297.5 / 301.6$ sub-PeV), $r_c = 0.5$ gives $305.0 / 279.4 / 305.4$, $r_c = 2.0$ gives $253.3 / 245.2 / 239.7$, and $r_c = 4.0$ gives $227.1 / 223.1 / 216.0$. Strictly for two pure power-law source terms, exact inclusion of 1D slab-halo propagation and Gleeson–Axford modulation ($T_{\mathrm{prop+mod}}(10.54\text{ GV})/T_{\mathrm{prop+mod}}(50.1\text{ TV}) = 1.213\,[1.166, 1.245]$) gives an observed-drop bound of $\mathcal{E}_{\mathrm{He}} > 2.45\,[2.38, 2.54]$ ($1\sigma$ lower $1.83\,[1.79, 1.91]$). All remaining tested forms—spallation-only `M0`, evolving-Mach `M1a`–`M1c`, WC/uniform-metal `M2b`–`M2d`, fitted two-class universal-DSA `M3a`–`M3b`, and locked-O `M3d_Ctrl_AZ26`—incur large relative diagonal-error fit penalties across all three LHAASO hadronic models rather than calibrated full-covariance exclusions.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- V. Tatischeff, J. C. Raymond, J. Duprat, S. Gabici & S. Recchia, The origin of Galactic cosmic rays as revealed by their composition, MNRAS 508, 1321 (2021), arXiv:2106.15581, https://arxiv.org/abs/2106.15581
- S. Gabici, Low energy cosmic rays, A&ARv 30, 4 (2022), arXiv:2203.14620, https://arxiv.org/abs/2203.14620
- S. Gabici et al., The origin of Galactic cosmic rays: challenges to the standard paradigm, IJMPD 28, 1930022 (2019), arXiv:1903.11584, https://arxiv.org/abs/1903.11584
- A. Hanusch, T. V. Liseykina & M. Malkov, Acceleration of Cosmic Rays in Supernova Shocks: Elemental Selectivity of the Injection Mechanism, ApJ 872, 108 (2019), arXiv:1803.00428, https://arxiv.org/abs/1803.00428
- D. Caprioli, D. T. Yi & A. Spitkovsky, Chemical Enhancements in Shock-accelerated Particles: Ab-initio Simulations, PRL 119, 171101 (2017), arXiv:1704.08252, https://arxiv.org/abs/1704.08252
- N. Tomassetti, Origin of the Proton-to-Helium Ratio Anomaly in Cosmic Rays, ApJL 815, L1 (2015), arXiv:1511.04460, https://arxiv.org/abs/1511.04460
- Y. Ohira & K. Ioka, Cosmic-Ray Helium Hardening, ApJL 729, L13 (2011), arXiv:1011.4405, https://arxiv.org/abs/1011.4405
- M. A. Malkov, P. H. Diamond & R. Z. Sagdeev, Proton-Helium Spectral Anomaly as a Signature of Cosmic Ray Accelerator, PRL 108, 081104 (2012), arXiv:1110.5335, https://arxiv.org/abs/1110.5335
- Z. Cao et al. (LHAASO Collaboration), Precise Measurement of the Cosmic Ray Helium Spectrum above 0.1 PeV, PRL 136, 121001 (2026), arXiv:2511.05013, https://arxiv.org/abs/2511.05013
- DAMPE Collaboration, Nine-year proton and helium cosmic-ray spectra up to 200 TeV, Nature 653, 52 (2026)
- B. Coste, L. Derome, D. Maurin & A. Putze, Constraining Galactic cosmic-ray parameters with $Z \le 2$ nuclei, A&A 539, A88 (2012), arXiv:1108.4349, https://arxiv.org/abs/1108.4349
- Y. Génolini et al., Current status and desired accuracy of the isotopic production cross sections relevant to astrophysics of cosmic rays I. Li, Be, B, C, N, PRC 98, 034611 (2018), arXiv:1803.04686, https://arxiv.org/abs/1803.04686
- C. Evoli, R. Aloisio & P. Blasi, Galactic cosmic rays after the AMS-02 observations, PRD 99, 103023 (2019), arXiv:1904.10220, https://arxiv.org/abs/1904.10220
- N. Weinrich et al., Combined analysis of AMS-02 (Li,Be,B)/C, N/O, $^3$He, and $^4$He data, A&A 639, A131 (2020), arXiv:2002.11406, https://arxiv.org/abs/2002.11406
- Q. Yuan, Implication of multiple source populations of Galactic cosmic rays from proton and helium spectra, arXiv:2511.06733, https://arxiv.org/abs/2511.06733
- F. Aharonian & B. T. Zhang, A Minimal Interpretation of the Galactic Cosmic-Ray Proton and Helium Spectra from GeV to PeV Energies, arXiv:2602.08223, https://arxiv.org/abs/2602.08223
- Z. Qiu, S. Lin & L. Yang, Collective Winds of Massive Star Clusters as the Dominant PeVatrons for Galactic Cosmic Rays, arXiv:2605.31362, https://arxiv.org/abs/2605.31362
- X.-L. Dong, P.-P. Zhang, Q.-L. Chen et al., Charge-Dependent Cosmic-Ray Injection at the Knee: Constraints from LHAASO, arXiv:2612.23772, https://arxiv.org/abs/2612.23772
