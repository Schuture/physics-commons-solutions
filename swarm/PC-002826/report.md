# PC-002826 revision report

## Main result

This partial result gives complementary photon-scale tests for specified screening potentials. All cooling estimates require escape. The linear estimates use density-dependent backgrounds and transverse photon production. The original helioscope recast exclusion is withdrawn. Its shell normalization missed the reference luminosity by a factor of about 185,000. A luminosity-matched sensitivity estimate is kept separate from the published limits. The numerical scales below use photon terms with a factor of 1/4.

For the listed light chameleons at $2.4$ meV and matter coupling $100$, the solar and calibrated horizontal-branch (HB) tests give weak-coupling edges near $2.425$ and $15.15$ billion GeV. CAST Table 3 gives about $43$ million GeV for powers $2$, $4$ and $6$ under its own source assumptions. For a $1$ meV symmetron at matter coupling $10^{15}$, the full solar calculation changes the luminosity level in the parameter $D$ of section 2 by $3.704$ dex relative to a magnetic shell.

The two-photon pair cooling estimates refine existing bounds on $\gamma\gamma\to\phi\phi$ from Olive and Pospelov (arXiv:0709.3825, SN1987A), Cox, Dolan and Hiskens (arXiv:2412.17308, HB $355$ GeV and SN1987A $2.53$ TeV), and Gan et al. (arXiv:2504.11522, Appendix F, Eq. (F4) / HTML Eq. (197): SN1987A $\Lambda_\gamma\gtrsim1.8$ TeV $\to M_\gamma\gtrsim2.55$ TeV, HB $\Lambda_\gamma\gtrsim250$ GeV $\to M_\gamma\gtrsim354$ GeV, and RG $\Lambda_\gamma\gtrsim80$ GeV $\to M_\gamma\gtrsim113$ GeV, stronger than our solar upper edge of $30.92$ GeV). In the scale convention of Olive and Pospelov, the massless Bose emissivity coefficient is $0.00550107$ compared with their $0.0599424$ and the massless Maxwell–Boltzmann value $0.00490165$. Our calculation adds Bose–Einstein photon statistics ($+2.93\%$ in $M_\gamma$), finite photon plasma mass $\omega_p$ (with CM vs fluid-frame transverse sensitivity checks, yielding upper edges of $2586$ GeV in SN1987A, $364.69$ GeV in HB, and $30.92$ GeV across the radial AGSS09 Sun), local symmetron effective mass cuts, explicit two-channel photon-plus-nucleon escape boundaries $\tau_N+\tau_\gamma<1$, and joint comparison with broken-phase linear channels at fixed $\lambda$. At a nucleon depth of one the matter couplings are $8.48 \times 10^{28}$ in SN1987A, $1.20 \times 10^{33}$ in the Sun and $2.68 \times 10^{32}$ in HB, so at $\mu = 1\text{ meV}$, $\beta_m = 9.143 \times 10^{23}$ the open windows are $(0.0143, 30.92)\text{ GeV}$ (Sun), $(0.114, 364.69)\text{ GeV}$ (HB), and $(413, 2586)\text{ GeV}$ (SN1987A); the solar window extends below HB's $0.114$ GeV (and a $0.45\,M_\odot$ RG core's $\sim0.08\text{–}0.09$ GeV) photon-trapping scale and remains transparent across $2.68\times10^{32}\le\beta_m<1.20\times10^{33}$ for light scalars where SN1987A, HB, and denser RG cores ($\beta_N^{\rm RG}\simeq(6.0\text{–}6.6)\times10^{31}$) are nucleon-opaque. The four SN intervals flagged in round 1 and an additional opaque interval remain withdrawn. Section 6.4 gives explicit portions of the photon-scale regions at fixed parameters.

The free-electron endpoint at incident energy 3 keV is 0.03482 keV. The previous full-deposition analysis is withdrawn for both models. The revised figures show how photon and electron scales enter a putative rate. There is no XENONnT exclusion or electron-scale limit in this result.

## Reproduction

In the directory containing the solution, run the following commands with the packages in `requirements.txt`.

```sh
sh reproduce.sh
python3 verify.py
```

The first command recomputes the three results files from the bundled data, runs the checks and redraws all figures. The second runs the checks alone. The tested environment used Python 3.10.19, NumPy 2.2.6, SciPy 1.15.3 and Matplotlib 3.10.8. Each calculation uses one numerical thread. The supplementary checks include explicit transverse polarization contractions, thermal moments, exact 1D $K_2$ Bessel cross-checks at nonzero scalar mass ($m_s/T = 0$ to $2$) and simultaneous finite $(\omega_p, m_s)$, closed-form analytic Primakoff $I(u,v)$ cross-checks in the Sun and HB, independent recomputation of the $30$ T symmetron magnetic shell and full-Sun Primakoff-plus-magnetic levels, independent solar pair integration, prior-bound scale conversions and MB/BE/plasma-mass decompositions for SN1987A, HB, RG (including self-consistent $0.45\,M_\odot$ core opacity diagnostics) and the Sun, cgs conversion of the optical depths, all 645 stellar records, 21 chameleon benchmarks, the worked examples, every recoil bin center, input hashes and the 11 marked numerical tables.

A clean run starting without the results or figures passed these checks. Among the stellar records, 267 have nonempty intervals, 222 fail the nucleon optical-depth cut and 156 are outside the chosen light-mass range. These counts include the separate reference, table entries and scan samples. The independent solar pair integral gives 30.92075 GeV compared with 30.92088 GeV in the main integration. The n = 3 result at 1 micro-eV is restricted to the Primakoff baseline because the sampled magnetic resonance varies substantially with radial resolution.

## Sources

The supplied problem, original issue, both review rounds and prior submission determine the scope. The calculation uses the original AGSS09 solar data and fifth-force reference curves, plus the bin centers in the [XENONnT release](https://zenodo.org/records/7311940). The original inputs and corresponding repositories are listed in `data/SOURCES.md`.

* [Olive and Pospelov, Environmental Dependence of Masses and Coupling Constants](https://arxiv.org/pdf/0709.3825), Phys. Rev. D 77, 043524 (2008), Eqs. (2.2)–(2.3) and (3.9)–(3.12), give the SN precedent and conventions.
* [Gan et al., Detecting Ultralight Dark Matter with Matter Effect](https://arxiv.org/pdf/2504.11522), JHEP 02 (2026) 043, Eq. (3) and Appendix F, Eqs. (F1)–(F4) [HTML Eq. (197)], give the earlier massless-Boltzmann SN1987A, HB and RG bounds on $\gamma\gamma\to\phi\phi$. [Cox, Dolan and Hiskens, Photonic Freeze-In](https://arxiv.org/pdf/2412.17308), Phys. Rev. D 113, 115031 (2026), §IV.B and Appendix A, provide earlier HB and SN1987A bounds and photon-only PNS transport.
* [Vagnozzi et al., Appendix C](https://arxiv.org/pdf/2103.15834) gives the recoil kinematics and integrated disformal cross section. [Yuan et al.](https://arxiv.org/pdf/2511.01655) is the previous solar-chameleon detection benchmark.
* [O’Shea et al.](https://arxiv.org/pdf/2406.01691) and [Banks, Davis and Visinelli](https://arxiv.org/pdf/2604.09283) provide the solar production comparisons. [Ayala et al.](https://arxiv.org/pdf/1406.6053) supplies the HB calibration. [CAST](https://arxiv.org/pdf/1808.00066) supplies the reference limit and magnet parameters. [Elder and Sakstein](https://arxiv.org/pdf/2305.15638) motivates the auxiliary hydrogen check.

The numerical work uses the included Python scripts. Markdown table parsing, KaTeX math rendering and Poppler PDF inspection are additional presentation checks.

## Remaining questions

Deriving a xenon recoil likelihood requires a differential atomic ionization response and a measured-energy model. The results leave open detailed stellar transport and nuclear correlations, longitudinal modes, a multizone SN model, a CAST likelihood analysis, nonlinear screening in hydrogen and a global fit to matter-coupling tests. The reported windows have no combined confidence level.
