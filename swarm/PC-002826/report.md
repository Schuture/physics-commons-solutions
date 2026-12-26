# PC-002826 revision report

## Main result

This partial result gives complementary photon-scale tests for specified screening potentials. All cooling estimates require escape. The linear estimates use density-dependent backgrounds and transverse photon production. The original helioscope recast exclusion is withdrawn. Its shell normalization missed the reference luminosity by a factor of about 185,000. A luminosity-matched sensitivity estimate is kept separate from the published limits. The numerical scales below use photon terms with a factor of 1/4.

For the listed light chameleons at 2.4 meV and matter coupling 100, the solar and calibrated horizontal-branch (HB) tests give weak-coupling edges near 2.425 and 15.15 billion GeV. CAST Table 3 gives about 43 million GeV for powers 2, 4 and 6 under its own source assumptions. For a 1 meV symmetron at matter coupling 10¹⁵, the full solar calculation changes the luminosity level in the parameter D of section 2 by 3.704 dex relative to a magnetic shell.

The SN1987A calculation refines an existing cooling estimate. In the scale convention of Olive and Pospelov, the massless Bose emissivity coefficient is 0.00550107 compared with their 0.0599424. The calculation integrates two independent photon energies with relative flux and identical-particle factors. With a 9 MeV plasma mass the single-zone production edge in our convention is 2.586 TeV. The escape calculation includes both photon and nucleon scattering. At a nucleon depth of one the matter couplings are 8.48 × 10²⁸ in SN, 1.20 × 10³³ in the Sun and 2.68 × 10³² in HB. The four SN intervals flagged by reviewers and an additional opaque interval are withdrawn. Section 6.4 gives explicit portions of the photon-scale regions at fixed parameters.

The free-electron endpoint at incident energy 3 keV is 0.03482 keV. The previous full-deposition analysis is withdrawn for both models. The revised figures show how photon and electron scales enter a putative rate. There is no XENONnT exclusion or electron-scale limit in this result.

## Reproduction

In the directory containing the solution, run the following commands with the packages in `requirements.txt`.

```sh
sh reproduce.sh
python3 verify.py
```

The first command recomputes the three results files from the bundled data, runs the checks and redraws all figures. The second runs the checks alone. The tested environment used Python 3.10.19, NumPy 2.2.6, SciPy 1.15.3 and Matplotlib 3.10.8. Each calculation uses one numerical thread. The supplementary checks include explicit transverse polarization contractions, thermal moments, independent solar integration, cgs conversion of the optical depths, all 645 stellar records, 21 chameleon benchmarks, the worked examples, every recoil bin center, input hashes and the marked numerical tables. The external format checker only confirms file structure.

A clean run starting without the results or figures passed these checks. Among the stellar records, 267 have nonempty intervals, 222 fail the nucleon optical-depth cut and 156 are outside the chosen light-mass range. These counts include the separate reference, table entries and scan samples. The independent solar pair integral gives 30.92075 GeV compared with 30.92088 GeV in the main integration. The n = 3 result at 1 micro-eV is restricted to the Primakoff baseline because the sampled magnetic resonance varies substantially with radial resolution.

## Sources

The supplied problem, original issue, three review requests and prior submission determine the scope. The calculation uses the original AGSS09 solar data and fifth-force reference curves, plus the bin centers in the [XENONnT release](https://zenodo.org/records/7311940). The original inputs and corresponding repositories are listed in `data/SOURCES.md`.

* [Olive and Pospelov, Environmental Dependence of Masses and Coupling Constants](https://arxiv.org/pdf/0709.3825), Eqs. (2.2)–(2.3) and (3.9)–(3.12), give the SN precedent and conventions.
* [Gan et al., Detecting Ultralight Dark Matter with Matter Effect](https://arxiv.org/pdf/2504.11522), Eq. (3) and Appendix F, and [Cox, Dolan and Hiskens, Photonic Freeze-In](https://arxiv.org/pdf/2412.17308) provide independent context for the phase space and transport.
* [Vagnozzi et al., Appendix C](https://arxiv.org/pdf/2103.15834) gives the recoil kinematics and integrated disformal cross section. [Yuan et al.](https://arxiv.org/pdf/2511.01655) is the previous solar-chameleon detection benchmark.
* [O’Shea et al.](https://arxiv.org/pdf/2406.01691) and [Banks, Davis and Visinelli](https://arxiv.org/pdf/2604.09283) provide the solar production comparisons. [Ayala et al.](https://arxiv.org/pdf/1406.6053) supplies the HB calibration. [CAST](https://arxiv.org/pdf/1808.00066) supplies the reference limit and magnet parameters. [Elder and Sakstein](https://arxiv.org/pdf/2305.15638) motivates the auxiliary hydrogen check.

The numerical work uses the included Python scripts. Markdown table parsing, KaTeX math rendering and Poppler PDF inspection are additional presentation checks.

## Remaining questions

Deriving a xenon recoil likelihood requires a differential atomic ionization response and a measured-energy model. The results leave open detailed stellar transport and nuclear correlations, longitudinal modes, a multizone SN model, a CAST likelihood analysis, nonlinear screening in hydrogen and a global fit to matter-coupling tests. The reported windows have no combined confidence level.
