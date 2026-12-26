# Data sources

The [Glass and Time data repository at Roskilde University](https://glass.ruc.dk/data/) distributes the source files under the terms in each archive's ReadMe. We credit the original authors below. [fetch_data.py](fetch_data.py) gives the download URLs and SHA-256 checksums. [load_roskilde.py](load_roskilde.py) gives the file selections, units and mappings. The source measurements remain with their authors.

## Which measurements enter the analysis?

Counts are scans after the overlap checks and before or after nominal quality control. They include repeated measurements. They can be regenerated as `records_by_dataset` in [analysis_summary.json](results/analysis_summary.json). The two 2014 labels are combined in this table.

| Dataset label | Source publication | Selected data | Before QC | After QC |
|---|---|---|---:|---:|
| `JCP123_2005` | [Jakobsen, Niss and Olsen, J. Chem. Phys. 123, 234511 (2005)](https://doi.org/10.1063/1.2136887) | Dielectric and shear, including DC704 | 154 | 97 |
| `JCP129_2008` | [Jakobsen et al., J. Chem. Phys. 129, 184502 (2008)](https://doi.org/10.1063/1.3007988) | Two monoalcohols, dielectric and shear | 93 | 65 |
| `JPCB112_2008` | [Maggi et al., J. Phys. Chem. B 112, 16320 (2008)](https://doi.org/10.1021/jp805097r) | Shear of five liquids | 39 | 30 |
| `JCP130_2009` | [Nielsen et al., J. Chem. Phys. 130, 154508 (2009)](https://doi.org/10.1063/1.3098911) | Dielectric collection, including earlier measurements described below | 395 | 188 |
| `JNCS357_2011` | [Jakobsen et al., J. Non-Cryst. Solids 357, 267 (2011)](https://doi.org/10.1016/j.jnoncrysol.2010.08.010) | PIB680 shear | 19 | 3 |
| `JCP138_2013` | [Hecksher et al., J. Chem. Phys. 138, 12A543 (2013)](https://doi.org/10.1063/1.4789946) | DC704 and 5PPE shear and bulk | 41 | 21 |
| `JCP139_2013_HP` | [Roed et al., J. Chem. Phys. 139, 101101 (2013)](https://doi.org/10.1063/1.4821163) | Pressure series, dielectric | 61 | 50 |
| `JCP141_2014` and `JCP141_2014_2M3H_T` | [Hecksher and Jakobsen, J. Chem. Phys. 141, 101104 (2014)](https://doi.org/10.1063/1.4895095) | Octanol isomers | 20 | 7 |
| `JCP146_2017` | [Hecksher, Olsen and Dyre, J. Chem. Phys. 146, 154504 (2017)](https://doi.org/10.1063/1.4979658) | Squalane shear and bulk | 24 | 2 |
| `PCCP20_2018` | [Jensen et al., Phys. Chem. Chem. Phys. 20, 1716 (2018)](https://doi.org/10.1039/C7CP06482A) | Glycerol and glycerol–water shear | 47 | 30 |
| `JCP154_2021` | [Roed et al., J. Chem. Phys. 154, 184508 (2021)](https://doi.org/10.1063/5.0049108) | Hexanetriol and squalane | 98 | 42 |
| **Total** | | | **991** | **535** |

The twelfth verified archive, [Jakobsen et al., J. Chem. Phys. 136, 081102 (2012)](https://doi.org/10.1063/1.3690083), supplies characteristic frequencies. It contributes no loss curves to the fit counts.

The 2009 collection includes measurements credited in its individual ReadMe files to [Olsen, Christensen and Dyre, Phys. Rev. Lett. 86, 1271 (2001)](https://doi.org/10.1103/PhysRevLett.86.1271), including DC704, glycerol, PPG400, the toluene–pyridine mixture and triphenyl phosphite. The tricresyl phosphate notes also reference [Hecksher et al., Nature Physics 4, 737 (2008)](https://doi.org/10.1038/nphys1033) for structural relaxation times. Earlier sources listed for the 2005, 2013 mechanical and 2013 pressure series are the Roskilde theses by K. Niss and B. Jakobsen (2003), T. Hecksher (2010) and L. A. Roed (2012), respectively.

## DC704 and the earlier analysis

* The 2005 archive's `DC704/dielFr.dat`, `dielIm.dat` and `dielTemp.dat` contain 15 dielectric columns. The imaginary part has the opposite sign to the positive loss. The [experimental description](https://glass.ruc.dk/pdf/articles/2005_j_chem_phys_123_234511.pdf) gives the instrument ranges. Eight scans enter the fully covered set. This archive also supplies every warm diagnostic in §4.
* Seven more columns are in `Tetraphenyltetramethyltrisiloxane/DC704_{Freq,Imag,Temp}.dat` in the 2009 archive. Four enter the fully covered set. The archive's DC704 ReadMe credits the 2001 paper.
* `1MinimumSlope/DC704.dat` in the 2009 collection is a **summary table** for the published slope analysis. Its four rows are not additional spectra. The second column is log₁₀ of the peak frequency in Hz and the fourth is the signed minimum slope. Column five is the right half-width in Debye units, as in [Nielsen et al., Eq. (2)](https://arxiv.org/pdf/0811.1116#page=14). Their [Fig. 6 and discussion](https://arxiv.org/pdf/0811.1116#page=19) supply the earlier temperature interpretation. See §2 of [the solution](solution.md) for the direct comparison.
* [dc704_cutoff.csv](results/dc704_cutoff.csv) lists all 22 source scans with admission or rejection reasons before and after the cut. Peak candidates for rejected scans are diagnostic only. [reference_fits.py](reference_fits.py) reads the source matrices separately from the survey loader.

## Overlapping records

The survey retains one copy of seven identical numerical data bodies under different glycerol and glycerol–water labels, following the earlier convention of using the mixture label. Matching bodies do not independently establish composition. Fourteen squalane bulk records have identical frequency, storage and loss arrays in the 2017 and 2021 archives. The analysis retains the 2021 temperatures, 0.35 K lower. `numerical_overlaps_removed` in [analysis_summary.json](results/analysis_summary.json) lists the matching records. The procedure addresses these overlaps. It does not establish statistical independence among the remaining scans.
