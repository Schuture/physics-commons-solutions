# Inputs and use in the revised calculation

The ten numerical and archival inputs are unchanged from the submitted data bundle. Their SHA-256 digests are listed in `SHA256SUMS`. No downloads are needed. From this directory the input check is `sha256sum -c SHA256SUMS`. The following links identify the public sources recorded with the bundle.

## Solar profiles

`agss09.npz` packages the AGSS09 solar model and free-free Gaunt factor tables. The sources are the [AGSS09 tables accompanying Yuan et al.](https://github.com/yuanguanwen/Chameleon_Detection/tree/main/AGSS09) and the [solar data accompanying O’Shea et al.](https://github.com/tomasoshea/chameleon/tree/main/data), including the fractional radius and screening data. The corresponding papers are [arXiv:2511.01655](https://arxiv.org/abs/2511.01655) and [arXiv:2406.01691](https://arxiv.org/abs/2406.01691).

The radial arrays are `r` in inverse eV, `rFrac` in solar radii, `T`, `wp` and `kappa` in eV, `rho` in eV to the fourth power, and `ne`, `nH`, `nHe3`, `nHe4`, `nbar` and `nbar2` in natural number-density units. `Z1` and `Z2` are the Gaunt factor tables for charges one and two. The calculation uses the tabulated plasma frequency and screening momentum. The file `chameleon_results.json` records the fractional check of the latter against the number density in `nbar`.

## Electron-recoil data

The source is the [XENON Collaboration electronic recoil analysis](https://doi.org/10.1103/PhysRevLett.129.161805), with the [public release](https://zenodo.org/records/7311940) and [analysis tables](https://github.com/yuanguanwen/Chameleon_Detection/tree/main/XENONnT). Only the first column of `data_bin30_wo_bkg.txt` is used. It gives the 29 bin centers for the free-electron kinematics comparison. Neither rates nor uncertainties enter any limit.

`data_bin30.txt`, `bkg_model.txt`, `efficiency.txt`, `xenon_cross_sec.csv` and the original release notes in `readme.txt` are retained for provenance. Those notes describe the broader public release. Some files mentioned there are outside this bundle.

## Fifth-force reference curves

`AI_n.csv`, `LFS_n.csv` and `TP_n.csv` are the atom-interferometry, levitated-sensor and torsion-balance curves in the [O’Shea et al. data repository](https://github.com/tomasoshea/chameleon/tree/main/data). Section 2 of the solution interpolates the atom and torsion curves at power 4 as a benchmark check. There is no combined fifth-force likelihood.
