# Public Input Data Provenance (`submission/PC-002826/data/`)

All data files in this directory are unmodified public datasets obtained over HTTPS without authentication:

1. **`agss09.npz`** (1.52 MB compressed):
   - Packed from AGSS09 standard solar model tables and Chluba et al. (2019) free-free Gaunt factor tables (`r`, `rFrac`, `T`, `rho`, `ne`, `nH`, `nHe3`, `nHe4`, `nbar`, `nbar2`, `wp`, `kappa`, `Z1`, `Z2`).
   - Source repositories:
     - `https://github.com/yuanguanwen/Chameleon_Detection/tree/main/AGSS09` (accompanying arXiv:2511.01655)
     - `https://github.com/tomasoshea/chameleon/tree/main/data` (`rFrac.dat`, `kappa.dat`, accompanying arXiv:2406.01691)
   - Verified internally: `wp = sqrt(4 pi alpha ne / me)`, `kappa = sqrt(4 pi alpha nbar / T)`, and `nbar / (ne + nH + 4 nHe4 + 4 nHe3) = 1.032` (3.2% heavier elements C, N, O, Fe).

2. **XENONnT electron-recoil dataset** (PRL 129, 161805, 2022; 1.16 tonne·yr exposure; originally archived at Zenodo record 7311940):
   - `data_bin30.txt`, `data_bin30_wo_bkg.txt`, `bkg_model.txt`, `efficiency.txt`, `xenon_cross_sec.csv`, `readme.txt`
   - Mirror fetched: `https://github.com/yuanguanwen/Chameleon_Detection/tree/main/XENONnT`
   - Verified internally: `data_bin30[1:] - interp(bkg_model) == data_bin30_wo_bkg` to `3.4e-10`, and histogram of `data_unbinned_1to30kev.txt` (433 events) / 1.16 matches `data_bin30` to `3.4e-10`.

3. **Laboratory fifth-force exclusion CSVs** (reference curves from `https://github.com/tomasoshea/chameleon/tree/main/data`, accompanying Fig. 6 of arXiv:2406.01691):
   - `AI_n.csv` (atom interferometry), `LFS_n.csv` (levitated force sensors), `TP_n.csv` (torsion balance).
