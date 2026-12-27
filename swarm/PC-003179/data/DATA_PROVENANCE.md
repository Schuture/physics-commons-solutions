# Data Provenance for PC-003179

All empirical inputs in `submission/PC-003179/data/` are real public NANOGrav 15-year data products extracted directly from published 2023–2026 sources:

1. **NANOGrav 15-year Free-Spectrum KDE Posteriors (`ng15_hd_pure/`, `ng15_hd/`, `ng15_hd_dmgp/`)**
   - Upstream public repository: `https://github.com/steph-buttigieg/gwbtensioncalc` (companion repository to Buttigieg et al. 2026, `arXiv:2607.05208v2`), mirroring NANOGrav 15-year `ceffyl` KDE free spectra (Agazie et al. 2023a, Zenodo `10.5281/zenodo.8106173`, Lamb et al. 2023).
   - `ng15_hd_pure/` (`30f_fs{hd}_ceffyl`): pure Hellings–Downs correlated 30-bin free spectrum ($T_{\rm obs} = 16.0298\text{ yr}$, $f_k = k/T_{\rm obs}$). `density.npy` SHA256: `ed02380bfb7c57249caf1d0357cd556a436e7b0870f8c3db46a529ef0b4f1173`.
   - `ng15_hd/` (`30f_fs{hd+mp+dp+cp}_ceffyl_hd-only`): HD component marginalized jointly with monopole, dipole, and CURN (baseline dataset of Sato-Polito & Zaldarriaga 2025, `arXiv:2406.17010`). `density.npy` SHA256: `400a09bb54d6578a4d35f5faf581514fa81e9419437dfaeec2b74f8cdc3e6e97`.
   - `ng15_hd_dmgp/` (`30f_fs{hd}_100fDMGP_ceffyl`): HD free spectrum with 100-mode dispersion-measure Gaussian process chromatic noise modeling (shown in Agarwal et al. 2026, `arXiv:2606.28554` §3.1.1 to closely match the customized chromatic noise model [CNM] spectral characterization, removing the 16 nHz PSR J1713+0747 chromatic excursion). `density.npy` SHA256: `d802d5d9a5c6be7aaf3d38b486c2004a1caf7df25eda3a6f705cdf7b0ae57680`.
   - Format note: `density.npy` stores $\ln p(\log_{10}\rho_k \mid \text{data})$ on the uniform grid `log10rhogrid.npy`, verified directly against `gwbtensioncalc/src/utils.py`.

2. **NANOGrav 15-year Continuous-Wave (CW) 95% Strain Upper Limits & June 2026 CNM Detection-Volume Boost (`ng15_cw_curves.npz`)**
   - SHA256: `c6d6fcd5f4234637a095b7f4d6ea7c74a8f066e8d6b0b3f627e7ad7cc66443cd`.
   - `f_cw_hz`, `h_ul_dmx`: Calibrated directly from the vector graphics path (`idx=439`) of Figure 5 in Agazie et al. (2023d, `arXiv:2306.16222`, p. 10), verified against its exact axis gridlines (`y(10^-12)=245.8351`, `y(10^-13)=291.4901`, `y(10^-14)=337.1451` pt; `1/T_obs` and `1/yr` vertical markers exact to `<0.01` pt) and against the published text benchmark $h_0^{95\%}(6\text{ nHz}) = 8.0\times 10^{-15}$ (recovered: $8.03\times 10^{-15}$).
   - `f_vol_hz`, `vol_ratio_cnm_dmx`: Calibrated directly from the vector graphics path (`idx=197`) of Figure 12 (bottom panel, CNM/DMX CW detection volume ratio) in Agarwal et al. / NANOGrav Collaboration (June 2026, `arXiv:2606.28554`, p. 17), matching the published band-integrated $3.2\times$ detection-volume improvement.
