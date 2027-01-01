# Data Provenance for PC-003180

All observational datasets stored in `data/` are real public NANOGrav 15-year Hellings–Downs (HD) free-spectrum kernel density estimate (KDE) posteriors (Agazie et al. 2023a, *ApJL* 951, L8, `arXiv:2306.16213`; Zenodo `10.5281/zenodo.8106173`), distributed via `steph-buttigieg/gwbtensioncalc` (Buttigieg et al. 2026, `arXiv:2607.05208v2`). No EPTA DR2 observational timing or free-spectrum files are included in `data/`; EPTA DR2 comparisons in this submission are model-only baseline calculations placed alongside published literature values (Antoniadis et al. 2023, `arXiv:2306.16214`; Ferranti et al. 2026, `arXiv:2511.21933`).

Each directory contains `freqs.npy` ($f_k = k / T_{\rm obs}$, $k = 1\ldots 30$, $T_{\rm obs} = 16.0298\text{ yr}$), `log10rhogrid.npy`, and `density.npy` (storing $\ln p(\log_{10}\rho_k \mid \text{data})$ in `ceffyl` format):

1. `data/ng15_hd_pure/` (`30f_fs{hd}_ceffyl`): Standard NANOGrav 15-yr DMX chromatic model, HD-only free spectrum.
2. `data/ng15_hd/` (`30f_fs{hd+mp+dp+cp}_ceffyl_hd-only`): Standard DMX chromatic model with monopole + dipole + CURN simultaneously marginalized (`hd-only` marginal free spectrum).
3. `data/ng15_hd_dmgp/` (`30f_fs{hd}_100fDMGP_ceffyl`): 100-frequency Gaussian-process dispersion-measure chromatic model (`DMGP`), originally introduced in Agazie et al. (2023a, `arXiv:2306.16213`, Fig. 5) as an alternative DM model that shifts the common-process spectral index toward $\gamma = 13/3$, and confirmed in Agarwal et al. (2026, `arXiv:2606.28554`, §3.1.1) to reproduce the spectral shift of the custom chromatic noise models (mitigating the 16 nHz PSR J1713+0747 chromatic excursion and leaving the residual low-frequency turnover statistically non-significant).
