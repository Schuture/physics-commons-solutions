# Data Provenance for PC-003180

All observational datasets stored in `data/` are real public NANOGrav 15-year Hellings–Downs (HD) free-spectrum kernel density estimate (KDE) posteriors (Agazie et al. 2023a, *ApJL* 951, L8; Zenodo `10.5281/zenodo.8106173`), distributed via `steph-buttigieg/gwbtensioncalc` (Buttigieg et al. 2026, `arXiv:2607.05208v2`).

Each directory contains `freqs.npy` ($f_k = k / T_{\rm obs}$, $k = 1\ldots 30$, $T_{\rm obs} = 16.0298\text{ yr}$), `log10rhogrid.npy`, and `density.npy` (storing $\ln p(\log_{10}\rho_k \mid \text{data})$ in `ceffyl` format):

1. `data/ng15_hd_pure/` (`30f_fs{hd}_ceffyl`): Standard NANOGrav 15-yr DMX chromatic model, HD-only free spectrum.
2. `data/ng15_hd/` (`30f_fs{hd+mp+dp+cp}_ceffyl_hd-only`): Standard DMX chromatic model with monopole + dipole + CURN simultaneously marginalized (`hd-only` marginal free spectrum).
3. `data/ng15_hd_dmgp/` (`30f_fs{hd}_100fDMGP_ceffyl`): 100-frequency Gaussian-process dispersion-measure chromatic model (`DMGP`), explicitly confirmed in the June 2026 NANOGrav CNM paper (`arXiv:2606.28554`, §3.1.1) to reproduce the CNM spectral shift (removing the 16 nHz PSR J1713+0747 chromatic excursion and shifting $A_{\rm HD|\gamma=13/3}$ from $2.5\to 2.1\times 10^{-15}$ and $\gamma_{\rm HD}$ from $\sim 3.2\to 3.51^{+0.72}_{-0.62}$).
