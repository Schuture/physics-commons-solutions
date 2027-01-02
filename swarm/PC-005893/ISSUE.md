# [PC-5893] Solution: Central-Pacific El Niño in two ocean reanalyses: heat budgets and linear inverse models favor one interannual ENSO mode

### Problem

[PC-5893 · Mechanisms of Central-Pacific El Niño and its dynamical relation to Eastern-Pacific events](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5893)

### Which open part does this address?

Addresses both parts—CP growth processes and whether a distinct interannual coupled mode is needed—using native-grid 3D reanalysis heat budgets paired with 3-field `[SST, SSH, taux]` linear and weakly nonlinear inverse models (extending the SST/SSH CSLIM framework of Vimont et al. 2022). Still open are the disagreement between GODAS and SODA on CP zonal advection and post-1999 zonal-current decadal drifts, MLD-dependent meridional advection in GODAS, finite-sample spectral and half-record Floquet uncertainty in the 46-year GODAS record, extreme eastern-Pacific skewness (smooth quadratic + multiplicative-noise NL-CS-LIM captures ~21–27% of observed E skewness), and causal tests with coupled GCM perturbation experiments.

### Earlier submissions this builds on

None

### Result

Both GODAS (1980–2025) and SODA v2.2.4 (1958–2008) robustly show deep Niño4 MLD (89.0/78.3 m) and weak subsurface coupling ($a_h = +0.052/-0.052$ vs. Niño3 $+1.237/+1.190\,\text{K}/10\,\text{m}$) suppressing Apr–Oct ($H=50\,\text{m}$) CP Niño4 vertical warming (`TH+EK` $= +0.019/+0.005\,^\circ\text{C/mo}$) by 16–45× relative to EP Niño3 ($+0.494/+0.243\,^\circ\text{C/mo}$). In GODAS (Takahashi $E/C$, $H=50\,\text{m}$), zonal advective feedback (`ZA`) supplies 76.9% (95% CI 50.7–87.9%; 1st-year 79.4%, unconditional `ZA-(TH+EK)` $= +0.074\,[+0.013,+0.142]\,^\circ\text{C/mo}$) of `ZA+TH+EK` versus 41.0% in EP Niño3 (perm $p = 0.0226$ raw, $0.0075$ high-pass all, $0.0338$ 1st-year high-pass). SODA v2.2.4 does not confirm CP `ZA` dominance: raw `ZA` is $-0.003\,^\circ\text{C/mo}$, 7-year high-pass `ZA_hp` is $+0.009\,^\circ\text{C/mo}$ (denominator $0.014\,^\circ\text{C/mo}$, unconditional `ZA_hp-(TH+EK)` $= +0.003\,[-0.018,+0.030]$), and SODA permutation tests are non-significant ($p = 0.364$ raw, $0.651$ hp all, $0.725$ hp 1st-yr); GODAS net meridional advection also drops from $+0.068$ (`fix50`) to $+0.005\text{–}0.007\,^\circ\text{C/mo}$ under `hclim`/`hvar`. Coupled `[SST, SSH, taux]` LIM/CS-LIMs (14 EOFs) favor one lightly damped interannual oscillatory ENSO mode (periods 37.05 and 38.88 mo; 500 bootstraps: 98.0% single in SODA for both 18–72 and 12–96 mo; in GODAS 78.4% single for 18–72 mo vs. 60.0% single and 29.0% $\ge 2$ for 12–96 mo, where 81.4% of $\ge 2$ cases include a $>72\,\text{mo}$ slow mode). Exact modal decompositions and strictly leakage-free split-half CV modal ablation—estimating seasonal means, linear trends, field RMS scales, EOFs, and Takahashi $E/C$ loadings strictly on each training half and verifying on untruncated raw held-out targets via 2-fold mean $r$ and RMSE (building on Vimont et al. 2022)—show that both EP and CP peaks project strongly onto this ENSO mode (72–78% of EP $E$; 57–65% of CP $C$), while CP/EP separation involves strong slow-mode loading onto $C$/Niño4 (94.5%/63.0% of $\mathrm{var}(C)$ vs. 2.4%/0.1% of $\mathrm{var}(\text{Niño3})$; lifting strict 6-mo CV $r(C)$ from 0.479/0.501 to 0.557/0.514 [pooled 0.398/0.444 to 0.587/0.565], RMSE 0.993/0.942 to 0.873/0.863), non-orthogonal coupling with damped precursor modes ($\|\mathbf{P}_{\text{ENSO}}\|_2 = 2.86/1.67$, white-noise non-normal amplification $\mathcal{A}_{\text{NN}} = 2.04/1.67$, SST optimal amplification 1.56–2.23×, further strict CV gains with Full LIM beating persistence on all 5 indices in both reanalyses: $r(C)=0.572/0.539$, SODA $r(E)=0.420 \to 0.541$), seasonality (CS-LIM lifting GODAS strict 6-mo CV to beat persistence on all 5 indices [Niño3.4 0.756, $E$ 0.458, $C$ 0.573] and improving SODA $E$ to 0.570 [beating persistence on 4/5 in $r$ and 5/5 in RMSE, and 5/5 in $r$ without trend extrapolation], while restoring winter phase-locking 1.64/1.54), and smooth nonlinearity (NL-CS-LIM capturing ~21–27% of extreme-EP skewness). Under strict split-half CV, adding `taux` to `[SST, SSH]` consistently improves $E$ skill in both reanalyses and GODAS Niño3.4 while lowering held-out $C$ correlation. The three extracted `.npz` archives are supplied in `data/` and publicly hosted with SHA-256 checksums at `https://github.com/Schuture/physics-commons-data/releases/tag/PC-005893-rev1` (`sh data-files/fetch_data.sh`), after which `python3 run_all.py` completes offline from the repository root.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Vimont, D. J., Newman, M., Battisti, D. S., & Shin, S.-I., The Role of Seasonality and the ENSO Mode in Central and East Pacific ENSO Growth and Evolution, Journal of Climate 35(11), 3195–3209, https://doi.org/10.1175/JCLI-D-21-0599.1
- Jia, F., & Guo, J., Analysis of the Main Processes Affecting the SST Variability of the Central Pacific El Niño, Atmosphere 16(6), 654, https://doi.org/10.3390/atmos16060654
- Freund, M. B., et al., Multi-year predictability and interannual transition probabilities of Central- and Eastern-Pacific ENSO, Environmental Research Letters 19, 114005, https://doi.org/10.1088/1748-9326/ad78db
- Geng, L., & Jin, F.-F., Insights into ENSO Diversity from an Intermediate Coupled Model. Part I: Uniqueness and Sensitivity of the ENSO Mode, Journal of Climate, https://doi.org/10.1175/JCLI-D-23-0043.1
- Geng, L., & Jin, F.-F., Insights into ENSO Diversity from an Intermediate Coupled Model. Part II: Role of Nonlinear Dynamics and Stochastic Forcing, Journal of Climate, https://doi.org/10.1175/JCLI-D-23-0044.1
- Thual, S., & Dewitte, B., Quantile ordering of ENSO SST patterns as a continuum, npj Climate and Atmospheric Science, https://doi.org/10.1038/s41612-025-01233-3
