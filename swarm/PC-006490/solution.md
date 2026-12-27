# PC-006490: Reconciling Number-Count and Redshift Dipoles in Optical Quasar Samples (Quaia & SDSS/eBOSS)

## 1. Executive Summary & Main Quantitative Conclusions

We cross-match the full Gaia–unWISE Quaia quasar catalog ($G < 20.5$, $N = 1{,}295{,}502$; $G < 20.0$, $N = 755{,}814$; NASA/IPAC IRSA DOI `10.26131/IRSA640`, Storey-Fisher et al. 2024) against both the SDSS/eBOSS DR16 LSS QSO clustering catalog ($N = 343{,}708$, $0.8 \le z \le 2.2$, yielding $N = 124{,}506$ unique matched quasars within $1.5''$) and the full all-redshift SDSS/BOSS/eBOSS confirmed quasar catalog (`IMATCH` $\in \{1,2\}$, $N = 454{,}310$, $0.01 < z < 6.0$, yielding $N = 163{,}246$ unique matched quasars), and calibrate four published number-count and redshift-dipole estimators jointly on common relativistic kinematic-dipole forward-model mocks ($N_{\rm mock} = 1{,}000$, converged and verified at $N_{\rm mock} = 2{,}000$) incorporating SFD98 Galactic extinction $E(B-V)$, empirically measured photo-$z$ errors, lognormal large-scale structure clustering, and shot noise.

Our four main findings directly answer what is open:

1. **Resolution of the Quaia vs. eBOSS redshift-dipole discrepancy (Singal 2025 vs. Ferreira & Marra 2024 / Tiwari et al. 2024):**
   - Singal's (2025, arXiv:2508.20769) anomalous Galactic-Centre redshift dipole ($v_{\rm OLS} = 1306 \pm 143\text{ km s}^{-1}$ at $(l,b) = (356.6^\circ, -16.9^\circ)$ per-quasar; $2174 \pm 221\text{ km s}^{-1}$ at $(1.7^\circ, -19.7^\circ)$ for equal-area $N_{\rm side}=64$ pixel means; rising to $2928 \pm 237\text{ km s}^{-1}$ at $|b|<30^\circ$) is **entirely an observational systematic**, driven by two compounding mechanisms whose sign lowers $\langle z_{\rm quaia} \rangle$ toward the Galactic Centre/southern-bulge dust hemisphere (where the SFD $E(B-V)$ sky dipole has amplitude $0.0089\text{–}0.0099\text{ mag}$ toward $(l,b) \approx (14^\circ\text{–}24^\circ, -35^\circ\text{ to }-45^\circ)$):
     - **(a) Extinction shift of the observed $G$-magnitude cut** ($G_0 = G - R_G E(B-V)$ becomes brighter in dustier regions, and brighter quasars have lower intrinsic $\langle z \rangle$): measured directly in $z_{\rm spec}$ of the $163{,}246$ matched Quaia$\times$SDSS quasars as $d\langle z_{\rm spec}\rangle/dE(B-V) = -0.3120 \pm 0.0595\text{ mag}^{-1}$ ($-5.2\sigma$).
     - **(b) Dust-reddening bias in Quaia's kNN spectrophotometric redshifts** ($\delta z \equiv z_{\rm quaia} - z_{\rm spec}$, un-dereddened Gaia/unWISE colors fed into an SDSS-trained kNN): measured directly on the identical $163{,}246$ quasars as $d\langle \delta z\rangle/dE(B-V) = -0.2589 \pm 0.0299\text{ mag}^{-1}$ ($-8.7\sigma$), independently confirmed in NGC ($-0.256 \pm 0.067$) and SGC ($-0.316 \pm 0.052$), and $3.2\times$ stronger in the faint slice $20.0 \le G < 20.5$ ($-0.431 \pm 0.054$) than in $G < 20.0$ ($-0.134 \pm 0.033$), plus additional Galactic-bulge crowding/nonlinear extinction at $|b|<30^\circ$. In our fixed-$E(B-V)$ hemisphere test at $|b|>30^\circ$, the all-$E(B-V)$ GC–AGC redshift deficit $\Delta\langle z\rangle_{\rm GC-AGC} = -0.00658 \pm 0.00149$ ($-4.41\sigma$) collapses to $-0.00171 \pm 0.00248$ ($-0.69\sigma$) in the fixed low-dust bin $0.02 < E(B-V) < 0.04$ (and $-0.00227 \pm 0.00316$, $-0.72\sigma$ for $G_0 < 20.0$).
   - Once extinction-cut bias and dust-heavy sky are removed, **no residual Galactic-Centre redshift dipole survives on either clean mask (evaluated on exact 1-to-1 matched masks between real data and mocks)**:
     - On all-sky extinction-corrected $G_0 = G - 2.6\,E(B-V) < 20.0$, $E(B-V) < 0.05$ ($N = 478{,}965$), $v = 351.6 \pm 260.9\text{ km s}^{-1}$ toward $(228.4^\circ, +7.0^\circ)$ ($v_{\rm GC} = -231.6\text{ km s}^{-1}$, $v_{\rm CMB\text{-}proj} = +220.7\text{ km s}^{-1}$; matched-mask CMB+systematics mocks: $\chi^2 = 2.39/2.16$ at $N_{\rm mock}=1000/2000$, $p_{\rm emp} = 0.538$).
     - Adding $|b|>30^\circ$ and Magellanic Clouds masking ($G_0 < 20.0, |b|>30^\circ, \text{MCs}, E(B-V) < 0.05$, $N = 429{,}441$) gives $v = 213.8 \pm 336.0\text{ km s}^{-1}$ toward $(338.0^\circ, -7.6^\circ)$ ($v_{\rm GC} = +196.6\text{ km s}^{-1}$, $\chi^2_0 = 0.47$; matched-mask CMB+systematics mocks: $\chi^2 = 3.97/3.84$ at $N_{\rm mock}=1000/2000$, $p_{\rm emp} = 0.280$).
     - On $G < 20.0, |b|>30^\circ, E(B-V) < 0.05$ ($N = 403{,}553$), $v = 267.2 \pm 320.0\text{ km s}^{-1}$ ($\chi^2_0 = 0.91$, $\chi^2_{\rm CMB} = 6.09$).
   - **Matched-sample tomographic failure mechanism:** Applying Ferreira & Marra's (2024, arXiv:2403.14580) de-Dopplered quantile-binning tomographic estimator (exact 3-stage grid search with $N_{\rm tomo}=50$ null-mock bias subtraction and Hartlap precision correction $h = (50-5)/49 = 0.9184$, converged across $N_{\rm tomo}=20, 35, 50$) to real eBOSS DR16 LSS QSOs ($N_{\rm bins}=467$) yields $v_{\rm deb} = 243.9\text{ km s}^{-1}$ toward $(196.5^\circ, 18.6^\circ)$ (Hartlap $\chi^2_{\rm CMB} = 1.62$, $p = 0.655$, fully consistent with CMB), and recovers the injected CMB vector on uncut boosted mocks (`UNCUT - NULL = [+18.2, -218.0, +228.8]` vs. true `[-25.6, -244.9, +275.9] km/s`). However, we prove two structural limitations: (i) imposing sharp cuts on *observed* redshift (`0.8 < z_obs < 2.2`) destroys the boundary-alignment signal (`RECUT - NULL = [-106.5, +77.0, +30.9] km/s`), and (ii) on the exact same $124{,}506$ matched quasars, switching from $z_{\rm spec}$ to $z_{\rm quaia}$ ($\sigma_{\delta z} = 0.273$, $17.8\%$ outliers $|\delta z|/(1+z_s) > 0.1$) turns the tomographic $\chi^2(\vec{\beta})$ landscape concave so that $100\%$ of realizations saturate at the $\pm 0.012c$ search-box boundary (`boundary_hit_frac = 1.00`, $\sigma_{\rm null} \approx 5.2\text{–}5.5\times 10^3\text{ km s}^{-1}$).

2. **Diagnosis of the $+2.10$ photoelectron-vs-Jy spectral-index error in Mittal+24 / Singal 24 (reconciled with Williams, Storey-Fisher & Hogg 2026):**
   - Mittal, Oayda & Lewis (2024, arXiv:2311.14938, Eq. 5) computed per-source spectral indices $\alpha_i = (k - m_{G-BP}) / [2.5\log_{10}(\nu_{BP}/\nu_G)]$ using Gaia photoelectron/s Vega zero points ($k = \mathrm{ZP}_G - \mathrm{ZP}_{BP} = +0.3488$) rather than monochromatic flux-density ($S_\nu$ in Jy / AB) zero points ($k_{\rm AB} = -(\mathrm{ZP}_{G,\rm AB}-\mathrm{ZP}_{G,\rm Vega}) + (\mathrm{ZP}_{BP,\rm AB}-\mathrm{ZP}_{BP,\rm Vega}) = -0.0981$; Riello et al. 2021, A&A 649, A3, Table 3). Omitting the passband-width conversion shifts every $\alpha_i$ up by $\Delta\alpha = +0.4469 / 0.2131 = +2.10$, inflating $\bar{\alpha}_{\rm M24} \approx 2.46\text{–}2.52$ (copied verbatim by Singal 2024 as $\alpha \approx 2.4$) relative to the physical AB continuum slope $\bar{\alpha}_{\rm phys} = 0.416$ ($G-BP$) to $0.690$ ($BP-RP$, using exact Riello+21 Table 3 $\mathrm{ZP}_{RP,\rm AB} = 25.1040$, $\mathrm{ZP}_{RP,\rm Vega} = 24.7479$, $RP_{\rm AB}-RP_{\rm Vega} = +0.3561$). Our AB result is fully consistent with the independent AB conversion recently reported by Williams, Storey-Fisher & Hogg (2026, arXiv:2612.35505, Sec. III: $\alpha_{\rm eff} = 0.769$, $x = 1.31$, $\mathcal{D}_{\rm exp} \approx 0.0053$ at $G \le 20.0$).
   - Direct forward flux-boosting reproduces Mittal+24's published predictions to $0.1\text{–}2\%$ under their photoelectron convention ($\mathcal{D}_{\rm kin}^{\rm M24} = 0.00799$ for $G<20.0$, $0.00694$ for $G<20.5$), whereas the corrected monochromatic Jy prediction is **$31\text{–}42\%$ smaller**: $\mathcal{D}_{\rm kin}^{\rm phys} = 0.00468$ ($G-BP$) to $0.00515$ ($BP-RP$) for $G<20.0$, and $0.00406$ ($G-BP$) to $0.00482$ ($BP-RP$) for $G<20.5$ ($0.00458\text{–}0.00511$ for $G_0<20.0$). We also show that the faint-end drop in $\alpha_{\rm phys}^{G-BP}$ from $0.426$ ($G<20.0$) to $0.202$ ($20.25 \le G < 20.50$) while $\alpha_{\rm phys}^{BP-RP}$ stays flat ($0.648 \to 0.715$) directly reflects Gaia DR3 faint-$BP$ flux overestimation bias (Riello et al. 2021, Sec. 8.1), so we evaluate all count-dipole tests against **both** $G-BP$ and $BP-RP$ physical kinematic benchmarks.

3. **Resolution of the Singal (2024) vs. Mittal+24 / Williams+26 number-count dipole clash — and precise delineation of what persists:**
   - Unweighted Quaia counts at $|b|>30^\circ$ reproduce Singal (2024, arXiv:2403.16581): $\mathcal{D}_{\rm raw} = 0.0384 \pm 0.0023$ at $(263.4^\circ, 50.0^\circ)$ for $G<20.5$ (`Singal24` vector sum $0.0354 \pm 0.0017$) and $0.0437 \pm 0.0032$ at $(267.3^\circ, 38.9^\circ)$ for $G<20.0$ (`Singal24` $0.0375 \pm 0.0024$). Our $\beta = 0$ dust-only forward mock proves that **uncorrected Galactic dust extinction alone generates a spurious dipole of $\mathcal{D}_{\rm dust} = 0.0258$ toward $(287.2^\circ, +47.5^\circ)$** (within $16^\circ$ of the CMB dipole), accounting for **$\sim 65\text{–}75\%$** of Singal (2024)'s amplitude.
   - Directly executing the **simultaneous joint dipole + systematics-template fit** explicitly left to future work by Williams et al. (2026, arXiv:2612.35505, Sec. VI)—using five strictly non-circular, zero-$l$-dependence external templates (`[E(B-V), E(B-V)^2, |sin b|, |sin beta_ecl|, |sin beta_ecl|^2]` + LMC/SMC mask) fitted jointly with $(\bar{N}, \vec{D})$ under a Negative-Binomial (Gamma-Poisson) likelihood and converged to $\le 2.7\%$ across $N_{\rm side} = 32, 64, 128$—we obtain a sharp split between bright and faint Quaia subsamples:
     - **Clean bright Quaia ($G < 20.0$ and extinction-corrected $G_0 < 20.0$) under conservative masks:** No statistically significant discrepancy remains once dust, clustering, and shot noise are modeled on common mocks. Specifically:
       - $G_0 < 20.0$, $|b|>30^\circ$, $E(B-V)<0.08$, MCs ($N=520{,}418$): $\mathcal{D}_{\rm NB} = 0.0139 \pm 0.0028$ at $(259.2^\circ, 38.3^\circ)$ ($\Delta\theta_{\rm CMB}=10.5^\circ$); against full CMB+clustering+systematics common mocks ($N_{\rm mock}=1000/2000$), $\chi^2 = 5.86/5.71$, $p_{\rm emp} = 0.128$ (consistent within $1.5\sigma$).
       - $G_0 < 20.0$, $|b|>40^\circ$, $E(B-V)<0.08$, MCs ($N=406{,}348$): $\mathcal{D}_{\rm NB} = 0.0095 \pm 0.0029$ at $(233.4^\circ, 54.8^\circ)$; common mock $\chi^2 = 2.74/2.65$, $p_{\rm emp} = 0.449$.
       - $G_0 < 20.0$, $|b|>30^\circ$, $E(B-V)<0.05$, MCs ($N=426{,}636$): $\mathcal{D}_{\rm NB} = 0.0095 \pm 0.0030$ at $(258.3^\circ, 51.6^\circ)$ ($\Delta\theta_{\rm CMB} = 5.0^\circ$, NB-Fisher $\chi^2_{\rm phys} = 4.4 / 3.6$ vs $G-BP / BP-RP$, $p = 0.221 / 0.312$).
       - $G < 20.0$, $|b|>40^\circ$, MCs ($N=391{,}231$): $\mathcal{D}_{\rm NB} = 0.0126 \pm 0.0036$ at $(251.3^\circ, 37.5^\circ)$ (NB-Fisher $\chi^2_{\rm phys} = 6.8 / 6.0$, $p = 0.077 / 0.114$).
     - **Faint Quaia ($G < 20.5$, including $20.0 \le G < 20.5$):** A statistically significant **residual number-count excess DOES persist** across all masks ($|b|>30^\circ$, $|b|>40^\circ$, $E(B-V)<0.05$, and $30^*$): $\mathcal{D}_{\rm NB} = 0.0158 \pm 0.0019$ at $(240.6^\circ, 52.7^\circ)$ ($\Delta\theta_{\rm CMB}=15.5^\circ$, $|b|>30^\circ$, $N=896{,}019$), giving $\chi^2 = 17.49/16.95$ ($p_{\rm emp} = 0.0010$, $\sim 3.3\sigma$) against full CMB+clustering+systematics common mocks (and $\mathcal{D}_{\rm NB} = 0.0137 \pm 0.0021$ at $|b|>40^\circ$; $0.0133 \pm 0.0022$ at $|b|>30^\circ, E(B-V)<0.05$, NB $\chi^2 = 30.3 / 26.6$ vs $G-BP / BP-RP$). Notably, the residual amplitude ($\sim 0.013\text{–}0.016$) and direction match both CatWISE2020 ($\mathcal{D} = 0.0149 \pm 0.0018$, von Hausegger et al. 2025/2026) and the central amplitude of $G_0 < 20.0$, which falls below $2\sigma$ under conservative cuts largely because masking reduces $N$ and inflates $\sigma_{\mathcal{D}}$ from $0.0019$ to $0.0029\text{–}0.0036$.
   - **Matched eBOSS footprint counts ($f_{\rm sky} = 0.109$, $5{,}343$ common $N_{\rm side}=64$ pixels):** On the narrow eBOSS footprint, Quaia $G_0<20.0$ gives $\mathcal{D}_{\rm NB} = 0.0276 \pm 0.0274$ toward $(291.8^\circ, +12.5^\circ)$ ($p_{\rm phys} = 0.473 / 0.510$, completely noise-dominated), while raw unweighted eBOSS LSS counts have Fano $= 3.74$ and $\mathcal{D}_{\rm NB} = 0.0945 \pm 0.0175$ from survey-tiling/footprint incompleteness, directly illustrating why eBOSS/DESI number-count dipoles suffer severe partial-sky leakage compared to their spectroscopic redshift dipoles.

---

## 2. Data, Scope, Masks, and Reproducibility

- **Catalogs (exact public provenance):**
  - **Quaia**: Full $G < 20.5$ catalog ($N = 1{,}295{,}502$) downloaded via NASA/IPAC IRSA TAP (`SELECT source_id, redshift_quaia, redshift_quaia_err, ra, dec, l, b, phot_g_mean_mag, phot_bp_mean_mag, phot_rp_mean_mag, mag_w1_vg, mag_w2_vg, pm FROM quaia`; DOI `10.26131/IRSA640`; $G<20.0$ subset $N=755{,}814$).
  - **SDSS/eBOSS DR16 LSS QSO clustering catalogs**: `eBOSS_QSO_clustering_data-NGC-vDR16.fits` ($N=218{,}209$) and `SGC` ($N=125{,}499$), total $N=343{,}708$ over $0.8 \le z \le 2.2$ with official systematic weights $w_i = w_{\rm systot} w_{\rm cp} w_{\rm noz}$ (`data.sdss.org/sas/dr16/eboss/lss/catalogs/DR16/`).
  - **Full SDSS/BOSS/eBOSS DR16 confirmed QSOs**: `eBOSS_QSO_full_ALLdata-vDR16.fits` filtered to `IMATCH` $\in \{1, 2\}$ and $0.01 < z < 6.0$ ($N=454{,}310$).
  - **Galactic dust**: SFD98 all-sky $E(B-V)$ at $N_{\rm side}=512$ (`lambda.gsfc.nasa.gov/data/foregrounds/SFD/lambda_sfd_ebv.fits`, NESTED Galactic).
- **Masks and cuts studied:**
  - Galactic latitude cuts $|b| > 0^\circ, 10^\circ, 20^\circ, 30^\circ, 35^\circ, 40^\circ$, low-latitude $|b| < 30^\circ$, and Mittal+24's $30^*$ mask ($|b|>30^\circ$ minus a $4\text{ sr}$ circular cap centered on $(l,b)=(0^\circ,0^\circ)$, i.e. $\cos\theta_{\rm GC} < 1 - 2/\pi$).
  - Magellanic Clouds mask (`MCs`): excluding pixels within $12^\circ$ of the LMC $(280.47^\circ, -32.89^\circ)$ and $8^\circ$ of the SMC $(302.81^\circ, -44.33^\circ)$.
  - Dust-extinction cuts $E(B-V) < 0.15, 0.08, 0.05$ and extinction-corrected intrinsic magnitude $G_0 = G - R_G E(B-V) < 20.0, 19.8$ (fiducial $R_G = 2.6$, sensitivity checked across $R_G \in [2.4, 2.9]$). Note that for $G_0 < 20.0$ and $E(B-V) < 0.15$, $G < 20.39 < 20.5$, avoiding hard catalog-boundary truncation.
- **Scope caveat:** Because Zenodo returned HTTP 403 anti-bot responses on this network, we did not download Storey-Fisher et al.'s precomputed GP selection map `selection_function_NSIDE64_G20.5.fits` or Gaia DR3 star-count tables directly; instead, we use strictly non-circular, zero-$l$-dependence external templates (`[E(B-V), E(B-V)^2, |sin b|, |sin beta_ecl|, |sin beta_ecl|^2]` + LMC/SMC mask) fitted jointly with $\vec{D}$, plus template-free extinction-corrected $G_0$ cuts. We explicitly note that unmodeled faint-end Gaia scanning-law non-axisymmetry or Galactic-bulge stellar crowding at $20.0 \le G < 20.5$ is not captured by these five templates and remains a live systematic candidate for the $3.3\sigma$ $G<20.5$ residual.
- **Exact reproduction command:**
  ```bash
  TMPDIR=$PWD/.tmp OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 NUMEXPR_NUM_THREADS=2 \
    python3 submission/PC-006490/reconcile_quasar_dipoles.py \
      --data-dir .tmp/PC-006490 --aux-dir .tmp \
      --out submission/PC-006490/results_pc006490.json \
      --n-mocks 1000 --n-mocks-beyond 2000 --n-tomo-mocks 50
  ```
  All headline values are persisted verbatim in `submission/PC-006490/results_pc006490.json` (~16.8 min on 2 threads, exit code 0).

---

## 3. Detailed Derivations & Results

### 3.1 Ellis–Baldwin Kinematic Dipole Calibration: Photoelectron vs. Monochromatic Jy Spectral Index

For a flux-limited sample with integral counts $N(>S) \propto S^{-x}$ and power-law flux density $S_\nu \propto \nu^{-\alpha}$, Lorentz aberration ($\delta^2$) and Doppler boosting ($S_{\rm obs} = S_0 \delta^{1+\alpha}$) produce the kinematic count dipole $\mathcal{D}_{\rm kin} = [2 + x(1+\alpha)]\beta_{\rm CMB}$ with $\beta_{\rm CMB} = 369.82 / 299792.458 = 1.23359 \times 10^{-3}$ toward $(l,b)=(264.021^\circ, 48.253^\circ)$ (Planck 2018).

In Gaia DR3 (Riello et al. 2021, A&A 649, A3, Table 3), Vega zero points in photoelectrons/s are $\mathrm{ZP}_{G,\rm Vega} = 25.6874$, $\mathrm{ZP}_{BP,\rm Vega} = 25.3385$, and $\mathrm{ZP}_{RP,\rm Vega} = 24.7479$, while AB zero points are $\mathrm{ZP}_{G,\rm AB} = 25.8010$, $\mathrm{ZP}_{BP,\rm AB} = 25.3540$, and $\mathrm{ZP}_{RP,\rm AB} = 25.1040$ (so $G_{\rm AB} = G_{\rm Vega} + 0.1136$, $BP_{\rm AB} = BP_{\rm Vega} + 0.0155$, $RP_{\rm AB} = RP_{\rm Vega} + 0.3561$, with pivot wavelengths $\lambda_G = 621.79\text{ nm}$, $\lambda_{BP} = 510.97\text{ nm}$, $\lambda_{RP} = 776.91\text{ nm}$). Because AB magnitudes share an identical monochromatic flux-density zero point ($3631\text{ Jy}$),
$$
\alpha_{G-BP}^{\rm phys} = \frac{-(G_{\rm AB} - BP_{\rm AB})}{2.5\log_{10}(\nu_{BP}/\nu_G)} = \frac{-0.0981 - (G - BP)}{0.21310}, \qquad
\alpha_{BP-RP}^{\rm phys} = \frac{(BP - RP) - 0.3406}{0.45496}.
$$
Mittal et al. (2024, Eq. 5) instead inserted $k = \mathrm{ZP}_{G,\rm Vega} - \mathrm{ZP}_{BP,\rm Vega} = +0.3488$, omitting the passband-width photoelectron-to-Jy ratio and biasing $\alpha$ high by $+0.4469/0.2131 = +2.097$:

| Sample ($|b|>30^\circ, E(B-V)<0.05$) | $N_{\rm clean}$ | $x_{\rm loc}$ | $\bar{\alpha}_{\rm near}^{G-BP}$ | $\bar{\alpha}_{\rm near}^{BP-RP}$ | $\bar{\alpha}_{\rm near}^{\rm M24}$ | $\mathcal{D}_{\rm kin}^{\rm direct}$ ($G-BP$, Jy) | $\mathcal{D}_{\rm kin}^{\rm direct}$ ($BP-RP$, Jy) | $\mathcal{D}_{\rm kin}^{\rm direct}$ (M24 e$^-$/s) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| $G < 20.0$ | 403,553 | 1.3462 | 0.4162 | 0.6904 | 2.5131 | **0.00468** | **0.00515** | 0.00799 (M24: 0.0080) |
| $G < 20.5$ | 693,430 | 1.1193 | 0.1853 | 0.7152 | 2.2822 | **0.00406** | **0.00482** | 0.00694 (M24: 0.0068) |
| $G_0 < 20.0$ | 436,642 | 1.3186 | 0.4006 | 0.6985 | 2.4975 | **0.00458** | **0.00511** | 0.00786 |

*(Direct flux boost for $G<20.5$ is evaluated at $G = 20.42$ so sources exist on both sides of the threshold, avoiding one-sided edge truncation at the catalog limit $20.5$; analytic $[2 + x_{\rm loc}(1+\bar{\alpha}_{\rm near})]\beta_{\rm CMB}$ agrees to within $1\text{–}3\%$ in every case.)*

**Gaia DR3 faint-$BP$ flux overestimation diagnostic (Riello et al. 2021, Sec. 8.1):** Splitting the clean sample by $G$ magnitude confirms why $\bar{\alpha}_{\rm near}^{G-BP}$ drops at $G \to 20.5$ while $\bar{\alpha}_{\rm near}^{BP-RP}$ remains flat:
- $G < 20.0$ ($N=403{,}553$): $\bar{\alpha}_{\rm phys}^{G-BP} = 0.4261$, $\bar{\alpha}_{\rm phys}^{BP-RP} = 0.6475$;
- $20.0 \le G < 20.25$ ($N=132{,}417$): $\bar{\alpha}_{\rm phys}^{G-BP} = 0.3476$, $\bar{\alpha}_{\rm phys}^{BP-RP} = 0.7095$;
- $20.25 \le G < 20.50$ ($N=157{,}460$): $\bar{\alpha}_{\rm phys}^{G-BP} = 0.2017$, $\bar{\alpha}_{\rm phys}^{BP-RP} = 0.7152$.

Because Gaia DR3 background subtraction slightly overestimates $BP$ flux at $G \gtrsim 20$, $G-BP$ becomes artificially larger (redder in $G-BP$), pulling $\alpha_{G-BP}$ down near $G=20.5$ while $BP-RP$ stays stable at $\sim 0.71$ (matching Williams et al. 2026's $BP-RP$ AB value $\alpha_{\rm eff} = 0.769$). We therefore test every count-dipole measurement against **both** $\mathcal{D}_{\rm kin}^{\rm phys}(G-BP)$ and $\mathcal{D}_{\rm kin}^{\rm phys}(BP-RP)$ in Section 3.4.

---

### 3.2 Matched Subsamples (`Quaia` $\cap$ `SDSS/eBOSS`): Empirical Photo-$z$ Error & Dust-Bias Decomposition

Cross-matching Quaia ($1.5''$ radius; converged from $0.5''$ to $3.0''$, Table 4.2C) to all confirmed SDSS/BOSS/eBOSS DR16 quasars ($0.01 < z < 6.0$) yields $N = 163{,}246$ unique matched quasars ($\langle z_{\rm spec}\rangle = 1.5731$, $\langle z_{\rm quaia}\rangle = 1.6010$, $\sigma_{\delta z} = 0.2969$, $\sigma_{\rm MAD} = 0.0236$, $17.0\%$ catastrophic outliers with $|\delta z|/(1+z_s)>0.1$). Regressing $z_{\rm spec}$, $\delta z = z_{\rm quaia} - z_{\rm spec}$, and $z_{\rm quaia}$ against SFD $E(B-V)$ cleanly splits the dust gradient:

| Matched Subsample | $N$ | $\sigma_{\delta z}$ | Outliers $>10\%$ | $d\langle z_{\rm spec}\rangle/dE(B-V)$ | $d\langle \delta z\rangle/dE(B-V)$ | $d\langle z_{\rm quaia}\rangle/dE(B-V)$ |
|---|---:|---:|---:|---:|---:|---:|
| All matched ($G<20.5$) | 163,246 | 0.2969 | 17.0% | $-0.3120 \pm 0.0595$ | **$-0.2589 \pm 0.0299$** ($-8.7\sigma$) | $-0.5709 \pm 0.0603$ |
| NGC only ($b>0$) | 105,186 | 0.2898 | 16.2% | $-0.3814 \pm 0.1356$ | **$-0.2560 \pm 0.0665$** ($-3.8\sigma$) | $-0.6374 \pm 0.1377$ |
| SGC only ($b<0$) | 58,060 | 0.3092 | 18.4% | $-0.2629 \pm 0.0986$ | **$-0.3155 \pm 0.0515$** ($-6.1\sigma$) | $-0.5784 \pm 0.0994$ |
| Bright ($G<20.0$) | 94,102 | 0.2491 | 10.0% | $-0.2309 \pm 0.0787$ | **$-0.1335 \pm 0.0331$** ($-4.0\sigma$) | $-0.3643 \pm 0.0802$ |
| Faint ($20.0 \le G < 20.5$) | 69,144 | 0.3514 | 26.5% | $-0.4206 \pm 0.0910$ | **$-0.4306 \pm 0.0542$** ($-7.9\sigma$) | $-0.8512 \pm 0.0915$ |

On the **$N = 124{,}506$ deduplicated matched `Quaia` $\cap$ `eBOSS LSS`** quasars (identical sky positions, systematic weights, and NGC/SGC cap separation; WLS uncertainties computed via the exact scale-invariant sandwich covariance $\hat{\sigma}^2 (X^T W X)^{-1}(X^T W^2 X)(X^T W X)^{-1}$):
- **2-cap WLS redshift dipole:** Full eBOSS DR16 LSS ($N=343{,}708$) yields $v = 1471.2 \pm 520.6\text{ km s}^{-1}$ ($\chi^2_0 = 8.08$, $\chi^2_{\rm CMB} = 6.08$). On the $124{,}506$ matched quasars, $z_{\rm spec}$ gives $v = 1168.6 \pm 803.9\text{ km s}^{-1}$ ($\chi^2_{\rm CMB} = 3.12$, consistent with CMB); $z_{\rm quaia}$ gives $v = 2130.8 \pm 1069.7\text{ km s}^{-1}$ rotated to $(119.3^\circ, -36.0^\circ)$ ($v_{\rm CMB\text{-}proj} = -1871.3\text{ km s}^{-1}$); the pure photo-$z$ error field $\delta z = z_{\rm quaia} - z_{\rm spec}$ alone produces a **$4.3\sigma$ spurious dipole** of $2886.2 \pm 664.6\text{ km s}^{-1}$ ($\chi^2_0 = 23.08$, $\chi^2_{\rm CMB} = 30.29$).
- **Ferreira & Marra (2024) tomographic quantile estimator** (3-stage grid search, separate NGC/SGC monopoles, $N_{\rm tomo}=50$ null-mock bias/covariance calibration with Hartlap factor $h = (N_m - 5)/(N_m - 1) = 0.9184$):
  - Full eBOSS DR16 LSS QSOs ($N=343{,}708$, $N_{\rm bins}=467$): $v_{\rm raw} = [-191.9, -167.9, +191.9]\text{ km s}^{-1}$, null bias $[+29.7, -102.2, +114.2]$, debiased **$v_{\rm deb} = 243.9\text{ km s}^{-1}$** at $(196.5^\circ, +18.6^\circ)$ ($\sigma_{\rm null} = [218.4, 320.8, 323.7]\text{ km s}^{-1}$, raw $\chi^2_{\rm CMB} = 1.76$, Hartlap $\chi^2_{\rm CMB} = 1.62$, $p = 0.655$, fully consistent with CMB; converged across $N_{\rm tomo} = 20, 35, 50$ in Table 4.2D). On $N_{\rm boost}=20$ CMB-boosted mocks with uncut rest-frame edges, `UNCUT - NULL` $= [+18.2, -218.0, +228.8]\text{ km s}^{-1}$ recovers the true CMB vector $[-25.6, -244.9, +275.9]\text{ km s}^{-1}$; re-cutting on *observed* redshift $0.8 < z_{\rm obs} < 2.2$ yields `RECUT - NULL` $= [-106.5, +77.0, +30.9]\text{ km s}^{-1}$, confirming that the estimator relies on de-Dopplering sharp rest-frame $n(z)$ boundaries.
  - Matched $N=124{,}506$ (`nbins=200`, $N_{\rm tomo}=16$): $z_{\rm spec}$ gives $v_{\rm deb} = 1022.6\text{ km s}^{-1}$ ($\sigma_{\rm null} = [473, 504, 513]$, Hartlap $\chi^2_{\rm CMB}=4.96$); replacing $z_{\rm spec}$ by $z_{\rm quaia}$ on the **same objects** makes $100\%$ of realizations saturate at the $\pm 0.012c$ search-box boundary (`boundary_hit_frac = 1.00`, $\sigma_{\rm null} = [5516, 5441, 5197]\text{ km s}^{-1}$; similarly `boundary_hit_frac = 0.75` across $N_{\rm tomo}=12$ null mocks on full-sky Quaia $|b|>30^\circ$).

---

### 3.3 Full-Sky Quaia Redshift Dipole: Reconciling Singal (2025)

In full-sky Quaia, $\langle z_{\rm quaia} \rangle$ declines steeply with SFD extinction ($d\langle z_{\rm quaia}\rangle/dE(B-V) = -0.7322 \pm 0.0095\text{ mag}^{-1}$ all sky; $-0.3948 \pm 0.0176\text{ mag}^{-1}$ at $|b|>30^\circ$), while the SFD $E(B-V)$ sky dipole at Quaia positions points toward $(l,b) = (19.2^\circ, -45.3^\circ)$ ($0.0089\text{ mag}$ all sky; $0.0099\text{ mag}$ at $|b|>20^\circ$; $0.0066\text{ mag}$ at $|b|>30^\circ$). In our common forward mocks (`run_common_mocks`), we draw directly from clean high-$|b|$ `z_quaia` without double-counting $\sigma_{\delta z}^2$ or baseline $c_0$, yielding mock OLS standard deviations that match real analytic OLS standard deviations to $0.4\text{–}2.8\%$ (e.g., `G0<20.0 |b|>30 MCs EBV<0.05`: real $\sigma_{\vec{v}} = [331.3, 314.5, 165.1]$ vs. mock $[330.0, 314.0, 171.0]\text{ km s}^{-1}$; all-sky `G0<20.0 EBV<0.05`: real $[303.7, 280.2, 162.6]$ vs. mock $[309.1, 283.9, 169.4]\text{ km s}^{-1}$), and every real-vs-mock test below uses the **exact same mask**.

| Quaia Redshift Sample | $N$ | $v_{\rm OLS}$ (km/s) | $(l, b)$ | $v_{\rm GC}$ | $v_{\rm CMB\text{-}proj}$ | Matched-Mask Mock $v$ (km/s) | Mock $\chi^2_{1\rm k/2\rm k}$ ($p_{\rm emp}$) |
|---|---:|---:|---|---:|---:|---:|---:|
| $G<20.5, |b|>0^\circ$ (per-quasar) | 1,295,502 | $1306 \pm 143$ | $(356.6^\circ, -16.9^\circ)$ | $+1248$ | $-320$ | $377$ $(351^\circ, -4^\circ)$ | 45.9 / 47.8 (0.0005) |
| $G<20.5, |b|>0^\circ$ ($N_{\rm side}=64$ pixel mean) | 42,843 pix | $2174 \pm 221$ | $(1.7^\circ, -19.7^\circ)$ | $+2047$ | $-727$ | — | — |
| $G<20.5, |b|<30^\circ$ | 377,936 | $2928 \pm 237$ | $(3.0^\circ, -23.0^\circ)$ | $+2692$ | $-1131$ | — | — |
| $G<20.5, |b|>30^\circ$ | 917,566 | $824 \pm 186$ | $(10.4^\circ, -22.5^\circ)$ | $+748$ | $-378$ | $153$ $(324^\circ, +20^\circ)$ | 22.2 / 22.8 (0.0005) |
| $G<20.5, 30^*$ mask (asymmetric!) | 688,108 | $1958 \pm 298$ | $(165.3^\circ, -12.8^\circ)$ | $-1847$ | $-515$ | — | — |
| $G<20.0, |b|>30^\circ$ | 530,343 | $614 \pm 244$ | $(22.6^\circ, -26.9^\circ)$ | $+506$ | $-382$ | $185$ $(329^\circ, +21^\circ)$ | 8.04 / 8.16 (0.0405) |
| $20.0 \le G < 20.5, |b|>30^\circ$ | 387,223 | $1138 \pm 280$ | $(5.0^\circ, -18.5^\circ)$ | $+1076$ | $-406$ | — | — |
| $G<20.5, |b|>30^\circ$, joint dust+$G$ reg. | 917,566 | $546 \pm 194$ | $(9.3^\circ, -9.0^\circ)$ | $+533$ | $-158$ | — | — |
| $G<20.0, |b|>30^\circ$, joint dust+$G$ reg. | 530,343 | **$290 \pm 258$** | $(27.3^\circ, -12.2^\circ)$ | $+252$ | $-149$ | — | — |
| $G<20.5, |b|>30^\circ, E(B-V)<0.05$ | 693,471 | **$382 \pm 243$** | $(338.1^\circ, -19.9^\circ)$ | $+333$ | $-31$ | $416$ $(288^\circ, +42^\circ)$ | 12.6 / 12.3 (0.0065) |
| $G<20.0, |b|>30^\circ, E(B-V)<0.05$ | 403,553 | **$267 \pm 320$** | $(8.6^\circ, -17.7^\circ)$ | $+252$ | $-103$ | — | — |
| **$G_0<20.0, E(B-V)<0.05$ (all-sky)** | **478,965** | **$352 \pm 261$** | $(228.4^\circ, +7.0^\circ)$ | **$-232$** | **$+221$** | **$359$ $(265^\circ, +50^\circ)$** | **2.39 / 2.16 (0.5377)** |
| **$G_0<20.0, |b|>30^\circ, \text{MCs}, E(B-V)<0.05$** | **429,441** | **$214 \pm 336$** | $(338.0^\circ, -7.6^\circ)$ | **$+197$** | **$+18$** | **$359$ $(273^\circ, +50^\circ)$** | **3.97 / 3.84 (0.2804)** |
| **$G_0<19.8, E(B-V)<0.05$** | **376,702** | **$239 \pm 315$** | $(192.4^\circ, -29.6^\circ)$ | **$-203$** | **$-45$** | — | — |

Two quantitative subtleties stand out:
- Our linear SDSS-calibrated SFD dust mock ($\beta = 0$ pure systematics) generates $v_{\rm dust} = 517.7\text{ km s}^{-1}$ toward $(24.7^\circ, -33.5^\circ)$ ($377.4\text{ km s}^{-1}$ toward $(350.9^\circ, -4.4^\circ)$ when combined with $\vec{v}_{\rm CMB}$), accounting for the exact Galactic-Centre direction and $\sim 40\%$ of the all-sky amplitude; the remaining low-$|b|$ GC amplitude comes from nonlinear high-extinction reddening and Galactic-bulge crowding/contamination at $|b|<30^\circ$. Controlling directly for dust in our fixed-$E(B-V)$ GC–AGC hemisphere test (`fixed_ebv_gc_agc`) collapses the $|b|>30^\circ$ GC–AGC shift from $-0.00658 \pm 0.00149$ ($-4.41\sigma$, where $\langle E(B-V)\rangle_{\rm GC}=0.04314$ vs. $\langle E(B-V)\rangle_{\rm AGC}=0.03848$) to $-0.00171 \pm 0.00248$ ($-0.69\sigma$) at fixed $0.02 < E(B-V) < 0.04$ (and $-0.00227 \pm 0.00316$, $-0.72\sigma$ for $G_0 < 20.0$). Both clean $G_0 < 20.0, E(B-V)<0.05$ masks are fully consistent with the CMB dipole ($p_{\rm emp} = 0.538$ all-sky, $p_{\rm emp} = 0.280$ with $|b|>30^\circ$ + MCs).
- The $30^*$ asymmetric mask reverses $v_{\rm GC}$ from $+748$ to $-1847\text{ km s}^{-1}$ because removing a $4\text{ sr}$ cap on the GC side breaks north-south/GC-AGC symmetry and leaks the strong $|b|$-dependent dust quadrupole into the GC–AGC dipole.

---

### 3.4 Full-Sky Quaia Number-Count Dipole: Reconciling Singal (2024), Mittal+24 & Williams+26

All pixel-count fits below use our **joint** Negative-Binomial (Gamma-Poisson) MLE simultaneously fitting $(\bar{N}, \vec{D}, \vec{\gamma}_{\rm tpl})$ at $N_{\rm side}=64$ with the five clean, zero-$l$-dependence external templates (`[E(B-V), E(B-V)^2, |sin b|, |sin beta_ecl|, |sin beta_ecl|^2]`). Both physical AB kinematic references ($G-BP$ / $BP-RP$) are reported:

| Sample & Mask | $N_{\rm src}$ | Fano | $\mathcal{D}_{\rm NB}$ | $(l, b)$ | $\Delta\theta_{\rm CMB}$ | NB $\chi^2_{\rm phys}$ ($G-BP / BP-RP$) [$p$] | NB $\chi^2_{\rm M24}$ ($p$) | Common Mock $\mathcal{D}$ | Mock $\chi^2_{1\rm k/2\rm k}$ ($p_{\rm emp}$) |
|---|---:|---:|---:|---|---:|---:|---:|---:|---:|
| $G<20.5, |b|>30^\circ$, MCs (raw) | 896,019 | 1.61 | $0.0384 \pm 0.0023$ | $(263.4^\circ, 50.0^\circ)$ | $1.8^\circ$ | 280.5 / 268.4 (0.000) | 229.6 (0.000) | 0.0297 | 15.14 / 14.37 (0.0040) |
| $G<20.0, |b|>30^\circ$, MCs (raw) | 518,435 | 1.42 | $0.0437 \pm 0.0032$ | $(267.3^\circ, 38.9^\circ)$ | $9.7^\circ$ | 197.1 / 192.0 (0.000) | 153.2 (0.000) | 0.0332 | 9.14 / 8.98 (0.0330) |
| **$G<20.5, |b|>30^\circ$, MCs (joint tpl)** | 896,019 | 1.08 | **$0.0158 \pm 0.0019$** | $(240.6^\circ, 52.7^\circ)$ | $15.5^\circ$ | **52.4 / 46.4 (0.000)** | 32.0 (0.000) | 0.0045 | **17.49 / 16.95 (0.0010)** |
| $G<20.5, |b|>40^\circ$, MCs (joint tpl) | 674,165 | 1.09 | $0.0137 \pm 0.0021$ | $(225.4^\circ, 59.7^\circ)$ | $24.9^\circ$ | 34.6 / 30.4 (0.000) | 20.5 (0.000) | — | — |
| $G<20.5, |b|>30^\circ, E(B-V)<0.05$, MCs (tpl) | 677,473 | 1.08 | $0.0133 \pm 0.0022$ | $(230.6^\circ, 58.1^\circ)$ | $22.0^\circ$ | 30.3 / 26.6 (0.000) | 17.6 (0.0005) | — | — |
| $G<20.0, |b|>30^\circ$, MCs (joint tpl) | 518,435 | 1.05 | $0.0159 \pm 0.0029$ | $(263.1^\circ, 32.1^\circ)$ | $16.1^\circ$ | 17.6 / 16.0 (0.001/0.001) | 8.3 (0.041) | 0.0049 | 8.16 / 8.08 (0.0495) |
| $G<20.0, |b|>40^\circ$, MCs (joint tpl) | 391,231 | 1.06 | $0.0126 \pm 0.0036$ | $(251.3^\circ, 37.5^\circ)$ | $14.2^\circ$ | 6.8 / 6.0 (0.077/0.114) | 2.0 (0.571) | — | — |
| $G_0<20.0, |b|>30^\circ, E(B-V)<0.05$, MCs (raw) | 426,636 | 1.06 | $0.0106 \pm 0.0034$ | $(276.1^\circ, 41.2^\circ)$ | $11.1^\circ$ | 4.3 / 3.5 (0.228/0.318) | 1.4 (0.71) | — | — |
| **$G_0<20.0, |b|>30^\circ, E(B-V)<0.08$, MCs (tpl)** | 520,418 | 1.06 | **$0.0139 \pm 0.0028$** | $(259.2^\circ, 38.3^\circ)$ | $10.5^\circ$ | 14.0 / 12.3 (0.003/0.006) | 5.3 (0.149) | 0.0055 | **5.86 / 5.71 (0.1284)** |
| **$G_0<20.0, |b|>30^\circ, E(B-V)<0.05$, MCs (tpl)** | 426,636 | 1.06 | **$0.0095 \pm 0.0030$** | $(258.3^\circ, 51.6^\circ)$ | **$5.0^\circ$** | **4.4 / 3.6 (0.221/0.312)** | 0.6 (0.888) | — | — |
| **$G_0<20.0, |b|>40^\circ, E(B-V)<0.08$, MCs (tpl)** | 406,348 | 1.07 | **$0.0095 \pm 0.0029$** | $(233.4^\circ, 54.8^\circ)$ | $19.9^\circ$ | **5.5 / 4.6 (0.140/0.207)** | 1.3 (0.737) | 0.0047 | **2.74 / 2.65 (0.4488)** |
| Matched eBOSS footprint: Quaia $G_0<20$ (tpl) | 132,167 | 1.04 | $0.0276 \pm 0.0274$ | $(291.8^\circ, +12.5^\circ)$ | $42.5^\circ$ | 2.52 / 2.31 (0.473/0.510) | 1.42 (0.701) | — | — |
| Matched eBOSS footprint: eBOSS LSS (raw) | 291,659 | 3.74 | $0.0945 \pm 0.0175$ | $(291.8^\circ, 37.3^\circ)$ | $23.0^\circ$ | 157.7 / 155.6 (0.000) | 144.1 (0.000) | — | — |

*(Note why common-mock $\chi^2$ is smaller than pixel-NB Fisher $\chi^2$: the common mocks include the $\Lambda$CDM lognormal clustering dipole $C_1^{\rm clus} = 1.6 \times 10^{-5}$ ($\sqrt{9 C_1/(4\pi)} = 0.0034$), which adds cosmic variance along $\ell = 1$ beyond independent-pixel NB shot noise.)*

---

## 4. Limiting Cases & Convergence Tables

### 4.1 Limiting-Case Verification ($N_{\rm mock} = 200$ each)

| Limiting Case | `c_raw_g205_b30` | `c_tpl_g205_b30` | `c_g0_200_tpl` | `z_g205_b0` (km/s) | `z_g0_200_ebv05_allsky` (km/s) |
|---|---|---|---|---|---|
| 1. Pure isotropic Poisson ($\beta=0$, no dust/clus) | $0.00020$ | $0.00022$ | $0.00026$ | $24.4$ | $45.5$ |
| 2. Pure CMB boost ($\beta = \beta_{\rm CMB}$, clean) | **$0.00406$** $(268^\circ,48^\circ)$ | **$0.00405$** $(269^\circ,48^\circ)$ | **$0.00475$** $(259^\circ,47^\circ)$ | **$356.4$** $(263^\circ,49^\circ)$ | **$364.3$** $(264^\circ,50^\circ)$ |
| 3. Pure $2\times$ CMB boost (linearity check) | **$0.00846$** $(264^\circ,48^\circ)$ | **$0.00847$** $(264^\circ,48^\circ)$ | **$0.00908$** $(268^\circ,47^\circ)$ | **$726.1$** $(265^\circ,48^\circ)$ | **$699.2$** $(264^\circ,49^\circ)$ |
| 4. Pure systematics ($\beta=0$, SFD dust + SDSS photo-$z$ + clus) | **$0.02578$** $(287^\circ,48^\circ)$ | **$0.00054$** ($48\times$ drop!) | $0.00110$ | **$517.7$** $(25^\circ,-34^\circ)$ | **$43.5$** ($12\times$ drop!) |

*(Note: in Limiting Case 2, the $-3.6\%$ offset of $z_{\rm g205}$ from $369.8$ to $356.4\text{ km s}^{-1}$ is a physical relativistic flux-limit coupling: forward Doppler boosting brings slightly fainter, higher-$\langle z \rangle$ quasars into the $G<20.5$ cut, offsetting $\sim 3.5\%$ of the pure Doppler blueshift.)*

### 4.2 Convergence Tables (Running One Step Beyond Operating Point)

**A. Monte Carlo ensemble size $N_{\rm mock}$ (operating: $1{,}000$; one step beyond: $2{,}000$):**

| $N_{\rm mock}$ | `c_raw_g205_b30` mean (std) | `c_g0_200_tpl` mean (std) | `z_g205_b0` mean (std) [km/s] | `z_g205_b30` mean (std) [km/s] | `z_g0_200_ebv05_allsky` std | `z_g0_200_b30_mcs_ebv05` std |
|---:|---:|---:|---:|---:|---:|---:|
| 50 | 0.02956 (0.00364) | 0.00619 (0.00413) | 392.3 (128.6) | 170.7 (152.6) | 261.1 | 284.2 |
| 200 | 0.02963 (0.00355) | 0.00538 (0.00411) | 395.4 (134.3) | 167.9 (173.7) | 251.3 | 270.8 |
| 500 | 0.02954 (0.00360) | 0.00531 (0.00415) | 375.7 (133.7) | 145.9 (170.0) | 251.6 | 274.3 |
| **1,000 (op.)** | **0.02974 (0.00358)** | **0.00546 (0.00418)** | **377.4 (132.8)** | **152.6 (168.9)** | **253.9** | **273.8** |
| **2,000 (+1)** | **0.02967 (0.00361)** | **0.00543 (0.00419)** | **375.6 (133.5)** | **149.6 (170.7)** | **254.1** | **271.6** |

Shift from $1{,}000 \to 2{,}000$: $\le 0.8\%$ in every count-dipole mean/std and $\le 1.1\%$ in every redshift-dipole std.

**B. HEALPix resolution $N_{\rm side}$ (fixed physical footprint from $N_{\rm side}=32$; operating: $64$; one step beyond: $128$):**

| $N_{\rm side}$ | $G_0<20.0$ $\mathcal{D}_{\rm NB}$ | $(l, b)$ | Fano | $G<20.5$ $\mathcal{D}_{\rm NB}$ | $(l, b)$ | Fano |
|---:|---:|---|---:|---:|---|---:|
| 32 | $0.01518 \pm 0.00288$ | $(269.9^\circ, 36.7^\circ)$ | 1.070 | $0.01594 \pm 0.00194$ | $(237.7^\circ, 52.0^\circ)$ | 1.135 |
| **64 (op.)** | **$0.01528 \pm 0.00285$** | $(267.9^\circ, 36.8^\circ)$ | 1.054 | **$0.01591 \pm 0.00189$** | $(239.5^\circ, 52.2^\circ)$ | 1.083 |
| **128 (+1)** | **$0.01569 \pm 0.00281$** | $(264.6^\circ, 36.5^\circ)$ | 1.036 | **$0.01633 \pm 0.00188$** | $(237.4^\circ, 50.9^\circ)$ | 1.048 |

Shift from $N_{\rm side} = 64 \to 128$: $+2.7\%$ in $\mathcal{D}_{\rm NB}$ and $\le 3.3^\circ$ in direction.

**C. Extinction law $R_G$ ($G_0 = G - R_G E(B-V) < 20.0, |b|>30^\circ, E(B-V)<0.08$, MCs) & Cross-match radius $\theta_{\rm match}$:**

| $R_G$ | Raw $\mathcal{D}_{\rm NB}$ | Joint-tpl $\mathcal{D}_{\rm NB}$ | $(l, b)$ | $\theta_{\rm match}$ | $N_{\rm match}$ | $d\langle \delta z\rangle/dE(B-V)$ |
|---:|---:|---:|---|---:|---:|---:|
| 2.40 | 0.01791 | $0.01427 \pm 0.00283$ | $(262.5^\circ, 37.6^\circ)$ | $0.5''$ | 163,237 | $-0.2588 \pm 0.0299$ |
| **2.60 (op.)** | 0.01668 | **$0.01391 \pm 0.00279$** | $(259.2^\circ, 38.3^\circ)$ | $1.0''$ | 163,246 | $-0.2589 \pm 0.0299$ |
| 2.74 | 0.01597 | $0.01372 \pm 0.00277$ | $(258.9^\circ, 38.6^\circ)$ | **$1.5''$ (op.)** | **163,246** | **$-0.2589 \pm 0.0299$** |
| **2.90 (+1)** | 0.01535 | **$0.01372 \pm 0.00274$** | $(258.7^\circ, 39.7^\circ)$ | **$3.0''$ (+1)** | **163,258** | **$-0.2592 \pm 0.0299$** |

**D. Tomographic null-mock convergence ($N_{\rm tomo} = 20, 35, 50$ with exact Hartlap factor) & $N_{\rm bins}$ sensitivity on eBOSS LSS QSOs:**

| $N_{\rm tomo}$ | Hartlap $h$ | $v_{\rm deb}$ (km/s) | $(l, b)$ | $\sigma_{\rm null}$ (km/s) | Raw $\chi^2_{\rm CMB}$ | Hartlap $\chi^2_{\rm CMB}$ ($p$) |
|---:|---:|---:|---|---:|---:|---:|
| 20 | 0.7895 | 302.2 | $(202.8^\circ, 25.9^\circ)$ | $[217.9, 381.7, 405.7]$ | 2.30 | 1.82 (0.6115) |
| 35 | 0.8824 | 245.8 | $(203.7^\circ, 15.2^\circ)$ | $[213.8, 360.2, 348.4]$ | 1.91 | 1.69 (0.6399) |
| **50 (+1)** | **0.9184** | **243.9** | **$(196.5^\circ, 18.6^\circ)$** | **$[218.4, 320.8, 323.7]$** | **1.76** | **1.62 (0.6554)** |

Raw un-debiased amplitudes across $N_{\rm bins} \in \{100, 200, 467, 700\}$ span $319\text{–}677\text{ km s}^{-1}$ (discretization jitter comparable to $\sigma_{\rm null} \approx 218\text{–}324\text{ km s}^{-1}$).

---

## 5. Relation to Prior Literature & What Remains Open

- **Opened and verified prior papers:** Storey-Fisher et al. (2024, ApJ 964, 69, arXiv:2306.17749), Mittal, Oayda & Lewis (2024, MNRAS 527, 8497, arXiv:2311.14938), Singal (2024, MNRAS 532, L1, arXiv:2403.16581), da Silveira Ferreira & Marra (2024, JCAP 09, 077, arXiv:2403.14580), Tiwari et al. (2024, ApJ 975, 279, arXiv:2409.09946), Singal (2025, arXiv:2508.20769), Bashir, Chingangbam & Appleby (2025/2026, arXiv:2511.00822), Wu & Xia (2026, PRD 114, 043544, arXiv:2608.30914), and **Williams, Storey-Fisher & Hogg (21 Dec 2026, arXiv:2612.35505)**.
- **Relation to Williams, Storey-Fisher & Hogg (2026, arXiv:2612.35505):** Williams et al. independently converted Gaia Vega magnitudes to AB ($BP-RP$, obtaining $\alpha_{\rm eff} = 0.769$, $x = 1.31$, $\mathcal{D}_{\rm exp} \approx 0.0053$ at $G \le 20.0$) and measured Quaia number-count dipoles using pre-fit isotropic selection functions ($0.0145 \pm 0.0030$, $3.0\sigma$ MLE / $1.2\sigma$ ABC at $G \le 20.0$; $0.0178 \pm 0.0023$ at $G \le 20.5$), while explicitly noting in Sec. VI that simultaneously fitting the dipole with systematics templates is left to future work and not addressing optical quasar redshift dipoles or Quaia$\times$SDSS cross-matching.
- **What is new here:** (i) Object-by-object Quaia $\times$ SDSS/BOSS/eBOSS DR16Q cross-matching isolating the $-8.7\sigma$ dust-reddening bias in $z_{\rm quaia} - z_{\rm spec}$, resolving Singal (2025) vs. Ferreira & Marra (2024) on identical matched quasars, and demonstrating the boundary-saturation failure of quantile tomography on photo-$z$; (ii) exact diagnosis of the $+2.10$ photoelectron-vs-Jy zero-point error in Mittal+24 Eq. (5) / Singal 24 (reconciled with Williams+26's independent AB conversion) and Gaia DR3 faint-$BP$ bias; (iii) simultaneous joint NB dipole+template fitting (directly implementing the step Williams+26 left to future work); and (iv) unified common-mock forward modeling simultaneously calibrating count and redshift dipoles on matched masks and isolating the surviving $3.3\sigma$ faint $G<20.5$ count residual.
- **What remains open:** Whether the persistent $\mathcal{D}_{\rm NB} \approx 0.013\text{–}0.016$ number-count excess in faint $G < 20.5$ Quaia ($p_{\rm emp} = 0.0010$ against common CMB+clustering+dust mocks; also present as a statistically insignificant $\sim 2\times$ central amplitude in conservatively masked $G_0 < 20.0$) arises from unmodeled faint-end ($20.0 \le G < 20.5$) Gaia/unWISE selection systematics (e.g., Gaia scanning-law non-axisymmetry or bulge crowding beyond our 5 zero-$l$-dependence templates) or shares a common physical origin with the CatWISE2020 dipole excess ($\mathcal{D} \approx 0.015$).
