# PC-006490: Reconciling Number-Count and Redshift Dipoles in Optical Quasar Samples (Quaia & SDSS/eBOSS)

## 1. Executive Summary & Main Quantitative Conclusions

We cross-match the full Gaia–unWISE Quaia quasar catalog ($G < 20.5$, $N = 1{,}295{,}502$; $G < 20.0$, $N = 755{,}814$; NASA/IPAC IRSA DOI `10.26131/IRSA640`, Storey-Fisher et al. 2024) against both the SDSS/eBOSS DR16 LSS QSO clustering catalog ($N = 343{,}708$, $0.8 \le z \le 2.2$, yielding $N = 124{,}506$ unique matched quasars within $1.5''$) and the full all-redshift SDSS/BOSS/eBOSS confirmed quasar catalog (`IMATCH` $\in \{1,2\}$, $N = 454{,}310$, $0.01 < z < 6.0$, yielding $N = 163{,}246$ unique matched quasars), and calibrate four published number-count and redshift-dipole estimators jointly on common relativistic kinematic-dipole forward-model mocks ($N_{\rm mock} = 1{,}000$, converged and verified at $N_{\rm mock} = 2{,}000$) incorporating SFD98 Galactic extinction $E(B-V)$, empirically measured linear dust-dependent photo-$z$ errors, a physically computed Planck-2018 linear $\Lambda$CDM angular clustering power spectrum $C_\ell$, and shot noise.

Our four main findings directly address what is open:

1. **Quaia vs. eBOSS redshift-dipole discrepancy (Singal 2025 vs. Ferreira & Marra 2024 / Tiwari et al. 2024):**
   - Singal's (2025, arXiv:2508.20769) Galactic-Centre Quaia redshift dipole ($v_{\rm OLS} = 1306 \pm 143\text{ km s}^{-1}$ at $(l,b) = (356.6^\circ, -16.9^\circ)$ per-quasar; $2174 \pm 221\text{ km s}^{-1}$ at $(1.7^\circ, -19.7^\circ)$ for equal-area $N_{\rm side}=64$ pixel means; rising to $2928 \pm 237\text{ km s}^{-1}$ at $|b|<30^\circ$) exhibits strong Galactic-latitude and dust dependence driven in part by two directly measured systematic mechanisms whose sign lowers $\langle z_{\rm quaia} \rangle$ toward the Galactic-Centre/southern-bulge dust hemisphere (where the SFD $E(B-V)$ sky dipole has amplitude $0.0089\text{–}0.0099\text{ mag}$ toward $(l,b) \approx (14^\circ\text{–}24^\circ, -35^\circ\text{ to }-45^\circ)$):
     - **(a) Extinction shift of the observed $G$-magnitude cut** ($G_0 = G - R_G E(B-V)$ becomes brighter in dustier regions, and brighter quasars have lower intrinsic $\langle z \rangle$): measured directly in $z_{\rm spec}$ of the $163{,}246$ matched Quaia$\times$SDSS quasars as $d\langle z_{\rm spec}\rangle/dE(B-V) = -0.3120 \pm 0.0595\text{ mag}^{-1}$ ($-5.2\sigma$).
     - **(b) Dust-reddening bias in Quaia's kNN spectrophotometric redshifts** ($\delta z \equiv z_{\rm quaia} - z_{\rm spec}$, un-dereddened Gaia/unWISE colors fed into an SDSS-trained kNN): measured directly on the identical $163{,}246$ quasars as $d\langle \delta z\rangle/dE(B-V) = -0.2589 \pm 0.0299\text{ mag}^{-1}$ ($-8.7\sigma$), independently confirmed in NGC ($-0.256 \pm 0.067$) and SGC ($-0.316 \pm 0.052$), and $3.2\times$ stronger in the faint slice $20.0 \le G < 20.5$ ($-0.431 \pm 0.054$) than in $G < 20.0$ ($-0.134 \pm 0.033$). In our fixed-$E(B-V)$ hemisphere test at $|b|>30^\circ$, the all-$E(B-V)$ GC–AGC redshift deficit $\Delta\langle z\rangle_{\rm GC-AGC} = -0.00658 \pm 0.00149$ ($-4.41\sigma$) collapses to $-0.00171 \pm 0.00248$ ($-0.69\sigma$) in the fixed low-dust bin $0.02 < E(B-V) < 0.04$ (and $-0.00227 \pm 0.00316$, $-0.72\sigma$ for $G_0 < 20.0$).
   - **What is established under clean dust cuts — and what our linear-dust mocks do not reproduce:** Once dust-heavy sky and extinction-cut bias are removed, **no statistically significant Galactic-Centre redshift dipole survives under the stated dust cuts (evaluated on exact 1-to-1 matched masks between real data and mocks)**:
     - All-sky extinction-corrected $G_0 = G - 2.6\,E(B-V) < 20.0$, $E(B-V) < 0.05$ ($N = 478{,}965$): $v = 351.6 \pm 260.9\text{ km s}^{-1}$ toward $(228.4^\circ, +7.0^\circ)$ ($v_{\rm GC} = -231.6\text{ km s}^{-1}$, $v_{\rm CMB\text{-}proj} = +220.7\text{ km s}^{-1}$; matched-mask CMB+systematics mocks: $\chi^2 = 1.97/2.02$ at $N_{\rm mock}=1000/2000$, $p_{\rm emp} = 0.562$).
     - Adding $|b|>30^\circ$ and Magellanic Clouds masking ($G_0 < 20.0, |b|>30^\circ, \text{MCs}, E(B-V) < 0.05$, $N = 429{,}441$): $v = 213.8 \pm 336.0\text{ km s}^{-1}$ toward $(338.0^\circ, -7.6^\circ)$ ($v_{\rm GC} = +196.6\text{ km s}^{-1}$, $\chi^2_0 = 0.47$; matched-mask CMB+systematics mocks: $\chi^2 = 3.43/3.65$ at $N_{\rm mock}=1000/2000$, $p_{\rm emp} = 0.311$).
     - On $G < 20.0, |b|>30^\circ, E(B-V) < 0.05$ ($N = 403{,}553$): $v = 267.2 \pm 320.0\text{ km s}^{-1}$ ($\chi^2_0 = 0.91$, $\chi^2_{\rm CMB} = 6.09$).
     - However, our CMB + linear-dust forward mocks do **not** reproduce the full unmasked $G < 20.5$ redshift-dipole amplitude: all-sky at $G < 20.5$ they yield $365\text{ km s}^{-1}$ toward $(352.4^\circ, -4.5^\circ)$ against $1306 \pm 143\text{ km s}^{-1}$ observed ($\chi^2_{1\rm k/2\rm k} = 51.5/47.9$, $p_{\rm emp} = 0.0005$; and $149$ vs. $824\text{ km s}^{-1}$ at $|b|>30^\circ$ without dust cuts), because nonlinear high-extinction reddening and low-$|b|$ Galactic-bulge crowding/stellar contamination are not modelled in our linear-dust forward mocks.
   - **Matched-sample tomographic failure mechanism:** Applying Ferreira & Marra's (2024, arXiv:2403.14580) de-Dopplered quantile-binning tomographic estimator (exact 3-stage grid search with $N_{\rm tomo}=50$ null-mock bias subtraction and Hartlap precision correction $h = (50-5)/49 = 0.9184$, converged across $N_{\rm tomo}=20, 35, 50$) to real eBOSS DR16 LSS QSOs ($N_{\rm bins}=467$) yields $v_{\rm deb} = 243.9\text{ km s}^{-1}$ toward $(196.5^\circ, 18.6^\circ)$ (Hartlap $\chi^2_{\rm CMB} = 1.62$, $p = 0.655$, consistent with CMB), and recovers the injected CMB vector on uncut boosted mocks (`UNCUT - NULL = [+18.2, -218.0, +228.8]` vs. true `[-25.6, -244.9, +275.9] km/s`). However, we confirm two structural limitations: (i) imposing sharp cuts on *observed* redshift (`0.8 < z_obs < 2.2`) destroys the boundary-alignment signal (`RECUT - NULL = [-106.5, +77.0, +30.9] km/s`), and (ii) on the exact same $124{,}506$ matched quasars, switching from $z_{\rm spec}$ to $z_{\rm quaia}$ ($\sigma_{\delta z} = 0.273$, $17.8\%$ outliers $|\delta z|/(1+z_s) > 0.1$) turns the tomographic $\chi^2(\vec{\beta})$ landscape concave so that $100\%$ of realizations saturate at the $\pm 0.012c$ search-box boundary (`boundary_hit_frac = 1.00`, $\sigma_{\rm null} \approx 5.2\text{–}5.5\times 10^3\text{ km s}^{-1}$).

2. **Consistency with Mittal et al.'s published Correction (MNRAS 530, 4763, 2024) and Gaia DR3 faint-$BP$ spectral-index bias:**
   - Mittal, Oayda & Lewis (2024, Correction: MNRAS 530, 4763–4764, appended to arXiv:2311.14938v2) already identified that Eq. (5) of their original paper (MNRAS 527, 8497) omitted the photoelectron-per-second to flux-density conversion factor $c_\nu$ and revised their expected CMB kinematic count dipoles from $0.0080 / 0.0068$ down to **$\bar{\mathcal{D}} = 0.0048$** ($G<20.0$, $\bar{\alpha} = 0.48$) and **$\bar{\mathcal{D}} = 0.0043$** ($G<20.5$, $\bar{\alpha} = 0.41$). Note that Singal (2024, arXiv:2403.16581, published prior to that correction) still adopted the pre-correction steep spectral index $\alpha \approx 2.4$.
   - Using Riello et al. (2021, A&A 649, A3, Table 3) Gaia DR3 AB zero-point offsets ($G_{\rm AB} = G_{\rm Vega} + 0.1136$, $BP_{\rm AB} = BP_{\rm Vega} + 0.0155$, $RP_{\rm AB} = RP_{\rm Vega} + 0.3561$) and direct per-source forward flux boosting, we independently confirm Mittal et al.'s corrected expectations—obtaining $\mathcal{D}_{\rm kin}^{\rm direct}(G-BP) = 0.00468$ for $G<20.0$, $0.00406$ for $G<20.5$, and $0.00458$ for $G_0<20.0$—and compare against $BP-RP$, which gives $\mathcal{D}_{\rm kin}^{\rm direct}(BP-RP) = 0.00515$ ($G<20.0$), $0.00482$ ($G<20.5$), and $0.00511$ ($G_0<20.0$), consistent with Williams, Storey-Fisher & Hogg's (2026, arXiv:2612.35505) $BP-RP$ AB estimate ($\alpha_{\rm eff} = 0.769$, $\mathcal{D}_{\rm exp} \approx 0.0053$ at $G \le 20.0$).
   - We also isolate Gaia DR3 faint-$BP$ flux overestimation bias (Riello et al. 2021, Sec. 8.1): $\alpha_{\rm phys}^{G-BP}$ drops from $0.426$ ($G<20.0$) to $0.202$ ($20.25 \le G < 20.50$) while $\alpha_{\rm phys}^{BP-RP}$ stays flat ($0.648 \to 0.715$). We therefore benchmark every number-count measurement against **all three** physical kinematic predictions: $G-BP$, $BP-RP$, and Mittal et al.'s published Correction ($0.0048$ / $0.0043$).

3. **Number-count dipole with physically calibrated $\Lambda$CDM clustering: residual excesses persist at $|b|>30^\circ$ in both faint and bright Quaia, and reconcile with CMB only under the strictest bright cuts:**
   - Unweighted Quaia counts at $|b|>30^\circ$ reproduce Singal (2024): $\mathcal{D}_{\rm raw} = 0.0384 \pm 0.0023$ at $(263.4^\circ, 50.0^\circ)$ for $G<20.5$ (`Singal24` vector sum $0.0354 \pm 0.0017$) and $0.0437 \pm 0.0032$ at $(267.3^\circ, 38.9^\circ)$ for $G<20.0$ (`Singal24` $0.0375 \pm 0.0024$). Our $\beta = 0$ dust-only forward mock shows that **uncorrected Galactic dust extinction alone generates a spurious dipole of $\mathcal{D}_{\rm dust} = 0.0257$ toward $(288.2^\circ, +47.2^\circ)$** (within $16^\circ$ of the CMB dipole), accounting for **$\sim 65\text{–}75\%$** of Singal (2024)'s raw amplitude.
   - To calibrate the clustering covariance physically rather than rescaling an ad-hoc power law to pixel excess variance, we compute the linear Planck-2018 flat-$\Lambda$CDM angular clustering power spectrum $C_\ell$ ($\ell = 1 \dots 191$) with CAMB using the empirical clean Quaia $n(z)$ and the Laurent et al. (2017) / Alonso et al. (2023, Eq. 19) evolving quasar bias $b(z) = b_g[0.278((1+z)^2 - 6.565) + 2.393]$. Direct inverse-variance fits to Quaia's own template-cleaned angular power spectrum over $\ell \in [30, 150]$ validate $b_g = 1.00$ ($b_g = 0.978 \pm 0.109$ for $G_0<20.0$; $1.010 \pm 0.075$ for $G<20.5$). Exact non-Limber integration gives **$C_1 = 2.62 \times 10^{-7}$** (density+RSD, rms clustering dipole $\sqrt{9 C_1 / (4\pi)} = 0.000433$; density-only $1.86 \times 10^{-7}$, rms $0.000365$) for $G_0 < 20.0$ ($2.64 \times 10^{-7}$ for $G<20.0$; $2.55 \times 10^{-7}$ for $G<20.5$), with high-bias sensitivity verified at $b_g = 1.25$ ($C_1 = 3.83 \times 10^{-7}$, rms $0.000523$) and pure shot noise ($b_g = 0$). Because physical $\Lambda$CDM clustering dipole variance is subdominant to shot noise ($\sim 0.00043$ vs. $\sigma_{\rm NB} \approx 0.0019\text{–}0.0036$), simultaneous joint Negative-Binomial (Gamma-Poisson) MLE fits with our five strictly non-circular, zero-$l$-dependence external templates (`[E(B-V), E(B-V)^2, |sin b|, |sin beta_ecl|, |sin beta_ecl|^2]` + LMC/SMC mask, converged to $\le 2.7\%$ across $N_{\rm side} = 32, 64, 128$) yield a much sharper empirical picture:
     - **Faint Quaia ($G < 20.5$): highly significant residual count excess across all masks.** At $|b|>30^\circ$ + MCs ($N=896{,}019$), $\mathcal{D}_{\rm NB} = 0.0158 \pm 0.0019$ at $(240.6^\circ, 52.7^\circ)$ ($\Delta\theta_{\rm CMB} = 15.5^\circ$), giving mock $\chi^2_{1\rm k/2\rm k} = 52.0/53.3$ ($p_{\chi^2} = 1.6\times 10^{-11}$, $p_{\rm emp} = 0.0005$, $0/2000$ mocks exceeding; $\chi^2 = 53.4$ vs. Mittal+24 Corr $0.0043$ and $49.0$ vs. $BP-RP$ $0.00482$). The excess remains $>5\sigma$ at $|b|>40^\circ$ ($\mathcal{D}_{\rm NB} = 0.0137 \pm 0.0021$, $\chi^2 = 35.6$, $p_{\chi^2} = 9.1\times 10^{-8}$) and $|b|>30^\circ, E(B-V)<0.05$ ($\mathcal{D}_{\rm NB} = 0.0133 \pm 0.0022$, $\chi^2 = 34.3$, $p_{\chi^2} = 1.7\times 10^{-7}$; vs. $BP-RP$: $\chi^2 = 27.9$, $p = 3.9\times 10^{-6}$).
     - **Bright Quaia at $|b|>30^\circ$ ($G < 20.0$ and $G_0 < 20.0, E(B-V) < 0.08$): moderate-to-strong residual excess remains.**
       - $G < 20.0, |b|>30^\circ$, MCs ($N=518{,}435$): $\mathcal{D}_{\rm NB} = 0.0159 \pm 0.0029$ at $(263.1^\circ, 32.1^\circ)$; physical $\Lambda$CDM mock $\chi^2_{1\rm k/2\rm k} = 18.5/18.3$, $p_{\chi^2} = 3.9\times 10^{-4}$, $p_{\rm emp} = 0.0010$ ($\sim 3.5\sigma$; vs. Mittal+24 Corr $0.0048$: $p = 3.6\times 10^{-4}$; vs. $BP-RP$ $0.00515$: $p = 6.5\times 10^{-4}$).
       - $G_0 < 20.0, |b|>30^\circ, E(B-V)<0.08$, MCs ($N=520{,}418$): $\mathcal{D}_{\rm NB} = 0.0139 \pm 0.0028$ at $(259.2^\circ, 38.3^\circ)$ ($\Delta\theta_{\rm CMB}=10.5^\circ$); physical $\Lambda$CDM mock $\chi^2_{1\rm k/2\rm k} = 12.35/12.49$, $p_{\chi^2} = 0.0059$, $p_{\rm emp} = 0.0060$ ($\sim 2.8\sigma$; vs. Mittal+24 Corr: $\chi^2 = 13.14, p = 0.0043$; vs. $BP-RP$: $\chi^2 = 12.16, p = 0.0068$; at $b_g = 1.25$: $\chi^2 = 12.66, p_{\chi^2} = 0.0054, p_{\rm emp} = 0.0030$). This aligns closely with Williams et al.'s (2026) $3.0\sigma$ MLE tension on $G \le 20.0$ ($\mathcal{D} = 0.0145 \pm 0.0030$).
     - **Strictest conservatively masked bright Quaia ($G_0 < 20.0$ with $|b|>40^\circ$ or $E(B-V)<0.05$): statistically compatible with CMB, though with a $\sim 2\times$ central amplitude.**
       - $G_0 < 20.0, |b|>40^\circ, E(B-V)<0.08$, MCs ($N=406{,}348$): $\mathcal{D}_{\rm NB} = 0.0095 \pm 0.0029$ at $(233.4^\circ, 54.8^\circ)$; mock $\chi^2_{1\rm k/2\rm k} = 5.89/5.90$, $p_{\chi^2} = 0.117$, $p_{\rm emp} = 0.114$ (vs. Mittal+24 Corr: $p = 0.165$; vs. $BP-RP$: $p = 0.206$).
       - $G_0 < 20.0, |b|>30^\circ, E(B-V)<0.05$, MCs ($N=426{,}636$): $\mathcal{D}_{\rm NB} = 0.0095 \pm 0.0030$ at $(258.3^\circ, 51.6^\circ)$ ($\Delta\theta_{\rm CMB} = 5.0^\circ$); mock $\chi^2_{1\rm k/2\rm k} = 5.43/5.32$, $p_{\chi^2} = 0.150$, $p_{\rm emp} = 0.146$ (vs. Mittal+24 Corr: $\chi^2 = 4.00, p = 0.261$; vs. $BP-RP$: $\chi^2 = 3.53, p = 0.317$).
       - $G < 20.0, |b|>40^\circ$, MCs ($N=391{,}231$): $\mathcal{D}_{\rm NB} = 0.0126 \pm 0.0036$ at $(251.3^\circ, 37.5^\circ)$ is borderline (mock $\chi^2 = 7.38/7.64, p_{\rm emp} = 0.056$; vs. Mittal+24 Corr: $p = 0.079$; vs. $BP-RP$: $p = 0.107$).
       - Across all bright cuts, statistical compatibility under $|b|>40^\circ$ or $E(B-V)<0.05$ reflects both a drop in central amplitude ($0.0139\text{–}0.0159 \to 0.0095$) and a widening of shot-noise uncertainty ($\sigma_{\mathcal{D}} \approx 0.0029\text{–}0.0036$), consistent with Mittal et al.'s Correction ($\mathcal{D} \approx 0.011 \pm 0.005$ at $|b|>40^\circ$) and leaving open whether the residual amplitude is unmodelled systematics beyond our five templates or a real excess shared with CatWISE2020 ($\mathcal{D} \approx 0.015$).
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
- **Scope caveats:**
  1. Because Zenodo returned HTTP 403 anti-bot responses, we did not use Storey-Fisher et al.'s precomputed GP selection map `selection_function_NSIDE64_G20.5.fits` or Gaia DR3 star-count tables directly; instead, we use five strictly non-circular, zero-$l$-dependence external templates (`[E(B-V), E(B-V)^2, |sin b|, |sin beta_ecl|, |sin beta_ecl|^2]` + LMC/SMC mask) fitted jointly with $\vec{D}$, plus template-free extinction-corrected $G_0$ cuts. Unmodelled Gaia scanning-law non-axisymmetry or Galactic-bulge stellar crowding beyond these five templates remains a live systematic candidate for both the faint $G<20.5$ and bright $|b|>30^\circ$ count excesses.
  2. Our forward redshift-dipole mocks model only the SDSS-calibrated *linear* dust photo-$z$ slope $d\langle \delta z\rangle/dE(B-V)$ and linear extinction-cut shift; nonlinear high-extinction reddening and low-$|b|$ crowding/stellar contamination are not modelled, which is why the mocks underpredict the unmasked all-sky $G<20.5$ redshift dipole ($365$ vs. $1306\text{ km s}^{-1}$).
- **Exact reproduction command** (requires `numpy`, `scipy`, `astropy`, `healpy`, `camb`):
  ```bash
  OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 NUMEXPR_NUM_THREADS=2 \
    python3 reconcile_quasar_dipoles.py \
      --data-dir <catalog_dir> --aux-dir <sfd_dir> \
      --out results_pc006490.json \
      --n-mocks 1000 --n-mocks-beyond 2000 --n-tomo-mocks 50
  ```
  All clustering realizations use deterministic `numpy.random.default_rng`-driven `hp.alm2map(..., pixwin=True)` rather than legacy global RNG `hp.synfast`. All headline values are persisted verbatim in `results_pc006490.json` (~22.5 min on 2 threads, exit code 0). Companion robustness checks (four empirically calibrated bias-evolution models, localized-$S_{\rm crowd}$ $G-BP$ / $BP-RP$ forward mocks, and unmasked proper-motion/nonlinear-dust/bulge redshift diagnostics) are reproducible in ~3.2 min via:
  ```bash
  OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 NUMEXPR_NUM_THREADS=2 \
    python3 verify_systematics_and_bias.py \
      --data-dir <catalog_dir> --aux-dir <sfd_dir> \
      --main-results results_pc006490.json --out results_extended_checks.json --n-mocks 1000
  ```

---

## 3. Detailed Derivations & Results

### 3.1 Ellis–Baldwin Kinematic Dipole Calibration: Confirmation of Mittal et al.'s Correction & Faint-$BP$ Bias

For a flux-limited sample with integral counts $N(>S) \propto S^{-x}$ and power-law flux density $S_\nu \propto \nu^{-\alpha}$, Lorentz aberration ($\delta^2$) and Doppler boosting ($S_{\rm obs} = S_0 \delta^{1+\alpha}$) produce the kinematic count dipole $\mathcal{D}_{\rm kin} = [2 + x(1+\alpha)]\beta_{\rm CMB}$ with $\beta_{\rm CMB} = 369.82 / 299792.458 = 1.23359 \times 10^{-3}$ toward $(l,b)=(264.021^\circ, 48.253^\circ)$ (Planck 2018).

In Gaia DR3 (Riello et al. 2021, A&A 649, A3, Table 3), Vega zero points in photoelectrons/s are $\mathrm{ZP}_{G,\rm Vega} = 25.6874$, $\mathrm{ZP}_{BP,\rm Vega} = 25.3385$, and $\mathrm{ZP}_{RP,\rm Vega} = 24.7479$, while AB zero points are $\mathrm{ZP}_{G,\rm AB} = 25.8010$, $\mathrm{ZP}_{BP,\rm AB} = 25.3540$, and $\mathrm{ZP}_{RP,\rm AB} = 25.1040$ (so $G_{\rm AB} = G_{\rm Vega} + 0.1136$, $BP_{\rm AB} = BP_{\rm Vega} + 0.0155$, $RP_{\rm AB} = RP_{\rm Vega} + 0.3561$, with pivot wavelengths $\lambda_G = 621.79\text{ nm}$, $\lambda_{BP} = 510.97\text{ nm}$, $\lambda_{RP} = 776.91\text{ nm}$). Because AB magnitudes share an identical monochromatic flux-density zero point ($3631\text{ Jy}$),
$$
\alpha_{G-BP}^{\rm phys} = \frac{-(G_{\rm AB} - BP_{\rm AB})}{2.5\log_{10}(\nu_{BP}/\nu_G)} = \frac{-0.0981 - (G - BP)}{0.21310}, \qquad
\alpha_{BP-RP}^{\rm phys} = \frac{(BP - RP) - 0.3406}{0.45496}.
$$
In their published Correction (MNRAS 530, 4763–4764, 2024; appended to arXiv:2311.14938v2), Mittal, Oayda & Lewis already identified that Eq. (5) of their original paper used photoelectron-per-second zero points ($k = \mathrm{ZP}_{G,\rm Vega} - \mathrm{ZP}_{BP,\rm Vega} = +0.3488$) without the passband conversion factor $c_\nu$ (shifting $\alpha$ upward by $+0.4469/0.2131 = +2.10$), and revised their expected kinematic dipoles to **$\bar{\mathcal{D}} = 0.0048$** ($G<20.0$, $\bar{\alpha} = 0.48$) and **$\bar{\mathcal{D}} = 0.0043$** ($G<20.5$, $\bar{\alpha} = 0.41$). Singal (2024, arXiv:2403.16581, predating that correction) still adopted the pre-correction steep slope $\alpha \approx 2.4$. Direct per-source forward flux boosting using Riello et al.'s AB offsets confirms Mittal et al.'s corrected predictions and agrees with Williams et al.'s (2026) $BP-RP$ AB conversion ($\alpha_{\rm eff} = 0.769$, $\mathcal{D}_{\rm exp} \approx 0.0053$ at $G \le 20.0$):

| Sample ($|b|>30^\circ, E(B-V)<0.05$) | $N_{\rm clean}$ | $x_{\rm loc}$ | $\bar{\alpha}_{\rm near}^{G-BP}$ | $\bar{\alpha}_{\rm near}^{BP-RP}$ | $\mathcal{D}_{\rm kin}^{\rm direct}$ ($G-BP$, Jy) | $\mathcal{D}_{\rm kin}^{\rm direct}$ ($BP-RP$, Jy) | Mittal+24 Corr. (MNRAS 530, 4763) | Pre-corr. e$^-$/s (Singal 24 / M24 v1) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| $G < 20.0$ | 403,553 | 1.3462 | 0.4162 | 0.6904 | **0.00468** | **0.00515** | **0.0048** | 0.00799 |
| $G < 20.5$ | 693,430 | 1.1193 | 0.1853 | 0.7152 | **0.00406** | **0.00482** | **0.0043** | 0.00694 |
| $G_0 < 20.0$ | 436,642 | 1.3186 | 0.4006 | 0.6985 | **0.00458** | **0.00511** | **0.0048** | 0.00786 |

*(Direct flux boost for $G<20.5$ is evaluated at $G = 20.42$ so sources exist on both sides of the threshold, avoiding one-sided edge truncation at the catalog limit $20.5$; analytic $[2 + x_{\rm loc}(1+\bar{\alpha}_{\rm near})]\beta_{\rm CMB}$ agrees to within $1\text{–}3\%$ in every case.)*

**Gaia DR3 faint-$BP$ flux overestimation diagnostic (Riello et al. 2021, Sec. 8.1):** Splitting the clean sample by $G$ magnitude explains why $\bar{\alpha}_{\rm near}^{G-BP}$ drops at $G \to 20.5$ while $\bar{\alpha}_{\rm near}^{BP-RP}$ remains flat:
- $G < 20.0$ ($N=403{,}553$): $\bar{\alpha}_{\rm phys}^{G-BP} = 0.4261$, $\bar{\alpha}_{\rm phys}^{BP-RP} = 0.6475$;
- $20.0 \le G < 20.25$ ($N=132{,}417$): $\bar{\alpha}_{\rm phys}^{G-BP} = 0.3476$, $\bar{\alpha}_{\rm phys}^{BP-RP} = 0.7095$;
- $20.25 \le G < 20.50$ ($N=157{,}460$): $\bar{\alpha}_{\rm phys}^{G-BP} = 0.2017$, $\bar{\alpha}_{\rm phys}^{BP-RP} = 0.7152$.

Because Gaia DR3 background subtraction slightly overestimates $BP$ flux at $G \gtrsim 20$, $G-BP$ becomes artificially larger, pulling $\alpha_{G-BP}$ down near $G=20.5$ while $BP-RP$ stays stable at $\sim 0.71$. We therefore evaluate every count-dipole test in Section 3.4 against **all three** physical kinematic benchmarks: $G-BP$, $BP-RP$, and Mittal et al.'s published Correction ($0.0048$ / $0.0043$).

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
  - Full eBOSS DR16 LSS QSOs ($N=343{,}708$, $N_{\rm bins}=467$): $v_{\rm raw} = [-191.9, -167.9, +191.9]\text{ km s}^{-1}$, null bias $[+29.7, -102.2, +114.2]$, debiased **$v_{\rm deb} = 243.9\text{ km s}^{-1}$** at $(196.5^\circ, +18.6^\circ)$ ($\sigma_{\rm null} = [218.4, 320.8, 323.7]\text{ km s}^{-1}$, raw $\chi^2_{\rm CMB} = 1.76$, Hartlap $\chi^2_{\rm CMB} = 1.62$, $p = 0.655$, consistent with CMB; converged across $N_{\rm tomo} = 20, 35, 50$ in Table 4.2D). On $N_{\rm boost}=20$ CMB-boosted mocks with uncut rest-frame edges, `UNCUT - NULL` $= [+18.2, -218.0, +228.8]\text{ km s}^{-1}$ recovers the true CMB vector $[-25.6, -244.9, +275.9]\text{ km s}^{-1}$; re-cutting on *observed* redshift $0.8 < z_{\rm obs} < 2.2$ yields `RECUT - NULL` $= [-106.5, +77.0, +30.9]\text{ km s}^{-1}$, confirming that the estimator relies on de-Dopplering sharp rest-frame $n(z)$ boundaries.
  - Matched $N=124{,}506$ (`nbins=200`, $N_{\rm tomo}=16$): $z_{\rm spec}$ gives $v_{\rm deb} = 1022.6\text{ km s}^{-1}$ ($\sigma_{\rm null} = [473, 504, 513]$, Hartlap $\chi^2_{\rm CMB}=4.96$); replacing $z_{\rm spec}$ by $z_{\rm quaia}$ on the **same objects** makes $100\%$ of realizations saturate at the $\pm 0.012c$ search-box boundary (`boundary_hit_frac = 1.00`, $\sigma_{\rm null} = [5516, 5441, 5197]\text{ km s}^{-1}$; similarly `boundary_hit_frac = 0.58` across $N_{\rm tomo}=12$ null mocks on full-sky Quaia $|b|>30^\circ$).

---

### 3.3 Full-Sky Quaia Redshift Dipole: Dust Cuts Remove the Residual, While Linear-Dust Mocks Underpredict Unmasked $G<20.5$

In full-sky Quaia, $\langle z_{\rm quaia} \rangle$ declines steeply with SFD extinction ($d\langle z_{\rm quaia}\rangle/dE(B-V) = -0.7322 \pm 0.0095\text{ mag}^{-1}$ all sky; $-0.3948 \pm 0.0176\text{ mag}^{-1}$ at $|b|>30^\circ$), while the SFD $E(B-V)$ sky dipole at Quaia positions points toward $(l,b) = (19.2^\circ, -45.3^\circ)$ ($0.0089\text{ mag}$ all sky; $0.0099\text{ mag}$ at $|b|>20^\circ$; $0.0066\text{ mag}$ at $|b|>30^\circ$). In our common forward mocks (`run_common_mocks`), we draw directly from clean high-$|b|$ `z_quaia` without double-counting $\sigma_{\delta z}^2$ or baseline $c_0$, yielding mock OLS standard deviations that match real analytic OLS standard deviations to $0.5\text{–}4\%$ (e.g., `G0<20.0 |b|>30 MCs EBV<0.05`: real $\sigma_{\vec{v}} = [331.3, 314.5, 165.1]$ vs. mock $[335.5, 316.0, 169.0]\text{ km s}^{-1}$; all-sky `G0<20.0 EBV<0.05`: real $[303.7, 280.2, 162.6]$ vs. mock $[315.9, 291.3, 166.4]\text{ km s}^{-1}$), and every real-vs-mock test below uses the **exact same mask**.

| Quaia Redshift Sample | $N$ | $v_{\rm OLS}$ (km/s) | $(l, b)$ | $v_{\rm GC}$ | $v_{\rm CMB\text{-}proj}$ | Matched-Mask Mock $v$ (km/s) | Mock $\chi^2_{1\rm k/2\rm k}$ ($p_{\rm emp}$) |
|---|---:|---:|---|---:|---:|---:|---:|
| $G<20.5, |b|>0^\circ$ (per-quasar) | 1,295,502 | $1306 \pm 143$ | $(356.6^\circ, -16.9^\circ)$ | $+1248$ | $-320$ | $365$ $(352^\circ, -5^\circ)$ | 51.5 / 47.9 (0.0005) |
| $G<20.5, |b|>0^\circ$ ($N_{\rm side}=64$ pixel mean) | 42,843 pix | $2174 \pm 221$ | $(1.7^\circ, -19.7^\circ)$ | $+2047$ | $-727$ | — | — |
| $G<20.5, |b|<30^\circ$ | 377,936 | $2928 \pm 237$ | $(3.0^\circ, -23.0^\circ)$ | $+2692$ | $-1131$ | — | — |
| $G<20.5, |b|>30^\circ$ | 917,566 | $824 \pm 186$ | $(10.4^\circ, -22.5^\circ)$ | $+748$ | $-378$ | $149$ $(323^\circ, +21^\circ)$ | 23.8 / 22.9 (0.0005) |
| $G<20.5, 30^*$ mask (asymmetric!) | 688,108 | $1958 \pm 298$ | $(165.3^\circ, -12.8^\circ)$ | $-1847$ | $-515$ | — | — |
| $G<20.0, |b|>30^\circ$ | 530,343 | $614 \pm 244$ | $(22.6^\circ, -26.9^\circ)$ | $+506$ | $-382$ | $181$ $(330^\circ, +21^\circ)$ | 7.77 / 7.99 (0.0410) |
| $20.0 \le G < 20.5, |b|>30^\circ$ | 387,223 | $1138 \pm 280$ | $(5.0^\circ, -18.5^\circ)$ | $+1076$ | $-406$ | — | — |
| $G<20.5, |b|>30^\circ$, joint dust+$G$ reg. | 917,566 | $546 \pm 194$ | $(9.3^\circ, -9.0^\circ)$ | $+533$ | $-158$ | — | — |
| $G<20.0, |b|>30^\circ$, joint dust+$G$ reg. | 530,343 | **$290 \pm 258$** | $(27.3^\circ, -12.2^\circ)$ | $+252$ | $-149$ | — | — |
| $G<20.5, |b|>30^\circ, E(B-V)<0.05$ | 693,471 | **$382 \pm 243$** | $(338.1^\circ, -19.9^\circ)$ | $+333$ | $-31$ | $416$ $(289^\circ, +43^\circ)$ | 12.9 / 12.6 (0.0075) |
| $G<20.0, |b|>30^\circ, E(B-V)<0.05$ | 403,553 | **$267 \pm 320$** | $(8.6^\circ, -17.7^\circ)$ | $+252$ | $-103$ | — | — |
| **$G_0<20.0, E(B-V)<0.05$ (all-sky)** | **478,965** | **$352 \pm 261$** | $(228.4^\circ, +7.0^\circ)$ | **$-232$** | **$+221$** | **$350$ $(269^\circ, +47^\circ)$** | **1.97 / 2.02 (0.5622)** |
| **$G_0<20.0, |b|>30^\circ, \text{MCs}, E(B-V)<0.05$** | **429,441** | **$214 \pm 336$** | $(338.0^\circ, -7.6^\circ)$ | **$+197$** | **$+18$** | **$355$ $(275^\circ, +46^\circ)$** | **3.43 / 3.65 (0.3108)** |
| **$G_0<19.8, E(B-V)<0.05$** | **376,702** | **$239 \pm 315$** | $(192.4^\circ, -29.6^\circ)$ | **$-203$** | **$-45$** | — | — |

Two quantitative boundaries on our redshift-dipole conclusions must be kept explicit:
- **What IS shown:** Applying our dust and extinction-corrected cuts eliminates any statistically significant Galactic-Centre redshift residual ($G_0 < 20.0, E(B-V) < 0.05$: $p_{\rm emp} = 0.562$ all-sky, $p_{\rm emp} = 0.311$ with $|b|>30^\circ$ + MCs), and controlling directly for dust in our fixed-$E(B-V)$ GC–AGC hemisphere test (`fixed_ebv_gc_agc`) collapses the $|b|>30^\circ$ GC–AGC shift from $-0.00658 \pm 0.00149$ ($-4.41\sigma$, where $\langle E(B-V)\rangle_{\rm GC}=0.04314$ vs. $\langle E(B-V)\rangle_{\rm AGC}=0.03848$) to $-0.00171 \pm 0.00248$ ($-0.69\sigma$) at fixed $0.02 < E(B-V) < 0.04$ (and $-0.00227 \pm 0.00316$, $-0.72\sigma$ for $G_0 < 20.0$). Also, the $30^*$ asymmetric mask reverses $v_{\rm GC}$ from $+748$ to $-1847\text{ km s}^{-1}$ because removing a $4\text{ sr}$ cap on the GC side leaks the strong $|b|$-dependent dust quadrupole into the GC–AGC dipole.
- **What is NOT forward-reproduced:** Our CMB + linear SDSS-calibrated SFD dust mock ($\beta = 0$ pure systematics yields $v_{\rm dust} = 523.8\text{ km s}^{-1}$ toward $(25.6^\circ, -32.8^\circ)$; combined with $\vec{v}_{\rm CMB}$ it gives $364.7\text{ km s}^{-1}$ toward $(352.4^\circ, -4.5^\circ)$) accounts for the Galactic-Centre direction but only $\sim 28\text{–}40\%$ of the observed $1306 \pm 143\text{ km s}^{-1}$ all-sky $G<20.5$ amplitude ($p_{\rm emp} = 0.0005$; similarly $149$ vs. $824\text{ km s}^{-1}$ at $|b|>30^\circ$, $p_{\rm emp} = 0.0005$, and $416$ toward $(289^\circ, +43^\circ)$ vs. $382$ toward $(338^\circ, -20^\circ)$ at $G<20.5, |b|>30^\circ, E(B-V)<0.05$, $p_{\rm emp} = 0.0075$). Direct diagnostics in `verify_systematics_and_bias.py` (`results_extended_checks.json`) show that tightening Quaia's proper-motion cut (`pm < 2.0, 1.0, 0.5 mas/yr`) does not reduce the all-sky $G<20.5$ dipole ($1306 \to 1475\text{ km s}^{-1}$) and global nonlinear SFD dust + $G$ + $|b|$ regression still leaves $1138 \pm 147\text{ km s}^{-1}$ ($v_{\rm GC} = +1125.5\text{ km s}^{-1}$), while at low latitude and moderate dust ($|b|<30^\circ, 0.10 < E(B-V) < 0.20$, fixed SFD dust) the GC hemisphere remains $-0.02105 \pm 0.00399$ ($-5.27\sigma$) below the AGC hemisphere. This points to low-$|b|$ Galactic-bulge crowding/spectral blending and nonlinear reddening that are not modelled in our linear-dust forward mocks.

---

### 3.4 Physical $\Lambda$CDM Clustering Calibration & Full-Sky Quaia Number-Count Dipole

#### 3.4.1 Physical Planck-2018 Linear $\Lambda$CDM $C_\ell$ and Empirical Bias Check

Instead of scaling an ad-hoc $(\ell+18)^{-1.15}$ power law to pixel excess variance (which overpredicted $C_1$ by $\sim 60\times$), we compute the angular clustering power spectrum $C_\ell$ ($\ell = 1 \dots 191$) physically in flat Planck-2018 $\Lambda$CDM ($H_0 = 67.36$, $\Omega_b h^2 = 0.02237$, $\Omega_c h^2 = 0.1200$, $\sum m_\nu = 0.06\text{ eV}$, $A_s = 2.100 \times 10^{-9}$, $n_s = 0.9649$, linear matter power) using CAMB (`camb.sources.SplinedSourceWindow`, exact non-Limber with density, Kaiser RSD, lensing magnification $s = d\log_{10}N/dm$, and linear relativistic terms for $\ell = 2 \dots 191$) paired with an exact non-Limber spherical Bessel integral for $C_1$ (comoving density + Kaiser RSD, cross-checked against CAMB's pure $b\delta$ term to $<0.3\%$ at $\ell=2$ and $<0.04\%$ at $\ell=20$). Using the empirical clean Quaia $n(z)$ ($|b|>30^\circ, E(B-V)<0.08$) and the Laurent et al. (2017) / Alonso et al. (2023, Eq. 19) evolving quasar bias $b(z) = b_g[0.278((1+z)^2 - 6.565) + 2.393]$:

| Sample & Bias Model | $b_{\rm eff}$ | $C_1$ (dens. only) | $C_1$ (dens.+RSD) | $\sqrt{9 C_1/(4\pi)}$ | $C_2$ | $C_{20}$ | $C_{50}$ | $C_{100}$ | $\sigma_{\rm pix, 64}^2$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **$G_0<20.0$, $b_g=1.00$ (fid.)** | 2.51 | $1.86\times 10^{-7}$ | **$2.62\times 10^{-7}$** | **0.000433** | $4.13\times 10^{-7}$ | $1.16\times 10^{-6}$ | $1.29\times 10^{-6}$ | $9.07\times 10^{-7}$ | 0.00164 |
| $G_0<20.0$, $b_g=1.25$ (high) | 3.14 | $2.90\times 10^{-7}$ | **$3.83\times 10^{-7}$** | **0.000523** | $5.88\times 10^{-7}$ | $1.76\times 10^{-6}$ | $1.97\times 10^{-6}$ | $1.39\times 10^{-6}$ | 0.00252 |
| $G<20.0$, $b_g=1.00$ | 2.50 | $1.88\times 10^{-7}$ | $2.64\times 10^{-7}$ | 0.000435 | $4.19\times 10^{-7}$ | $1.17\times 10^{-6}$ | $1.29\times 10^{-6}$ | $9.04\times 10^{-7}$ | 0.00164 |
| $G<20.5$, $b_g=1.00$ | 2.54 | $1.79\times 10^{-7}$ | $2.55\times 10^{-7}$ | 0.000427 | $3.12\times 10^{-7}$ | $9.92\times 10^{-7}$ | $1.18\times 10^{-6}$ | $8.58\times 10^{-7}$ | 0.00154 |

Directly fitting $A = b_g^2$ to the template-cleaned Quaia pseudo-$C_\ell$ over $\ell \in [30, 150]$ (where large-scale systematics are subdominant) gives **$b_g = 0.978 \pm 0.109$** for $G_0 < 20.0$ and **$b_g = 1.010 \pm 0.075$** for $G < 20.5$, validating $b_g = 1.00$ as our fiducial model. Furthermore, normalizing all four standard Quaia bias-evolution parameterizations to Quaia's $\ell \in [30, 150]$ auto-spectrum (`verify_systematics_and_bias.py`, `results_extended_checks.json`) locks $C_1$ (density+RSD) into the narrow band $2.34\text{–}2.88 \times 10^{-7}$ ($\text{rms} = 0.00041\text{–}0.00045$): Laurent et al. (2017) B1 ($2.53\times 10^{-7}$), Piccirilli et al. (2024) $b_0/D(z)$ ($2.67\times 10^{-7}$), Alonso et al. (2023) steeper B2 ($2.34\times 10^{-7}$), and constant B3 ($2.88\times 10^{-7}$). Because $\sigma_{\rm pix, 64}^2 = 0.00164 \ll 1$, the lognormal Gaussian-field power spectrum $C_\ell^g$ equals $C_\ell^{\rm lin}$ to $<0.1\%$.

#### 3.4.2 Number-Count Dipole Fits & Recalibrated Common-Mock Tests

All pixel-count fits below use our **joint** Negative-Binomial (Gamma-Poisson) MLE simultaneously fitting $(\bar{N}, \vec{D}, \vec{\gamma}_{\rm tpl})$ at $N_{\rm side}=64$ with the five clean, zero-$l$-dependence external templates (`[E(B-V), E(B-V)^2, |sin b|, |sin beta_ecl|, |sin beta_ecl|^2]`). We report NB-Fisher $\chi^2$ against $G-BP$, $BP-RP$, and Mittal+24's published Correction (`0.0048`/`0.0043`), together with physical $\Lambda$CDM common-mock tests ($b_g=1.00$, $C_1 = 2.62\times 10^{-7}$) against both the forward-mock mean (`Mock chi2`, `p_emp`) and exact kinematic vectors using the mock covariance (`Mock-cov p` for M24 Corr / $BP-RP$):

| Sample & Mask | $N_{\rm src}$ | Fano | $\mathcal{D}_{\rm NB}$ | $(l, b)$ | $\Delta\theta_{\rm CMB}$ | NB $\chi^2$ ($G-BP$ / $BP-RP$ / M24c) [$p_{\rm M24c}$] | Mock $\mathcal{D}$ | Mock $\chi^2_{1\rm k/2\rm k}$ ($p_{\chi^2}$ / $p_{\rm emp}$) | Mock-cov $p$ (M24c / $BP-RP$) |
|---|---:|---:|---:|---|---:|---:|---:|---:|---:|
| $G<20.5, |b|>30^\circ$, MCs (raw) | 896,019 | 1.61 | $0.0384 \pm 0.0023$ | $(263.4^\circ, 50.0^\circ)$ | $1.8^\circ$ | 280.5 / 268.4 / 276.6 (0.000) | 0.0297 | 45.1 / 45.8 ($6\times 10^{-10}$ / 0.0005) | — |
| $G<20.0, |b|>30^\circ$, MCs (raw) | 518,435 | 1.42 | $0.0437 \pm 0.0032$ | $(267.3^\circ, 38.9^\circ)$ | $9.7^\circ$ | 197.1 / 192.0 / 195.8 (0.000) | 0.0331 | 21.2 / 20.3 ($1.5\times 10^{-4}$ / 0.0005) | — |
| **$G<20.5, |b|>30^\circ$, MCs (tpl)** | 896,019 | 1.08 | **$0.0158 \pm 0.0019$** | $(240.6^\circ, 52.7^\circ)$ | $15.5^\circ$ | **52.4 / 46.4 / 50.5 (0.000)** | 0.0045 | **52.0 / 53.3 ($1.6\times 10^{-11}$ / 0.0005)** | $1.5\times 10^{-11}$ / $1.3\times 10^{-10}$ |
| $G<20.5, |b|>40^\circ$, MCs (tpl) | 674,165 | 1.09 | $0.0137 \pm 0.0021$ | $(225.4^\circ, 59.7^\circ)$ | $24.9^\circ$ | 34.6 / 30.4 / 33.3 (0.000) | 0.0042 | 35.0 / 35.6 ($9.1\times 10^{-8}$ / 0.0005) | $2.0\times 10^{-7}$ / $8.1\times 10^{-7}$ |
| $G<20.5, |b|>30^\circ, E(B-V)<0.05$, MCs (tpl) | 677,473 | 1.08 | $0.0133 \pm 0.0022$ | $(230.6^\circ, 58.1^\circ)$ | $22.0^\circ$ | 30.3 / 26.6 / 29.1 (0.000) | 0.0067* | 34.5 / 34.3 ($1.7\times 10^{-7}$ / 0.0005) | $1.1\times 10^{-6}$ / $3.9\times 10^{-6}$ |
| **$G<20.0, |b|>30^\circ$, MCs (tpl)** | 518,435 | 1.05 | **$0.0159 \pm 0.0029$** | $(263.1^\circ, 32.1^\circ)$ | $16.1^\circ$ | 17.6 / 16.0 / 17.2 (0.001) | 0.0049 | **18.5 / 18.3 ($3.9\times 10^{-4}$ / 0.0010)** | $3.6\times 10^{-4}$ / $6.5\times 10^{-4}$ |
| $G<20.0, |b|>40^\circ$, MCs (tpl) | 391,231 | 1.06 | $0.0126 \pm 0.0036$ | $(251.3^\circ, 37.5^\circ)$ | $14.2^\circ$ | 6.8 / 6.0 / 6.6 (0.085) | 0.0045 | 7.38 / 7.64 (0.054 / 0.0555) | 0.079 / 0.107 |
| $G_0<20.0, |b|>30^\circ, E(B-V)<0.05$, MCs (raw) | 426,636 | 1.06 | $0.0106 \pm 0.0034$ | $(276.1^\circ, 41.2^\circ)$ | $11.1^\circ$ | 4.3 / 3.5 / 4.0 (0.263) | — | — | — |
| **$G_0<20.0, |b|>30^\circ, E(B-V)<0.08$, MCs (tpl)** | 520,418 | 1.06 | **$0.0139 \pm 0.0028$** | $(259.2^\circ, 38.3^\circ)$ | $10.5^\circ$ | **14.0 / 12.3 / 13.3 (0.004)** | 0.0054 | **12.35 / 12.49 (0.0059 / 0.0060)** | **0.0043 / 0.0068** |
| **$G_0<20.0, |b|>30^\circ, E(B-V)<0.05$, MCs (tpl)** | 426,636 | 1.06 | **$0.0095 \pm 0.0030$** | $(258.3^\circ, 51.6^\circ)$ | **$5.0^\circ$** | **4.4 / 3.6 / 4.0 (0.257)** | 0.0069* | **5.43 / 5.32 (0.150 / 0.1459)** | **0.261 / 0.317** |
| **$G_0<20.0, |b|>40^\circ, E(B-V)<0.08$, MCs (tpl)** | 406,348 | 1.07 | **$0.0095 \pm 0.0029$** | $(233.4^\circ, 54.8^\circ)$ | $19.9^\circ$ | **5.5 / 4.6 / 5.1 (0.166)** | 0.0047 | **5.89 / 5.90 (0.117 / 0.1144)** | **0.165 / 0.206** |
| Matched eBOSS footprint: Quaia $G_0<20$ (tpl) | 132,167 | 1.04 | $0.0276 \pm 0.0274$ | $(291.8^\circ, +12.5^\circ)$ | $42.5^\circ$ | 2.52 / 2.31 / 2.43 (0.488) | — | — | — |
| Matched eBOSS footprint: eBOSS LSS (raw) | 291,659 | 3.74 | $0.0945 \pm 0.0175$ | $(291.8^\circ, 37.3^\circ)$ | $23.0^\circ$ | 157.7 / 155.6 / 156.9 (0.000) | — | — | — |

*\*On the asymmetric $E(B-V)<0.05$ mask, the mock's empirical `S_crowd` $1/(|\sin b|+0.08)$ term (not spanned by the 5 templates) leaks $\sim 0.0025$ into the forward-mock mean; the last column (`Mock-cov p`) evaluates exact kinematic vectors (`0.0048`/`0.0043` and $BP-RP$ `0.00511`/`0.00482`) using the full mock covariance free of `S_crowd` leakage.*

**Clustering-bias sensitivity (`bg=0` pure shot noise vs. fiducial `bg=1.00` vs. high-bias `bg=1.25`):**

| Count Sample (joint tpl) | $b_g = 0$ ($C_1 = 0$) $\chi^2$ ($p_{\chi^2}$) | $b_g = 1.00$ ($C_1 = 2.62\times 10^{-7}$) $\chi^2$ ($p_{\chi^2}$ / $p_{\rm emp}$) | $b_g = 1.25$ ($C_1 = 3.83\times 10^{-7}$) $\chi^2$ ($p_{\chi^2}$ / $p_{\rm emp}$) |
|---|---:|---:|---:|
| $G<20.5, |b|>30^\circ$, MCs | 50.90 ($5.1\times 10^{-11}$) | **53.31 ($1.6\times 10^{-11}$ / 0.0005)** | 52.81 ($2.0\times 10^{-11}$ / 0.0010) |
| $G<20.0, |b|>30^\circ$, MCs | 17.27 ($6.2\times 10^{-4}$) | **18.28 ($3.9\times 10^{-4}$ / 0.0010)** | 17.26 ($6.2\times 10^{-4}$ / 0.0010) |
| $G_0<20.0, |b|>30^\circ, E(B-V)<0.08$, MCs | 13.90 (0.0030) | **12.49 (0.0059 / 0.0060)** | 12.66 (0.0054 / 0.0030) |
| $G_0<20.0, |b|>30^\circ, E(B-V)<0.05$, MCs | 5.19 (0.158) | **5.32 (0.150 / 0.1459)** | 5.25 (0.155 / 0.1518) |
| $G_0<20.0, |b|>40^\circ, E(B-V)<0.08$, MCs | 5.99 (0.112) | **5.90 (0.117 / 0.1144)** | 6.09 (0.108 / 0.1109) |

All revised count-dipole conclusions are completely stable across $b_g \in [0, 1.25]$ and across all three kinematic amplitude benchmarks ($G-BP$, $BP-RP$, and Mittal+24 Correction). As an additional check (`verify_systematics_and_bias.py`, `results_extended_checks.json`, $N_{\rm mock}=1{,}000$), localizing `S_crowd`'s plane crowding term strictly to $|b|<30^\circ$ ($\max(0, 0.5-|\sin b|)^2$) eliminates the $E(B-V)<0.05$ forward-mock mean leakage (recovering $(264^\circ\text{–}272^\circ, 47^\circ\text{–}49^\circ)$ on all masks) and reproduces every conclusion under both $G-BP$ ($\alpha=0.31$: $G<20.5$ $\chi^2 = 55.9$, $G_0<20.0$ $|b|>30^\circ, E(B-V)<0.08$ $\chi^2 = 14.69, p_{\chi^2} = 0.0021, p_{\rm emp} = 0.0010$, $|b|>40^\circ$ $p_{\rm emp} = 0.138$, $E(B-V)<0.05$ $p_{\rm emp} = 0.223$) and $BP-RP$ ($\alpha=0.70$, unaffected by faint-$BP$ bias: $G<20.5$ $\chi^2 = 47.4$, $G_0<20.0$ $|b|>30^\circ, E(B-V)<0.08$ $\chi^2 = 12.43, p_{\chi^2} = 0.0061, p_{\rm emp} = 0.0100$, $|b|>40^\circ$ $p_{\rm emp} = 0.225$, $E(B-V)<0.05$ $p_{\rm emp} = 0.333$). Decomposing each residual via the exact full $3\times 3$ mock covariance into 1-DOF CMB-parallel ($z_\parallel$) and 2-DOF CMB-perpendicular ($\chi^2_\perp$) components confirms that directional misalignment perpendicular to $\hat{u}_{\rm CMB}$ is consistent with zero across every template-cleaned sample ($p_\perp = 0.13\text{–}0.97$; $p_\perp = 0.64\text{–}0.97$ for all $G_0<20.0$ cuts), with the tension concentrated along the CMB axis ($z_\parallel = +5.29\sigma / +5.73\sigma$ at $G<20.5, |b|>30^\circ$ and $+3.36\sigma / +3.61\sigma$ at $G_0<20.0, |b|>30^\circ, E(B-V)<0.08$ for $BP-RP / G-BP$, dropping to $+1.14\sigma\text{–}+1.57\sigma$ under $|b|>40^\circ$ or $E(B-V)<0.05$).

---

## 4. Limiting Cases & Convergence Tables

### 4.1 Limiting-Case Verification ($N_{\rm mock} = 200$ each)

| Limiting Case | `c_raw_g205_b30` | `c_tpl_g205_b30` | `c_g0_200_tpl` | `z_g205_b0` (km/s) | `z_g0_200_ebv05_allsky` (km/s) |
|---|---|---|---|---|---|
| 1. Pure isotropic Poisson ($\beta=0$, no dust/clus) | $0.00020$ | $0.00022$ | $0.00026$ | $24.4$ | $45.5$ |
| 2. Pure CMB boost ($\beta = \beta_{\rm CMB}$, clean) | **$0.00406$** $(268^\circ,48^\circ)$ | **$0.00405$** $(269^\circ,48^\circ)$ | **$0.00475$** $(259^\circ,47^\circ)$ | **$356.4$** $(263^\circ,49^\circ)$ | **$364.3$** $(264^\circ,50^\circ)$ |
| 3. Pure $2\times$ CMB boost (linearity check) | **$0.00846$** $(264^\circ,48^\circ)$ | **$0.00847$** $(264^\circ,48^\circ)$ | **$0.00908$** $(268^\circ,47^\circ)$ | **$726.1$** $(265^\circ,48^\circ)$ | **$699.2$** $(264^\circ,49^\circ)$ |
| 4. Pure systematics ($\beta=0$, SFD dust + linear photo-$z$ + $\Lambda$CDM clus) | **$0.02570$** $(288^\circ,47^\circ)$ | **$0.00052$** ($49\times$ drop!) | $0.00102$ | **$523.8$** $(26^\circ,-33^\circ)$ | **$42.2$** ($12\times$ drop!) |

*(In Limiting Case 2, the $-3.6\%$ offset of $z_{\rm g205}$ from $369.8$ to $356.4\text{ km s}^{-1}$ is a physical relativistic flux-limit coupling: forward Doppler boosting brings slightly fainter, higher-$\langle z \rangle$ quasars into the $G<20.5$ cut, offsetting $\sim 3.5\%$ of the pure Doppler blueshift.)*

### 4.2 Convergence Tables (Running One Step Beyond Operating Point)

**A. Monte Carlo ensemble size $N_{\rm mock}$ (operating: $1{,}000$; one step beyond: $2{,}000$; physical $\Lambda$CDM $C_1 = 2.62 \times 10^{-7}$):**

| $N_{\rm mock}$ | `c_raw_g205_b30` mean (std) | `c_g0_200_tpl` mean (std) | `z_g205_b0` mean (std) [km/s] | `z_g205_b30` mean (std) [km/s] | `z_g0_200_ebv05_allsky` std | `z_g0_200_b30_mcs_ebv05` std |
|---:|---:|---:|---:|---:|---:|---:|
| 50 | 0.02988 (0.00186) | 0.00599 (0.00299) | 363.3 (137.6) | 143.5 (178.0) | 275.4 | 292.7 |
| 200 | 0.02972 (0.00214) | 0.00548 (0.00282) | 356.6 (135.0) | 120.1 (171.4) | 256.9 | 274.1 |
| 500 | 0.02966 (0.00207) | 0.00536 (0.00279) | 363.5 (132.2) | 141.2 (170.1) | 257.1 | 273.2 |
| **1,000 (op.)** | **0.02968 (0.00209)** | **0.00546 (0.00283)** | **365.4 (131.0)** | **147.7 (169.3)** | **256.5** | **272.9** |
| **2,000 (+1)** | **0.02970 (0.00207)** | **0.00538 (0.00283)** | **364.7 (133.2)** | **148.9 (168.9)** | **257.8** | **273.4** |

Shift from $1{,}000 \to 2{,}000$: $\le 1.5\%$ in every count-dipole mean/std and $\le 1.7\%$ in every redshift-dipole std.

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

- **Opened and verified prior papers:** Storey-Fisher et al. (2024, ApJ 964, 69, arXiv:2306.17749), Alonso et al. (2023, JCAP 11, 043, arXiv:2306.17748), Laurent et al. (2017, JCAP 07, 017, arXiv:1705.04718), Planck Collaboration (2020, A&A 641, A6, arXiv:1807.06209), Mittal, Oayda & Lewis (2024, MNRAS 527, 8497; **Correction: MNRAS 530, 4763–4764, 2024**, arXiv:2311.14938v2), Singal (2024, MNRAS 532, L1, arXiv:2403.16581), da Silveira Ferreira & Marra (2024, JCAP 09, 077, arXiv:2403.14580), Tiwari et al. (2024, ApJ 975, 279, arXiv:2409.09946), Singal (2025, arXiv:2508.20769), Bashir, Chingangbam & Appleby (2025/2026, arXiv:2511.00822), Wu & Xia (2026, PRD 114, 043544, arXiv:2608.30914), and Williams, Storey-Fisher & Hogg (2026, arXiv:2612.35505).
- **Relation to Mittal et al. (2024, Correction) and Williams et al. (2026):** Mittal et al. already corrected the photoelectron-unit spectral-index error in MNRAS 530, 4763 (2024), revising their expected dipoles to $0.0048$ ($G<20.0$) and $0.0043$ ($G<20.5$) and finding $\mathcal{D} \approx 0.011 \pm 0.005$ at $|b|>40^\circ$ under a $U[0,0.1]$ prior. Williams et al. (2026) independently converted Gaia Vega magnitudes to AB ($BP-RP$, $\mathcal{D}_{\rm exp} \approx 0.0053$ at $G \le 20.0$) and measured count dipoles of $0.0145 \pm 0.0030$ ($3.0\sigma$ MLE / $1.2\sigma$ ABC at $G \le 20.0$) and $0.0178 \pm 0.0023$ ($G \le 20.5$) using pre-fit selection maps, leaving simultaneous joint dipole+template fitting to future work and not addressing optical quasar redshift dipoles or Quaia$\times$SDSS cross-matching.
- **What is new here:** (i) Object-by-object Quaia $\times$ SDSS/BOSS/eBOSS DR16Q cross-matching isolating the $-8.7\sigma$ dust-reddening bias in $z_{\rm quaia} - z_{\rm spec}$ and $-5.2\sigma$ extinction-cut gradient in $z_{\rm spec}$, reconciling clean dust-cut Quaia with eBOSS on matched masks, and demonstrating the boundary-saturation failure of quantile tomography on photo-$z$; (ii) isolating the Gaia DR3 faint-$BP$ flux overestimation bias affecting $\alpha_{G-BP}$ vs. $\alpha_{BP-RP}$ at $G > 20$; (iii) simultaneous joint NB dipole+template fitting (directly implementing the step Williams+26 left to future work); and (iv) unified matched-mask common-mock forward modeling of both count and redshift dipoles with a physically computed Planck-2018 linear $\Lambda$CDM $C_\ell$ ($C_1 = 2.62\times 10^{-7}$, empirically validated at $\ell \in [30, 150]$).
- **What remains open:** (1) Whether the persistent number-count excesses in faint $G < 20.5$ Quaia ($\mathcal{D}_{\rm NB} = 0.013\text{–}0.016$, $\chi^2 = 34\text{–}53$, $p_{\chi^2} < 10^{-6}$) and bright $|b|>30^\circ$ Quaia ($G_0<20.0, E(B-V)<0.08$: $\mathcal{D}_{\rm NB} = 0.0139 \pm 0.0028$, $p_{\rm emp} = 0.0060$; $G<20.0$: $\mathcal{D}_{\rm NB} = 0.0159 \pm 0.0029$, $p_{\rm emp} = 0.0010$), which drop to statistical compatibility only under the strictest bright cuts ($|b|>40^\circ$ or $E(B-V)<0.05$, $\mathcal{D}_{\rm NB} = 0.0095 \pm 0.0030$), arise from unmodelled Gaia/unWISE selection systematics (e.g., Gaia scanning-law non-axisymmetry or stellar crowding beyond our 5 zero-$l$-dependence templates) or share a real excess with CatWISE2020 ($\mathcal{D} \approx 0.015$); and (2) forward-modelling the unmasked all-sky $G<20.5$ Galactic-Centre redshift dipole ($1306\text{ km s}^{-1}$ observed vs. $365\text{ km s}^{-1}$ in our linear-dust mocks) by incorporating nonlinear high-extinction reddening and low-$|b|$ Galactic-bulge crowding/stellar contamination.
