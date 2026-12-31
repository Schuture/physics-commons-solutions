# PC-002792: Persistent-Homology Betti-Number Loop and Component Anomalies in Planck CMB Excursion Sets

## Executive Summary

We perform an exact topological, analytical, and converged Monte Carlo investigation of the persistent-homology Betti-number loop ($b_1$) and component ($b_0$) anomalies reported in Planck PR3 and PR4 (NPIPE) Cosmic Microwave Background (CMB) temperature excursion sets (Pranav et al. 2019; Pranav 2022; Pranav & Buchert 2025). Using nine real Planck PR3 and PR4 component-separated maps across four resolutions ($N_{\rm side}=16,32,64,128$; $\mathrm{FWHM}=640',320',160',80'$), exact relative persistent homology verified to **zero integer error** against independent GUDHI `SimplexTree` and direct simplicial Euler–Poincaré checks on both mask-preprocessing orders, and converged isotropic Gaussian $\Lambda$CDM, observed-$C_\ell$ phase-randomized, and beam-consistent Northern-$C_\ell^N$ random-phase ensembles ($N_{\rm sim}=20{,}000$ at $N_{\rm side}=16,32$ on both mask recipes plus an independent $20{,}000$-sky seed check at $N_{\rm side}=32$; $5{,}000$ at $N_{\rm side}=64$; $2{,}000$ at $N_{\rm side}=128$; $2{,}000$ correlated joint 56-bin multi-scale realizations on both masks; $2\times 1{,}000$ beam-consistent Northern $C_\ell^N$ realizations), we obtain a **partial resolution** of the reported $3\text{--}4.4\sigma$ deviations: four non-primordial mechanisms—(i) a deterministic mask-island topological floor coupled with discrete low-count tail inflation, (ii) known large-angle ($\ell\le 30$) global and Northern 2-point variance deficits acting through the Gaussian Kinematic Formula (GKF) spectral ratio $(\sigma_1/\sigma_0)^2$, (iii) global-vs-local hemispherical standardization amplification, and (iv) inter-pipeline/tSZ differences at $N_{\rm side}=128$—substantially reduce and account for much of the reported significance across scales and pipelines, **while specific residual excesses remain open** (summarized explicitly below and in Section 7):

1. **Exact Mask-Island Topological Floor Theorem, Mask-Order Sensitivity, and Super-Horizon $b_1$ ($N_{\rm side}=16,32$):** By Alexander duality / the long exact sequence of $(E(\nu)\cup M, M)$ on $S^2$, relative loops decompose canonically into interior cold-spot loops plus mask-bridging relative 1-cycles: $b_1(\nu) = b_{1,\rm int}(\nu) + b_{1,\rm rel}(\nu)$. For low thresholds ($\nu \le -2.0$), $b_{1,\rm rel}(\nu)$ saturates with probability $\to 1$ to the **deterministic topological constant $N_{\rm mask, comp} - 1$** (`4` at $N_{\rm side}=16$, **`18`** at $N_{\rm side}=32$, `79` at $N_{\rm side}=64$, `188` at $N_{\rm side}=128$ on Pranav 2022 Appendix A.2's **degrade-then-smooth** mask; `3`, `16`, `77`, `184` on the **smooth-then-degrade** ablation). Subtracting this floor resolves Pranav (2022) Sec. 3.1.2's sub-Poisson puzzle (`Var/Mean = 0.172` for total $b_1(-2.5)$ vs **`1.155` near-Poisson** for interior $b_{1,\rm int}(-2.5)$ on `deg_then_smooth`, and `0.190` vs `1.156` on `smooth_then_deg`) and exposes severe Gaussian $z$-score and theoretical $\chi^2_7$ inflation at $N_{\rm side}=16$ (e.g., at $\nu=-3.0$, a single interior loop gives $z=+4.94\sigma$ [`deg_then_smooth`] / $+5.02\sigma$ [`smooth_then_deg`] and $p_{\rm theo}(\chi^2_7) \sim 2\times 10^{-6}$ yet exact discrete $p_{\rm up}=2.79\text{--}2.80\%$ and empirical $p_{\rm emp}(\chi^2_{b_1})=0.54\text{--}0.58\%$; at $\nu=-2.5$, `PR3/PR4 SEVEM` gives $z=+3.83\text{--}3.84\sigma$ yet exact $p_{\rm up}=1.43\text{--}1.47\%$, single-scale LEE $11.59\text{--}12.24\%$).
   - **Crucial $N_{\rm side}=32, \nu=-2.5$ headline update (`deg_then_smooth` vs `smooth_then_deg`):** On Pranav (2022, Appendix A.2 & Appendix B.1 `fits_RDS_maskRDS_nrm.cpp`)'s **degrade-then-smooth** ($t=0.9$) mask, `PR3 SMICA`, `SMICA-noSZ`, `Commander`, `PR3 SEVEM`, and `PR4 NPIPE SEVEM` all yield **$b_1(-2.5) = 27$ (`9` interior $+$ `18` floor)**. Against $20{,}000$ isotropic Gaussian $\Lambda$CDM skies ($\mu = 21.11 \pm 1.90$), this yields **$z = +3.09$ and exact upper-tail $p_{\rm up} = 0.82\%$** (independent $20{,}000$-sky seed: $z = +3.12$, $p_{\rm up} = 0.69\%$; combined $40{,}000$ skies: $p_{\rm up} = 0.76\%$), weakening to **$p_{\rm up} = 2.99\%$** (`2.31%` independent seed; `4.89%` for $\sigma \le \sigma_{\rm obs}$) when conditioned on Planck's observed low map RMS ($p_{\rm low}=1.33\%$), **$z = +2.84$ ($p_{\rm up} = 1.08\%$)** under observed-$C_\ell$ phase randomization (`PhaseRand_PlanckCl`), $\chi^2_{b_1}$ $p_{\rm emp} = 11.09\%$ (`SMICA`) / $4.59\%$ (`PR4 SEVEM`), and single-scale 14-bin LEE $= 10.95\%$ (`PR3 NILC` gives $b_1 = 26$, $z = +2.57$, $p_{\rm up} = 2.12\%$). By contrast, on the **smooth-then-degrade** ($t=0.9$) mask—which differs by only **18 boundary pixels ($0.15\%$ of the sky)**, leaving $b_{1,\rm int}(-2.5)$ identical on $96.84\%$ of $20{,}000$ paired $\Lambda$CDM skies—one Galactic-mask-edge cold trough at $(l=332^\circ, b=-13^\circ, z=-2.60, 1.8^\circ\text{ from mask})$ is absorbed into the mask, reducing the observed count to $b_1(-2.5) = 24$ (`8+16`), $z = +2.57$, $p_{\rm up} = 2.21\%$ ($7.14\%$ low-RMS conditioned), $\chi^2_{b_1}$ $p_{\rm emp} = 26.16\% / 9.07\%$, and single-scale LEE $= 30.49\% / 29.35\%$. Thus, while discrete tails and low map RMS reduce the naive $\sim 4\sigma$ `NPIPE` headline substantially, a **$\sim 3.1\sigma$ ($p_{\rm up}\approx 0.76\text{--}0.82\%$, or $\approx 2.3\text{--}3.0\%$ given low map RMS) loop excess remains on the degrade-then-smooth convention** and is sensitive to single-pixel Galactic-edge masking.
2. **Observed 2-Point $C_\ell$, Cold Spot, and Joint 56-Bin Multi-Scale Look-Elsewhere ($N_{\rm side}=64, 128$):** Masking the Cold Spot ($R=10^\circ$) at $N_{\rm side}=32$ removes `SMICA`'s sole $\nu=-3.0$ interior loop on both masks and weakens $\nu=-2.5$ from $z=+3.16$ ($p_{\rm up}=0.43\%$) to $z=+2.65$ ($p_{\rm up}=1.60\%$) on `deg_then_smooth` (and from $z=+2.59, p_{\rm up}=2.00\%$ to $z=+2.08, p_{\rm up}=4.83\%$ on `smooth_then_deg`), while `PR4 SEVEM` retains 9 interior loops ($p_{\rm up}=0.70\%$) on `deg_then_smooth`. At $N_{\rm side}=128$ ($\mathrm{FWHM}=80'$), `PR3 SMICA` reproduces Pranav's component excess (`b0(0.5)=558, z=+2.92` on `deg_then_smooth`; `557, z=+2.90` on `smooth_then_deg`). Phase-randomized Gaussian skies matching the observed Planck 2-point $C_\ell$ (`PhaseRand_PlanckCl`, $\sigma_1/\sigma_0=58.49$ vs $\Lambda$CDM $55.76$) reduce `SMICA` to $z=+2.26$ (`scale_LEE = 21.7%` `deg_then_smooth` / `23.2%` `smooth_then_deg`) and `SMICA-noSZ`/`NILC`/`PR3 SEVEM`/`PR4 SEVEM` to $z=+1.32\text{--}1.49$ (`scale_LEE = 53.2%–80.8%`). Correlated **56-bin joint multi-scale LEE** against $\Lambda$CDM ($N_{\rm sim}=2{,}000$) yields **`2.80%` (`PR3 SMICA`), `13.35%` (`Commander`), `21.40%` (`SMICA-noSZ`, `PR3 SEVEM`, `PR4 SEVEM`), and `48.40%` (`NILC`)** on `deg_then_smooth` (vs `5.00%`, `10.45%`, `34.65%`, `41.40%`, `41.40%`, and `47.10%` on `smooth_then_deg`).
3. **Hemispherical Anomalies (Pranav & Buchert 2025) — What Decreases and What Remains:**
   - **Southern $b_1(-2.5)$ at $N_{\rm side}=32$:** Galactic North has $23.6\%$ lower RMS than South ($\sigma_N/\sigma_S = 0.764, p=2.56\%$). Global normalization creates strong artificial anti-correlation (`corr = -0.415 / -0.417`) and inflates `SMICA`/`Commander`/`PR3 SEVEM`/`PR4 SEVEM` from `S_loc: 12 (z=+2.54, p=2.74%)` $\to$ `S_glo: 15 (z=+4.49, p=0.16%)` on `smooth_then_deg`, and from `S_loc: 13 (z=+2.57, p=2.62%)` $\to$ `S_glo: 17 (z=+5.20, p=0.10%)` on `deg_then_smooth`; conditioning pure $\Lambda$CDM on $\sigma_N/\sigma_S \le 0.764$ raises `S_glo` $p_{\rm up}$ $\sim 15\times$ to $2.34\%$ (`smooth_then_deg`) and $1.55\%$ (`deg_then_smooth`). **Remaining exception (`PR3 NILC`):** Unlike the other four pipelines, **`PR3 NILC` exhibits a strong *local* Southern loop excess of `S_loc = 14 (7+7), z = +4.03, p_up = 0.10%` on `smooth_then_deg` and `S_loc = 15 (7+8), z = +4.07, p_up = 0.08%` on `deg_then_smooth`** (`S_glo = 14, z = +3.80` / `16, z = +4.51`), which is NOT caused by global normalization. Persistence-level inspection shows `NILC`'s extra Southern loops are marginal threshold crossings ($z = -2.51$ to $-2.59$) at low Galactic latitudes ($|b| = 17^\circ\text{--}31^\circ$, $1.8^\circ\text{--}7.5^\circ$ from the mask) tipped across $-2.50$ by $\sim 3\,\mu\mathrm{K}$ inter-pipeline differences, but without end-to-end NILC foreground simulations this $\sim 4\sigma$ local excess remains open.
   - **Northern local $b_0(+0.5)$ at $N_{\rm side}=128$:** Zero-step-edge $C^2$-apodized band-power decomposition proves small-scale power ($\ell\in[31,250]$) is North–South symmetric ($\sigma_{1,N}/\sigma_{1,S} = 0.9947$, C2 transfer-corrected ratios $0.949\text{--}1.004$ vs $\Lambda$CDM), whereas large-angle power ($\ell\in[2,30]$) is strongly suppressed in the North (`[2,10]: 0.383`, `[11,30]: 0.789` vs $\Lambda$CDM; `N/S = 0.687`), boosting $(\sigma_1/\sigma_0)_N^2$ by $+32.4\%$. Against two independent beam-consistent ($80'+5'$) Gaussian random-phase Northern $C_\ell^N$ ensembles ($N_{\rm sim}=1{,}000$ each), `SMICA-noSZ` (`322`), `NILC` (`320`), `PR3 SEVEM` (`323`), and `PR4 SEVEM` (`324`) drop from $+3.5\text{--}3.7\sigma$ to mild **$1.45\text{--}1.82\sigma$ single-bin ($p_{\rm up}=4.1\text{--}6.7\%$) and $35.8\text{--}50.4\%$ 7-bin Northern $b_0$ LEE** (mask-order invariant to $\pm 1$ component on `deg_then_smooth`). **Remaining excess (`PR3 SMICA` & `PR3 Commander`):** Even under Northern $C_\ell^N$ Gaussian nulls, **`PR3 SMICA` (`340`) retains $z = +2.32\text{--}2.66$ ($p_{\rm up}=0.70\text{--}0.90\%$, 7-bin LEE $7.7\text{--}8.2\%$)** and **`PR3 Commander` (`341`) retains $z = +2.36\text{--}2.71$ ($p_{\rm up}=0.50\text{--}0.70\%$, 7-bin LEE $4.9\text{--}7.7\%$)**. The $+18$ North-only jump (`SMICA - SMICA-noSZ = +18` in North, `0` in South) empirically points to tSZ/component-separation differences, but without end-to-end foreground/tSZ-masked simulations this $\sim 2.3\text{--}2.7\sigma$ Northern excess in `SMICA` and `Commander` remains only partially explained.
4. **Instrumental Noise vs Inter-Pipeline Foreground Differences:** Real Planck half-mission noise `(HM1-HM2)/2` is negligible at $N_{\rm side}=32$ ($0.359\,\mu\mathrm{K}$, $90.6\%$ of skies unchanged at $b_1(-2.5)$) and unbiased at $N_{\rm side}=128$ ($0.837\,\mu\mathrm{K}$, $\text{mean }\Delta b_0(0.5)=-0.265$, $\text{mean }|\Delta b_0|=4.16$), whereas inter-pipeline differences at $N_{\rm side}=128$ (`2.06–4.48 uK`, $2.5\text{--}5.4\times$ HM noise) track the $23\text{--}27$ full-sky (`+18` North) component offset between `SMICA`/`Commander` and `SMICA-noSZ`/`NILC`/`SEVEM`.

---

## 1. Datasets, Provenance, and Exact Reproduction Commands

All nine public Planck PR3 and PR4 (NPIPE) temperature maps, the PR3 common temperature mask, and Planck 2018 fiducial theory/observed TT spectra are downloaded directly from ESA PLA and NASA/IPAC IRSA by `prepare_data.py` and packaged into compact offline-reproducible files included in `data/` (`planck_multiscale_bundle.npz`, 10.39 MB; `planck_theory_cl.txt`; `planck_tt_full.txt`; `metadata.json`):
- **Real maps** (Stokes $I$, converted from $\mathrm{K}_{\rm CMB}$ to $\mu\mathrm{K}_{\rm CMB}$, harmonic-transformed to $\ell_{\max}=512$, Gaussian-convolved via `smoothalm`, and sampled via `alm2map(..., pixwin=False)` matching `synfast(..., pixwin=False)` across $N_{\rm side}=16,32,64,128$ at $\mathrm{FWHM}=640',320',160',80'$): `PR3 SMICA`, `PR3 SMICA-noSZ`, `PR3 Commander`, `PR3 NILC`, `PR3 SEVEM`, `PR3 SMICA HM1`, `PR3 SMICA HM2`, `PR3 SEVEM 70 GHz`, and `PR4 NPIPE SEVEM`.
- **Masks** (Planck PR3 common temperature mask `COM_Mask_CMB-common-Mask-Int_2048_R3.00.fits`):
  1. **`deg_then_smooth`** (`mask_common_degfirst_sm{fwhm}_ns{nside} < 0.9`): degraded via `healpy.ud_grade` to $N_{\rm side}$, Gaussian-smoothed via `healpy.smoothing(..., lmax=min(3*N_side-1, 383))`, and rebinarized at $0.9$ — matching the **Pranav (2022, arXiv:2111.15427, Appendix A.2 & Appendix B.1 `fits_RDS_maskRDS_nrm.cpp`)** convention.
  2. **`smooth_then_deg`** (`mask_common_sm{fwhm}_ns{nside} < 0.9`): harmonic-smoothed at $N_{\rm side}=2048$ ($\ell_{\max}=512$), synthesized at $N_{\rm side}=2048$, degraded via `ud_grade` to $N_{\rm side}$, and rebinarized at $0.9$ — retained as a full-suite mask-order ablation (both conventions yield $68.8\%$ unmasked sky at $N_{\rm side}=32$, matching Pranav 2022 Table 2 to $0.1\%$, while differing on 18 boundary pixels).
  3. **`unsmoothed_ud`** (`mask_common_ud_ns{nside} < 0.9`): unsmoothed `ud_grade` ablation.

**Exact reproduction commands** (deterministic seeds; runs offline from `data/`, or rebuilds `data/` from ESA PLA/IRSA via `prepare_data.py`):
```bash
# 0. (Optional) Download public FITS maps/mask & spectra from ESA PLA / IRSA and rebuild data/planck_multiscale_bundle.npz
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 NUMEXPR_NUM_THREADS=2 \
python3 prepare_data.py

# 1. Pranav (2022, App. A.2) deg_then_smooth multi-scale null suite, paired mask-order audit, Cold Spot,
#    N_side=32 hemispheres, NILC Southern-loop diagnostic, and joint 56-bin LEE (~36 min on 2 threads -> degfirst_mask_results.json)
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 NUMEXPR_NUM_THREADS=2 \
python3 run_degfirst_mask_analysis.py

# 2. smooth_then_deg multi-scale null suite, mask-threshold/HM-noise/Cold-Spot ablations, N_side=32 & 128 hemispheres,
#    and joint 56-bin LEE (~42 min on 2 threads -> results_summary.json)
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 NUMEXPR_NUM_THREADS=2 \
python3 run_analysis.py

# 3. Companion C2-apodized Northern spectral-ratio, LCDM control, and beam-consistent C_l^N tests (~4.5 min -> north_spectral_results.json)
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 NUMEXPR_NUM_THREADS=2 \
python3 run_north_spectral_test.py

# 4. Fine-threshold N_side=32 scan & N_side=128 paired (SMICA - SMICA-noSZ) injection diagnostics (~2.8 min -> residual_diagnostics.json)
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 NUMEXPR_NUM_THREADS=2 \
python3 run_residual_diagnostics.py
```

---

## 2. Exact Relative Persistent Homology, Mask-Island Floor Theorem, and Limiting Cases

### 2.1 Exact Primal + Alexander-Dual Solver and Mask-Island Topological Floor Theorem
Let $K$ be the convex-hull simplicial triangulation of the $N_{\rm pix}=12 N_{\rm side}^2$ HEALPix pixel centers on $S^2$ ($V=N_{\rm pix},\ E=3N_{\rm pix}-6,\ F=2N_{\rm pix}-4$). Following Pranav et al. (2019) and Pranav (2022) Eq. (4), we compute the homology $H_p(E(\nu)\cup M, M; \mathbb{Z}_2)$ of the upper-level excursion set $E(\nu)=\{x : (f(x)-\mu_f)/\sigma_f \ge \nu\}$ relative to the masked subcomplex $M \subset S^2$ by assigning filtration value $g(v) = -\infty$ to masked vertices $v\in M$ and $g(v) = -z(v)$ to unmasked vertices $v\notin M$, with upper-star filtration $g(\sigma)=\max_{v\in\sigma} g(v)$ evaluated at $t=-\nu$.

By Alexander duality on the 2-sphere $S^2$, every persistence pair in $H_1(K_t, M)$ decomposes canonically into two disjoint topological classes:
$$b_1(\nu) = b_{1,\rm int}(\nu) + b_{1,\rm rel}(\nu),$$
where $b_{1,\rm int}(\nu)$ counts **interior cold-spot loops** strictly inside $S^2\setminus M$ and $b_{1,\rm rel}(\nu)$ counts **mask-bridging relative 1-cycles** connecting distinct connected components of $M$.

**Theorem (Mask-Island Topological Floor):** *Let $M\subset S^2$ have $N_{\rm mask, comp} \ge 1$ connected components in $K$. Whenever $E(\nu)$ connects all components of $M$ into a single component of $E(\nu)\cup M$—which holds with probability $\to 1$ for low thresholds $\nu \le -2.0$ (at $N_{\rm side}=32, \nu=-2.5$, $b_{1,\rm rel}$ equals the exact floor on $98.9\%$ of `deg_then_smooth` $\Lambda$CDM skies with mean $17.989 \pm 0.106$, and on $99.0\%$ of `smooth_then_deg` skies with mean $15.990 \pm 0.102$)—the relative 1-cycle count saturates identically to the deterministic topological constant*
$$b_{1,\rm rel}(\nu) \equiv N_{\rm mask, comp} - 1.$$
*Consequently, $b_1(\nu) \simeq (N_{\rm mask, comp} - 1) + b_{1,\rm int}(\nu)$, shifting the mean upward by $N_{\rm mask, comp}-1$ while adding negligible variance, collapsing the Fano factor of total $b_1$ by $\approx \frac{\mu_{\rm int}}{\mu_{\rm int} + N_{\rm mask, comp}-1} \ll 1$.*

| Scale ($N_{\rm side}$, FWHM) | **`deg_then_smooth` $t=0.9$ ($f_{\rm unm}$, $N_{\rm comp}$, Floor)** | `smooth_then_deg` $t=0.9$ ($f_{\rm unm}$, $N_{\rm comp}$, Floor) | Pixel Diff (`deg` vs `sm`) | `smooth_then_deg` Threshold Scan Floor ($t=0.5/0.8/0.9/0.95$) | MC $b_{1,\rm rel}(-2.5)$ Mean $\pm$ Std (`deg` / `sm`) |
|---|---:|---:|---:|---:|---:|
| $N_{\rm side}=16$ ($640'$) | $64.52\%,\ 5,\ \mathbf{4}$ | $64.45\%,\ 4,\ 3$ | 8 pix ($0.26\%$) | `0 / 1 / 3 / 3` | $3.999 \pm 0.032$ / $3.000 \pm 0.007$ |
| $N_{\rm side}=32$ ($320'$) | $68.77\%,\ 19,\ \mathbf{18}$ | $68.79\%,\ 17,\ 16$ | 18 pix ($0.15\%$) | `3 / 11 / 16 / 24` | $17.989 \pm 0.106$ / $15.990 \pm 0.102$ |
| $N_{\rm side}=64$ ($160'$) | $71.33\%,\ 80,\ \mathbf{79}$ | $71.30\%,\ 78,\ 77$ | 72 pix ($0.15\%$) | `15 / 53 / 77 / 97` | $78.977 \pm 0.156$ / $76.981 \pm 0.142$ |
| $N_{\rm side}=128$ ($80'$) | $73.74\%,\ 189,\ \mathbf{188}$ | $73.62\%,\ 185,\ 184$ | 289 pix ($0.15\%$) | `86 / 150 / 184 / 395` | $187.974 \pm 0.167$ / $183.977 \pm 0.152$ |

**Direct resolution of Pranav (2022) Sec. 3.1.2 & Fig. 7's sub-Poisson puzzle:**
- On `deg_then_smooth (t=0.9)` at $N_{\rm side}=32$, $N_{\rm mask, comp}=19$ gives a deterministic floor of **$18$**—matching Pranav (2022) Fig. 7's simulation lower floor of `18` to the exact integer—and yields $b_1(-2.5) = 27 = 9 + 18$ identically across `PR3 SMICA`, `SMICA-noSZ`, `Commander`, `PR3 SEVEM`, and `PR4 NPIPE SEVEM` (within 1 loop of Pranav's `28` on NPIPE's slightly different mask/map degradation).
- In $20{,}000$ $\Lambda$CDM skies on `deg_then_smooth`, total $b_1(-2.5)$ has mean $21.114$, variance $3.624$ ($\sigma=1.904$), giving a strongly sub-Poisson Fano factor $\mathrm{Var}/\mathrm{Mean} = \mathbf{0.172}$ (`0.190` on `smooth_then_deg`), which explains why Pranav (2022) found an unshifted Poisson distribution of mean $\sim 21$ failed ($\sigma_{\rm Pois}=4.6$). Subtracting the mask floor `18` isolates $b_{1,\rm int}(-2.5)$ with mean $3.125$ and **Fano factor $\mathrm{Var}/\mathrm{Mean} = \mathbf{1.155}$** (`1.156` on `smooth_then_deg`, near-Poisson!).
- Across all six mask pipelines at $N_{\rm side}=32$, total $b_1(-2.5)$ tracks mask fragmentation rigidly (`t=0.5`: `8–12`, floor `3`; `t=0.8`: `19–20`, floor `11`; `smooth_then_deg t=0.9`: `24`, floor `16`; `deg_then_smooth t=0.9`: `27`, floor `18`; `t=0.95`: `31`, floor `24`; `unsmoothed ud`: `142–145`, floor `135`), while interior $b_{1,\rm int}(-2.5)$ spans `5–10`.

### 2.2 Limiting-Case Verification Table
All limiting cases are verified programmatically in `run_analysis.py`, `run_degfirst_mask_analysis.py`, and `run_north_spectral_test.py`:

| Limiting Case Check | Exact / Analytical Benchmark | Measured Result |
|---|---|---|
| Numba Primal+Dual solver vs independent GUDHI `SimplexTree` ($N_{\rm side}=16,32,64$, both masks & full $S^2$) | Exact integer equality on $(b_0,b_1,b_2,b_{1,\rm int},b_{1,\rm rel})$ | **Exact match (`diff == 0`)** |
| Euler–Poincaré identity $b_0 - b_1 + b_2 = V - E + F$ on relative pair $(E(\nu)\cup M, M)$ (both masks) | Exact integer equality at all 13 $\nu$ levels | **Exact match (`diff == 0`)** |
| Continuum Adler–Taylor GKF on unmasked $S^2$ at $N_{\rm side}=64, \mathrm{FWHM}=160', \nu=+1.0$ | $\mathbb{E}[\chi] = 2\Phi(-1) + \frac{\sigma_1^2/\sigma_0^2}{\sqrt{2\pi}}e^{-1/2} = 148.93$ | MC ($N=400$): $143.89$ ($3.38\%$ discrete/MC diff) |
| Beam attenuation at Nyquist-safe multipole $\ell = 3N_{\rm side}-1$ ($N_{\rm side}=16,32,64,128$) | $B_\ell^2(3N_{\rm side}-1) \ll 10^{-5}$ (zero aliasing) | $7.52\times 10^{-7},\ 6.47\times 10^{-7},\ 6.00\times 10^{-7},\ 5.78\times 10^{-7}$ |
| Pure-$\Lambda$CDM $C^2$ apodization control ($N_{\rm ctrl}=60$, `apo_deg=6.0`, zero boundary step) | True $\sigma_1/\sigma_0=55.63,\ \sigma_2/\sigma_1=122.72$, $\mathrm{grad}^2[251,384]=52{,}732$ | C2 control: $56.27,\ 122.95,\ 68{,}786$ |

---

## 3. Converged Multi-Scale Ensembles: Mask-Order Sensitivity, Discrete Tails, 2-Point Spectrum, and Joint 56-Bin LEE

### 3.1 Super-Horizon Loop Results ($N_{\rm side}=16$ and $32$, $N_{\rm sim}=20{,}000$ $\Lambda$CDM & $10{,}000$ `PhaseRand_PlanckCl`)

#### Primary Pranav (2022, Appendix A.2) Degrade-Then-Smooth Mask (`deg_then_smooth`, $t=0.9$)

| Scale & Map (`deg_then_smooth`) | $b_1(-3.0)$ ($b_{1,\rm int}$) | $z(-3.0)$ / exact $p_{\rm up}$ | $b_1(-2.5)$ ($b_{1,\rm int}$) | $z(-2.5)$ / exact $p_{\rm up}$ | $\chi^2_{b_1}$ $p_{\rm theo}$ / **$p_{\rm emp}$** | Single-Scale 14-Bin LEE ($\Lambda$CDM / `PhaseRand`) |
|---|---:|---:|---:|---:|---:|---:|
| **$N_{\rm side}=16$ ($\Lambda$CDM, floor `4`)** | `4.031 (0.032)` | skew $+7.04$ | `4.394 (0.395)` | skew $+1.95$ | — | — |
| `ns16` PR3 SMICA / noSZ / Cmdr / NILC | 5 (1) | $+4.94\sigma$ / **2.79%** | 6 (2) | $+2.36\sigma$ / **7.14%** | $1.8\text{--}5.0\times 10^{-6}$ / **0.52–0.66%** | **24.5–27.2% / 28.8%** |
| `ns16` PR3 SEVEM / **PR4 NPIPE SEVEM** | **4 (0)** | $-0.16\sigma$ / 100% | **7 (3)** | **$+3.83\sigma$ / 1.47%** | $0.20\% / 0.15\%$ / **3.52% / 3.41%** | **12.24% / 14.43%** |
| **$N_{\rm side}=32$ ($\Lambda$CDM, floor `18`)** | `18.396 (0.397)` | skew $+2.02$ | `21.114 (3.125)` | skew $+0.62$ | — | — |
| **`ns32` PR3 SMICA** | 19 (1) | $+0.85\sigma$ / 29.1% | **27 (9)** | **$+3.09\sigma$ / 0.82%** | 10.32% / **11.09%** | **10.95% / 16.95%** |
| `ns32` PR3 SMICA-noSZ | 19 (1) | $+0.85\sigma$ / 29.1% | **27 (9)** | **$+3.09\sigma$ / 0.82%** | 14.59% / **14.74%** | **10.95% / 16.95%** |
| `ns32` PR3 Commander | 19 (1) | $+0.85\sigma$ / 29.1% | **27 (9)** | **$+3.09\sigma$ / 0.82%** | 12.36% / **12.73%** | **10.95% / 16.95%** |
| `ns32` PR3 NILC | 19 (1) | $+0.85\sigma$ / 29.1% | 26 (8) | $+2.57\sigma$ / **2.12%** | 31.58% / **30.14%** | **28.98% / 40.20%** |
| `ns32` PR3 SEVEM | 19 (1) | $+0.85\sigma$ / 29.1% | **27 (9)** | **$+3.09\sigma$ / 0.82%** | 11.51% / **12.02%** | **10.95% / 16.95%** |
| **`ns32` PR4 NPIPE SEVEM** | **20 (2)** | $+2.25\sigma$ / 8.22% | **27 (9)** | **$+3.09\sigma$ / 0.82%** | **3.05% / 4.59%** | **10.95% / 16.95%** |

#### Smooth-Then-Degrade Mask-Order Ablation (`smooth_then_deg`, $t=0.9$)

| Scale & Map (`smooth_then_deg`) | $b_1(-3.0)$ ($b_{1,\rm int}$) | $z(-3.0)$ / exact $p_{\rm up}$ | $b_1(-2.5)$ ($b_{1,\rm int}$) | $z(-2.5)$ / exact $p_{\rm up}$ | $\chi^2_{b_1}$ $p_{\rm theo}$ / **$p_{\rm emp}$** | Single-Scale 14-Bin LEE ($\Lambda$CDM / `PhaseRand`) |
|---|---:|---:|---:|---:|---:|---:|
| **$N_{\rm side}=16$ ($\Lambda$CDM, floor `3`)** | `3.031 (0.031)` | skew $+7.02$ | `3.393 (0.393)` | skew $+1.98$ | — | — |
| `ns16` PR3 SMICA / noSZ / Cmdr / NILC | 4 (1) | $+5.02\sigma$ / **2.80%** | 5 (2) | $+2.37\sigma$ / **7.11%** | $1.7\text{--}7.4\times 10^{-6}$ / **0.56–0.77%** | **23.9–25.7% / 30.6%** |
| `ns16` PR3 SEVEM / PR4 NPIPE SEVEM | 3 (0) | $-0.16\sigma$ / 100% | 6 (3) | $+3.84\sigma$ / **1.43%** | $0.25\%$ / **3.66%** | **11.59% / 14.21%** |
| **$N_{\rm side}=32$ ($\Lambda$CDM, floor `16`)** | `16.397 (0.399)` | skew $+2.03$ | `19.115 (3.126)` | skew $+0.62$ | — | — |
| `ns32` PR3 SMICA / noSZ / Cmdr / SEVEM | 17 (1) | $+0.85\sigma$ / 29.2% | 24 (8) | $+2.57\sigma$ / **2.21%** | 27.2–30.0% / **26.2–28.7%** | **29.4–30.5% / 23.9–42.0%** |
| `ns32` PR3 NILC | 17 (1) | $+0.85\sigma$ / 29.2% | 23 (7) | $+2.04\sigma$ / **5.02%** | 54.09% / **50.48%** | **45.87% / 42.83%** |
| `ns32` PR4 NPIPE SEVEM | 18 (2) | $+2.25\sigma$ / 8.25% | 24 (8) | $+2.57\sigma$ / **2.21%** | 8.16% / **9.07%** | **29.35% / 23.91%** |

**Four quantitative findings at super-horizon scales:**
1. **Why `deg_then_smooth` and `smooth_then_deg` diverge at $N_{\rm side}=32$ (and why an excess remains on `deg_then_smooth`):** At $N_{\rm side}=16$ and $N_{\rm side}=64$, the two mask orders produce virtually identical significance (only shifting the deterministic floor by $+1$ and $+2$, respectively). At $N_{\rm side}=32$, although only **18 of 12,288 pixels ($0.15\%$)** differ and $b_{1,\rm int}(-2.5)$ is identical ($\Delta b_{1,\rm int}=0$) on **$96.84\%$ of $20{,}000$ paired $\Lambda$CDM skies** ($\mathrm{corr}=0.9955$, $\mathbb{P}(\Delta b_{1,\rm int}\ge +1)=1.53\%$), Planck happens to contain a cold trough right on the Galactic mask edge at **$(l=332^\circ, b=-13^\circ, z=-2.60$, distance to mask $1.8^\circ = 1\text{ pixel})$** that is masked in `smooth_then_deg` (`8` interior loops) but unmasked in `deg_then_smooth` (`9` interior loops). Combined with the $+2$ floor shift (`16 -> 18`), `PR3 SMICA` and `PR4 SEVEM` jump from `24` ($z=+2.57, p_{\rm up}=2.21\%$) to **`27` ($z=+3.09, p_{\rm up}=0.82\%$)**; an independent $20{,}000$-sky seed (`20262632`) confirms $\mu=21.121\pm 1.884$, **$z=+3.12$, $p_{\rm up}=0.69\%$** (combined $40{,}000$ skies: $p_{\rm up}=0.76\%$, matching a $\sim 2.4\sigma$ one-sided Gaussian-equivalent tail rather than $4\sigma$, yet still a real $\sim 3.1\sigma$ $z$-score excess). Moreover, a fine-threshold scan across $\nu \in [-2.70, -2.30]$ (`run_residual_diagnostics.py`, $N_{\rm sim}=5{,}000$) shows the full-sky `deg_then_smooth` loop excess is not isolated to $\nu=-2.50$: at $\nu=-2.60$, `SMICA`/`NILC`/`Commander` reach $b_1=27$ (`9+18`, $z=+4.25$, $p_{\rm up}=0.18\%$) and `PR4 SEVEM` reaches $b_1=28$ (`10+18`, $z=+4.87$, $p_{\rm up}=0.04\%$). Under `PhaseRand_PlanckCl` ($N=10{,}000$), `deg_then_smooth` yields $z=+2.84$, $p_{\rm up}=1.08\%$, $\chi^2_{b_1}$ $p_{\rm emp}=17.13\%$ (`SMICA`) / $7.51\%$ (`PR4 SEVEM`), and single-scale LEE $=16.95\%$.
2. **Discrete $z$-score & $\chi^2$ breakdown at $N_{\rm side}=16$:** At $N_{\rm side}=16, \nu=-3.0$, $97.2\%$ of $\Lambda$CDM skies have $b_{1,\rm int}=0$; a single cold spot yields $z=+4.94\text{--}5.02\sigma$ and $p_{\rm theo}(\chi^2_7)\approx 2\times 10^{-6}$ ($>2{,}000\times$ below exact $p_{\rm emp}=0.54\text{--}0.58\%$ and $>10{,}000\times$ below exact $p_{\rm up}=2.79\text{--}2.80\%$; consistent with the non-Gaussian discrete basis regime analyzed on unmasked fields by Chingangbam 2025, arXiv:2507.06255). Even so, the empirical $\chi^2_{b_1}$ $p_{\rm emp}=0.52\text{--}0.77\%$ for `SMICA`/`Commander`/`NILC` remains below $1\%$ at that single scale (though 14-bin LEE is $23.9\text{--}27.2\%$).
3. **Coupling to the known low-$\ell$ variance deficit:** Real Planck maps sit in the bottom $\sim 1\%$ of $\Lambda$CDM map RMS ($28.72\,\mu\mathrm{K}, p_{\rm low}=0.85\%$ at $N_{\rm side}=16$; $37.77\,\mu\mathrm{K}, p_{\rm low}=1.33\%$ at $N_{\rm side}=32$). Pure $\Lambda$CDM strongly anti-correlates map RMS with low-$\nu$ loop counts (`corr(rms, b1(-2.5)) = -0.340` and `corr(rms, b1(-2.0)) = -0.497` on both masks at $N_{\rm side}=32$). Conditioning pure $\Lambda$CDM on realizations within $\pm 8\%$ of the observed RMS shifts expected $b_1(-2.5)$ upward from `21.11 -> 22.25` (`N=2,375`) on `deg_then_smooth` (and `19.12 -> 20.25`, `N=2,366` on `smooth_then_deg`), increasing `SMICA`/`PR4 SEVEM` $p_{\rm up}(-2.5)$ **$3.6\times$** from **$0.82\%$ to $2.99\%$** on `deg_then_smooth` (`2.31%` on the independent 20k seed; `4.89%` for `rms <= obs`, `N=266`; `3.20%` for bottom-10% RMS) and **$3.2\times$** from $2.21\%$ to $7.14\%$ on `smooth_then_deg` (at $N_{\rm side}=16$: $7.14\%\to 15.91\%$ `deg_then_smooth`, $7.11\%\to 15.58\%$ `smooth_then_deg`).
4. **Cold Spot ablation ($N_{\rm sim}=3{,}000$ matched-mask sims at $N_{\rm side}=32$):** Masking a $R=10^\circ$ disc around $(l,b)=(209^\circ,-57^\circ)$ removes `SMICA`'s sole $\nu=-3.0$ interior loop on both masks and weakens $\nu=-2.5$ from $z=+3.16$ ($p_{\rm up}=0.43\%$) to **$z=+2.65$ ($p_{\rm up}=1.60\%$)** on `deg_then_smooth` (`R=15 deg`: $z=+2.61, p_{\rm up}=1.83\%$), while `PR4 SEVEM` retains 9 interior loops ($p_{\rm up}=0.70\%$ at $R=10^\circ$). On `smooth_then_deg`, `SMICA` weakens from $z=+2.59$ ($p_{\rm up}=2.00\%$) to $z=+2.08$ ($p_{\rm up}=4.83\%$).

### 3.2 Small-Scale Component Excess ($N_{\rm side}=64, 128$) & Joint 56-Bin Multi-Scale Look-Elsewhere
At $N_{\rm side}=64$ ($\mathrm{FWHM}=160'$, $N_{\rm sim}=5{,}000$), all seven maps are consistent with $\Lambda$CDM on both masks (`SMICA` `deg_then_smooth`: $b_1(-2.5)=106, z=+1.94, p_{\rm up}=3.60\%$, `scale_LEE = 30.54%` $\Lambda$CDM / `76.60%` `PhaseRand`; `PR4 SEVEM`: $b_1(-2.5)=102, z=+1.08$, `scale_LEE = 34.38%` $\Lambda$CDM / `83.35%` `PhaseRand`). At $N_{\rm side}=128$ ($\mathrm{FWHM}=80'$, $N_{\rm sim}=2{,}000$ $\Lambda$CDM, $1{,}000$ `PhaseRand_PlanckCl`), `deg_then_smooth` and `smooth_then_deg` agree to $\le 1$ component at $b_0(+0.5)$ across all maps, while **joint 56-bin multi-scale LEE** ($N_{\rm sim}=2{,}000$) is somewhat tighter on `deg_then_smooth` because of the $N_{\rm side}=32$ `b1(-2.5)=27` count:

| Map | $N_{\rm side}=128$ $b_0(+0.5)$ (`deg` / `sm`) | vs $\Lambda$CDM (`deg` / `sm`): $z$ (`scale_LEE`) | vs `PhaseRand_PlanckCl` (`deg` / `sm`): $z$ (**`scale_LEE`**) | **Joint 56-Bin LEE (`deg_then_smooth`)** | Joint 56-Bin LEE (`smooth_then_deg`) |
|---|---:|---:|---:|---:|---:|
| PR3 SMICA | 558 / 557 | $+2.92 / +2.90\sigma$ (1.15% / 1.15%) | $+2.26 / +2.25\sigma$ (**21.7% / 23.2%**) | **2.80%** (`ns128 b0(0.5)`) | 5.00% (`ns128 b0(0.5)`) |
| PR3 Commander | 553 / 553 | $+2.77 / +2.78\sigma$ (3.20% / 2.05%) | $+2.09 / +2.11\sigma$ (**29.0% / 27.6%**) | **13.35%** (`ns128 b0(0.5)`) | 10.45% (`ns128 b0(0.5)`) |
| **PR3 SMICA-noSZ** | **535 / 534** | $+2.21 / +2.19\sigma$ (8.70% / 9.60%) | **$+1.49 / +1.47\sigma$ (58.1% / 54.6%)** | **21.40%** (`ns32 b1(-2.5)`) | 34.65% (`ns128 b1(-2.0)`) |
| **PR3 NILC** | **533 / 533** | $+2.15 / +2.16\sigma$ (22.4% / 21.4%) | **$+1.42 / +1.44\sigma$ (75.5% / 75.8%)** | **48.40%** (`ns128 b1(-1.0)`) | 47.10% (`ns128 b1(-1.0)`) |
| **PR3 SEVEM** | **531 / 531** | $+2.08 / +2.09\sigma$ (23.9% / 23.9%) | **$+1.35 / +1.37\sigma$ (80.8% / 80.6%)** | **21.40%** (`ns32 b1(-2.5)`) | 41.40% (`ns16 b1(-2.0)`) |
| **PR4 NPIPE SEVEM** | **530 / 530** | $+2.05 / +2.06\sigma$ (8.10% / 11.35%) | **$+1.32 / +1.34\sigma$ (53.2% / 66.6%)** | **21.40%** (`ns32 b1(-2.5)`) | 41.40% (`ns16 b1(-2.0)`) |
| PR3 SEVEM 70 GHz* | 530 / 530 | $+2.05 / +2.06\sigma$ (25.2% / 25.5%) | $+1.32 / +1.34\sigma$ (75.5% / 75.8%) | **65.40%** (`ns32 b1(-2.5)`) | 70.40% (`ns128 b0(0.5)`) |

*\*Note: `SEVEM 70 GHz` has a wider native $14'$ beam (vs $5'$ for the six full component-separated maps), lowering its effective $\sigma_1/\sigma_0$ at $80'$ by $1.8\%$ (`59.08` vs `60.08–60.28`); primary comparisons rely on the six $5'$-native PR3/PR4 maps.*

Replacing $\Lambda$CDM $C_\ell$ with Gaussian random phases matching the observed Planck $C_\ell$ (`PhaseRand_PlanckCl`) raises expected $b_0(0.5)$ by $+26.9$ components and pushes single-scale LEE to $21.7\text{--}80.8\%$ across all maps; switching from `SMICA`/`Commander` to `SMICA-noSZ`, `NILC`, `PR3 SEVEM`, or `PR4 SEVEM` drops $b_0(0.5)$ by $23\text{--}28$ components and yields joint 56-bin LEE of $21.4\text{--}48.4\%$ (`deg_then_smooth`) / $34.7\text{--}47.1\%$ (`smooth_then_deg`), while `PR3 SMICA` itself retains a marginal $2.80\%$ (`deg_then_smooth`) / $5.00\%$ (`smooth_then_deg`) global 56-bin LEE against $\Lambda$CDM ($z=+2.26$ under `PhaseRand_PlanckCl`).

---

## 4. Analysis of the Pranav & Buchert (2025) Hemispherical Anomalies: What Decreases and What Remains

### 4.1 Southern $b_1(-2.5)$ at $N_{\rm side}=32$: Global-Normalization Amplification and the Remaining `PR3 NILC` Local Excess
Our paired local-vs-global simulations ($N_{\rm sim}=5{,}000$ at $N_{\rm side}=32$ on both `deg_then_smooth` and `smooth_then_deg`; $1{,}000$ at $N_{\rm side}=128$ on `smooth_then_deg`) separate a strong global-standardization effect from a genuine pipeline-specific local outlier in `PR3 NILC`:
- **Global-standardization amplification (`SMICA`, `SMICA-noSZ`, `Commander`, `PR3 SEVEM`, `PR4 SEVEM`):** Galactic North has $23.6\%$ lower RMS than South at $N_{\rm side}=32$ ($\sigma_N/\sigma_S = 0.764, p=2.56\%$) and $11.5\%$ lower at $N_{\rm side}=128$ ($\sigma_N/\sigma_S=0.885, p=4.30\%$). Dividing Southern pixels by the smaller global $\sigma_{\rm full}$ creates a strong anti-correlation `corr(sd_N/sd_S, S_glo b1(-2.5)) = -0.417` (`deg_then_smooth`) / `-0.415` (`smooth_then_deg`) at $N_{\rm side}=32$ (`-0.591` at $N_{\rm side}=128$), opposite in sign to `S_loc` (`+0.226 / +0.230`). On `SMICA`, `Commander`, `PR3 SEVEM`, and `PR4 SEVEM`, Southern $b_1(-2.5)$ is inflated from:
  - `smooth_then_deg` (`S_floor = 7`): **`S_loc = 12 (5+7), z = +2.54 (p_up = 2.74%)`** $\to$ **`S_glo = 15, z = +4.49 (p_up = 0.16%)`**; conditioning $\Lambda$CDM on $\sigma_N/\sigma_S \le 0.764$ ($N=128$) restores `S_glo` **$14.6\times$** to **$p_{\rm up} = 2.34\%$** ($6.98\%$ at $N_{\rm side}=128$).
  - `deg_then_smooth` (`S_floor = 8`): **`S_loc = 13 (5+8), z = +2.57 (p_up = 2.62%)`** (`SMICA-noSZ`: `S_loc = 12 (4+8), z = +1.82, p_up = 9.04%`) $\to$ **`S_glo = 17 (9+8), z = +5.20 (p_up = 0.10%)`**; conditioning $\Lambda$CDM on $\sigma_N/\sigma_S \le 0.764$ ($N=129$) shifts expected `S_glo` from `9.52 -> 10.82` and restores `S_glo` **$15.5\times$** to **$p_{\rm up} = 1.55\%$**.
- **Remaining excess — `PR3 NILC` local Southern loop count ($z = +4.03 / +4.07$):** In sharp contrast to the other four maps, **`PR3 NILC` already shows a $\sim 4\sigma$ Southern loop excess under *local* normalization on both masks**: **`S_loc = 14 (7+7), z = +4.03, p_up = 0.10%`** (`S_glo = 14, z = +3.80, p_up = 0.46%`) on `smooth_then_deg`, and **`S_loc = 15 (7+8), z = +4.07, p_up = 0.08%`** (`S_glo = 16 (8+8), z = +4.51, p_up = 0.16%`) on `deg_then_smooth`. Global normalization does NOT explain `PR3 NILC`'s Southern count. Persistence-level localization (`run_degfirst_mask_analysis.py`) identifies all 7 Southern interior loops in `NILC` vs 5 in `SMICA`/`Commander`/`SEVEM`: besides the Cold Spot `(l=209 deg, b=-56 deg, z=-2.85)` and `(340 deg, -21 deg, z=-2.59)`, the other five loops in `NILC`—`(325 deg, -17 deg, z=-2.59, 1.8 deg from mask)`, `(217 deg, -31 deg, z=-2.57)`, `(202 deg, -26 deg, z=-2.57, 1.8 deg from mask)`, `(198 deg, -25 deg, z=-2.52, 4.1 deg from mask)`, and `(347 deg, -22 deg, z=-2.51, 7.5 deg from mask)`—are all marginal threshold crossings at low Southern Galactic latitudes ($|b| = 17^\circ\text{--}31^\circ$) where $\sim 3\,\mu\mathrm{K}$ inter-pipeline differences (`dT = -3.00 uK` at `(325 deg, -17 deg)`, shifting `SMICA`'s `z = -2.485` to `NILC`'s `-2.589`) push multiple borderline basins across $-2.50$ simultaneously (`NILC` also has `N_loc b0` max $|z| = 3.90$ at $N_{\rm side}=32$). A fine-threshold scan of Southern `S_loc` across $\nu \in [-2.70, -2.30]$ (`run_residual_diagnostics.py`, `deg_then_smooth`, $N_{\rm sim}=5{,}000$) reveals further that `NILC` is not uniquely anomalous in isolation: all four primary pipelines exhibit a local Southern cold-basin cluster concentrated between $\nu=-2.50$ and $-2.30$, which `NILC` crosses slightly earlier at $\nu=-2.50$ (`15`, $z=+4.07, p=0.14\%$), while `Commander` and `PR4 SEVEM` jump to `15` ($z=+3.58, p=0.32\%$) by $\nu=-2.45$, and by $\nu=-2.30$ `SMICA` (`17`, $z=+3.59, p=0.30\%$), `Commander`/`NILC` (`16`, $z=+3.00, p=0.74\%$), and `PR4 SEVEM` (`18`, $z=+4.18, p=0.06\%$) all show strong local Southern loop excesses. Because our Gaussian null suite does not simulate component-separation residuals end-to-end, this Southern local loop excess (most visible in `PR3 NILC` at $\nu=-2.50$) remains open.

### 4.2 Northern Local $b_0(+0.5)$ at $N_{\rm side}=128$: Low-$\ell$ Northern Variance Deficit ($\ell\le 30$) and the Remaining `SMICA`/`Commander` Offset
Against isotropic $\Lambda$CDM at $N_{\rm side}=128$, all five primary maps reproduce Pranav & Buchert (2025)'s Northern $b_0(+0.5)$ excess (`SMICA`: $340, z=+4.35$; `Commander`: $341, z=+4.39$; `NILC`: $320, z=+3.47$; `PR3 SEVEM`: $323, z=+3.60$; `PR4 SEVEM`: $324, z=+3.65$). These counts are virtually invariant to mask preprocessing (`deg_then_smooth` gives `340`, `341`, `320`, `323`, `325`, and `SMICA-noSZ: 321` vs `322`). Zero-step-edge $C^2$ cosine distance apodization (`apo_deg=6.0`, validated on $N_{\rm ctrl}=60$ pure $\Lambda$CDM skies with $5'+80'$ beam) yields:

| Multipole Band / Spectral Quantity ($N_{\rm side}=128, \mathrm{FWHM}=80'$) | Galactic North (`SMICA` / `noSZ`) | Galactic South (`SMICA`) | Ratio $N/S$ | $N / \Lambda$CDM $C^2$ Control |
|---|---:|---:|---:|---:|
| $C^2$-Apodized Band Variance $\ell \in [2, 30]$ ($\mu\mathrm{K}^2$) | `1316.2` / `1321.3` | `1915.6` | **0.687** | **0.558** (`[2,10]: 0.383`, `[11,30]: 0.789`) |
| $C^2$-Apodized Band Variance $\ell \in [31, 60]$ ($\mu\mathrm{K}^2$) | `743.4` / `749.8` | `806.0` | 0.922 | **0.949** |
| $C^2$-Apodized Band Variance $\ell \in [61, 120]$ ($\mu\mathrm{K}^2$) | `721.7` / `724.7` | `752.6` | 0.959 | **0.978** |
| $C^2$-Apodized Band Variance $\ell \in [121, 200]$ ($\mu\mathrm{K}^2$) | `224.6` / `225.2` | `232.2` | 0.967 | **1.002** (`[121,180]: 1.004`) |
| $C^2$-Apodized Band Variance $\ell \in [201, 300]$ ($\mu\mathrm{K}^2$) | `11.89` / `11.93` | `12.23` | 0.972 | **0.989** |
| Exact Gradient RMS $\sigma_1 = \sqrt{\langle|\nabla T|^2\rangle}$ ($\mu\mathrm{K}\,\mathrm{rad}^{-1}$) | `3562.4` / `3569.5` | `3581.3` | **0.9947** | **0.5% North–South symmetric** |
| Map RMS $\sigma_0$ ($\mu\mathrm{K}$) | `55.65` / `55.79` | `62.90` | **0.8847** | Driven purely by $\ell\le 30$ deficit |
| GKF Spectral Ratio $\sigma_1/\sigma_0$ ($\Lambda$CDM $80'+5' = 55.63$) | **64.02** / **63.98** | **56.93** | **1.1244** | **$+32.4\%$ in $(\sigma_1/\sigma_0)_N^2$ vs $\Lambda$CDM** |

Testing two independent beam-consistent ($B_{80'}^2 B_{5'}^2$) Gaussian random-phase Northern $C_\ell^N$ ensembles ($N_{\rm sim}=1{,}000$ each)—**Model (A)** 5-band $C^2$ transfer-corrected (`b0(0.5) = 289.25 +/- 19.11`, `b0(1.0) = 338.01 +/- 24.51`) and **Model (B)** exact-matched 2-band $\ell\le 30$ deficit ($\alpha=0.5778$, `b0(0.5) = 286.53 +/- 23.06`, `b0(1.0) = 327.77 +/- 29.77`)—gives:

| Map ($N_{\rm side}=128$) | `N_loc b0(+0.5)` (`sm` / `deg`) & `b0(+1.0)` | `S_loc b0(+0.5)` | $z$ vs $\Lambda$CDM (`N=1,000`)* | **Model (A) 5-band $C_\ell^N$: $z$ ($p_{\rm up}$ / 7-bin LEE)** | **Model (B) 2-band $\ell\le 30$: $z$ ($p_{\rm up}$ / 7-bin LEE)** |
|---|---:|---:|---:|---:|---:|
| **PR3 SMICA** | **340 / 340** (`308`) | 216 | $+4.35\sigma$ | **$+2.66\sigma$ (0.70% / 7.70%)** | **$+2.32\sigma$ (0.90% / 8.20%)** |
| **PR3 Commander** | **341 / 341** (`301`) | 229 | $+4.39\sigma$ | **$+2.71\sigma$ (0.70% / 7.70%)** | **$+2.36\sigma$ (0.50% / 4.90%)** |
| PR3 SMICA-noSZ | 322 / 321 (`299`) | 216 | — | $+1.71\sigma$ (4.40% / **36.80%**) | $+1.54\sigma$ (5.50% / **42.70%**) |
| PR3 NILC | 320 / 320 (`313`) | 228 | $+3.47\sigma$ | $+1.61\sigma$ (5.40% / **44.80%**) | $+1.45\sigma$ (6.70% / **50.40%**) |
| PR3 SEVEM | 323 / 323 (`317`) | 213 | $+3.60\sigma$ | $+1.77\sigma$ (4.10% / **35.80%**) | $+1.58\sigma$ (5.20% / **41.40%**) |
| PR4 NPIPE SEVEM | 324 / 325 (`313`) | 214 | $+3.65\sigma$ | $+1.82\sigma$ (4.10% / **35.80%**) | $+1.63\sigma$ (4.90% / **39.50%**) |
| PR3 SEVEM 70 GHz | 318 / 317 (`290`) | 218 | — | $+1.50\sigma$ (6.30% / **23.00%**) | $+1.37\sigma$ (8.40% / **60.30%**) |

*\*Note: `hemisphere_normalization_test` in `run_analysis.py` evaluated the five primary maps against $\Lambda$CDM ($\mu=240.88,\ \sigma=22.80$); `run_north_spectral_test.py` evaluated all seven maps against Models (A) and (B).*

**What this establishes and what remains:** The Northern $\ell \le 30$ power deficit shifts expected `N_loc b0(+0.5)` by $+46$ to $+48$ components (capturing $\sim 60\%$ of the excess above $\Lambda$CDM) and reduces `SMICA-noSZ`, `NILC`, `PR3 SEVEM`, and `PR4 SEVEM` to mild $1.45\text{--}1.82\sigma$ single-bin ($p_{\rm up}=4.1\text{--}6.7\%$) and $35.8\text{--}50.4\%$ 7-bin LEE. However, **`PR3 SMICA` ($z=+2.32\text{--}2.66$, $p_{\rm up}=0.70\text{--}0.90\%$, 7-bin LEE $7.7\text{--}8.2\%$) and `PR3 Commander` ($z=+2.36\text{--}2.71$, $p_{\rm up}=0.50\text{--}0.70\%$, 7-bin LEE $4.9\text{--}7.7\%$) retain a $+18$ to $+19$ component residual above `SMICA-noSZ`**. Because `SMICA - SMICA-noSZ = +18` occurs strictly in the North (`S_loc`: `216` vs `216`), component-separation/tSZ foreground differences are the leading empirical candidate, yet without end-to-end foreground/tSZ-masked simulations this $\sim 2.3\text{--}2.7\sigma$ Northern excess in `SMICA` and `Commander` remains only partially explained.

---

## 5. Instrumental Noise and Inter-Pipeline Foreground Systematics

1. **Real Planck half-mission noise injection** (`0.5*(HM1 - HM2)` added with random $\pm$ sign to paired $\Lambda$CDM skies):
   - $N_{\rm side}=32$ ($N=500$ pairs): noise RMS $= 0.359\,\mu\mathrm{K}$ ($N/S = 9.51\times 10^{-3}$), leaving **$90.6\%$ of skies identically unchanged** at $b_1(-2.5)$ ($\text{mean }|\Delta b_1| = 0.098$, $\text{mean }\Delta b_1 = -0.026$).
   - $N_{\rm side}=128$ ($N=200$ pairs): noise RMS $= 0.837\,\mu\mathrm{K}$ ($N/S = 1.41\times 10^{-2}$), perturbing counts symmetrically with **zero upward bias** ($\text{mean }|\Delta b_0(0.5)| = 4.155$, $\text{mean }\Delta b_0(0.5) = -0.265$; $\text{mean }|\Delta b_1(-2.5)| = 1.565$, $\text{mean }\Delta b_1(-2.5) = +0.015$).
2. **Inter-pipeline differences and paired `(SMICA - SMICA-noSZ)` injection test at $N_{\rm side}=128$**: On the unmasked common sky, inter-method RMS differences are $2.5\text{--}5.4\times$ larger than HM noise (`SMICA - Commander = 2.06 uK`, `SMICA - SMICA-noSZ = 2.47 uK`, `SMICA - NILC = 3.40 uK`, `SMICA - PR3/PR4 SEVEM = 4.48 uK`). However, a direct paired injection of the actual difference map $\pm(\mathrm{SMICA} - \mathrm{SMICA\text{-}noSZ})$ (`std = 2.32 uK` North, `skew = -0.23`, `kurt = +0.72`) into $N=200$ uncorrelated Northern $C_\ell^N$ Gaussian skies (`run_residual_diagnostics.py`) yields zero upward bias (`+diff`: mean $\Delta b_0(0.5) = +0.12$, $\sigma = 6.32$; combined $\pm$: mean $|\Delta b_0| = 5.25$, $\sigma = 6.58$, $0/200$ reaching $+18$, max $+17$). Thus the observed $+18$ North-only jump (`SMICA` `340` vs `SMICA-noSZ` `322`) corresponds to $\sim 2.73\sigma$ of uncorrelated perturbation scatter, reinforcing that end-to-end foreground/tSZ-cluster-correlated modeling—not merely uncorrelated residual RMS—is required to test its origin.

---

## 6. Convergence Tables (Operating Point + One Step Beyond)

### 6.1 $N_{\rm side}=32$ ($\mathrm{FWHM}=320'$) $\Lambda$CDM Convergence — Primary `deg_then_smooth` Mask (`b1(-2.5)=27`)
| $N_{\rm sim}$ | $\mu[b_1(-2.5)]$ | $\sigma[b_1(-2.5)]$ | SMICA $z(-2.5)$ | SMICA $p_{\rm up}(-2.5)$ | SMICA $\chi^2_{b_1}$ $p_{\rm emp}$ | PR4 SEVEM $\chi^2_{b_1}$ $p_{\rm emp}$ |
|---:|---:|---:|---:|---:|---:|---:|
| 300 | 21.063 | 1.956 | $+3.035$ | 0.0000 | 0.1167 | 0.0433 |
| 600 | 21.033 | 1.893 | $+3.153$ | 0.0033 | 0.1033 | 0.0367 |
| 2,000 | 21.110 | 1.937 | $+3.041$ | 0.0065 | 0.1195 | 0.0430 |
| 5,000 | 21.105 | 1.924 | $+3.064$ | 0.0090 | 0.1160 | 0.0494 |
| **10,000 (Op)** | **21.095** | **1.913** | **$+3.087$** | **0.0080** | **0.1115** | **0.0475** |
| **20,000 (+1)** | **21.114** | **1.904** | **$+3.092$** | **0.0082** | **0.1109** | **0.0459** |
| *Indep 20,000* | *21.121* | *1.884* | *$+3.121$* | *0.0069* | — | — |

### 6.2 $N_{\rm side}=32$ ($\mathrm{FWHM}=320'$) $\Lambda$CDM Convergence — `smooth_then_deg` Ablation (`b1(-2.5)=24`)
| $N_{\rm sim}$ | $\mu[b_1(-2.5)]$ | $\sigma[b_1(-2.5)]$ | SMICA $z(-2.5)$ | SMICA $p_{\rm up}(-2.5)$ | SMICA $z(-3.0)$ | SMICA $p_{\rm up}(-3.0)$ | $\chi^2_{b_1}$ $p_{\rm theo}$ | $\chi^2_{b_1}$ $p_{\rm emp}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 300 | 19.050 | 1.931 | $+2.564$ | 0.0133 | $+0.745$ | 0.3100 | 0.3005 | 0.2867 |
| 600 | 19.025 | 1.884 | $+2.640$ | 0.0133 | $+0.811$ | 0.2900 | 0.2704 | 0.2633 |
| 2,000 | 19.115 | 1.942 | $+2.516$ | 0.0240 | $+0.853$ | 0.2955 | 0.2876 | 0.2785 |
| 5,000 | 19.109 | 1.927 | $+2.538$ | 0.0244 | $+0.842$ | 0.2864 | 0.2824 | 0.2694 |
| **10,000 (Op)** | **19.097** | **1.913** | **$+2.563$** | **0.0230** | **$+0.834$** | **0.2927** | **0.2762** | **0.2635** |
| **20,000 (+1)** | **19.115** | **1.904** | **$+2.565$** | **0.0221** | **$+0.846$** | **0.2922** | **0.2718** | **0.2617** |

### 6.3 $N_{\rm side}=16$ ($\mathrm{FWHM}=640'$) $\Lambda$CDM Convergence (`smooth_then_deg`, Operating Point $10{,}000$, Verified at $20{,}000$)
| $N_{\rm sim}$ | $\mu[b_1(-2.5)]$ | $\sigma[b_1(-2.5)]$ | SMICA $z(-2.5)$ | SMICA $p_{\rm up}(-2.5)$ | SMICA $z(-3.0)$ | SMICA $p_{\rm up}(-3.0)$ | $\chi^2_{b_1}$ $p_{\rm theo}$ | $\chi^2_{b_1}$ $p_{\rm emp}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 300 | 3.387 | 0.635 | $+2.539$ | 0.0633 | $+3.560$ | 0.0533 | $7.47\times 10^{-4}$ | 0.0067 |
| 600 | 3.398 | 0.673 | $+2.380$ | 0.0700 | $+4.215$ | 0.0433 | $3.86\times 10^{-5}$ | 0.0100 |
| 2,000 | 3.404 | 0.681 | $+2.345$ | 0.0755 | $+4.749$ | 0.0320 | $1.24\times 10^{-5}$ | 0.0080 |
| 5,000 | 3.393 | 0.677 | $+2.375$ | 0.0702 | $+5.020$ | 0.0298 | $2.43\times 10^{-6}$ | 0.0050 |
| **10,000 (Op)** | **3.391** | **0.681** | **$+2.363$** | **0.0709** | **$+5.192$** | **0.0277** | **$1.15\times 10^{-6}$** | **0.0052** |
| **20,000 (+1)** | **3.393** | **0.678** | **$+2.369$** | **0.0711** | **$+5.018$** | **0.0280** | **$2.14\times 10^{-6}$** | **0.0058** |

### 6.4 Beam-Consistent Northern $C_\ell^N$ Convergence at $N_{\rm side}=128$ (Operating Point $500$, Verified at $1{,}000$)
| Model & $N_{\rm sim}$ | $\mu[b_{0,N}(+0.5)]$ | $\sigma[b_{0,N}(+0.5)]$ | SMICA $z$ (`7-bin LEE`) | `SMICA-noSZ` $z$ (`7-bin LEE`) | `PR4 SEVEM` $z$ (`7-bin LEE`) |
|---|---:|---:|---:|---:|---:|
| (A) 5-band $N=125$ | 287.91 | 20.37 | $+2.56$ (0.000) | $+1.67$ (0.424) | $+1.77$ (0.424) |
| (A) 5-band $N=250$ | 290.17 | 20.49 | $+2.43$ (0.000) | $+1.55$ (0.428) | $+1.65$ (0.448) |
| **(A) 5-band $N=500$ (Op)** | **288.81** | **19.18** | **$+2.67$ (0.020)** | **$+1.73$ (0.404)** | **$+1.84$ (0.394)** |
| **(A) 5-band $N=1{,}000$ (+1)** | **289.25** | **19.11** | **$+2.66$ (0.077)** | **$+1.71$ (0.368)** | **$+1.82$ (0.358)** |
| (B) 2-band $N=125$ | 285.63 | 22.72 | $+2.39$ (0.152) | $+1.60$ (0.432) | $+1.69$ (0.432) |
| (B) 2-band $N=250$ | 287.12 | 21.32 | $+2.48$ (0.080) | $+1.64$ (0.392) | $+1.73$ (0.392) |
| **(B) 2-band $N=500$ (Op)** | **287.08** | **21.71** | **$+2.44$ (0.060)** | **$+1.61$ (0.370)** | **$+1.70$ (0.370)** |
| **(B) 2-band $N=1{,}000$ (+1)** | **286.53** | **23.06** | **$+2.32$ (0.082)** | **$+1.54$ (0.427)** | **$+1.63$ (0.395)** |

Note the small-ensemble bias at $N_{\rm sim}=300\text{--}600$: on `deg_then_smooth` at $N_{\rm side}=32$, `p_up(-2.5)` is `0.00%` at $N=300$ and `0.33%` at $N=600$ vs the converged $0.76\text{--}0.82\%$ ($N=20{,}000\text{--}40{,}000$).

---

## 7. Scope, Caveats, and Remaining Open Excesses

- **Scope:** Relative persistent-homology Betti curves $b_0(\nu), b_1(\nu)$ and Euler characteristic $\chi(\nu)$ of Planck PR3 and PR4 (NPIPE) **CMB temperature ($T$) excursion sets** at $N_{\rm side}\in\{16,32,64,128\}$ ($\mathrm{FWHM}\in\{640',320',160',80'\}$) on the Planck PR3 common temperature mask, tested against isotropic Gaussian $\Lambda$CDM and Gaussian random-phase 2-point-matched ensembles.
- **Residual excesses that remain open after these tests:**
  1. **$N_{\rm side}=32, \nu=-2.5$ loop excess on Pranav (2022, App. A.2)'s `deg_then_smooth` mask:** Observed $b_1(-2.5)=27$ (`9+18`) across `PR3 SMICA`, `SMICA-noSZ`, `Commander`, `PR3 SEVEM`, and `PR4 SEVEM` gives $z=+3.09\text{--}3.12$, exact $p_{\rm up}=0.69\text{--}0.82\%$ ($0.76\%$ combined over $40{,}000$ skies), reducing to $2.31\text{--}2.99\%$ when conditioned on the observed low map RMS ($4.89\%$ for $\sigma\le\sigma_{\rm obs}$) and $1.08\%$ under `PhaseRand_PlanckCl` (`PR4 SEVEM` $\chi^2_{b_1}$ $p_{\rm emp}=4.59\%$; `SMICA` $11.09\%$). While strongly sensitive to a single Galactic-mask-edge trough at $(l=332^\circ, b=-13^\circ)$ (`smooth_then_deg` gives $b_1=24$, $p_{\rm up}=2.21\%$, $7.14\%$ low-RMS conditioned), a $\sim 3.1\sigma$ ($p_{\rm up}\approx 0.76\text{--}0.82\%$) loop excess remains on the degrade-then-smooth convention.
  2. **`PR3 NILC` local Southern-hemisphere loop count at $N_{\rm side}=32, \nu=-2.5$:** `S_loc = 14` ($z=+4.03$, $p_{\rm up}=0.10\%$) on `smooth_then_deg` and `S_loc = 15` ($z=+4.07$, $p_{\rm up}=0.08\%$) on `deg_then_smooth` (unaffected by global-vs-local normalization). Although the extra loops sit at marginal thresholds ($z=-2.51$ to $-2.59$) near low-latitude Galactic boundaries ($|b|=17^\circ\text{--}31^\circ$), end-to-end NILC foreground simulations are needed to test whether component-separation residuals explain them.
  3. **`PR3 SMICA` and `PR3 Commander` Northern $b_0(+0.5)$ residual at $N_{\rm side}=128$:** Against beam-consistent Northern $C_\ell^N$ Gaussian nulls, `SMICA` (`340`) retains $z=+2.32\text{--}2.66$ ($p_{\rm up}=0.70\text{--}0.90\%$, 7-bin LEE $7.7\text{--}8.2\%$) and `Commander` (`341`) retains $z=+2.36\text{--}2.71$ ($p_{\rm up}=0.50\text{--}0.70\%$, 7-bin LEE $4.9\text{--}7.7\%$), and full-sky `SMICA` retains $z=+2.25\text{--}2.26$ under `PhaseRand_PlanckCl` (joint 56-bin $\Lambda$CDM LEE $2.80\%$ `deg_then_smooth` / $5.00\%$ `smooth_then_deg`). The $+18$ North-only `SMICA - SMICA-noSZ` split empirically implicates tSZ/foreground residuals, but end-to-end foreground/tSZ-cluster-masked simulations are still needed.
  4. **Single-scale $N_{\rm side}=16$ $\chi^2_{b_1}$ empirical tail:** Empirical $p_{\rm emp}=0.52\text{--}0.77\%$ for `SMICA`/`Commander`/`NILC` (driven by one cold-spot loop at $\nu=-3.0$, though single-bin $p_{\rm up}=2.79\text{--}2.80\%$ and 14-bin LEE $23.9\text{--}27.2\%$).
  5. **Origin of the underlying $\ell\le 30$ 2-point variance deficits:** Conditioning on the observed low full-sky RMS ($p_{\rm low}=1.33\%$ at $N_{\rm side}=32$) and hemispherical variance asymmetry ($\sigma_N/\sigma_S=0.764, p=2.56\%$; Northern $\ell\le 30$ power ratio $0.558$ vs $\Lambda$CDM) reduces topological excesses substantially, but the physical origin of those large-angle 2-point deficits remains cosmic-variance-limited in temperature alone.
- **Methodological caveats:**
  1. Our null ensembles use pure isotropic Gaussian CMB realizations (plus paired real HM noise injections and 7-map PR3/PR4 inter-pipeline comparisons) rather than end-to-end FFP10/NPIPE component-separated foreground+noise Monte Carlos.
  2. In `run_analysis.py` and `run_degfirst_mask_analysis.py`, omitting the native $5'$ Planck beam shifts $N_{\rm side}=128$ $\sigma_1/\sigma_0$ by $-0.23\%$ (included explicitly in `run_north_spectral_test.py`); the PR3 common-mask RMS ($59.34\,\mu\mathrm{K}$) is $3.2\%$ lower than `planck_tt_full.txt` ($61.30\,\mu\mathrm{K}$).
  3. PR4 coverage uses the publicly distributed `PR4 NPIPE SEVEM` map; full multi-pipeline PR4 and large-scale $E$-mode polarization (e.g., LiteBIRD) tests remain open (complementing Aurich & Steiner 2024, arXiv:2403.09221, and Chingangbam 2025, arXiv:2507.06255).

---

## References

- Aurich, R., & Steiner, F. (2024), *Universe* 10, 190, [arXiv:2403.09221](https://arxiv.org/abs/2403.09221).
- Chingangbam, P. (2025), [arXiv:2507.06255](https://arxiv.org/abs/2507.06255).
- Planck Collaboration (2020), *A&A* 641, A4 (Component Separation) & A7 (Isotropy and Statistics), [arXiv:1906.02552](https://arxiv.org/abs/1906.02552).
- Pranav, P., Adler, R. J., Buchert, T., Edelsbrunner, H., Jones, B. J. T., Schwartzman, A., Wagner, H., & van de Weygaert, R. (2019), *A&A* 627, A163, [arXiv:1812.07678](https://arxiv.org/abs/1812.07678).
- Pranav, P. (2021), [arXiv:2101.02237](https://arxiv.org/abs/2101.02237); Pranav, P. (2022), *A&A* 659, A115, [arXiv:2111.15427](https://arxiv.org/abs/2111.15427).
- Pranav, P., & Buchert, T. (2025), *A&A* 695, A35, [arXiv:2308.10738](https://arxiv.org/abs/2308.10738).
