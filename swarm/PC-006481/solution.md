# PC-006481: Origin of Flux-Dependent Source-Count Overdispersion in CatWISE2020

## 1. Executive Summary & Main Quantitative Conclusions

We construct and validate a complete, end-to-end physical and observational forward model of the CatWISE2020 mid-infrared quasar sample ($N = 1{,}589{,}171$ sources at $9.0 < W1_0 < 16.5$, $W1_0 - W2_0 \ge 0.80$, `w1cov >= 80`, $|b_{\rm pix}| > 30.5^\circ$ inside the Secrest et al. 2022 mask, matching the official `catwise_S22.npy` map pixel-by-pixel at $r = 0.99902$, $\mathrm{RMS} = 0.42$ counts/pixel, and reproducing von Hausegger et al. 2025/2026's Model (ii) `DY_ecl` fit to four digits: $\hat{b} = 0.12000$ vs. $0.11991$, $F_{\rm Pear} = 1.29133$ vs. $1.29107$, $\Delta\log_{10}\mathcal{L}_{\rm GenPo} = 183.88$ vs. $183.57$, and $189.77$ on the full $24{,}307$-pixel S22 mask vs. Table 3's $190.38$). Combining the full IRSA CatWISE2020 catalog ($2{,}218{,}770$ rows), a $2{,}586{,}832$-row deep ecliptic-pole CatWISE parent sample (`w1cov > 600`, $N = 394{,}907$ clean sources), SFD98 dust with Wang & Chen (2019) mid-IR extinction, and $121{,}149$ cross-matched SDSS/BOSS/eBOSS DR16Q spectroscopic redshifts, we quantitatively decompose the $N_{\rm side} = 64$ residual overdispersion $F(W1_{\max}) - 1$ across all nine flux cuts $W1_{\max} \in [15.0, 16.5]$ and five angular resolutions $N_{\rm side} \in \{16, 32, 64, 128, 256\}$.

Our five main findings directly answer what is open:

1. **Exact variance budget at $N_{\rm side}=64$ ($W1 < 16.5$, $\bar{N}=66.74$, $F - 1 = 0.2913$, $\hat{b} = 0.1200$, $\hat{p}_{\rm NB} = 0.7744$):**
   Our forward model predicts $F_{\rm mod} - 1 = 0.3044 \pm 0.0121$ ($\hat{b}_{\rm mod} = 0.1244 \pm 0.0041$, $1.1\sigma$ from observed; integer-count 1-point EDF $\chi^2/\mathrm{dof} = 51.0/50 = 1.02$ vs. pure Poisson $793.1/50 = 15.86$, $\mathrm{KS} = 0.00294$ vs. $0.03423$), decomposed into four distinct physical and observational mechanisms:
   - **(a) Nonlinear $\Lambda$CDM quasar clustering (~$80\%$ of model / $83.4\%$ of observed $F-1$; $\Delta F_{\rm clus} = 0.2430$):** Smoothly evolving nonlinear Halofit $\Lambda$CDM angular clustering ($b_g = 2.616 \pm 0.054$ at $W1<16.4$ down to $2.139 \pm 0.194$ at $W1<15.0$, fitted at $N_{\rm side}=512$ with $\chi^2/\mathrm{dof} = 9.9\text{–}18.4/19$, converged to $\le 0.25\%$ at $N_{\rm side}=1024$). Four independent tests prove the bulk of $F - 1$ is isotropic cosmic structure rather than survey artifacts: (i) ecliptic $(|m|/\ell)$ harmonics at $\ell \in [40, 180]$ are isotropic to $0.7\text{–}4.4\%$; (ii) outlier-immune bulk estimators match the full variance identically ($F_{\rm MAD} = 1.2963$, $F_{\rm IQR} = 1.2984$, $F_{\rm P90-P10} = 1.2855$ vs. full $1.2913$); (iii) $F$ is *highest* at the cleanest Galactic poles ($|b|>60^\circ$: $F=1.31\text{–}1.36$; $E(B-V)<0.02$: $F=1.307$) and lowest near the Galactic plane ($30^\circ<|b|<40^\circ$: $F=1.238$); and (iv) the same clustering spectrum predicts the multi-resolution scaling of $F$ across a $256\times$ range in pixel area ($N_{\rm side}=16$: obs $1.711$ vs. model $1.735\pm0.065$; $N_{\rm side}=32$: $1.471$ vs. $1.506\pm0.021$; $N_{\rm side}=64$: $1.291$ vs. $1.302\pm0.010$; $N_{\rm side}=128$: $1.164$ vs. $1.161\pm0.005$; $N_{\rm side}=256$: $1.083$ vs. $1.077\pm0.002$).
   - **(b) Faint blue-edge ($16.4 \le W1 < 16.5$, $W1 - W2 \in [0.80, 0.90)$) low-$z$ galaxy / color-boundary clustering excess ($10.5\%$ of observed $F-1$; $\Delta F_{\rm blue} = 0.0306$):** Accounts for the sharp jump in fractional excess variance $\sigma^2_{\rm ex} \equiv (F-1)/\bar{N}$ from $3.887\times 10^{-3}$ ($W1<16.4$) to $4.365\times 10^{-3}$ ($W1<16.5$, $\Delta\sigma^2 = +0.478\times 10^{-3}$, $\bar{N}\Delta\sigma^2 = +0.0319$), and the jump in effective $b_g$ from $2.616$ to $2.775$. Two independent diagnostics establish its origin: (i) tightening the color cut from $W1-W2 \ge 0.80$ to $\ge 1.00$ completely eliminates the $16.4 \to 16.5$ jump ($\Delta\sigma^2 = -0.068\times 10^{-3}$), dropping the faint $[16.4, 16.5)$ slice's $\sigma^2_{\rm ex}$ from $6.776\times 10^{-3}$ to $2.625\times 10^{-3}$ (and $1.335\times 10^{-3}$ at $\ge 1.15$) in lockstep with $\mathcal{Y}_{\rm ecl}$ ($0.177 \to 0.044 \to -0.007$); (ii) cross-matching $16.3 \le W1 < 16.5$ to SDSS/BOSS/eBOSS shows the QSO match rate drops $4\times$ ($18.0\% \to 4.5\%$) and the $z<0.8$ fraction jumps $15\times$ ($0.8\% \to 12.1\%$) between $W1-W2 \ge 1.05$ and $[0.80, 0.86)$, confirming substantial low-$z$ non-QSO galaxy entry right at the $W1-W2=0.80$ wall.
   - **(c) Sub-pixel passively deblended & artifact close pairs ($8.6\%$ of observed $F-1$ at $W1<16.5$, rising to $25.2\%$ at $W1<15.0$; $\Delta F_{\rm sub} = \kappa_{\rm sub} = \Delta N_\ell / N_\ell = 0.0249$ at $16.5$):** High-$\ell$ pseudo-$C_\ell$ fitting ($\hat{C}_\ell - N_\ell = b_g^2 C_\ell^{\rm NL} W_\ell^2 + \Delta N_\ell$ with unsmoothed white floor $\Delta N_\ell$) yields $\Delta N_\ell = (9.54 \pm 1.04) \times 10^{-8}$ ($2.49\%$ of $N_\ell$ at $N_{\rm side}=512$; $1.015 \times 10^{-7} = 2.65\%$ at $N_{\rm side}=1024$), closely matching von Hausegger et al.'s $\Delta N_\ell = 1.29\times 10^{-7}$ ($3.3\%$). Direct KD-tree pair anatomy in clean $|b|>55^\circ$ sky shows sharp small-scale excess $w(0''\text{–}6'') = +5.7\text{ to }+6.7$, with $98.3\%$ of $<6''$ pairs having *both* components passively deblended (`nb > 1`, vs. $22.4\%$ baseline) and $49.3\%$ flagged (`cc_flags != '0000'`, vs. $8.4\%$ baseline), while $6''\text{–}15''$ pairs are $19\times$ enriched in `ab_flags != '00'` ($18.3\%$ vs. $0.95\%$) and $7\times$ enriched in `cc_flags != '0000'` ($58.6\%$).
   - **(d) Spatially varying photometric error / 2D WISE scanning-law Eddington bias ($0.05\%$ at $\eta_{\rm extra}=0$; $2.01\%$ at $\eta_{\rm best} = 3.754$; $\Delta F_{\rm Edd,res} = 0.00014 \text{–} 0.00587$):** Forward-modeling 2D $(W1, W2)$ photometric scattering from our deep ecliptic-pole parent sample (`w1cov > 600`, subtracting the consistent deep-parent variance $(1+\eta_{\rm extra})/\mathrm{cov}_{\rm deep}$) through the real pixelwise `w1cov` map independently reproduces Oayda & Lewis (2026, arXiv:2602.05070): catalog formal errors ($\eta_{\rm extra}=0$) generate only $\mathcal{Y}_{\rm ecl}^{\rm Edd}(16.5) = 0.0129$ ($15\%$ of observed $0.0836$), whereas inflating error variance by $\eta_{\rm best} = 3.754$ ($\sigma_{\rm eff} = 2.18\,\sigma_{\rm cat}$, within $0.7\sigma$ of Oayda+26's $\eta_{\rm extra} = 3.99^{+0.34}_{-0.35}$) reproduces the entire observed $\mathcal{Y}_{\rm ecl}(W1_{\max})$ curve ($0.0838$ at $16.5$, $0.0648$ at $16.4$, $0.0347$ at $16.2$, $0.0214$ at $16.0$, $0.0163$ at $15.8$). Crucially, however, **$81.6\%$ of the sky variance of $1/\sqrt{\text{w1cov}}$ is already absorbed by the linear $|\beta_{\rm ecl}|$ template in `DY_ecl`**, leaving a residual non-linear/azimuthal Eddington variance of only $\sigma^2_{\rm Edd,res} = 8.79 \times 10^{-5}$ ($\Delta F_{\rm Edd,res} = 0.00587$, **$2.01\%$** of $F-1$ at $W1<16.5$, plunging to $0.12\%$ at $W1<16.0$ and $0.01\%$ at $W1<15.0$). Similarly, regressing against all 38 disjoint global/pixel systematics templates (`nonlin |beta_ecl|`, `w1cov`, `w1sig/w2sig`, Galactic dust/$|b|$, `w1conf/nb/ab/cc`, ecliptic longitude stripes $m=1\text{–}12$) explains only $2.82\%$ (dof-adjusted; $3.44\%$ raw) of $F-1$.

2. **Resolution of the flux-cut puzzle (why $b(W1_{\max})$ declines $5.3\times$ from $W1<16.5$ to $W1<15.0$):**
   Contrary to the hypothesis that brighter cuts suppress a flux-dependent systematic causing overdispersion, **the primary driver of the decline in $b(W1_{\max})$ ($0.1200 \to 0.0228$) and $F - 1$ ($0.2913 \to 0.0471$) is shot-noise dilution via the $8.7\times$ drop in mean counts per pixel $\bar{N}_{64}$ ($66.74 \to 7.65$)** in $F - 1 = \kappa_{\rm sub} + \bar{N}\,\sigma^2_{\rm clus}(W1_{\max})$. Remarkably, the underlying fractional clustering variance $\sigma^2_{\rm ex} = (F-1)/\bar{N}$ does **not** fall from $W1<16.4$ to $W1<15.0$ — it **rises by $+58\%$** (from $3.887 \times 10^{-3}$ to $6.157 \times 10^{-3}$) because brighter $W1$ cuts probe lower redshift (measured directly on $121{,}149$ matched CatWISE$\times$SDSS quasars: $z_{\rm med}$ shifts from $1.312$ at $W1<16.5$ to $0.918$ at $W1<15.0$, while the $z<0.8$ fraction triples from $11.1\%$ to $37.3\%$), shortening the Limber projection kernel. Because $\bar{N}$ drops $8.7\times$ while $\sigma^2_{\rm clus}$ rises $1.5\times$, the product $\bar{N}\sigma^2_{\rm clus}$ plunges $5.7\times$ while the sub-pixel floor $\kappa_{\rm sub} \approx 0.008\text{–}0.025$ declines much more slowly (rising from $8.6\%$ to $25.2\%$ of $F-1$). Across all nine $W1$ cuts, our unified forward model reproduces $F$, $b_{\rm GenPo}$, $\Delta\log_{10}\mathcal{L}$, skewness, kurtosis, and the full integer-count 1-point EDF ($\chi^2_{\rm red} = 0.77\text{–}1.64$ vs. pure Poisson $2.97\text{–}15.86$).

---

## 2. Data, Scope, Masks, and Reproducibility

- **Catalogs & masks (exact public provenance):**
  - **IRSA CatWISE2020 main catalog** (`.tmp/PC-006481/catwise_main.fits`, $N = 2{,}218{,}770$ rows): Downloaded via NASA/IPAC IRSA TAP async from `catwise_2020` (`|glat| > 29.5`, `9.0 < w1mpro < 16.58`, `w1mpro - w2mpro >= 0.76`, `w1cov >= 80`, `w1sigmpro > 0`, `w2sigmpro > 0`), dereddened with SFD98 all-sky $E(B-V)$ (`.tmp/lambda_sfd_ebv.fits`, $N_{\rm side}=512$ NESTED Galactic) using Wang & Chen (2019) mid-IR extinction coefficients ($A_{W1} = 0.039 \times 3.1 E(B-V) = 0.1209 E(B-V)$, $A_{W2} = 0.026 \times 3.1 E(B-V) = 0.0806 E(B-V)$).
  - **IRSA CatWISE2020 deep ecliptic-pole parent catalog** (`.tmp/PC-006481/catwise_deep.fits`, $N = 2{,}586{,}832$ rows; `|elat| > 78`, `|glat| > 25`, `9.0 < w1mpro < 17.5`, `w1mpro - w2mpro >= 0.30`, `w1cov >= 400`), filtered to ultra-deep `w1cov > 600`, $|b|>28^\circ$, $9 < W1_0 < 17.2$, $W1_0 - W2_0 > 0.35$ ($N = 394{,}907$, median `w1cov = 968.4`).
  - **Official Secrest et al. (2022) & (2021) masks and map** (`.tmp/PC-006481/S22_CatWISE_Mask_nside64.npy`, `S21_CatWISE_Mask_nside64.npy`, `catwise_S22.npy` from public `github.com/o-oayda/catsim`, master branch). Note that `catwise_S22.npy` is stored in NESTED Galactic order while the binary masks are RING Galactic (`24,307` unmasked pixels in `S22`). To guarantee zero boundary clipping against our `|glat| > 29.5` IRSA download (the `|b|=30.00` pixel ring has corner minimum $|b|=29.31^\circ$), our fiducial analysis mask is `S22` intersected with $|b_{\rm pix}| > 30.5^\circ$ (`23,810` pixels, $f_{\rm sky} = 0.4844$, corner min $|b| = 29.81^\circ$, $N = 1{,}589{,}171$ at $W1_0 < 16.5$).
  - **SDSS/BOSS/eBOSS DR16 confirmed QSOs** (`.tmp/PC-006490/eBOSS_QSO_full_ALLdata-vDR16.fits`, `IMATCH in {1,2}`, $0.01 < z < 6.0$, $N = 454{,}310$), yielding $121{,}149$ cross-matches within $3''$ for empirical $n(z \mid W1_{\max})$ calibration.
- **Exact benchmark verification against official `catwise_S22.npy` & mask/dust robustness ($W1 < 16.5$):**

| Sample / Mask Variant | $N_{\rm pix}$ | $N_{\rm src}$ | $\bar{N}_{64}$ | $\hat{\mathcal{D}}$ | $\hat{\mathcal{Y}}_{\rm ecl}$ | $\hat{b}_{\rm GP}$ | $\hat{p}_{\rm NB}$ | $F_{\rm Pear}$ | $\Delta\log_{10}\mathcal{L}_{\rm GP}$ | $\Delta\log_{10}\mathcal{L}_{\rm NB}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Official `catwise_S22.npy` (`S22_all`) | 24,307 | 1,621,329 | 66.70 | 0.01507 | 0.08144 | 0.12062 | 0.77331 | 1.29314 | **189.77** | **189.69** |
| Official `catwise_S22.npy` (`S22`, $|b|>30.5^\circ$) | 23,810 | 1,588,494 | 66.72 | 0.01542 | 0.08325 | 0.11991 | 0.77455 | 1.29107 | 183.57 | 183.51 |
| **IRSA `w1mpro+SFD` (fiducial, $|b|>30.5^\circ$)** | **23,810** | **1,589,171** | **66.74** | **0.01548** | **0.08358** | **0.12000** | **0.77440** | **1.29133** | **183.88** | **183.82** |
| IRSA `w1mpro+0.86*SFD` (`S22`, $|b|>30.5^\circ$) | 23,810 | 1,588,335 | 66.71 | 0.01560 | 0.08350 | 0.11971 | 0.77490 | 1.29049 | 182.90 | 182.84 |
| IRSA `w1mpro+SFD` (`S21` mask, $|b|>30.5^\circ$) | 23,298 | 1,555,421 | 66.76 | 0.01525 | 0.08206 | 0.11759 | 0.77864 | 1.28429 | 172.09 | 172.07 |
| IRSA `w1mpro+SFD` (`S22`, $|b|>40^\circ$) | 17,396 | 1,163,967 | 66.91 | 0.01180 | 0.08459 | 0.12570 | 0.76441 | 1.30821 | 149.04 | 149.01 |
| IRSA `w1mpro+SFD` (`S22`, $E(B-V)<0.05$) | 17,104 | 1,140,914 | 66.70 | 0.01272 | 0.08722 | 0.12308 | 0.76903 | 1.30050 | 139.96 | 139.94 |

- **Exact reproduction command:**
  ```bash
  TMPDIR=$PWD/.tmp OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 NUMEXPR_NUM_THREADS=2 \
    python3 submission/PC-006481/decompose_catwise_overdispersion.py \
      --data-dir .tmp/PC-006481 --aux-dir .tmp \
      --sdss-file .tmp/PC-006490/eBOSS_QSO_full_ALLdata-vDR16.fits \
      --out submission/PC-006481/results_pc006481.json \
      --n-mocks 200 --n-mocks-beyond 400
  ```
  Runs cleanly with exit code 0 in 450.0 s on 2 threads; 100% of reported numbers are persisted in `submission/PC-006481/results_pc006481.json`.

---

## 3. Detailed Methodology, Diagnostics & Decomposition

### 3.1 Exact Variance Decomposition Law & Flux-Cut Measurements

Under von Hausegger et al. (2025/2026) Model (ii) (`DY_ecl`), pixel counts $N_i$ at $N_{\rm side}=64$ ($\Omega_{64} = 4\pi/49152 = 2.5566 \times 10^{-4}\text{ sr} = 0.8393\text{ deg}^2$) are fitted with deterministic rate $\hat{\lambda}_i = \mathcal{S}(1 + \vec{\mathcal{D}}\cdot\hat{n}_i)(1 - \frac{2}{\pi}|\beta_{{\rm ecl},i}|\mathcal{Y}_{\rm ecl})$ using Poisson, Generalized Poisson ($\ln\mathcal{L}_i = \ln[\lambda_i(1-b)] + (N_i-1)\ln[\lambda_i(1-b)+N_i b] - \ln N_i! - \lambda_i(1-b) - N_i b$, $\mathrm{Var}_i = \lambda_i/(1-b)^2$, $F = (1-b)^{-2}$), and Gamma-Poisson/NB ($r_i = \lambda_i p/(1-p)$, $\mathrm{Var}_i = \lambda_i/p$, $F = 1/p$) likelihoods. By the Law of Total Variance, if the true rate fluctuates as $\lambda_i = \hat{\lambda}_i(1 + \delta_i^{\rm clus} + \delta_i^{\rm Edd,res} + \delta_i^{\rm sys})$ and conditional sub-pixel counts follow a compound-Poisson process with Fano factor $1 + \kappa_{\rm sub}$, the residual Pearson Fano factor $F \equiv \langle (N_i - \hat{\lambda}_i)^2/\hat{\lambda}_i \rangle$ satisfies:
$$
F(W1_{\max}, N_{\rm side}) - 1 \;=\; \kappa_{\rm sub}(W1_{\max}) \;+\; \bar{N}(W1_{\max}, N_{\rm side}) \left[\sigma^2_{\rm clus}(W1_{\max}, N_{\rm side}) + \sigma^2_{\rm blue\text{-}edge} + \sigma^2_{\rm Edd,res} + \sigma^2_{\rm sys}\right].
$$

| $W1_{\max}$ | $N_{\rm src}$ | $\bar{N}_{64}$ | $z_{\rm med}^{\rm SDSS}$ | $f(z<0.8)$ | $\hat{\mathcal{Y}}_{\rm ecl}$ | $\hat{b}_{\rm GP}$ | $\hat{p}_{\rm NB}$ | $F_{\rm Pear}$ | $F - 1$ | $\sigma^2_{\rm ex} \times 10^3$ | $\Delta\log_{10}\mathcal{L}_{\rm GP}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **16.5** | 1,589,171 | 66.74 | 1.312 | 11.1% | 0.0836 | **0.12000** | 0.77440 | 1.2913 | **0.2913** | **4.365** | 183.9 |
| **16.4** | 1,344,821 | 56.48 | 1.287 | 12.1% | 0.0659 | **0.09448** | 0.81997 | 1.2196 | **0.2196** | **3.887** | 108.8 |
| 16.2 | 991,688 | 41.65 | 1.232 | 14.5% | 0.0393 | 0.07381 | 0.85799 | 1.1655 | 0.1655 | 3.974 | 63.9 |
| **16.0** | 748,352 | 31.43 | 1.178 | 17.3% | 0.0253 | **0.05860** | 0.88623 | 1.1284 | **0.1284** | **4.085** | 39.2 |
| 15.8 | 569,015 | 23.90 | 1.122 | 20.5% | 0.0203 | 0.04685 | 0.90875 | 1.1007 | 0.1007 | 4.215 | 24.5 |
| 15.6 | 432,512 | 18.17 | 1.066 | 24.1% | 0.0162 | 0.04189 | 0.91820 | 1.0894 | 0.0894 | 4.920 | 19.4 |
| **15.4** | 326,998 | 13.73 | 1.013 | 28.0% | 0.0149 | **0.03556** | 0.93019 | 1.0751 | **0.0751** | **5.468** | 13.9 |
| 15.2 | 245,592 | 10.31 | 0.967 | 32.2% | 0.0204 | 0.03019 | 0.94064 | 1.0632 | 0.0632 | 6.129 | 9.9 |
| **15.0** | 182,190 | 7.65 | 0.918 | 37.3% | 0.0211 | **0.02275** | 0.95501 | 1.0471 | **0.0471** | **6.157** | 5.5 |

Notice the immediate structural revelation: **between $W1<16.4$ and $W1<15.0$, $\sigma^2_{\rm ex} = (F-1)/\bar{N}$ rises monotonically by $+58\%$ ($3.887 \to 6.157 \times 10^{-3}$)** as $z_{\rm med}$ falls from $1.287 \to 0.918$, while $\bar{N}_{64}$ plunges $7.4\times$ ($56.48 \to 7.65$), driving the steep decline in $F - 1$ and $\hat{b}_{\rm GP}$. Only right at $16.4 \to 16.5$ does $\sigma^2_{\rm ex}$ jump *upward* by $+0.478 \times 10^{-3}$.

---

### 3.2 Observational Systematics Diagnostics: Templates, Isotropy, 2D Eddington Bias, Color Wall & Close Pairs

1. **Disjoint global/pixel systematic templates ($[16.50, 16.58)$ map predictors, zero count-noise leakage into $W1<16.5$):**
   At $W1 < 16.5$ (baseline $F = 1.29133$), weighted least-squares regression of $(N - \hat{\lambda})/\hat{\lambda}$ against individual template families explains (dof-adjusted / raw):
   - Nonlinear $|\beta_{\rm ecl}|$ (deg 2–4 polynomial): $\Delta F = 0.00029$ ($0.10\%$ / $0.14\%$ raw);
   - Coverage functions ($1/\sqrt{\text{w1cov}}, \ln\text{w1cov}, 1/\text{w1cov}$): $\Delta F = 0.00000$ ($0.00\%$ / $0.04\%$);
   - Disjoint photometric error maps ($\sigma_{W1}, \sigma_{W2}, \sigma_{W1}^2, \sigma_{W2}^2$): $\Delta F = 0.00098$ ($0.34\%$ / $0.40\%$);
   - Galactic templates ($E(B-V), E(B-V)^2, |\sin b|, |\sin b|^{-1}, \cos l\cos b$): $\Delta F = 0.00087$ ($0.30\%$ / $0.37\%$);
   - Disjoint blending/confusion/artifact maps (`w1conf`, `nb>1`, `ab!=00`, `cc!=0000`): $\Delta F = 0.00269$ ($0.92\%$ / $0.98\%$);
   - Ecliptic-longitude stripes ($\cos/\sin(m\lambda_{\rm ecl})$, $m=1\text{–}12$): $\Delta F = 0.00120$ ($0.41\%$ / $0.76\%$);
   - **All 38 templates combined**: $\Delta F = 0.00820$ (**$2.82\%$** dof-adjusted; $3.44\%$ raw; similarly $2.82\%$ at $16.4$, $2.03\%$ at $16.0$, $0.92\%$ at $15.4$, $2.60\%$ at $15.0$).
2. **Ecliptic $(|m|/\ell)$ azimuthal isotropy ($\ell \in [40, 180]$):**
   In ecliptic coordinates, WISE scan passes run along constant $\lambda_{\rm ecl}$ (sectoral $|m|/\ell \to 1$). Comparing the real masked ecliptic map's mean $|a_{\ell m}|^2/f_{\rm sky}$ against 10 isotropic masked realizations yields `Data / IsoSim` ratios of `1.044`, `1.022`, `1.022`, `0.993`, and `1.009` across $|m|/\ell \in [0,0.2), [0.2,0.4), [0.4,0.6), [0.6,0.8), [0.8,1.0]$ — ruling out WISE ecliptic scan-stripe anisotropy as a major source of overdispersion.
3. **Bulk-vs-tail & sky stratification ($W1 < 16.5$):**
   Outlier-immune width estimators match the full variance ($F_{\rm full} = 1.2913$, $F_{\rm MAD} = 1.2963$, $F_{\rm IQR} = 1.2984$, $F_{\rm P90-P10} = 1.2855$). Stratifying by sky region shows $F$ is *highest* at high $|b|$ and lowest dust: $|b| \in [30^\circ,40^\circ): 1.238$, $[40^\circ,50^\circ): 1.317$, $[50^\circ,60^\circ): 1.271$, $[60^\circ,70^\circ): 1.355$, $[70^\circ,90^\circ): 1.312$; $E(B-V) < 0.02: 1.307$, $[0.02,0.04): 1.306$, $[0.12,1.0): 1.244$; $|\beta_{\rm ecl}| \in [0^\circ,15^\circ): 1.273$, $[15^\circ,30^\circ): 1.329$, $[30^\circ,45^\circ): 1.282$, $[45^\circ,60^\circ): 1.301$, $[60^\circ,75^\circ): 1.273$, $[75^\circ,90^\circ): 1.200$ (lower at ecliptic poles due to the $8\%$ lower $\bar{N}$).
4. **Exact 2D $(W1, W2)$ WISE scanning-law Eddington bias from `catwise_deep.fits`:**
   Using empirical $\sigma_{W1,W2}(\mathrm{mag}, \mathrm{cov}) \propto \mathrm{cov}^{-1/2}$ calibrated on `catwise_main.fits` and scattering $4\times 10^5$ ultra-deep ecliptic-pole sources (`w1cov > 600`, median `968.4`) through the measured pixelwise geometric-mean `w1cov` map at $N_{\rm side}=64$ with exact differential variance factor $\sqrt{\max((1+\eta_{\rm extra})(\mathrm{cov}^{-1} - \mathrm{cov}_{\rm deep}^{-1}), 0)}$:
   - At formal catalog errors ($\eta_{\rm extra} = 0$): $\mathcal{Y}_{\rm ecl}^{\rm Edd}(16.5) = +0.0129$, $\sigma^2_{\rm Edd,tot} = 1.145\times 10^{-5}$, $\sigma^2_{\rm Edd,res} = 2.04\times 10^{-6} \implies \Delta F_{\rm Edd,res} = \mathbf{0.00014}$ ($0.05\%$ of $F-1$).
   - Matching observed $\mathcal{Y}_{\rm ecl}(16.5) = 0.0836$ requires $\eta_{\rm best} = \mathbf{3.754}$ ($\sigma_{\rm eff} = \sqrt{1+\eta_{\rm best}}\,\sigma_{\rm cat} = 2.180\,\sigma_{\rm cat}$, within $0.7\sigma$ of Oayda & Lewis 2026's $\eta_{\rm extra} = 3.99^{+0.34}_{-0.35}$). With $\eta_{\rm best} = 3.754$ fixed globally, the 2D Eddington model matches $\mathcal{Y}_{\rm ecl}$ across cuts ($0.0838$ at $16.5$, $0.0648$ at $16.4$, $0.0347$ at $16.2$, $0.0214$ at $16.0$, $0.0163$ at $15.8$, $0.0121$ at $15.4$), yet because **$81.63\%$ of $\mathrm{Var}(1/\sqrt{\text{w1cov}})$ is linear in $|\beta_{\rm ecl}|$**, the residual Eddington variance after `DY_ecl` is only $\sigma^2_{\rm Edd,res} = 8.794 \times 10^{-5} \implies \Delta F_{\rm Edd,res} = \mathbf{0.00587}$ (**$2.01\%$** of $F-1$ at $16.5$; $1.34\%$ at $16.4$; $0.12\%$ at $16.0$; $0.01\%$ at $15.0$; even at $\eta_{\rm extra} = 4.0$, $\Delta F_{\rm Edd,res} = 0.00642 = 2.20\%$).
5. **Color-cut test isolating the $16.4 \to 16.5$ faint blue-edge excess:**

| Color Cut | $\bar{N}(<16.5)$ | $\mathcal{Y}_{\rm ecl}(<16.5)$ | $\sigma^2_{\rm ex}(<16.4) \times 10^3$ | $\sigma^2_{\rm ex}(<16.5) \times 10^3$ | $\Delta\sigma^2_{16.4\to 16.5} \times 10^3$ | $\sigma^2_{\rm ex}([16.4,16.5)) \times 10^3$ | $\mathcal{Y}_{\rm ecl}([16.4,16.5))$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| $W1-W2 \ge 0.80$ | 66.74 | 0.0836 | 3.887 | 4.365 | **$+0.478$** | **6.776** | +0.1768 |
| $W1-W2 \ge 0.85$ | 57.13 | 0.0641 | 3.681 | 4.063 | $+0.382$ | 6.375 | +0.1444 |
| $W1-W2 \ge 0.90$ | 49.16 | 0.0490 | 3.736 | 3.909 | $+0.173$ | 4.737 | +0.1136 |
| **$W1-W2 \ge 1.00$** | 36.31 | 0.0258 | 3.684 | 3.615 | **$-0.068$** | **2.625** | +0.0440 |
| **$W1-W2 \ge 1.15$** | 20.69 | 0.0062 | 3.858 | 3.959 | $+0.101$ | **1.335** | $-0.0072$ |

   Cross-matching $16.3 \le W1 < 16.5$ to SDSS/BOSS/eBOSS in the NGC box ($140^\circ<\mathrm{RA}<220^\circ, 10^\circ<\mathrm{Dec}<50^\circ$) shows the QSO match rate drops $4\times$ from $18.0\%$ ($W1-W2 \ge 1.05$) to $10.6\%$ ($[0.86, 1.05)$) to $4.5\%$ ($[0.80, 0.86)$), while the low-$z$ ($z < 0.8$) fraction rises $15\times$ from $0.8\%$ to $5.3\%$ to $12.1\%$ ($z_{\rm med}: 1.563 \to 1.368 \to 1.184$). This low-$z$ non-QSO galaxy entry right at the $W1-W2=0.80$ boundary drives both the $16.4 \to 16.5$ jump in $\sigma^2_{\rm ex}$ ($+0.478 \times 10^{-3} \implies +10.5\%$ of $F-1$) and the strong $\mathcal{Y}_{\rm ecl}$ gradient.
6. **Sub-pixel close-pair anatomy & $w(\theta)$ ($b > 55^\circ$ clean patch, $N = 298{,}537$):**
   Direct pair counting yields $w(0''\text{–}3'') = +5.75$, $w(3''\text{–}6'') = +6.71$, $w(6''\text{–}10'') = +1.74$, $w(10''\text{–}15'') = +1.05$, $w(15''\text{–}30'') = +0.47$, $w(30''\text{–}60'') = +0.18$, accumulating $\Delta F(<60'') = +0.0247$ (matching the $N_{\rm side}=512$ white floor $\kappa_{\rm sub} = \Delta N_\ell / N_\ell = 0.0249$ to $1\%$!). Anatomizing the pairs reveals their instrumental origin:
   - **$0''\text{–}6''$ ($775$ pairs, $0.52\%$ of sources):** $98.3\%$ have *both* members passively deblended (`nb > 1`, vs. $22.4\%$ baseline) and $49.3\%$ have `cc_flags != '0000'` (vs. $8.4\%$ baseline) — split components inside the $6.1''$ WISE W1 PSF.
   - **$6''\text{–}15''$ ($1{,}211$ pairs, $0.81\%$ of sources):** $18.3\%$ have `ab_flags != '00'` ($19\times$ baseline $0.95\%$), $58.6\%$ have `cc_flags != '0000'`, and $69.2\%$ have `nb > 1` — diffraction/halo/resolved-host splits.

---

### 3.3 Nonlinear Halofit $\Lambda$CDM $C_\ell$ Fit & Unified Forward Model Across All 9 $W1$ Cuts

We compute the nonlinear $\Lambda$CDM matter power spectrum $P_{\rm NL}(k, z)$ using Planck 2018 parameters ($\Omega_m = 0.315, \Omega_b = 0.0493, h = 0.674, n_s = 0.965, \sigma_8 = 0.811$), Eisenstein & Hu (1998) transfer function, and Takahashi et al. (2012) Halofit, and project via the exact Limber integral using the Secrest+21/von Hausegger+25/26 Stripe-82 $n(z)$ shape scaled by our empirical CatWISE$\times$SDSS median redshift ratio $s_z(W1_{\max}) = z_{\rm med}(W1_{\max})/z_{\rm med}(16.5)$ ($1.000 \to 0.700$). At $N_{\rm side}=512$ (21 log-spaced bins over $\ell \in [15, 1014]$), we fit:
$$
\hat{C}_\ell^{\rm raw} - N_\ell \;=\; b_g^2\, C_\ell^{\rm NL,\Lambda CDM}\, W_{512}^2(\ell) \;+\; \Delta N_\ell,
$$
crucially keeping the sub-pixel pair white floor $\Delta N_\ell$ **unsmoothed** by $W_{512}^2(\ell)$ (since point pairs at $< 30'' \ll \theta_{512} = 6.9'$ add flat power in pixel space just like $N_\ell$). Validating this exact estimator on 10 known masked $N_{\rm side}=512$ lognormal mocks ($b_{g,\rm true}=2.60, \Delta N_{\ell,\rm true}=0$) confirms near-unbiased recovery: $\hat{b}_g = 2.533 \pm 0.051$ ($-2.6\%$) and $\widehat{\Delta N}_\ell = (+5.7 \pm 9.3) \times 10^{-9}$ ($0.6\sigma$ from zero).

We then run $N_{\rm mocks} = 200$ ($400$ at $W1<16.5$) full forward-model sky realizations per $W1$ cut: synthesizing exact lognormal clustering fields at $N_{\rm side}^{\rm synth} = 256$ ($\ell_{\max}=767$, exact Gauss–Legendre $C_\ell^G$ from $\xi_G = \ln(1+\xi_{\rm LN})$), aggregating rates into $N_{\rm side}=64$ cells (capturing exact HEALPix pixel windows and $\ell \ge 192$ aliasing), multiplying by $(1+\vec{\mathcal{D}}\cdot\hat{n}) R_{\rm Edd}(\text{w1cov}; W1_{\max}, \eta_{\rm best})$, drawing compound-Poisson singlets+doublets with $\kappa_{\rm sub} = \Delta N_\ell / N_\ell$, and running the exact `DY_ecl` MLE pipeline:

| $W1_{\max}$ | $b_g$ ($N_{\rm side}=512$) | $\chi^2/\mathrm{dof}$ ($C_\ell$) | $\kappa_{\rm sub}$ | Obs $F-1$ | Model $F-1$ | Obs $\hat{b}$ | Model $\hat{b}$ | Obs / Mod Skew | Int-EDF $\chi^2/\mathrm{dof}$ (Mod vs. Po) | Budget: $\Lambda$CDM / Blue / Sub / Edd |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| **16.5** | $2.775\pm0.048$ | 18.4/19 | 2.49% | **0.2913** | **0.3044**$\pm$0.012 | **0.1200** | **0.1244** | 0.190 / 0.179 | **51.0/50 (1.02)** vs 793.1 (15.9) | **83.4% / 10.5% / 8.6% / 2.01%** |
| **16.4** | $2.616\pm0.054$ | 15.9/19 | 2.07% | **0.2196** | **0.2375**$\pm$0.012 | **0.0945** | **0.1010** | 0.177 / 0.180 | **42.3/46 (0.92)** vs 502.4 (10.9) | 97.4% / 0% / 9.4% / 1.34% |
| 16.2 | $2.460\pm0.067$ | 10.6/19 | 1.38% | 0.1655 | 0.1676$\pm$0.011 | 0.0738 | 0.0745 | 0.176 / 0.193 | **39.6/40 (0.99)** vs 364.4 (9.1) | 92.6% / 0% / 8.3% / 0.37% |
| **16.0** | $2.398\pm0.080$ | 11.3/19 | 1.06% | **0.1284** | **0.1302**$\pm$0.010 | **0.0586** | **0.0594** | 0.223 / 0.214 | **27.0/35 (0.77)** vs 201.2 (5.7) | 93.1% / 0% / 8.3% / 0.12% |
| 15.8 | $2.312\pm0.096$ | 11.0/19 | 0.81% | 0.1007 | 0.1026$\pm$0.011 | 0.0469 | 0.0476 | 0.257 / 0.236 | **37.9/30 (1.26)** vs 145.0 (4.8) | 93.7% / 0% / 8.1% / 0.09% |
| 15.6 | $2.239\pm0.114$ | 13.3/19 | 0.96% | 0.0894 | 0.0839$\pm$0.010 | 0.0419 | 0.0395 | 0.283 / 0.265 | **34.2/27 (1.27)** vs 136.0 (5.0) | 83.1% / 0% / 10.8% / 0.04% |
| **15.4** | $2.258\pm0.132$ | 9.9/19 | 0.99% | **0.0751** | **0.0750**$\pm$0.009 | **0.0356** | **0.0355** | 0.303 / 0.299 | **19.8/24 (0.82)** vs 92.4 (3.9) | 86.6% / 0% / 13.2% / 0.04% |
| 15.2 | $2.296\pm0.154$ | 11.3/19 | 0.94% | 0.0632 | 0.0638$\pm$0.010 | 0.0302 | 0.0305 | 0.350 / 0.341 | **18.4/20 (0.92)** vs 62.6 (3.1) | 86.1% / 0% / 14.8% / 0.03% |
| **15.0** | $2.139\pm0.194$ | 17.4/19 | 1.19% | **0.0471** | **0.0500**$\pm$0.010 | **0.0228** | **0.0241** | 0.403 / 0.388 | **29.5/18 (1.64)** vs 53.5 (3.0) | **81.0% / 0% / 25.2% / 0.01%** |

*(Note: Percentages are expressed relative to observed $F-1$, so rows sum to `model_over_obs` $= 93.9\%\text{–}108.2\%$, everywhere within $\le 1.5\sigma$ of the mock cosmic-variance + shot-noise uncertainty. At $W1<16.5$, normalizing to the forward-model total $0.3044$ gives $79.8\%$ clean-QSO $\Lambda$CDM clustering, $10.1\%$ faint blue-edge excess, $8.2\%$ sub-pixel pairs, and $1.93\%$ 2D Eddington residual.)*

**Why Negative Binomial (Gamma-Poisson) and Generalized Poisson both fit the 1-point EDF:** For small fractional clustering RMS $\sigma_\delta = \sqrt{4.36\times 10^{-3}} = 6.6\%$, a lognormal density field $\exp(g-\sigma_g^2/2)$ has skewness $3\sigma_\delta \approx 0.20$ and kurtosis $\approx 16\sigma_\delta^2 \approx 0.07$; convolved with Poisson shot noise ($\bar{N}=66.7$), it matches both Gamma-Poisson and Generalized Poisson in variance and third/fourth cumulants (obs `skew = 0.1895, kurt = 0.0792` vs. model `skew = 0.1787, kurt = 0.0471`), naturally explaining why Table 3 of von Hausegger et al. found $\Delta\log_{10}(\mathcal{Z}^{\rm GenPo}/\mathcal{Z}^{\rm GamPo}) = -0.20$ (statistically indistinguishable).

---

## 4. Limiting Cases & Convergence Tables

### 4.1 Exact Limiting-Case Verification ($N_{\rm mocks} = 40$ each at $N_{\rm side}=64$, $\bar{N}=66.74$)

| Limiting Case | Mean $F_{\rm Pear}$ | Exact Target $F$ | Mean $\hat{b}_{\rm GP}$ | Mean $\hat{\mathcal{Y}}_{\rm ecl}$ | Mean $\Delta\log_{10}\mathcal{L}_{\rm GP}$ |
|---|---:|---:|---:|---:|---:|
| 1. Pure isotropic Poisson ($\delta_{\rm clus}=\kappa_{\rm sub}=0$) | 0.99895 | 1.00000 | $-0.00056$ | 0.00017 | 0.23 |
| 2. Pure linear dipole + $|\beta_{\rm ecl}|$ ($\mathcal{Y}_{\rm true}=0.0835$) | 0.99907 | 1.00000 | $-0.00049$ | **0.08342** | 0.18 |
| 3a. Pure 2D Eddington bias ($\eta_{\rm extra} = 0$) | 0.99993 | $1.00014$ | $-0.00006$ | **0.01340** | 0.19 |
| 3b. Pure 2D Eddington bias ($\eta_{\rm best} = 3.754$) | **1.00612** | $1.00587$ | 0.00302 | **0.08407** | 0.32 |
| 4. Pure compound-Poisson doublets ($\kappa_{\rm sub}=0.04$) | **1.03690** | 1.04000 | 0.01794 | 0.00113 | 3.57 |
| 5. Pure nonlinear $\Lambda$CDM clustering ($W1<16.5$, $N_{\rm side}^{\rm synth}=256$) | **1.27541** | — | **0.11451** | 0.00092 | **166.06** |

### 4.2 Convergence Tables (Running One Step Beyond Operating Point)

**A. Monte Carlo ensemble size $N_{\rm mocks}$ at $W1 < 16.5$ (operating: $200$; one step beyond: $400$):**

| $N_{\rm mocks}$ | $F_{\rm Pear}$ mean (std) | $\hat{b}_{\rm GP}$ mean (std) | $\Delta\log_{10}\mathcal{L}_{\rm GP}$ mean |
|---:|---:|---:|---:|
| 20 | 1.30524 (0.00938) | 0.12470 (0.00312) | 200.68 |
| 50 | 1.30517 (0.00985) | 0.12468 (0.00329) | 200.59 |
| 100 | 1.30484 (0.01148) | 0.12456 (0.00385) | 200.25 |
| **200 (op.)** | **1.30507 (0.01177)** | **0.12463 (0.00395)** | **200.52** |
| **400 (+1)** | **1.30435 (0.01214)** | **0.12438 (0.00407)** | **199.67** |

Shift from $200 \to 400$: $-0.06\%$ in $F_{\rm Pear}$ and $-0.20\%$ in $\hat{b}_{\rm GP}$.

**B. Forward-model synthesis resolution $N_{\rm side}^{\rm synth}$ (operating: $256, \ell_{\max}=767$; one step beyond: $512, \ell_{\max}=1535$):**

| $N_{\rm side}^{\rm synth}$ | $\ell_{\max}$ | $F_{\rm Pear}$ mean (std) | $\hat{b}_{\rm GP}$ mean | $\Delta\log_{10}\mathcal{L}_{\rm GP}$ mean |
|---:|---:|---:|---:|---:|
| 64 | 191 | 1.25146 (0.01362) | 0.10607 | 140.49 |
| 128 | 383 | 1.29613 (0.01022) | 0.12161 | 189.82 |
| **256 (op.)** | **767** | **1.30451 (0.01272)** | **0.12445** | **199.92** |
| **512 (+1)** | **1535** | **1.30801 (0.00905)** | **0.12564** | **203.97** |

*(Crucially, naive synthesis at $N_{\rm side}^{\rm synth}=64, \ell_{\max}=191$ misses $17\%$ of $F-1$ because `hp.pixwin(64)` truncates at $\ell=191$, capturing only $50.3\%$ of $1/\Omega_{64}$ for white noise; synthesizing at $N_{\rm side}^{\rm synth}=256$ converges to within $0.27\%$ in $F_{\rm Pear}$ of $N_{\rm side}^{\rm synth}=512$, within the $\pm 0.0023$ joint MC standard error of $N=60/30$ realizations.)*

**C. Power-spectrum estimation resolution $N_{\rm side}^{C_\ell}$ (operating: $512$; one step beyond: $1024$):**

| $W1_{\max}$ | $N_{\rm side}=256$: $b_g$ / $\kappa_{\rm sub}$ | **$N_{\rm side}=512$ (op.)**: $b_g$ / $\kappa_{\rm sub}$ | **$N_{\rm side}=1024$ (+1)**: $b_g$ / $\kappa_{\rm sub}$ | Shift $512 \to 1024$ |
|---:|---:|---:|---:|---:|
| 16.5 | 2.682 / 3.81% | **2.775 / 2.49%** | **2.774 / 2.65%** | $-0.06\%$ / $+0.16$ pp |
| 16.4 | 2.503 / 3.18% | **2.616 / 2.07%** | **2.610 / 2.21%** | $-0.21\%$ / $+0.14$ pp |
| 16.0 | 2.414 / 0.70% | **2.398 / 1.06%** | **2.399 / 1.04%** | $+0.06\%$ / $-0.02$ pp |
| 15.4 | 2.369 / 0.29% | **2.258 / 0.99%** | **2.264 / 1.04%** | $+0.25\%$ / $+0.05$ pp |

**D. Multi-resolution prediction vs. real CatWISE2020 across $N_{\rm side} = 16, 32, 64, 128, 256$ ($W1 < 16.5$):**

| $N_{\rm side}$ | $\bar{N}$ | Real $F_{\rm Pear}$ | Real $\sigma^2_{\rm ex}\times 10^3$ | Forward-Model $F_{\rm Pear}$ | Pull $(\mathrm{Real}-\mathrm{Mod})/\sigma$ |
|---:|---:|---:|---:|---:|---:|
| 16 | 1068.14 | 1.7108 | 0.665 | $1.7352 \pm 0.0651$ | $-0.37\sigma$ |
| 32 | 266.96 | 1.4707 | 1.763 | $1.5056 \pm 0.0213$ | $-1.64\sigma$ |
| **64 (op.)** | **66.74** | **1.2913** | **4.365** | **$1.3021 \pm 0.0103$** | **$-1.04\sigma$** |
| **128 (+1)** | **16.69** | **1.1642** | **9.839** | **$1.1607 \pm 0.0046$** | **$+0.75\sigma$** |
| 256 | 4.17 | 1.0834 | 19.988 | $1.0774 \pm 0.0023$ | $+2.56\sigma$ |

---

## 5. Relation to Prior Literature & What Remains Open

- **Opened and verified prior papers:** Secrest et al. (2021, ApJL 908, L51, arXiv:2009.14826), Secrest et al. (2022, ApJL 937, L31, arXiv:2206.05624), von Hausegger et al. (2026, MNRAS, arXiv:2510.23769), and Oayda & Lewis (2026, MNRAS, arXiv:2602.05070 + public `github.com/o-oayda/catsim`).
- **What is new here:** von Hausegger et al. (2025/2026) documented the strong super-Poissonian $N_{\rm side}=64$ count distribution ($\Delta\log_{10}\mathcal{Z}=190.38$), its decline at brighter $W1$ cuts (Fig. 5 inset), and a small high-$\ell$ floor $\Delta N_\ell = 1.29\times 10^{-7}$ ($3.3\%$), without building a forward model connecting the angular power spectrum, photometric error map, blending, and 1-point EDF across $W1$ cuts. Oayda & Lewis (2026, Sec. 3.1, Footnote 6) simulated WISE scanning-law Eddington bias via CatSIM (finding $\eta_{\rm extra}=3.99^{+0.34}_{-0.35}$) assuming Poisson pixel counts without deriving or decomposing the overdispersion. Here we deliver the first unified forward model reproducing the full 1-point EDF, moments, GenPo $b$, Gamma-Poisson $p$, $\Delta\log_{10}\mathcal{L}$, $W1$-cut trajectory ($15.0\text{–}16.5$), and $N_{\rm side}=16\text{–}256$ scaling, proving quantitatively that (i) nonlinear $\Lambda$CDM quasar clustering dominates ($\sim 80\text{–}95\%$), (ii) shot-noise dilution via $\bar{N}(W1_{\max})$ drives the $5.3\times$ drop in $b$ even as $\sigma^2_{\rm ex}$ rises $+58\%$ toward brighter cuts, (iii) faint blue-edge ($16.4 \le W1 < 16.5, W1-W2 < 0.90$) low-$z$ galaxy entry explains the $16.4\to 16.5$ variance jump ($10.5\%$), (iv) passively deblended & artifact close pairs explain the $\Delta N_\ell$ floor ($8.6\%$ at $16.5 \to 25.2\%$ at $15.0$), and (v) 2D scanning-law Eddington bias drives $\mathcal{Y}_{\rm ecl}$ yet contributes only $0.05\%$ ($\eta=0$) to $2.01\%$ ($\eta_{\rm best}=3.754$) of residual pixel overdispersion.
- **What remains open:** The physical origin of the $\eta_{\rm extra} \approx 3.75\text{–}4.0$ photometric error inflation factor required by both our 2D deep-pole Eddington forward model and Oayda & Lewis (2026)'s CatSIM to match the linear ecliptic-latitude trend $\mathcal{Y}_{\rm ecl} = 0.0836$ (whether underestimated unWISE/CatWISE formal uncertainties, ecliptic-depth-dependent passive deblending of faint neighbors—consistent with our persisted `deblend_nb1_W1_16p5` diagnostic showing that restricting to `nb == 1` increases $\mathcal{Y}_{\rm ecl}$ from $0.08358$ to $0.27839$ while dropping $\bar{N}$ from $66.74$ to $50.74$ and $F_{\rm Pear}$ from $1.2913$ to $1.2087$—or sky-background confusion), and why the CatWISE2020 dipole amplitude itself ($\mathcal{D} \approx 0.015$) remains twice the CMB kinematic expectation after accounting for both clustering and super-Poissonian pixel statistics.
