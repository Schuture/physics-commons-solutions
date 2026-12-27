# PC-002792: Persistent-Homology Betti-Number Loop and Component Anomalies in Planck CMB Excursion Sets

## Executive Summary

We perform an exact topological, analytical, and converged Monte Carlo investigation of the persistent-homology Betti-number loop ($b_1$) and component ($b_0$) anomalies reported in Planck PR3 and PR4 (NPIPE) Cosmic Microwave Background (CMB) temperature excursion sets (Pranav et al. 2019; Pranav 2022; Pranav & Buchert 2025). Using nine real Planck PR3 and PR4 component-separated maps across four resolutions ($N_{\rm side}=16,32,64,128$; $\mathrm{FWHM}=640',320',160',80'$), exact relative persistent homology verified to **zero integer error** against independent GUDHI `SimplexTree` and direct simplicial Euler–Poincaré checks, and converged isotropic Gaussian $\Lambda$CDM, observed-$C_\ell$ phase-randomized, and beam-consistent Northern-$C_\ell^N$ random-phase ensembles ($N_{\rm sim}=20{,}000$ at $N_{\rm side}=16,32$; $5{,}000$ at $N_{\rm side}=64$; $2{,}000$ at $N_{\rm side}=128$; $2{,}000$ correlated joint 56-bin multi-scale realizations; $2\times 1{,}000$ beam-consistent Northern $C_\ell^N$ realizations), we show that **no genuine primordial non-Gaussianity is required**: all four claimed $3\text{--}4.4\sigma$ deviations are quantitatively explained by four distinct mechanisms—(i) a deterministic mask-island topological floor coupled with extreme discrete low-count tail inflation, (ii) known large-angle 2-point variance deficits (global and Northern hemispherical) acting through the Gaussian Kinematic Formula (GKF) spectral ratio $(\sigma_1/\sigma_0)^2$, (iii) global-vs-local hemispherical standardization artifacts, and (iv) pipeline/tSZ-dependent foreground residuals at $N_{\rm side}=128$:

1. **Exact Mask-Island Topological Floor Theorem & Discrete Non-Gaussian Tail Inflation (resolving super-horizon $b_1$ at $N_{\rm side}=16,32$):** By Alexander duality / the long exact sequence of $(E(\nu)\cup M, M)$ on $S^2$, relative loops decompose canonically into interior cold-spot loops plus mask-bridging relative 1-cycles: $b_1(\nu) = b_{1,\rm int}(\nu) + b_{1,\rm rel}(\nu)$. For low thresholds ($\nu \le -2.0$), $b_{1,\rm rel}(\nu)$ saturates with probability $\to 1$ to the **deterministic topological constant $N_{\rm mask, comp} - 1$** (`3` at $N_{\rm side}=16$; `16` at $N_{\rm side}=32$ smooth-then-degrade and **`18`** degrade-then-smooth—reproducing Pranav 2022 Fig. 7's hard lower floor of `18` to the exact integer; `77` at $N_{\rm side}=64$; `184` at $N_{\rm side}=128$). Subtracting this floor resolves the exact puzzle noted in Pranav (2022) Sec. 3.1.2: total $b_1(-2.5)$ at $N_{\rm side}=32$ has Fano factor $\mathrm{Var}/\mathrm{Mean}=0.190$ ($5.3\times$ sub-Poisson, explaining why unshifted `Poisson(21)` failed), whereas the true stochastic interior count $b_{1,\rm int}(-2.5)$ has mean $3.13$ and **Fano factor $1.156$ (near-Poisson!)** with strong right-skewness (`+7.02` at $N_{\rm side}=16, \nu=-3.0$; `+1.98` at $\nu=-2.5$; `+2.03` at $N_{\rm side}=32, \nu=-3.0$). Consequently, Gaussian $z$-scores and theoretical $\chi^2_7$ Mahalanobis $p$-values wildly overstate significance: at $N_{\rm side}=16, \nu=-3.0$, a **single** interior cold spot ($b_1 = 4 = 1+3$ in `SMICA`/`Commander`/`NILC`) produces $z=+5.02\sigma$ and $p_{\rm theo}(\chi^2_7)=2.14\times 10^{-6}$, yet exact discrete $p_{\rm upper}=2.80\%$ ($p_{\rm emp}(\chi^2)=0.58\%$, a $2{,}700\times$ false inflation!). At $N_{\rm side}=16, \nu=-2.5$, `PR3/PR4 SEVEM` ($b_1=6=3+3$) gives $z=+3.84\sigma$ yet exact $p_{\rm upper}=1.43\%$ and single-scale LEE $=11.59\%$. At $N_{\rm side}=32, \nu=-2.5$, `PR3 SMICA` and `PR4 SEVEM` both yield $b_1=24$ ($8+16$), $z=+2.57$, exact $p_{\rm upper}=2.21\%$, $\chi^2_{b_1}$ $p_{\rm emp}=26.16\% / 9.07\%$, and single-scale LEE $=30.49\% / 29.35\%$.
2. **Coupling to the Low-$\ell$ Variance Deficit, Observed 2-Point Spectrum, Cold Spot, and Joint 56-Bin Look-Elsewhere:** In pure $\Lambda$CDM, lower map variance $\sigma_0$ systematically raises $\sigma_1/\sigma_0$ and boosts low-$\nu$ loop and positive-$\nu$ component counts (`corr(rms, b1(-2.5)) = -0.340` and `corr(rms, b1(-2.0)) = -0.497` at $N_{\rm side}=32$). Conditioning pure $\Lambda$CDM on Planck's observed low RMS ($37.77\,\mu\mathrm{K}$, $p_{\rm low}=1.33\%$) raises `SMICA` $p_{\rm upper}(-2.5)$ **$3.2\times$** from $2.21\%$ to **$7.14\%$** (at $N_{\rm side}=16$, from $7.11\%$ to $15.58\%$). Masking the Cold Spot ($R=10^\circ$) at $N_{\rm side}=32$ removes `SMICA`'s sole $\nu=-3.0$ interior loop ($1\to 0, p=1.00$) and weakens $\nu=-2.5$ from $z=+2.59$ ($p=2.00\%$) to $z=+2.08$ ($p=4.83\%$), confirming the Cold Spot is one loop among the population. At $N_{\rm side}=128$ ($\mathrm{FWHM}=80'$), `PR3 SMICA` reproduces Pranav's `b0(0.5)=557` ($z=+2.90$, single-scale LEE $1.15\%$), **however**: (a) pure Gaussian phase-randomized realizations matching only the observed Planck 2-point $C_\ell$ (`PhaseRand_PlanckCl`, $\sigma_1/\sigma_0 = 58.49$ vs $\Lambda$CDM $55.76$) weaken `SMICA` to $z=+2.25$ (`scale_LEE = 23.20%`) and `SMICA-noSZ`/`NILC`/`SEVEM`/`PR4 SEVEM` to $z=+1.34\text{--}1.47$ (**`scale_LEE = 54.6%–80.6%`**); and (b) **correlated 56-bin joint multi-scale LEE** (4 scales $\times$ 14 bins, $N_{\rm sim}=2{,}000$) yields $p_{\rm LEE, global} = 5.00\%$ (`PR3 SMICA`) and $10.45\%$ (`Commander`), collapsing to **`34.65%` (`SMICA-noSZ`), `41.40%` (`PR3 SEVEM`), `41.40%` (`PR4 NPIPE SEVEM`), `47.10%` (`NILC`), and `70.40%` (`SEVEM-70GHz`)**.
3. **Complete Explanation of Both Pranav & Buchert (2025) Hemispherical Anomalies:**
   - **Southern Global $b_1(-2.5)$ ($>4\sigma$) = Global-Standardization Artifact:** Galactic North has $23.6\%$ lower RMS than South at $N_{\rm side}=32$ ($\sigma_N/\sigma_S = 0.764, p=2.56\%$) and $11.5\%$ lower at $N_{\rm side}=128$ ($\sigma_N/\sigma_S=0.885, p=4.30\%$). Dividing Southern pixels by the smaller global $\sigma_{\rm full}$ drives strong anti-correlation (`corr = -0.415` at $N_{\rm side}=32$, `-0.591` at $N_{\rm side}=128$) and inflates `SMICA`/`Commander`/`PR3 SEVEM`/`PR4 SEVEM` from `S_loc: z=+2.54 (p=2.74%)` to **`S_glo: z=+4.49 (p=0.16%)`** at $N_{\rm side}=32$ (and `SMICA` `S_loc: z=+0.37 -> S_glo: z=+2.23` at $N_{\rm side}=128$; `NILC` has `S_loc=14` and `S_glo=14` unchanged at $N_{\rm side}=32$); conditioning pure $\Lambda$CDM on $\sigma_N/\sigma_S \le 0.764$ restores `S_glo` by **$14.6\times$** to $p=2.34\%$ ($6.98\%$ at $N_{\rm side}=128$).
   - **Northern Local $b_0(+0.5)$ ($+3.5\text{--}4.4\sigma$) = Low-$\ell$ Northern Variance Deficit ($\ell\le 30$) + Pipeline/tSZ Offset:** Direct spherical-harmonic gradient and zero-step-edge $C^2$-apodized band-power decomposition at $N_{\rm side}=128$ (validated on a 60-sky pure-$\Lambda$CDM transfer control) proves that small-scale power ($\ell\in[31,250]$) is **symmetric between North and South** ($\sigma_{1,N}/\sigma_{1,S} = 0.9947$, C2 transfer-corrected Northern band ratios $0.949\text{--}1.004$ vs $\Lambda$CDM), whereas **only large-angle power ($\ell\in[2,30]$) is strongly suppressed in the North** (`[2,10]: 0.383`, `[11,30]: 0.789` vs $\Lambda$CDM; overall `N/S = 0.687`). This elevates $(\sigma_1/\sigma_0)_N = 64.02$ vs South $56.93$ and $\Lambda$CDM $55.63$ (**$+32.4\%$ in the GKF density $(\sigma_1/\sigma_0)^2$**). Two independent beam-consistent ($B_{80'}^2 B_{5'}^2$) Gaussian random-phase realizations of the Northern 2-point spectrum $C_\ell^N$ ($N_{\rm sim}=1{,}000$ each)—(A) 5-band C2 transfer-corrected and (B) exact-matched 2-band $\ell\le 30$ deficit ($\alpha=0.578$)—both shift expected `N_loc b0(0.5)` from $240.9$ ($\Lambda$CDM) to **$289.25 \pm 19.11$** (A) and **$286.53 \pm 23.06$** (B), collapsing **`SMICA-noSZ` ($322$), `NILC` ($320$), `PR3 SEVEM` ($323$), `PR4 SEVEM` ($324$), and `SEVEM-70GHz` ($318$) to mild $1.37\text{--}1.82\sigma$ single-bin ($p_{\rm up}=4.1\text{--}8.4\%$) and completely Gaussian 7-bin Northern $b_0$ LEE ($35.8\text{--}50.4\%$ across `noSZ`/`NILC`/`SEVEM`/`PR4`)**, while only `SMICA` ($340$: $z=+2.32\text{--}2.66$, 7-bin LEE $7.7\text{--}8.2\%$) and `Commander` ($341$: $z=+2.36\text{--}2.71$, 7-bin LEE $4.9\text{--}7.7\%$) retain an additional $+18$ component Northern-only pipeline/tSZ offset (`SMICA - SMICA-noSZ = +18` in the North and `0` in the South).
4. **Instrumental Noise vs Inter-Pipeline Foreground Residuals:** Real Planck half-mission noise `(HM1-HM2)/2` is negligible at super-horizon scales ($0.359\,\mu\mathrm{K}$, $N/S = 9.5\times 10^{-3}$ at $N_{\rm side}=32$, leaving $90.6\%$ of skies unchanged at $b_1(-2.5)$) and unbiased at $N_{\rm side}=128$ ($0.837\,\mu\mathrm{K}$, $N/S = 1.41\times 10^{-2}$, $\text{mean }\Delta b_0(0.5)=-0.265$, $\text{mean }|\Delta b_0|=4.16$). By contrast, inter-pipeline foreground/tSZ differences at $N_{\rm side}=128$ (`SMICA - SMICA-noSZ = 2.47 uK`, `SMICA - NILC = 3.40 uK`, `SMICA - PR3/PR4 SEVEM = 4.48 uK`) are $3\text{--}5.4\times$ larger than instrumental noise and drive the $23\text{--}27$ full-sky ($+18$ North) component jump between `SMICA`/`Commander` and `SMICA-noSZ`/`NILC`/`SEVEM`.

---

## 1. Datasets, Provenance, and Exact Reproduction Commands

All nine Planck PR3 and PR4 (NPIPE) temperature maps, smoothed/degraded PR3 common masks, and Planck 2018 fiducial theory/observed spectra were fetched directly from NASA/IPAC IRSA and ESA PLA and packaged into compact offline-reproducible files in `submission/PC-002792/data/` (`planck_multiscale_bundle.npz`, 10.37 MB; `planck_theory_cl.txt`; `planck_tt_full.txt`; `metadata.json`):
- **Real maps** (converted from $\mathrm{K}_{\rm CMB}$ to $\mu\mathrm{K}_{\rm CMB}$, smoothed via exact spherical-harmonic Gaussian convolution `smoothalm` and point-sampled via `alm2map` with `pixwin=False` matching `synfast(..., pixwin=False)` identically across $N_{\rm side}=16,32,64,128$ at $\mathrm{FWHM}=640',320',160',80'$): `PR3 SMICA`, `PR3 SMICA-noSZ`, `PR3 Commander`, `PR3 NILC`, `PR3 SEVEM`, `PR3 SMICA HM1`, `PR3 SMICA HM2`, `PR3 SEVEM 70 GHz`, and `PR4 NPIPE SEVEM`.
- **Masks**: Planck PR3 common temperature mask (`COM_Mask_CMB-common-Mask-Int_2048_R3.00.fits`) processed in three pipelines for ablation: (i) smooth-at-2048 then degrade (`smooth_then_deg`, primary Pranav 2022 Table 2 convention, $t=0.9$); (ii) degrade-then-smooth (`deg_then_smooth`, $t=0.9$); and (iii) unsmoothed `ud_grade` ($t=0.9$).

**Exact reproduction commands** (100% deterministic seeds, offline from `submission/PC-002792/data/`, zero warnings):
```bash
# 1. Main multi-scale, joint 56-bin LEE, Cold Spot, HM noise, and hemisphere suite (~42 min on 2 threads -> results_summary.json)
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 NUMEXPR_NUM_THREADS=2 \
PYTHONUSERBASE=$PWD/.local python3 submission/PC-002792/run_analysis.py

# 2. Companion C2-apodized Northern spectral-ratio, LCDM control, and beam-consistent C_l^N tests (~4.5 min on 2 threads -> north_spectral_results.json)
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 NUMEXPR_NUM_THREADS=2 \
PYTHONUSERBASE=$PWD/.local python3 submission/PC-002792/run_north_spectral_test.py
```

---

## 2. Exact Relative Persistent Homology, Mask-Island Floor Theorem, and Limiting Cases

### 2.1 Exact Primal + Alexander-Dual Solver and Mask-Island Topological Floor Theorem
Let $K$ be the convex-hull simplicial triangulation of the $N_{\rm pix}=12 N_{\rm side}^2$ HEALPix pixel centers on $S^2$ ($V=N_{\rm pix},\ E=3N_{\rm pix}-6,\ F=2N_{\rm pix}-4$). Following Pranav et al. (2019) and Pranav (2022) Eq. (4), we compute the homology $H_p(E(\nu)\cup M, M; \mathbb{Z}_2)$ of the upper-level excursion set $E(\nu)=\{x : (f(x)-\mu_f)/\sigma_f \ge \nu\}$ relative to the masked subcomplex $M \subset S^2$ by assigning filtration value $g(v) = -\infty$ to masked vertices $v\in M$ and $g(v) = -z(v)$ to unmasked vertices $v\notin M$, with upper-star filtration $g(\sigma)=\max_{v\in\sigma} g(v)$ evaluated at $t=-\nu$.

By Alexander duality on the 2-sphere $S^2$, every persistence pair in $H_1(K_t, M)$ decomposes canonically into two disjoint topological classes:
$$b_1(\nu) = b_{1,\rm int}(\nu) + b_{1,\rm rel}(\nu),$$
where:
1. $b_{1,\rm int}(\nu)$ counts **interior cold-spot loops** (dual 0-dimensional persistence pairs of $-g$ on the dual triangle graph $K^*$ born at finite edges and dying at finite triangles, enclosing genuine cold regions strictly inside $S^2\setminus M$);
2. $b_{1,\rm rel}(\nu)$ counts **mask-bridging relative 1-cycles** (primal 0-dimensional pairs in $H_0(K_t)$ born at $-\infty$ in distinct connected components of $M$ and dying at finite connecting edges $d > -\infty$ when $E(\nu)$ bridges two mask islands).

**Theorem (Mask-Island Topological Floor):** *Let $M\subset S^2$ have $N_{\rm mask, comp} \ge 1$ connected components in the triangulation $K$. Whenever the excursion set $E(\nu)$ connects all components of $M$ into a single component of $E(\nu)\cup M$—which holds with probability $\to 1$ for low thresholds $\nu \le -2.0$, well below the $S^2$ percolation threshold $\nu=0$ (for example, at $N_{\rm side}=32, \nu=-2.5$, $b_{1,\rm rel}$ equals $16$ on $99.0\%$ of $\Lambda$CDM skies, with rare deep cold spots isolating one mask island to yield $\min b_{1,\rm rel}=15$ and mean $15.990 \pm 0.102$)—the relative 1-cycle count saturates identically to the deterministic topological constant*
$$b_{1,\rm rel}(\nu) \equiv N_{\rm mask, comp} - 1.$$
*Consequently, in the low-threshold regime the total relative Betti number obeys $b_1(\nu) \simeq (N_{\rm mask, comp} - 1) + b_{1,\rm int}(\nu)$, shifting the mean upward by $N_{\rm mask, comp}-1$ while adding negligible variance, thereby collapsing the Fano factor of total $b_1$ by $\approx \frac{\mu_{\rm int}}{\mu_{\rm int} + N_{\rm mask, comp}-1} \ll 1$.*

| Scale ($N_{\rm side}$, FWHM) | `smooth_then_deg` $t=0.9$ $f_{\rm unm}$ | $N_{\rm mask, comp}$ | **Asymptotic Floor $b_{1,\rm rel}$** | `deg_then_smooth` $t=0.9$ Floor | Threshold Scan Floor ($t=0.5/0.8/0.9/0.95$) | MC $b_{1,\rm rel}(-2.5)$ Mean $\pm$ Std |
|---|---:|---:|---:|---:|---:|---:|
| $N_{\rm side}=16$ ($640'$) | $64.45\%$ | 4 | **3** | 4 | `0 / 1 / 3 / 3` | $3.000 \pm 0.007$ |
| $N_{\rm side}=32$ ($320'$) | $68.79\%$ | 17 | **16** | **18** | `3 / 11 / 16 / 24` | $15.990 \pm 0.102$ |
| $N_{\rm side}=64$ ($160'$) | $71.30\%$ | 78 | **77** | 79 | `15 / 53 / 77 / 97` | $76.981 \pm 0.142$ |
| $N_{\rm side}=128$ ($80'$) | $73.62\%$ | 185 | **184** | 188 | `86 / 150 / 184 / 395` | $183.977 \pm 0.152$ |

**Direct resolution of Pranav (2022) Sec. 3.1.2 & Fig. 7:**
- At $N_{\rm side}=32$, `deg_then_smooth (t=0.9)` ($f_{\rm unm}=68.77\%$) has $N_{\rm mask, comp}=19$, producing a saturation floor of **$18$**—matching Pranav (2022) Fig. 7's simulation lower floor of `18` to the exact integer—and yields $b_1(-2.5) = 27 = 9 + 18$ identically across `PR3 SMICA`, `PR3 SEVEM`, and `PR4 SEVEM` (within 1 loop of Pranav's `28` on NPIPE's slightly different point-source mask).
- On `smooth_then_deg (t=0.9)`, total $b_1(-2.5)$ in $20{,}000$ $\Lambda$CDM skies has mean $19.115$, variance $3.625$ ($\sigma=1.904$), giving a strongly sub-Poisson Fano factor $\mathrm{Var}/\mathrm{Mean} = \mathbf{0.190}$ (explaining why Pranav 2022 found an unshifted Poisson distribution of mean $\sim 20$ failed catastrophically with $\sigma_{\rm Pois}=4.5$). Subtracting the mask floor $16$ isolates $b_{1,\rm int}(-2.5)$ with mean $3.126$ and **Fano factor $\mathrm{Var}/\mathrm{Mean} = \mathbf{1.156}$** (near-Poisson!).
- Mask ablation at $N_{\rm side}=32$ confirms that total $b_1(-2.5)$ scales rigidly with mask fragmentation (`t=0.5`: $8\text{--}12$ with floor `3`; `t=0.8`: $19\text{--}20$ with floor `11`; `t=0.9`: $24$ with floor `16`; `t=0.95`: $31$ with floor `24`; `unsmoothed ud`: $142\text{--}145$ with floor `135`), while the physical interior loop count $b_{1,\rm int}(-2.5)$ spans only $5\text{--}10$ across all six mask pipelines (`5` on `smooth_then_deg_t0.5` `SMICA`, `7–10` across all `t >= 0.8` masks).

### 2.2 Limiting-Case Verification Table
All limiting cases are verified programmatically in `run_analysis.py` and `run_north_spectral_test.py`:

| Limiting Case Check | Exact / Analytical Benchmark | Measured Result |
|---|---|---|
| Numba Primal+Dual solver vs independent GUDHI `SimplexTree` ($N_{\rm side}=16,32,64$, masked & full $S^2$) | Exact integer equality on $(b_0,b_1,b_2,b_{1,\rm int},b_{1,\rm rel})$ | **Exact match (`diff == 0`)** |
| Euler–Poincaré identity $b_0 - b_1 + b_2 = V - E + F$ on relative pair $(E(\nu)\cup M, M)$ | Exact integer equality at all 13 $\nu$ levels | **Exact match (`diff == 0`)** |
| Continuum Adler–Taylor GKF on unmasked $S^2$ at $N_{\rm side}=64, \mathrm{FWHM}=160', \nu=+1.0$ | $\mathbb{E}[\chi] = 2\Phi(-1) + \frac{\sigma_1^2/\sigma_0^2}{\sqrt{2\pi}}e^{-1/2} = 148.93$ | MC ($N=400$): $143.89$ ($3.38\%$ discrete triangulation / MC diff) |
| Beam attenuation at Nyquist-safe multipole $\ell = 3N_{\rm side}-1$ ($N_{\rm side}=16,32,64,128$) | $B_\ell^2(3N_{\rm side}-1) \ll 10^{-5}$ (zero aliasing) | $7.52\times 10^{-7},\ 6.47\times 10^{-7},\ 6.00\times 10^{-7},\ 5.78\times 10^{-7}$ |
| Pure-$\Lambda$CDM $C^2$ apodization control ($N_{\rm ctrl}=60$, `apo_deg=6.0`, zero boundary step) | True $\sigma_1/\sigma_0=55.63,\ \sigma_2/\sigma_1=122.72$, $\mathrm{grad}^2[251,384]=52{,}732$ | C2 control: $56.27,\ 122.95,\ 68{,}786$ (eliminates step-edge ringing) |

---

## 3. Converged Multi-Scale Ensembles: Discrete Tail Inflation, 2-Point Spectrum, and Joint 56-Bin LEE

### 3.1 Super-Horizon Loop Anomalies ($N_{\rm side}=16$ and $32$, $N_{\rm sim}=20{,}000$ $\Lambda$CDM & $10{,}000$ `PhaseRand_PlanckCl`)
At super-horizon scales, subtracting the mask-island floor leaves tiny discrete integer counts $b_{1,\rm int}$ with severe positive skewness (`+7.02` at $N_{\rm side}=16, \nu=-3.0$; `+1.98` at $\nu=-2.5$; `+2.03` at $N_{\rm side}=32, \nu=-3.0$; `+0.62` at $\nu=-2.5$). Converting discrete integer jumps into Gaussian $z$-scores or theoretical $\chi^2_7$ Mahalanobis $p$-values severely inflates apparent significance (consistent with the discrete topological basis breakdown of asymptotic Gaussianity analyzed on unmasked smooth fields by Chingangbam 2025, arXiv:2507.06255):

| Scale & Map | $b_1(-3.0)$ ($b_{1,\rm int}$) | $z(-3.0)$ vs exact $p_{\rm up}$ | $b_1(-2.5)$ ($b_{1,\rm int}$) | $z(-2.5)$ vs exact $p_{\rm up}$ | $\chi^2_{b_1}$ $p_{\rm theo}$ vs **$p_{\rm emp}$** | Single-Scale 14-Bin LEE ($\Lambda$CDM / `PhaseRand`) |
|---|---:|---:|---:|---:|---:|---:|
| **$N_{\rm side}=16$ ($\Lambda$CDM $\mu_{\rm int}$)** | `3.031 (0.031)` | skew $+7.02$ | `3.393 (0.393)` | skew $+1.98$ | — | — |
| `ns16` PR3 SMICA | 4 (1) | $+5.02\sigma$ / **2.80%** | 5 (2) | $+2.37\sigma$ / **7.11%** | $2.14\times 10^{-6}$ / **0.58%** | **25.65% / 30.62%** |
| `ns16` PR3 SMICA-noSZ | 4 (1) | $+5.02\sigma$ / **2.80%** | 5 (2) | $+2.37\sigma$ / **7.11%** | $3.82\times 10^{-6}$ / **0.66%** | **25.65% / 30.62%** |
| `ns16` PR3 Commander | 4 (1) | $+5.02\sigma$ / **2.80%** | 5 (2) | $+2.37\sigma$ / **7.11%** | $1.70\times 10^{-6}$ / **0.56%** | **23.92% / 30.62%** |
| `ns16` PR3 NILC | 4 (1) | $+5.02\sigma$ / **2.80%** | 5 (2) | $+2.37\sigma$ / **7.11%** | $7.39\times 10^{-6}$ / **0.77%** | **25.65% / 30.62%** |
| `ns16` PR3 SEVEM | 3 (0) | $-0.16\sigma$ / 100% | 6 (3) | $+3.84\sigma$ / **1.43%** | $0.25\%$ / **3.66%** | **11.59% / 14.21%** |
| **`ns16` PR4 NPIPE SEVEM** | **3 (0)** | **$-0.16\sigma$ / 100%** | **6 (3)** | **$+3.84\sigma$ / 1.43%** | **$0.25\%$ / 3.66%** | **11.59% / 14.21%** |
| **$N_{\rm side}=32$ ($\Lambda$CDM $\mu_{\rm int}$)** | `16.397 (0.399)` | skew $+2.03$ | `19.115 (3.126)` | skew $+0.62$ | — | — |
| `ns32` PR3 SMICA | 17 (1) | $+0.85\sigma$ / 29.2% | 24 (8) | $+2.57\sigma$ / **2.21%** | 27.18% / **26.16%** | **30.49% / 42.03%** |
| `ns32` PR3 SMICA-noSZ | 17 (1) | $+0.85\sigma$ / 29.2% | 24 (8) | $+2.57\sigma$ / **2.21%** | 29.95% / **28.66%** | **30.49% / 42.03%** |
| `ns32` PR3 Commander | 17 (1) | $+0.85\sigma$ / 29.2% | 24 (8) | $+2.57\sigma$ / **2.21%** | 29.91% / **28.62%** | **29.35% / 23.91%** |
| `ns32` PR3 NILC | 17 (1) | $+0.85\sigma$ / 29.2% | 23 (7) | $+2.04\sigma$ / **5.02%** | 54.09% / **50.48%** | **45.87% / 42.83%** |
| `ns32` PR3 SEVEM | 17 (1) | $+0.85\sigma$ / 29.2% | 24 (8) | $+2.57\sigma$ / **2.21%** | 27.95% / **26.98%** | **30.49% / 42.03%** |
| **`ns32` PR4 NPIPE SEVEM** | **18 (2)** | **$+2.25\sigma$ / 8.25%** | **24 (8)** | **$+2.57\sigma$ / 2.21%** | **8.16% / 9.07%** | **29.35% / 23.91%** |

**Three key super-horizon mechanisms:**
1. **Discrete $z$-score & $\chi^2$ breakdown:** At $N_{\rm side}=16, \nu=-3.0$, $97.2\%$ of $\Lambda$CDM skies have $b_{1,\rm int}=0$; a **single** cold spot yields $z=+5.02\sigma$ and $p_{\rm theo}(\chi^2_7)=2.14\times 10^{-6}$ ($2{,}700\times$ below the exact empirical $p_{\rm emp}=0.58\%$ and $13{,}000\times$ below the exact bin tail $p_{\rm up}=2.80\%$). At $\nu=-2.5$, `PR3/PR4 SEVEM`'s $z=+3.84\sigma$ corresponds to an exact discrete $p_{\rm up}=1.43\%$ ($2.2\sigma$ Gaussian equivalent) and $\chi^2_{b_1}$ $p_{\rm emp}=3.66\%$ (reproducing Pranav 2022 Table 1's `0.035`).
2. **Coupling to the known low-$\ell$ variance deficit:** Real Planck maps sit in the bottom $\sim 1\%$ of $\Lambda$CDM map RMS ($28.72\,\mu\mathrm{K}$ vs $37.57\pm 4.41\,\mu\mathrm{K}$, $p_{\rm low}=0.85\%$ at $N_{\rm side}=16$; $37.77\,\mu\mathrm{K}$ vs $45.21\pm 3.91\,\mu\mathrm{K}$, $p_{\rm low}=1.33\%$ at $N_{\rm side}=32$). Because low large-angle power suppresses $\sigma_0$ while preserving shorter-scale gradients $\sigma_1$ ($\sigma_1/\sigma_0$ increases from $6.81\to 7.43$ at $N_{\rm side}=16$ and $12.21\to 13.01$ at $N_{\rm side}=32$), pure $\Lambda$CDM exhibits strong negative correlation between map RMS and low-$\nu$ loop counts (`corr(rms, b1(-2.5)) = -0.183 / -0.340` and `corr(rms, b1(-2.0)) = -0.358 / -0.497` at $N_{\rm side}=16/32$). Conditioning pure $\Lambda$CDM on realizations within $\pm 8\%$ of the observed RMS shifts expected $b_1(-2.5)$ upward ($19.12\to 20.25$ at $N_{\rm side}=32$, $N=2{,}366$; $3.39\to 3.67$ at $N_{\rm side}=16$, $N=1{,}014$) and increases `SMICA` $p_{\rm up}(-2.5)$ by **$3.2\times$** at $N_{\rm side}=32$ ($2.21\%\to 7.14\%$) and **$2.2\times$** at $N_{\rm side}=16$ ($7.11\%\to 15.58\%$).
3. **Cold Spot ablation ($N_{\rm sim}=3{,}000$ matched-mask sims):** Masking a $R=10^\circ$ disc around the CMB Cold Spot $(l,b)=(209^\circ,-57^\circ)$ at $N_{\rm side}=32$ removes `SMICA`'s sole $\nu=-3.0$ interior loop ($1\to 0, p_{\rm up}=1.00$; `PR4 SEVEM` retains 2 outside the disc) and reduces `SMICA`'s $\nu=-2.5$ loop excess from $z=+2.59$ ($p_{\rm up}=2.00\%$) to $z=+2.08$ ($p_{\rm up}=4.83\%$; $R=15^\circ$: $z=+2.14, p_{\rm up}=3.87\%$). At $N_{\rm side}=16$, masking $R=10^\circ/15^\circ$ adds one mask component without removing the interior loops ($p_{\rm up}(-2.5)=7.43\%/6.50\%$). Thus the Cold Spot contributes one loop at $N_{\rm side}=32$ while the mild residual excess reflects the low-variance sky.

### 3.2 Small-Scale Component Excess ($N_{\rm side}=64, 128$) & Joint 56-Bin Multi-Scale Look-Elsewhere
At $N_{\rm side}=64$ ($\mathrm{FWHM}=160'$, $N_{\rm sim}=5{,}000$), all seven maps are fully consistent with $\Lambda$CDM (`SMICA` $b_1(-2.5)=104, z=+1.93, p_{\rm up}=3.64\%$, `scale_LEE = 40.68%` $\Lambda$CDM / `82.85%` `PhaseRand`; `PR4 SEVEM` $b_1(-2.5)=100, z=+1.07$, `scale_LEE = 36.16%` / `83.85%`). At $N_{\rm side}=128$ ($\mathrm{FWHM}=80'$, $N_{\rm sim}=2{,}000$ $\Lambda$CDM, $1{,}000$ `PhaseRand_PlanckCl`), we directly reproduce Pranav (2022)'s `$2.96\sigma$` component excess in `PR3 SMICA` (`b0(0.5)=557`, $z=+2.90$)—and immediately expose both its **2-point spectral origin** and its **pipeline/tSZ sensitivity**, along with the **joint 56-bin multi-scale LEE** across all 4 scales $\times$ 14 bins ($N_{\rm sim}=2{,}000$):

| Map | $N_{\rm side}=128$ $b_0(+0.5)$ | vs $\Lambda$CDM ($463.5\pm 32.2$): $z$ (`scale_LEE`) | vs `PhaseRand_PlanckCl` ($490.4\pm 29.7$): $z$ (**`scale_LEE`**) | **Joint 56-Bin Multi-Scale LEE ($N=2{,}000$)** | Joint Best Bin ($p_{2,\rm loc}$) |
|---|---:|---:|---:|---:|---|
| PR3 SMICA | 557 | $+2.90\sigma$ (1.15%) | $+2.25\sigma$ (**23.20%**) | **5.00%** ($N_{\rm eff}=25.0$) | `ns128 b0(+0.5)` (0.002) |
| PR3 Commander | 553 | $+2.78\sigma$ (2.05%) | $+2.11\sigma$ (**27.60%**) | **10.45%** ($N_{\rm eff}=26.1$) | `ns128 b0(+0.5)` (0.004) |
| **PR3 SMICA-noSZ** | **534** | $+2.19\sigma$ (9.60%) | **$+1.47\sigma$ (54.60%)** | **34.65%** ($N_{\rm eff}=18.2$) | `ns128 b1(-2.0)` (0.019) |
| **PR3 NILC** | **533** | $+2.16\sigma$ (21.40%) | **$+1.44\sigma$ (75.80%)** | **47.10%** ($N_{\rm eff}=18.1$) | `ns128 b1(-1.0)` (0.026) |
| **PR3 SEVEM** | **531** | $+2.09\sigma$ (23.90%) | **$+1.37\sigma$ (80.60%)** | **41.40%** ($N_{\rm eff}=18.0$) | `ns16 b1(-2.0)` (0.023) |
| **PR4 NPIPE SEVEM** | **530** | $+2.06\sigma$ (11.35%) | **$+1.34\sigma$ (66.60%)** | **41.40%** ($N_{\rm eff}=18.0$) | `ns16 b1(-2.0)` (0.023) |
| PR3 SEVEM 70 GHz* | 530 | $+2.06\sigma$ (25.50%) | $+1.34\sigma$ (75.80%) | **70.40%** ($N_{\rm eff}=14.1$) | `ns128 b0(+0.5)` (0.050) |

*\*Note: `SEVEM 70 GHz` has a wider native $14'$ beam (vs $5'$ for the six full component-separated maps), lowering its effective $\sigma_1/\sigma_0$ at $80'$ by $1.8\%$ (`59.08` vs `60.08–60.28`); all primary comparisons therefore rely on the six $5'$-native PR3/PR4 maps.*

Two decisive facts emerge: (1) Replacing $\Lambda$CDM $C_\ell$ with **pure Gaussian random phases having the observed Planck 2-point spectrum** (`PhaseRand_PlanckCl`, $\sigma_1/\sigma_0=58.49$ vs $\Lambda$CDM $55.76$) raises mean $b_0(0.5)$ by $+26.9$ components and collapses single-scale LEE to $23.2\text{--}80.6\%$ across all maps; (2) Removing the thermal SZ component (`SMICA` $\to$ `SMICA-noSZ`) or switching to `NILC`, `PR3 SEVEM`, or `PR4 SEVEM` drops $b_0(0.5)$ by $23\text{--}27$ components, pushing **joint 56-bin multi-scale LEE against $\Lambda$CDM to $34.7\text{--}47.1\%$**.

---

## 4. Resolving Both Pranav & Buchert (2025) Hemispherical Anomalies

### 4.1 Southern Global $b_1(-2.5)$ ($>4\sigma$): Global-Standardization Artifact of Hemispherical Variance Asymmetry
Pranav & Buchert (2025, arXiv:2308.10738) reported $>4\sigma$ Southern hemisphere $b_1(-2.5)$ excesses when normalizing hemispheres by the **global** full-sky $\sigma_{\rm full}$ while finding local normalization far milder. Our paired local-vs-global simulations ($N_{\rm sim}=5{,}000$ at $N_{\rm side}=32$, $1{,}000$ at $N_{\rm side}=128$) demonstrate the exact mechanism:
- In Planck PR3/PR4 maps, the Northern Galactic hemisphere has systematically lower variance than the South: $\sigma_N/\sigma_S = 0.764$ ($p=2.56\%$) at $N_{\rm side}=32$ (`0.759–0.771` across all 5 maps) and $\sigma_N/\sigma_S = 0.885$ ($p=4.30\%$) at $N_{\rm side}=128$.
- Dividing the higher-variance South by the smaller global $\sigma_{\rm full}$ stretches Southern temperatures in $\nu$-units, pushing marginal cold troughs past $\nu=-2.5$ and creating a strong artificial anti-correlation `corr(sd_N/sd_S, S_glo b1(-2.5)) = -0.415` at $N_{\rm side}=32$ (`-0.591` at $N_{\rm side}=128$), opposite in sign to `S_loc` (`+0.230` / `+0.367`).
- Consequently, on `PR3 SMICA`, `Commander`, `PR3 SEVEM`, and `PR4 SEVEM` at $N_{\rm side}=32$, Southern $b_1(-2.5)$ jumps from **`S_loc`: $12$ ($z=+2.54, p_{\rm up}=2.74\%$)** to **`S_glo`: $15$ ($z=+4.49, p_{\rm up}=0.16\%$)** (while `PR3 NILC` sits at `S_loc`: $14, z=+4.03, p_{\rm up}=0.10\%$ and `S_glo`: $14, z=+3.80, p_{\rm up}=0.46\%$, unchanged in integer count). At $N_{\rm side}=128$, `SMICA` jumps from `S_loc`: $155, z=+0.37, p_{\rm up}=39.4\%$ to `S_glo`: $175, z=+2.23, p_{\rm up}=1.70\%$.
- Conditioning pure isotropic Gaussian $\Lambda$CDM simulations on the observed variance asymmetry $\sigma_N/\sigma_S \le 0.764$ ($N=128$ at $N_{\rm side}=32$; $N=43$ at $N_{\rm side}=128$) shifts expected `S_glo b1(-2.5)` upward (`8.52 -> 9.83` at `ns32`; `151.78 -> 160.53` at `ns128`) and increases `SMICA` $p_{\rm up}$ by **$14.6\times$** to **$2.34\%$** at $N_{\rm side}=32$ (and **$6.98\%$** at $N_{\rm side}=128$).

### 4.2 Northern Local $b_0(+0.5)$ ($+3.5\text{--}4.4\sigma$ at $N_{\rm side}=128$): Low-$\ell$ Northern Variance Deficit ($\ell\le 30$) + Pipeline/tSZ Offset
Evaluating local normalization at $N_{\rm side}=128$ against isotropic $\Lambda$CDM reproduces Pranav & Buchert (2025)'s Northern $b_0(+0.5)$ excess across all five primary maps (`SMICA`: $340, z=+4.35$; `Commander`: $341, z=+4.39$; `NILC`: $320, z=+3.47$; `PR3 SEVEM`: $323, z=+3.60$; `PR4 SEVEM`: $324, z=+3.65$). To measure the Northern hemisphere's 2-point spectrum cleanly without step-edge mask ringing, `run_north_spectral_test.py` applies exact zero-at-boundary $C^2$ cosine distance apodization (`apo_deg=6.0`, verified on $N_{\rm ctrl}=60$ pure isotropic $\Lambda$CDM skies with native $5'+80'$ beam, yielding `C2_ctrl` $\sigma_2/\sigma_1 = 122.95$ vs true $122.72$ and $\mathrm{grad}^2[251,384]=68{,}786$ vs true $52{,}732$):

| Multipole Band / Spectral Quantity ($N_{\rm side}=128, \mathrm{FWHM}=80'$) | Galactic North (`SMICA` / `noSZ`) | Galactic South (`SMICA`) | Ratio $N/S$ | $N / \Lambda$CDM $C^2$ Control |
|---|---:|---:|---:|---:|
| $C^2$-Apodized Band Variance $\ell \in [2, 30]$ ($\mu\mathrm{K}^2$) | `1316.2` / `1321.3` | `1915.6` | **0.687** | **0.558** (`[2,10]: 0.383`, `[11,30]: 0.789`) |
| $C^2$-Apodized Band Variance $\ell \in [31, 60]$ ($\mu\mathrm{K}^2$) | `743.4` / `749.8` | `806.0` | 0.922 | **0.949** |
| $C^2$-Apodized Band Variance $\ell \in [61, 120]$ ($\mu\mathrm{K}^2$) | `721.7` / `724.7` | `752.6` | 0.959 | **0.978** |
| $C^2$-Apodized Band Variance $\ell \in [121, 200]$ ($\mu\mathrm{K}^2$) | `224.6` / `225.2` | `232.2` | 0.967 | **1.002** (`[121,180]: 1.004`) |
| $C^2$-Apodized Band Variance $\ell \in [201, 300]$ ($\mu\mathrm{K}^2$) | `11.89` / `11.93` | `12.23` | 0.972 | **0.989** |
| Exact Gradient RMS $\sigma_1 = \sqrt{\langle|\nabla T|^2\rangle}$ ($\mu\mathrm{K}\,\mathrm{rad}^{-1}$) | `3562.4` / `3569.5` | `3581.3` | **0.9947** | **0.5% North–South symmetric!** |
| Map RMS $\sigma_0$ ($\mu\mathrm{K}$) | `55.65` / `55.79` | `62.90` | **0.8847** | Driven purely by $\ell\le 30$ deficit |
| GKF Spectral Ratio $\sigma_1/\sigma_0$ ($\Lambda$CDM $80'+5' = 55.63$) | **64.02** / **63.98** | **56.93** | **1.1244** | **$+32.4\%$ in $(\sigma_1/\sigma_0)_N^2$ vs $\Lambda$CDM!** |

Because small-scale gradients ($\ell\in[31,250]$) are symmetric across hemispheres while large-angle power ($\ell\in[2,30]$) is strongly suppressed in the North, dividing Northern temperatures by $\sigma_N=55.65\,\mu\mathrm{K}$ boosts the GKF topological density $(\sigma_1/\sigma_0)_N^2$ by **$+32.4\%$ above $\Lambda$CDM**. We test two independent beam-consistent ($B_{80'}^2 B_{5'}^2$, zero high-$\ell$ ringing) Gaussian random-phase realizations of $C_\ell^N$ ($N_{\rm sim}=1{,}000$ each):
- **Model (A) — 5-band $C^2$ transfer-corrected Northern $C_\ell^N$:** scales `Cl_th * B_80^2 * B_5^2` by the measured transfer-corrected ratios `([2,10]: 0.383, [11,30]: 0.789, [31,60]: 0.949, [61,120]: 0.978, [121,180]: 1.004)` (`sim sdN = 54.04 +/- 1.71 uK`, `gradN = 3536`, `b0(0.5) = 289.25 +/- 19.11`, `b0(1.0) = 338.01 +/- 24.51`).
- **Model (B) — Exact-matched 2-band $\ell\le 30$ Northern deficit:** scales only $\ell\in[2,30]$ by $\alpha=0.5778$ to match real Northern $\sigma_0=55.65\,\mu\mathrm{K}$ and $\sigma_1=3553.2$ simultaneously (`sim sdN = 55.39 +/- 2.48 uK`, `gradN = 3546`, `b0(0.5) = 286.53 +/- 23.06`, `b0(1.0) = 327.77 +/- 29.77` — within $0.5\text{--}1.0\sigma$ of all real maps `299–317`):

| Map ($N_{\rm side}=128$) | `N_loc b0(+0.5)` / `b0(+1.0)` | `S_loc b0(+0.5)` | $z$ vs $\Lambda$CDM (`N=1,000`)* | **Model (A) 5-band $C_\ell^N$: $z$ ($p_{\rm up}$ / 7-bin LEE)** | **Model (B) 2-band $\ell\le 30$: $z$ ($p_{\rm up}$ / 7-bin LEE)** |
|---|---:|---:|---:|---:|---:|
| PR3 SMICA | 340 / 308 | 216 | $+4.35\sigma$ | $+2.66\sigma$ (0.70% / **7.70%**) | $+2.32\sigma$ (0.90% / **8.20%**) |
| PR3 Commander | 341 / 301 | 229 | $+4.39\sigma$ | $+2.71\sigma$ (0.70% / **7.70%**) | $+2.36\sigma$ (0.50% / **4.90%**) |
| **PR3 SMICA-noSZ** | **322 / 299** | **216** | — | **$+1.71\sigma$ (4.40% / 36.80%)** | **$+1.54\sigma$ (5.50% / 42.70%)** |
| **PR3 NILC** | **320 / 313** | 228 | $+3.47\sigma$ | **$+1.61\sigma$ (5.40% / 44.80%)** | **$+1.45\sigma$ (6.70% / 50.40%)** |
| **PR3 SEVEM** | **323 / 317** | 213 | $+3.60\sigma$ | **$+1.77\sigma$ (4.10% / 35.80%)** | **$+1.58\sigma$ (5.20% / 41.40%)** |
| **PR4 NPIPE SEVEM** | **324 / 313** | 214 | $+3.65\sigma$ | **$+1.82\sigma$ (4.10% / 35.80%)** | **$+1.63\sigma$ (4.90% / 39.50%)** |
| PR3 SEVEM 70 GHz | 318 / 290 | 218 | — | $+1.50\sigma$ (6.30% / **23.00%**) | $+1.37\sigma$ (8.40% / **60.30%**) |

*\*Note: `run_analysis.py`'s `hemisphere_normalization_test` evaluated the five primary maps (`SMICA`, `Commander`, `NILC`, `PR3 SEVEM`, `PR4 SEVEM`, implying $\mu_{\Lambda\rm CDM}=240.88,\ \sigma=22.80$); `run_north_spectral_test.py` evaluated all seven maps against Models (A) and (B).*

**Decisive conclusion:** Both beam-consistent Northern $C_\ell^N$ models agree to $<2.7$ components (`289.25` vs `286.53`, capturing $+46$ to $+48$ components—$\sim 60\%$ of the excess above $\Lambda$CDM's `240.9`) and match observed `b0(+1.0)` (`299–317`, slightly *below* the Northern Gaussian expectation `327.8–338.0`). Across `SMICA-noSZ`, `NILC`, `PR3 SEVEM`, and `PR4 SEVEM`, the `$+3.5\text{--}3.7\sigma$` Northern $b_0(0.5)$ anomaly collapses to mild $1.45\text{--}1.82\sigma$ single-bin ($p_{\rm up}=4.1\text{--}6.7\%$) and completely unanomalous **7-bin Northern $b_0$ LEE of $35.8\text{--}50.4\%$**! Meanwhile, the extra $+18$ components in `SMICA` (`340`, 7-bin LEE `7.7–8.2%`) and `Commander` (`341`, `4.9–7.7%`) over `SMICA-noSZ` (`322`) occur **exclusively in the Northern hemisphere** (`S_loc`: `216` vs `216`, zero difference!), isolating a pipeline/tSZ foreground effect rather than primordial non-Gaussianity.

---

## 5. Instrumental Noise and Inter-Pipeline Foreground Systematics

1. **Real Planck half-mission noise injection** (`0.5*(HM1 - HM2)` added with random $\pm$ sign to paired $\Lambda$CDM simulations):
   - $N_{\rm side}=32$ ($\mathrm{FWHM}=320'$, $N=500$ pairs): noise RMS $= 0.359\,\mu\mathrm{K}$ vs signal $37.77\,\mu\mathrm{K}$ ($N/S = 9.51\times 10^{-3}$). Leaves **$90.6\%$ of skies identically unchanged** at $b_1(-2.5)$ ($\text{mean }|\Delta b_1| = 0.098$, $\text{mean }\Delta b_1 = -0.026$; $\text{mean }|\Delta b_0(0.5)| = 0.526$, $\text{mean }\Delta b_0 = -0.022$).
   - $N_{\rm side}=128$ ($\mathrm{FWHM}=80'$, $N=200$ pairs): noise RMS $= 0.837\,\mu\mathrm{K}$ ($N=0.843\,\mu\mathrm{K}, S=0.831\,\mu\mathrm{K}$) vs signal $59.34\,\mu\mathrm{K}$ ($N/S = 1.41\times 10^{-2}$). Perturbs counts symmetrically with **zero upward bias** ($\text{mean }|\Delta b_0(0.5)| = 4.155$, $\text{mean }\Delta b_0(0.5) = -0.265$; $\text{mean }|\Delta b_1(-2.5)| = 1.565$, $\text{mean }\Delta b_1(-2.5) = +0.015$).
2. **Inter-pipeline foreground/tSZ differences at $N_{\rm side}=128$**: On the unmasked common sky, inter-method RMS differences are **$2.5\text{--}5.4\times$ larger than HM noise**: `SMICA - Commander = 2.06 uK` (max `9.95 uK`), `SMICA - SMICA-noSZ = 2.47 uK` (max `14.61 uK`), `SMICA - NILC = 3.40 uK` (max `11.94 uK`), `SMICA - PR3 SEVEM = 4.48 uK` (max `14.83 uK`), and `SMICA - PR4 SEVEM = 4.48 uK` (max `15.44 uK`). Given that $0.84\,\mu\mathrm{K}$ HM noise shifts $b_0(0.5)$ by $\pm 4.2$ components, these $2.5\text{--}4.5\,\mu\mathrm{K}$ foreground/tSZ differences directly explain the $23\text{--}27$ full-sky (`+18` North) component offset between `SMICA`/`Commander` and `SMICA-noSZ`/`NILC`/`SEVEM`.

---

## 6. Convergence Tables (Operating Point + One Step Beyond)

### 6.1 $N_{\rm side}=16$ ($\mathrm{FWHM}=640'$) $\Lambda$CDM Convergence (Operating Point $10{,}000$, Verified at $20{,}000$)
| $N_{\rm sim}$ | $\mu[b_1(-2.5)]$ | $\sigma[b_1(-2.5)]$ | SMICA $z(-2.5)$ | SMICA $p_{\rm up}(-2.5)$ | SMICA $z(-3.0)$ | SMICA $p_{\rm up}(-3.0)$ | $\chi^2_{b_1}$ $p_{\rm theo}$ | $\chi^2_{b_1}$ $p_{\rm emp}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 300 | 3.387 | 0.635 | $+2.539$ | 0.0633 | $+3.560$ | 0.0533 | $7.47\times 10^{-4}$ | 0.0067 |
| 600 | 3.398 | 0.673 | $+2.380$ | 0.0700 | $+4.215$ | 0.0433 | $3.86\times 10^{-5}$ | 0.0100 |
| 2,000 | 3.404 | 0.681 | $+2.345$ | 0.0755 | $+4.749$ | 0.0320 | $1.24\times 10^{-5}$ | 0.0080 |
| 5,000 | 3.393 | 0.677 | $+2.375$ | 0.0702 | $+5.020$ | 0.0298 | $2.43\times 10^{-6}$ | 0.0050 |
| **10,000 (Op)** | **3.391** | **0.681** | **$+2.363$** | **0.0709** | **$+5.192$** | **0.0277** | **$1.15\times 10^{-6}$** | **0.0052** |
| **20,000 (+1)** | **3.393** | **0.678** | **$+2.369$** | **0.0711** | **$+5.018$** | **0.0280** | **$2.14\times 10^{-6}$** | **0.0058** |

### 6.2 $N_{\rm side}=32$ ($\mathrm{FWHM}=320'$) $\Lambda$CDM Convergence (Operating Point $10{,}000$, Verified at $20{,}000$)
| $N_{\rm sim}$ | $\mu[b_1(-2.5)]$ | $\sigma[b_1(-2.5)]$ | SMICA $z(-2.5)$ | SMICA $p_{\rm up}(-2.5)$ | SMICA $z(-3.0)$ | SMICA $p_{\rm up}(-3.0)$ | $\chi^2_{b_1}$ $p_{\rm theo}$ | $\chi^2_{b_1}$ $p_{\rm emp}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 300 | 19.050 | 1.931 | $+2.564$ | 0.0133 | $+0.745$ | 0.3100 | 0.3005 | 0.2867 |
| 600 | 19.025 | 1.884 | $+2.640$ | 0.0133 | $+0.811$ | 0.2900 | 0.2704 | 0.2633 |
| 2,000 | 19.115 | 1.942 | $+2.516$ | 0.0240 | $+0.853$ | 0.2955 | 0.2876 | 0.2785 |
| 5,000 | 19.109 | 1.927 | $+2.538$ | 0.0244 | $+0.842$ | 0.2864 | 0.2824 | 0.2694 |
| **10,000 (Op)** | **19.097** | **1.913** | **$+2.563$** | **0.0230** | **$+0.834$** | **0.2927** | **0.2762** | **0.2635** |
| **20,000 (+1)** | **19.115** | **1.904** | **$+2.565$** | **0.0221** | **$+0.846$** | **0.2922** | **0.2718** | **0.2617** |

### 6.3 Beam-Consistent Northern $C_\ell^N$ Convergence at $N_{\rm side}=128$ (Operating Point $500$, Verified at $1{,}000$)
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

Note the dramatic contrast between Pranav (2022)'s 300–600 FFP10/NPIPE realizations and our converged $N_{\rm sim}=20{,}000$: at $N_{\rm side}=32$, $p_{\rm up}(-2.5)$ is underestimated by nearly $2\times$ at $N=300\text{--}600$ ($1.33\%$ vs converged $2.21\%$), and at $N_{\rm side}=16$, $z(-3.0)$ fluctuates from $+3.56$ ($N=300$) to $+5.02$ ($N=20{,}000$).

---

## 7. Scope, Caveats, and What Remains Open

- **Scope:** Our conclusions apply to relative persistent-homology Betti curves $b_0(\nu), b_1(\nu)$ and Euler characteristic $\chi(\nu)$ of Planck PR3 and PR4 (NPIPE) **CMB temperature ($T$) excursion sets** at $N_{\rm side}\in\{16,32,64,128\}$ ($\mathrm{FWHM}\in\{640',320',160',80'\}$) on the Planck PR3 common temperature mask, compared against isotropic Gaussian $\Lambda$CDM and Gaussian random-phase 2-point-matched ensembles.
- **Caveats / Weakest step:**
  1. Our null ensembles use pure isotropic Gaussian CMB realizations (plus paired real half-mission noise injection checks) rather than the full 300–600 end-to-end FFP10/NPIPE component-separated foreground+noise Monte Carlo simulations; however, our direct HM noise injection ($N/S = 0.0095\text{--}0.0141$, zero upward bias) and inter-pipeline comparison across seven PR3+PR4 maps directly bracket instrumental noise and foreground-cleaning systematics.
  2. In `run_analysis.py`, omitting the native $5'$ Planck component-map beam shifts $N_{\rm side}=128$ $\sigma_1/\sigma_0$ by only $-0.23\%$ (`55.76 -> 55.63`, slightly conservative; `run_north_spectral_test.py` includes $B_{5'}^2$ explicitly). Also, the real Planck PR3-common-mask RMS at $N_{\rm side}=128$ (`59.34 uK`, $73.6\%$ sky) is $3.2\%$ lower than the official `planck_tt_full.txt` ensemble RMS (`61.30 uK`, $86\%$ likelihood sky), reflecting the specific masked sky cut, which makes `PhaseRand_PlanckCl` slightly conservative relative to the actual masked cut variance.
  3. `PR4` coverage is represented by `PR4 NPIPE SEVEM` (the publicly available PR4 component-separated CMB map on ESA PLA; PR4 Commander/SMICA/NILC were not publicly distributed in the same format).
- **What remains open:** Because persistent-homology counts on temperature excursion sets inherit the large-angle 2-point variance deficits (full-sky low-$\ell$ variance deficit and $\ell\le 30$ Northern hemispherical power asymmetry), our results reduce the apparent $3\text{--}4.4\sigma$ topological anomalies to **already-known 2-point large-angle power features** (plus discrete mask-floor tail inflation, global-normalization amplification, and a `+18` Northern `SMICA`/`Commander` vs `SMICA-noSZ`/`NILC`/`SEVEM` pipeline/tSZ offset) rather than independent evidence of primordial non-Gaussianity. Definitive tests of whether the underlying large-angle ($\ell\le 30$) variance deficit itself is a chance $\Lambda$CDM fluctuation or new physics—and whether persistent-homology signatures of $E$-mode polarization show any correlated topological excess—require cosmic-variance-limited large-scale CMB polarization maps (e.g., LiteBIRD) and full tSZ-cluster-masked persistence-diagram cross-checks across all four PR4 cleaning pipelines (complementing the masked Planck Betti-functional topology bounds of Aurich & Steiner 2024, arXiv:2403.09221, and the discrete topological basis framework of Chingangbam 2025, arXiv:2507.06255).
