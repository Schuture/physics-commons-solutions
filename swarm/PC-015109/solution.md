# PC-015109: Large-Angle $E$-Mode and Temperature–Polarization Correlations on the Observed CMB Sky

## 1. Executive Summary and Verdict

**Verdict (proposed): `partial`** — *we quantitatively answer the open question on public Planck PR3 and PR4 (NPIPE) maps using exact $T$-conditioned Gaussian Constrained Realizations (GCRs), accounting for split-calibrated noise, foreground cleaning, and sky coverage. We classify the verdict as `partial` rather than `result` because (a) end-to-end PR3 FFP10 / PR4 NPIPE correlated-systematics simulation ensembles could not be kept under the shared disk quota (producing a ~25× tail gap vs. `2206.05920` on PR3 local $\hat{E}$), (b) no official PR4 `TE` covariance is published and `SEVEM`/`SRoll2`/`BeyondPlanck`/`Cosmoglobe`/`WMAP` are excluded, (c) `TE` shows strong sky-cut sensitivity (`18.0–89.3%` GCR) alongside a mild quadrupole-excluded PR4 `EE_scal_3_32` suppression (`94.0–97.4%` GCR), and (d) Planck's polarization noise leaves the primordial fluke hypothesis unresolved.*

**Short answer.** Across public Planck PR3 component-separated half-mission (HM) cross-spectra (`SMICA`, `Commander`, `NILC`) and foreground-cleaned Planck PR4/NPIPE HFI `100×143` ringhalf cross-spectra (plus an independent cross-check against the official PR4 Lollipop $EE$ spectrum and covariance), **neither $S_{1/2}^{EE}(2\ldots 32)$ nor $S_{1/2}^{TE}(2\ldots 32)$ exhibits a statistically significant lack-of-correlation anomaly once conditioned on the observed Planck $T$ map** — in contrast to $S_{1/2}^{TT}(2\ldots 30)$, which lies at `97.9–99.1%` PTE unconstrained (`PTE` $\equiv P(S_{1/2}^{\rm sim} > S_{1/2}^{\rm obs})$, so **high PTE = suppressed correlation**):

1. **Scalar $E$-mode statistic $S_{1/2}^{EE}(2\ldots 32)$:** On PR3 HM maps, $S_{1/2}^{EE}$ actually shows **excess** power (`0.00–3.55%` unconstrained; `0.00–1.28%` $T$-conditioned GCR), driven by the well-known PR3 residual $\ell=2$ polarization systematic ($C_2^{EE} = 0.076\text{–}0.220\ \mu\mathrm{K}^2$ vs. Planck 2018 R3.01 $\Lambda$CDM $0.0309 \times 2\pi/6 \approx 0.0323\ \mu\mathrm{K}^2$; `D_l^BB` is also systematically positive across $\ell=2\ldots 8$ on all three PR3 maps). On cleaner **PR4 `100×143`** (`353` dust + `030` synchrotron template-cleaned), that $\ell=2$ excess vanishes and $S_{1/2}^{EE}(2\ldots 32)$ is consistent with $\Lambda$CDM: `68.0%` unc / `58.8%` GCR (`common`, $f_{\rm sky,P}=0.636$) and `36.4%` unc / `28.2%` GCR (`lollipop`, $f_{\rm sky,P}=0.414$). The official **PR4 Lollipop $EE$ spectrum** confirms this (`70.6%` Gaussian cov; `60.0%` approx. $\chi^2$+noise).
   - **Notable quadrupole caveat ($S_{1/2}^{EE}(3\ldots 32)$):** Removing the $\ell=2$ reionization quadrupole shifts PR3 to ordinary values (`26.8–41.5%` GCR), **but reveals a mild suppression on PR4 `100×143`**: `94.6%` unc / `94.0%` GCR (`common`, $S_{1/2}=2.97\times 10^{-6}\ \mu\mathrm{K}^4$) and `98.0%` unc / `97.4%` GCR (`lollipop`, $S_{1/2}=2.56\times 10^{-6}\ \mu\mathrm{K}^4$), echoed by the official PR4 Lollipop $EE$ spectrum (`95.5%` Gaussian cov; `92.6%` approx. $\chi^2$+noise, $S_{1/2}=5.57\times 10^{-6}\ \mu\mathrm{K}^4$).
   - **Local $\hat{E}$-mode convention $S_{1/2}^{\hat{E}\hat{E}}(3\ldots 10)$** (`2012.00024`, `2206.05920`): On PR4 `100×143`, there is no suppression (`12.53 uK^4`, `27.4%` GCR on `common`; `11.31 uK^4`, `67.5%` GCR on `lollipop`; official Lollipop `10.184 uK^4`, `63.4%` Gaussian / `62.9%` approx. $\chi^2$+noise). Contrast with SRoll2 (`2012.00024` Table 1), which reports `1.25 uK^4` (`99.5%` constrained, `99.6%` unc) on HFI `100×143` ($f_{\rm sky}=0.50$): the local estimator heavily weights $\ell=7\ldots 10$, where Lollipop's published covariance variance is `7.4–30.9×` full-sky CV (`~3.0–12.8×` cut-sky CV at $f_{\rm sky}=0.4144$), making $S_{1/2}^{\hat{E}\hat{E}}(3\ldots 10)$ strongly sensitive to mapmaking, noise, and residual systematics between SRoll2 and PR4. On PR3, split-map noise alone underestimates correlated FFP10 systematic variance, producing apparent excesses (`0.07–8.85%` GCR vs. `2206.05920`'s `24.0%` unc / `19.6%` constrained on `SMICA`).
2. **Temperature–polarization statistic $S_{1/2}^{TE}(2\ldots 32)$:** Relative to **unconstrained** $\Lambda$CDM, four of five analyses sit in the mild-suppression tail (`94.3–97.9%`; `Commander` sits at `75.3%`). **Conditioning on the quiet observed Planck $T$ map lowers the expected median $\log_{10} S_{1/2}^{TE}$ by $0.45\text{–}0.54\text{ dex}$** (`SMICA 0.465`, `Comm 0.451`, `NILC 0.463`, `PR4 common 0.540`, `PR4 lollipop 0.520`; because $\rho(\log_{10} S_{1/2}^{TT}, \log_{10} S_{1/2}^{TE}) = 0.50\text{–}0.53$), pulling every single pipeline into the normal range of $T$-conditioned $\Lambda$CDM: **`80.9–89.3%`** GCR on `SMICA` (`82.5%`), `NILC` (`89.0%`), `PR4 common` (`80.9%`), and `PR4 lollipop` (`89.3%`), and **`38.0%`** on `Commander`.
   - On the **pre-specified LiteBIRD window** $(62^\circ, 105^\circ)$ from `2508.16451` Table 1, all five analyses are fully typical: **`25.4–66.3%`** GCR (`SMICA` `51.8%`, `Commander` `25.4%`, `NILC` `66.3%`, `PR4 common` `52.3%`, `PR4 lollipop` `61.7%`).
   - $S_{1/2}^{TQ}(2\ldots 32)$ tracks $S_{1/2}^{TE}(2\ldots 32)$ closely (`81.5–88.7%` GCR on `SMICA`, `NILC`, `PR4`; `36.7%` `Commander`).
   - **Sky-coverage sensitivity:** On `SMICA HM`, $S_{1/2}^{TE}(2\ldots 32)$ GCR shifts strongly with mask geometry — from `18.0%` (`common+gal30`, $f_{\rm sky,P}=0.409$) and `30.5%` (`common+gal20`, `0.506`) to `82.5%` (`hm_common`, `0.559`) and `84.7%` (`hm_common∩lollipop`, `0.375`), confirming and quantifying the mask sensitivity noted in `2604.20699` Sec. 4.2.

**Scope and statistical power caveat.** Even for a noiseless cosmic-variance-limited sky (`common` mask), the 99% fluke-rejection probability is only `3.45%` for $S_{1/2}^{EE}(2\ldots 32)$, `0.75%` for $S_{1/2}^{\hat{E}\hat{E}}(3\ldots 10)$, `42.9%` for $S_{1/2}^{TE}(2\ldots 32)$, and `45.8%` for $S_{1/2}^{TQ}(2\ldots 32)$ (with Planck SMICA noise: `2.39%`, `1.00%`, `33.4%`, `37.3%`). Thus while the *observed Planck sky* shows no statistically significant lack-of-correlation anomaly in $S_{1/2}^{EE}(2\ldots 32)$ or $S_{1/2}^{TE}(2\ldots 32)$ conditioned on $T$, Planck's noise and the irreducible cosmic variance of the uncorrelated $E$ modes leave the primordial fluke hypothesis unresolved (consistent with `2508.16451`).

---

## 2. Exact Definitions and Literature Conventions

For fields $X, Y \in \{T, E, \hat{E}, Q_r, U_r\}$, the general angular lack-of-correlation statistic over $[\theta_1, \theta_2]$ (default $\theta_1 = 60^\circ, \theta_2 = 180^\circ$, i.e. $x_1 = -1, x_2 = 1/2$) is:

$$S_{1/2}^{XY}(\theta_1,\theta_2) \equiv \int_{\cos\theta_2}^{\cos\theta_1} \left[C^{XY}(\arccos x)\right]^2 \, dx = \mathbf{c}_{XY}^\top \, M^{XY}(\ell_{\min},\ell_{\max}; x_1, x_2) \, \mathbf{c}_{XY}.$$

Two inequivalent definitions of "$E$-mode $S_{1/2}^{EE}$" exist in the four cited sources; we compute and report **both** explicitly:

| Statistic | Two-point function $C^{XY}(\theta)$ | Multipole range | Literature source | Convergence in $\ell_{\max}$ |
| :--- | :--- | :--- | :--- | :--- |
| $S_{1/2}^{TT}$ | $\sum_\ell \frac{2\ell+1}{4\pi} C_\ell^{TT} P_\ell(x)$ | $\ell = 2\ldots 30$ | `2206.05920`, `1906.02552` | Convergent |
| **Scalar** $S_{1/2}^{EE}$ | $\sum_\ell \frac{2\ell+1}{4\pi} C_\ell^{EE} P_\ell(x)$ | $\ell = 2\ldots 32$ (and $3\ldots 32$) | `2508.16451` Eqs. 17–18; `2604.20699` Eqs. 16–17 | Convergent by $\ell_{\max}\approx 10\text{–}15$ |
| **Local** $S_{1/2}^{\hat{E}\hat{E}}$ | $\sum_\ell \frac{2\ell+1}{4\pi}\frac{(\ell+2)!}{(\ell-2)!} C_\ell^{EE} P_\ell(x)$ | $\ell = 3\ldots 10$ (and $2\ldots 10$) | `2012.00024` Eqs. 24–25; `2206.05920` Eq. 11 | **Non-convergent** ($\propto \ell_{\max}^4$) |
| $S_{1/2}^{TE}$ | $\sum_\ell \frac{2\ell+1}{4\pi} C_\ell^{TE} P_\ell(x)$ | $\ell = 2\ldots 32$; window $(62^\circ,105^\circ)$ | `2508.16451` Table 1; `2604.20699` Eq. 18 | Convergent by $\ell_{\max}\approx 20\text{–}32$ |
| $S_{1/2}^{TQ}$ | $-\sum_\ell \frac{2\ell+1}{4\pi}\sqrt{\frac{(\ell-2)!}{(\ell+2)!}} C_\ell^{TE} P_\ell^2(x)$ | $\ell = 2\ldots 32$; window $(68^\circ,126^\circ)$ | `2508.16451` Table 1; `1906.02552` | Convergent by $\ell_{\max}\approx 20\text{–}32$ |
| Pixel-space $S_{1/2}^{TT,QQ,UU,TQ,TU}$ | Direct pair-averaged pixel products in local rotated $(Q_r, U_r)$ basis | Beam-smoothed `Nside=16`, $640'$ | `1906.02552` Sec. 6.1, Tables 11–12 | Fixed smoothing |

All spectra are in **$\mu\mathrm{K}_{\rm CMB}^2$**, so all $S_{1/2}^{XY}$ values are in **$\mu\mathrm{K}_{\rm CMB}^4$**. (Note: Planck R3.01 theory/bandpower files tabulate $D_\ell = \ell(\ell+1)C_\ell / (2\pi)$, converted to $C_\ell$ before forming $S_{1/2}$; PR4 Lollipop `cl_lolEB_NPIPE.dat` and its fiducial file already tabulate $C_\ell^{EE}$ in $\mu\mathrm{K}_{\rm CMB}^2$ — verified at $\ell=2$: `fid = 0.03634`, `R3.01 theory = 0.03088 × 2π/6 = 0.03234`, consistent with Lollipop's slightly higher $\tau\approx 0.058$ vs. R3.01 $\tau=0.0544$.)

**PTE sign convention:** Throughout this work, $\mathrm{PTE} \equiv 100\% \times P(S_{1/2}^{\rm sim} > S_{1/2}^{\rm obs})$, matching `2206.05920`, `2012.00024`, and `1906.02552` Table 12. High PTE ($\to 100\%$) means **suppressed / unusually small** large-angle correlation; low PTE ($\to 0\%$) means **excess** large-angle correlation. Uncertainties quoted as `± SE` are binomial MC standard errors $\sqrt{p(1-p)/N_{\rm sim}}$ (or $100\%/N_{\rm sim}$ when $p\in\{0,1\}$).

**Note on `2012.00024` Eq. 20a:** In implementing the $Q/U$ angular-correlation matrices `s12_qu_matrices` in [gcr_and_tests.py](file://gcr_and_tests.py#L91-L120), we identified a typographical error in `2012.00024` Eq. (20a) (`paper_2012.00024.txt` line 198), which prints $\frac{\ell(\ell+1)}{2} \mathcal{P}_\ell^m(\cos\theta)$ inside $G^+_{\ell m}$; the exact Zaldarriaga–Seljak / Kamionkowski formula requires $\frac{\ell(\ell-1)}{2}\mathcal{P}_\ell^m(\cos\theta)$, verified to $1.0\times 10^{-17}$ against Wigner $d^2_{2,\pm 2}(\theta)$ (Section 5).

---

## 3. Data Provenance, Preprocessing, and Foreground Cleaning

No huge raw Planck FITS files are bundled in `submission/PC-015109/` (total folder size: `25 MB`). Instead, [download_maps.py](file://download_maps.py) verifies FITS headers (`K_CMB` $\to 10^6\,\mu\mathrm{K}_{\rm CMB}$, `NESTED` $\to$ `RING`, `n_bad_t = n_bad_p = 0`), deconvolves each map's beam up to $\ell_{\max}=96$, and stores compact `.npz` $a_{\ell m}$ archives (~0.77–1.68 MB each) in [data/maps/](file://data/maps/). Complete URLs, byte sizes, and SHA-256 checksums are recorded in [maps_pr3_manifest.json](file://data/maps_pr3_manifest.json), [maps_pr4_manifest.json](file://data/maps_pr4_manifest.json), and [masks_manifest.json](file://data/masks_manifest.json).

### 3.1 Downloaded maps (17 compact `.npz` archives)

| Group | Map IDs | Source archive | Raw bytes (each) | Input $N_{\rm side}$ / FWHM | SHA-256 (first 16 hex) |
| :--- | :--- | :--- | ---: | :--- | :--- |
| PR3 SMICA | `full`, `hm1`, `hm2` | IRSA `release_3/.../cmb/` | `2,013,312,960` / `603,990,720` | `2048` / `5.0'` | `60952c64...`, `73633820...`, `0a4dc860...` |
| PR3 Commander | `full`, `hm1`, `hm2` | IRSA `release_3/.../cmb/` | `1,610,660,160` / `603,990,720` | `2048` / `5.0'` | `fe0332e6...`, `060dac34...`, `712022ff...` |
| PR3 NILC | `full`, `hm1`, `hm2` | IRSA `release_3/.../cmb/` | `1,610,660,160` / `603,990,720` | `2048` / `5.0'` | `8f9a8533...`, `795f03c1...`, `29b928ef...` |
| PR4 HFI 100 | `rh1`, `rh2` | NERSC `planck2020/.../Single-frequency/` | `2,013,275,520` | `2048` / `9.68'` | `87ec2d6a...`, `bae6531e...` |
| PR4 HFI 143 | `rh1`, `rh2` | NERSC `planck2020/.../Single-frequency/` | `2,013,275,520` | `2048` / `7.30'` | `1c54927e...`, `8aa2e661...` |
| PR4 HFI 353 | `rh1`, `rh2` | NERSC `planck2020/.../Single-frequency/` | `2,013,275,520` | `2048` / `4.94'` | `e02064e3...`, `d8ec8a16...` |
| PR4 LFI 030 | `rh1`, `rh2` | NERSC `planck2020/.../Single-frequency/` | `503,326,080` | `1024` / `32.29'` | `339b0412...`, `b94e8354...` |

*Unavailable products / exclusions:* `pr3_sevem_full` returned a 102-byte PLA proprietary-rights error and was excluded. `sroll20.ias.u-psud.fr` timed out, `lambda.gsfc.nasa.gov/data/map/dr5/skymaps/9yr/raw/` returned HTTP 403, and `beyondplanck.science/products/release2/` returned HTTP 404. **Shared disk-quota constraint:** Raw FFP10 noise simulation maps (`96 GB`) and `raw_irsa` (`6 GB`) were deleted by run operators ([RAW_DATA_DELETED.txt](file://.tmp/PC-015109/RAW_DATA_DELETED.txt)) with instructions not to re-download raw simulations and to keep total problem storage `< 2 GB`; our final footprint is `25 MB` (`submission/`) + `67 MB` (`.tmp/`). The unused `digest_ffp10.py` script has been removed.

### 3.2 Masks and official reference products

[prep_masks.py](file://prep_masks.py) downgrades the five Planck PR3 `Nside=2048` masks from PLA (`COM_Mask_CMB-{common-Mask-Int,common-Mask-Pol,HM-Misspix-Mask-Int,HM-Misspix-Mask-Pol,Inpainting-Mask-Int}_2048_R3.00.fits`, each `201,335,040` bytes; exact SHA-256 in [masks_manifest.json](file://data/masks_manifest.json)) using Gaussian smoothing `FWHM = 1280', 640', 320', 160'` and threshold `0.9` at `Nside = 8, 16, 32, 64`, plus Galactic latitude cuts $|b| > 10^\circ, 20^\circ, 30^\circ$ and the NERSC PR4 Lollipop mask (`mask_PR4_Lollipop_ns16.fits`, `20,160` bytes, SHA-256 `7d7df63e...`, $f_{\rm sky}=0.4144$).

Resulting sky fractions $f_{\rm sky}$:

| Mask | `Nside=8` | `Nside=16` | `Nside=32` | `Nside=64` | Input `Nside=2048` |
| :--- | :---: | :---: | :---: | :---: | :---: |
| `common_int` | `0.5521` | `0.6449` | `0.6877` | `0.7131` | `0.7794` |
| `common_pol` | `0.5456` | `0.6357` | `0.6947` | `0.7238` | `0.7814` |
| `hm_common_int` | `0.4596` | `0.5615` | `0.6205` | `0.6540` | — |
| `hm_common_pol` | `0.4531` | `0.5592` | `0.6318` | `0.6688` | — |
| `common_pol_gal20` (with HM miss: `0.5055`) | `0.5326` | `0.5785` | `0.6012` | `0.6093` | — |
| `common_pol_gal30` (with HM miss: `0.4089`) | `0.4648` | `0.4714` | `0.4765` | `0.4749` | — |
| `lollipop_pr4` | — | `0.4144` | — | — | — |
| `lollipop_pr4_x_common_int` | — | `0.4124` | — | — | — |

Official reference products stored in [data/](file://data/):
- `planck2018_theory.txt` — PLA `COM_PowerSpect_CMB-base-plikHM-TTTEEE-lowl-lowE-lensing-minimum-theory_R3.01.txt` ($\tau=0.0544$).
- `COM_PowerSpect_CMB-{TT,TE,EE}-full_R3.01.txt` — IRSA `release_3/ancillary-data/cosmoparams/`.
- `cl_lolEB_NPIPE.dat`, `fiducial_lolEB_planck2018_tensor_lensedCls.dat`, and `clcov_lolEB_NPIPE_lmax64.npz` ($\ell=2\ldots 64$ submatrix of the $897\times 897$ covariance matrix from NERSC `planck_2020_lollipop.tar.gz`).

### 3.3 PR4/NPIPE polarization template cleaning (`353` dust + `030` sync)

In [foreground_clean.py](file://foreground_clean.py), we fit global linear $(Q, U)$ foreground templates $m_\nu^{\rm clean} = (m_\nu - \alpha m_{353} - \beta m_{030}) / (1 - \alpha - \beta)$ on `Nside=16` (`FWHM=640'` cosine-tapered maps). To test for template instrument-noise bias, we also fit coefficients on `rh1` using `rh2` templates (`cross-rh fit`):

| Channel | Mask | $\alpha_{\rm dust}$ | $\beta_{\rm sync}$ | $\alpha_{\rm cross-rh}$ | $\beta_{\rm cross-rh}$ | $(Q,U)$ RMS before $\to$ after [$\mu\mathrm{K}$] |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: |
| `100 GHz` | `common_pol` (`0.636`) | `0.01866 ± 0.00013` | `0.02390 ± 0.00074` | `0.01862` | `0.02842` | `0.913 → 0.271` |
| `100 GHz` | `lollipop` (`0.414`) | `0.01752` | `0.02308` | `0.01779` | `0.02855` | `0.498 → 0.275` |
| `143 GHz` | `common_pol` (`0.636`) | `0.03966 ± 0.00012` | `0.01179 ± 0.00070` | `0.03963` | `0.01185` | `1.686 → 0.258` |
| `143 GHz` | `lollipop` (`0.414`) | `0.03910` | `0.01326` | `0.03931` | `0.01171` | `0.834 → 0.259` |

---

## 4. Methodology

### 4.1 Cross-quadratic maximum-likelihood estimator (`xQML`) and critical `TE_fid = 0` fix

In [cmb_core.py](file://cmb_core.py), `XQML` computes exact unbiased cross-spectra $\hat{C}_\ell^{TT,EE,BB,TE}$ between two data splits $a, b$ (`hm1 × hm2` for PR3; `(100_rh1, 100_rh2)` and `(143_rh1, 143_rh2)` combined cross-pairs for PR4 `100×143`, paired with `SMICA` $T$ as baseline and cross-checked with `Commander` $T$, `NILC` $T$, and native `100×143` uncleaned $T$):

- **Resolution & filter:** Primary runs use `Nside=16`, real spin-0 and spin-2 harmonic basis up to `lmax_basis=48` (with cosine taper smoothly reaching zero at $\ell=48$), estimating $\ell=2\ldots 32$.
- **Exact monopole & dipole marginalization:** Both `XQML` and `HarmonicGCR` add $10^5\, M_{01} M_{01}^\top$ to $N_{TT}$ (where $M_{01} = [1, \hat{n}_x, \hat{n}_y, \hat{n}_z]$), projecting out residual masked-sky monopoles and dipoles.
- **Crucial methodological discovery (block-diagonal `TE_fid = 0`):** Using a joint fiducial weighting matrix with $C_\ell^{TE,\rm fid} \neq 0$ alongside split-difference polarization noise covariances $N_{PP}$ (which underestimate correlated PR3 $\ell=2$ polarization systematics) leaks unmodeled PR3 $Q,U$ residuals into $T$ via $S_{TP}$ and **dramatically corrupts $S_{1/2}^{TT}$ and $S_{1/2}^{TE}$**:

| Pipeline | $S_{1/2}^{TT}(30)$ block (`TE_fid=0`) | $S_{1/2}^{TT}(30)$ joint (`TE_fid≠0`) | $S_{1/2}^{TE}(32)$ block (`TE_fid=0`) | $S_{1/2}^{TE}(32)$ joint (`TE_fid≠0`) |
| :--- | :---: | :---: | :---: | :---: |
| `PR3 SMICA HM` | `3581` | `8264` | `0.0757` | `0.2182` |
| `PR3 Commander HM` | `3794` | `13088` | `0.2100` | `0.3881` |
| `PR3 NILC HM` | `3734` | `4790` | `0.0611` | `0.1045` |
| `PR4 100×143 common` (diag $N_{PP}$, `extra_checks.py`) | `2887` | `3858` | `0.0739` | `0.0879` |
| `PR4 100×143 lollipop` (diag $N_{PP}$, `extra_checks.py`) | `4975` | `1665` | `0.0610` | `0.0464` |

Setting `TE_fid = 0` *only inside the xQML weighting matrix* $C^{-1}$ keeps the estimator exactly unbiased for all four spectra ($TT, EE, BB, TE$) while preventing polarization-systematics leakage into $T$ — **full nonzero $C_\ell^{TE}$ is retained in the forward signal simulations and in `HarmonicGCR` conditioning**. (The slight variance loss is negligible at Planck low-$\ell$ since $r_\ell^2 = (C_\ell^{TE})^2 / (C_\ell^{TT} C_\ell^{EE}) \ll 1$ over most modes.)

### 4.2 Exact Hoffman–Ribak GCR conditioning and MC acceleration

In [gcr_and_tests.py](file://gcr_and_tests.py), `HarmonicGCR` draws exact Gaussian realizations of $(s_T, s_E, s_B)$ conditioned on the masked, noisy, monopole/dipole-marginalized observed temperature map $t_{\rm obs} = Y_T s_T + n_T$ using the Hoffman–Ribak algorithm and exact Cholesky factorization of $S_{TT} + N_{TT}$ with **full** Planck R3.01 $C_\ell^{TT}, C_\ell^{TE}, C_\ell^{EE}$ (plus $C_\ell^{BB}=0$). We also cross-check against full-sky $a_{\ell m}^T$ conditioning (`ALM`, matching the procedure of `2206.05920`).

For fast exact Monte Carlo evaluation of `20,000` (`SMICA`) and `6,000` (other pipelines/sweeps) realizations per ensemble in [analyze_s12.py](file://analyze_s12.py), we cache projected harmonic operators $S_a = Y_{\rm full}^\top A^{-1}$ and Cholesky/eigendecomposition noise factors $L_{N,a}, L_{N,b}$, evaluating all quadratic forms algebraically with zero pixel-space loops (`1243 s` total on 1 CPU core).

### 4.3 Noise calibration and complementary estimators

- **Baseline noise model (`colored_aniso`):** Split-difference spectra $(a-b)/2$ measure the $\ell$-dependent noise power $N_\ell^{TT,EE,BB}$ on the masked sky via `2 * alm2cl / fsky` without mode-coupling inversion; pixel-space covariances combine anisotropic spatial weighting (hit-count variance / split RMS) with the harmonic colored noise spectrum. On PR4 `100×143`, cross-cleaning subtracts single ringhalf `353`/`030` templates (which carry `2×` the variance of the full template / half-difference), so template half-differences are scaled by `sqrt(2)` in `dqc100`/`dqc143` (adding `1.8%` / `5.9%` variance at `100` / `143 GHz`). Conditioning in `gcr4` uses the measured `SMICA full T` noise variance (`0.1742 uK^2` on `common`, `0.1645 uK^2` on `lollipop`, with anisotropic weights); `nl100_mc["TT"] = nl143_mc["TT"] = 0` adds zero harmonic $T$ noise in `colored_aniso` PR4 sims (negligible vs. the $TT$ signal).
- **Noise ablation:** We compare `none` (noiseless), `white_aniso`, and `colored_aniso` on `PR3 SMICA HM` (Section 7).
- **Pseudo-$C_\ell$ (`MASTER`):** Exact coupling matrices $M_{\ell\ell'}^{TT,EE,BB,TE}$ built from Schulten–Gordon Wigner $3j$ symbols (`cmb_core.py`), used for $N_{\rm side}=16, 32, 64$ convergence checks (Section 8).
- **Direct pixel-space $C^{XY}(\theta)$:** Rotated $(Q_r, U_r)$ correlation functions (`pixel_space_c_theta` in `gcr_and_tests.py`) cross-checked against `1906.02552` Table 11.

---

## 5. Verification and Literature Sanity Checks

### 5.1 Numerical unit tests

| Component | Test | Result |
| :--- | :--- | :--- |
| `I_matrix_legendre` (`ng=512`) | `|I_256 - I_512|` max / `I_{2,2}` vs. exact polynomial | `6.97e-15` / `2.33e-15` |
| `I_TQ_matrix` (`ng=512`) | `|I^TQ_256 - I^TQ_512|` max | `1.98e-10` |
| `s12_qu_matrices` (`G^+, G^-`) | `l=2` `QQ/UU` `EE, BB, EB` vs. Wigner $d^2_{2,\pm 2}$ | `1.04e-17`, `1.73e-18`, `1.21e-17` |
| `wigner3j_all_l` (Schulten–Gordon) | vs. exact Racah formula ($j\le 11$) | `2.01e-16` |
| `XQML` unbiasedness (`l=2..24`) | Mean $z$-score / max $|z|$ over MC sims | `TT: -0.20 / 2.24`, `EE: +0.02 / 1.98`, `TE: +0.08 / 2.98`, `BB: -0.40 / 2.85` |
| `MASTER` unbiasedness (`l=2..20`) | Mean $z$-score / max $|z|$ over MC sims | `TT: -0.08 / 1.93`, `EE: -0.18 / 1.72`, `BB: +0.26 / 2.01`, `TE: +0.02 / 2.10` |
| `HarmonicGCR` (`Nside=8`, `N=4000`) | vs. exact analytical Schur complement | mean rel err `0.040`, var `0.056`, off-diag `0.049` |
| `pixel_space_c_theta` (pure `l=2 EE`) | `x = -0.944` vs. analytic `5/(8π)` formula | `QQ: +0.1883` (th `+0.1882`), `UU: -0.1866` (th `-0.1879`) |

### 5.2 Literature and benchmark reproductions

| Benchmark | Our value (`common` / `SMICA`) | Literature value | Match / explanation |
| :--- | :--- | :--- | :--- |
| Ideal CV `TT_30` unc $\log_{10}$ med | `+4.572` | `+4.54` (`2206.05920` Table 2) | Exact (`0.03 dex`, mask difference) |
| Ideal CV `EE_loc_3_10` unc $\log_{10}$ med | `+0.186` | `+0.19` (`2206.05920` Table 2) | Exact |
| Ideal CV `EE_scal_32` unc $\log_{10}$ med | `-4.428` | `-4.40` (`2604.20699` Table 4) | Exact |
| Ideal CV `TE_32` unc $\log_{10}$ med | `-0.387` | `-0.39` (`2604.20699` Table 4) | Exact |
| 99% fluke-rejection `EE_scal_32` (CV / SMICA) | `3.45% / 2.39%` | `≤2.5%` (max `4.3%`, `2508.16451` Sec. 8.2, Table 1) | Consistent |
| 99% fluke-rejection `TE(62,105)` (CV / SMICA) | `44.2% / 37.6%` | `35.8%` (`2508.16451` Table 1) | Consistent |
| 99% fluke-rejection `TQ(68,126)` (CV / SMICA) | `46.2% / 37.6%` | `38.4%` (`2508.16451` Table 1) | Consistent |
| `SMICA HM` `TT_30` unc PTE | `98.29 ± 0.09%` (`3581`) | `97.0%` (`log10=3.63`, `2206.05920` Table 2) | Consistent |
| `SMICA full` pixel-space `Nside=16` (`TT,QQ,UU,TQ,TU`) | `981.4, 3.14e-5, 1.38e-5, 0.162, 0.087` | `1142.4, 4.9e-5, 1.6e-5, 0.13, 0.081` (`1906.02552` Table 11, `Nside=64`) | Consistent given $640'$ vs. $160'$ beam |
| `SMICA HM` `EE_loc_3_10` unc / GCR | `0.83% / 0.78%` (`77.96`) | `24.0% / 19.6%` (`log10=1.69`, `2206.05920`) | Expected gap: FFP10 systematics absent in split-diff $N_{PP}$ |

Reference theory (`R3.01`, $\tau=0.0544$) vs. official `R3.01` spectra: `TT_30`: `3.447e4` vs. `6.694e3`; `EE_scal_32`: `3.176e-5` vs. `5.139e-4`; `EE_scal_3_32`: `1.524e-5` vs. `1.919e-5`; `TE_32`: `0.2210` vs. `0.8011`; `TE(62,105)`: `0.1430` vs. `0.1503`; `TQ_32`: `0.3099` vs. `0.8600`.

---

## 6. Main Results

![Low-ell power spectra comparing PR3 HM, PR4 100x143, and official Lollipop](file://figures/fig1_spectra.png)

### 6.1 Primary `xQML` results across all five Planck pipelines (`Nside=16`, `TE_fid=0`, MD-marginalized)

`SMICA HM` uses $N_{\rm sim}=20{,}000$; all other pipelines use $N_{\rm sim}=6{,}000$. Format: `UNC` / `GCR` give $\log_{10}\mathrm{med}_{p16}^{p84}$ and `PTE ± SE [%]` ($S > S_{\rm obs}$); `ALM` gives full-sky $a_{\ell m}^T$-conditioned PTE (PR3 only).

| Pipeline ($f_{\rm sky,T}/f_{\rm sky,P}$) | Statistic | $S_{1/2}^{\rm obs}$ ($\log_{10}$) | `UNC` $\log_{10}\mathrm{med}$ | `UNC` PTE [%] | `GCR` $\log_{10}\mathrm{med}$ | `GCR` PTE [%] | `ALM` PTE [%] |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **`PR3 SMICA HM`** (`0.562/0.559`) | `TT_30` | `3581` (`+3.554`) | `+4.572 [4.074, 5.070]` | `98.29 ± 0.09` | `+3.564 [3.532, 3.596]` | `61.84 ± 0.34` | `51.45 ± 0.35` |
| | `EE_scal_32` | `9.726e-4` (`-3.012`) | `-4.353 [-4.841, -3.883]` | `0.13 ± 0.03` | `-4.455 [-4.916, -4.003]` | `0.01 ± 0.01` | `0.03 ± 0.01` |
| | `EE_scal_3_32` | `3.266e-5` (`-4.486`) | `-4.723 [-5.181, -4.271]` | `29.99 ± 0.32` | `-4.767 [-5.212, -4.313]` | `26.75 ± 0.31` | `29.32 ± 0.32` |
| | `EE_loc_3_10` | `77.96` (`+1.892`) | `+1.116 [0.747, 1.449]` | `0.83 ± 0.06` | `+1.110 [0.742, 1.451]` | `0.78 ± 0.06` | `0.59 ± 0.05` |
| | `TE_32` | `0.07572` (`-1.121`) | `-0.318 [-0.828, +0.185]` | `94.27 ± 0.16` | `-0.783 [-1.144, -0.463]` | **`82.50 ± 0.27`** | `83.30 ± 0.26` |
| | `TE(62,105)` | `0.05272` (`-1.278`) | `-0.684 [-1.309, -0.114]` | `82.75 ± 0.27` | `-1.257 [-1.708, -0.878]` | `51.78 ± 0.35` | `52.08 ± 0.35` |
| | `TQ_32` | `0.08166` (`-1.088`) | `-0.245 [-0.781, +0.285]` | `94.36 ± 0.16` | `-0.745 [-1.114, -0.425]` | `82.44 ± 0.27` | `83.21 ± 0.26` |
| | `TQ(68,126)` | `0.05513` (`-1.259`) | `-0.435 [-1.054, +0.157]` | `90.98 ± 0.20` | `-1.021 [-1.472, -0.634]` | `70.47 ± 0.32` | `70.03 ± 0.32` |
| **`PR3 Comm HM`** (`0.562/0.559`) | `TT_30` | `3794` (`+3.579`) | `+4.560 [4.064, 5.055]` | `98.08 ± 0.18` | `+3.582 [3.552, 3.611]` | `54.17 ± 0.64` | `50.70 ± 0.65` |
| | `EE_scal_32` | `2.727e-4` (`-3.564`) | `-4.365 [-4.846, -3.899]` | `3.55 ± 0.24` | `-4.485 [-4.930, -4.047]` | `1.28 ± 0.15` | `1.52 ± 0.16` |
| | `EE_scal_3_32` | `2.607e-5` (`-4.584`) | `-4.734 [-5.174, -4.297]` | `36.90 ± 0.62` | `-4.773 [-5.197, -4.342]` | `33.33 ± 0.61` | `34.62 ± 0.61` |
| | `EE_loc_3_10` | `91.20` (`+1.960`) | `+1.068 [0.714, 1.394]` | `0.17 ± 0.05` | `+1.055 [0.696, 1.383]` | `0.07 ± 0.03` | `0.22 ± 0.06` |
| | `TE_32` | `0.2100` (`-0.678`) | `-0.329 [-0.843, +0.180]` | `75.33 ± 0.56` | `-0.780 [-1.142, -0.467]` | **`37.97 ± 0.63`** | `41.03 ± 0.64` |
| | `TE(62,105)` | `0.1015` (`-0.994`) | `-0.702 [-1.328, -0.115]` | `68.78 ± 0.60` | `-1.261 [-1.689, -0.874]` | `25.38 ± 0.56` | `26.88 ± 0.57` |
| | `TQ_32` | `0.2366` (`-0.626`) | `-0.259 [-0.797, +0.285]` | `75.27 ± 0.56` | `-0.739 [-1.112, -0.425]` | `36.73 ± 0.62` | `40.15 ± 0.63` |
| | `TQ(68,126)` | `0.2041` (`-0.690`) | `-0.449 [-1.067, +0.166]` | `65.13 ± 0.62` | `-1.019 [-1.463, -0.636]` | `20.08 ± 0.52` | `22.68 ± 0.54` |
| **`PR3 NILC HM`** (`0.562/0.559`) | `TT_30` | `3734` (`+3.572`) | `+4.563 [4.064, 5.060]` | `98.15 ± 0.17` | `+3.576 [3.541, 3.608]` | `53.88 ± 0.64` | `47.00 ± 0.64` |
| | `EE_scal_32` | `2.018e-3` (`-2.695`) | `-4.324 [-4.790, -3.849]` | `0.00 ± 0.02` | `-4.431 [-4.874, -3.990]` | `0.00 ± 0.02` | `0.00 ± 0.02` |
| | `EE_scal_3_32` | `2.318e-5` (`-4.635`) | `-4.690 [-5.135, -4.255]` | `44.67 ± 0.64` | `-4.731 [-5.158, -4.296]` | `41.47 ± 0.64` | `44.40 ± 0.64` |
| | `EE_loc_3_10` | `52.19` (`+1.718`) | `+1.251 [0.889, 1.601]` | `8.50 ± 0.36` | `+1.255 [0.872, 1.605]` | `8.85 ± 0.37` | `9.07 ± 0.37` |
| | `TE_32` | `0.06114` (`-1.214`) | `-0.309 [-0.810, +0.204]` | `96.38 ± 0.24` | `-0.772 [-1.120, -0.458]` | **`89.00 ± 0.40`** | `89.58 ± 0.39` |
| | `TE(62,105)` | `0.03801` (`-1.420`) | `-0.675 [-1.313, -0.101]` | `87.70 ± 0.42` | `-1.240 [-1.688, -0.863]` | `66.33 ± 0.61` | `66.18 ± 0.61` |
| | `TQ_32` | `0.07440` (`-1.128`) | `-0.239 [-0.764, +0.308]` | `95.42 ± 0.27` | `-0.738 [-1.093, -0.421]` | `86.03 ± 0.45` | `86.83 ± 0.44` |
| | `TQ(68,126)` | `0.04109` (`-1.386`) | `-0.435 [-1.037, +0.176]` | `94.20 ± 0.30` | `-1.006 [-1.455, -0.635]` | `80.45 ± 0.51` | `80.07 ± 0.52` |
| **`PR4 100×143`** `common` (`0.645/0.636`, `SMICA T`) | `TT_30` | `2730` (`+3.436`) | `+4.552 [4.061, 5.043]` | `99.10 ± 0.12` | `+3.466 [3.400, 3.527]` | `67.92 ± 0.60` | — |
| | `EE_scal_32` | `2.369e-5` (`-4.626`) | `-4.397 [-4.884, -3.944]` | **`68.02 ± 0.60`** | `-4.522 [-4.999, -4.079]` | **`58.82 ± 0.64`** | — |
| | `EE_scal_3_32` | `2.973e-6` (`-5.527`) | `-4.780 [-5.240, -4.320]` | `94.63 ± 0.29` | `-4.831 [-5.290, -4.391]` | **`94.02 ± 0.31`** | — |
| | `EE_loc_3_10` | `12.53` (`+1.098`) | `+0.903 [0.541, 1.213]` | `26.63 ± 0.57` | `+0.896 [0.546, 1.227]` | `27.38 ± 0.58` | — |
| | `TE_32` | `0.06078` (`-1.216`) | `-0.365 [-0.876, +0.145]` | `95.12 ± 0.28` | `-0.905 [-1.261, -0.587]` | **`80.90 ± 0.51`** | — |
| | `TE(62,105)` | `0.03805` (`-1.420`) | `-0.724 [-1.353, -0.148]` | `86.58 ± 0.44` | `-1.396 [-1.851, -1.001]` | `52.25 ± 0.64` | — |
| | `TQ_32` | `0.06382` (`-1.195`) | `-0.294 [-0.822, +0.248]` | `95.27 ± 0.27` | `-0.869 [-1.235, -0.545]` | `81.50 ± 0.50` | — |
| | `TQ(68,126)` | `0.04649` (`-1.333`) | `-0.485 [-1.108, +0.121]` | `91.33 ± 0.36` | `-1.143 [-1.599, -0.745]` | `66.02 ± 0.61` | — |
| **`PR4 100×143`** `lollipop` (`0.412/0.414`, `SMICA T`) | `TT_30` | `4837` (`+3.685`) | `+4.644 [4.160, 5.143]` | `97.88 ± 0.19` | `+3.676 [3.561, 3.781]` | `47.27 ± 0.64` | — |
| | `EE_scal_32` | `6.384e-5` (`-4.195`) | `-4.359 [-4.826, -3.904]` | **`36.43 ± 0.62`** | `-4.452 [-4.912, -3.996]` | **`28.20 ± 0.58`** | — |
| | `EE_scal_3_32` | `2.562e-6` (`-5.591`) | `-4.717 [-5.169, -4.275]` | `97.98 ± 0.18` | `-4.774 [-5.212, -4.320]` | **`97.35 ± 0.21`** | — |
| | `EE_loc_3_10` | `11.31` (`+1.053`) | `+1.244 [0.854, 1.585]` | `69.75 ± 0.59` | `+1.220 [0.848, 1.551]` | `67.52 ± 0.60` | — |
| | `TE_32` | `0.05988` (`-1.223`) | `-0.254 [-0.743, +0.233]` | `97.90 ± 0.19` | `-0.774 [-1.132, -0.463]` | **`89.27 ± 0.40`** | — |
| | `TE(62,105)` | `0.04437` (`-1.353`) | `-0.634 [-1.208, -0.084]` | `88.85 ± 0.41` | `-1.221 [-1.663, -0.826]` | `61.72 ± 0.63` | — |
| | `TQ_32` | `0.06568` (`-1.183`) | `-0.183 [-0.694, +0.324]` | `97.73 ± 0.19` | `-0.737 [-1.101, -0.418]` | `88.72 ± 0.41` | — |
| | `TQ(68,126)` | `0.03734` (`-1.428`) | `-0.367 [-0.945, +0.194]` | `96.40 ± 0.24` | `-0.953 [-1.405, -0.568]` | `85.37 ± 0.46` | — |

Low-$\ell$ quadrupoles driving the PR3 vs. PR4 difference: $C_2^{EE} = 0.1503$ (`SMICA`), `0.0764` (`Comm`), `0.2196` (`NILC`) vs. **`0.0243`** (`PR4 common`), **`0.0413`** (`PR4 lollipop`), and **`0.0420`** (official Lollipop). Note also `Commander` $C_2^{TE} = +1.847$ vs. $-0.224$ (`SMICA`), $-0.756$ (`NILC`), $-0.010$ (`PR4 common`), $-0.211$ (`PR4 lollipop`), explaining why `Commander` yields the highest $S_{1/2}^{TE}$ (`0.2100`, GCR `38.0%`). Cross-$T$ checks on `PR4 100×143` confirm insensitivity to the choice of cleaned $T$ map: `TE_32` = `0.0608` (`SMICA T`), `0.0631` (`Comm T`), `0.0615` (`NILC T`) on `common` (vs. `0.4782` uncleaned native `100×143` $T$); and `0.0599` (`SMICA T`), `0.0574` (`Comm T`), `0.0614` (`NILC T`), `0.0781` (native $T$) on `lollipop`.

`EE_loc_2_10` matches `EE_loc_3_10` to within `0.3%` in PTE across all five pipelines (e.g., `PR4 common`: `12.51`, `27.32%` GCR; `PR4 lollipop`: `11.30`, `67.42%` GCR).

![Unconstrained vs T-constrained S_{1/2} distributions across Planck pipelines](file://figures/fig2_s12_distributions.png)

### 6.2 Independent official PR4 Lollipop $EE$ cross-check ($N_{\rm sim}=100{,}000$, unconstrained)

Using the published `cl_lolEB_NPIPE.dat` spectrum and $\ell=2\ldots 64$ covariance submatrix of `clcov_lolEB_NPIPE.fits` (`fiducial_lolEB_planck2018_tensor_lensedCls.dat`, $f_{\rm sky}=0.4144$):

| Statistic | $S_{1/2}^{\rm obs}$ | Gaussian cov med | `PTE_gauss` [%] | Approx. $\chi^2$+noise med | `PTE_chi2` [%] |
| :--- | :---: | :---: | :---: | :---: | :---: |
| `EE_scal_2_32` | `6.620e-5` | `1.208e-4` | `70.63 ± 0.14` | `8.901e-5` | `59.95 ± 0.15` |
| `EE_scal_2_20` | `6.606e-5` | `1.207e-4` | `70.64 ± 0.14` | `8.887e-5` | `59.96 ± 0.15` |
| `EE_scal_3_32` | `5.568e-6` | `4.308e-5` | **`95.50 ± 0.07`** | `3.857e-5` | **`92.61 ± 0.08`** |
| `EE_scal_3_20` | `5.403e-6` | `4.295e-5` | **`95.55 ± 0.07`** | `3.846e-5` | **`92.72 ± 0.08`** |
| `EE_loc_3_10` | `10.184` | `12.811` | `63.38 ± 0.15` | `12.784` | `62.87 ± 0.15` |
| `EE_loc_2_10` | `10.097` | `12.744` | `63.52 ± 0.15` | `12.705` | `63.01 ± 0.15` |

*(Caveat on `chi2_plus_noise_approx`: approximating mode counts as $n_\ell = \max(\mathrm{round}((2\ell+1)\times 0.4144), 1)$ gives $[2,3,4,5,5]$ for $\ell=2\ldots 6$; at $\ell=4$ the analytic CV variance exceeds `diag(cov_lol)` by `1.54×`, clipping `noise_var` to zero there. Using a smaller `fsky_eff` matched to `diag(cov_lol)` yields lower `PTE_chi2`, e.g., `84.8%` for `EE_scal_3_32`. We treat `PTE_gauss` from the exact published covariance as primary for this check; no official Lollipop `TE` spectrum or `T`-conditioned `EE` covariance is published.)*

### 6.3 Joint $(TT, XY)$ correlations, parity nulls, and angular correlation functions

- **Pearson correlation $\rho(\log_{10} S_{1/2}^{TT}, \log_{10} S_{1/2}^{XY})$** (unconstrained): `SMICA HM`: `EE_scal_32: 0.134`, `EE_loc_3_10: 0.008`, `TE_32: 0.502`, `TQ_32: 0.511`, `TE(62,105): 0.485`; `Commander`: `0.146, -0.009, 0.525, 0.534, 0.501`; `NILC`: `0.126, -0.015, 0.505, 0.513, 0.484`.
- **Joint Euclidean distance PTE** (`(TT_30, TE_32)`): `SMICA` `99.16%` unc / `86.80%` GCR; `NILC` `99.55%` / `89.07%`; `Commander` `91.40%` / `38.83%`. For `(TT_30, EE_scal_32)`: `SMICA` `0.24%` / `0.01%`; `NILC` `0.02%` / `0.00%`; `Commander` `8.67%` / `1.28%` (reflecting the PR3 $\ell=2$ excess).
- **Parity-odd null tests** ($D_\ell^{BB}$ for $\ell=2\ldots 8$ from [extra_checks.json](file://data/extra_checks.json)): all three PR3 HM maps show systematically positive $B$-mode residuals (`SMICA`: `[+0.0292, +0.0060, +0.0156, +0.0240, +0.0065, +0.0167, +0.0112]`; `Comm`: `[+0.0262, -0.0004, +0.0120, +0.0214, +0.0266, +0.0119, +0.0105]`; `NILC`: `[+0.0186, +0.0001, +0.0116, +0.0257, +0.0320, +0.0010, +0.0194]`), whereas **PR4 `100×143` fluctuates cleanly about zero** (`common`: `[-0.0101, +0.0110, +0.0022, -0.0015, -0.0026, +0.0021, +0.0125]`; `lollipop`: `[-0.0128, +0.0065, +0.0032, -0.0075, +0.0051, +0.0042, +0.0091]`). $D_\ell^{TB}$ and $D_\ell^{EB}$ are likewise recorded in [extra_checks.json](file://data/extra_checks.json).

![Two-point angular correlation functions C^{TT}, C^{EE}, C^{TE}, and C^{TQ}](file://figures/fig3_ctheta.png)

---

## 7. Sensitivity and Ablation Sweeps

### 7.1 PR4 `100×143` foreground-cleaning ablation (diagonal $N_{PP}$, `extra_checks.json`)

| Mask | Cleaning stage | $S_{1/2}^{EE}(2\ldots 32)$ | $S_{1/2}^{EE}(3\ldots 32)$ | $S_{1/2}^{\hat{E}\hat{E}}(3\ldots 10)$ | $S_{1/2}^{TE}(2\ldots 32)$ | $BB$ RMS ($\ell=2\ldots 10$) |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: |
| `common` | Uncleaned | `3.596e-1` | `1.124e-2` | `14855` | `2.318` | `7.54e-2` |
| `common` | Dust only (`353`) | `4.950e-5` | `8.275e-6` | `33.90` | `0.1822` | `5.64e-3` |
| `common` | Dust + sync (`353+030`) | `2.554e-5` | `3.658e-6` | `19.73` | `0.0739` | `4.04e-3` |
| `common` | Dust + sync (cross-rh fit) | `2.285e-5` | `4.092e-6` | `19.66` | `0.0679` | `4.30e-3` |
| `lollipop` | Uncleaned | `2.160e-2` | `3.995e-4` | `3797` | `1.264` | `2.70e-2` |
| `lollipop` | Dust only (`353`) | `7.086e-5` | `7.090e-6` | `20.37` | `0.0668` | `6.00e-3` |
| `lollipop` | Dust + sync (`353+030`) | `6.695e-5` | `2.715e-6` | `17.31` | `0.0610` | `4.69e-3` |
| `lollipop` | Dust + sync (cross-rh fit) | `6.047e-5` | `3.278e-6` | `17.29` | `0.0600` | `4.87e-3` |

Synchrotron cleaning matters substantially on `common` (dropping `TE` from `0.182` to `0.074` and `EE_scal_3_32` by `2.3×`), while cross-rh fitting changes `TE` by `< 8%` (`common`) and `< 2%` (`lollipop`), ruling out major template noise bias.

### 7.2 Noise model, sky coverage, optical depth $\tau$, and smoothing window (`PR3 SMICA HM`, $N_{\rm sim}=6{,}000$)

| Sweep | Variant | `TT_30` GCR | `EE_scal_32` GCR | `EE_scal_3_32` GCR | `EE_loc_3_10` GCR | `TE_32` GCR (`UNC`) | `TE(62,105)` GCR |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **Noise model** | `none` | `61.40%` | `0.00%` | `19.52%` | `0.00%` | `72.30%` (`91.93%`) | `39.93%` |
| | `white_aniso` | `60.92%` | `0.00%` | `20.18%` | `0.00%` | `74.25%` (`91.95%`) | `41.23%` |
| | `colored_aniso` (base, 20k) | `61.84%` | `0.01%` | `26.75%` | `0.78%` | `82.50%` (`94.27%`) | `51.78%` |
| **Sky coverage** | `hm_common` (`0.559`) | `61.84%` | `0.01%` | `26.75%` | `0.78%` | `82.50%` (`94.27%`) | `51.78%` |
| | `common_gal20` (`0.506`) | `69.57%` | `0.22%` | `46.23%` | `0.13%` | `30.45%` (`62.82%`) | `9.40%` |
| | `common_gal30` (`0.409`) | `39.53%` | `0.38%` | `63.18%` | `0.60%` | `17.98%` (`57.07%`) | `6.05%` |
| | `lollipop_pr4` (`0.375`) | `24.85%` | `0.90%` | `33.58%` | `13.62%` | `84.65%` (`96.88%`) | `49.80%` |
| **$\tau$ (bump scale)** | `0.0450` | — | `0.00%` | — | `0.48%` | `74.07%` (`91.22%`) | — |
| | `0.0500` | — | `0.00%` | — | `0.57%` | `78.68%` (`93.20%`) | — |
| | `0.0544` (R3.01) | — | `0.05%` | — | `0.63%` | `82.33%` (`94.48%`) | — |
| | `0.0580` | — | `0.10%` | — | `0.77%` | `85.03%` (`95.25%`) | — |
| | `0.0620` | — | `0.25%` | — | `0.88%` | `87.63%` (`96.00%`) | — |

**Window/beam sweep (`SMICA HM`, `Nside=16`, observed values):** `cosine_f`: `TT=3595.8, EE_scal=9.035e-4, EE_loc=92.73, TE=0.0621, TQ=0.0667`; `gauss_640`: `3933.0, 9.691e-4, 156.38, 0.0663, 0.0672`; `gauss_440`: `3506.8, 9.795e-4, 121.92, 0.0637, 0.0641`.

*(Note: $\tau$ sweep in `tau_scaled_theory` uses approximate reionization-bump scaling $C_\ell^{EE}\propto \tau^2$, $C_\ell^{TE}\propto \tau$ with a smooth logistic transition centered at $\ell=12$ for $EE$ and $\ell=10$ for $TE$, width $\Delta\ell=2$, rather than recomputed `CAMB`/`CLASS` transfer functions, as neither Boltzmann solver is installed in this environment.)*

---

## 8. Convergence Tables (and One Step Beyond)

### 8.1 Monte Carlo count convergence (`PR3 SMICA HM`)

| $N_{\rm sim}$ | `TT_30` UNC / GCR | `EE_scal_32` UNC / GCR | `EE_scal_3_32` UNC / GCR | `EE_loc_3_10` UNC / GCR | `TE_32` UNC / GCR |
| ---: | :---: | :---: | :---: | :---: | :---: |
| `1,000` | `97.90 ± 0.45` / `61.30 ± 1.54` | `0.30 ± 0.17` / `0.00 ± 0.10` | `32.10 ± 1.48` / `26.40 ± 1.39` | `0.80 ± 0.28` / `0.60 ± 0.24` | `93.50 ± 0.78` / `81.30 ± 1.23` |
| `5,000` | `98.36 ± 0.18` / `61.14 ± 0.69` | `0.12 ± 0.05` / `0.00 ± 0.02` | `30.26 ± 0.65` / `26.26 ± 0.62` | `0.86 ± 0.13` / `0.74 ± 0.12` | `94.20 ± 0.33` / `82.74 ± 0.53` |
| `20,000` | `98.29 ± 0.09` / `61.84 ± 0.34` | `0.13 ± 0.03` / `0.01 ± 0.01` | `29.99 ± 0.32` / `26.75 ± 0.31` | `0.83 ± 0.06` / `0.78 ± 0.06` | `94.27 ± 0.16` / `82.50 ± 0.27` |

### 8.2 Cumulative $\ell_{\max}$ convergence (`extra_checks.json`, diagonal $N_{PP}$)

| Series | Metric | $\ell_{\max}=2$ | `3` | `5` | `10` | `15` | `20` | `32` |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `R3.01 theory` | `EE_scal` | `4.58e-5` | `4.95e-5` | `3.19e-5` | `3.18e-5` | `3.17e-5` | `3.17e-5` | `3.18e-5` |
| `PR4 common` | `EE_scal` | `2.74e-5` | `2.50e-5` | `2.44e-5` | `2.51e-5` | `2.54e-5` | `2.54e-5` | `2.55e-5` |
| `PR4 lollipop` | `EE_scal` | `7.85e-5` | `7.18e-5` | `6.49e-5` | `6.59e-5` | `6.63e-5` | `6.63e-5` | `6.69e-5` |
| `R3.01 theory` | `TE` | `0.3290` | `0.3310` | `0.2188` | `0.2215` | `0.2216` | `0.2212` | `0.2210` |
| `PR4 common` | `TE` | `0.0000` | `0.0102` | `0.0776` | `0.0696` | `0.0712` | `0.0729` | `0.0739` |
| `PR4 lollipop` | `TE` | `0.0009` | `0.0008` | `0.0564` | `0.0536` | `0.0555` | `0.0579` | `0.0610` |
| `R3.01 theory` | `EE_loc_3` | `0.0` | `0.3796` | `0.9047` | `0.6004` | `2.0975` | `33.61` | **`8419`** |
| `PR4 lollipop` | `EE_loc_3` | `0.0` | `0.0354` | `0.6102` | `17.31` | `471.3` | `2079` | **`2.03e5`** |
| `PR3 SMICA HM` | `EE_loc_3` | `0.0` | `0.2036` | `14.39` | `90.99` | `196.2` | `273.9` | **`1.29e5`** |

Scalar $S_{1/2}^{EE}$ converges to `< 1%` by $\ell_{\max}=10\text{–}15$ and $S_{1/2}^{TE}$ by $\ell_{\max}=20\text{–}32$ (theory $\ell_{\max}=48$ gives `EE_scal=3.167e-5`, `TE=0.2207`, `TT=34496` vs. `3.176e-5`, `0.2210`, `34472` at $\ell_{\max}=32$). By contrast, local $S_{1/2}^{\hat{E}\hat{E}}$ diverges by four orders of magnitude by $\ell_{\max}=32$.

### 8.3 Resolution (`Nside`) convergence (`MASTER` pseudo-$C_\ell$ and `xQML` `Nside=8`)

| Estimator / `Nside` (`FWHM`, $f_{\rm sky,P}$) | Metric | $\ell_{\max}=10$ | `15` | `20` | `32` | `40` | `48` |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `MASTER ns16` (`640'`, `0.559`) | `TT` / `EE_scal` / `TE` | `2279` / `1.286e-4` / `0.4151` | `2733` / `1.290e-4` / `0.4239` | `2784` / `1.297e-4` / `0.4357` | `22794` / `2.076e-4` / `0.7058` | — | — |
| `MASTER ns32` (`320'`, `0.632`) | `TT` / `EE_scal` / `TE` | `2198` / `2.242e-4` / `0.2342` | `2432` / `2.244e-4` / `0.2394` | `2138` / `2.245e-4` / `0.2404` | `2214` / `2.251e-4` / `0.2419` | `2277` / `2.259e-4` / `0.2432` | `2286` / `2.263e-4` / `0.2454` |
| `MASTER ns64` (`160'`, `0.669`) | `TT` / `EE_scal` / `TE` | `1942` / `2.827e-4` / `0.1892` | `2084` / `2.826e-4` / `0.1943` | `1786` / `2.826e-4` / `0.1949` | `1811` / `2.828e-4` / `0.1958` | `1816` / `2.833e-4` / `0.1962` | `1792` / `2.836e-4` / `0.1965` |

*(At `ns16`, the $640'$ Gaussian beam strongly attenuates $\ell\approx 32$, causing pseudo-$C_\ell$ deconvolution noise amplification; `ns32` and `ns64` are completely flat from $\ell_{\max}=10$ to `48`, and `ns64` recovers a slightly larger $f_{\rm sky,P}=0.669$ vs. `0.632`. Coarser `xQML Nside=8`, $f_{\rm sky,P}=0.453$, gives `EE_scal_20 = 2.389e-4`, `EE_loc_3_10 = 63.92`, `TE_20 = 0.2739`.)*

![Convergence in lmax/Nside, sky-coverage sensitivity, and tau sensitivity](file://figures/fig4_sensitivity_convergence.png)

---

## 9. Weakest Step, What Remains Open, and Reproducibility

**Weakest step:** Noise and systematic-uncertainty modeling. Because the shared disk quota prevented keeping the `96 GB` raw FFP10 simulation ensemble, our `xQML` noise covariance is calibrated to split-map differences (`(HM1−HM2)/2` for PR3; `(RH1−RH2)/2` for PR4). This misses correlated low-$\ell$ HFI systematics shared between half-missions/ringhalves (ADC nonlinearity, dipolar gain residuals, and transfer-function mismatch), most visibly causing the PR3 $\ell=2$ $EE$ spike and positive $BB$ bias and underestimating the variance of PR3 local `EE_loc_3_10` relative to `2206.05920`. Secondary limitations: `Nside=16` primary `xQML` resolution; linear global template cleaning on PR4 `100×143` rather than full parametric/Bayesian component separation; approximate $\tau$ bump scaling (no `CAMB`/`CLASS`); and exclusion of `SEVEM`, `WMAP`, `SRoll2`, and `Cosmoglobe`.

**What remains open (`still_open`):**
1. Joint $T$-conditioned evaluation of $S_{1/2}^{EE}$ and $S_{1/2}^{TE}$ using full end-to-end correlated-systematics simulations (PR4/NPIPE, `SRoll2`, `BeyondPlanck`/`Cosmoglobe`) with published `TE` likelihood covariances.
2. Whether the mild quadrupole-excluded scalar suppression $S_{1/2}^{EE}(3\ldots 32)$ seen on PR4 (`94.0–97.4%` GCR; official Lollipop `95.5%` Gaussian / `92.6%` approx. $\chi^2$+noise) persists or tightens in future low-noise, large-$f_{\rm sky}$ polarization data (LiteBIRD, CLASS, AliCPT+SO).
3. Resolving the primordial fluke hypothesis for $S_{1/2}^{TE}$ and $S_{1/2}^{EE}$, which requires substantially lower noise than Planck (and remains bounded by cosmic variance of the $T$-uncorrelated $E$ component; `2508.16451`).

**Exact 1-core reproduction command** (using compact data already stored in `submission/PC-015109/data/`, dependencies listed in [requirements.txt](file://requirements.txt), `healpy`/`astropy` installed into `.tmp/PC-015109/pydeps`; runtime ~21 min on 1 core, `< 3.5 GB` RAM):

```bash
export TMPDIR=$PWD/.tmp/PC-015109
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
NSIM_MAIN=20000 NSIM_SENS=6000 PYTHONPATH=$PWD/.tmp/PC-015109/pydeps \
  python3 -u submission/PC-015109/analyze_s12.py && \
PYTHONPATH=$PWD/.tmp/PC-015109/pydeps \
  python3 -u submission/PC-015109/extra_checks.py && \
PYTHONPATH=$PWD/.tmp/PC-015109/pydeps \
  python3 -u submission/PC-015109/make_figures.py
```

---

## 10. Literature Search Log and Opened Sources

### 10.1 Opened papers (only sources actually fetched and read)

1. **`arXiv:2508.16451`** (LiteBIRD Collaboration, A. J. Banday et al., submitted 22 Aug 2025; full arXiv HTML opened: `https://arxiv.org/html/2508.16451v1`, abs: `https://arxiv.org/abs/2508.16451`). *LiteBIRD Science Goals and Forecasts. $E$-mode Anomalies.* Read Sec. 8.2, Table 1, Figs. 17–18. **Closest prior result on forecasts:** noiseless LiteBIRD forecast conditioned on inpainted PR3 SMICA $T$ (`Nside=64`, $\ell_{\max}=32$); 99% fluke-rejection PTE up to `2.5%` (max `4.3%`) for scalar $S_{1/2}^{EE}$, `38.4%` (`39.9%` inpainting) for $S_{1/2}^{TQ}$, `35.8%` (`37.1%`) for $S_{1/2}^{TE}$. No observed Planck polarization data.
2. **`arXiv:2206.05920`** (M. Shi et al., ApJ 945:79, 2023; full arXiv HTML opened: `https://arxiv.org/html/2206.05920`, abs: `https://arxiv.org/abs/2206.05920`). *Testing CMB Anomalies in E-mode Polarization with Current and Future Data.* Read Sec. III.1, Table 2, Table 5, Appendix C. PR3 SMICA HM xQML, `Nside=16`, local $\hat{E}$-mode ($\ell=3\ldots 10$): $\log_{10} S_{1/2}^{TT}=3.63$ (`97.0%`, Ideal `+4.54^{+0.93}_{-0.99}`), $\log_{10} S_{1/2}^{\hat{E}\hat{E}}=1.69$ (`24.0%` unc, Ideal `+0.19^{+0.48}_{-0.50}`; `19.6%` constrained, Ideal `+0.30±0.57`). No $S_{1/2}^{TE}$, no scalar $S_{1/2}^{EE}$, no PR4/Commander/NILC.
3. **`arXiv:2604.20699`** (J. Dou & W. Zhao, JCAP 07 (2026) 101, DOI `10.1088/1475-7516/2026/07/101`; full arXiv HTML opened: `https://arxiv.org/html/2604.20699`, abs: `https://arxiv.org/abs/2604.20699`). *Forecasts of CMB $E$-mode anomalies for AliCPT-1.* Read Sec. 3.2, Sec. 4.2 (Tables 4–5), Sec. 5. Unconstrained forecasts ($\ell_{\max}=32$, scalar $E$ and $TE$): Ideal $\log_{10} S_{1/2}^{EE}=-4.40^{+0.44}_{-0.49}$, Planck noise `-4.03^{+0.50}_{-0.48}`; Ideal $\log_{10} S_{1/2}^{TE}=-0.39^{+0.53}_{-0.53}$, Planck `-0.30^{+0.55}_{-0.51}`. Explicitly states in Sec. 5: *"We leave considerations of constrained realizations to future work."* No observed Planck data, no constrained ensemble.
4. **`arXiv:2012.00024`** (C. Chiocchetta et al., JCAP 08 (2021) 015, DOI `10.1088/1475-7516/2021/08/015`; full arXiv HTML opened: `https://arxiv.org/html/2012.00024`, abs: `https://arxiv.org/abs/2012.00024`). *Lack-of-correlation anomaly in CMB large scale polarisation maps.* Read Secs. 2–5, Table 1. Local $\hat{E}$-mode ($\ell_{\max}=10$, $\tau=0.0591$): SRoll2 HFI `100×143` `S_{1/2}^{EE}=1.25 uK^4` (`99.5%` constrained, `99.6%` unc); LFI+WMAP `82.4 uK^4` (`71.6%`, `72.3%`). Typo noted in printed Eq. 20a ($\ell(\ell+1)/2 \to \ell(\ell-1)/2$). No $S_{1/2}^{TE}$, no scalar $S_{1/2}^{EE}$, no PR4.
5. **`arXiv:1906.02552`** (Planck Collaboration VII, A&A 641, A7, 2020; full arXiv HTML opened: `https://arxiv.org/html/1906.02552`). *Planck 2018 results. VII. Isotropy and Statistics of the CMB.* Read Sec. 6.1, Tables 11–12. Pixel-space `S_{1/2}` (`SMICA`, `Nside=64`): `TT=1142.4`, `Q_rQ_r=4.9e-5` (`57.0%`), `U_rU_r=1.6e-5` (`89.0%`), `TQ_r=0.13` (`94.8%`), `TU_r=0.081` (`88.6%`). No $EE$, no $TE$, no constrained ensemble.
6. **`arXiv:2010.01139`** (M. Tristram et al., *abstract only* opened: `https://arxiv.org/abs/2010.01139`). *Planck constraints on the tensor-to-scalar ratio.* Used for provenance of PR4 Lollipop (`cl_lolEB_NPIPE.dat` / `clcov_lolEB_NPIPE.fits`).
7. **`arXiv:2007.04997`** (Planck Collaboration LVII, *abstract only* opened: `https://arxiv.org/abs/2007.04997`). *Planck intermediate results. LVII. Joint Planck LFI and HFI data processing.* Used for provenance of PR4/NPIPE frequency maps.

### 10.2 Web and arXiv search log

No newer (2025–Dec 2026) paper was found that computes both $S_{1/2}^{EE}$ and $S_{1/2}^{TE}$ on observed Planck polarization maps conditioned on the measured $T$ map. Queries executed:
- `search_web`: `"2508.16451" LiteBIRD E-mode anomalies S_1/2`; `"2206.05920" "Testing CMB Anomalies in E-mode Polarization" S_1/2 TE EE constrained`; `"2604.20699" JCAP 2026 large-angle correlation S_1/2 EE TE`; `"10.1088/1475-7516/2021/08/015" "Lack-of-correlation anomaly in CMB large scale polarisation maps"`; `"S_{1/2}" "TE" "EE" Planck conditioned temperature map 2025 OR 2026`; `site:arxiv.org "S_{1/2}" "TE" "EE" Planck polarization 2025 OR 2026`; `site:arxiv.org "lack of correlation" "polarization" "constrained" "Planck" 2023 OR 2024 OR 2025 OR 2026`; `Planck NPIPE PR4 low-ell polarization maps download NERSC OR PLA OR IRSA OR Zenodo`; `Gruppuso OR Chiocchetta OR Raffuzzi OR Gimeno-Amo "S_{1/2}" OR "S1/2" polarization Planck 2024 OR 2025 OR 2026`; `Copi Starkman "S_{1/2}" OR "lack of correlation" "TE" OR "EE" polarization Planck 2023 OR 2024 OR 2025 OR 2026`; `"Planck" "PR4" OR "NPIPE" OR "Cosmoglobe" OR "BeyondPlanck" "two-point correlation" "S_{1/2}" OR "lack of correlation" polarization`; `"S_{1/2}^{TE}" OR "S^{TE}_{1/2}" Planck observed data "constrained"`; `"1906.02552" "Planck 2018" "S_{1/2}" "TE" OR "EE" polarization`; `"Yoho" "1503.05928" OR "Copi" "1311.4562" "S_{1/2}" "TE" "EE" "TQ"`; `site:arxiv.org "S_{1/2}^{TE}" OR "S^{TE}_{1/2}" OR "S_{1/2}^{EE}" OR "S^{EE}_{1/2}"`; `"Planck" "PR4" OR "NPIPE" "anomalies" OR "isotropy" "S_{1/2}" OR "two-point" 2022 OR 2023 OR 2024 OR 2025 OR 2026` (no summary returned); `"Cosmoglobe" "DR1" OR "DR2" "anomalies" OR "S_{1/2}" OR "lack of correlation" OR "isotropy"`; `"Chiocchetta" OR "Gruppuso" "TE" "S_{1/2}" OR "lack of correlation" Planck 2021 2022 2023 2024 2025 2026`; `"Planck" "2024" OR "2025" OR "2026" "large-scale" "lack-of-correlation" OR "lack of correlation" "E-mode" OR "TE"`; `"R_\ell^{TE}" OR "R_l^{TE}" "lack of correlation" Planck`; `"dx12_v3" OR "FFP10" low resolution Nside 16 OR 64 noise sims Planck download OR Zenodo OR NERSC`; `"BeyondPlanck" OR "Cosmoglobe" DR1 CMB maps Zenodo OR download "nside" low-ell polarization`; `"SRoll2" OR "sroll20" Planck HFI maps download zenodo OR github OR nersc`.
- arXiv API queries (8 queries): all returned HTTP 429 (rate-limited).
