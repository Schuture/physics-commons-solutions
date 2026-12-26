# `PC-013790`: Joint Expansion and Growth Constraints on Canonical Axion Early Dark Energy

**Verdict target:** `partial` (reuses the exact converged `AxiCLASS` v3.3 canonical 9-parameter stack from `submission/PC-003797/` with fixed minimal $\sum m_\nu = 0.06\,\mathrm{eV}$, $n=3$, unmodified power-law $P_{\mathcal R}(k)$, $\dot\phi_i=0$, $10^3\le z_c\le 10^4$, and no non-gravitational couplings; omits $\ln\mathrm{BF}$, galaxy full-shape EFTofLSS, eRASS1 forward-model likelihood, and full tomographic cosmic-shear likelihoods).

---

## 1. Exact Open Question & Partial Answer

Does there exist a parameter region with $f_{\rm EDE}(z_c)>0$ in canonical 9-parameter axion-like EDE ($\sum m_\nu=0.06\,\mathrm{eV}$) that simultaneously:
- **(i)** reduces residual tension to $<2\sigma$ with **both** local Cepheid-calibrated SN Ia $H_0$ **and** late-time cosmic shear, galaxy full-shape clustering, **and** galaxy-cluster abundance $S_8$; and
- **(ii)** satisfies both $\Delta\mathrm{AIC} < 0$ **and** $\ln\mathrm{BF} > 0$ over 6-parameter $\Lambda$CDM in an uncalibrated joint fit?

**Result (`partial`):** **Every tested canonical 9-parameter point fails condition (i) at the compressed-$S_8$ level, and the uncalibrated $\Delta\mathrm{AIC}$ preference is weak (turning negative-to-positive when DES Y6 is added):**

1. **Model-independent scalar-$S_8$ minimax obstruction:** Comparing the published 2026 external $S_8$ constraints head-to-head — **eRASS1 clusters** $S_8=0.85\pm 0.01$ ([arXiv:2609.07834](https://arxiv.org/html/2609.07834) Table 2) vs **DES Y6 3x2pt** $S_8=0.789\pm 0.012$ (cited in [arXiv:2607.13283](https://arxiv.org/html/2607.13283) Sec. V.6) — yields a direct **$3.91\sigma$ split** ($(0.85-0.789)/\sqrt{0.01^2+0.012^2}=3.905$). Therefore, treating both as independent Gaussian constraints on a single scalar $S_8$, the exact lower bound is:
   $$\min_{S_8\in\mathbb{R}} \max\!\left(\frac{|S_8-0.85|}{0.01},\;\frac{|S_8-0.789|}{0.012}\right) = \frac{0.85-0.789}{0.01+0.012} = \mathbf{2.773\sigma} \quad (\text{at } S_8 = 0.8223).$$
   No cosmology with a single scale-independent $S_8$ can satisfy $<2\sigma$ with both DES Y6 and eRASS1 simultaneously. *(Caveat: eRASS1 uses DES Y3 weak-lensing mass calibration overlap, so full-covariance treatment could modestly shift this split.)* By contrast, eRASS1 vs KiDS-Legacy ($0.815^{+0.016}_{-0.021}$) splits by $1.85\sigma$ (minimax $1.35\sigma$).

2. **Canonical 9-parameter `AxiCLASS` tension matrix (`CMB_SPA_DESI_PP`, $\sum m_\nu=0.06\,\mathrm{eV}$):**

| Point | $f_{\rm EDE}$ | $H_0$ | $S_8$ | $\Delta\chi^2$ | $\Delta\mathrm{AIC}$ | $T_{\rm SH0ES}$ (`73.04±1.04`) | $T_{\rm DES\,Y6}$ | $T_{\rm KiDS}$ | $T_{\rm eRASS1}$ | $\max|T|$ (no eR) | $\max|T|$ (all 4) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $\Lambda$CDM (`flag=0`) | `0.0000` | `68.01` | `0.8174` | `0.00` | `0.00` | `−4.84σ` | `+2.37σ` | `+0.15σ` | `−3.26σ` | `4.84σ` | `4.84σ` |
| Prof `f=0.03` (`flag=1, MAXFUN=18`) | `0.0300` | `68.92` | `0.8211` | `−4.92` | `+1.08` | `−3.96σ` | `+2.67σ` | `+0.38σ` | `−2.89σ` | `3.96σ` | `3.96σ` |
| Prof `f=0.06` (`flag=1, MAXFUN=18`) | `0.0600` | `69.75` | `0.8275` | `−7.36` | `−1.36` | `−3.17σ` | `+3.20σ` | `+0.78σ` | `−2.25σ` | **`3.20σ`** | **`3.20σ`** |
| Global best fit (`flag=0`) | `0.0915` | `70.92` | `0.8292` | `−7.71` | `−1.71` | `−2.04σ` | `+3.35σ` | `+0.89σ` | `−2.08σ` | `3.35σ` | `3.35σ` |
| Prof `f=0.12` (`flag=1, MAXFUN=16`) | `0.1200` | `71.86` | `0.8355` | `−5.76` | `+0.24` | `−1.14σ` | `+3.88σ` | `+1.28σ` | `−1.45σ` | `3.88σ` | `3.88σ` |
| Prof `f=0.15` (`flag=1, MAXFUN=18`) | `0.1500` | `73.09` | `0.8358` | `+0.78` | `+6.78` | `+0.05σ` | `+3.90σ` | `+1.30σ` | `−1.42σ` | `3.90σ` | `3.90σ` |
| Re-opt `+DES Y6` (`flag=1, MAXFUN=22`) | `0.0515` | `69.62` | `0.8229` | `≳−3.60`* | `≳+2.40`* | `−3.29σ` | `+2.83σ` | `+0.49σ` | `−2.71σ` | `3.29σ` | `3.29σ` |
| Re-opt `+eRASS1` (`flag=1, MAXFUN=22`) | `0.0912` | `70.92` | `0.8304` | `≲−14.30`* | `≲−8.30`* | `−2.04σ` | `+3.45σ` | `+0.96σ` | `−1.96σ` | `3.45σ` | `3.45σ` |

*\*Compared against un-refitted Stage 1 `ΛCDM` + the same $S_8$ prior (`2365.66` DES Y6; `2370.70` eRASS1); refitting `ΛCDM` makes the DES Y6 $\Delta\mathrm{AIC}$ even more positive against EDE. All 6 Stage-3 runs terminated at `bobyqa_flag=1` (`MAXFUN`, `n_eval=16–22`) and the 4 intermediate profile rows fix `(log10_ac, θ_i)` to the global best fit.*

3. **Two sharp conclusions:**
   - **Even dropping eRASS1 completely**, no point on the canonical `CMB_SPA_DESI_PP` profile brings both SH0ES and DES Y6 below $2\sigma$: the best minimax is **`3.20σ`** at $f_{\rm EDE}=0.06$ (and the `+DES Y6` refit gives **`3.29σ`**!).
   - **Even dropping DES Y6 completely** and retaining only SH0ES + eRASS1, the uncalibrated best fit ($f_{\rm EDE}=0.0915$) sits just outside $2\sigma$ from both (`−2.04σ` SH0ES, `−2.08σ` eRASS1); raising $f_{\rm EDE}\to 0.12$ achieves $<1.5\sigma$ with both SH0ES (`−1.14σ`) and eRASS1 (`−1.45σ`), but yields $\Delta\mathrm{AIC}=+0.24$ on `CMB_SPA_DESI_PP` (and pushes DES Y6 to $+3.88\sigma$!).
   - For context with the literature, on `P_ACT_L_DESI_PP` (no SPT-3G D1) we find $\Delta\mathrm{AIC}=-2.74$ ($H_0=70.84, S_8=0.8298$), and on `CMB_SPA_DESI` (no Pantheon+) $\Delta\mathrm{AIC}=-0.95$ ($H_0=70.48, S_8=0.8285$).

---

## 2. Comparison With Prior Art & Explicitly Omitted Requirements
- **[arXiv:2607.13283](https://arxiv.org/html/2607.13283)** (*$H_0$ World Cup II*, Tables 5–6, 10–12): Used **free** $\sum m_\nu$ (not canonical $0.06\,\mathrm{eV}$); reported $\Delta\mathrm{AIC}=-23.40$ and $\ln\mathrm{BF}=+10.51\pm 0.07$ **with the SH0ES $M_B$ prior** (no uncalibrated growth-inclusive $\ln\mathrm{BF}$); adding DES Y6 $S_8$ prior pushed tension to $3.5\sigma$ ($M_B$) / $2.9\sigma$ ($H_0$).
- **[arXiv:2609.07834](https://arxiv.org/html/2609.07834)** (eRASS1 clusters, Table 2, App. D.2 Table 4): KDE-combined P+ACT+L+DESI DR1 gives $f_{\rm EDE}=0.10^{+0.04}_{-0.03}$, $H_0=71.4\pm 1.4$, $S_8=0.84\pm 0.01$, $\Delta\mathrm{AIC}=-3.5$ (omits cosmic shear, full-shape, SNe Ia, SPT-3G D1, $\ln\mathrm{BF}$).
- **[arXiv:2611.11835](https://arxiv.org/html/2611.11835)** (Gao, Xue, Zhang 2026, Table 6): Post-processing 1-param EDE ($z_c\simeq 3700$) against KiDS-Legacy 357-pt $\xi_\pm$ gives $\Delta\chi^2=+12.2$ (CBS) and $+22.7$ (CBSH) worse than $\Lambda$CDM.
- **[arXiv:2606.19090](https://arxiv.org/html/2606.19090)** (Du et al. 2026, Table 3): Adding JWST UVLF shifts $H_0=71.58\pm 1.05$, $\Delta\mathrm{DIC}=-11.89$, while raising $S_8=0.8397^{+0.0081}_{-0.0069}$.
- **[arXiv:2507.23355](https://arxiv.org/html/2507.23355)** (SPT-3G D1), **[arXiv:2505.08051](https://arxiv.org/html/2505.08051)** (Poulin et al. 2025), **[arXiv:2611.38373](https://arxiv.org/html/2611.38373)** (Cooray & Melchiorri 2026): None jointly evaluate LSS growth/clusters/shear + $\Delta\mathrm{AIC}$ + $\ln\mathrm{BF}$.

**Explicitly omitted (why `partial`, not `result`):**
1. Log Bayesian evidence $\ln\mathrm{BF}$ for the uncalibrated growth-inclusive joint fit.
2. Galaxy full-shape EFTofLSS likelihood (BOSS/eBOSS/DESI FS).
3. Full eRASS1 cluster forward-model likelihood (selection function + DES Y3 WL mass-calibration covariance).
4. Full tomographic cosmic-shear likelihoods (`DES Y6`, `KiDS-Legacy` $\xi_\pm$).

## 3. Weakest Step & Reproduction
- **Weakest step:** Replacing full tomographic cosmic-shear, full-shape clustering, and eRASS1 forward-model likelihoods with published Gaussian/split-normal $S_8$ compressions (ignoring DES Y3 WL mass-calibration overlap inside eRASS1 and ignoring scale-dependent EDE power shifts), and fixing $(z_c,\theta_i)$ along the intermediate profile points.
- **Repro command:**
```bash
python3 submission/PC-003797/analyze.py && python3 submission/PC-013790/analyze_pc013790.py
```
Outputs verified in `submission/PC-013790/summary_results.json`.
