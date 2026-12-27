# `PC-013790`: Joint Expansion and Growth Constraints on Canonical Axion Early Dark Energy

**Verdict target:** `partial` (canonical 9-parameter `AxiCLASS` v3.3 exact Klein–Gordon $n=3$ axion-like EDE with fixed minimal $\sum m_\nu = 0.06\,\mathrm{eV}$, unmodified power-law $P_{\mathcal R}(k)$, $\dot\phi_i=0$, $10^3\le z_c\le 10^4$, and no non-gravitational couplings, fit to CMB-SPA + ACT/Planck PR4 lensing + DESI DR2 BAO + uncalibrated Pantheon+; omits $\ln\mathrm{BF}$, galaxy full-shape EFTofLSS, eRASS1 forward-model likelihood, full tomographic cosmic-shear likelihoods, and a global converged scan over $(f_{\rm EDE}, z_c, \theta_i)$).

---

## 1. Exact Open Question & Revised Partial Answer

Does there exist a parameter region with $f_{\rm EDE}(z_c)>0$ in canonical 9-parameter axion-like EDE ($\sum m_\nu=0.06\,\mathrm{eV}$) that simultaneously:
- **(i)** reduces residual tension to $<2\sigma$ with **both** local Cepheid-calibrated SN Ia $H_0$ **and** late-time cosmic shear, galaxy full-shape clustering, **and** galaxy-cluster abundance $S_8$; and
- **(ii)** satisfies both $\Delta\mathrm{AIC} < 0$ **and** $\ln\mathrm{BF} > 0$ over 6-parameter $\Lambda$CDM in an uncalibrated joint fit?

**Revised result (`partial`):** Once the fitted model's own uncertainty is properly included (both via quadrature with direct local Fisher / published model uncertainties and via direct `AxiCLASS` v3.3 $Q_{\rm DMAP}$ minimizations), **the uncalibrated canonical EDE best fit on `CMB_SPA_DESI_PP` ($f_{\rm EDE}=0.0915$, $H_0=70.92\,\mathrm{km\,s^{-1}\,Mpc^{-1}}$, $S_8=0.8292$, $\Delta\chi^2=-7.71$, $\Delta\mathrm{AIC}=-1.71$) DOES reach $<2\sigma$ simultaneously with SH0ES, KiDS-Legacy, and eRASS1, but STILL FAILS the $<2\sigma$ requirement for DES Y6 ($+2.57\text{ to }+2.79\sigma$ in quadrature; direct $Q_{\rm DMAP}\le 3.17\sigma$) across every tested point with $f_{\rm EDE}>0$.** Meanwhile, the compressed scalar-$S_8$ minimax floor between DES Y6 and eRASS1 depends on $\sigma_{\rm model}(S_8)$ and falls below $2\sigma$ for $\sigma_{\rm model}(S_8) > 0.01054$, so it does not exclude all single-$S_8$ cosmologies unconditionally.

---

## 2. Fitted Model Uncertainties & Direct $Q_{\rm DMAP}$ Verification

To avoid the zero-model-error bias of dividing point differences by measurement errors alone, we quantify residual tensions by **three complementary methods** on the exact `AxiCLASS` v3.3 (`HMcode`, $\ell_{\max}=6505$, $\sum m_\nu=0.06\,\mathrm{eV}$) likelihood stack (`CMB_SPA_DESI_PP`):

1. **Direct local Gauss–Newton / Fisher covariance (`CMB_SPA_DESI_PP`):** Central finite differences around the converged $\Lambda$CDM (6 cosmological + 5 calibration parameters) and EDE (9 cosmological + 5 calibration parameters) best fits, profiling calibrations via the exact Schur complement. Every diagonal Fisher entry $F_{\mathrm{eff},ii}$ was verified against direct finite-difference $\frac{1}{2}\partial^2\chi^2_{\rm prof}/\partial\theta_i^2$ (ratios `0.998–1.013` for $\Lambda$CDM; `0.936–1.031` for EDE except the mildly non-linear $\theta_i$ at `0.819`):
   - **$\Lambda$CDM (`CMB_SPA_DESI_PP`):** $\sigma(H_0)=0.244\,\mathrm{km\,s^{-1}\,Mpc^{-1}}$, $\sigma(S_8)=0.00672$, $\sigma(\Omega_m)=0.00336$, $\sigma(\sigma_8)=0.00433$, $\rho(H_0,S_8)=-0.747$.
   - **Free 9-parameter EDE (`CMB_SPA_DESI_PP`):** $\sigma(H_0)=0.956\,\mathrm{km\,s^{-1}\,Mpc^{-1}}$, $\sigma(S_8)=0.00889$, $\sigma(f_{\rm EDE})=0.0279$, $\sigma(\Omega_m)=0.00360$, $\sigma(\sigma_8)=0.00860$, $\rho(H_0,S_8)=+0.448$. Note that $\sigma_{\rm Fisher}(S_8)=0.00889$ sits dead center in the published $0.008\text{--}0.010$ range, and the **positive** correlation $\rho(H_0,S_8)=+0.448$ directly reflects the physical EDE trade-off (raising $H_0$ via $f_{\rm EDE}$ requires higher $\omega_{\rm cdm}$, raising $S_8$).
   - **Conditional fixed-$f_{\rm EDE}$ slices:** Fixing $(f_{\rm EDE}, z_c, \theta_i)$ (or fixing $f_{\rm EDE}$ alone) collapses the $f_{\rm EDE}\text{--}H_0$ degeneracy to $\sigma(H_0\mid f_{\rm EDE})=0.251\text{--}0.261\,\mathrm{km\,s^{-1}\,Mpc^{-1}}$, $\sigma(S_8\mid f_{\rm EDE})=0.00676\text{--}0.00694$, and restores $\rho(H_0,S_8\mid f_{\rm EDE})=-0.76\text{ to }-0.72$.

2. **Literature-calibrated model uncertainties (sensitivity check):**
   - **EDE:** $\sigma_{\rm model}(H_0)=1.1\,\mathrm{km\,s^{-1}\,Mpc^{-1}}$ (profile likelihood in [arXiv:2505.08051](https://arxiv.org/html/2505.08051); consistent with our 1D-profile $\Delta\chi^2\le 1$ half-width $1.07$, [arXiv:2507.23355](https://arxiv.org/html/2507.23355) Table 2 $69.81^{+0.95}_{-1.2}$, and [arXiv:2607.13283](https://arxiv.org/html/2607.13283) Table 12 $69.76\pm 0.87$) and $\sigma_{\rm model}(S_8)\in[0.008, 0.010]$ ([arXiv:2609.07834](https://arxiv.org/html/2609.07834) Table 2 $S_8=0.84\pm 0.01$; [arXiv:2607.13283](https://arxiv.org/html/2607.13283) Table 12 $\sigma_8=0.8317\pm 0.0082$; [arXiv:2606.19090](https://arxiv.org/html/2606.19090) Table 3 $S_8=0.8397^{+0.0081}_{-0.0069}$).
   - **$\Lambda$CDM:** $\sigma_{\rm model}(H_0)=0.30$ ([arXiv:2607.13283](https://arxiv.org/html/2607.13283) Table 12 gives $0.28$ with free $\sum m_\nu$) and $\sigma_{\rm model}(S_8)=0.007$ (range $0.006\text{--}0.008$).

3. **Direct non-linear `AxiCLASS` v3.3 $Q_{\rm DMAP}$ minimizations:** $Q_{\rm DMAP}(X)=\sqrt{\chi^2_{\min}(D_{\rm base}+X)-\chi^2_{\min}(D_{\rm base})}$ (Raveri & Hu 2019, [arXiv:1806.04649](https://arxiv.org/abs/1806.04649); [arXiv:2507.23355](https://arxiv.org/html/2507.23355) Eq. 3), initialized at each probe's Fisher Sherman–Morrison optimum and refined with `Py-BOBYQA`. Note that during the `eRASS1` refinement, the uncalibrated baseline $\chi^2_{\rm base}$ along the flat ridge ($f_{\rm EDE}=0.1096$, $H_0=71.36$, $S_8=0.8386$) reached `2351.79` (`0.56` below the original `2352.35` minimum at $f_{\rm EDE}=0.0915$). To avoid downward bias in $Q_{\rm DMAP}$ from that flat-valley tolerance, we report $Q_{\rm DMAP}$ against the lowest observed baseline (`2351.79` for EDE, `2360.07` for $\Lambda$CDM, `947.08` for `EDE_CMB_SPA_DESI`) alongside the raw difference against the original baseline (`2352.35` / `947.89`).

### Table 1: Global Best-Fit Residual Tensions (Quadrature vs Direct $Q_{\rm DMAP}$)

| Model & Dataset (`flag=0`) | $f_{\rm EDE}$ | $H_0$ | $S_8$ | $\Delta\chi^2$ | $\Delta\mathrm{AIC}$ | Method / $(\sigma_{H_0},\,\sigma_{S_8})$ | $T_{\rm SH0ES}$ (`73.04±1.04`) | $T_{\rm SH0ES}$ (`73.17±0.86`) | $T_{\rm DES\,Y6}$ (`0.789±0.012`) | $T_{\rm KiDS}$ (`0.815+0.016/-0.021`) | $T_{\rm eRASS1}$ (`0.85±0.01`) |
|---|---:|---:|---:|---:|---:|---|---:|---:|---:|---:|---:|
| $\Lambda$CDM `CMB_SPA_DESI_PP` | `0.0000` | `68.01` | `0.8174` | `0.00` | `0.00` | Fisher `(0.244, 0.0067)` | `−4.71σ` | `−5.78σ` | `+2.06σ` | `+0.14σ` | `−2.71σ` |
| $\Lambda$CDM `CMB_SPA_DESI_PP` | `0.0000` | `68.01` | `0.8174` | `0.00` | `0.00` | Lit `(0.30, 0.006–0.008)` | `−4.65σ` | `−5.67σ` | `+2.12..+1.97σ` | `+0.14..+0.13σ` | `−2.80..−2.55σ` |
| $\Lambda$CDM `CMB_SPA_DESI_PP` | `0.0000` | `68.01` | `0.8174` | `0.00` | `0.00` | Direct $Q_{\rm DMAP}$ (upper) | `4.75σ` (SM) | — | `2.14σ` (`n=18`) | — | `2.37σ` (`n=18`) |
| **EDE `CMB_SPA_DESI_PP`** | `0.0915` | `70.92` | `0.8292` | `−7.71` | `−1.71` | **Lit `(1.10, 0.008–0.010)`** | **`−1.40σ`** | **`−1.61σ`** | **`+2.79..+2.57σ`** | **`+0.79..+0.75σ`** | **`−1.62..−1.47σ`** |
| **EDE `CMB_SPA_DESI_PP`** | `0.0915` | `70.92` | `0.8292` | `−7.71` | `−1.71` | **Fisher `(0.956, 0.0089)`** | **`−1.50σ`** | **`−1.75σ`** | **`+2.69σ`** | **`+0.78σ`** | **`−1.55σ`** |
| **EDE `CMB_SPA_DESI_PP`** | `0.0915` | `70.92` | `0.8292` | `−7.71` | `−1.71` | **Direct $Q_{\rm DMAP}$ (upper)** | **`1.76σ`** (`1.59σ`)* | `≤2.06σ` (1D) | **`3.17σ`** (`3.08σ`)* | `≤0.87σ` (1D) | **`1.14σ`** (`0.86σ`)* |
| EDE `P_ACT_L_DESI_PP` | `0.0917` | `70.84` | `0.8298` | `−8.74` | `−2.74` | Lit `(1.10, 0.008–0.010)` | `−1.46σ` | `−1.67σ` | `+2.83..+2.61σ` | `+0.83..+0.79σ` | `−1.57..−1.43σ` |
| EDE `CMB_SPA_DESI` | `0.0803` | `70.48` | `0.8285` | `−6.95` | `−0.95` | Lit `(1.10, 0.008–0.010)` | `−1.69σ` | `−1.93σ` | `+2.74..+2.53σ` | `+0.76..+0.72σ` | `−1.68..−1.52σ` |
| EDE `CMB_SPA_DESI` | `0.0803` | `70.48` | `0.8285` | `−6.95` | `−0.95` | Direct $Q_{\rm DMAP}$ (`n=20`) | — | **`1.61σ`** (`1.34σ`; SM `2.33σ`)** | — | — | — |

*\*Direct $Q_{\rm DMAP}$ for EDE `CMB_SPA_DESI_PP` lists $\sqrt{\chi^2_{\min}(D+X) - 2351.79}$ (lowest observed baseline) first, with $\sqrt{\chi^2_{\min}(D+X) - 2352.35}$ in parentheses. \*\*On `CMB_SPA_DESI`, the Sherman–Morrison step gives `2.33σ` (matching `2.4σ` in [arXiv:2507.23355] Table 2), while 20-eval `Py-BOBYQA` finds a `0.81`-lower flat-valley `base=947.08` giving `1.61σ` vs `947.08` (`1.34σ` vs `947.89`); our SRoll2 low-$\ell$ EE gives higher $\tau\approx 0.061$ and $H_0$ than [arXiv:2507.23355]'s $\tau=0.051\pm 0.006$ prior. All `Py-BOBYQA` refinements (`n=18–22`, `flag=1`) and `SM` evaluations are strict upper bounds on true converged $Q_{\rm DMAP}$. For comparison, the original zero-model-error pulls at `EDE_CMB_SPA_DESI_PP` were `−2.04σ` (SH0ES 73.04), `−2.61σ` (SH0ES 73.17), `+3.35σ` (DES Y6), `+0.89σ` (KiDS), `−2.08σ` (eRASS1), and `−3.13σ` on `CMB_SPA_DESI` vs Breuval SH0ES (73.17).*

### Table 2: 1D $f_{\rm EDE}$ Profile & Matched $S_8$-Prior Refits on `CMB_SPA_DESI_PP`

| Point | $f_{\rm EDE}$ | $H_0$ | $S_8$ | $\Delta\chi^2_{\rm vs\,\Lambda CDM}$ | $\Delta\mathrm{AIC}$ | $T_{\rm SH0ES}$ (Fish / Lit) | $T_{\rm DES\,Y6}$ (Fish / Lit) | $T_{\rm KiDS}$ (Fish / Lit) | $T_{\rm eRASS1}$ (Fish / Lit) | $\max|T|$ (SH0ES, DES) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $\Lambda$CDM (`flag=0`) | `0.0000` | `68.01` | `0.8174` | `0.00` | `0.00` | `−4.71 / −4.65σ` | `+2.06 / +2.04σ` | `+0.14 / +0.14σ` | `−2.71 / −2.67σ` | `4.71 / 4.65σ` |
| Prof `f=0.03` (`flag=1, n=18`) | `0.0300` | `68.92` | `0.8211` | `−4.92` | `+1.08` | `−3.85 / −2.72σ` | `+2.33 / +2.14σ` | `+0.35 / +0.33σ` | `−2.40 / −2.15σ` | `3.85 / 2.72σ` |
| Prof `f=0.06` (`flag=1, n=18`) | `0.0600` | `69.75` | `0.8275` | `−7.36` | `−1.36` | `−3.08 / −2.18σ` | `+2.79 / +2.56σ` | `+0.72 / +0.68σ` | `−1.87 / −1.68σ` | `3.08 / 2.56σ` |
| **Global best fit (`flag=0`)** | `0.0915` | `70.92` | `0.8292` | `−7.71` | `−1.71` | **`−1.50 / −1.40σ`** | **`+2.69 / +2.68σ`** | **`+0.78 / +0.77σ`** | **`−1.55 / −1.55σ`** | **`2.69 / 2.68σ`** |
| Prof `f=0.12` (`flag=1, n=16`) | `0.1200` | `71.86` | `0.8355` | `−5.76` | `+0.24` | `−1.11 / −0.78σ` | `+3.38 / +3.10σ` | `+1.18 / +1.12σ` | `−1.20 / −1.07σ` | `3.38 / 3.10σ` |
| Prof `f=0.15` (`flag=1, n=18`) | `0.1500` | `73.09` | `0.8358` | `+0.78` | `+6.78` | `+0.05 / +0.03σ` | `+3.40 / +3.12σ` | `+1.20 / +1.13σ` | `−1.17 / −1.05σ` | `3.40 / 3.12σ` |
| Refit `+DES Y6` (`flag=1, n=22`) | `0.0637` | `70.24` | `0.8153` | `−2.78`* | `+3.22`* | — | $Q_{\rm DMAP}\le 3.17\sigma$ | — | — | joint $Q\le 3.92\sigma$† |
| Refit `+eRASS1` (`flag=1, n=20`) | `0.1096` | `71.36` | `0.8386` | `−12.60`* | `−6.60`* | — | — | — | $Q_{\rm DMAP}\le 1.14\sigma$ | — |

*Notes to Table 2: "Fish" uses our direct Fisher uncertainties appropriate to each row: $\Lambda$CDM `(0.244, 0.00672)`, global 9-parameter EDE `(0.956, 0.00889)`, and conditional fixed-$f_{\rm EDE}$ `(0.251, 0.00676)` for the four fixed-$f_{\rm EDE}$ slices. "Lit" conservatively applies the free-EDE benchmark `(1.10, 0.009)` to all $f_{\rm EDE}>0$ rows and `(0.30, 0.007)` to $\Lambda$CDM; even at the upper edge $\sigma_{\rm model}(S_8)=0.010$, every $f_{\rm EDE}>0$ row stays above $+2.05\sigma$ against DES Y6 (`+2.05σ` at `f=0.03`, `+2.46σ` at `f=0.06`, `+2.57σ` at `f=0.0915`, `+2.98σ` at `f=0.12`, `+3.00σ` at `f=0.15`). \*Matched $\Delta\chi^2$ and $\Delta\mathrm{AIC}$ compare the new `EDE + DES Y6` (`2361.87`, `flag=1, n=22`) against refitted `LCDM + DES Y6` (`2364.65`, `flag=1, n=18`), and `EDE + eRASS1` (`2353.09`, `flag=1, n=20`) against refitted `LCDM + eRASS1` (`2365.69`, `flag=1, n=18`), replacing the un-refitted $\Lambda$CDM baselines used previously; because neither side is fully converged (`flag=1`), these are point differences rather than strict one-sided bounds. †Joint 2-probe `EDE + SH0ES (73.04) + DES Y6` gives Fisher $\Delta\chi^2_{\rm joint}=11.32$ ($\sqrt{\Delta\chi^2}=3.36$, 2 dof $p=0.0035$, $2.92\sigma$ Gaussian-equivalent, larger than the uncorrelated sum $1.50^2+2.69^2=9.49$ due to $\rho_{\rm EDE}(H_0,S_8)=+0.448$) and direct `AxiCLASS` Sherman–Morrison $\Delta\chi^2_{\rm joint}\le 15.37$ ($\sqrt{\Delta\chi^2}\le 3.92$, at $f=0.0970, H_0=71.47, S_8=0.8186$).*

**Sharp revised conclusions from Section 2:**
1. **SH0ES + KiDS-Legacy + eRASS1 are simultaneously $<2\sigma$ at the uncalibrated EDE best fit:** Contrary to the earlier zero-model-error calculation (`−2.04σ` SH0ES, `−2.08σ` eRASS1), properly including model uncertainty brings the converged `CMB_SPA_DESI_PP` best fit ($f_{\rm EDE}=0.0915$, $\Delta\mathrm{AIC}=-1.71$) below $2\sigma$ with SH0ES (`−1.40σ` lit / `−1.50σ` Fisher / $Q_{\rm DMAP}\le 1.76\sigma$), KiDS-Legacy (`+0.75–0.79σ`), and eRASS1 (`−1.47 to −1.62σ` lit / `−1.55σ` Fisher / $Q_{\rm DMAP}\le 1.14\sigma$) simultaneously.
2. **Joint SH0ES + DES Y6 obstruction survives across all tested points:** Because $S_8(f_{\rm EDE})$ rises monotonically with $f_{\rm EDE}$ (from `0.8174` to `0.8358`), DES Y6 tension remains above $2\sigma$ at every tested $f_{\rm EDE}>0$ point: `+2.57 to +2.79σ` (lit) / `+2.69σ` (Fisher) / $Q_{\rm DMAP}\le 3.17\sigma$ at the best fit — reaching `<2σ` at $S_8=0.8292$ would require $\sigma_{\rm model}(S_8) > 0.0161$, nearly twice both our Fisher value (`0.00889`) and published EDE uncertainties (`0.008–0.010`). Adding DES Y6 directly pushes $\Delta\mathrm{AIC}$ positive (`+3.22` vs refitted $\Lambda$CDM+DES Y6), while simultaneously adding SH0ES and DES Y6 yields a joint 2-probe Fisher tension $\Delta\chi^2_{\rm joint}=11.32$ ($2.92\sigma$ for 2 dof) amplified by $\rho_{\rm EDE}(H_0,S_8)=+0.448$.
3. **Cross-check with [arXiv:2507.23355](https://arxiv.org/html/2507.23355) Table 2:** On `CMB_SPA_DESI` against Breuval SH0ES (`73.17±0.86`), replacing the measurement-error-only pull (`−3.13σ`) by quadrature (`−1.93σ` at $\sigma(H_0)=1.1$, `−2.10σ` at Fisher `0.956`) and direct `AxiCLASS` $Q_{\rm DMAP}$ (Sherman–Morrison `2.33σ`; 20-eval `Py-BOBYQA` `≤1.61σ` vs lowest observed `base=947.08`) is consistent with [arXiv:2507.23355](https://arxiv.org/html/2507.23355) Table 2 ($Q_{\rm DMAP}=2.4\sigma$, where their $\tau=0.051\pm 0.006$ prior pulls $H_0$ slightly lower than our SRoll2 low-$\ell$ EE).

---

## 3. Revised Scalar-$S_8$ Minimax Analysis (DES Y6 vs eRASS1)

Direct comparison of the published external $S_8$ measurements — **eRASS1 clusters** $S_8=0.85\pm 0.01$ ([arXiv:2609.07834](https://arxiv.org/html/2609.07834) Table 2) and **DES Y6 3x2pt** $S_8=0.789\pm 0.012$ ([arXiv:2607.13283](https://arxiv.org/html/2607.13283) Sec. V.6) — shows a **$3.91\sigma$ direct split** ($(0.85-0.789)/\sqrt{0.01^2+0.012^2}=3.905$; ignoring DES Y3 weak-lensing mass-calibration overlap inside eRASS1).

However, **we withdraw the earlier unconditional statement that no cosmology with a single scalar $S_8$ can lie below $2\sigma$ with both probes** and revise the `2.773σ` number. For a fitted model predicting $S_8 \pm \sigma_m$ (with $\sigma_m \equiv \sigma_{\rm model}(S_8)$), treating both external constraints as independent Gaussians yields the $\sigma_m$-dependent minimax floor:
$$T_{\min}(\sigma_m) = \min_{S_8\in\mathbb R}\max\!\left(\frac{|S_8-\mu_e|}{\sqrt{\sigma_e^2+\sigma_m^2}},\;\frac{|S_8-\mu_d|}{\sqrt{\sigma_d^2+\sigma_m^2}}\right) = \frac{\mu_e-\mu_d}{\sqrt{\sigma_e^2+\sigma_m^2}+\sqrt{\sigma_d^2+\sigma_m^2}},$$
attained at $S_8^*(\sigma_m) = (\mu_e\sqrt{\sigma_d^2+\sigma_m^2}+\mu_d\sqrt{\sigma_e^2+\sigma_m^2})/(\sqrt{\sigma_e^2+\sigma_m^2}+\sqrt{\sigma_d^2+\sigma_m^2})$. Setting $T_{\min}(\sigma_{\rm crit})=2$ gives the exact closed-form threshold (with $S=(\mu_e-\mu_d)/2=0.0305$):
$$\sigma_{\rm crit} = \sqrt{\frac{S^2}{4}-\frac{\sigma_e^2+\sigma_d^2}{2}+\frac{(\sigma_d^2-\sigma_e^2)^2}{4S^2}} = \mathbf{0.01054} \quad (\text{at } S_8^*=0.8209).$$

| Fitted model uncertainty $\sigma_{\rm model}(S_8)$ | Context | Minimax $T_{\min}$ (eRASS1 vs DES Y6) | Optimal $S_8^*$ | Can both be $<2\sigma$? |
|---:|---|---:|---:|:---:|
| `0.0000` | Zero-uncertainty point value (previous bound) | `2.773σ` | `0.8223` | No |
| `0.0067` | Direct $\Lambda$CDM Fisher (`CMB_SPA_DESI_PP`) | `2.364σ` | `0.8215` | No |
| `0.0080` | Lower edge of published EDE $\sigma(S_8)$ | `2.240σ` | `0.8213` | No |
| `0.0089` | Direct EDE Fisher (`CMB_SPA_DESI_PP`) | `2.154σ` | `0.8212` | No |
| `0.0090` | Mid published EDE $\sigma(S_8)$ | `2.144σ` | `0.8212` | No |
| `0.0100` | Upper edge of published EDE $\sigma(S_8)$ | `2.050σ` | `0.8210` | No |
| **`0.01054`** | **Exact $2\sigma$ crossing ($\sigma_{\rm crit}$)** | **`2.000σ`** | **`0.8209`** | **Boundary** |
| `0.0110` | Slightly wider model uncertainty | `1.959σ` | `0.8209` | **Yes** |
| `0.0120` | Moderately wider model uncertainty | `1.872σ` | `0.8208` | **Yes** |

Thus, a cosmology predicting a single scalar $S_8$ **can** sit below $2\sigma$ with both DES Y6 and eRASS1 whenever its inferred uncertainty satisfies $\sigma_{\rm model}(S_8) > 0.01054$; only fits with $\sigma_{\rm model}(S_8) < 0.01054$ (such as current `CMB_SPA_DESI_PP` fits to $\Lambda$CDM and canonical EDE, giving a modest `2.05–2.24σ` floor at `0.008–0.010`) stay above $2\sigma$ under independent Gaussian compressions. By contrast, eRASS1 vs KiDS-Legacy ($0.815^{+0.016}_{-0.021}$) splits by $1.85\sigma$ directly, with minimax `1.14–1.06σ` for $\sigma_m=0.008\text{--}0.010$ (`1.35σ` at $\sigma_m=0$). See `tension_and_minimax.png` for both panels.

---

## 4. Comparison With Prior Art & Explicitly Omitted Requirements

- **[arXiv:2607.13283](https://arxiv.org/html/2607.13283)** (*$H_0$ World Cup II*, Tables 2–6, 10, 12): Uses **free** $\sum m_\nu$; reports uncalibrated EDE $H_0=69.76\pm 0.87$, $\sigma_8=0.8317\pm 0.0082$, $\Omega_m=0.2994\pm 0.0036$, $\Delta_{\rm DMAP}=2.51\sigma$ vs $M_B$, and with the SH0ES $M_B$ prior $\Delta\mathrm{AIC}=-23.40$, $\ln\mathrm{BF}=+10.51\pm 0.07$; adding DES Y6 $S_8$ prior raises tension to $3.5\sigma$ ($M_B$) / $2.9\sigma$ ($H_0$).
- **[arXiv:2505.08051](https://arxiv.org/html/2505.08051)** (Poulin et al. 2025, Table 1, Sec. VI): P-ACT-LBS profile likelihood gives $f_{\rm EDE}=0.09\pm 0.03$, $H_0=71.0\pm 1.1\,\mathrm{km\,s^{-1}\,Mpc^{-1}}$ ($71.96^{+1.08}_{-0.99}$), $Q_{\rm DMAP}=2.0\sigma$ vs SH0ES $M_B$.
- **[arXiv:2507.23355](https://arxiv.org/html/2507.23355)** (Chaubal et al. 2025, Table 2): SPT-3G D1 CMB-SPA + DESI DR2 gives $H_0=69.81^{+0.95}_{-1.2}$, $Q_{\rm MPCL}=2.6\sigma$, $Q_{\rm DMAP}=2.4\sigma$ vs Breuval SH0ES ($73.17\pm 0.86$), $\Delta\mathrm{AIC}=-2.5$.
- **[arXiv:2609.07834](https://arxiv.org/html/2609.07834)** (eRASS1 clusters, Table 2, App. D.2 Table 4): eRASS1+P+ACT+L+DESI DR1 gives $f_{\rm EDE}=0.10^{+0.04}_{-0.03}$, $H_0=71.4\pm 1.4$, $S_8=0.84\pm 0.01$, $\Delta\mathrm{AIC}=-3.5$ (omits cosmic shear, full-shape, SNe Ia, SPT-3G D1, $\ln\mathrm{BF}$).
- **[arXiv:2611.11835](https://arxiv.org/html/2611.11835)** (Gao, Xue, Zhang 2026, Table 6): Post-processing 1-param EDE ($z_c\simeq 3700$) against KiDS-Legacy 357-pt $\xi_\pm$ gives $\Delta\chi^2=+12.2$ (CBS) and $+22.7$ (CBSH) worse than $\Lambda$CDM.
- **[arXiv:2606.19090](https://arxiv.org/html/2606.19090)** (Du et al. 2026, Table 3) & **[arXiv:2611.38373](https://arxiv.org/html/2611.38373)** (Cooray & Melchiorri 2026): Do not jointly evaluate all requested LSS growth likelihoods + $\Delta\mathrm{AIC}$ + $\ln\mathrm{BF}$.

**Explicitly omitted (why `partial`, not `result`):**
1. Log Bayesian evidence $\ln\mathrm{BF}$ for the uncalibrated growth-inclusive canonical 9-parameter EDE fit.
2. Galaxy full-shape EFTofLSS likelihood (BOSS/eBOSS/DESI FS).
3. Full eRASS1 cluster forward-model likelihood (selection function + DES Y3 WL mass-calibration covariance).
4. Full tomographic cosmic-shear likelihoods (DES Y6 and KiDS-Legacy $\xi_\pm$).
5. Global converged scan over $(f_{\rm EDE}, z_c, \theta_i)$ across $10^3\le z_c\le 10^4$.

---

## 5. Weakest Step & Standalone Reproduction

- **Weakest step:** External LSS growth probes (DES Y6, KiDS-Legacy, eRASS1) are treated as independent Gaussian/split-normal $S_8$ compressions rather than full tomographic shear, EFTofLSS full-shape, and forward-modeled cluster likelihoods (omitting scale-dependent EDE power shifts and DES Y3 WL mass-calibration overlap inside eRASS1). In addition, the direct `Py-BOBYQA` $Q_{\rm DMAP}$ refinements and intermediate profile points stopped at `flag=1` (`MAXFUN=16–22`) so direct $Q_{\rm DMAP}$ values are upper bounds (and `EDE_CMB_SPA_DESI_PP` has a `~0.56` flat-valley tolerance between $f_{\rm EDE}=0.0915$ and $0.1096$), the Fisher covariance is a local Gaussian approximation at the best fit, and $\ln\mathrm{BF}$ is omitted.
- **Standalone reproduction** (recomputes `summary_results.json` and `tension_and_minimax.png` directly from the bundled `axiclass_inputs.json` in < 2 s):
```bash
python3 analyze_pc013790.py
```
Upstream `AxiCLASS` v3.3 Fisher and $Q_{\rm DMAP}$ verification logic is documented in `run_fisher_qdmap.py`.
