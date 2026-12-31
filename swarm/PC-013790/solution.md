# `PC-013790`: Joint Expansion and Growth Constraints on Canonical Axion Early Dark Energy

**Verdict target:** `partial` (canonical 9-parameter `AxiCLASS` v3.3 exact Klein–Gordon $n=3$ axion-like EDE with fixed minimal $\sum m_\nu = 0.06\,\mathrm{eV}$, unmodified power-law $P_{\mathcal R}(k)$, $\dot\phi_i=0$, $10^3\le z_c\le 10^4$, and no non-gravitational couplings, fit to CMB-SPA + ACT/Planck PR4 lensing + DESI DR2 BAO + uncalibrated Pantheon+; omits $\ln\mathrm{BF}$, galaxy full-shape EFTofLSS, eRASS1 forward-model likelihood, full tomographic cosmic-shear likelihoods, and a global exhaustive scan over $(f_{\rm EDE}, z_c, \theta_i)$).

---

## 1. Exact Open Question & Revised Partial Answer

Does there exist a parameter region with $f_{\rm EDE}(z_c)>0$ in canonical 9-parameter axion-like EDE ($\sum m_\nu=0.06\,\mathrm{eV}$) that simultaneously:
- **(i)** reduces residual tension to $<2\sigma$ with **both** local Cepheid-calibrated SN Ia $H_0$ **and** late-time cosmic shear, galaxy full-shape clustering, **and** galaxy-cluster abundance $S_8$; and
- **(ii)** satisfies both $\Delta\mathrm{AIC} < 0$ **and** $\ln\mathrm{BF} > 0$ over 6-parameter $\Lambda$CDM in an uncalibrated joint fit?

**Revised result (`partial`):** After reconverging the $\Lambda$CDM and EDE baselines across multiple starting points with Gauss–Newton / Levenberg–Marquardt optimization and recomputing the central-difference Fisher covariances, profile points, and direct `AxiCLASS` v3.3 $Q_{\rm DMAP}$ evaluations, **the reconverged uncalibrated canonical EDE best fit on `CMB_SPA_DESI_PP` ($f_{\rm EDE}=0.1011$, $\log_{10} a_c = -3.5452$, $\theta_i = 2.8213$, $H_0=71.13\,\mathrm{km\,s^{-1}\,Mpc^{-1}}$, $S_8=0.8354$, $\chi^2=2351.09$ vs reconverged $\Lambda$CDM $2359.39$, $\Delta\chi^2=-8.31$, $\Delta\mathrm{AIC}=-2.31$) sits comfortably below $2\sigma$ simultaneously with SH0ES (`-1.26σ` lit / `-1.32σ` Fisher / `Q_DMAP = 1.73σ`), KiDS-Legacy (`+1.08 to +1.14σ` lit / `+1.11σ` Fisher), and eRASS1 (`-1.14 to -1.03σ` lit / `-1.08σ` Fisher / `Q_DMAP = 1.13σ`), while its DES Y6 tension increases to `+2.97 to +3.22σ` (lit) / `+3.09σ` (Fisher) / `Q_DMAP = 3.30σ` and stays above $2\sigma$ at every tested $f_{\rm EDE}>0$ point.** Meanwhile, the compressed scalar-$S_8$ minimax floor between DES Y6 and eRASS1 depends on $\sigma_{\rm model}(S_8)$ and falls below $2\sigma$ for $\sigma_{\rm model}(S_8) > 0.01054$, so it does not exclude all single-$S_8$ cosmologies unconditionally.

---

## 2. Reconverged Baselines, Central-Difference Fisher Uncertainties & Direct $Q_{\rm DMAP}$

All fits use exact `AxiCLASS` v3.3 (commit `ae9609e1`, `HMcode`, $\ell_{\max}=6505$, $P_{k,\max}=2.0\,h/\mathrm{Mpc}$, $\sum m_\nu=0.06\,\mathrm{eV}$, `include_scf_in_delta_m/cb=yes`) with exact profiling of internal calibration nuisances ($A_{\rm planck}$ via 401-point grid scan + local bounded polish across SRoll2 lookup steps; $A_{\rm act}, P_{\rm act}, T_{\rm cal}, E_{\rm cal}$ via L-BFGS-B). Reconverging from multiple starting points lowered both $\Lambda$CDM and EDE baselines relative to the earlier `Py-BOBYQA` fits:
- **`CMB_SPA_DESI_PP`:** $\Lambda$CDM drops from `2360.07` to `2359.39` (`-0.67`, verified from a perturbed start at `2388.73` and central-difference gradient norm `0.062σ`, $H_0=67.96$, $S_8=0.8203$). Canonical EDE drops from `2352.35` (and the earlier `2351.79` eRASS1-run point) to **`2351.09`** (`-1.27`, verified by a 4-evaluation central-Newton polish returning `2351.09` with no lower neighbor across all 18 central finite-difference steps; $f_{\rm EDE}=0.1011$, $\log_{10} a_c=-3.5452$, $\theta_i=2.8213$, $H_0=71.13$, $S_8=0.8354$, $\Delta\chi^2=-8.31$, $\Delta\mathrm{AIC}=-2.31$).
- **`CMB_SPA_DESI` (without Pantheon+):** $\Lambda$CDM drops from `954.84` to `954.35` ($H_0=68.02$, $S_8=0.8189$). Canonical EDE evaluated across three distinct starts (transferred `CMB_SPA_DESI_PP` minimum, earlier `947.08` SH0ES-run point, and their midpoint) drops from `947.89` (and `947.08`) to **`945.02`** ($\Delta\chi^2=-9.33$, $\Delta\mathrm{AIC}=-3.33$, $f_{\rm EDE}=0.1011$, $H_0=71.13$, $S_8=0.8354$).
- **`P_ACT_L_DESI_PP`:** $\Lambda$CDM drops from `2198.62` to `2198.32` ($H_0=68.01$, $S_8=0.8189$); EDE drops from `2189.88` to **`2187.96`** ($\Delta\chi^2=-10.37$, $\Delta\mathrm{AIC}=-4.37$).
- **Baseline audit:** Across all 70+ logged `AxiCLASS` evaluations (including all profile slices and all prior-included $Q_{\rm DMAP}$ runs), **no** evaluation achieves a lower uncalibrated $\chi^2_{\rm base}$ than `2351.09` (`EDE_CMB_SPA_DESI_PP`), `2359.39` (`LCDM_CMB_SPA_DESI_PP`), or `945.02` (`EDE_CMB_SPA_DESI`). Because global optimality over the entire non-convex 9D domain $10^3\le z_c\le 10^4$ is not proved, we drop the earlier characterization of $Q_{\rm DMAP}$ values as strict upper bounds and report them directly as finite-budget local-minimization estimates relative to the reconverged baselines.

We quantify residual tensions by **three complementary methods**:

1. **Direct central-difference Gauss–Newton / Fisher covariance at the reconverged `CMB_SPA_DESI_PP` minima** (profiling calibrations via exact Schur complement; diagonal $F_{{\rm eff},ii}$ validated against central finite-difference $\frac{1}{2}\partial^2\chi^2_{\rm prof}/\partial\theta_i^2$ with ratios `0.944–1.012` for $\Lambda$CDM and `0.709–1.012` for EDE, where the mildly non-linear $\theta_i$ accounts for the low end):
   - **$\Lambda$CDM (`CMB_SPA_DESI_PP`):** $\sigma(H_0)=0.244\,\mathrm{km\,s^{-1}\,Mpc^{-1}}$, $\sigma(S_8)=0.00687$, $\sigma(\Omega_m)=0.00336$, $\sigma(\sigma_8)=0.00466$, $\rho(H_0,S_8)=-0.714$.
   - **Free 9-parameter EDE (`CMB_SPA_DESI_PP`):** $\sigma(H_0)=1.006\,\mathrm{km\,s^{-1}\,Mpc^{-1}}$, $\sigma(S_8)=0.00907$, $\sigma(f_{\rm EDE})=0.0303$, $\sigma(\Omega_m)=0.00358$, $\sigma(\sigma_8)=0.00884$, $\rho(H_0,S_8)=+0.477$. Note that $\sigma_{\rm Fisher}(S_8)=0.00907$ sits squarely in the published $0.008\text{--}0.010$ range, and the **positive** correlation $\rho(H_0,S_8)=+0.477$ reflects the EDE trade-off (raising $H_0$ via $f_{\rm EDE}$ requires higher $\omega_{\rm cdm}$, raising $S_8$).
   - **Conditional fixed-$f_{\rm EDE}$ slices:** Fixing $f_{\rm EDE}$ alone (freeing $z_c, \theta_i$ and the 6 $\Lambda$CDM parameters) gives $\sigma(H_0\mid f_{\rm EDE})=0.258\,\mathrm{km\,s^{-1}\,Mpc^{-1}}$, $\sigma(S_8\mid f_{\rm EDE})=0.00696$, and $\rho(H_0,S_8\mid f_{\rm EDE})=-0.724$ (fixing all 3 EDE parameters gives $0.250$, $0.00685$, $-0.741$).

2. **Literature-calibrated model uncertainties (sensitivity check):**
   - **EDE:** $\sigma_{\rm model}(H_0)=1.1\,\mathrm{km\,s^{-1}\,Mpc^{-1}}$ ([arXiv:2505.08051](https://arxiv.org/html/2505.08051); [arXiv:2507.23355](https://arxiv.org/html/2507.23355) Table 2; [arXiv:2607.13283](https://arxiv.org/html/2607.13283) Table 12) and $\sigma_{\rm model}(S_8)\in[0.008, 0.010]$ ([arXiv:2609.07834](https://arxiv.org/html/2609.07834) Table 2; [arXiv:2607.13283](https://arxiv.org/html/2607.13283) Table 12; [arXiv:2606.19090](https://arxiv.org/html/2606.19090) Table 3).
   - **$\Lambda$CDM:** $\sigma_{\rm model}(H_0)=0.30$ and $\sigma_{\rm model}(S_8)=0.007$ (range $0.006\text{--}0.008$).

3. **Direct non-linear `AxiCLASS` v3.3 $Q_{\rm DMAP}$ evaluations:** $Q_{\rm DMAP}(X)=\sqrt{\chi^2(D_{\rm base}+X)-\chi^2_{\min}(D_{\rm base})}$ (Raveri & Hu 2019, [arXiv:1806.04649](https://arxiv.org/abs/1806.04649)), evaluated at the reconverged $\Lambda$CDM chord Gauss–Newton optima (`+DES Y6`, `+eRASS1`, `+SH0ES 73.04`, all `converged=True`) and at the exact central-difference Fisher Sherman–Morrison optima for EDE (`+SH0ES 73.04`, `+DES Y6`, `+eRASS1`, `+SH0ES 73.04 + DES Y6`), every one of which has $\chi^2_{\rm base} > \chi^2_{\min}(D_{\rm base})$ (positive margins `+0.63` to `+5.26`).

### Table 1: Reconverged Global Best-Fit Residual Tensions (Quadrature vs Direct $Q_{\rm DMAP}$)

| Model & Dataset | $f_{\rm EDE}$ | $H_0$ | $S_8$ | $\chi^2$ | $\Delta\chi^2$ | $\Delta\mathrm{AIC}$ | Method / $(\sigma_{H_0},\,\sigma_{S_8})$ | $T_{\rm SH0ES}$ (`73.04±1.04`) | $T_{\rm SH0ES}$ (`73.17±0.86`) | $T_{\rm DES\,Y6}$ (`0.789±0.012`) | $T_{\rm KiDS}$ (`0.815+0.016/-0.021`) | $T_{\rm eRASS1}$ (`0.85±0.01`) |
|---|---:|---:|---:|---:|---:|---:|---|---:|---:|---:|---:|---:|
| $\Lambda$CDM `CMB_SPA_DESI_PP` | `0.0000` | `67.96` | `0.8203` | `2359.39` | `0.00` | `0.00` | Fisher `(0.244, 0.0069)` | `−4.75σ` | `−5.82σ` | `+2.26σ` | `+0.30σ` | `−2.45σ` |
| $\Lambda$CDM `CMB_SPA_DESI_PP` | `0.0000` | `67.96` | `0.8203` | `2359.39` | `0.00` | `0.00` | Lit `(0.30, 0.006–0.008)` | `−4.69σ` | `−5.72σ` | `+2.33..+2.17σ` | `+0.31..+0.30σ` | `−2.55..−2.32σ` |
| $\Lambda$CDM `CMB_SPA_DESI_PP` | `0.0000` | `67.96` | `0.8203` | `2359.39` | `0.00` | `0.00` | Direct $Q_{\rm DMAP}$ (GN) | `4.75σ` | — | `2.26σ` | — | `2.47σ` |
| **EDE `CMB_SPA_DESI_PP`** | `0.1011` | `71.13` | `0.8354` | `2351.09` | `−8.31` | `−2.31` | **Lit `(1.10, 0.008–0.010)`** | **`−1.26σ`** | **`−1.46σ`** | **`+3.22..+2.97σ`** | **`+1.14..+1.08σ`** | **`−1.14..−1.03σ`** |
| **EDE `CMB_SPA_DESI_PP`** | `0.1011` | `71.13` | `0.8354` | `2351.09` | `−8.31` | `−2.31` | **Fisher `(1.006, 0.0091)`** | **`−1.32σ`** | **`−1.54σ`** | **`+3.09σ`** | **`+1.11σ`** | **`−1.08σ`** |
| **EDE `CMB_SPA_DESI_PP`** | `0.1011` | `71.13` | `0.8354` | `2351.09` | `−8.31` | `−2.31` | **Direct $Q_{\rm DMAP}$ (SM)** | **`1.73σ`** | — | **`3.30σ`** | — | **`1.13σ`** |
| EDE `P_ACT_L_DESI_PP` | `0.1011` | `71.13` | `0.8354` | `2187.96` | `−10.37` | `−4.37` | Lit `(1.10, 0.008–0.010)` | `−1.26σ` | `−1.46σ` | `+3.22..+2.97σ` | `+1.14..+1.08σ` | `−1.14..−1.03σ` |
| EDE `CMB_SPA_DESI` | `0.1011` | `71.13` | `0.8354` | `945.02` | `−9.33` | `−3.33` | Lit `(1.10, 0.008–0.010)` | `−1.26σ` | `−1.46σ` | `+3.22..+2.97σ` | `+1.14..+1.08σ` | `−1.14..−1.03σ` |

*Note: On `CMB_SPA_DESI` without Pantheon+, `EDE_CMB_SPA_DESI` was checked across three starting points (including the earlier `947.08` SH0ES-run point and the reconverged `CMB_SPA_DESI_PP` point), finding `945.02` vs reconverged $\Lambda$CDM `954.35`; our higher $H_0=71.13$ relative to [arXiv:2507.23355] Table 2 ($H_0=69.81^{+0.95}_{-1.2}$, $Q_{\rm DMAP}=2.4\sigma$) reflects our Planck SRoll2 low-$\ell$ EE ($\tau\approx 0.061$) versus their $\tau=0.051\pm 0.006$ prior.*

### Table 2: 1D $f_{\rm EDE}$ Profile & Matched $S_8$-Prior Comparisons on `CMB_SPA_DESI_PP`

| Point | $f_{\rm EDE}$ | $H_0$ | $S_8$ | $\chi^2$ | $\Delta\chi^2_{\rm vs\,\Lambda CDM}$ | $\Delta\mathrm{AIC}$ | $T_{\rm SH0ES}$ (Fish / Lit) | $T_{\rm DES\,Y6}$ (Fish / Lit) | $T_{\rm KiDS}$ (Fish / Lit) | $T_{\rm eRASS1}$ (Fish / Lit) | $\max|T|$ (SH0ES, DES) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $\Lambda$CDM (reconv.) | `0.0000` | `67.96` | `0.8203` | `2359.39` | `0.00` | `0.00` | `−4.75 / −4.69σ` | `+2.26 / +2.25σ` | `+0.30 / +0.30σ` | `−2.45 / −2.43σ` | `4.75 / 4.69σ` |
| Prof `f=0.03`* | `0.0300` | `68.92` | `0.8211` | `2355.14` | `−4.25` | `+1.75` | `−3.85 / −2.72σ` | `+2.31 / +2.14σ` | `+0.35 / +0.33σ` | `−2.37 / −2.15σ` | `3.85 / 2.72σ` |
| Prof `f=0.06`* | `0.0600` | `69.75` | `0.8275` | `2352.70` | `−6.69` | `−0.69` | `−3.07 / −2.18σ` | `+2.77 / +2.56σ` | `+0.71 / +0.68σ` | `−1.85 / −1.68σ` | `3.07 / 2.56σ` |
| **Global best fit (reconv.)** | `0.1011` | `71.13` | `0.8354` | `2351.09` | **`−8.31`** | **`−2.31`** | **`−1.32 / −1.26σ`** | **`+3.09 / +3.10σ`** | **`+1.11 / +1.11σ`** | **`−1.08 / −1.08σ`** | **`3.09 / 3.10σ`** |
| Prof `f=0.12` (8D-free) | `0.1200` | `71.76` | `0.8390` | `2352.01` | `−7.39` | `−1.39` | `−1.20 / −0.85σ` | `+3.61 / +3.34σ` | `+1.38 / +1.31σ` | `−0.90 / −0.81σ` | `3.61 / 3.34σ` |
| Prof `f=0.15`* | `0.1500` | `73.09` | `0.8358` | `2360.84` | `+1.45` | `+7.45` | `+0.05 / +0.03σ` | `+3.38 / +3.12σ` | `+1.19 / +1.13σ` | `−1.16 / −1.05σ` | `3.38 / 3.12σ` |
| Refit `+DES Y6` (SM) | `0.0663` | `70.23` | `0.8179` | `2362.00` | `−2.52`† | `+3.48`† | — | $Q_{\rm DMAP}=3.30\sigma$ | — | — | joint $Q=3.89\sigma$‡ |
| Refit `+eRASS1` (SM) | `0.1146` | `71.47` | `0.8419` | `2352.37` | `−13.13`† | `−7.13`† | — | — | — | $Q_{\rm DMAP}=1.13\sigma$ | — |

*Notes to Table 2: "Fish" uses our central-difference Fisher uncertainties: $\Lambda$CDM `(0.244, 0.00687)`, global 9-parameter EDE `(1.006, 0.00907)`, and conditional fixed-$f_{\rm EDE}$ `(0.258, 0.00696)` for the four fixed-$f_{\rm EDE}$ slices. "Lit" conservatively applies `(1.10, 0.009)` to all $f_{\rm EDE}>0$ rows and `(0.30, 0.007)` to $\Lambda$CDM; even at $\sigma_{\rm model}(S_8)=0.010$, every $f_{\rm EDE}>0$ row stays above $+2.05\sigma$ against DES Y6 (`+2.05σ` at `f=0.03`, `+2.46σ` at `f=0.06`, `+2.97σ` at `f=0.1011`, `+3.20σ` at `f=0.12`, `+3.00σ` at `f=0.15`). \*At `f=0.12`, the 8D-free conditional-Fisher shift lowered $\chi^2$ by `-2.29` (from `2354.30` to `2352.01`); at large $|\Delta f|$ (`f=0.03, 0.06, 0.15`), single-step linear conditional extrapolation gave higher $\chi^2$ (`2381.31`, `2354.47`, `2360.88`), so we retain the lower earlier `Py-BOBYQA` evaluations (`2355.14`, `2352.70`, `2360.84`) and mark those slices unconverged in `axiclass_inputs.json`. †Matched $\Delta\chi^2$ and $\Delta\mathrm{AIC}$ compare `EDE + DES Y6` (`2362.00`) against reconverged `LCDM + DES Y6` (`2364.51`, `converged=True`), and `EDE + eRASS1` (`2352.37`) against reconverged `LCDM + eRASS1` (`2365.50`, `converged=True`). ‡Joint 2-probe `EDE + SH0ES (73.04) + DES Y6` gives central-Fisher $\Delta\chi^2_{\rm joint}=13.46$ ($\sqrt{\Delta\chi^2}=3.67$, 2 dof $p=0.0012$, $3.24\sigma$ Gaussian-equivalent, amplified by $\rho_{\rm EDE}(H_0,S_8)=+0.477$) and direct `AxiCLASS` Sherman–Morrison $\Delta\chi^2_{\rm joint}=15.16$ ($\sqrt{\Delta\chi^2}=3.89$, 2 dof $3.48\sigma$, at $f=0.1013, H_0=71.53, S_8=0.8225$).*

**Key conclusions from Section 2:**
1. **SH0ES + KiDS-Legacy + eRASS1 are simultaneously $<2\sigma$ at the reconverged EDE best fit:** Reconverging from `f_EDE = 0.0915` to `f_EDE = 0.1011` (`H0 = 71.13`, `S8 = 0.8354`, $\Delta\mathrm{AIC}=-2.31$) further improves agreement with SH0ES (`−1.26σ` lit / `−1.32σ` Fisher / `Q_DMAP = 1.73σ`) and eRASS1 (`−1.14 to −1.03σ` lit / `−1.08σ` Fisher / `Q_DMAP = 1.13σ`), while keeping KiDS-Legacy well below $2\sigma$ (`+1.08 to +1.14σ` lit / `+1.11σ` Fisher).
2. **Joint SH0ES + DES Y6 obstruction strengthens after reconvergence:** Because reconverging shifts $f_{\rm EDE}$ higher (`0.0915 -> 0.1011`), $S_8$ rises from `0.8292` to `0.8354`, pushing DES Y6 tension up to `+2.97 to +3.22σ` (lit) / `+3.09σ` (Fisher) / `Q_DMAP = 3.30σ` (reaching `<2σ` at $S_8=0.8354$ would require $\sigma_{\rm model}(S_8) > 0.0199$, more than twice both our Fisher value `0.00907` and published EDE uncertainties `0.008–0.010`). Adding DES Y6 pushes $\Delta\mathrm{AIC}$ positive (`+3.48` vs reconverged $\Lambda$CDM+DES Y6), while simultaneously adding SH0ES and DES Y6 yields a joint 2-probe Fisher tension $\Delta\chi^2_{\rm joint}=13.46$ ($3.24\sigma$ for 2 dof; direct `AxiCLASS` `15.16`, $3.48\sigma$).

---

## 3. Revised Scalar-$S_8$ Minimax Analysis (DES Y6 vs eRASS1)

Direct comparison of the published external $S_8$ measurements — **eRASS1 clusters** $S_8=0.85\pm 0.01$ ([arXiv:2609.07834](https://arxiv.org/html/2609.07834) Table 2) and **DES Y6 3x2pt** $S_8=0.789\pm 0.012$ ([arXiv:2607.13283](https://arxiv.org/html/2607.13283) Sec. V.6) — shows a **$3.91\sigma$ direct split** (ignoring DES Y3 weak-lensing mass-calibration overlap inside eRASS1).

However, **we withdraw any unconditional claim that no single-$S_8$ cosmology can lie below $2\sigma$ with both probes.** For a fitted model predicting $S_8 \pm \sigma_m$ ($\sigma_m \equiv \sigma_{\rm model}(S_8)$), treating both external constraints as independent Gaussians yields the $\sigma_m$-dependent minimax floor:
$$T_{\min}(\sigma_m) = \min_{S_8\in\mathbb R}\max\!\left(\frac{|S_8-\mu_e|}{\sqrt{\sigma_e^2+\sigma_m^2}},\;\frac{|S_8-\mu_d|}{\sqrt{\sigma_d^2+\sigma_m^2}}\right) = \frac{\mu_e-\mu_d}{\sqrt{\sigma_e^2+\sigma_m^2}+\sqrt{\sigma_d^2+\sigma_m^2}},$$
crossing $2\sigma$ at the exact closed-form threshold $\sigma_{\rm crit} = \mathbf{0.01054}$ (at $S_8^* = 0.8209$).

| Fitted model uncertainty $\sigma_{\rm model}(S_8)$ | Context | Minimax $T_{\min}$ (eRASS1 vs DES Y6) | Optimal $S_8^*$ | Can both be $<2\sigma$? |
|---:|---|---:|---:|:---:|
| `0.0000` | Zero-uncertainty point value | `2.773σ` | `0.8223` | No |
| `0.0069` | Reconverged $\Lambda$CDM Fisher (`CMB_SPA_DESI_PP`) | `2.350σ` | `0.8215` | No |
| `0.0080` | Lower edge of published EDE $\sigma(S_8)$ | `2.240σ` | `0.8213` | No |
| `0.0090` | Mid published EDE $\sigma(S_8)$ | `2.144σ` | `0.8212` | No |
| `0.0091` | Reconverged EDE Fisher (`CMB_SPA_DESI_PP`) | `2.137σ` | `0.8211` | No |
| `0.0100` | Upper edge of published EDE $\sigma(S_8)$ | `2.050σ` | `0.8210` | No |
| **`0.01054`** | **Exact $2\sigma$ crossing ($\sigma_{\rm crit}$)** | **`2.000σ`** | **`0.8209`** | **Boundary** |
| `0.0110` | Slightly wider model uncertainty | `1.959σ` | `0.8209` | **Yes** |
| `0.0120` | Moderately wider model uncertainty | `1.872σ` | `0.8208` | **Yes** |

Thus, fits with $\sigma_{\rm model}(S_8) > 0.01054$ can sit below $2\sigma$ with both DES Y6 and eRASS1, whereas current `CMB_SPA_DESI_PP` fits ($\sigma_{\rm model}(S_8) \approx 0.0069\text{--}0.010$) remain modestly above $2\sigma$ (`2.05–2.35σ`) under independent Gaussian compressions. By contrast, eRASS1 vs KiDS-Legacy ($0.815^{+0.016}_{-0.021}$) splits by $1.85\sigma$ directly (minimax `1.14–1.06σ` for $\sigma_m=0.008\text{--}0.010$). See `tension_and_minimax.png`.

---

## 4. Comparison With Prior Art & Explicitly Omitted Requirements

- **[arXiv:2607.13283](https://arxiv.org/html/2607.13283)** (*$H_0$ World Cup II*, Tables 2–6, 10, 12): Uses free $\sum m_\nu$; uncalibrated EDE $H_0=69.76\pm 0.87$, $\sigma_8=0.8317\pm 0.0082$, $\Delta_{\rm DMAP}=2.51\sigma$ vs $M_B$; adding DES Y6 $S_8$ prior raises tension to $3.5\sigma$ ($M_B$) / $2.9\sigma$ ($H_0$).
- **[arXiv:2505.08051](https://arxiv.org/html/2505.08051)** (Poulin et al. 2025, Table 1, Sec. VI): P-ACT-LBS profile likelihood $f_{\rm EDE}=0.09\pm 0.03$, $H_0=71.0\pm 1.1$, $Q_{\rm DMAP}=2.0\sigma$ vs SH0ES $M_B$.
- **[arXiv:2507.23355](https://arxiv.org/html/2507.23355)** (Chaubal et al. 2025, Table 2): SPT-3G D1 CMB-SPA + DESI DR2 gives $H_0=69.81^{+0.95}_{-1.2}$, $Q_{\rm DMAP}=2.4\sigma$ vs Breuval SH0ES ($73.17\pm 0.86$), $\Delta\mathrm{AIC}=-2.5$.
- **[arXiv:2609.07834](https://arxiv.org/html/2609.07834)** (eRASS1 clusters, Table 2): eRASS1+P+ACT+L+DESI DR1 gives $f_{\rm EDE}=0.10^{+0.04}_{-0.03}$, $H_0=71.4\pm 1.4$, $S_8=0.84\pm 0.01$, $\Delta\mathrm{AIC}=-3.5$.
- **[arXiv:2611.11835](https://arxiv.org/html/2611.11835)** (Gao, Xue, Zhang 2026, Table 6): Post-processing 1-param EDE against KiDS-Legacy $\xi_\pm$ gives $\Delta\chi^2=+12.2$ (CBS) and $+22.7$ (CBSH) worse than $\Lambda$CDM.
- **[arXiv:2606.19090](https://arxiv.org/html/2606.19090)** (Du et al. 2026) & **[arXiv:2611.38373](https://arxiv.org/html/2611.38373)** (Cooray & Melchiorri 2026): Do not jointly evaluate all requested LSS growth likelihoods + $\Delta\mathrm{AIC}$ + $\ln\mathrm{BF}$.

**Explicitly omitted (why `partial`, not `result`):**
1. Log Bayesian evidence $\ln\mathrm{BF}$ for the uncalibrated growth-inclusive canonical 9-parameter EDE fit.
2. Galaxy full-shape EFTofLSS likelihood (BOSS/eBOSS/DESI FS).
3. Full eRASS1 cluster forward-model likelihood (selection function + DES Y3/Y6 WL mass-calibration covariance).
4. Full tomographic cosmic-shear likelihoods (DES Y6 and KiDS-Legacy $\xi_\pm$).
5. Global exhaustive scan over $(f_{\rm EDE}, z_c, \theta_i)$ across $10^3\le z_c\le 10^4$.

---

## 5. Weakest Step & Standalone Reproduction

- **Weakest step:** External LSS growth probes (DES Y6, KiDS-Legacy, eRASS1) are treated as independent Gaussian/split-normal $S_8$ compressions rather than full tomographic shear, EFTofLSS full-shape, and forward-modeled cluster likelihoods. Additionally, while the global `CMB_SPA_DESI_PP` $\Lambda$CDM and EDE baselines were reconverged with central-difference verification and all prior-included runs have $\chi^2_{\rm base} > \chi^2_{\min}(D_{\rm base})$, the off-peak profile slices `f=0.03, 0.06, 0.15` retain earlier `Py-BOBYQA` evaluations where single-step linear conditional extrapolation overshot, the direct EDE $Q_{\rm DMAP}$ runs are evaluated at the central-difference Fisher Sherman–Morrison optima without full non-linear global search (so we do not claim strict upper bounds), and $\ln\mathrm{BF}$ is omitted.
- **Standalone reproduction** (recomputes `summary_results.json` and `tension_and_minimax.png` directly from `axiclass_inputs.json` in < 2 s):
```bash
python3 analyze_pc013790.py
```
Upstream `AxiCLASS` v3.3 configuration and verification logic is in `run_fisher_qdmap.py`.
