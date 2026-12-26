# PC-005496: Physical Criterion for Selecting the Characteristic Polymer Relaxation Time in Mixed Shear–Extensional Channel Flows

**Target Problem**: `PC-005496` (*"Physical criterion for selecting the characteristic polymer relaxation time in mixed shear-extensional channel flows"*, posed by Hu, Hwang, Boyko & Stone, *arXiv:2607.10973v3*, Jul 2026).

**Verdict**: **`partial`** — we provide (1) a decisive falsification of every single constant scalar relaxation time ($\lambda_z$, $\lambda_e$, $\bar\lambda_1 = \chi\lambda_z$, and $\lambda_{N_1}$) across 10 published pressure-drop datasets (2 PIB fluids $\times$ 5 planar and axisymmetric geometries) plus all 5 rheological measurements, (2) a zero-$\Delta P$-tuned **multimode `mFENE-CR` criterion** (SAOS-fitted 3-mode Prony spectrum and parameter-free discrete $\theta$-Zimm spectrum) that resolves the contradiction between high-frequency SAOS, steady-shear $\Psi_1$, CaBER coil–stretch onset, planar contraction/expansion/C–E, and steady axisymmetric $\Delta\mathcal{P} > 1$, (3) an exact analytical Zimm first-moment theorem proving why linear mode superposition alone cannot give $\lambda_z/\lambda_{N_1}\approx 10$, (4) exact stress decompositions separating shear-thinning viscosity matching from viscoelastic normal-stress effects, and (5) a coil–stretch-gated scalar diagnostic ($Wi_{\mathrm{ext}} = \lambda_z \dot\epsilon_{\mathrm{cl}} = 1/2$). It is marked **`partial`** (rather than a complete closure) because full 3D rectangular-duct multimode viscoelastic FEM is not executed (leaving an explicit `0.07–0.12` offset on smooth 4:1 contractions between our 1-pass ultra-dilute lubrication calculation and Hu et al.'s 3D finite-$\beta_p$ COMSOL curve), sharp 90° re-entrant corners at high $Wi_z$ exhibit non-integrable viscoelastic stress growth (explicitly bracketed by mesh refinement), and no dumbbell model reproduces the non-monotonic low-$\dot\gamma$ rise of $\Psi_1(\dot\gamma)$.

---

## 1. Executive Summary & Core Criterion

1. **No single constant scalar relaxation time works across geometries and fluids.** Using exact zero-free-parameter predictions against 10 digitized flush/recessed experimental curves from `arXiv:2607.10973v3` (both 2.8 MDa PIB Fluid 1 and 1.27 MDa PIB Fluid 2):
   - **$\lambda_z \approx \lambda_{\mathrm{caber}}$** (`0.227/0.224 s` F1; `0.137 s` F2) in `mFENE-CR` captures the CaBER vertical strain-hardening jump ($\dot\epsilon \approx 2.80\text{ s}^{-1}$) and the smooth 4:1 high-$De_z$ plateau, **but** fails severely on steady-shear $\Psi_1$ (`2.04x` F1, `2.67x` F2), SAOS (`logRMSE = 0.82/0.96`), smooth 1:4 expansion (`RMSE = 0.267, bias = +0.264`), smooth 4:1:4 C–E (`9.1%`), abrupt 4:1 C (mesh-converged plunge to **`0.864`** at $Wi_z=7.6$ vs measured `1.018±0.082`, with corner-saturated spike to `1.281` at $Wi_z=22.7$, `trA=1186/1296=0.915 L^2`; converged-only `RMSE = 0.218`, all-runs `0.208`), abrupt 4:1:4 C–E (`0.341` all-runs / `0.041` converged $De_z\le 0.89$), and axisymmetric 4:1:4 C–E (`0.706` F1 / `0.233` converged $Wi_z=9$; `1.060` F2 / `0.781` converged).
   - **$\lambda_{N_1}$** (`0.0228 s` F1; `0.0082 s` F2) matches planar shear-dominated flows (smooth 1:4 E `RMSE = 0.040`, smooth 4:1:4 C–E `3.0%`, abrupt 4:1 C `0.049/0.040`, abrupt 4:1:4 C–E `0.023/0.017`), **but** completely misses CaBER hardening ($\eta_{\mathrm{ext}} = 6.9$ vs `286 Pa s` at `2.8 s^{-1}`), Fluid 2 smooth 4:1 C (`RMSE_c = 0.195, bias = +0.185`), and the steady $\Delta\mathcal{P} > 1$ enhancement in axisymmetric 4:1:4 C–E (`0.937` fine-mesh vs `1.329` F1; `0.897–1.042` vs `1.401` F2).
   - **Exact Zimm zero-shear first moment $\bar\lambda_1 = \chi\lambda_z = 0.33\lambda_z$** (`0.0749 s` F1; `0.0452 s` F2) achieves the lowest all-runs 10-dataset mean flow RMSE (`0.0915`, mean $\chi^2_{\mathrm{red}} = 7.61$, pooled `9.13`; converged-only `0.0993`, pooled `10.92`, **vs** `0.1972 / 29.21` for $\lambda_z$ and `0.0941 / 11.08` for $\lambda_{N_1}$), capturing axisymmetric $\Delta\mathcal{P} > 1$ (`1.147` fine-mesh F1; `1.053–1.575` F2) and smooth 4:1 C (`0.086` F1; `0.072` F2) — **yet** still misses the CaBER onset (`7.8` vs `286 Pa s` at `2.8 s^{-1}`) and overshoots smooth 1:4 E (`+0.165`).

2. **More than one relaxation mode IS strictly required.** A **3-mode Prony spectrum fitted strictly to linear SAOS** ($G', G'' - \eta_s\omega$, zero tuning to $N_1$, CaBER, or $\Delta P$) in a shear-viscosity-matched multimode `mFENE-CR` fluid ($\eta_s(\dot\gamma) = \eta_{\mathrm{Carreau}}(\dot\gamma) - \sum_k \eta_{p,k}$, same CaBER $L$ per mode) **automatically recovers both timescales for both fluids**:
   - **Fluid 1**: $\lambda = [0.2157, 0.0234, 0.0234]\text{ s}$ (degenerate with **2-mode Prony**, `rmse_log = 0.138906581587` identical to 12 digits — explaining Hu et al.'s remark that 3 modes yield no extra independent scale! The two distinct scales are $\lambda_1 \approx \lambda_z = 0.227\text{ s}$ carrying `49.5%` of $\eta_p$, and $\lambda_2 \approx \lambda_{N_1} = 0.0228\text{ s}$ carrying `50.5%`; `SAOS logRMSE = 0.139` vs Hu 2-mode `0.215` and Zimm D1 `0.399`).
   - **Fluid 2**: $\lambda = [0.1396, 0.0180, 0.0005]\text{ s}$ ($\lambda_1 \approx \lambda_z = 0.137\text{ s}$, $\lambda_2 \approx \lambda_{N_1,\mathrm{peak}} = 0.0176\text{ s}$, while $\lambda_3$ hits the lower optimization bound `0.000500 s` with $\eta_{p,3} = 0.209\text{ Pa s}$, absorbing viscous/solvent subtraction uncertainty; `SAOS logRMSE = 0.022`).
   - While `mFENE-CR(λ_N1)` achieves slightly lower *unweighted* 9-dataset $\Delta P$ RMSE (`0.0786` vs `0.0885`, excluding all of `F2_ax`), **`Prony-3 mFENE-CR` wins jointly across rheology + flow AND wins strictly-converged-only pooled $\chi^2_{\mathrm{red}}$ across all 10 datasets**: SAOS (`0.139 / 0.022`), high-shear $\Psi_1$ (`1.38x / 1.23x`), CaBER coil–stretch onset (`189.8 Pa s` at `2.80 s^{-1}`), smooth 4:1 C (`0.090, bias +0.002` F1), abrupt 4:1 C (`0.048` on $Q=20\text{--}90$, `bias -0.004, chi2_red = 2.08` F1; `0.050` F2), abrupt 4:1:4 C–E (`0.052` F1; `0.018` F2), and steady axisymmetric $\Delta\mathcal{P} > 1$ (`1.11–1.44` F1 vs `0.94–1.33`, fine-mesh `1.498`; `1.006–1.360` for $Wi_z\le 43$ F2 vs `1.015–1.209`). **Strictly converged only (`rhs_rel < 5e-3`, no extrapolation, 10 ds / 75 pts):** `Prony-3 mFENE-CR` gets `RMSE = 0.1032`, mean $\chi^2_{\mathrm{red}} = $ **`7.97`**, pooled $\chi^2_{\mathrm{red}} = $ **`7.60`** (vs `λ_z`: `0.1972 / 54.95 / 29.21`; `χλ_z`: `0.0993 / 9.52 / 10.92`; `λ_N1`: `0.0941 / 9.89 / 11.08`). Excluding only `F2_ax Wi_z=54` (`Wi_z<=43.4`): `Prony-3` gives `F2_ax = 0.2098 / 38.01` and 10-ds `0.1006 / 6.66` (pooled `6.60`); excluding the entire `F2_ax` dataset (9 ds): `0.0885 / 3.18` (pooled `2.97`, lowest pooled $\chi^2_{\mathrm{red}}$).
   - Even with **zero free spectrum parameters**, the textbook discrete $\theta$-Zimm spectrum ($\lambda_k = \lambda_z k^{-3/2}, \eta_{p,k}\propto\lambda_k$, $M=8$) beats single-mode `mFENE-CR(λ_z)` on every single Fluid 1 geometry (6-dataset converged mean `RMSE = 0.1099`, mean $\chi^2_{\mathrm{red}} = 5.71$, pooled `4.65`) and hits CaBER onset (`240.7 Pa s` at `2.80 s^{-1}`), though `M=4` overweights the slowest mode on Fluid 2 axisymmetric C–E.

3. **Physical Selection Criterion (why each time dominates where it does):**
   - In **shear- or compression-dominated planar flows** where the centerline extensional Weissenberg number is subcritical ($Wi_{\mathrm{ext}} = \lambda_z \dot\epsilon_{\mathrm{cl}} < 1/2$, or $\dot\epsilon_{\mathrm{cl}} < 0$ in smooth 1:4 expansion, and planar abrupt C/C–E where fast modes carry the wall shear stress), the **effective shear-normal-stress scale $\lambda_{N_1}$** governs $\Delta\mathcal{P}$.
   - Once **uniaxial or planar extensional strain rate exceeds the coil–stretch threshold** ($Wi_{\mathrm{ext}} \gtrsim 1/2$, i.e. smooth 4:1 C at $De_z \gtrsim 0.44$ for Fluid 1, and axisymmetric 4:1:4 C–E where uniaxial $\dot\epsilon$ is 2$\times$ planar), the **longest mode $\lambda_z \approx \lambda_e$** uncoils and drives either the high-$De$ $\Delta\mathcal{P}$ drop (smooth 4:1 C) or the steady $\Delta\mathcal{P} > 1$ increase (axisymmetric 4:1:4 C–E).
   - A parameter-free coil–stretch-gated scalar blend `R6` ($\lambda_{\mathrm{eff}} = \lambda_{N_1} + (\lambda_z - \lambda_{N_1})\,\sigma(Wi_{\mathrm{ext}}-1/2)$) confirms this mechanism directly, reducing smooth-channel reduced $\chi^2$ to `0.48–0.49` (F1 C), `0.27–0.28` (F2 C), and `0.32–0.36` (F1 E) across $k_{\mathrm{sig}} \in [4, 8]$ (vs Hu COMSOL `mFENE-CR(λ_z)` `1.98` F1 C and `0.87` F2 C). **However**, `R6` is a global flow-parameter diagnostic, not a frame-invariant PDE; the principled, unified constitutive prescription is **multimode `mFENE-CR`** parameterized solely by SAOS + Carreau $\eta(\dot\gamma)$ + CaBER $L$.

4. **Crucial constitutive decoupling finding:** Using Hu et al.'s effective Carreau solvent $\eta_s(\dot\gamma) = \eta_{\mathrm{Carreau}}(\dot\gamma) - \sum\eta_{p,k}$ shifts smooth 4:1 C $\Delta\mathcal{P}$ **down by `~0.20`** relative to constant-solvent `FENE-CR` (`0.681` vs `0.911` at $Q=100$, because $\Delta P_{\mathrm{solv}}$ drops `18.45 → 13.03 kPa`). Meanwhile, single-mode `FENE-P(λ_N1)` fails (`1.083 > 1` on F1 smooth 4:1 C) because changing $\lambda$ alters shear viscosity relative to Carreau, conflating shear-thinning mismatch with elastic normal stress. Exact stress decomposition further proves that in smooth 4:1 C ($Q=100$, `mFENE-CR(λ_z)`), **shear-stress lag** ($\Delta P_{\mathrm{SS}}$ drops from `~10.03` to `6.24 kPa`, `-3.79 kPa`) is comparable to the **net normal-stress reduction** (`NS_end + NS_bulk = -7.55 + 3.97 = -3.58 kPa`).

---

## 2. Digitized Experimental Dataset, Published Parameters & Audit of `arXiv:2607.10973v3`

### 2.1 Exact Vector-PDF Extraction
Because no raw CSV repository accompanies `arXiv:2607.10973v3` (verified via arXiv, web, Zenodo, and GitHub searches), all rheology and flow curves were extracted directly from vector drawing paths in `2607.10973.pdf` via PyMuPDF (`get_drawings()`), distinguishing circles vs squares, excluding legend markers, and attaching full vertical error bars (scripts: `.tmp/PC-005496/extract_all.py`, `extract_extra.py`; saved CSVs in `submission/PC-005496/data/`). Visual overlay verification (`verify_fig2.png`, `verify_fig4.png`, `verify_fig5.png`, `verify_fig6.png`, `verify_fig17.png`) confirms dead-center marker alignment with $x$-axis precision $\sim 0.003\%$ (e.g., exact $De_z = 0.147786$ vs extracted `0.147791`). Two residual legend dots caught during visual verification — `f1_smoothCE_dP_flush.csv` `(66.19, 58.36, err=0)` (Fig. 4F) and `f1_abruptCE_25p6_flush.csv` `(1.241, 1.079, err=0)` (Fig. 6A) — plus the Fig. 2D legend dot `(18.86, 0.2705)` in `f1_Psi1.csv` are explicitly filtered in all scoring scripts (`rescore_clean.py`, `rheology_analysis.py`). Direct PDF-spine measurement on `2607.10973.pdf` p. 7 establishes the exact symmetric flush-sensor error bars: **Fig. 4A** `±1.248 kPa` (`5.82/81.61 × 35/2`; earlier `extract_all.py` halved full bar height to `0.624 kPa`, corrected in `rescore_clean.py` and `run_unified_criterion.py`), **Fig. 4F** `±1.258 kPa` (`Q=10..90`) and `±4.813 kPa` (`Q=100`, Fig. 13 instability); `f1_smoothC_norm_flush.csv` already carries the exact normalized bars (`0.230, 0.155, ..., 0.049`).

### 2.2 Published Parameters & Geometry Identification
- **Fluid 1** (0.5 wt.% 2.84 MDa PIB in 40 wt.% PB + 60 wt.% light mineral oil): Carreau $\eta_0 = 2.284, \eta_\infty = 1.0\text{ Pa s}, \lambda_{\mathrm{ca}} = 0.4\text{ s}, n = 0.919$; $\eta_s = 1.45\text{ Pa s}$ (digitized median `1.4113 Pa s`); stated $\eta_p = 0.804\text{ Pa s}$; $L = 36$ ($L^2 \approx 1333$); $\lambda_z = 0.227\text{ s}$ ($\chi = 0.33$ in Eq. D1); $\lambda_{\mathrm{caber}} = 0.224\text{ s}$ (Table III); $\lambda_{N_1} = 0.0228\text{ s}$; Hu 2-mode fit (Fig. 12): $\lambda = [0.0889, 0.0106]\text{ s}, \eta_p = [0.463, 0.235]\text{ Pa s}$ ($\sum \eta_p = 0.698\text{ Pa s}$).
- **Fluid 2** (App. I, Fig. 17; 0.52 wt.% 1.27 MDa PIB in PB + oil): $\eta_0 = 2.0, \eta_s = 1.2, \eta_p = 0.8\text{ Pa s}, L = 24$, Carreau $\lambda_{\mathrm{ca}} = 0.814\text{ s}, n = 0.968$ ($\eta_\infty = 0.0$ matches Fig. 17A(iii) `1.60 Pa s` at `1000 s^-1`, since $2.0\times 814^{-0.032}=1.61$), $\lambda_z = 0.137\text{ s}$. Digitized $\Psi_1(\dot\gamma)$ peaks at `0.0282 Pa s^2` ($\dot\gamma = 147\text{ s}^{-1}$), giving $\lambda_{N_1,\mathrm{peak}} = 0.0176\text{ s}$, $\lambda_{N_1,\mathrm{high}} = 0.0076\text{ s}$, and $N_1$-LSQ $\lambda_{N_1} = 0.0082\text{ s}$.
- **Smooth 4:1 contour identification** (Table IV: $H_{\mathrm{en}}=4, h=1, l_c=25.6, l_{\mathrm{en}}=l_{\mathrm{ex}}=2.2, W=10\text{ mm}$; lubrication parameter $\epsilon = h/(2l_c) = 0.01953$, $\epsilon^2 L^2 = 0.494$ F1 and $0.220$ F2): comparing our exact 3D Boussinesq rectangular-duct Carreau baseline ($f_{3\mathrm{D}}(4,10)=0.7481$, $f_{3\mathrm{D}}(1,10)=0.9370$) against Hu et al.'s 3D COMSOL Carreau curve at $Q=60\text{ ml/min}$ (`15.66 kPa`) uniquely identifies a **straight-walled linear taper** (matching Fig. 9A):

| Taper contour | Corner fillet `cf` | $\Delta P_{\mathrm{ref}}$ [kPa] (Hu: `15.66`) | Rel. diff vs Hu | $\Delta\mathcal{P}$ (`mFENE-CR(λ_z)`) |
|---|---|---:|---:|---:|
| **`linear`** | `0.00` | **`15.519`** | **`-0.9%`** | `0.6781` |
| `linear` | `0.02` | `15.925` | `+1.7%` | `0.6814` |
| `linear` | `0.05` | `16.501` | `+5.4%` | `0.6850` |
| `cubic` | `0.00` | `19.539` | `+24.8%` | `0.6965` |
| `cosine` | `0.00` | `19.921` | `+27.2%` | `0.6978` |
| `hyperbolic` | `0.00` | `26.263` | `+67.7%` | `0.7384` |

Across $Q=10\text{--}100\text{ ml/min}$, the linear taper with Boussinesq 3D duct correction matches Hu et al.'s 3D COMSOL Carreau baseline with mean ratio **`0.9902`** (max err **`1.71%`**) on smooth 4:1 C (`2D/Hu = 0.8998`) and **`0.9941`** (max err **`0.73%`**) on smooth 4:1:4 C–E. Note that the straight exit section ($l_{\mathrm{ex}} = 2.2\text{ mm}$) carries **`35.29%`** of the Newtonian resistance ($2.2 / (0.0344 + 4.0 + 2.2)$).

### 2.3 Minor Typos & Discrepancies Flagged in `arXiv:2607.10973v3`
1. **App. I text vs Fig. 17A(iv)**: text states Fluid 2 $\lambda_z = 1.37\text{ s}$; plot shows **`0.137 s`** (10$\times$ typo).
2. **App. I text**: writes scaling $L \sim M_w$ (which would give `16.1`), whereas App. G1 correctly uses $L^2 \sim M_w$ (`36*sqrt(1.27/2.84) = 24.1`, matching stated $L=24$).
3. **App. D1 vs G1**: $\eta_0 - \eta_s = 2.284 - 1.45 = 0.834\text{ Pa s}$ vs stated $\eta_p = 0.804\text{ Pa s}$.
4. **Axis/unit labels**: Fig. 2A & Fig. 17A(i) write `[kPa]` instead of `[Pa]`; Fig. 2D & Fig. 17A(ii) write $\Psi_1$ `[Pa s^-2]` instead of `[Pa s^2]`; Fig. 17C writes $De_z = Q\lambda_z/(h^2 W l_c)$ (mixing $Wi_z$ and $De_z$); Fig. 17A(i) lists `38.8 wt.%` PB vs App. I text `38 wt.%`.
5. **Table III**: footnotes `b` and `c` are swapped relative to column headers ($\lambda_{\mathrm{caber}}$ vs $\lambda_{N_1}$). Table III lists $\lambda_{\mathrm{caber}} = 0.224\text{ s}$, whereas App. D2 text derives `0.223 ± 0.006 s` from `0.213 ± 0.006 s`.
6. **Fig. 6 caption**: duplicates `l_ex = l_en = 24.6 mm` for both Panels E and F (Table IV shows F is `29.2 mm`).
7. **Fig. 2D & Fig. 4A interpretation**: Fig. 2D compares measured high-shear $\Psi_1(\dot\gamma)$ ($Wi_z = 20\text{--}227$) against the constant Oldroyd-B line $2\eta_p\lambda_z = 0.365\text{ Pa s}^2$ rather than finite-extensible FENE-CR/FENE-P $\Psi_1(\dot\gamma)$; and text calls Fig. 4A "quantitative" even though Hu et al.'s own 3D COMSOL `mFENE-CR(λ_z)` sits at `0.662` vs measured `0.968` at $De_z = 0.296$ (`chi2_red = 1.98`).

---

## 3. Exact Analytical Zimm First-Moment Result & Rheological Analysis

### 3.1 Analytical Proof: Linear Mode Superposition Cannot Yield $\lambda_z / \lambda_{N_1} \approx 10$
For any linear multimode spectrum $\{(\eta_{p,k}, \lambda_k)\}$, the zero-shear viscosity and first normal-stress coefficient are $\eta_{p,0} = \sum_k \eta_{p,k}$ and $\Psi_{1,0} = 2\sum_k \eta_{p,k}\lambda_k$, so the zero-shear normal-stress relaxation time is the viscosity-weighted first moment $\lambda_{N_1,0} = \sum_k \eta_{p,k}\lambda_k / \sum_k \eta_{p,k}$.
- **Continuous Zimm Eq. (D1)** ($G'(\omega) = G_p \omega\lambda_z \sin[\chi\arctan(\omega\lambda_z)] / [1+(\omega\lambda_z)^2]^{\chi/2}$, $G''_p = G_p \omega\lambda_z \cos[\chi\arctan(\omega\lambda_z)] / [1+(\omega\lambda_z)^2]^{\chi/2}$, $G_p = \eta_p/\lambda_z$): expanding as $\omega\lambda_z \to 0$ gives
  $$G''_p(\omega) = \eta_p \omega + O(\omega^3), \qquad G'(\omega) = \chi \eta_p \lambda_z \omega^2 + O(\omega^4) \implies \lambda_{N_1,0} = \lim_{\omega\to 0}\frac{G'(\omega)}{\omega G''_p(\omega)} = \chi\,\lambda_z.$$
  At $\chi = 0.33$, this gives **`0.0749 s`** (`3.29x` above measured $\lambda_{N_1} = 0.0228\text{ s}$ for Fluid 1).
- **Discrete $\theta$-Zimm spectrum** ($\lambda_k = \lambda_z k^{-3/2}, \eta_{p,k} \propto \lambda_k$): $\lambda_{N_1,0}/\lambda_z = \sum_{k=1}^M k^{-3} / \sum_{k=1}^M k^{-3/2}$ converges monotonically to $\zeta(3)/\zeta(3/2) \approx 0.460$ (`M = 2, 4, 8, 16, 64` $\to$ `0.831, 0.705, 0.620, 0.566, 0.509`).
- **Discrete Rouse spectrum** ($\lambda_k = \lambda_z k^{-2}$): $\lambda_{N_1,0}/\lambda_z \to \zeta(4)/\zeta(2) = \pi^2/15 \approx 0.658$ (`M=64 → 0.664`).

Thus linear Zimm/Rouse mode superposition alone **cannot** explain $\lambda_z/\lambda_{N_1} \approx 10$; finite extensibility ($F(\mathrm{tr}\mathbf{A})$) in steady shear at $Wi_z = 20\text{--}227$ **and** a broad/bimodal spectrum (or non-affine chain tumbling) are both essential.

### 3.2 Complete Rheology Scorecard (Fluid 1 & Fluid 2)
Computed by `rheology_analysis.py` and `run_unified_criterion.py` (`data/rheology_fits.json`, `data/unified_results.json`, **Fig. 1**):

![Fluid 1 rheology comparison](fig1_rheology.png)

| Fluid & Model | SAOS `logRMSE` | $\Psi_1$ ratio ($\dot\gamma\ge 80/150$) | $\Psi_1$ `logRMSE` | $\eta_{\mathrm{ext}}(1, 2.2, 2.8, 5, 10\text{ s}^{-1})$ [Pa s] | Hits CaBER jump (`2.80 s^-1`)? |
|---|---:|---:|---:|---|---|
| **F1 `mFENE-CR(λ_z)`** (`0.227 s`) | `0.8205` | `2.04x` | `0.315` | `[7.9, 62.8, 457.0, 1172, 1629]` | Yes |
| **F1 `mFENE-CR(χλ_z)`** (`0.0749 s`) | `0.3317` | `1.42x` | `0.155` | `[7.0, 7.4, 7.8, 11.3, 702]` | **No** (late) |
| **F1 `mFENE-CR(λ_N1)`** (`0.0228 s`) | `0.3254` | `0.73x` | `0.188` | `[6.8, 6.9, 6.9, 7.2, 8.0]` | **No** (10$\times$ off) |
| **F1 `Hu 2-mode FENE-CR`** | `0.2148` | **`1.00x`** | **`0.024`** | `[6.6, 7.0, 7.3, 13.4, 532]` | **No** (2.5$\times$ late) |
| **F1 `Prony-3 mFENE-CR`** | **`0.1389`** | `1.38x` | `0.149` | **`[7.4, 19.0, 189.8, 565, 806]`** | **Yes** |
| **F1 `θ-Zimm M=8 mFENE-CR`** | `0.1812` | `1.56x` | `0.201` | **`[7.4, 36.1, 240.7, 613, 995]`** | **Yes** |
| **F1 `FENE-P(λ_z, L=36)`** | `0.8205` | `1.22x` | `0.196` | `[7.9, 62.1, 456.1, 1172, 1630]` | Yes (note $L_{\mathrm{fit}}=35.31$!) |
| **F1 `Giesekus(λ_z, α=5.14e-4)`** | `0.8205` | `1.23x` | `0.212` | `[7.9, 74.0, 678.0, 1756, 2444]` | Yes (plateau `3132 Pa s`) |
| **F2 `mFENE-CR(λ_z)`** (`0.137 s`) | `0.9598` | `2.67x` | `0.426` | — | — |
| **F2 `mFENE-CR(χλ_z)`** (`0.0452 s`) | `0.4835` | `1.97x` | `0.295` | — | — |
| **F2 `mFENE-CR(λ_N1)`** (`0.0082 s`) | `0.4119` | `0.66x` | `0.218` | — | — |
| **F2 `Prony-3 mFENE-CR`** | **`0.0219`** | **`1.23x`** | **`0.093`** | — | — |
| **F2 `θ-Zimm M=8 mFENE-CR`** | `0.3265` | `2.08x` | `0.319` | — | — |

*(Experimental CaBER Fluid 1 jumps vertically from `39` to `286 Pa s` at $\dot\epsilon = 2.80\text{ s}^{-1}$. Note `Oldroyd-B(λ_z)` overpredicts $\Psi_1$ by `9.03x` (`logRMSE = 0.939`); `FENE-P(λ_z)` with free $L$ recovers $L_{\mathrm{fit}} = 35.31$ vs CaBER `36` to 2% and $\eta(\dot\gamma)$ RMSE `0.0828 Pa s` vs Carreau `0.0263 Pa s`. Zimm Eq. (D1) SAOS `logRMSE = 0.3990`.)*

Note also that **Prony-3 fitted purely to SAOS** recovers $\lambda = [0.2157, 0.0234, 0.0234]\text{ s}$ ($\eta_p = [0.401, 0.289, 0.120]\text{ Pa s}$, $\sum \eta_p = 0.811$) for Fluid 1 — **mathematically degenerate with Prony-2** (`rmse_log = 0.138906581587` identical to 12 dp, directly explaining Hu et al.'s comment that 3 modes add no extra independent timescale while still outperforming Hu's 2-mode fit `0.2148`!) — and $\lambda = [0.1396, 0.0180, 0.0005]\text{ s}$ ($\eta_p = [0.219, 0.323, 0.209]\text{ Pa s}$, $\sum\eta_p = 0.750$) for Fluid 2 (where $\lambda_3$ hits the lower optimization bound `0.000500 s`, absorbing viscous solvent-subtraction uncertainty).

---

## 4. Numerical Solvers, Validations & Convergence Tables

### 4.1 Solver 1: Curvilinear Multimode Viscoelastic Lubrication Solver (`lubrication_solver.py`)
- Exact double-integrated momentum equation in orthogonal curvilinear coordinates $(x, \eta = y/h(x))$ for arbitrary $M$-mode `oldroyd_b`, `fene_cr`, `mfene_cr`, `fene_p`, and `giesekus` fluids with optional Carreau solvent $\eta_s(\dot\gamma) = \eta_{\mathrm{Carreau}}(\dot\gamma) - \sum_k \eta_{p,k}$ and Numba `@njit(cache=True)` kernels (`_march_fene_numba`, `_solve_carreau_numba`).
- Uses 1-pass exact reciprocal integration (`ultra_dilute=True`, because explicit 2-way marching Picard forms an unstable 3rd-order $\partial_x^3$ operator); finite-$\beta_p$ and 3D-duct deviations are explicitly quantified against Mahapatra et al. (2025) Fig. 4 and Hu et al.'s 3D COMSOL benchmarks below.
- **Exact analytical validations:**
  - Cosine 4:1 contraction vs Mahapatra et al. (2025, `arXiv:2409.08150`) Eqs. (3.4)–(3.5) ($\beta_p=0.1, \epsilon=0.02, L=25$):
    - $De = 0.02$: OB `num = 0.987238, asym = 0.987163` (**err `7.45e-5`**); FENE-CR `num = 0.987389, asym = 0.987340` (**err `4.89e-5`**).
    - $De = 0.05$: OB err `5.16e-3`; FENE-CR err `6.55e-3`. ($De = 0.10$: truncated $O(De^3)$ series diverges.)
  - Cosine 4:1:4 constriction vs Kedem, Mahapatra & Boyko (2026, `arXiv:2510.07166`) Eqs. (19), (22) ($\beta_p = 0.01$):
    - $De_0 = 0.1$: `0.994565 vs 0.994519` (err `4.66e-5`); $De_0 = 0.5$: err `2.51e-5`; $De_0 = 1.5$: err `3.09e-5`; $De_0 = 3.0$: err `2.25e-5`.
  - Linear-taper $O(De)$ check at $Q=1\text{ ml/min}$ ($De=0.01478$): Oldroyd-B `0.96735` vs exact `0.9679` (err `5.5e-4`).
  - Zero-flow limit ($Q \to 0$): all constant-solvent models enforce $\eta_s = \eta_0 - \sum\eta_{p,k}$ and give `dP_norm = 0.9974–1.0011`.
  - `duct_3d_baseline=False` vs `True` changes $\Delta\mathcal{P}$ by `< 0.002` at $Q=60\text{ ml/min}$.
- **Grid convergence** (Fluid 1 smooth 4:1 C, $Q=100\text{ ml/min}, De_z=1.478$; production uses `480x61`, checked through `1080x101`):

| Grid `(Nx, Ny)` | `mFENE-CR(λ_z)` | `Prony-3 FENE-P` |
|---:|---:|---:|
| `(160, 31)` | `0.674979` | `0.891364` |
| `(320, 41)` | `0.676202` | `0.891480` |
| **`(480, 61)`** | **`0.676631`** | **`0.891524`** |
| `(720, 81)` | `0.676822` | `0.891520` |
| `(1080, 101)` | `0.676958` | `0.891520` |

### 4.2 Solver 2: 2D Planar & Axisymmetric Stokes + Log-Conformation Solver (`stokes_2d_viscoelastic.py`)
- Non-uniform staggered MAC finite-volume Stokes solver (`splu` direct LU) with masked solid corners, exact discrete incompressibility, **Fattal–Kupferman (2004, 2005) log-conformation** ($\mathbf{\Psi} = \ln\mathbf{A}$, incl. exact axisymmetric hoop component $A_{\theta\theta}$), FENE ball-preserving local pseudo-time stepping ($\Delta\mathrm{tr}\mathbf{A} \le 0.25(L^2-\mathrm{tr}\mathbf{A})$), matched `gap_min = 1e-4 L^2`, $Q$-continuation, and **exact discrete DEVSS stabilization** ($\mu_{\mathrm{st}} L_{\mathrm{visc}} \mathbf{u}^{n+1} - G p^{n+1} = -\nabla\cdot[\boldsymbol\tau_p + (\eta_s - \eta_{\mathrm{ref}})2\mathbf{D}(\mathbf{u}^n)] + (\mu_{\mathrm{st}} - \eta_{\mathrm{ref}}) L_{\mathrm{visc}} \mathbf{u}^n$, ensuring machine-precision cancellation at steady state).
- **Exact validations:**
  - Log-conformation RHS vs `scipy.linalg.expm`/`logm` finite differences: `1.59e-7` (Oldroyd-B), `3.10e-7` (FENE-CR), `2.14e-7` (FENE-P).
  - Planar Poiseuille $\Delta P$: `2735.46 vs 2740.80 Pa` (rel err **`1.95e-3`**).
  - Axisymmetric Hagen–Poiseuille $\Delta P$: `9883.50 vs 9922.11 Pa` (rel err **`3.89e-3`**).
  - Abrupt 4:1 planar Carreau ($Q=10\text{ ml/min}$, 2D): `7.236 kPa` vs Hu 3D COMSOL `7.871 kPa` (ratio `0.919`, matching Boussinesq `0.937` within `1.9%`).
  - Oldroyd-B straight channel: $\Delta\mathcal{P} = $ **`1.00011`** (exact `1.00000`; `max_trA = 186.5` after patching `max_trA` to compute the exact eigenvalue trace $\max_k\max(l_1+l_2+l_{\theta\theta})$ across all modes — note earlier stored `abrupt_results.json` `max_trA` values used `exp(pxx[0])+exp(pyy[0])`, which omits $A_{zz}=1$, $A_{\theta\theta}$, modes $k\ge 1$, and off-diagonal rotation, so those stored values are conservative lower bounds on the 2D part of $\mathrm{tr}\mathbf{A}_0$; `run_abrupt_experiments.py` now also records `max_trA` for `f2_abruptC` and `f2_axisymCE`).
  - Cosine 4:1 FENE-CR ($De=0.02, \beta_p=0.1, L=25$): `0.98713` vs Mahapatra asymptotic `0.98734` (err `2.1e-4`).
  - **DEVSS $\mu_{\mathrm{st}}$-invariance check** (eliminating a wall-gradient mismatch discovered during validation): straight-channel `mFENE-CR` ($Q=60$, $Wi_z=136$) gives `1.00772` ($\mu_{\mathrm{st}}=15$), `1.00765` ($\mu_{\mathrm{st}}=30$), `0.99431` ($\mu_{\mathrm{st}}=60$); staircase smooth 4:1 `mFENE-CR(λ_z)` gives `0.8937` ($\mu_{\mathrm{st}}=12$), `0.8937` ($\mu_{\mathrm{st}}=25$), `0.8928` ($\mu_{\mathrm{st}}=50$). *(We also verified by staircase refinement `(24x16) → (72x48)` that staircase corners bias high-$Wi$ smooth-taper $\Delta\mathcal{P}$ downward slowly `0.9627 → 0.9140 → 0.8937 → 0.8501`, so we do NOT rely on staircase Stokes for smooth channels.)*
- **Mesh convergence on abrupt geometries** (`data/abrupt_results.json`, `data/unified_results.json`):

| Geometry & Case | Coarse | Medium (production) | Fine (extra-fine) | Max `rhs_rel` & $\max\mathrm{tr}\mathbf{A}$ |
|---|---:|---:|---:|---|
| Abrupt 4:1 C, `mFENE-CR(λ_z)`, $Q=20$ ($Wi_z=7.6$) | `0.8581` (`18+24x16`) | `0.8635` (`26+34x24`) | **`0.8603`** (`36+48x32`) | `1.2e-4`, `tr=764` (**converged**) |
| Abrupt 4:1 C, `mFENE-CR(λ_N1)`, $Q=50$ ($Wi_z=18.9$) | `0.9207` (`18+24x16`) | `0.9209` (`26+34x24`) | **`0.9203`** (`36+48x32`) | `1.0e-3`, `tr=164` (**converged**) |
| Abrupt 4:1 C, `FENE-P(λ_z)`, $Q=50$ ($Wi_z=18.9$) | `1.0115` (`18+24x16`) | `1.0331` (`26+34x24`) | `1.2291` (`36+48x32`) | `1.6e-4`, `tr=1166` (**corner-sensitive**) |
| Axisym 4:1:4 C–E, `mFENE-CR(λ_N1)`, $Q=20$ ($Wi_z=36$) | — | `1.0726` (`78x24`) | **`0.9368`** (`108x32`) | `9.2e-5` (still `< 1` on fine!) |
| Axisym 4:1:4 C–E, `mFENE-CR(χλ_z)`, $Q=20$ ($Wi_z=36$) | — | `1.1980` (`78x24`) | **`1.1466`** (`108x32`) | `5.9e-3`, `tr=773` |
| Axisym 4:1:4 C–E, `Prony-3 mFENE-CR`, $Q=20$ ($Wi_z=36$) | — | `1.4369` (`78x24`) | **`1.4976`** (`108x32`) | `2.6e-3`, `tr=1171` |
| Axisym 4:1:4 C–E, `θ-Zimm 4 mFENE-CR`, $Q=20$ ($Wi_z=36$) | — | `1.5285` (`78x24`) | **`1.5922`** (`108x32`) | `1.1e-2`, `tr=1161` |
| Axisym 4:1:4 C–E, `FENE-P(λ_z)`, $Q=20$ ($Wi_z=36$) | — | `1.8722` (`78x24`) | `2.1780` (`108x32`) | `3.1e-2` (corner-sensitive) |

*(A `0.25 mm` chamfer test on abrupt 4:1 `mFENE-CR(λ_z)` at $Q=50$ swung `0.9743 → 1.1899 → 0.9463`, confirming that sharp/narrow-chamfer corners at $\mathrm{tr}\mathbf{A} \gtrsim 0.85 L^2$ are genuinely sensitive to the local singular velocity gradient when $F = (L^2-3)/(L^2-\mathrm{tr}\mathbf{A})$ grows rapidly.)*

---

## 5. Cross-Geometry Pressure-Drop Evaluation (Both PIB Fluids, Zero Tuning to $\Delta P$)

![Cross-geometry comparison](fig2_cross_geometry.png)

### 5.1 Complete 10-Dataset Scorecard (`rescore_clean.py`, exact p. 7 Fig. 4F bars, legend dots removed)

**Table A — All runs (incl. flagged `rhs_rel >= 5e-3` high-$Wi_z$ runs; RMSE per dataset, mean & pooled $\chi^2_{\mathrm{red}}$):**

| Model | `F1_sC` | `F1_sE` | `F1_sCE` | `F1_aC` | `F1_aCE` | `F1_ax` | `F2_sC` | `F2_aC` | `F2_aCE` | `F2_ax` | Mean RMSE ($n$) | Mean / Pooled $\chi^2_{\mathrm{red}}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **`mFENE-CR(λ_z)`** | `0.124` | `0.267` | `0.091` | `0.208` | `0.341` | `0.706` | `0.066` | `0.134` | `0.028` | `1.060` | `0.3026` (10) | `271.19 / 326.61` |
| **`mFENE-CR(χλ_z)`** | **`0.086`** | `0.168` | `0.067` | `0.088` | `0.032` | **`0.098`** | `0.072` | `0.106` | `0.020` | **`0.177`** | **`0.0915`** (10) | **`7.61 / 9.13`** |
| **`mFENE-CR(λ_N1)`** | `0.114` | **`0.040`** | **`0.030`** | **`0.049`** | **`0.023`** | `0.199` | `0.195` | **`0.040`** | **`0.017`** | `0.222` | `0.0929` (10) | `12.31 / 15.48` |
| **`Prony-3 mFENE-CR`** | `0.090` | `0.147` | `0.061` | `0.062` | `0.052` | `0.172` | `0.146` | `0.050` | `0.018` | `0.357` | `0.1153` (10) | `29.49 / 38.08` |
| **`θ-Zimm 4 mFENE-CR`** | `0.102` | `0.212` | `0.077` | `0.100` | `0.061` | `0.271` | **`0.064`** | `0.082` | `0.020` | `0.929` | `0.1918` (10) | `170.18 / 224.17` |
| **`θ-Zimm 8 mFENE-CR`** | `0.095` | `0.182` | `0.070` | `0.071` | `0.056` | `0.221` | n/a | n/a | n/a | n/a | `0.1158` (6) | `6.09 / 5.86` |
| **`Hu 2-mode mFENE-CR`** | `0.108` | `0.082` | `0.047` | `0.054` | n/a | n/a | n/a | n/a | n/a | n/a | `0.0726` (4) | `1.54 / 1.53` |
| **`FENE-P(λ_z)`** | `0.128` | `0.130` | `0.035` | `0.303` | `0.233` | `0.555` | `0.104` | `0.063` | n/a | `0.897` | `0.2720` (9) | `175.27 / 208.81` |

*(Per-dataset `F1_sCE` $\chi^2_{\mathrm{red}}$ with exact p. 7 bars `±1.258 / ±4.813 kPa`: `λ_z=3.63, χλ_z=2.42, λ_N1=0.33, Prony-3=1.58, Zimm-4=2.74, Zimm-8=2.18, Hu2m=0.96, FENE-P(λ_z)=0.52`. Including `F1_sC` $Q=10$ (`1.235 ± 0.444` from `±1.248 kPa / 2.808`): `χ^2_red` = `λ_z: 0.70, χλ_z: 0.53, λ_N1: 2.68, Prony-3: 0.88, Zimm-4: 0.56, Zimm-8: 0.67, Hu2m: 2.26, FENE-P(λ_z): 3.45`.)*

**Table B — Strictly converged runs ONLY (`rhs_rel < 5e-3`, NO extrapolation past converged $x$-range):**

*(Note `max_steps=3000` exited early with `rhs_rel >= 5e-3` on: `mFENE-CR(λ_z)` [`F1_ax` 3/4: `0.012–0.113`, `F2_ax` 3/5: `0.011–0.062`, `F1_aCE` $De_z=1.18$: `0.011`]; `FENE-P(λ_z)` [`F1_aC` 1/5: `0.0059`, `F1_ax` 3/4: `0.013–0.016`, `F2_ax` 4/5: `0.0057–0.064`]; `mFENE-CR(χλ_z)` [`F1_ax` 2/4: `0.0084`, `F2_ax` 1/5: `0.0068`]; `Zimm-4` [`F1_ax` 1/4: `0.043`, `F2_ax` 2/5: `0.0051, 0.027`]; `Zimm-8` [`F1_ax` 2/4: `0.0090, 0.0054`]; `Prony-3` [`F2_ax` $Wi_z=54$: `0.00536`]. Table B applies the exact same `rhs_rel < 5e-3` gate uniformly to every model.)*

| Model | $n_{\mathrm{ds}}$ / $n_{\mathrm{pt}}$ | `F1_sC` | `F1_sE` | `F1_sCE` | `F1_aC` | `F1_aCE` | `F1_ax` | `F2_sC` | `F2_aC` | `F2_aCE` | `F2_ax` | Mean RMSE | Mean / Pooled $\chi^2_{\mathrm{red}}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **`mFENE-CR(λ_z)`** | `10 / 60` | `0.124` | `0.267` | `0.091` | `0.218` | `0.041` | `0.233` | `0.066` | `0.120` | `0.029` | `0.781` | `0.1972` | `54.95 / 29.21` |
| **`mFENE-CR(χλ_z)`** | `10 / 70` | **`0.086`** | `0.168` | `0.067` | `0.074` | `0.032` | **`0.120`** | `0.072` | `0.140` | `0.018` | `0.216` | `0.0993` | `9.52 / 10.92` |
| **`mFENE-CR(λ_N1)`** | `10 / 77` | `0.114` | **`0.040`** | **`0.030`** | `0.043` | **`0.023`** | `0.211` | `0.195` | **`0.059`** | **`0.010`** | **`0.215`** | **`0.0941`** | `9.89 / 11.08` |
| **`Prony-3 mFENE-CR`** | `10 / 75` | `0.090` | `0.147` | `0.061` | **`0.035`** | `0.052` | `0.172` | `0.146` | `0.078` | `0.014` | `0.238` | `0.1032` | **`7.97 / 7.60`** |
| **`θ-Zimm 4 mFENE-CR`** | `10 / 70` | `0.102` | `0.212` | `0.077` | `0.084` | `0.061` | `0.279` | **`0.064`** | `0.124` | `0.019` | `0.722` | `0.1744` | `76.34 / 75.15` |
| **`θ-Zimm 8 mFENE-CR`** | `6 / 43` | `0.095` | `0.182` | `0.070` | `0.043` | `0.056` | `0.214` | n/a | n/a | n/a | n/a | `0.1099` | `5.71 / 4.65` |
| **`Hu 2-mode mFENE-CR`** | `4 / 34` | `0.108` | `0.082` | `0.047` | `0.032` | n/a | n/a | n/a | n/a | n/a | n/a | `0.0673` | `1.58 / 1.57` |
| **`FENE-P(λ_z)`** | `8 / 53` | `0.128` | `0.130` | `0.035` | `0.318` | `0.233` | `0.420` | `0.104` | `0.095` | n/a | n/a | `0.1827` | `56.31 / 55.39` |

**Subsets separating the `F2_ax Wi_z=54` point from the entire `F2_ax` dataset** (`Table D`, all-runs):
- Excluding **only** `F2_ax Wi_z=54` (`Wi_z <= 43.4`, 10 ds): `mFENE-CR(λ_z)` `0.2763 / 143.65 (pool 135.43)`; `mFENE-CR(χλ_z)` `0.0900 / 6.14 (pool 6.35)`; `mFENE-CR(λ_N1)` `0.0868 / 5.84 (pool 5.99)`; `Prony-3 mFENE-CR` `F2_ax = 0.2098 / 38.01`, 10-ds `0.1006 / 6.66 (pool 6.60)`.
- Excluding the **entire** `F2_ax` dataset (9 ds): `mFENE-CR(λ_z)` `0.2185 / 74.16 (pool 62.33)`; `mFENE-CR(χλ_z)` `0.0819 / 3.37 (pool 3.50)`; `mFENE-CR(λ_N1)` `0.0786 / 2.95 (pool 3.00)`; `Prony-3 mFENE-CR` `0.0885 / 3.18 (pool 2.97)`; `Zimm-4` `0.1098 / 7.85 (pool 7.70)`; `FENE-P(λ_z)` ($n=8$) `0.1939 / 62.25 (pool 57.41)`.

*(Note on `F2_ax` `max_trA`: `abrupt_results.json` omitted `max_trA` for `f2_abruptC` and `f2_axisymCE`; in `unified_results.json`, `Zimm-4` on `f2_axisymCE` reached `max_trA = 556` vs `L^2 = 576` (`0.965 L^2`) at $Wi_z=54.2$, and `Prony-3` likewise exited early at `rhs_rel = 0.00536` with a jump to `2.206` vs `[1.006, 1.311, 1.360, 1.315]` at $Wi_z=10.8\text{--}43.4$. Note on `F1_aC`: strictly inside $Q=20\text{--}90$ simulation range, `Prony-3` gives `0.0482, bias -0.0038, χ^2_red=2.08`; `Zimm-8` `0.0570, -0.0074, 3.37`; `λ_N1` `0.0441, -0.0297, 4.77`; `λ_z` `0.2113, +0.1178, 88.05`.)*

*Additional smooth-channel baselines (`data/smooth_results.json`)*: `mFENE-CR(λ_caber)` matches `mFENE-CR(λ_z)` to `< 0.001`; `FENE-CR(λ_z, const η_s)` gives `F1_sC=0.179, F1_sE=0.472, F1_sCE=12.0%`; `Oldroyd-B(λ_z)` diverges in expansion (`F1_sE=1.335, E=3.08`); `Giesekus(λ_z, α=5.14e-4)` gives `F1_sC=0.126, F1_sE=0.132, F1_sCE=6.51%`; `FENE-P(λ_N1)` gives `F1_sC=0.289 (1.083 at De_z=0.30!), F1_sCE=15.2%, F2_sC=0.358`; `Hu 2-mode FENE-P` gives `F1_sC=0.261, F1_sCE=10.9%`. Hu et al.'s digitized 3D COMSOL benchmarks score: `F1_sC(λ_z)`: `RMSE=0.1794, χ^2_red=1.98`; `F1_sC(λ_N1)`: `0.0734, 0.85`; `F2_sC(λ_z)`: `0.1334, 0.87`.

### 5.2 Stress Decomposition & Heatmap

![Stress decomposition and 10-dataset RMSE heatmap](fig3_decomp_scorecard.png)

Exact 2D stress decomposition at $Q=100\text{ ml/min}$ ($De_z = 1.478$, 2D Carreau baseline $\Delta P_{\mathrm{ref,2D}} = 23.06\text{ kPa}$):

| Model | Geometry | $\Delta P_{\mathrm{solv}}$ [kPa] | $\Delta P_{\mathrm{SS}}$ [kPa] | $\Delta P_{\mathrm{NS,end}}$ [kPa] | $\Delta P_{\mathrm{NS,bulk}}$ [kPa] | Sum [kPa] | $\Delta\mathcal{P}$ |
|---|---|---:|---:|---:|---:|---:|---:|
| `mFENE-CR(λ_z)` | 4:1 C | `13.03` | `6.24` | `-7.55` | `+3.97` | `15.70` | `0.681` |
| `Prony-3 mFENE-CR` | 4:1 C | `12.95` | `6.89` | `-5.42` | `+2.31` | `16.73` | `0.725` |
| `θ-Zimm 8 mFENE-CR` | 4:1 C | `13.03` | `6.58` | `-5.87` | `+2.65` | `16.39` | `0.710` |
| `mFENE-CR(λ_N1)` | 4:1 C | `13.03` | `7.47` | `-3.36` | `+0.86` | `17.99` | `0.783` |
| `FENE-P(λ_z)` | 4:1 C | `18.45` | `2.93` | `-5.69` | `+3.30` | `18.99` | `0.820` |
| `FENE-CR(λ_z, const)` | 4:1 C | `18.45` | `6.19` | `-7.70` | `+4.09` | `21.02` | `0.906` |
| `mFENE-CR(λ_z)` | 1:4 E | `13.03` | `12.35` | `+12.36` | `-4.57` | `33.17` | `1.440` |
| `Prony-3 mFENE-CR` | 1:4 E | `12.95` | `12.30` | `+9.12` | `-3.39` | `30.97` | `1.337` |
| `mFENE-CR(λ_N1)` | 1:4 E | `13.03` | `11.98` | `+5.74` | `-2.13` | `28.63` | `1.229` |

*(Note how the sign of $\Delta P_{\mathrm{NS,end}}$ flips from negative in contraction to positive in expansion, and `FENE-P`/`const-η_s` carry `+5.42 kPa` higher solvent drag than `mFENE-CR` because `mFENE-CR` shifts all Carreau shear-thinning into $\eta_s(\dot\gamma)$.)*

### 5.3 Explaining the `0.07–0.125` Offset vs Hu et al. 3D COMSOL on Smooth 4:1 C
Our 1-pass ultra-dilute lubrication solver sits above Hu et al.'s 3D COMSOL curve by **`+0.0777`** (`mFENE-CR(λ_z)` at $Q=10, De=0.148$) and **`+0.0766`** ($Q=100, De=1.48$), and **`+0.0706`** (`mFENE-CR(λ_N1)` at $Q=100, De=0.148$) for Fluid 1 ($\beta_p = 0.352$); and grows from **`+0.0692`** ($De=0.077$) to **`+0.0872`** ($De=0.154$) to **`+0.1254`** ($De=0.694$) for Fluid 2 ($\beta_p = 0.400$; note $0.0872/0.0777 = 1.122 \approx \beta_{p,2}/\beta_{p,1} = 1.136$). Sensitivity checks rule out $\eta_p = 0.834$ (`-0.012`), finite $L$ (`OB` gives `0.781` at $Q=10$), $l_{\mathrm{ex}}$ (`0.787` at $l_{\mathrm{ex}}=0$), and `duct_3d_baseline` (`< 0.002`). As confirmed directly in Mahapatra et al. (2025, `arXiv:2409.08150` Fig. 4a, p. 17), finite $\beta_p = 0.4$ breaks the ultra-dilute velocity-profile assumption (plus 3D sidewalls at $W/H=2.5$ alter centerline extensional kinematics). Importantly, this offset **strengthens** the rejection of single-mode `mFENE-CR(λ_z)`: Hu et al.'s own 3D COMSOL `mFENE-CR(λ_z)` sits even lower than experiment (`chi2_red = 1.98` F1, `0.87` F2) than our 1-pass prediction.

### 5.4 Coil–Stretch-Gated Scalar Rule (`R6`) Sensitivity
Defining $Wi_{\mathrm{ext}} = \lambda_z \dot\epsilon_{\mathrm{cl}}$ with centerline rate $\dot\epsilon_{\mathrm{cl}} = \frac{3}{2}(Q/Wl_c)(h^{-1} - H^{-1})$ ($= +1.125\,De_z/\lambda_z$ in 4:1 C, $-1.125\,De_z/\lambda_z$ in 1:4 E) and blending $\lambda_{\mathrm{eff}} = \lambda_{N_1} + (\lambda_z - \lambda_{N_1}) [1 + e^{-k_{\mathrm{sig}}(Wi_{\mathrm{ext}}-1/2)}]^{-1}$ centered at the exact coil–stretch threshold $Wi_{\mathrm{ext},c} = 1/2$:
- $k_{\mathrm{sig}} = 4.0$: `F1_sC = 0.0996 (χ²=0.48)`, `F2_sC = 0.0456 (χ²=0.27)`, `F1_sE = 0.0453 (χ²=0.36)`.
- $k_{\mathrm{sig}} = 8.0$: `F1_sC = 0.0961 (χ²=0.49)`, `F2_sC = 0.0531 (χ²=0.28)`, `F1_sE = 0.0399 (χ²=0.32)`.
- $k_{\mathrm{sig}} = 16.0$: `F1_sC = 0.0912 (χ²=0.48)`, `F2_sC = 0.0763 (χ²=0.37)`, `F1_sE = 0.0398 (χ²=0.32)`.
- $k_{\mathrm{sig}} = 100$ (hard step): `F1_sC = 0.0556 (χ²=0.28)`, `F2_sC = 0.1138 (χ²=0.79)`, `F1_sE = 0.0398 (χ²=0.32)`.

---

## 6. Weakest Step & Remaining Open Gaps

1. **No full 3D rectangular-duct multimode viscoelastic FEM**: the `0.07–0.12` offset on smooth 4:1 C vs Hu et al.'s 3D COMSOL (proportional to $\beta_p$) prevents exact absolute prediction of the smooth-contraction plateau without 3D two-way coupled finite-$\beta_p$ simulations (and our staircase 2D Stokes discretization cannot remove that offset cleanly due to staircase corner artifacts).
2. **Sharp 90° re-entrant corners at high $Wi_z$**: once $\max\mathrm{tr}\mathbf{A} \gtrsim 0.85 L^2$ (e.g., `FENE-P(λ_z)` abrupt 4:1 at $Q=50$, `mFENE-CR(λ_z)` at $Q\ge 60$, and `Zimm-4`/`Prony-3` `F2_ax` at $Wi_z=54$ where `Zimm-4` reaches `max_trA = 556/576 = 0.965 L^2` and `Prony-3` jumps to `2.206` with `rhs_rel = 0.00536`), $\Delta\mathcal{P}$ becomes sensitive to corner resolution (as expected for the non-integrable viscoelastic corner singularity). All unconverged runs (`rhs_rel >= 5e-3`) are excluded uniformly in Table B.
3. **Unmodeled microdynamics**: no dumbbell model captures the non-monotonic low-$\dot\gamma$ rise of $\Psi_1(\dot\gamma)$ ($\dot\gamma < 100\text{ s}^{-1}$) in either PIB fluid, nor the steepness of Fluid 1's drop from `0.98` ($De_z=0.44$) to `0.66` ($De_z=0.89$) alongside Fluid 2's earlier drop at $De_z \approx 0.23\text{--}0.39$ (though error bars overlap smoothly). Polydispersity, hydrodynamic-interaction conformation hysteresis, or bead–spring-chain simulations remain needed for a truly first-principles closure.
4. **Digitized rather than raw experimental CSVs**, and `F2_sC`/`F2_abCE` use Carreau parameters inferred from Fig. 17A(iii) ($\eta_\infty=0.0$).

---

## 7. Exact Reproduction

All code, digitized CSVs, JSON summaries, and figures live inside `submission/PC-005496/`:
- Scripts: `rheology_analysis.py`, `lubrication_solver.py`, `stokes_2d_viscoelastic.py`, `run_smooth_experiments.py`, `run_abrupt_experiments.py`, `run_unified_criterion.py`, `rescore_clean.py`, `make_figures.py`, `reproduce.sh`.
- Data: `submission/PC-005496/data/*.csv` and `{rheology_fits,smooth_results,abrupt_results,unified_results}.json`.
- Figures: `fig1_rheology.png`, `fig2_cross_geometry.png`, `fig3_decomp_scorecard.png`.

Exact single-core reproduction command (~23 min total, 1 CPU core, `< 2 GiB` RAM):
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 bash submission/PC-005496/reproduce.sh
```
Individual quick checks: `rheology_analysis.py` (~22 s), `lubrication_solver.py` (~15 s), `stokes_2d_viscoelastic.py` (~10 s), `rescore_clean.py` + `make_figures.py` (~2 s).

## References Opened & Read
- Hu, Hwang, Boyko & Stone (2026), *arXiv:2607.10973v3* (`https://arxiv.org/abs/2607.10973`).
- Mahapatra, Ruangkriengsin, Stone & Boyko (2025), *arXiv:2409.08150* (`https://arxiv.org/abs/2409.08150`, Eqs. 3.4–3.5 & Fig. 4).
- Kedem, Mahapatra & Boyko (2026), *arXiv:2510.07166* (`https://arxiv.org/abs/2510.07166`, Eqs. 10, 13–14, 19, 21–22; *Phys. Rev. Fluids* 11, 043303).
