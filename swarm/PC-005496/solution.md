# PC-005496: Physical Criterion for Selecting the Characteristic Polymer Relaxation Time in Mixed Shear–Extensional Channel Flows

**Target Problem**: `PC-005496` (*"Physical criterion for selecting the characteristic polymer relaxation time in mixed shear-extensional channel flows"*, posed by Hu, Hwang, Boyko & Stone, *arXiv:2607.10973v3*, Jul 2026).

**Verdict**: **`partial`** — we provide (1) an identical-point comparison of single-time (`λ_z`, `λ_e`, `0.33λ_z`, `λ_N1`) and multimode (SAOS-fitted 3-mode Prony and discrete $\theta$-Zimm) `mFENE-CR` models with zero tuning to $\Delta P(Q)$ across 10 published pressure-drop datasets (2 PIB fluids $\times$ 5 planar and axisymmetric geometries) plus independent rheometry, showing that **on identical converged pressure-drop points, single-time $\lambda_{N_1}$ outperforms or ties the SAOS-fitted 3-mode Prony fit**, while **no tested model** passes every pressure-drop geometry under a uniform accuracy threshold; (2) a uniform-criterion rheological evaluation showing that **the case for multiple relaxation modes rests on independent rheometry** (simultaneously matching linear SAOS, CaBER coil–stretch onset, and high-shear $\Psi_1$ under moderate tolerances, while noting that under a stricter $\Psi_1$ tolerance the 3-mode fit also fails Fluid 1 $\Psi_1$); (3) an exact analytical zero-shear first-moment calculation **for the continuous Zimm Eq. (D1) and discrete equal-modulus $\theta$-Zimm and Rouse spectra computed**, showing why those standard single-chain spectra alone cannot yield $\lambda_z/\lambda_{N_1,0}\approx 10$ (whereas unconstrained linear mode superposition can); (4) exact stress decompositions separating Carreau shear-thinning viscosity matching from viscoelastic normal-stress effects; and (5) a coil–stretch-gated scalar diagnostic ($Wi_{\mathrm{ext}} = \lambda_z \dot\epsilon_{\mathrm{cl}} = 1/2$). The verdict is **`partial`** because a validated cross-geometry selection rule remains open: no tested single-time or multimode model reproduces all 10 flow curves, full 3D rectangular-duct multimode viscoelastic FEM is not executed (leaving an explicit `0.071–0.125` offset on smooth 4:1 contractions between our 1-pass ultra-dilute lubrication calculation and Hu et al.'s 3D finite-$\beta_p$ COMSOL curve), sharp 90° re-entrant corners at high $Wi_z$ exhibit non-integrable viscoelastic stress growth (explicitly bracketed by mesh refinement), and no dumbbell model reproduces the non-monotonic low-$\dot\gamma$ rise of $\Psi_1(\dot\gamma)$.

---

## 1. Executive Summary & Core Findings

1. **Identical-point pressure-drop comparison: single-time $\lambda_{N_1}$ outperforms or ties the SAOS-fitted 3-mode Prony model on $\Delta\mathcal{P}$, and no tested model passes all geometries.** Re-scoring our stored zero-$\Delta P$-tuned `mFENE-CR` predictions on the exact same experimental points (10 digitized flush/recessed curves across 2.8 MDa PIB Fluid 1 and 1.27 MDa PIB Fluid 2 from `arXiv:2607.10973v3`):
   - **59 converged points (9 datasets) shared by $\lambda_z$, $0.33\lambda_z$, $\lambda_{N_1}$, and Prony-3** (`rhs_rel < 5e-3`, no extrapolation): pooled reduced $\chi^2_{\mathrm{red}}$ is **`29.66`** (`λ_z`), **`4.16`** (`0.33λ_z`), **`2.34`** (`λ_N1`), and **`4.11`** (`Prony-3`), with dataset-mean RMSE **`0.1932`**, **`0.0953`**, **`0.0721`**, and **`0.1008`** (`θ-Zimm 4` on the same 59 points: pooled $\chi^2_{\mathrm{red}} = 11.65$, mean RMSE `0.1363`). Excluding the Fluid 2 axisymmetric C–E set (`F2_ax`; **57 shared points across 8 datasets**), pooled $\chi^2_{\mathrm{red}}$ is **`16.00`** (`λ_z`), **`3.44`** (`0.33λ_z`), **`2.03`** (`λ_N1`), and **`2.03`** (`Prony-3`) — an exact tie in pooled $\chi^2_{\mathrm{red}}$, with $\lambda_{N_1}$ retaining lower mean RMSE (`0.0654` vs `0.0752`).
   - **Pairwise and 3-model identical converged sets (all 10 datasets)**: on the **75 converged points (10 datasets)** shared by $\lambda_{N_1}$ and `Prony-3` (including 8 points of `F1_ax` and 7 points of `F2_ax`), $\lambda_{N_1}$ still gives lower pooled $\chi^2_{\mathrm{red}}$ (`6.85` vs `7.60`) and lower mean RMSE (`0.0902` vs `0.1032`), tying when `F2_ax` is removed (`68` pts / `9` ds: `3.34` vs `3.35`). On the **68 converged points (10 datasets)** shared by `0.33λ_z`, `λ_N1`, and `Prony-3`, pooled $\chi^2_{\mathrm{red}}$ is `8.14`, **`5.96`**, and `7.52`. The same ranking holds across `rhs_rel < 1e-3`, `5e-3`, and `1e-2` and with a `0.5%` endpoint-matching tolerance (`62` pts / `10` ds: `28.59, 4.00, 2.23, 4.03`). When all **90 points (10 datasets)** including unconverged runs are scored, pooled $\chi^2_{\mathrm{red}}$ is `326.61` (`λ_z`), **`9.13`** (`0.33λ_z`), `15.48` (`λ_N1`), and `38.08` (`Prony-3`). An earlier unequal-point converged comparison (`7.60` on 75 pts for `Prony-3` vs `11.08` on 77 pts for `λ_N1`) only favored `Prony-3` because `Prony-3` failed to converge at the highest `F2_ax` point (`rhs_rel = 5.4e-3`), excluding two high-$\chi^2$ points that `λ_N1` retained.
   - **Uniform flow pass criterion (same test applied to every model)**: no tested model passes all geometries. Requiring both dataset $\chi^2_{\mathrm{red}} \le 3.0$ and $\mathrm{RMSE} \le 0.10$ on the 9 shared converged datasets (`59` pts), `λ_z` passes `3/9`, `0.33λ_z` passes `5/9`, `λ_N1` passes `5/9`, and `Prony-3` passes `6/9` (on the 10 pairwise-shared datasets, both `λ_N1` and `Prony-3` pass `5/10`). Specifically:
     - **$\lambda_z \approx \lambda_{\mathrm{caber}}$** (`0.227/0.224 s` F1; `0.137 s` F2) matches the smooth 4:1 high-$De_z$ plateau, but fails severely on smooth 1:4 expansion (`RMSE = 0.267, χ²_red = 16.9`), abrupt 4:1 C (mesh-converged plunge to `0.864` at $Wi_z=7.6$ vs `1.018±0.082`; corner-saturated spike to `1.281` at $Wi_z=22.7$; `χ²_red = 100.1`), and axisymmetric 4:1:4 C–E (`F2_ax` `χ²_red = 419` on shared converged points).
     - **$\lambda_{N_1}$** (`0.0228 s` F1; `0.0082 s` F2) matches planar shear- and compression-dominated flows (`F1_sE` `0.040`, `F1_sCE` `0.030`, `F1_aC` `0.043`, `F1_aCE` `0.031`, `F2_aC` `0.059`, `F2_aCE` `0.010`), but misses Fluid 2 smooth 4:1 C (`RMSE = 0.195, χ²_red = 4.69`) and fails to produce the steady $\Delta\mathcal{P} > 1$ enhancement in axisymmetric 4:1:4 C–E (`0.937` fine-mesh vs `1.329` F1; `0.895–1.042` vs `1.00–1.44` F2).
     - **$0.33\lambda_z$** (`0.0749 s` F1; `0.0452 s` F2) achieves the lowest all-runs 90-point pooled $\chi^2_{\mathrm{red}}$ (`9.13`) and produces axisymmetric $\Delta\mathcal{P} > 1$ (`1.147` fine F1; `1.053–1.575` F2), but overshoots smooth 1:4 E (`RMSE = 0.168, χ²_red = 7.57`), misses `F1_aC` (`χ²_red = 9.74`), `F2_aC` (`6.91`), and `F2_ax` (`24.7`).
     - **`Prony-3 mFENE-CR`** qualitatively recovers axisymmetric $\Delta\mathcal{P} > 1$ (`1.11–1.44` F1, fine `1.498`; `1.006–1.360` converged F2) and reduces `F1_aC` error (`χ²_red = 2.17`), **but** overshoots smooth 1:4 expansion (`RMSE = 0.147, χ²_red = 5.07`), under-drops on Fluid 2 smooth 4:1 C (`0.146`), and overshoots both axisymmetric curves (`F1_ax` `χ²_red = 9.2`, `F2_ax` `63.3` on shared points / `48.9` on 7 converged points).

2. **Any case for multiple relaxation modes rests on independent rheometry, evaluated under a uniform pass criterion.** Fitting a **3-mode Prony spectrum strictly to linear SAOS** ($G', G'' - \eta_s\omega$, zero tuning to $N_1$, CaBER, or $\Delta P$) in shear-viscosity-matched multimode `mFENE-CR` ($\eta_s(\dot\gamma) = \eta_{\mathrm{Carreau}}(\dot\gamma) - \sum_k \eta_{p,k}$, CaBER $L$ per mode) recovers two distinct timescales for Fluid 1 ($\lambda = [0.2157, 0.0234, 0.0234]\text{ s}$, mathematically degenerate with **2-mode Prony** to 12 digits, `rmse_log = 0.138906581587`, carrying `49.5%` of $\eta_p$ in $\lambda_1 \approx \lambda_z$ and `50.5%` in $\lambda_{2,3} \approx \lambda_{N_1}$) and for Fluid 2 ($\lambda = [0.1396, 0.0180, 0.0005]\text{ s}$, where $\lambda_3$ hits the lower optimization bound `0.000500 s` with $\eta_{p,3}=0.209\text{ Pa s}$, absorbing solvent-subtraction uncertainty; `SAOS logRMSE = 0.022`). Applying **identical quantitative rheology pass criteria** across the 5 independent tests (F1 SAOS, F2 SAOS, F1 CaBER onset $\dot\epsilon_{100}$ where $\eta_{\mathrm{ext}}=100\text{ Pa s}$ vs measured vertical jump at $2.80\text{ s}^{-1}$, F1 high-shear $\Psi_1$, and F2 high-shear $\Psi_1$; steady shear $\eta(\dot\gamma)$ is matched identically by construction in `mFENE-CR`):
   - **Moderate uniform rheology criterion** (`SAOS logRMSE <= 0.20`, `CaBER onset within ±25% of 2.80 s^-1`, `high-shear Psi1 logRMSE <= 0.20`): **only `Prony-3 mFENE-CR`** passes all **`5/5`** tests (`SAOS 0.139 / 0.022`, `CaBER onset 2.53 s^-1` with `189.8 Pa s` at `2.80 s^-1`, `Psi1 logRMSE 0.149 / 0.093`). Every fixed single constant time passes only **`1/5`**: $\lambda_z$ passes CaBER (`2.27 s^-1`) but fails SAOS (`0.820 / 0.960`) and $\Psi_1$ (`0.315 / 0.426`, `2.04x / 2.67x`); $0.33\lambda_z$ and $\lambda_{N_1}$ pass only F1 $\Psi_1$ (`0.155` and `0.188`) and fail SAOS (`0.33–0.48`), F2 $\Psi_1$ (`0.295` and `0.218`), and CaBER onset (`6.88` and `22.58 s^-1`, i.e., `2.5x` and `8.1x` late); even the SAOS-fitted 1-mode `Prony-1` passes only **`2/5`** (F1/F2 $\Psi_1$, failing both SAOS curves at `0.215 / 0.289` and CaBER onset at `11.96 s^-1`). Parameter-free discrete $\theta$-Zimm $M=8$ passes `2/5` (F1 SAOS `0.181`, CaBER `2.39 s^-1`; sits just above threshold on F1 $\Psi_1$ `0.201` and fails F2 SAOS/$\Psi_1$).
   - **Strict uniform rheology criterion** (`SAOS logRMSE <= 0.15`, `CaBER onset within ±25%`, `Psi1 logRMSE <= 0.10`): **no tested model passes `5/5`**. `Prony-3 mFENE-CR` passes `4/5` and **fails Fluid 1 $\Psi_1$** (`logRMSE = 0.149`, mean `1.38x`, up to `1.87x` high at $\dot\gamma = 86\text{ s}^{-1}$, comparable to `0.33λ_z` `0.155` and `λ_N1` `0.188`), and no dumbbell model captures the low-$\dot\gamma$ rise of $\Psi_1(\dot\gamma)$ below $100\text{ s}^{-1}$.

3. **Physical regime diagnostic (why each timescale appears where it does):**
   - In **shear- or compression-dominated planar flows** where the centerline extensional Weissenberg number is subcritical ($Wi_{\mathrm{ext}} = \lambda_z \dot\epsilon_{\mathrm{cl}} < 1/2$, or $\dot\epsilon_{\mathrm{cl}} < 0$ in smooth 1:4 expansion, and planar abrupt C/C–E where fast modes carry the wall shear stress), $\lambda_{N_1}$ tracks $\Delta\mathcal{P}$ closely.
   - Once **uniaxial or planar extension exceeds the coil–stretch threshold** ($Wi_{\mathrm{ext}} \gtrsim 1/2$, i.e., smooth 4:1 C at $De_z \gtrsim 0.44$ for Fluid 1 and axisymmetric 4:1:4 C–E where uniaxial $\dot\epsilon$ is $2\times$ planar), the longest relaxation scale $\lambda_z \approx \lambda_e$ uncoils and drives either the high-$De$ $\Delta\mathcal{P}$ drop (smooth 4:1 C) or the steady $\Delta\mathcal{P} > 1$ increase (axisymmetric 4:1:4 C–E).
   - A coil–stretch-gated scalar blend `R6` ($\lambda_{\mathrm{eff}} = \lambda_{N_1} + (\lambda_z - \lambda_{N_1})\,\sigma(Wi_{\mathrm{ext}}-1/2)$) illustrates this transition on smooth channels, reducing $\chi^2_{\mathrm{red}}$ to `0.48–0.49` (F1 C), `0.27–0.28` (F2 C), and `0.32–0.36` (F1 E) across $k_{\mathrm{sig}} \in [4, 8]$ (vs Hu COMSOL `mFENE-CR(λ_z)` `1.98` F1 C and `0.87` F2 C). However, `R6` is a global flow-parameter diagnostic rather than a frame-invariant constitutive PDE.

4. **Constitutive decoupling & stress decomposition:** Using Hu et al.'s effective Carreau solvent $\eta_s(\dot\gamma) = \eta_{\mathrm{Carreau}}(\dot\gamma) - \sum\eta_{p,k}$ shifts smooth 4:1 C $\Delta\mathcal{P}$ **down by `~0.23`** relative to constant-solvent `FENE-CR` (`0.681` vs `0.912` in 2D at $Q=100$, or `0.677` vs `0.906` with the 3D-duct baseline, because $\Delta P_{\mathrm{solv}}$ drops `18.45 → 13.03 kPa`). Meanwhile, single-mode `FENE-P(λ_N1)` fails (`1.083 > 1` on F1 smooth 4:1 C) because changing $\lambda$ alters shear viscosity relative to Carreau, conflating shear-thinning mismatch with elastic normal stress. Exact stress decomposition further shows that in smooth 4:1 C ($Q=100$, `mFENE-CR(λ_z)`), **shear-stress lag** ($\Delta P_{\mathrm{SS}}$ drops from `~10.03` to `6.24 kPa`, `-3.79 kPa`) is comparable to the **net normal-stress reduction** (`NS_end + NS_bulk = -7.55 + 3.97 = -3.58 kPa`).

---

## 2. Digitized Experimental Dataset, Published Parameters & Audit of `arXiv:2607.10973v3`

### 2.1 Exact Vector-PDF Extraction
Because no raw CSV repository accompanies `arXiv:2607.10973v3` (verified via arXiv, web, Zenodo, and GitHub searches), all rheology and flow curves were extracted directly from vector drawing paths in `2607.10973.pdf` via PyMuPDF (`get_drawings()`), distinguishing circles vs squares, excluding legend markers, and attaching full vertical error bars (saved CSVs in `data/`). Visual overlay verification confirms dead-center marker alignment with $x$-axis precision $\sim 0.003\%$ (e.g., exact $De_z = 0.147786$ vs extracted `0.147791`). Two residual legend dots caught during visual verification — `f1_smoothCE_dP_flush.csv` `(66.19, 58.36, err=0)` (Fig. 4F) and `f1_abruptCE_25p6_flush.csv` `(1.241, 1.079, err=0)` (Fig. 6A) — plus the Fig. 2D legend dot `(18.86, 0.2705)` in `f1_Psi1.csv` are explicitly filtered in all scoring scripts (`rescore_clean.py`, `rheology_analysis.py`). Direct PDF-spine measurement on `2607.10973.pdf` p. 7 establishes the exact symmetric flush-sensor error bars: **Fig. 4A** `±1.248 kPa` (`5.82/81.61 × 35/2`, used in `rescore_clean.py` and `run_unified_criterion.py`), **Fig. 4F** `±1.258 kPa` (`Q=10..90`) and `±4.813 kPa` (`Q=100`, Fig. 13 instability); `f1_smoothC_norm_flush.csv` already carries the exact normalized bars (`0.230, 0.155, ..., 0.049`).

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

## 3. Analytical First-Moment Calculation for Zimm/Rouse Spectra & Rheological Scorecard

### 3.1 Analytical First-Moment Calculation for Zimm and Rouse Spectra
For any linear multimode spectrum $\{(\eta_{p,k}, \lambda_k)\}$, the zero-shear viscosity and first normal-stress coefficient are $\eta_{p,0} = \sum_k \eta_{p,k}$ and $\Psi_{1,0} = 2\sum_k \eta_{p,k}\lambda_k$, so the zero-shear normal-stress relaxation time is the viscosity-weighted first moment $\lambda_{N_1,0} = \sum_k \eta_{p,k}\lambda_k / \sum_k \eta_{p,k}$.

**Scope clarification:** Linear mode superposition *in general* (with unconstrained viscosity weights $\eta_{p,k}$) **can** produce $\lambda_z / \lambda_{N_1,0} \approx 10$: for example, two modes with `10%` of $\eta_p$ at $\lambda_1 = 0.227\text{ s}$ and `90%` at $\lambda_2 = 0.0001\text{ s}$ give $\lambda_{N_1,0} = 0.10(0.227) + 0.90(0.0001) = 0.02279\text{ s} \approx 0.0228\text{ s}$ ($\lambda_1/\lambda_{N_1,0} = 9.96$). Notice, however, that if a nonnegative linear spectrum is also required to match the measured low-frequency SAOS storage modulus $G'(\omega)$, the model-free identity $G'(\omega) = \sum_k \eta_{p,k}\lambda_k\omega^2/(1+\omega^2\lambda_k^2) \le \omega^2\eta_{p,0}\lambda_{N_1,0}$ implies $\lambda_{N_1,0} \ge G'(\omega)/(\eta_{p,0}\omega^2)$ for all $\omega > 0$: evaluated at the lowest measured frequency, this forces $\lambda_{N_1,0} \ge 0.1116\text{ s}$ for Fluid 1 at $\omega = 1.582\text{ rad/s}$ ($G' = 0.2245\text{ Pa}$, stated $\eta_p = 0.804\text{ Pa s}$; or $\ge 0.1028\text{ s}$ even at maximal $\eta_{p,0} = \eta_0 - \eta_{s,\mathrm{meas}} = 0.873\text{ Pa s}$) and $\ge 0.0494\text{ s}$ for Fluid 2 at $\omega = 0.627\text{ rad/s}$ ($G' = 0.0155\text{ Pa}$), which explains why the 10%/90% spectrum predicts $G'(1.582) = 0.0406\text{ Pa}$ (`5.5x` below experiment, `SAOS logRMSE = 0.883`).

By contrast, for the **standard monodisperse Zimm and Rouse spectra we computed** (where mode weights are fixed by equal mode moduli $G_k = \eta_{p,k}/\lambda_k = \text{const}$ or by Eq. D1):
- **Continuous Zimm Eq. (D1)** ($G'(\omega) = G_p \omega\lambda_z \sin[\chi\arctan(\omega\lambda_z)] / [1+(\omega\lambda_z)^2]^{\chi/2}$, $G''_p = G_p \omega\lambda_z \cos[\chi\arctan(\omega\lambda_z)] / [1+(\omega\lambda_z)^2]^{\chi/2}$, $G_p = \eta_p/\lambda_z$): expanding as $\omega\lambda_z \to 0$ gives
  $$G''_p(\omega) = \eta_p \omega + O(\omega^3), \qquad G'(\omega) = \chi \eta_p \lambda_z \omega^2 + O(\omega^4) \implies \lambda_{N_1,0} = \lim_{\omega\to 0}\frac{G'(\omega)}{\omega G''_p(\omega)} = \chi\,\lambda_z.$$
  At $\chi = 0.33$, this gives **`0.0749 s`** ($\lambda_z/\lambda_{N_1,0} = 3.03$, `3.29x` above measured Fluid 1 $\lambda_{N_1} = 0.0228\text{ s}$).
- **Discrete equal-modulus $\theta$-Zimm spectrum** ($\lambda_k = \lambda_z k^{-3/2}, \eta_{p,k} \propto \lambda_k$): $\lambda_{N_1,0}/\lambda_z = \sum_{k=1}^M k^{-3} / \sum_{k=1}^M k^{-3/2}$ decreases monotonically to $\zeta(3)/\zeta(3/2) \approx 0.4601$ (`M = 2, 4, 8, 16, 64` $\to$ `0.8311, 0.7048, 0.6203, 0.5661, 0.5086`, so $\lambda_z/\lambda_{N_1,0} \le 2.17$).
- **Discrete equal-modulus Rouse spectrum** ($\lambda_k = \lambda_z k^{-2}, \eta_{p,k} \propto \lambda_k$): $\lambda_{N_1,0}/\lambda_z = \sum_{k=1}^M k^{-4} / \sum_{k=1}^M k^{-2}$ decreases monotonically to $\zeta(4)/\zeta(2) = \pi^2/15 \approx 0.6580$ (`M = 64 → 0.6642`, so $\lambda_z/\lambda_{N_1,0} \le 1.52$).

Similarly, the SAOS-fitted Prony-3 spectra of Fluid 1 and Fluid 2 place `49.5%` and `29.1%` of $\eta_p$ in the longest mode, yielding zero-shear linear first moments $\lambda_{N_1,0} = 0.1186\text{ s} = 0.522\lambda_z$ (Fluid 1) and $0.0486\text{ s} = 0.355\lambda_z$ (Fluid 2). Thus, for the computed Zimm and Rouse spectra (as well as the SAOS-constrained Prony spectra of both PIB fluids), linear mode superposition alone does not reach $\lambda_z/\lambda_{N_1} \approx 10$; high-Weissenberg shear-thinning of $\Psi_1(\dot\gamma)$ (via finite extensibility $F(\mathrm{tr}\mathbf{A})$ at $Wi_z = 20\text{--}227$ or non-affine chain dynamics) is also required.

### 3.2 Complete Rheology Scorecard with Uniform Pass/Fail Criteria (Fluid 1 & Fluid 2)
Computed by `rheology_analysis.py` and `rescore_clean.py` (`data/rheology_fits.json`, `data/unified_results.json`, **Fig. 1**). All `mFENE-CR` models match steady shear viscosity $\eta(\dot\gamma)$ identically via Carreau solvent subtraction; the remaining 5 independent rheological benchmarks are **F1 SAOS**, **F2 SAOS**, **F1 CaBER onset** (measured vertical jump `39–286 Pa s` at $\dot\epsilon = 2.80\text{ s}^{-1}$, tested via $\dot\epsilon_{100}$ where $\eta_{\mathrm{ext}}$ crosses `100 Pa s`), **F1 high-shear $\Psi_1$** ($\dot\gamma \ge 80\text{ s}^{-1}$), and **F2 high-shear $\Psi_1$** ($\dot\gamma \ge 150\text{ s}^{-1}$).

![Fluid 1 rheology comparison](fig1_rheology.png)

We apply two explicit uniform threshold criteria plus a threshold-free minimax (`Worst log10`) metric — the maximum across F1/F2 SAOS `log10-RMSE`, F1/F2 high-shear $\Psi_1$ `log10-RMSE`, and CaBER onset error $|\log_{10}(\dot\epsilon_{100}/2.803)|$ — identically to every single-time and multimode model:
- **Moderate (`Mod`)**: `SAOS logRMSE <= 0.20` (F1 & F2), `CaBER |ed_100 - 2.80|/2.80 <= 25%` (`ed_100 in [2.10, 3.50] s^-1`), and `Psi1 logRMSE <= 0.20` (F1 & F2).
- **Strict (`Str`)**: `SAOS logRMSE <= 0.15` (F1 & F2), `CaBER |ed_100 - 2.80|/2.80 <= 25%`, and `Psi1 logRMSE <= 0.10` (F1 & F2).

| Model | F1 SAOS `logRMSE` | F2 SAOS `logRMSE` | F1 $\Psi_1$ `logRMSE` (mean / max) | F2 $\Psi_1$ `logRMSE` (mean / max) | CaBER $\dot\epsilon_{100}$ [$\text{s}^{-1}$] ($\eta_{\mathrm{ext}}(2.80)$) | Worst `log10` (5) | Pass `Mod` | Pass `Str` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| **`mFENE-CR(λ_z)`** | `0.820` | `0.960` | `0.315` (`2.04x / 3.35x`) | `0.426` (`2.67x / 3.46x`) | `2.27` (`457 Pa s`) | `0.960` | `1/5` | `1/5` |
| **`mFENE-CR(0.33λ_z)`** | `0.332` | `0.484` | `0.155` (`1.42x / 1.50x`) | `0.295` (`1.97x / 2.09x`) | `6.88` (`7.8 Pa s`) | `0.484` | `1/5` | `0/5` |
| **`mFENE-CR(λ_N1)`** | `0.325` | `0.412` | `0.188` (`0.73x / 2.11x`) | `0.218` (`0.66x / 2.11x`) | `22.58` (`6.9 Pa s`) | `0.906` | `1/5` | `0/5` |
| **`Prony-1 mFENE-CR`** (`0.043/0.019 s`) | `0.215` | `0.289` | `0.077` (`1.14x / 1.33x`) | `0.163` (`1.44x / 1.67x`) | `11.96` (`7.3 Pa s`) | `0.630` | `2/5` | `1/5` |
| **`Prony-3 mFENE-CR`** | **`0.139`** | **`0.022`** | `0.149` (`1.38x / 1.87x`) | **`0.093`** (`1.23x / 1.36x`) | **`2.53`** (`189.8 Pa s`) | **`0.149`** | **`5/5`** | `4/5` |
| **`θ-Zimm 4 mFENE-CR`** | `0.348` | `0.516` | `0.241` (`1.72x / 2.49x`) | `0.360` (`2.29x / 2.77x`) | `2.36` (`276.5 Pa s`) | `0.516` | `1/5` | `1/5` |
| **`θ-Zimm 8 mFENE-CR`** | `0.181` | `0.326` | `0.201` (`1.56x / 2.20x`) | `0.319` (`2.08x / 2.47x`) | `2.39` (`240.7 Pa s`) | `0.326` | `2/5` | `1/5` |
| **`Hu 2-mode mFENE-CR`** | `0.215` | — | **`0.024`** (`1.00x / 1.20x`) | — | `6.05` (`7.3 Pa s`) | `0.334` (F1) | `1/3` (F1) | `1/3` (F1) |
| **`FENE-P(λ_z, L=36/24)`** | `0.820` | `0.960` | `0.196` (`1.22x / 2.68x`) | `0.208` (`1.51x / 2.30x`) | `2.27` (`456 Pa s`) | `0.960` | `2/5` | `1/5` |
| **`Giesekus(λ_z, α=5.1e-4)`** | `0.820` | — | `0.212` (`1.23x / 2.81x`) | — | `2.24` (`678 Pa s`) | `0.820` (F1) | `1/3` (F1) | `1/3` (F1) |

*(Note: `Oldroyd-B(λ_z)` gives F1 $\Psi_1$ `9.03x` / `logRMSE = 0.939`; `FENE-P(λ_z)` with free $L$ recovers $L_{\mathrm{fit}} = 35.31$ vs CaBER `36` to 2% and $\eta(\dot\gamma)$ RMSE `0.0828 Pa s` vs Carreau `0.0263 Pa s`; Zimm Eq. (D1) SAOS `logRMSE = 0.3990`.)*

Applying the exact same pass criterion across models clarifies the exact strength and limit of the rheological argument for multiple modes:
- **Threshold-free continuum minimax check (`run_revision_diagnostics.py`, `data/revision_diagnostics.json`)**: sweeping *all* single constant times $\lambda \in [0.005, 1.0]\text{ s}$ in `mFENE-CR(L=36)` at fixed $\eta_p = 0.804\text{ Pa s}$ gives a Fluid 1 worst-case `log10`-error of at least **`0.359`** (achieved at $\lambda^* = 0.0802\text{ s}$: `SAOS 0.356`, `Psi1 0.168`, `CaBER 0.359` [`6.41 s^-1`]), and even letting $(\eta_p, \lambda)$ both vary freely over $[0.3, 1.3]\text{ Pa s} \times [0.01, 0.5]\text{ s}$ keeps the worst-case error **`>= 0.335`** (`2.2–2.4x` larger than `Prony-3`'s **`0.149`** across all 5 tests). Inside the CaBER `±25%` band ($\lambda \in [0.148, 0.242]\text{ s}$ at fixed $\eta_p = 0.804$), every single-mode model has `F1 SAOS >= 0.614` and `F1 Psi1 >= 0.265`; on Fluid 2 (fixed $\eta_p = 0.8$), every single $\lambda$ has `F2 SAOS >= 0.296` (vs `0.022` for Prony-3).
- Under the **moderate** threshold (`logRMSE <= 0.20`, CaBER onset within `±25%`), **only `Prony-3 mFENE-CR` passes all `5/5` tests**, whereas every fixed single time passes only `1/5` and even the SAOS-optimal single-mode fit (`Prony-1`, $\lambda = 0.0430\text{ s}$ F1 / `0.0186 s` F2) passes only `2/5` (failing both SAOS curves at `0.215 / 0.289` and missing CaBER onset by `4.3x`, because a single time cannot reconcile broadband SAOS / high-shear $\Psi_1$ with the CaBER coil–stretch onset at `2.80 s^-1`).
- Under the **strict** threshold (`Psi1 logRMSE <= 0.10`), **`Prony-3 mFENE-CR` also fails Fluid 1 $\Psi_1$** (`logRMSE = 0.149`, overpredicting by `1.38x` mean and `1.87x` at $\dot\gamma = 86\text{ s}^{-1}$, only slightly better than `0.33λ_z` at `0.155` and `λ_N1` at `0.188`), and no dumbbell model captures the low-$\dot\gamma$ non-monotonic rise of $\Psi_1$.
- Note also that **Prony-3 fitted purely to SAOS** recovers $\lambda = [0.2157, 0.0234, 0.0234]\text{ s}$ ($\eta_p = [0.401, 0.289, 0.120]\text{ Pa s}$, $\sum \eta_p = 0.811$) for Fluid 1 — mathematically degenerate with Prony-2 (`rmse_log = 0.138906581587` identical to 12 dp) — and $\lambda = [0.1396, 0.0180, 0.0005]\text{ s}$ ($\eta_p = [0.219, 0.323, 0.209]\text{ Pa s}$, $\sum\eta_p = 0.750$) for Fluid 2 (relaxing the lower bound from `5e-4 s` to `1e-6 s` settles cleanly at an interior optimum $\lambda = [0.1346, 0.0164, 0.000284]\text{ s}$, $\eta_p = [0.229, 0.324, 0.200]\text{ Pa s}$, `logRMSE = 0.0212` vs `0.0219`, confirming the Fluid 2 spectrum is insensitive to the optimization lower bound).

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
  - Oldroyd-B straight channel: $\Delta\mathcal{P} = $ **`1.00011`** (exact `1.00000`; `max_trA = 186.5` via exact eigenvalue trace $\max_k\max(l_1+l_2+l_{\theta\theta})$ across all modes, used uniformly across all regenerated `data/abrupt_results.json` and `data/unified_results.json` entries).
  - Cosine 4:1 FENE-CR ($De=0.02, \beta_p=0.1, L=25$): `0.98713` vs Mahapatra asymptotic `0.98734` (err `2.1e-4`).
  - **DEVSS $\mu_{\mathrm{st}}$-invariance check**: straight-channel `mFENE-CR` ($Q=60$, $Wi_z=136$) gives `1.00772` ($\mu_{\mathrm{st}}=15$), `1.00765` ($\mu_{\mathrm{st}}=30$), `0.99431` ($\mu_{\mathrm{st}}=60$); staircase smooth 4:1 `mFENE-CR(λ_z)` gives `0.8937` ($\mu_{\mathrm{st}}=12$), `0.8937` ($\mu_{\mathrm{st}}=25$), `0.8928` ($\mu_{\mathrm{st}}=50$). *(We verified by staircase refinement `(24x16) → (72x48)` that staircase corners bias high-$Wi$ smooth-taper $\Delta\mathcal{P}$ downward `0.9627 → 0.9140 → 0.8937 → 0.8501`, so we do not rely on staircase Stokes for smooth channels.)*
- **Mesh convergence on abrupt geometries** (`data/abrupt_results.json`, `data/unified_results.json`):

| Geometry & Case | Coarse | Medium (production) | Fine (extra-fine) | Max `rhs_rel` & $\max\mathrm{tr}\mathbf{A}$ |
|---|---:|---:|---:|---|
| Abrupt 4:1 C, `mFENE-CR(λ_z)`, $Q=20$ ($Wi_z=7.6$) | `0.8581` (`18+24x16`) | `0.8635` (`26+34x24`) | **`0.8603`** (`36+48x32`) | `1.2e-4`, `tr=772` (**converged**) |
| Abrupt 4:1 C, `mFENE-CR(λ_N1)`, $Q=50$ ($Wi_z=18.9$) | `0.9207` (`18+24x16`) | `0.9209` (`26+34x24`) | **`0.9203`** (`36+48x32`) | `1.0e-3`, `tr=168` (**converged**) |
| Abrupt 4:1 C, `FENE-P(λ_z)`, $Q=50$ ($Wi_z=18.9$) | `1.0115` (`18+24x16`) | `1.0331` (`26+34x24`) | `1.2291` (`36+48x32`) | `1.6e-4`, `tr=1213` (**corner-sensitive**) |
| Axisym 4:1:4 C–E, `mFENE-CR(λ_N1)`, $Q=20$ ($Wi_z=36$) | — | `1.0726` (`78x24`) | **`0.9368`** (`108x32`) | `9.2e-5` (still `< 1` on fine!) |
| Axisym 4:1:4 C–E, `mFENE-CR(0.33λ_z)`, $Q=20$ ($Wi_z=36$) | — | `1.1980` (`78x24`) | **`1.1466`** (`108x32`) | `5.9e-3`, `tr=938` |
| Axisym 4:1:4 C–E, `Prony-3 mFENE-CR`, $Q=20$ ($Wi_z=36$) | — | `1.4369` (`78x24`) | **`1.4976`** (`108x32`) | `2.6e-3`, `tr=1228` |
| Axisym 4:1:4 C–E, `θ-Zimm 4 mFENE-CR`, $Q=20$ ($Wi_z=36$) | — | `1.5285` (`78x24`) | **`1.5922`** (`108x32`) | `1.1e-2`, `tr=1185` |
| Axisym 4:1:4 C–E, `FENE-P(λ_z)`, $Q=20$ ($Wi_z=36$) | — | `1.8722` (`78x24`) | `2.1780` (`108x32`) | `3.1e-2` (corner-sensitive) |

*(A `0.25 mm` chamfer test on abrupt 4:1 `mFENE-CR(λ_z)` at $Q=50$ swung `0.9743 → 1.1899 → 0.9463`, confirming that sharp/narrow-chamfer corners at $\mathrm{tr}\mathbf{A} \gtrsim 0.85 L^2$ are genuinely sensitive to the local singular velocity gradient when $F = (L^2-3)/(L^2-\mathrm{tr}\mathbf{A})$ grows rapidly.)*

---

## 5. Cross-Geometry Pressure-Drop Evaluation (Both PIB Fluids, Zero Tuning to $\Delta P$)

![Cross-geometry comparison](fig2_cross_geometry.png)

### 5.1 Identical-Point Lead Scorecard & Full Dataset Breakdown (`rescore_clean.py`)

**Table 1 (Lead) — Identical converged points shared by $\lambda_z$, $0.33\lambda_z$, $\lambda_{N_1}$, and Prony-3 (`59` points across `9` datasets; `rhs_rel < 5e-3`, no extrapolation; per-dataset $\chi^2_{\mathrm{red}}$, plus pooled $\chi^2_{\mathrm{red}}$ with and without `F2_ax`):**

*(Point counts per dataset: `F1_sC`: 9, `F1_sE`: 8, `F1_sCE`: 10, `F1_aC`: 7, `F1_aCE`: 3, `F2_sC`: 8, `F2_aC`: 4, `F2_aCE`: 8, `F2_ax`: 2; total `59` points, or `57` points across `8` datasets excluding `F2_ax`. `F1_ax` has 0 points in the exact-endpoint intersection because `λ_z` converged only at $Q=5$ (`Wi_z=8.988`) while `0.33λ_z`'s exact-endpoint interval `[8.988, 17.976]` excluded digitized `8.979`; Table 2 below checks the `0.5%` endpoint tolerance that restores `F1_ax` as well as the pairwise 75-point / 10-dataset shared set.)*

| Model | `F1_sC` | `F1_sE` | `F1_sCE` | `F1_aC` | `F1_aCE` | `F2_sC` | `F2_aC` | `F2_aCE` | `F2_ax` | Mean RMSE | Mean $\chi^2_{\mathrm{red}}$ | **Pooled $\chi^2_{\mathrm{red}}$ (59)** | **No `F2_ax` (57)** | Pass (`χ²≤3 & RMSE≤0.10`) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **`mFENE-CR(λ_z)`** | `0.67` | `16.9` | `3.63` | `100.1` | `1.33` | `0.24` | `3.20` | `1.92` | `419.0` | `0.1932` | `60.78` | **`29.66`** | **`16.00`** | `3/9` |
| **`mFENE-CR(0.33λ_z)`** | `0.53` | `7.57` | `2.42` | `9.74` | `0.78` | `0.70` | `6.91` | `0.37` | `24.7` | `0.0953` | `5.97` | **`4.16`** | **`3.44`** | `5/9` |
| **`mFENE-CR(λ_N1)`** | `2.94` | `0.32` | `0.33` | `5.40` | `0.34` | `4.69` | `1.28` | `0.24` | `11.2` | **`0.0721`** | **`2.97`** | **`2.34`** | **`2.03`** | `5/9` |
| **`Prony-3 mFENE-CR`** | `0.91` | `5.07` | `1.58` | `2.17` | `0.44` | `2.85` | `1.92` | `0.52` | `63.3` | `0.1008` | `8.75` | **`4.11`** | **`2.03`** | `6/9` |
| **`θ-Zimm 4 mFENE-CR`** | `0.54` | `11.0` | `2.74` | `25.3` | `0.54` | `0.46` | `4.53` | `0.65` | `180.6` | `0.1363` | `25.15` | **`11.65`** | **`5.72`** | `4/9` |

*(On the 57 points / 8 datasets excluding `F2_ax`, `λ_N1` and `Prony-3` tie in pooled $\chi^2_{\mathrm{red}}$ at `2.03` [mean $\chi^2_{\mathrm{red}}$ `1.94` vs `1.93`], while `λ_N1` has lower mean RMSE: `0.0654` vs `0.0752`.)*

**Table 2 — Additional identical-point comparisons & convergence-cutoff sensitivity (pooled $\chi^2_{\mathrm{red}}$; mean RMSE in parentheses):**

| Identical-point set (`n_ds` / `n_pt`) | `mFENE-CR(λ_z)` | `mFENE-CR(0.33λ_z)` | `mFENE-CR(λ_N1)` | `Prony-3 mFENE-CR` |
|---|---:|---:|---:|---:|
| **4-model shared, `rhs < 5e-3`, exact endpoints (`9 / 59`)** | `29.66` (`0.1932`) | `4.16` (`0.0953`) | **`2.34`** (`0.0721`) | `4.11` (`0.1008`) |
| **4-model shared, `rhs < 5e-3`, excl. `F2_ax` (`8 / 57`)** | `16.00` (`0.1198`) | `3.44` (`0.0836`) | **`2.03`** (`0.0654`) | **`2.03`** (`0.0752`) |
| **4-model shared, `rhs < 5e-3`, `0.5%` endpoint tol (`10 / 62`)** | `28.59` (`0.1983`) | `4.00` (`0.0953`) | **`2.23`** (`0.0654`) | `4.03` (`0.1098`) |
| **4-model shared, `rhs < 1e-3`, exact endpoints (`9 / 55`)** | `24.96` (`0.2034`) | `3.84` (`0.1017`) | **`2.02`** (`0.0742`) | `3.70` (`0.1000`) |
| **4-model shared, `rhs < 1e-2`, exact endpoints (`9 / 59`)** | `29.66` (`0.1932`) | `3.96` (`0.0927`) | **`2.34`** (`0.0721`) | `4.11` (`0.1008`) |
| **3-model shared (`0.33λ_z, λ_N1, Prony-3`), `rhs < 5e-3` (`10 / 68`)** | — | `8.14` (`0.0984`) | **`5.96`** (`0.0781`) | `7.52` (`0.1098`) |
| **Pairwise shared (`λ_N1, Prony-3`), `rhs < 5e-3` (`10 / 75`)** | — | — | **`6.85`** (`0.0902`) | `7.60` (`0.1032`) |
| **Pairwise shared (`λ_N1, Prony-3`), excl. `F2_ax` (`9 / 68`)** | — | — | **`3.34`** (`0.0807`) | `3.35` (`0.0883`) |
| **All-runs inside sim range (`10 / 77`, incl. unconverged)** | `264.02` (`0.3095`) | **`9.24`** (`0.0955`) | `11.08` (`0.0941`) | `19.35` (`0.1118`) |
| **All-runs full experimental range (`10 / 90`, incl. unconverged)** | `326.61` (`0.3026`) | **`9.13`** (`0.0915`) | `15.48` (`0.0929`) | `38.08` (`0.1153`) |

Every identical-point converged comparison tells the exact same story: on pressure drop alone, single-time `mFENE-CR(λ_N1)` achieves lower pooled $\chi^2_{\mathrm{red}}$ and lower mean RMSE than `Prony-3 mFENE-CR` (tying in pooled $\chi^2_{\mathrm{red}}$ at `2.0282` vs `2.0280` when `F2_ax` is omitted), and when unconverged runs are included, `mFENE-CR(0.33λ_z)` has the lowest pooled $\chi^2_{\mathrm{red}}$ and `λ_N1` is second. Leave-one-dataset-out (LODO) checks on the 59 shared points (`rescore_clean.py`) confirm that `λ_N1` stays lowest when dropping any of the 8 planar datasets (`1.93–2.75` vs `3.95–4.68` for Prony-3), tying only when `F2_ax` is dropped, and varying the error-bar floor across `0.005–0.015` leaves `29.66, 4.16, 2.34, 4.11` unchanged (with `floor = 0.020/0.030` giving `2.17` vs `4.03` and `1.91` vs `3.91`). Even on the pairwise 10-dataset set (`75` pts, which includes all 8 converged points of `F1_ax` and 7 converged points of `F2_ax`), both `λ_N1` and `Prony-3` pass `5/10` datasets under `χ²_red <= 3.0 & RMSE <= 0.10` (`6/10` under `χ²_red <= 3.0` alone).

Three corroborating diagnostics (`run_revision_diagnostics.py`, `data/revision_diagnostics.json`, **Fig. 4**, keeping the 10-dataset stored baseline predictions above untouched) further explain this pressure-drop behavior:

![Continuum single-lambda rheology minimax and smooth-channel chi-squared diagnostics](fig4_continuum_diagnostics.png)
- **Continuum single-$\lambda$ smooth-channel sweep**: across the 27 Fluid 1 smooth points (`F1_sC + F1_sE + F1_sCE`), pooled $\chi^2_{\mathrm{red}}$ is minimized near $\lambda_{N_1}$ (`1.20` at $\lambda_{N_1} = 0.0228\text{ s}$ and `1.17` at $0.030\text{ s}$), rising monotonically to `1.64` (`0.043 s`), `3.31` (`0.0749 s`), and `6.56` (`0.227 s`). Because Fluid 1 SAOS places `49.5%` of $\eta_p$ in the slow `0.216 s` mode, `Prony-3` behaves near an effective single time of `~0.058 s` (`pooled χ²_red = 2.39`), overshooting `F1_sE` (`χ²_red = 5.07`). Conversely, on Fluid 2 smooth 4:1 C (`F2_sC`), `χ²_red` falls monotonically with $\lambda$ from `4.69` (`0.0082 s`) to `0.70` (`0.0452 s`) and `0.24` (`0.137 s`), illustrating the opposing $\lambda$ preference between smooth expansion and contraction.
- **High-$Wi_z$ continuation check on `F2_ax` `Prony-3`**: continuing from $Q=40$ through $Q=45$ to $Q=50\text{ ml/min}$ ($Wi_z = 54.25$, `max_steps = 5000`, $\mu_{\mathrm{st}} = 25$) converges cleanly to `rhs_rel = 2.04e-4` at `dP_norm = 2.2271` (`max_trA = 567.4/576 = 0.985 L^2`; $Q=45$ gives `1.3924`, `rhs_rel = 1.70e-4`), confirming the jump is a converged sharp-corner discrete branch rather than a transient. Scoring `Prony-3` on all 77 points shared with `λ_N1` using this converged $Q=50$ run gives pooled $\chi^2_{\mathrm{red}} = 19.91$ (5-pt grid) or `12.47` (6-pt grid incl. $Q=45$), still above `λ_N1`'s `11.08`.
- **Out-of-sample 11th digitized geometry (`data/f1_abruptCE_10p6_flush.csv`, shorter $l_c = 10.6\text{ mm}$ abrupt 4:1:4 planar C–E) & paired point-level statistics**: on the 7 pre-instability points ($Q = 20\text{--}80\text{ ml/min}$, $De_z = 0.71\text{--}2.86$, all 4 models converged with `rhs_rel <= 4.4e-4`), `mFENE-CR(λ_z)` blows up (`1.859`, $\chi^2_{\mathrm{red}} = 102.29$, RMSE `0.419`), `Prony-3` overshoots (`1.131`, `4.49`, RMSE `0.102`), while `0.33λ_z` (`0.20`, `0.023`) and `λ_N1` (`0.25`, `0.027`) match the flat `0.943–0.992` data closely; pooling this 11th set with the 59-pt and 57-pt sets gives `37.37, 3.74, 2.12, 4.15` (`66` pts) and breaks the no-`F2_ax` tie in favor of `λ_N1` (`1.83` vs `2.30`, `64` pts). Point-by-point on the 10-dataset shared sets, `λ_N1` is closer to experiment than `Prony-3` on `37/59` (`62.7%`, paired bootstrap 95% CI on $\Delta\chi^2 = \chi^2_{\mathrm{P3}} - \chi^2_{\lambda_{N_1}}$: `[-0.42, +4.63]`, Wilcoxon $p = 0.18$), `35/57` without `F2_ax` (`61.4%`, CI `[-0.95, +0.88]`, $p = 0.35$), and `46/75` pairwise (`61.3%`, CI `[-3.84, +4.80]`, $p = 0.25$).

**Table 3 (Reference) — All-runs 10-dataset RMSE (`90` points, including flagged `rhs_rel >= 5e-3` runs):**

| Model | `F1_sC` | `F1_sE` | `F1_sCE` | `F1_aC` | `F1_aCE` | `F1_ax` | `F2_sC` | `F2_aC` | `F2_aCE` | `F2_ax` | Mean RMSE ($n$) | Mean / Pooled $\chi^2_{\mathrm{red}}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **`mFENE-CR(λ_z)`** | `0.124` | `0.267` | `0.091` | `0.208` | `0.341` | `0.706` | `0.066` | `0.134` | `0.028` | `1.060` | `0.3026` (10) | `271.19 / 326.61` |
| **`mFENE-CR(0.33λ_z)`** | **`0.086`** | `0.168` | `0.067` | `0.088` | `0.032` | **`0.098`** | `0.072` | `0.106` | `0.020` | **`0.177`** | **`0.0915`** (10) | **`7.61 / 9.13`** |
| **`mFENE-CR(λ_N1)`** | `0.114` | **`0.040`** | **`0.030`** | **`0.049`** | **`0.023`** | `0.199` | `0.195` | **`0.040`** | **`0.017`** | `0.222` | `0.0929` (10) | `12.31 / 15.48` |
| **`Prony-3 mFENE-CR`** | `0.090` | `0.147` | `0.061` | `0.062` | `0.052` | `0.172` | `0.146` | `0.050` | `0.018` | `0.357` | `0.1153` (10) | `29.49 / 38.08` |
| **`θ-Zimm 4 mFENE-CR`** | `0.102` | `0.212` | `0.077` | `0.100` | `0.061` | `0.271` | **`0.064`** | `0.082` | `0.020` | `0.929` | `0.1918` (10) | `170.18 / 224.17` |
| **`θ-Zimm 8 mFENE-CR`** | `0.095` | `0.182` | `0.070` | `0.071` | `0.056` | `0.221` | n/a | n/a | n/a | n/a | `0.1158` (6) | `6.09 / 5.86` |
| **`Hu 2-mode mFENE-CR`** | `0.108` | `0.082` | `0.047` | `0.054` | n/a | n/a | n/a | n/a | n/a | n/a | `0.0726` (4) | `1.54 / 1.53` |
| **`FENE-P(λ_z)`** | `0.128` | `0.130` | `0.035` | `0.303` | `0.233` | `0.555` | `0.104` | `0.063` | n/a | `0.897` | `0.2720` (9) | `175.27 / 208.81` |

**Table 4 (Reference — unequal point counts) — Per-model converged runs (`rhs_rel < 5e-3`, no extrapolation):**

*(Warning: models are evaluated on different numbers of points below because each model hits `rhs_rel >= 5e-3` at different $Wi_z$: `mFENE-CR(λ_z)` [`F1_ax` 3/4, `F2_ax` 3/5, `F1_aCE` $De_z=1.18$]; `FENE-P(λ_z)` [`F1_aC` 1/5, `F1_ax` 3/4, `F2_ax` 4/5]; `0.33λ_z` [`F1_ax` 2/4, `F2_ax` 1/5]; `Zimm-4` [`F1_ax` 1/4, `F2_ax` 2/5]; `Zimm-8` [`F1_ax` 2/4]; `Prony-3` [`F2_ax` $Wi_z=54$: `rhs_rel = 5.4e-3`]. Do NOT use unequal point counts for model ranking — use Tables 1–2 instead.)*

| Model | $n_{\mathrm{ds}}$ / $n_{\mathrm{pt}}$ | `F1_sC` | `F1_sE` | `F1_sCE` | `F1_aC` | `F1_aCE` | `F1_ax` | `F2_sC` | `F2_aC` | `F2_aCE` | `F2_ax` | Mean RMSE | Mean / Pooled $\chi^2_{\mathrm{red}}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **`mFENE-CR(λ_z)`** | `10 / 60` | `0.124` | `0.267` | `0.091` | `0.218` | `0.041` | `0.233` | `0.066` | `0.120` | `0.029` | `0.781` | `0.1972` | `54.95 / 29.21` |
| **`mFENE-CR(0.33λ_z)`** | `10 / 70` | `0.086` | `0.168` | `0.067` | `0.074` | `0.032` | `0.120` | `0.072` | `0.140` | `0.018` | `0.216` | `0.0993` | `9.52 / 10.92` |
| **`mFENE-CR(λ_N1)`** | `10 / 77` | `0.114` | `0.040` | `0.030` | `0.043` | `0.023` | `0.211` | `0.195` | `0.059` | `0.010` | `0.215` | `0.0941` | `9.89 / 11.08` |
| **`Prony-3 mFENE-CR`** | `10 / 75` | `0.090` | `0.147` | `0.061` | `0.035` | `0.052` | `0.172` | `0.146` | `0.078` | `0.014` | `0.238` | `0.1032` | `7.97 / 7.60` |
| **`θ-Zimm 4 mFENE-CR`** | `10 / 70` | `0.102` | `0.212` | `0.077` | `0.084` | `0.061` | `0.279` | `0.064` | `0.124` | `0.019` | `0.722` | `0.1744` | `76.34 / 75.15` |
| **`θ-Zimm 8 mFENE-CR`** | `6 / 43` | `0.095` | `0.182` | `0.070` | `0.043` | `0.056` | `0.214` | n/a | n/a | n/a | n/a | `0.1099` | `5.71 / 4.65` |
| **`Hu 2-mode mFENE-CR`** | `4 / 34` | `0.108` | `0.082` | `0.047` | `0.032` | n/a | n/a | n/a | n/a | n/a | n/a | `0.0673` | `1.58 / 1.57` |
| **`FENE-P(λ_z)`** | `8 / 53` | `0.128` | `0.130` | `0.035` | `0.318` | `0.233` | `0.420` | `0.104` | `0.095` | n/a | n/a | `0.1827` | `56.31 / 55.39` |

*(Additional checks: including `F1_sC` $Q=10$ [`1.235 ± 0.444` from `±1.248 kPa / 2.808`] gives `F1_sC` $\chi^2_{\mathrm{red}}$: `λ_z 0.70, 0.33λ_z 0.53, λ_N1 2.68, Prony-3 0.88, Zimm-4 0.56, Zimm-8 0.67, Hu2m 2.26, FENE-P(λ_z) 3.45`. On `F1_aC` with $Wi_z \ge 7.5$ [`n=8`, incl. digitized $Q=20$ at `7.562`]: `Prony-3 0.0482 / χ²=2.08`, `Zimm-8 0.0570 / 3.37`, `λ_N1 0.0441 / 4.77`, `λ_z 0.2113 / 88.05`. Additional smooth-channel baselines in `data/smooth_results.json`: `mFENE-CR(λ_caber)` matches `mFENE-CR(λ_z)` to `< 0.001`; `FENE-CR(λ_z, const η_s)` gives `F1_sC=0.179, F1_sE=0.472, F1_sCE=12.0%`; `Oldroyd-B(λ_z)` diverges in expansion (`F1_sE=1.335`); `Giesekus(λ_z, α=5.14e-4)` gives `F1_sC=0.126, F1_sE=0.132, F1_sCE=6.51%`; `FENE-P(λ_N1)` gives `F1_sC=0.289 (1.083 at De_z=0.30), F2_sC=0.358`. Hu et al.'s digitized 3D COMSOL benchmarks score: `F1_sC(λ_z) RMSE=0.1794, χ²_red=1.98`; `F1_sC(λ_N1) 0.0734, 0.85`; `F2_sC(λ_z) 0.1334, 0.87`.)*

### 5.2 Stress Decomposition & Identical-Point Heatmap

![Stress decomposition and shared converged reduced chi-squared heatmap](fig3_decomp_scorecard.png)

Exact 2D stress decomposition at $Q=100\text{ ml/min}$ ($De_z = 1.478$, 2D Carreau baseline $\Delta P_{\mathrm{ref,2D}} = 23.058\text{ kPa}$; final column also gives $\Delta\mathcal{P}_{\mathrm{3D}}$ with the Boussinesq 3D-duct baseline):

| Model | Geometry | $\Delta P_{\mathrm{solv}}$ [kPa] | $\Delta P_{\mathrm{SS}}$ [kPa] | $\Delta P_{\mathrm{NS,end}}$ [kPa] | $\Delta P_{\mathrm{NS,bulk}}$ [kPa] | Sum [kPa] | $\Delta\mathcal{P}_{\mathrm{2D}}$ | $\Delta\mathcal{P}_{\mathrm{3D}}$ |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| `mFENE-CR(λ_z)` | 4:1 C | `13.03` | `6.24` | `-7.55` | `+3.97` | `15.70` | `0.681` | `0.677` |
| `Prony-3 mFENE-CR` | 4:1 C | `12.95` | `6.89` | `-5.42` | `+2.31` | `16.73` | `0.726` | `0.725` |
| `θ-Zimm 8 mFENE-CR` | 4:1 C | `13.03` | `6.58` | `-5.87` | `+2.65` | `16.39` | `0.711` | `0.710` |
| `mFENE-CR(λ_N1)` | 4:1 C | `13.03` | `7.47` | `-3.36` | `+0.86` | `17.99` | `0.780` | `0.783` |
| `FENE-P(λ_z)` | 4:1 C | `18.45` | `2.93` | `-5.69` | `+3.30` | `18.99` | `0.823` | `0.820` |
| `FENE-CR(λ_z, const)` | 4:1 C | `18.45` | `6.19` | `-7.70` | `+4.09` | `21.02` | `0.912` | `0.906` |
| `mFENE-CR(λ_z)` | 1:4 E | `13.03` | `12.35` | `+12.36` | `-4.57` | `33.17` | `1.439` | `1.444` |
| `Prony-3 mFENE-CR` | 1:4 E | `12.95` | `12.30` | `+9.12` | `-3.39` | `30.97` | `1.343` | `1.347` |
| `mFENE-CR(λ_N1)` | 1:4 E | `13.03` | `11.98` | `+5.74` | `-2.13` | `28.63` | `1.242` | `1.245` |

*(Note how the sign of $\Delta P_{\mathrm{NS,end}}$ flips from negative in contraction to positive in expansion, and `FENE-P`/`const-η_s` carry `+5.42 kPa` higher solvent drag than `mFENE-CR` because `mFENE-CR` shifts all Carreau shear-thinning into $\eta_s(\dot\gamma)$.)*

### 5.3 Explaining the `0.071–0.125` Offset vs Hu et al. 3D COMSOL on Smooth 4:1 C
Our 1-pass ultra-dilute lubrication solver sits above Hu et al.'s 3D COMSOL curve by **`+0.0777`** (`mFENE-CR(λ_z)` at $Q=10, De=0.148$) and **`+0.0766`** ($Q=100, De=1.48$), and **`+0.0706`** (`mFENE-CR(λ_N1)` at $Q=100, De=0.148$) for Fluid 1 ($\beta_p = 0.352$); and grows from **`+0.0692`** ($De=0.077$) to **`+0.0872`** ($De=0.154$) to **`+0.1254`** ($De=0.694$) for Fluid 2 ($\beta_p = 0.400$; note $0.0872/0.0777 = 1.122 \approx \beta_{p,2}/\beta_{p,1} = 1.136$). Sensitivity checks rule out $\eta_p = 0.834$ (`-0.012`), finite $L$ (`OB` gives `0.781` at $Q=10$), $l_{\mathrm{ex}}$ (`0.787` at $l_{\mathrm{ex}}=0$), and `duct_3d_baseline` (`< 0.002`). As confirmed directly in Mahapatra et al. (2025, `arXiv:2409.08150` Fig. 4a, p. 17), finite $\beta_p = 0.4$ breaks the ultra-dilute velocity-profile assumption (plus 3D sidewalls at $W/H=2.5$ alter centerline extensional kinematics). Note that this offset acts in the direction of lowering 3D `mFENE-CR(λ_z)` further below experiment on smooth 4:1 C (Hu's 3D COMSOL `mFENE-CR(λ_z)` has `chi2_red = 1.98` F1 and `0.87` F2, while Hu's 3D COMSOL `mFENE-CR(λ_N1)` has `chi2_red = 0.85` on F1).

### 5.4 Coil–Stretch-Gated Scalar Rule (`R6`) Sensitivity
Defining $Wi_{\mathrm{ext}} = \lambda_z \dot\epsilon_{\mathrm{cl}}$ with centerline rate $\dot\epsilon_{\mathrm{cl}} = \frac{3}{2}(Q/Wl_c)(h^{-1} - H^{-1})$ ($= +1.125\,De_z/\lambda_z$ in 4:1 C, $-1.125\,De_z/\lambda_z$ in 1:4 E) and blending $\lambda_{\mathrm{eff}} = \lambda_{N_1} + (\lambda_z - \lambda_{N_1}) [1 + e^{-k_{\mathrm{sig}}(Wi_{\mathrm{ext}}-1/2)}]^{-1}$ centered at the exact coil–stretch threshold $Wi_{\mathrm{ext},c} = 1/2$:
- $k_{\mathrm{sig}} = 4.0$: `F1_sC = 0.0996 (χ²=0.48)`, `F2_sC = 0.0456 (χ²=0.27)`, `F1_sE = 0.0453 (χ²=0.36)`.
- $k_{\mathrm{sig}} = 8.0$: `F1_sC = 0.0961 (χ²=0.49)`, `F2_sC = 0.0531 (χ²=0.28)`, `F1_sE = 0.0399 (χ²=0.32)`.
- $k_{\mathrm{sig}} = 16.0$: `F1_sC = 0.0912 (χ²=0.48)`, `F2_sC = 0.0763 (χ²=0.37)`, `F1_sE = 0.0398 (χ²=0.32)`.
- $k_{\mathrm{sig}} = 100$ (hard step): `F1_sC = 0.0556 (χ²=0.28)`, `F2_sC = 0.1138 (χ²=0.79)`, `F1_sE = 0.0398 (χ²=0.32)`.

---

## 6. Weakest Step & Remaining Open Gaps

1. **No validated universal cross-geometry relaxation-time criterion yet**: on identical converged pressure-drop points, single-time $\lambda_{N_1}$ beats or ties the SAOS-fitted 3-mode `mFENE-CR` model while failing CaBER onset and steady axisymmetric $\Delta\mathcal{P} > 1$; conversely, `Prony-3 mFENE-CR` passes moderate (though not strict) rheology criteria and qualitatively produces axisymmetric $\Delta\mathcal{P} > 1$, yet overshoots smooth 1:4 expansion and both axisymmetric C–E curves.
2. **No full 3D rectangular-duct multimode viscoelastic FEM**: the `0.071–0.125` offset on smooth 4:1 C vs Hu et al.'s 3D COMSOL (proportional to $\beta_p$) prevents exact absolute prediction of the smooth-contraction plateau without 3D two-way coupled finite-$\beta_p$ simulations (and our staircase 2D Stokes discretization cannot remove that offset cleanly due to staircase corner artifacts).
3. **Sharp 90° re-entrant corners at high $Wi_z$**: once $\max\mathrm{tr}\mathbf{A} \gtrsim 0.85 L^2$ (e.g., `FENE-P(λ_z)` abrupt 4:1 at $Q=50$, `mFENE-CR(λ_z)` at $Q\ge 60$ where $\max\mathrm{tr}\mathbf{A} = 1220/1296 = 0.941 L^2$, and `Zimm-4`/`Prony-3` `F2_ax` at $Wi_z=54$ where `Zimm-4` reaches `max_trA = 564.6/576 = 0.980 L^2` and `Prony-3` reaches `566.5/576 = 0.984 L^2` and jumps to `2.206` with `rhs_rel = 5.4e-3`), $\Delta\mathcal{P}$ becomes sensitive to corner resolution. All unconverged runs (`rhs_rel >= 5e-3`) are excluded uniformly in Tables 1–2 and 4.
4. **Unmodeled microdynamics**: no dumbbell model captures the non-monotonic low-$\dot\gamma$ rise of $\Psi_1(\dot\gamma)$ ($\dot\gamma < 100\text{ s}^{-1}$) in either PIB fluid, nor even brings Fluid 1 high-shear $\Psi_1$ within `logRMSE <= 0.10` without sacrificing CaBER onset (as `Hu 2-mode` does). Polydispersity, hydrodynamic-interaction conformation hysteresis, or bead–spring-chain simulations remain needed for a first-principles closure.
5. **Digitized rather than raw experimental CSVs**, and `F2_sC`/`F2_abCE` use Carreau parameters inferred from Fig. 17A(iii) ($\eta_\infty=0.0$).

---

## 7. Exact Reproduction

All code, digitized CSVs, JSON summaries, and figures live in this directory:
- Scripts: `rheology_analysis.py`, `lubrication_solver.py`, `stokes_2d_viscoelastic.py`, `run_smooth_experiments.py`, `run_abrupt_experiments.py`, `run_unified_criterion.py`, `rescore_clean.py`, `run_revision_diagnostics.py`, `make_figures.py`, `reproduce.sh`.
- Data: `data/*.csv` and `data/{rheology_fits,smooth_results,abrupt_results,unified_results,revision_diagnostics}.json`.
- Figures: `fig1_rheology.png`, `fig2_cross_geometry.png`, `fig3_decomp_scorecard.png`, `fig4_continuum_diagnostics.png`.

Exact single-core reproduction command (~24 min total, 1 CPU core, `< 2 GiB` RAM):
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 bash reproduce.sh
```
Individual quick checks (using stored `data/` JSONs where applicable): `rheology_analysis.py` (~22 s), `lubrication_solver.py` (~15 s), `stokes_2d_viscoelastic.py` (~10 s), `rescore_clean.py` + `make_figures.py` (~3 s), `run_revision_diagnostics.py` (~110 s).

## References Opened & Read
- Hu, Hwang, Boyko & Stone (2026), *arXiv:2607.10973v3* (`https://arxiv.org/abs/2607.10973`).
- Mahapatra, Ruangkriengsin, Stone & Boyko (2025), *arXiv:2409.08150* (`https://arxiv.org/abs/2409.08150`, Eqs. 3.4–3.5 & Fig. 4).
- Kedem, Mahapatra & Boyko (2026), *arXiv:2510.07166* (`https://arxiv.org/abs/2510.07166`, Eqs. 10, 13–14, 19, 21–22; *Phys. Rev. Fluids* 11, 043303).
