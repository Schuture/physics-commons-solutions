# PC-011666: Common $\alpha_s(M_Z)$ from Thrust, $C$-Parameter, and Durham $y_3$ with Separate Hadronization Parameters

## 1. Executive Summary & Core Result

We repeat the joint three-jet fixed-order NNLO ($\mathcal{O}(\alpha_s^3)$) extraction of $\alpha_s(M_Z)$ and $\alpha_0(2\,\text{GeV})$ from thrust ($\tau=1-T$), $C$-parameter, and Durham three-jet resolution ($y_3$) across $e^+e^-$ energies $Q = 22\text{--}207\,\text{GeV}$ (cf. Nason & Zanderighi 2025, `arXiv:2501.18173`; Task Force 2026, `arXiv:2609.03002`), assigning **separate non-perturbative parameters $\alpha_0$** by Mateu–Stewart–Thaler (MST, `arXiv:1209.3781`) universality class (`1-NP`, `2-NP {CT, y_3}`, wrong-class controls `{C y_3, T}` and `{T y_3, C}`, and `3-NP {C, T, y_3}`) and by fit region (`lo`, `hi`, `4-NP`, `6-NP`).

All inputs are 100% real, public, and bundled offline in `submission/PC-011666/data/`: Weinzierl (2009, `arXiv:0904.1077`) LO/NLO/NNLO coefficient tables, **105 verified HEPData spectra (1,682 bins; 853 bins in the primary fit window)** from ALEPH, DELPHI, JADE, JADE-OPAL, L3, OPAL, SLD, and TOPAZ (unmigrated **standard scheme**; note `JADE C 35, 44 GeV` from `2501.18173` Table 2 is not included), and our newly computed, noise-free exact analytic 1D-Dalitz-sliced three-jet power-correction functions $\zeta_T(\tau)$, $\zeta_C(C)$, and $\zeta_{y_3}(\ln y_3)$ (with Voronoi-bisected $\phi$ and adaptive-Simpson $\eta$ integration for $y_3$, converged to **3–4 digits** across all probe points and matching `arXiv:2301.03607` Fig. 1).

### Four Direct Answers to PC-011666

1. **Consistency of a single $\alpha_0$ depends sharply on $\mu_R$ and crosses zero at $x_R^* = \mu_R/Q \approx 0.34$:**
   - **Dynamical scale $\mu_R = \mu_0 = \langle k_t \rangle(v)$** (matching `arXiv:2501.18173`'s scale definition): a single $\alpha_0$ is **overwhelmingly rejected** ($\Delta\chi^2 = 233.70$ for 1 dof, $p = 9.30\times 10^{-53}$, $15.3\sigma$), dropping $\chi^2/\text{dof}$ from `1276.57/851 (1.500)` to `1042.87/850 (1.227)` (`2-NP {CT, y_3}`: $\alpha_0^{CT} = 0.7163 \pm 0.0067$, $\alpha_0^{y_3} = 0.0945 \pm 0.0288$). By contrast, separating $C$ and $T$ (`3-NP`) adds only $\Delta\chi^2 = 3.35$ ($p = 0.067$, $1.8\sigma$; $\alpha_0^C = 0.7091 \pm 0.0077$, $\alpha_0^T = 0.7276 \pm 0.0090$). Wrong-class controls (`{Cy_3, T}`: $\Delta\chi^2 = 14.28$; `{Ty_3, C}`: $\Delta\chi^2 = 0.12$) confirm that **$y_3$ alone** drives the rejection. Region splits reveal the entire effect sits in the small-$v$, low-$\mu_R(v)$ half (`reg=lo`, $n=447$: $\chi^2/\text{dof}$ `1.770 -> 1.278`, $\alpha_0^{y_3}=0.040$), whereas the hard three-jet half (`reg=hi`, $n=354$) gives $\chi^2/\text{dof}$ `1.070 -> 1.067` ($\alpha_0^{CT}=0.538$, $\alpha_0^{y_3}=0.374$). Raising the dynamical scale to $2.5\mu_0$ or $3.0\mu_0$ (fixed 853 bins) collapses $\Delta\chi^2_{1\to 2}$ to `0.91` and `0.62`.
   - **Fixed scale $\mu_R = x_R Q$ scan ($x_R \in [0.15, 2.00]$ on the same 853 bins):** $\alpha_0^{y_3} - \alpha_0^{CT}$ increases monotonically with $\mu_R$, **crossing zero at $x_R^* \approx 0.34$** ($\mu_R \approx Q/3 \approx 31\,\text{GeV}$ at the $Z$ pole, where $\chi^2$ also achieves its **global minimum** across all tested setups: `959.4–964.8 / 850`, $\chi^2/\text{dof} = 1.129\text{--}1.135$, **$\Delta\chi^2 = 83$ lower** than `dyn mu_0`!). At $x_R = 0.25$ and $0.50$, `1-NP -> 2-NP` gives only $\Delta\chi^2 = 3.51$ ($p=0.061$) and $3.37$ ($p=0.066$); at $x_R = 1.0$ and $2.0$, $\alpha_0^{y_3}$ **overshoots** $\alpha_0^{CT}$ ($\Delta\chi^2 = 17.82$ and $34.96$). Meanwhile `2-NP -> 3-NP` (`C` vs `T`) stays uniformly modest ($\Delta\chi^2 = 3.35\text{--}10.86$, $\alpha_0^T - \alpha_0^C = +0.018\text{ to }+0.034$) across every scale.

2. **Shift in $\alpha_s(M_Z)$ relative to single-$\alpha_0$ (`1-NP`):**
   - At `dyn mu_0`: `1-NP` gives $\alpha_s(M_Z) = 0.11686 \pm 0.00035$, which **drops by $-0.00303$ (`2-NP`: `0.11383`) and $-0.00310$ (`3-NP`: `0.11376`)** — pulling `CTy3` back down to the `C, T` determinations (`0.11365`, `0.11445`). At `dyn mu_0/2` and `2*mu_0` (variable bins), the drop is $-0.00490$ and $-0.00245$ (fixed 853 bins: $-0.00142$ and $-0.00113$).
   - Across fixed scales, the shift **flips sign precisely at $x_R^* \approx 0.34$**: $-0.00133$ (`0.15 Q`), $-0.00054$ (`Q/4`), $+0.00005$ (`0.35 Q`), $+0.00058$ (`Q/2`), $+0.00139$ (`Q`), $+0.00201$ (`2Q`). Freeing $\alpha_0^C \ne \alpha_0^T$ moves $\alpha_s(M_Z)$ by only $-0.00007$ to $-0.00015$ everywhere.

3. **Consistency of a common $\alpha_s(M_Z)$ across all three observables:**
   - Freeing $\alpha_0$ does **not** eliminate mild-to-moderate residual tension between $\alpha_s(y_3)$ and $\alpha_s(C,T)$: at `dyn mu_0`, `3-NP` vs three separate $\alpha_s$ (`C=0.11365±0.00056`, `T=0.11445±0.00050`, `y_3=0.11119±0.00100`) gives $\Delta\chi^2 = 8.32$ for 2 dof ($p = 0.0156$, $\sim 2.4\sigma$); at `fixed Q/2` (`C=0.12202`, `T=0.12059`, `y_3=0.11622`), `3-NP` vs separate $\alpha_s$ gives $\Delta\chi^2 = 16.69$ for 2 dof ($p = 2.37\times 10^{-4}$, $\sim 3.7\sigma$).

4. **Does combined precision stay better than individual observables? (Crucial variable-bin vs fixed-bin distinction!):**
   - **Experimental error only:** Yes — $\pm 0.00035$ (`1-NP`, `2-NP`, `3-NP` at `dyn mu_0`) beats every individual fit (`C: ±0.00056`, `T: ±0.00050`, `y_3: ±0.00100`).
   - **Experimental $\oplus$ scale error at `fixed Q/2` (fixed 853 bins across `Q/4, Q/2, Q`):** Here the precision loss IS **genuine**: freeing $\alpha_0^{y_3}$ expands $\sigma_{\text{exp}\oplus\text{scale}}$ by **+53%** (`1-NP: 0.00183 -> 2-NP: 0.00280, 3-NP: 0.00279`, still tighter than `C: 0.00372` and `T: 0.00363`, while `y_3` alone has a fortuitously flat band `0.00129` despite sitting $3.7\sigma$ below $C$).
   - **Experimental $\oplus$ scale error at `dyn mu_0`:** **Holding the primary 853 bins fixed** across $\mu_0/2, \mu_0, 2\mu_0$, `y_3` has a **same-sign** slope (`[-0.00257, +0.00051]`, `quad=0.00184`, NOT opposite!), and `CTy3_1NP` (`0.00402`), `2-NP` (`0.00416`), and `3-NP` (`0.00400`) all have **virtually identical** uncertainties — slightly **worse than thrust alone (`0.00375`)**! By contrast, using the `2501.18173` **variable-bin convention** ($n=795\to 853\to 862$, dictated by $\mu_R(v)\ge 4\,\text{GeV}$), `1-NP` drops to `0.00252` and `y_3` flips to `[+0.00677, -0.00213]`: **that apparent cancellation is a bin-selection effect**, driven by 9 ultra-low-$y_3$ bins entering at $2\mu_0$ (`n=124 -> 133` sends $y_3$ from $\alpha_0=0.175, \chi^2=144.9$ down to $\alpha_0=0.013, \chi^2=192.4$; the exact same 9 bins at `fixed Q/2` shift $\alpha_0$ from `0.469` to `0.148` and $\chi^2$ from `105.9` to `187.9`!).

> **Two algebraic typos caught in the published `arXiv:2301.03607` TeX (verified via `sympy`):**
> 1. `2301.03607` Eq. (5.3) (which cites `arXiv:1902.08158` Eq. (2.5)) omits the term $-2\beta_0\sigma_1\ln(x_R)\,A$, leaving $d\bar{\Sigma}/d\ln\mu_R = 2\beta_0\sigma_1 A a^3 \ne 0$. Restoring it enforces exact RG invariance $\mathcal{O}(a^4)$ and reduces minimized $\chi^2/\text{dof}$ at `dyn mu_0` from `2.350 -> 1.269` for `y_3` (`286.67 -> 154.86`) and `2.486 -> 1.500` for `CTy3_1NP` (`2115.83 -> 1276.57`).
> 2. `2301.03607` Eq. (5.6) as printed contains a factor-of-4 convention mismatch in $\beta_0$ at $\mathcal{O}(\alpha_s^2)$ (writing `4 beta_0 (L+1)` instead of `beta_0 (L+1)` for $\beta_0=23/3$) and misplaced factors/parentheses at $\mathcal{O}(\alpha_s^3)$. Our `h_np_factor` uses the exact integral $(1/\mu_I)\int_0^{\mu_I} d\mu\,\tilde{\alpha}_s(\mu)$, verified to satisfy $d(\text{sub})/d\ln\mu_R = 0$ identically through $\mathcal{O}(a^3)$.

---

## 2. Physics Setup, Universality Classes & Closest Prior Work

- **Closest prior results & baseline comparison (explicit disclosure):**
  - Nason & Zanderighi (2025, `arXiv:2501.18173`, Table 7 `std scheme` 1-NP baseline, `894` dof incl. `JADE C 35, 44 GeV`): `CTy3`: $\alpha_s = 0.1173$, $\alpha_0 = 0.5347$, $\chi^2/\text{dof} = 1.220$; individual `C = 0.1164`, `T = 0.1152`, `y_3 = 0.1150`. While our `dyn mu_0` `CTy3_1NP` $\alpha_s$ (`0.11686`) is close to `0.1173`, **our baseline differs noticeably in several respects**: $\alpha_0 = 0.6591$ (`+0.124` higher than `0.5347`), $\chi^2/\text{dof} = 1.500$ vs `1.220`, individual `C = 0.11365` (`-0.0028` lower), `y_3 = 0.11119, α_0=0.033` (`-0.0038` lower than `0.1150`, vs `α_0≈0.42` in `2501.18173` Table 4), and our sample omits `JADE C 35, 44 GeV` (`853` primary bins vs `901`, `y_3: 124` vs `153`). In `2501.18173` Table 4/5, $y_3$ already showed the same qualitative separation ($\alpha_0 = 0.4151$ vs `CT = 0.6089`, and `0.03` vs `0.75` at $\mu_0/2$), and `CTy3` sat above all three individual fits. Candidate causes for the residual offset vs `2501.18173` include private EERAD3 vs Weinzierl tables, exact `y_3` dynamical scale normalization (at `2.5μ_0–3.0μ_0` our `Δχ²_{1->2}` drops to `0.91–0.62`), absence of event-by-event $C_{ij}$ and heavy-to-light corrections, and `K_1` vs `K_2`.
  - Nason & Zanderighi (2023, `arXiv:2301.03607`, Table 2, ALEPH 91.2, fixed $\mu_R = Q/2$, `std`, with theory-error covariance matrix): `CTy3`: $\alpha_s = 0.1176$, $\alpha_0 = 0.58$.
  - Task Force (Badea, Buonocore, Vita eds., 2026, `arXiv:2609.03002`, Fig. `universality`): qualitatively noted that $y_3$ belongs to a different universality class and favors a lower $\alpha_0$, without performing joint multi-$\alpha_0$ fits, LR tests, or a scale-crossing scan.
  - Mateu, Stewart & Thaler (2013, `arXiv:1209.3781`, Eq. `classicg` and mass-scheme table): in the **$p$-scheme** (which coincides with `std` for $C$ and $T$ individually in `2501.18173` Table 7: `0.1164` and `0.1152`), thrust and $C$-parameter belong to **distinct** classes $g_\tau(r) = 1 - E(1-r^2) + r^2 K(1-r^2)$ and $g_C(r) = (2r^2/\pi)K(1-r^2)$. In the **$E$-scheme**, both share $g_E(r) = r$. In both schemes, Durham $y_3$ lies outside MST's additive dijet class. Thus, on unmigrated `std` HEPData, **`3-NP {C, T, y_3}`** is the MST-consistent assignment and **`2-NP {CT, y_3}`** tests the $E$-scheme grouping.
- **Prior-work status:** INSPIRE citations of `2501.18173` (`recid:2874195`, 23 citations through December 2026) contain no joint multi-$\alpha_0$ `C+T+y_3` fit with region splits and scale-crossing scan.

### Perturbative & Non-Perturbative Formulae
- **Unnormalized Weinzierl (2009, `arXiv:0904.1077`) tables** (`A, B, C` normalized to $\sigma_0$, $n_f=5$, Tables `table_thrust`, `table_Cparameter_a/b`, `table_y23`) $\to$ reverse-cumulative normalized $\bar{\Sigma}_{\text{NNLO}}(v,\mu_R,Q)$ via `pchip` (checked vs natural `cubic`):
  $$\bar{\Sigma}_{\text{NNLO}} = a \bar{A} + a^2\big[\bar{B} + \bar{A}(\beta_0 \ln x_R - \sigma_1)\big] + a^3\big[\bar{C} + \bar{B}(2\beta_0 \ln x_R - \sigma_1) + \bar{A}(\tfrac{1}{2}\beta_1 \ln x_R + \beta_0^2 \ln^2 x_R - 2\beta_0\sigma_1\ln x_R + \sigma_1^2 - \sigma_2)\big],$$
  with $a = \alpha_s(\mu_R)/(2\pi)$, $x_R = \mu_R/Q$, $\beta_0 = 23/3$, $\beta_1 = 116/3$, $\sigma_1 = 2$, $\sigma_2 = 5.63692$ (matches `0904.1077` $B_{\text{tot}}$ to 15 digits). Running uses exact 3-loop RK4 from $M_Z = 91.1876\,\text{GeV}$ (4-loop checked: shift $-0.00002$).
- **Dispersive-model NP shift** (`2301.03607` Sec. 5, `2501.18173` Sec. 2.2), $\mu_I = 2\,\text{GeV}$, Milan factor $\mathcal{M}(n_f=5) = 1.54793$, $K^{(1)} = 3.45409$, $K^{(2)} = -111.20747$:
  $$H_{\text{NP}} = \mathcal{M}\frac{\mu_I}{Q}\frac{4 C_F}{\pi^2}\Big[\alpha_0(\mu_I) - 2\pi\big(a + a^2(K^{(1)} + \beta_0(L+1)) + a^3(K^{(2)} + 2K^{(1)}\beta_0(L+1) + \beta_0^2(L^2+2L+2) + \tfrac{1}{2}\beta_1(L+1))\big)\Big],$$
  where $L = \ln(\mu_R/\mu_I)$. Default NP scheme `(a)` shifts $\bar{\Sigma}_{\text{NNLO}}(v - \delta_{\text{NP}}(v))$ with $\delta_{\text{NP}}(v) = \zeta(v) H_{\text{NP}}(1 + K_2(v))$, $K_2 = \mathrm{clip}(c_2 H_{\text{NP}}, -0.5, 0.5)$ from finite-$|l_\perp|/Q = 0.01$ recoil (`c_2` = $\tilde{\zeta}_2$ rather than $K_1$ of `2501.18173` Eq. `Kdef`). **Note on $y_3$ `K_2` clipping:** when $\alpha_0^{y_3} < \text{sub}$ gives $H_{\text{NP}} < 0$, $c_2$ reaches $+90.66$ and raw $c_2 H_{\text{NP}}$ ranges over $[-2.094, +0.048]$ at bin lower edges (`2/124` bins clipped at $-0.5$ at $v_{\text{lo}}$); switching off $K_2$ (`scheme_d_noK`) on single-observable $y_3$ actually *improves* $\chi^2$ (`154.86 -> 143.85`, $\alpha_0 = -0.0241$), confirming the `2-NP` conclusion is unaffected.
- **Dynamical scale $\mu_0(v) = \langle k_t \rangle(v)$** ($Q\langle B_W\rangle_v$ at Born level): $\mu_0/Q = a v^b$ with `T: (0.6177, 0.6656)`, `C: (0.3050, 0.8441)`, `y_3: (0.4788, 0.4199)`. Evaluated at bin midpoint $v_{\text{mid}}$ to avoid a spurious $\mathcal{O}(\alpha_s^4)$ endpoint-derivative artifact (explicitly shown via `dyn_edge`, which worsens `1-NP` $\chi^2/\text{dof}$ to `2.312`).
- **Dataset & fit range:** 105 HEPData spectra (1,682 bins, 0 overlapping bins, max $|\int - 1| = 0.0737$ for OPAL $y_3$ 197 GeV; note one harmless upstream typo in `TOPAZ T` `ins361661_T1.csv`: at $-\ln\tau = 1.7$, i.e. $\tau = 0.183$, the published error is `0.11` instead of `~0.011`, simply downweighting that single bin):
  - $C$: 38 spectra / 659 bins (ALEPH 91.2–206, DELPHI 45–207, L3 91.2–206.2, OPAL 91.0–197, SLD 91.2; `JADE C 35, 44` omitted)
  - $T$: 47 spectra / 689 bins (ALEPH 91.2–206, DELPHI 45–207, JADE 35/44, L3 41.4–206.2, OPAL 91.0–197, SLD 91.2, TOPAZ 58.0)
  - $y_3$: 20 spectra / 334 bins (ALEPH 91.2–206, JADE 22.0, JADE-OPAL 35–189, OPAL 177/197, TOPAZ 58.0)
  Lower cut: $v_{\min} = \max(C_{\text{ll}}\,v_{\text{peak}}(Q),\,v(\mu_R=4\,\text{GeV}))$ with $C_{\text{ll}} = 2.0$ (`v_0(91.2/Q)^a`: `T: (0.02490, 0.913)`, `C: (0.11491, 0.703)`, `y_3: (0.00277, 0.912)`, frozen at $M_Z$ for $Q>M_Z$ on $y_3$). Upper cuts: `C ≤ 0.60`, `T ≤ 0.30`, `y_3 ≤ 0.30`. Primary window: **853 bins** (`C: 292`, `T: 437`, `y_3: 124`). Default covariance: minimal-overlap systematics within each `(exp, obs, Q)` spectrum (`block_MO`, verified strictly PD: `min_eig = 3.67e-7`).

---

## 3. Verification of Exact Three-Jet Power Corrections $\zeta_v(v)$

Using `code/compute_zeta_exact_slices.py` (exact analytic 1D Dalitz slices: log-mapped for $\tau$, exact quadratic roots for $C$, exact 3-region A/B/C inversion for $y_3$, with Voronoi-bisected $\phi$ and adaptive-Simpson $\eta$ integration for $h_{y_3}$ in `arXiv:2301.03607` Eq. `hy3`), we eliminate MC noise and resolve the Voronoi step discontinuity near $y_3 \to 1/3$. The `superfine` refinement check is computed by `code/compute_audit_addenda.py` and saved in `data/audit_addenda.json`.

### Convergence Table (Slice Quadrature & $(\eta,\phi)$ Grid — **3–4 digits** converged)

| Pass (`n_pts`, $\eta_{\max}$, $n_\eta$, $n_\phi$) | $\zeta_T(0.105)$ | $\zeta_T(0.205)$ | $\zeta_T(0.295)$ | $\zeta_C(0.255)$ | $\zeta_C(0.455)$ | $\zeta_C(0.595)$ | $\zeta_{y_3}(-3.125)$ | $\zeta_{y_3}(-2.125)$ | $\zeta_{y_3}(-1.625)$ | $\zeta_{y_3}(-1.375)$ | $\zeta_{y_3}(-1.125)$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `coarse` (30, 8, 32, 16) | 1.31934 | 1.54031 | 1.73617 | 5.18929 | 4.65309 | 4.47362 | -0.35155 | -0.38701 | -0.28300 | -0.17341 | -0.01842 |
| `medium` (60, 9, 48, 24) | 1.31830 | 1.54304 | 1.73334 | 5.19073 | 4.65423 | 4.47476 | -0.35232 | -0.38789 | -0.28371 | -0.17375 | -0.01877 |
| `fine` (100, 10, 64, 32) | 1.31820 | 1.54380 | 1.73199 | 5.19120 | 4.65465 | 4.47518 | -0.35230 | -0.38792 | -0.28373 | -0.17376 | -0.01873 |
| **`superfine`** (180, 12, 96, 48)* | **1.31839** | **1.54397** | **1.73102** | **5.19144** | **4.65487** | **4.47539** | **-0.35253** | **-0.38817** | **-0.28397** | **-0.17391** | **-0.01875** |

*\*`superfine` for $y_3$ uses `(n_pts=90, eta_max=10, n_eta=64, n_phi=32)` with adaptive-Simpson tolerance `2e-5`. Relative shift `fine -> superfine` is $\le 0.056\%$ at $\tau=0.295$ (~3.3 digits) and $\le 0.005\text{--}0.10\%$ on $C$ and $y_3$ (4 digits).*

- **Born validation vs Weinzierl (`0904.1077`):** interior max $|\text{rel diff}|$ is `0.217%` for $T$ (`0.008%` mid), `0.248%` for $C$ (`0.0009%` at $C=0.355$), and `0.11–0.59%` interior for $y_3$ (`2.40%` at edge).
- **2-jet limits & `plotzeta.pdf` check:** $\zeta_T \to 2.0$, $\zeta_C \to 3\pi$, $\zeta_{y_3} \to 0.0$ (minimum `-0.3990` at $\ln y_3 = -2.375$, $y_3=0.093$); matches `2301.03607` Fig. 1 across the full range including $y_3 \in [0.15, 0.33]$.

---

## 4. Main Results

![Scale crossing of alpha_0, alpha_s shift, and Wilks Delta chi^2](fig_alpha0_scale_crossing.png)

![Single-observable vs combined Delta chi^2 contours at dyn mu_0 and fixed Q/2](fig_contours_cty3.png)

*(Figure 2 uses fine contour grids saved in `data/contour_grids_fine.json`, subtracted against the **true fitted $\chi^2_{\min}$** from `fit_results.json`; grid-min offsets are $\le 0.057$.)*

### 4.1 Primary Universality-Class Fits (`dyn mu_0 = <k_t>(v)`, `853` bins, `std`, `block_MO`)

| Fit | Bins / dof | $\alpha_s(M_Z) \pm \sigma_{\text{Hess}}$ | Profile $\Delta\chi^2=1$ | $\alpha_0(2\,\text{GeV})$ | $\chi^2/\text{dof}$ | Per-obs $\chi^2$ (`C / T / y_3`) |
|---|---:|---:|---:|---|---:|---|
| `C` | 292 / 290 | `0.11365 ± 0.00056` | `-0.00056 / +0.00057` | `0.7103 ± 0.0091` | `322.25 / 290 (1.111)` | `322.3 / — / —` |
| `T` | 437 / 435 | `0.11445 ± 0.00050` | `-0.00050 / +0.00050` | `0.7176 ± 0.0105` | `554.09 / 435 (1.274)` | `— / 554.1 / —` |
| `y3` | 124 / 122 | `0.11119 ± 0.00100` | `-0.00101 / +0.00100` | `0.0330 ± 0.0294` | `154.86 / 122 (1.269)` | `— / — / 154.9` |
| `CT_1NP` | 729 / 727 | `0.11418 ± 0.00037` | `-0.00037 / +0.00037` | `0.7119 ± 0.0069` | `880.40 / 727 (1.211)` | — |
| `CT_2NP` | 729 / 726 | `0.11410 ± 0.00038` | `-0.00038 / +0.00038` | `[0.7053±0.0080, 0.7227±0.0093]` | `877.46 / 726 (1.209)` | — |
| **`CTy3_1NP`** | 853 / 851 | **`0.11686 ± 0.00035`** | `-0.00036 / +0.00035` | `0.6591 ± 0.0077` | `1276.57 / 851 (1.500)` | `340.6 / 584.9 / 351.1` |
| **`CTy3_2NP {CT,y3}`** | 853 / 850 | **`0.11383 ± 0.00035`** | `-0.00035 / +0.00035` | `[0.7163±0.0067, 0.0945±0.0288]` | **`1042.87 / 850 (1.227)`** | `323.8 / 557.5 / 161.6` |
| `CTy3_2NP {Cy3,T}` (ctrl) | 853 / 850 | `0.11671 ± 0.00033` | `-0.00033 / +0.00033` | `[0.6425±0.0081, 0.6837±0.0094]` | `1262.29 / 850 (1.485)` | — |
| `CTy3_2NP {Ty3,C}` (ctrl) | 853 / 850 | `0.11687 ± 0.00035` | `-0.00036 / +0.00035` | `[0.6610±0.0093, 0.6572±0.0093]` | `1276.44 / 850 (1.502)` | — |
| **`CTy3_3NP {C,T,y3}`** | 853 / 849 | **`0.11376 ± 0.00035`** | `-0.00035 / +0.00035` | `[0.7091±0.0077, 0.7276±0.0090, 0.0925±0.0289]` | **`1039.52 / 849 (1.224)`** | `322.3 / 556.0 / 161.2` |

- **Hessian correlations (`dyn mu_0`):** $\rho(\alpha_s, \alpha_0)$ is **`-0.683` (`C`), `-0.694` (`T`), and `+0.687` (`y_3`)** — opposite sign because $\zeta_{y_3} < 0$. In `CTy3_3NP`: $\rho(\alpha_s, \alpha_0^C) = -0.507$, $\rho(\alpha_s, \alpha_0^T) = -0.558$, $\rho(\alpha_s, \alpha_0^{y_3}) = +0.321$, $\rho(\alpha_0^C, \alpha_0^T) = +0.283$.
- **Exact Wilks likelihood-ratio & Wald tests (`dyn mu_0`):**
  - `1-NP -> 2-NP {CT, y_3}`: $\Delta\chi^2 = 233.70$, $\Delta\text{dof}=1$, **$p = 9.30\times 10^{-53}$ ($15.3\sigma$)**.
  - `2-NP {CT, y_3} -> 3-NP`: $\Delta\chi^2 = 3.35$, $\Delta\text{dof}=1$, $p = 0.067$ ($1.8\sigma$).
  - `1-NP -> 3-NP`: $\Delta\chi^2 = 237.05$, $\Delta\text{dof}=2$, $p = 3.35\times 10^{-52}$.
  - Wrong-class controls: `1-NP -> {Cy_3, T}` gives $\Delta\chi^2 = 14.28$ ($3.8\sigma$); `1-NP -> {Ty_3, C}` gives $\Delta\chi^2 = 0.12$ ($0.35\sigma$).
  - `CT_1NP -> CT_2NP`: $\Delta\chi^2 = 2.94$ ($p = 0.086$, $1.7\sigma$).
  - Pairwise $\alpha_0$ differences in `3-NP`: $C-T = -0.0185 \pm 0.0101$ ($-1.84\sigma$), $C-y_3 = +0.6166 \pm 0.0311$ ($+19.85\sigma$), $T-y_3 = +0.6351 \pm 0.0317$ ($+20.02\sigma$).
  - Common-$\alpha_s$ test (`3-NP` vs 3 separate $\alpha_s$): $\Delta\chi^2 = 8.32$, $\Delta\text{dof}=2$, $p = 0.0156$ ($\sim 2.4\sigma$).
  - `1-NP` vs completely free ($\alpha_s, \alpha_0$ per obs): $\Delta\chi^2 = 245.37$, $\Delta\text{dof}=4$, $p = 6.47\times 10^{-52}$.

### 4.2 Secondary Fixed-Scale Suite (`Q/2`, `853` bins) & Complete $x_R = \mu_R/Q$ Crossing Scan

At fixed $\mu_R = Q/2$ (`853` bins, `std`, `block_MO`):
- `C`: $\alpha_s = 0.12202 \pm 0.00089$, $\alpha_0 = 0.494$, $\chi^2/\text{dof} = 330.6/290 (1.140)$
- `T`: $\alpha_s = 0.12059 \pm 0.00065$, $\alpha_0 = 0.545$, $\chi^2/\text{dof} = 525.2/435 (1.207)$
- `y3`: $\alpha_s = 0.11622 \pm 0.00125$, $\alpha_0 = 0.469$, $\chi^2/\text{dof} = 105.9/122 (0.868)$
- `CTy3_1NP`: $\alpha_s = 0.11956 \pm 0.00037$, $\alpha_0 = 0.550 \pm 0.008$, $\chi^2/\text{dof} = 988.6/851 (1.162)$
- `CTy3_2NP {CT, y3}`: $\alpha_s = 0.12014 \pm 0.00048$, $\alpha_0 = [0.538 \pm 0.010,\, 0.608 \pm 0.032]$, $\chi^2/\text{dof} = 985.2/850 (1.159)$ ($\Delta\chi^2 = 3.37$, $p = 0.066$)
- `CTy3_3NP`: $\alpha_s = 0.12007 \pm 0.00047$, $\alpha_0 = [0.527 \pm 0.011,\, 0.555 \pm 0.011,\, 0.606 \pm 0.032]$, $\chi^2/\text{dof} = 978.3/849 (1.152)$ (`2->3`: $\Delta\chi^2 = 6.90$, $p = 0.009$; $\alpha_0^C - \alpha_0^T = -0.0278 \pm 0.0105$, $-2.63\sigma$)
- Common-$\alpha_s$ test at `Q/2`: `3-NP` vs separate $\alpha_s$ gives $\Delta\chi^2 = 16.69$ ($\Delta\text{dof}=2$, **$p = 2.37\times 10^{-4}$, $\sim 3.7\sigma$**).
- **Comparison on ALEPH 91.2 (fixed $Q/2$, `std`, `block_MO`):** using exact `2301.03607` Table 2 windows (`C:[0.25,0.60], T:[0.10,0.30], y_3:[0.05,0.30]`, **$n=44$ bins**, `audit_addenda.json`): `1-NP: 0.11982 (0.527), χ²=37.47/42` $\to$ `2-NP: 0.11928 ([0.536, 0.462]), χ²=37.16/41` $\to$ `3-NP: 0.11942 ([0.535, 0.514, 0.470]), χ²=36.96/40` (vs `2301.03607` Table 2 `0.1176 (0.58)` with added theory-error covariance matrix). Using the wider $C_{\text{ll}}=2$ window ($n=61$ bins, `fit_results.json`): `1-NP: 0.11907 (0.550), χ²=69.10` $\to$ `2-NP: 0.11756 ([0.571, 0.367]), χ²=62.27` ($\Delta\chi^2=6.83$).

| Scale $x_R = \mu_R/Q$ | `1-NP` $\alpha_s$ ($\alpha_0$) | `1-NP` $\chi^2$ | `2-NP` $\alpha_s$ | $\alpha_0^{CT}$ | $\alpha_0^{y_3}$ | `2-NP` $\chi^2$ | $\Delta\chi^2_{1\to 2}$ | $\Delta\chi^2_{2\to 3}$ |
|---:|---|---:|---:|---:|---:|---:|---:|---:|
| `dyn` $\mu_0/2$ (795 var bins) | 0.11449 (0.800) | 1499.3 | 0.10959 | 0.910 | **-0.068** | 1175.7 | **323.7** | 28.4 |
| `dyn` $\mu_0$ (853 bins) | 0.11686 (0.659) | 1276.6 | 0.11383 | 0.716 | **+0.095** | 1042.9 | **233.7** | 3.3 |
| `dyn` $2\mu_0$ (862 var bins) | 0.11947 (0.554) | 1184.9 | 0.11702 | 0.601 | **+0.251** | 1129.9 | **55.0** | 11.9 |
| `dyn` $2.5\mu_0$ (853 fix bins) | 0.11929 (0.553) | 1057.5 | 0.11895 | 0.560 | 0.518 | 1056.6 | 0.91 | — |
| `dyn` $3.0\mu_0$ (853 fix bins) | 0.11970 (0.544) | 1069.2 | 0.11998 | 0.538 | 0.571 | 1068.6 | 0.62 | — |
| fixed `0.15` | 0.11742 (0.606) | 1020.9 | 0.11609 | 0.631 | 0.356 | 983.7 | 37.2 | 3.7 |
| fixed `0.20` | 0.11778 (0.583) | 977.2 | 0.11686 | 0.601 | 0.447 | 964.6 | 12.6 | 3.8 |
| fixed `0.25` ($Q/4$) | 0.11812 (0.571) | 963.0 | 0.11758 | 0.582 | 0.502 | **959.4** | 3.5 | 4.3 |
| fixed `0.30` | 0.11844 (0.563) | **961.0** | 0.11822 | 0.567 | 0.538 | 960.5 | 0.5 | 5.0 |
| fixed `0.35` | 0.11874 (0.558) | 964.9 | 0.11879 | **0.557** | **0.564** | 964.8 | **0.03** | 5.7 |
| fixed `0.40` | 0.11902 (0.554) | 971.6 | 0.11931 | 0.549 | 0.583 | 970.9 | 0.7 | 6.2 |
| fixed `0.50` ($Q/2$) | 0.11956 (0.550) | 988.6 | 0.12014 | 0.538 | 0.608 | 985.2 | 3.4 | 6.9 |
| fixed `0.75` | 0.12073 (0.544) | 1033.2 | 0.12180 | 0.524 | 0.650 | 1022.0 | 11.2 | 8.1 |
| fixed `1.00` ($Q$) | 0.12171 (0.542) | 1072.4 | 0.12310 | 0.516 | 0.676 | 1054.6 | 17.8 | 8.9 |
| fixed `1.50` | 0.12330 (0.539) | 1134.3 | 0.12507 | 0.509 | 0.699 | 1106.3 | 27.9 | 10.1 |
| fixed `2.00` ($2Q$) | 0.12458 (0.539) | 1181.2 | 0.12659 | 0.505 | 0.712 | 1146.2 | 35.0 | 10.9 |

### 4.3 Uncertainty Budget Comparison (Experimental $\oplus$ Scale: **Fixed-Bins** vs Variable-Bins)

**A. Fixed primary 853 bins (`C:292, T:437, y_3:124`) — apples-to-apples scale comparison (`audit_addenda.json`):**

| Fit | `dyn mu_0` (fix 853): $\alpha_s \pm \sigma_{\text{exp}}$ `[μ0/2, 2μ0]` | `dyn` fix quad | `fixed Q/2` (fix 853): $\alpha_s \pm \sigma_{\text{exp}}$ `[Q/4, Q]` | `Q/2` quad |
|---|---:|---:|---:|---:|
| `C` | `0.11365 ± 0.00056 [-0.00524, +0.00621]` | `0.00575` | `0.12202 ± 0.00089 [-0.00344, +0.00377]` | `0.00372` |
| `T` | `0.11445 ± 0.00050 [-0.00381, +0.00362]` | **`0.00375`** | `0.12059 ± 0.00065 [-0.00315, +0.00399]` | `0.00363` |
| `y3` | `0.11119 ± 0.00100 [-0.00257, +0.00051]` | `0.00184` | `0.11622 ± 0.00125 [+0.00026, +0.00058]` | `0.00129`* |
| `CT_1NP` | `0.11418 ± 0.00037 [-0.00478, +0.00417]` | `0.00449` | `0.12117 ± 0.00057 [-0.00348, +0.00403]` | `0.00380` |
| `CT_2NP` | `0.11410 ± 0.00038 [-0.00449, +0.00422]` | `0.00437` | `0.12107 ± 0.00055 [-0.00342, +0.00396]` | `0.00373` |
| `CTy3_1NP` | `0.11686 ± 0.00035 [-0.00613, +0.00188]` | **`0.00402`** | `0.11956 ± 0.00037 [-0.00143, +0.00215]` | **`0.00183`** |
| `CTy3_2NP` | `0.11383 ± 0.00035 [-0.00452, +0.00378]` | **`0.00416`** | `0.12014 ± 0.00048 [-0.00257, +0.00296]` | **`0.00280`** |
| `CTy3_3NP` | `0.11376 ± 0.00035 [-0.00425, +0.00373]` | **`0.00400`** | `0.12007 ± 0.00047 [-0.00254, +0.00295]` | **`0.00279`** |

*\*Single-observable $y_3$ at fixed $Q/2$ has a fortuitously flat scale dependence (`half = 0.00029`, noted in `2301.03607` App. A), while disagreeing with $C$ by $3.7\sigma$. Notice that at fixed 853 bins, `dyn mu_0` shows **no** cancellation in `1-NP` (`0.00402` vs `2-NP 0.00416`, `3-NP 0.00400`), all slightly worse than `T` alone (`0.00375`); whereas at `fixed Q/2`, the **+53% degradation** (`0.00183 -> 0.00280`) IS genuine.*

**B. Variable-bins `dyn` convention (`2501.18173` $\mu_R(v)\ge 4\,\text{GeV}$ cut: $n=795\to 853\to 862$, `fit_results.json`):**

| Fit | `dyn mu_0` (var bins): `[μ0/2, 2μ0]` | `dyn` var quad |
|---|---:|---:|
| `C` | `[-0.00523, +0.00621]` | `0.00574` |
| `T` | `[-0.00252, +0.00362]` | `0.00311` |
| `y3` | `[+0.00677, -0.00213]` | `0.00456` |
| `CTy3_1NP` | `[-0.00237, +0.00261]` | `0.00252` |
| `CTy3_2NP` | `[-0.00424, +0.00319]` | `0.00373` |
| `CTy3_3NP` | `[-0.00353, +0.00314]` | `0.00335` |

Re-selecting bins introduces 9 ultra-low-$y_3$ bins at $2\mu_0$ (`n=124 -> 133`), which pulls $y_3$ from $\alpha_0 = 0.175\,(\chi^2=144.9)$ down to $0.013\,(192.4)$ (`as: 0.11170 -> 0.10905`) and produces the apparent `0.00252 -> 0.00373` cancellation jump in variable-bins Table B.

---

## 5. Robustness, Region Splits, Subsets & Convergence Checks

All numbers below are from `data/fit_results.json` and `data/audit_addenda.json` (`dyn mu_0` unless marked `Q/2`):

- **NP scheme, Milan factor, $\zeta(v)$ vs $\zeta(0)$, and perturbative order:**
  - `scheme_b`: `1-NP 0.11976 (1.642)` $\to$ `2-NP 0.11740 (1.160)` $\to$ `3-NP 0.11733 (1.151)` (`a0=[0.633, 0.254]`).
  - `scheme_c`: `1-NP 0.12045 (1.702)` $\to$ `2-NP 0.11715 (1.162)` $\to$ `3-NP 0.11707 (1.154)` (`a0=[0.667, 0.244]`).
  - `scheme_d_noK` (no $K_2$ recoil): `1-NP 0.11669 (1.519)` $\to$ `2-NP 0.11291 (1.167)` (`Q/2`: `0.11930 -> 0.12038`, $\chi^2/\text{dof}=1.138$).
  - `np_up / np_dn`: `2-NP 0.11402 (1.248) / 0.11452 (1.292)`.
  - **`y3_milan_1` ($\mathcal{M}_{y_3}=1$):** `2-NP 0.11380 (1.228)` vs `0.11383` (`a0^{y_3}: 0.095 -> -0.053`); `Q/2`: `0.12013` vs `0.12014` (`a0^{y_3}: 0.608 -> 0.764`). **The Milan-factor ambiguity on $y_3$ leaves $\alpha_s$ unchanged to $\le 0.00003$ and does not remove the $\mu_R$ crossing.**
  - **`zeta(0)` (2-jet limit) vs `zeta(v)`:** `dyn mu_0`: `1-NP 0.11426 (1.348)` vs `2-NP 3j 1.227` ($\Delta\chi^2 = 103$ in favor of $\zeta(v)$); `Q/2`: `1.241` vs `1.162` ($\Delta\chi^2 = 67$ in favor of $\zeta(v)$). (At `zeta(0)=0`, $\alpha_0^{y_3}$ is completely unconstrained.)
  - **Order:** `NLO` $\mathcal{O}(\alpha_s^2)$ gives $\chi^2/\text{dof} = 2.003$ (`1-NP`), `2.000` (`2-NP`); pure FO (no NP) gives `2.222`. **NNLO improves $\chi^2$ by $\sim 700\text{--}800$ units.**
- **Fit ranges & region-split fits (`lo`: $\tau<0.15, C<0.40, y_3<0.08$):**
  - `C_ll = 1.5 (n=933)`: `1-NP 0.11300 (2.150)` $\to$ `2-NP 0.11177 (1.420)` (`a0=[0.761, -0.027]`).
  - `C_ll = 3.0 (n=700)`: `1-NP 0.11951 (1.214)` $\to$ `2-NP 0.11595 (1.152)` (`a0=[0.643, 0.206]`).
  - `tight_vmax (n=702)`: `0.11659 (1.561)` $\to$ `0.11361 (1.211)`. `wide_vmax (n=918)`: `0.11688 (1.499)` $\to$ `0.11404 (1.252)`.
  - **`reg=lo (n=447)`:** `0.11535 (1.770)` $\to$ `0.11257 (1.278)` (`a0=[0.736, 0.040]`).
  - **`reg=hi (n=354)`:** `0.11980 (1.070)` $\to$ `0.11935 (1.067)` (`a0=[0.538, 0.374]`).
  - **`CTy3_4NP (class × region)`:** `0.11359 ± 0.00036`, $\chi^2 = 1037.76/848 (1.224)$ (`2->4`: $\Delta\chi^2 = 5.10$, 2 dof, $p = 0.078$).
  - **`CTy3_6NP (obs × region)`:** `0.11355 ± 0.00036`, $\chi^2 = 1034.10/846 (1.222)$ (`3->6`: $\Delta\chi^2 = 5.42$, 3 dof, $p = 0.144$).
- **Covariance models (`1->2` $\Delta\chi^2$, `2->3` $\Delta\chi^2$):**
  - `block_MO`: `0.11686 -> 0.11383` (`233.70`, `3.35`)
  - `exp_obs_MO`: `0.11664 -> 0.11363` (`258.96`, `6.75`)
  - `global_MO`: `0.11561 -> 0.11475` (`392.29`, `2.44`)
  - `diag`: `0.11965 -> 0.11559` (`178.89`, `1.51`)
  - `stat_only`: `0.12048 -> 0.11368` (`2833.72`, `38.96`)
- **Energy & experiment subsets (`1-NP -> 2-NP`):**
  - `Z_pole (n=125)`: `0.11583 (3.488) -> 0.11384 (2.114)` (`a0=[0.720, 0.049]`)
  - `Q >= M_Z (n=724)`: `0.11567 (1.544) -> 0.11373 (1.274)` (`a0=[0.721, 0.042]`)
  - `Q < M_Z (n=129)`: `0.12226 (0.802) -> 0.11967 (0.796)` (`a0=[0.530, 0.365]`)
  - `ALEPH_only (n=176)`: `0.11525 (2.150) -> 0.11257 (1.403)` (`a0=[0.722, -0.040]`)
  - `excl_L3_206 (n=833)`: `0.11687 -> 0.11381` (negligible effect `< 0.00002`)
  - `excl_JO35_y3 (n=848)`: `0.11665 -> 0.11381` (negligible effect `< 0.00002`)
- **Diagnostic `dyn_edge` (endpoint $\mu_R(v)$):** `1-NP: 0.11374 (2.312)`, `2-NP: 0.11227 (1.396)`.
- **Numerical convergence:**
  - `pchip` vs natural `cubic`: `1-NP 0.11686 vs 0.11712`, `2-NP 0.11383 vs 0.11423`, `3-NP 0.11376 vs 0.11418`.
  - `3-loop` vs `4-loop` $\alpha_s$ running: shift `-0.00002` across all three fits.
  - **Weinzierl NNLO MC-table error propagation:** 40-rep (`fit_results.json`): `1-NP std = 0.001138`, `2-NP std = 0.000522`, `3-NP std = 0.000843`. 30-rep per-observable breakdown (`audit_addenda.json`): `C: 0.000769 / 0.000443`, `T: 0.000157 / 0.000196`, `y_3: 0.000408 / 0.000183`, `ALL: 0.001069 / 0.000444`. **`2-NP` cuts MC-table sensitivity by >2×** compared to the tensioned `1-NP` fit.

---

## 6. Weakest Step, Scope & Limitations

1. **Weakest step — degenerate interpretation of the low-$\mu_R$ collapse of $\alpha_0^{y_3}$:** We prove definitively that at $\mu_R \lesssim Q/4$ (including $\mu_0 = \langle k_t\rangle(v)$), a single $\alpha_0$ fails overwhelmingly ($\Delta\chi^2 = 233.7$), and that $\alpha_0^{y_3} - \alpha_0^{CT}$ crosses zero at $x_R^* \approx 0.34$. However, without matched $\text{NNLL/N}^3\text{LL}$ resummation for all three observables (especially $y_3$ at $\mu_0 \sim 5\text{--}10\,\text{GeV}$), we cannot separate genuine non-universality / non-additivity of $y_3$ hadronization (`2301.03607` Sec. 4.2) — or wide-angle soft-gluon corrections to the shift across phase space (Banfi & El-Menoufi 2025, `arXiv:2511.17708`) — from unresummed Sudakov logarithms. That `reg=hi`, `dyn 2.5–3.0μ_0`, and `fixed Q/4–Q/2` agree within $<2\sigma$ shows the unresummed small-$y_3$ region plays a major role.
2. **Hadron-mass scheme & omitted `JADE C`:** Fits use unmigrated HEPData **standard scheme** (matching $p$-scheme for $C, T$ individually in `2501.18173` Table 7) and omit `JADE C 35, 44 GeV`. We do not run Pythia8/Herwig event generation, so $E$- and $D$-scheme migrations and heavy-to-light quark-mass corrections ($\sim -0.0004$ in `2301.03607`) are not applied.
3. **Perturbative tables & correlations:** We use public Weinzierl (2009) NNLO tables (`0904.1077`) rather than higher-statistics private EERAD3/CoLoRFulNNLO grids (inducing `±0.00044–0.00052` MC error on `2-NP`, `±0.00107–0.00114` on `1-NP`). HEPData lacks experimental statistical bin-to-bin correlations $C_{ij}$.
4. **No world-average $\alpha_s(M_Z)$ claim:** Because $\alpha_s(M_Z)$ varies from `0.1138` (`dyn mu_0`, `2-NP`) to `0.1201` (`fixed Q/2`, `2-NP`), we make **no claim** of a new world-average $\alpha_s(M_Z)$ value; the deliverable is the controlled comparative test of universality classes, region splits, consistency, shifts, and error-budget behavior.

---

## 7. Files & Exact Offline Reproduction Command

All data files in `submission/PC-011666/data/` are self-contained (zero network access needed). **All scripts use `submission/PC-011666/...` relative paths and must be invoked from the repository root.**

- `code/parse_weinzierl.py` $\to$ `data/weinzierl_nnlo.json`
- `code/parse_hepdata.py` $\to$ `data/hepdata_cty3.json` (105 spectra / 1,682 bins)
- `code/compute_zeta_and_scale.py` (Numba dipole & recoil helpers)
- `code/compute_zeta_exact_slices.py` $\to$ `data/zeta_and_scale.json` (exact 1D-sliced + Voronoi/adaptive-$\eta$ $y_3$)
- `code/fit_cty3.py` $\to$ `data/fit_results.json`
- `code/make_plots_and_extras.py` $\to$ `data/crossing_scan.json`
- `code/compute_audit_addenda.py` $\to$ `data/audit_addenda.json`, `data/contour_grids_fine.json`, `fig_alpha0_scale_crossing.png`, `fig_contours_cty3.png`

Exact single-core offline reproduction command (from repository root):
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 bash -c '\
  python3 submission/PC-011666/code/compute_zeta_exact_slices.py && \
  python3 submission/PC-011666/code/fit_cty3.py && \
  python3 submission/PC-011666/code/make_plots_and_extras.py && \
  python3 submission/PC-011666/code/compute_audit_addenda.py'
```
*(Total runtime: ~14 min on 1 CPU core. Skip line 1 if reusing bundled `data/zeta_and_scale.json`.)*

---

## 8. References (all directly opened and read)

1. A. Badea, L. Buonocore, G. Vita (eds.) et al., *A Task Force on Strong Coupling Determinations from Event Shapes*, `arXiv:2609.03002`.
2. P. Nason and G. Zanderighi, *Fits of $\alpha_s$ from event-shapes in the three-jet region: extension to all energies*, `arXiv:2501.18173` (Tables 1, 2, 4, 5, 7, 8, 9).
3. P. Nason and G. Zanderighi, *Fits of $\alpha_s$ using power corrections in the three-jet region*, `arXiv:2301.03607` (Sec. 4–7, Fig. 1 `plotzeta.pdf`, Eqs. 4.3, 4.14, 5.3, 5.6, Table 2; cites `arXiv:1902.08158` Eq. (2.5) for Eq. (5.3)).
4. A. Banfi and B. K. El-Menoufi, *Characterising hadronisation across the phase space*, `arXiv:2511.17708` (abstract opened).
5. V. Mateu, I. W. Stewart, and J. Thaler, *Power Corrections to Event Shapes with Mass-Dependent Operators*, Phys. Rev. D **87**, 014025 (2013), `arXiv:1209.3781` (Eq. `classicg` and mass-scheme table).
6. S. Weinzierl, *Event shapes and jet rates in electron-positron annihilation at NNLO*, JHEP **06** (2009) 041, `arXiv:0904.1077` (`table_thrust`, `table_Cparameter_a/b`, `table_y23`, $A_{\text{tot}}, B_{\text{tot}}$).
7. HEPData INSPIRE records (verified directly against `code/parse_hepdata.py` — note `data/hepdata_cty3.json["source"]` lists 10 of the 11 IDs, omitting `ins334954` which is loaded in `parse_hepdata.py` lines 291–293): ALEPH (`ins636645`), DELPHI (`ins499183`, `ins522656`, `ins620250`), JADE (`ins447560`), JADE-OPAL (`ins513337`), L3 (`ins334954`, `ins652683`), OPAL (`ins669402`), SLD (`ins378545`), TOPAZ (`ins361661`).
