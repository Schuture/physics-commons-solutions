# Strictly Unitary Coupled-Channel $J^{PC}=2^{++}$ $K$-Matrix / Chew–Mandelstam Analysis of the 2026 CMS $315\;\mathrm{fb}^{-1}$ All-Charm Tetraquark Spectra ($J/\psi J/\psi + J/\psi\psi(2S)$)

**Problem ID:** `PC-000165` (*Internal structure of heavy-quark tetraquark and pentaquark candidates*)  
**Sharp Scope:** First strictly unitary, analytic coupled-channel $J^{PC}=2^{++}$ ($^5S_2$, $L=0$) $K$-matrix / Chew–Mandelstam / $P$-vector pole-necessity, Riemann-sheet pole-counting, and Weinberg compositeness analysis of the February 2026 CMS $315\;\mathrm{fb}^{-1}$ Run 2+3 coupled $J/\psi J/\psi$ ($36{,}594$ candidates in $6.175\text{–}9.000\;\mathrm{GeV}$) and $J/\psi\psi(2S)$ ($380$ candidates in $6.760\text{–}9.000\;\mathrm{GeV}$) spectra (`CMS-BPH-24-003`, `arXiv:2602.02252v1`), building on CMS's Nature 2025 $J^{PC}=2^{++}$ determination (`arXiv:2506.07944v2`). Hidden-charm pentaquarks ($P_c$), $Z_c$, $X(3872)$, and $T_{cc}^+$ lie outside this sharply scoped analysis.

---

## Executive Summary & Main Quantitative Findings

1. **Verified Vector-PDF Data Extraction & CMS Pull-Panel Calibration (`extract_cms_data.py`):**
   - Exact integer bin counts and individual CMS background curves (`NRSPS`, `DPS`, `Combinatorial`, `Feed-down`, `BW0`) were extracted from the raw vector streams of `Figure_003.pdf`, `Figure_004.pdf`, `FigureS_001-a.pdf`, and `FigureS_002-a.pdf` in `src_2602.02252.tar.gz`, with **0 integer mismatches** across all $113$ $J/\psi J/\psi$ bins ($\max|\text{float}-\text{int}| = 0.0012$) and all $56$ $J/\psi\psi(2S)$ bins ($\max|\text{float}-\text{int}| = 0.0000$).
   - **Mandatory pull-panel calibration passed:** Reconstructed CMS pulls $(N - F)/\sqrt{N}$ match CMS's vector pull markers to **`0.0292 sigma` RMS** across $J/\psi J/\psi$ ($0.0234\sigma$ for $<7.8\;\mathrm{GeV}$) and **`0.00003 sigma` RMS** (max $|\Delta| = 0.00009\sigma$) across $J/\psi\psi(2S)$, reproducing CMS's published $\chi^2/n_{\text{bin}} = 52/65$ ($52.42/65$ Neyman, $51.84/65$ Baker–Cousins deviance, $51.65/65$ Pearson on bin-averaged curve; $51.55/64$ from CMS pull markers) and $57/56$ ($57.29/56$ Baker–Cousins deviance).

2. **Decisive Falsification of Pure Threshold-Cusp / Non-Resonant Contact Rescattering (`H0`):**
   - Across **all four channel bases** (`2ch`, primary `3ch_psi3770`, alt `3ch_chic2`, and `4ch`), a strictly unitary, causal coupled-channel $K$-matrix with **0 bare poles** (`H0_const` constant contact or `H0_lin` constant+linear contact $K$ + linear $P$) **decisively fails** to reproduce CMS Run 2+3's $9.7\sigma$ ($6.75\;\mathrm{GeV}$) and $6.5\sigma$ ($7.15\;\mathrm{GeV}$) dips simultaneously in $J/\psi J/\psi$ and $J/\psi\psi(2S)$:
     - **2-ch (`H0_lin` vs `H3_nocontact`):** $D = 279.45 \to 158.15$ ($\Delta D = 121.30$ for $\Delta k = 4$, Wilks $10.39\sigma$, $\Delta\mathrm{BIC} = -100.8$; $J/\psi J/\psi<7.8\;\mathrm{GeV}$ Pearson $\chi^2/65 = 146.69 \to 55.33$).
     - **Primary 3-ch $+J/\psi\psi(3770)$ (`H0_lin` vs `H3_nocontact` at identical parameter count $k = 23$):** $D = 204.44 \to 149.32$ (**$\Delta D = 55.12$ at $\Delta k = 0$, $\Delta\mathrm{AIC} = \Delta\mathrm{BIC} = -55.1$**; $\chi^2_{<7.8}/65 = 98.04 \to 48.74$, beating CMS's non-unitary BW $52/65$ and $57/56$ with **no ad hoc `BW0`** and fewer parameters—$23$ vs CMS's $29$).
     - **Alt 3-ch $+\chi_{c2}\chi_{c2}$ (`H0_lin` vs `H3_nocontact`, both $k = 23$):** $D = 181.44 \to 145.66$ ($\Delta D = 35.78$, $\Delta\mathrm{BIC} = -35.8$, lowest AIC $= 191.7$, $D/\mathrm{dof} = 0.998$).
     - **4-ch $+\chi_{c2}\chi_{c2}+J/\psi\psi(3S)$ (`H0_lin` $k=33$ vs `H3_nocontact` $k=27$):** `H3_nocontact` beats `H0_lin` by $\Delta D = 17.01$ with **6 fewer parameters** ($\Delta\mathrm{BIC} = -47.8$).
   - Unconstrained `H0_lin` fits frequently attempt to generate **acausal complex physical-sheet poles** (filtered out via exact Cauchy winding number); every reported unitary model satisfies $\max \|S^\dagger S - I\|_F \le 2.1 \times 10^{-14}$ and physical-sheet UHP winding number $= 0.000000$.

3. **Resolution of the $X(6200)$ Near-Threshold Controversy via CMS Feed-Down Sensitivity (`H3` vs `H4`):**
   - **With CMS's Run 2+3 $X(6900)\to J/\psi\psi(2S)$ feed-down template included (`nominal`, $c_{\mathrm{FD}}=1$) or floating freely (`float_bkg`, no prior on $c_{\mathrm{FD}}$):**
     - Adding a 4th bare pole (`H3 -> H4`) is **rejected by BIC** across every basis: `2ch` $\Delta D = 11.20$ ($\Delta\mathrm{BIC}=+9.3$, $2.25\sigma$), `3ch_psi3770` $\Delta D = 9.59$ ($\Delta\mathrm{BIC}=+16.1$, $1.71\sigma$; with contact: $\Delta D = 5.15$, $\Delta\mathrm{BIC}=+20.5$, $0.84\sigma$), `3ch_chic2` $\Delta D = 3.12$ ($\Delta\mathrm{BIC}=+22.5$).
     - Floating $c_{\mathrm{FD}}$ freely independently recovers CMS's PYTHIA feed-down yield: **$c_{\mathrm{FD}} = 0.987$** (`3ch_psi3770 H3`, $\Delta D = 0.01$ vs nominal) and **$1.185$** (`2ch H3`) / **$0.953$** (`2ch H4`).
     - The $J/\psi J/\psi$ scattering length stays weakly attractive: **$a_0 = -0.157 \pm 0.016\;\mathrm{fm}$** (`2ch`), **$-0.139 \pm 0.028\;\mathrm{fm}$** (`3ch_psi3770`), **$-0.092^{+0.014}_{-0.024}\;\mathrm{fm}$** (`3ch_chic2`), **$-0.099\;\mathrm{fm}$** (`4ch`), with **zero physical-sheet bound states** and no required $X(6200)$ pole.
   - **When CMS's feed-down template is omitted (`no_feeddown`, $c_{\mathrm{FD}} = 0$, replicating Run 2 fits prior to `2602.02252`):**
     - `H3` fails dramatically ($D = 194.23$ in `2ch`, $179.24$ in `3ch_psi3770`), and a 4th bare pole (`H4`) becomes statistically demanded at **$\Delta D = 40.72$ ($5.54\sigma$, $\Delta\mathrm{BIC} = -20.2$) in `2ch`** (producing a subthreshold physical-sheet bound pole at **$M_p = 6072.3\;\mathrm{MeV}$**, bootstrap $6071^{+50}_{-56}\;\mathrm{MeV}$) and **$\Delta D = 29.93$ ($4.32\sigma$, $\Delta\mathrm{BIC} = -4.3$) in `3ch_psi3770`** (driving $a_0$ fivefold larger to **$-0.499\;\mathrm{fm}$**, $\bar X_A = 0.664$). Thus, evidence for $X(6200)$ in CMS Run 2+3 is **strictly conditional on feed-down subtraction**.

4. **Internal-Structure Verdict (Riemann-Sheet Pole Counting, Residues & Weinberg Compositeness, 250-Replica Parametric Bootstrap):**
   - **$X(7100)$ — Unambiguously Compact Tetraquark Pole:** Across all 4 channel bases, both loop functions (`CM` and $-i\rho$), and all background/resolution variations, $X(7100)$ appears at **$M_p = 7180\text{–}7198\;\mathrm{MeV}$** ($+7\text{ to }+25\;\mathrm{MeV}$ above CMS's BW $7173\;\mathrm{MeV}$), **$\Gamma_p = 35\text{–}64\;\mathrm{MeV}$** (narrower than CMS's BW $73\;\mathrm{MeV}$), with a **tight Morgan–Pennington shadow-pole pair** separated by only **$1.5\text{–}7.8\;\mathrm{MeV}$** across open thresholds and Guo–Oller elementary weight **$\tilde Z = 0.88\text{–}0.98$** (`2ch`: $0.981 \pm 0.008$; `3ch_psi3770`: $0.971 \pm 0.014$; `3ch_chic2`: $0.902 \pm 0.030$).
   - **$X(6900)$ — Compact CDD Core with Significant Coupled-Channel ($J/\psi\psi(2S)$ / Threshold) Molecular Dressing:** In every model, $X(6900)$ forms a clear **Morgan–Pennington pole pair** on adjacent Riemann sheets (separation $12\text{–}50\;\mathrm{MeV}$), ruling out a pure single-pole threshold cusp or decoupled molecule. However, its pole mass and compositeness exhibit notable channel-basis sensitivity due to proximity to the $J/\psi\psi(2S)$ ($6783\;\mathrm{MeV}$) and $J/\psi\psi(3770)$ ($6871\;\mathrm{MeV}$) thresholds:
     - `2ch`: $M_p = 6858^{+13}_{-14}\;\mathrm{MeV}$, $\Gamma_p = 159^{+24}_{-26}\;\mathrm{MeV}$ on `(--)` (shadow `(-+)`: $6824^{+11}_{-9}\;\mathrm{MeV}$, $\Gamma = 101^{+23}_{-25}\;\mathrm{MeV}$), $\tilde Z = 0.876$ ($\pm 0.028$).
     - Primary `3ch_psi3770`: $M_p = 6843^{+27}_{-33}\;\mathrm{MeV}$, $\Gamma_p = 207^{+62}_{-48}\;\mathrm{MeV}$ on `(--+)` (shadow `(-++)`: $6843^{+21}_{-20}\;\mathrm{MeV}$, $\Gamma = 157^{+53}_{-56}\;\mathrm{MeV}$; `(---)` partner $6910 - i149\;\mathrm{MeV}$), $\tilde Z = 0.615$ ($\pm 0.123$), $\tilde X_{J/\psi\psi(3770)} = 0.233$.
     - Lowest-AIC `3ch_chic2` & `4ch`: strong $J/\psi\psi(2S)$/$2\chi_{c2}$ coupling pulls the primary `(--+)`/`(--++)` pole downward to **$M_p = 6772^{+25}_{-39}\;\mathrm{MeV}$** (`3ch_chic2`, $\Gamma = 173^{+49}_{-42}\;\mathrm{MeV}$) and **$6794\;\mathrm{MeV}$** (`4ch`, $\Gamma = 187\;\mathrm{MeV}$)—$-53\text{ to }-75\;\mathrm{MeV}$ below CMS's BW $6847\;\mathrm{MeV}$—with a **~50/50 compact–molecular admixture** ($\tilde Z = 0.46\text{–}0.47$, $\tilde X_{J/\psi\psi(2S)} = 0.35\text{–}0.41$) and a symmetric shadow pole on `(+-+)` at $6759\;\mathrm{MeV}$.
   - **$X(6600)$ — Broad Compact-Dominated Pole:** Physical-adjacent `(-+...)` pole at **$M_p = 6520^{+43}_{-34}\;\mathrm{MeV}$** (`2ch`, $\Gamma = 583^{+71}_{-67}\;\mathrm{MeV}$, $\tilde Z = 0.625$), **$6621^{+127}_{-83}\;\mathrm{MeV}$** (`3ch_psi3770`, $\Gamma = 652^{+139}_{-121}\;\mathrm{MeV}$, $\tilde Z = 0.575$), **$6622^{+56}_{-50}\;\mathrm{MeV}$** (`3ch_chic2`, $\Gamma = 487^{+92}_{-81}\;\mathrm{MeV}$, $\tilde Z = 0.787$), and **$6630\;\mathrm{MeV}$** (`4ch`, $\Gamma = 486\;\mathrm{MeV}$, $\tilde Z = 0.751$)—systematically broader than CMS's BW ($446\;\mathrm{MeV}$).

5. **Radial Regge Trajectory & Width-Ratio Survival Under Unitarization:**
   - **Monotonic exponential width decrease survives robustly across all 4 channel bases:** exponential step ratio $\Gamma_{n+1}/\Gamma_n = 0.330^{+0.054}_{-0.046}$ (`2ch`), $0.260^{+0.071}_{-0.068}$ (`3ch_psi3770`), $0.293^{+0.056}_{-0.047}$ (`3ch_chic2`), and $0.268$ (`4ch`), consistent with or slightly steeper than CMS's non-unitary BW ratio ($0.37 \pm 0.07$; unweighted log-fit $0.405$).
   - **Radial Regge linearity ($M_n^2 = a n + b$) is channel-basis dependent:** In `2ch`, unitarization makes linearity **nearly exact** ($\Delta M_{23}^2 = 4.522$ vs $\Delta M_{34}^2 = 4.521\;\mathrm{GeV}^2$, nonlinearity $-0.20^{+0.59}_{-0.58}\;\mathrm{GeV}^2$, max $|\Delta M| = 0.0\;\mathrm{MeV}$ at MLE). In contrast, in `3ch_psi3770`, `3ch_chic2`, and `4ch`, coupled-channel threshold dressing pulls $X(6900)$ downward relative to the $X(6600)$–$X(7100)$ chord, inducing positive curvature $\Delta M_{34}^2 - \Delta M_{23}^2 = +1.92\;\mathrm{GeV}^2$ (`3ch_psi3770`, bootstrap $+1.54^{+1.85}_{-1.06}\;\mathrm{GeV}^2$), $+3.94\;\mathrm{GeV}^2$ (`3ch_chic2`, bootstrap $+3.77^{+1.37}_{-1.30}\;\mathrm{GeV}^2$, $95\%$ CL $[+1.50, +7.21]\;\mathrm{GeV}^2$, $\max|\Delta M| = 96\;\mathrm{MeV}$), and $+3.42\;\mathrm{GeV}^2$ (`4ch`). Thus, the apparent precision of CMS's BW Regge linearity ($\max|\Delta M| = 28\;\mathrm{MeV}$) is sensitive to $J/\psi\psi(2S)$/$2\chi_{c2}$ coupled-channel pole shifts.

---

## 1. Exact Reproduction & Deliverables

All data extraction, unitarity/causality tests, multi-start nested optimization, channel-basis & systematic scans, grid convergence, 250-replica parametric bootstraps, and figure generation execute from a single deterministic offline command on **1 CPU core**:

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 \
  python3 submission/PC-000165/run_analysis.py
```

- **Self-contained fallback:** If `.tmp/triage/PC-000165/src_2602.02252.tar.gz` is present, Step 1 re-extracts all vector PDFs directly from the tarball and overwrites `submission/PC-000165/data/`; in an isolated copy of `submission/PC-000165/` without `.tmp/`, `run_analysis.py` automatically loads the verified CSVs and calibration JSON from `submission/PC-000165/data/` and reproduces every downstream result bit-for-bit.
- **Verified runtime & hygiene:** `1962.8 s` (~32.7 min on 1 CPU core, exit code `0`, zero warnings; Steps 1–5 complete in ~17 min, Step 6 runs 950 total parametric bootstrap replicas in ~15.5 min).

### File Index
- Extraction & calibration: [extract_cms_data.py](file://extract_cms_data.py)
- Unitary $K$-matrix / Chew–Mandelstam engine (exact adjoint gradients, all-sheet pole finder, Weinberg sum rule): [unitary_kmatrix.py](file://unitary_kmatrix.py)
- Multi-start nested optimizer & S-matrix audit module: [fit_engine.py](file://fit_engine.py)
- Master one-command pipeline: [run_analysis.py](file://run_analysis.py)
- Verified extracted datasets & calibration report: [cms_run23_jpsi_jpsi.csv](file://data/cms_run23_jpsi_jpsi.csv), [cms_run23_jpsi_psi2s.csv](file://data/cms_run23_jpsi_psi2s.csv), [extraction_calibration.json](file://data/extraction_calibration.json)
- Complete machine-readable results: [results_summary.json](file://results_summary.json)
- Figures: [fig1_spectra_and_pulls.png](file://figures/fig1_spectra_and_pulls.png), [fig2_model_selection_and_feeddown.png](file://figures/fig2_model_selection_and_feeddown.png), [fig3_riemann_poles_and_bootstrap.png](file://figures/fig3_riemann_poles_and_bootstrap.png), [fig4_regge_and_widths.png](file://figures/fig4_regge_and_widths.png)

---

## 2. Vector-PDF Data Extraction & CMS Pull-Panel Calibration

CMS `arXiv:2602.02252v1` provides `Figure_003.pdf` ($J/\psi J/\psi$, $[6.175, 9.000]\;\mathrm{GeV}$, $25\;\mathrm{MeV}$ bins, $113$ bins), `Figure_004.pdf` ($J/\psi\psi(2S)$, $[6.760, 9.000]\;\mathrm{GeV}$, $40\;\mathrm{MeV}$ bins, $56$ bins), and supplementary figures `FigureS_001-a.pdf` / `FigureS_002-a.pdf` displaying every individual background component (`NRSPS`, `DPS`, `Combinatorial`, `Feed-down`, `BW0`) as distinct color/dash vector polylines. Because HEPData (`doi:10.17182/hepdata.167853`) is Cloudflare-gated, we parse exact vector tick-mark coordinates, marker centers, pull markers, and polylines directly via `pymupdf` (`extract_cms_data.py`), cross-checking every bin between main and supplementary PDFs.

### Table 1: Data Extraction Integrity & Mandatory Pull-Panel Calibration

| Dataset | Bins / Range | Total Events | Max $\|\text{float}-\text{int}\|$ (Main / Supp) | Main vs Supp Int Diff | Pull RMS vs CMS Markers (Formula) | Reproduced $\chi^2/n_{\text{bin}}$ vs CMS Published |
|---|---|---:|---:|---:|---|---|
| **$J/\psi J/\psi$** (`Fig. 3` & `Fig. S1a`) | $113$ bins, $25\;\mathrm{MeV}$, $[6.175, 9.000]\;\mathrm{GeV}$ | $36{,}594$ | $0.0012$ / $0.0011$ | **$0 / 113$** | **`0.0292 sigma`** (`bin_center`, $(N-F)/\sqrt{N}$, 112 markers); `0.0234 sigma` ($<7.8\;\mathrm{GeV}$) | **$<7.8\;\mathrm{GeV}$ (65 bins):** `52.42/65` Neyman, `51.84/65` Deviance, `51.65/65` Pearson (`bin_avg`); `51.55/64` CMS pulls — **matches CMS `52/65`** |
| **$J/\psi\psi(2S)$** (`Fig. 4` & `Fig. S2a`) | $56$ bins, $40\;\mathrm{MeV}$, $[6.760, 9.000]\;\mathrm{GeV}$ | $380$ | $0.0000$ / $0.0000$ | **$0 / 56$** | **`0.00003 sigma`** (`bin_center`, $(N-F)/\sqrt{N}$, max $|\Delta|=0.00009\sigma$, 55 nonzero + 1 zero bin) | **$<9.0\;\mathrm{GeV}$ (56 bins):** **`57.29/56`** Deviance, `55.51/56` Pearson, `53.87/55` Neyman (`bin_center`) — **matches CMS `57/56`** |

**Curve-closure & background integrals verified:**
- **$J/\psi J/\psi$ ($6.175\text{–}9.000\;\mathrm{GeV}$):** $\max|\text{Full} - (\text{Bkg}+\text{Interfering }X)| = 0.93$ events (out of $574$ peak). Exact component sums (bin-averaged): `NRSPS` $= 16{,}665.5$, `Combinatorial` $= 10{,}065.4$, `Interfering Xs` $= 6{,}704.2$, `DPS` $= 2{,}030.4$, `Feed-down` $= 960.1$ (peaking sharply at $139.8$ events/bin at $m = 6.2375\;\mathrm{GeV}$ directly from $\text{Bkg} - (\text{NRSPS}+\text{DPS}+\text{Comb}+\text{BW}_0)$), and CMS's ad hoc `BW0` $= 167.3$ (peaking at $52.4$ events/bin at $m = 6.2875\;\mathrm{GeV}$). Bin 0 ($[6.175, 6.200]\;\mathrm{GeV}$, $N=30$) straddles the $2m_{J/\psi} = 6.1938\;\mathrm{GeV}$ threshold, giving `cms_full_model_avg[0] = 32.97` vs bin-center `0.28` (explaining why Bin 0's bin-center pull is off-scale and omitted from CMS's pull panel).
- **$J/\psi\psi(2S)$ ($6.760\text{–}9.000\;\mathrm{GeV}$):** $\max|\text{Full} - (\text{Bkg}+\text{Interfering }X)| = 0.021$, $\max|\text{Bkg} - (\text{NRSPS}+\text{DPS}+\text{Comb})| = 0.0028$. Component sums: `NRSPS` $= 171.0$, `Interfering Xs` $= 108.2$, `Combinatorial` $= 89.3$, `DPS` $= 1.2$. Bin 28 ($m=7.90\;\mathrm{GeV}$) has $N=0$ (where ROOT's `Sumw2` pull panel places the marker at $0.00000$), motivating exact Poisson deviance rather than Gaussian $\chi^2$.

---

## 3. Strictly Unitary Coupled-Channel Formalism & Exact S-Matrix Diagnostics

### 3.1 Channel Bases & Thresholds ($J^{PC}=2^{++}$, $^5S_2$, $L=0$)
Using PDG 2024 masses ($m_{J/\psi}=3.096900$, $m_{\psi(2S)}=3.686109$, $m_{\psi(3770)}=3.773700$, $m_{\chi_{c2}}=3.556170$, $m_{\psi(3S)}=4.039000\;\mathrm{GeV}$), all four nested bases couple to $2^{++}$ in $S$-wave ($L=0$, $S=2$):
1. **`2ch`**: $\{J/\psi J/\psi\;(6193.8\;\mathrm{MeV}),\; J/\psi\psi(2S)\;(6783.0\;\mathrm{MeV})\}$
2. **`3ch_psi3770` (primary)**: `2ch` $+ J/\psi\psi(3770)\;(6870.6\;\mathrm{MeV})$
3. **`3ch_chic2` (alt 3-ch)**: `2ch` $+ \chi_{c2}\chi_{c2}\;(7112.3\;\mathrm{MeV})$
4. **`4ch` (beyond primary)**: `2ch` $+ \chi_{c2}\chi_{c2}\;(7112.3\;\mathrm{MeV}) + J/\psi\psi(3S)\;(7135.9\;\mathrm{MeV})$

### 3.2 Exact Analytic Chew–Mandelstam Loop & Singularity-Free Block Solver
With $\rho_a^{\mathrm{phys}}(s) = i\sqrt{s_{+a}-s}\sqrt{s-s_{-a}}/s$ ($s_{\pm a} = (m_{a1}\pm m_{a2})^2$, branch cut on $[s_{+a},\infty)$ so $\rho_a^{\mathrm{phys}}(x+i0^+) = +\rho_a(x) > 0$ for $x > s_{+a}$), the once-subtracted Chew–Mandelstam dispersive loop function $\Sigma_a^{(I)}(s) = \frac{s-s_{+a}}{\pi}\int_{s_{+a}}^\infty \frac{\rho_a(s')}{(s'-s_{+a})(s'-s-i0^+)}\,ds'$ has exact closed form (verified against `scipy.integrate.quad` to $\le 1.5\times 10^{-12}$ across $\mathbb{C}$ for equal and unequal masses, with zero $s=0$ singularity):
$$\Sigma_a^{(I)}(s) = \frac{\rho_a^{\mathrm{phys}}(s)}{\pi}\ln\!\left(\frac{i\sqrt{s_{+a}-s}-\sqrt{s-s_{-a}}}{i\sqrt{s_{+a}-s}+\sqrt{s-s_{-a}}}\right) - \frac{m_{a1}^2 - m_{a2}^2}{\pi}\ln\!\left(\frac{m_{a1}}{m_{a2}}\right)\left(\frac{1}{s}-\frac{1}{s_{+a}}\right).$$
Exact continuation to Riemann sheet $\eta = (\eta_1,\dots,\eta_{N_c}) \in \{0,1\}^{N_c}$ (`+` for $\eta_a=0$, `-` for $\eta_a=1$) is $\Sigma_a^{(\eta)}(s) = \Sigma_a^{(I)}(s) - 2i\eta_a\,\rho_a^{\mathrm{phys}}(s)$. For the `-i*rho` systematic check, $\Sigma_a^{(\eta)}(s) = (1 - 2\eta_a)\,i\rho_a^{\mathrm{phys}}(s)$.

For real symmetric $K_{ab}(s) = \sum_{\alpha=1}^{N_p}\frac{g_{\alpha a}g_{\alpha b}}{m_\alpha^2 - s} + B_{ab}(s)$ and $P_a(s) = \sum_{\alpha=1}^{N_p}\frac{\beta_\alpha g_{\alpha a}}{m_\alpha^2 - s} + D_a(s)$ (with polynomials $B(s), D(s)$ in $\hat s = (s-s_0)/s_0$, $s_0 = 6.8^2\;\mathrm{GeV}^2$), we eliminate all $0/0$ cancellations at $s = m_\alpha^2$ via the exact $(N_c + N_p)\times(N_c + N_p)$ Schur block operator:
$$\mathcal{A}^{(\eta)}(s) = \begin{pmatrix} I - B(s)\Sigma^{(\eta)}(s) & -G \\ -G^T \Sigma^{(\eta)}(s) & \mathrm{diag}(m_\alpha^2 - s) \end{pmatrix}, \qquad \mathcal{A}\begin{pmatrix} F \\ x \end{pmatrix} = \begin{pmatrix} D \\ \beta \end{pmatrix}, \qquad \mathcal{A}\begin{pmatrix} T \\ Y \end{pmatrix} = \begin{pmatrix} B \\ G^T \end{pmatrix},$$
which matches $[I-K\Sigma]^{-1}P$ and $[K^{-1}-\Sigma]^{-1}$ to $1.4\times 10^{-15}$, stays analytic at $s=m_\alpha^2$, guarantees $S^\dagger S = I$ ($S_{ab} = \delta_{ab} + 2i\sqrt{\rho_a}T_{ab}\sqrt{\rho_b}$ on open channels), and yields exact pole equations $\det\mathcal{A}^{(\eta)}(s_p)=0$. By Herglotz–Nevanlinna positivity ($\operatorname{Im}\Sigma^{(I)}(s) \succ 0$ and $\operatorname{Im} K(s) \succeq 0$ for $\operatorname{Im} s > 0$ when $k_O \le 0$), complex physical-sheet poles in $\mathbb{C}\setminus\mathbb{R}$ are mathematically forbidden for constant-or-zero contact $K$; for $k_O \ge 1$ (`H0_lin`), causality is explicitly enforced via the Cauchy argument principle winding number on the UHP box $\mathrm{Re}\sqrt{s}\in[5.5,8.5]\;\mathrm{GeV}$, $\mathrm{Im}\sqrt{s}\in[0.003,1.2]\;\mathrm{GeV}$ (and real-axis bound states are scanned on $[5.5, 6.1937]\;\mathrm{GeV}$).

### 3.3 Coherent $2^{++}$ NRSPS Interference, Detector Smearing, and Likelihood
Using the smooth phase-space-weighted CMS NRSPS densities $N_{\mathrm{NRSPS}}^{(a)}(M)$ ($a=1,2$) as the parton-luminosity $\times$ acceptance envelope, the coherent $2^{++}$ differential rates are
$$\frac{dN_{\mathrm{coh}}^{(1)}}{dM} = N_{\mathrm{NRSPS}}^{(1)}(M)\,e^{-\delta\lambda_1(M-M_{\mathrm{th},1})}\,|F_1(M^2)|^2, \qquad \frac{dN_{\mathrm{coh}}^{(2)}}{dM} = r_{21}\,N_{\mathrm{NRSPS}}^{(2)}(M)\,e^{-\delta\lambda_2(M-M_{\mathrm{th},2})}\,|F_2(M^2)|^2,$$
convolved with CMS's $M$-dependent Gaussian mass resolution ($\sigma_m/M$ linear from $0.15\%$ at $6.5\;\mathrm{GeV}$ to $0.30\%$ at $7.3\;\mathrm{GeV}$, `2602.02252` Sec. 2.1.1) and analytically bin-integrated via exact `erf` weights on a $5\;\mathrm{MeV}$ grid (grid convergence verified down to $1.25\;\mathrm{MeV}$). Incoherent backgrounds ($c_{\mathrm{NRSPS,inc}}^{(a)}\ge 0$ for non-$2^{++}$ partial waves, plus CMS's exact `DPS`, `Comb`, and `Feed-down` templates—with **no ad hoc `BW0`**!) are added incoherently, with $\delta\lambda_{1,2} \in [-0.30, +0.30]\;\mathrm{GeV}^{-1}$ preserving monotonically falling parton luminosity. Parameters are estimated by minimizing the exact Baker–Cousins binned Poisson deviance $D = -2\ln(\mathcal{L}/\mathcal{L}_{\mathrm{sat}})$ across all $169$ bins ($113$ $J/\psi J/\psi$ + $56$ $J/\psi\psi(2S)$) using exact reverse-mode adjoint gradients in Numba (`FastObjective.val_and_grad`, verified against central finite differences to median relative error $5.4\times 10^{-8}$).

### 3.4 Exact Singularity-Free Residues, ERE, and Weinberg Compositeness Sum Rule
At every pole $\sqrt{s_p} = M_p - i\Gamma_p/2$ on sheet $\eta$, complex residues $R_{ab} = -\frac{1}{2\pi i}\oint_{|s-s_p|=10^{-4}} T_{ab}^{(\eta)}(s)\,ds = g_a g_b$ are verified rank-1 (SVD $\sigma_2/\sigma_1 \le 3\times 10^{-16}$). From the symmetric block operator $L(s) = \begin{pmatrix} \Sigma^{-1}-B(s) & -G \\ -G^T & M_D(s) \end{pmatrix}$, exact generalized complex Weinberg compositeness holds **without inverting $K(s)$** (valid even for rank-deficient $N_c > N_p$ such as `4ch H3_nocontact`!):
$$X_a = +g_a^2 \left.\frac{\partial \Sigma_a^{(\eta)}}{\partial s}\right|_{s_p}, \qquad Z = \sum_{\alpha=1}^{N_p} \left(\frac{(G^T \Sigma^{(\eta)}(s_p) g)_\alpha}{m_\alpha^2 - s_p}\right)^2 + (\Sigma g)^T B'(s_p)(\Sigma g), \qquad \sum_{a=1}^{N_c} X_a + Z \equiv 1,$$
verified to $\le 1.2\times 10^{-9}$ on every reported pole. Alongside complex $(X_a, Z)$, we report the Guo–Oller probabilistic real weights $\tilde X_a = |X_a|/(\sum_b |X_b| + |Z|)$, $\tilde Z = |Z|/(\sum_b |X_b| + |Z|)$, and at $J/\psi J/\psi$ and $J/\psi\psi(2S)$ thresholds the exact $S$-wave effective-range parameters $1/f_{aa}(k) + ik = -1/a_0 + \frac{1}{2}r_0 k^2 + \mathcal{O}(k^4)$ ($f_{aa} = \frac{2}{\sqrt{s}}T_{aa}$, convention $a_0 < 0$ for attractive unbound/virtual scattering, $a_0 > 0$ for bound state) and Matuschek–Baru–Guo–Hanhart measure $\bar X_A = (1 + |2r_0/a_0|)^{-1/2}$.

---

## 4. Nested Pole-Hypothesis Tests & Feed-Down Sensitivity (`H0`–`H4`)

### Table 2: Simultaneous Fit Quality Across All Nested Pole Hypotheses, Channel Bases, and Systematics ($n_{\text{bins}} = 169$)

| Model (`basis` / poles / contact / loop / bkg) | $k$ | dof | Total $D$ | $D/\mathrm{dof}$ | $J/\psi J/\psi < 7.8$ ($\chi^2/65$) | $J/\psi\psi(2S)$ ($D/56$) | AIC | BIC | $\max\|S^\dagger S - I\|_F$ | UHP Wind. / Bound |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| **2-ch Nested Ladder (CM, nominal)** | | | | | | | | | | |
| `2ch_H0_const` (0 poles, const $K$) | 10 | 159 | 432.71 | 2.721 | 309.90 / 65 | 67.54 / 56 | 452.7 | 484.0 | $2.7\times 10^{-15}$ | $0.0$ / none |
| `2ch_H0_lin` (0 poles, lin $K,P$) | 15 | 154 | 279.45 | 1.815 | 146.69 / 65 | 72.18 / 56 | 309.4 | 356.4 | $2.0\times 10^{-15}$ | $0.0$ / $6.019\;\mathrm{GeV}$ |
| `2ch_H1_nocontact` (1 pole) | 11 | 158 | 344.32 | 2.179 | 160.59 / 65 | 129.66 / 56 | 366.3 | 400.7 | — | — |
| `2ch_H2_nocontact` (2 poles) | 15 | 154 | 216.84 | 1.408 | 90.96 / 65 | 75.84 / 56 | 246.8 | 293.8 | — | — |
| **`2ch_H3_nocontact` (3 poles, lowest BIC)** | 19 | 150 | **158.15** | 1.054 | 55.33 / 65 | 50.25 / 56 | 196.1 | **255.6** | $7.3\times 10^{-15}$ | $0.0$ / none |
| `2ch_H3_contact` (3 poles + const $K$) | 22 | 147 | 146.76 | 0.998 | 47.04 / 65 | 50.34 / 56 | 190.8 | 259.6 | $9.9\times 10^{-15}$ | $0.0$ / $6.006\;\mathrm{GeV}$ |
| `2ch_H4_nocontact` (4 poles) | 23 | 146 | 146.95 | 1.006 | 47.61 / 65 | 49.87 / 56 | 192.9 | 264.9 | $7.7\times 10^{-15}$ | $0.0$ / none |
| **Primary 3-ch $+J/\psi\psi(3770)$ Ladder (CM, nominal)** | | | | | | | | | | |
| `3ch_psi3770_H0_const` (0 poles, const $K$) | 14 | 155 | 229.33 | 1.480 | 110.71 / 65 | 66.20 / 56 | 257.3 | 301.1 | $3.6\times 10^{-15}$ | $0.0$ / none |
| `3ch_psi3770_H0_lin` (0 poles, lin $K,P$) | 23 | 146 | 204.44 | 1.400 | 98.04 / 65 | 56.98 / 56 | 250.4 | 322.4 | $3.4\times 10^{-15}$ | $0.0$ / none |
| `3ch_psi3770_H1_contact` (1 pole + const $K$) | 19 | 150 | 167.81 | 1.119 | 63.94 / 65 | 53.95 / 56 | 205.8 | 265.3 | — | — |
| `3ch_psi3770_H2_contact` (2 poles + const $K$) | 24 | 145 | 147.04 | 1.014 | 47.98 / 65 | 48.87 / 56 | 195.0 | 270.2 | — | — |
| **`3ch_psi3770_H3_nocontact` (primary 3-ch)** | 23 | 146 | **149.32** | 1.023 | **48.74 / 65** | **50.91 / 56** | 195.3 | 267.3 | $1.3\times 10^{-14}$ | $0.0$ / none |
| `3ch_psi3770_H3_contact` (3 poles + const $K$) | 29 | 140 | 140.34 | 1.002 | 45.04 / 65 | 45.88 / 56 | 198.3 | 289.1 | $1.7\times 10^{-14}$ | $0.0$ / $5.859\;\mathrm{GeV}$ |
| `3ch_psi3770_H4_nocontact` (4 poles) | 28 | 141 | 139.73 | 0.991 | 40.09 / 65 | 49.65 / 56 | 195.7 | 283.4 | $2.1\times 10^{-14}$ | $0.0$ / none |
| `3ch_psi3770_H4_contact` (4 poles + const $K$) | 34 | 135 | 135.20 | 1.001 | 39.16 / 65 | 46.67 / 56 | 203.2 | 309.6 | $1.9\times 10^{-14}$ | $0.0$ / none |
| **Channel-Basis & Loop-Function Convergence** | | | | | | | | | | |
| `3ch_chic2_H0_lin` (0 poles, lin $K,P$) | 23 | 146 | 181.44 | 1.243 | 75.42 / 65 | 56.77 / 56 | 227.4 | 299.4 | — | — |
| **`3ch_chic2_H3_nocontact` (lowest AIC)** | 23 | 146 | **145.66** | **0.998** | **46.36 / 65** | **49.57 / 56** | **191.7** | 263.6 | $1.3\times 10^{-14}$ | $0.0$ / none |
| `3ch_chic2_H4_nocontact` (4 poles) | 28 | 141 | 142.54 | 1.011 | 43.19 / 65 | 49.48 / 56 | 198.5 | 286.2 | $1.2\times 10^{-14}$ | $0.0$ / none |
| `4ch_H0_lin` (0 poles, lin $K,P$) | 33 | 136 | 160.59 | 1.181 | 59.43 / 65 | 51.40 / 56 | 226.6 | 329.9 | — | — |
| **`4ch_H3_nocontact` (beyond primary)** | 27 | 142 | **143.59** | 1.011 | **46.20 / 65** | **47.73 / 56** | 197.6 | 282.1 | $1.6\times 10^{-14}$ | $0.0$ / none |
| `2ch_irho_H3_nocontact` ($-i\rho$) | 19 | 150 | 158.44 | 1.056 | 55.42 / 65 | 50.32 / 56 | 196.4 | 255.9 | $7.5\times 10^{-15}$ | $0.0$ / none |
| `3ch_psi3770_irho_H3_nocontact` ($-i\rho$) | 23 | 146 | 149.55 | 1.024 | 49.70 / 65 | 49.88 / 56 | 195.5 | 267.5 | $1.4\times 10^{-14}$ | $0.0$ / none |
| **Feed-Down, Floating-Background & Resolution Checks** | | | | | | | | | | |
| `2ch_nofd_H3` ($c_{\mathrm{FD}}=0$) | 19 | 150 | 194.23 | 1.295 | 92.00 / 65 | 50.59 / 56 | 232.2 | 291.7 | $8.5\times 10^{-15}$ | $0.0$ / none |
| `2ch_nofd_H4` ($c_{\mathrm{FD}}=0$, +4th pole) | 23 | 146 | 153.51 | 1.051 | 53.37 / 65 | 49.87 / 56 | 199.5 | 271.5 | $1.5\times 10^{-14}$ | $0.0$ / **$6.072\;\mathrm{GeV}$** |
| `2ch_float_H3` (free $c_{\mathrm{FD}}=1.185$) | 23 | 146 | 156.18 | 1.070 | 54.40 / 65 | 49.84 / 56 | 202.2 | 274.2 | $9.7\times 10^{-15}$ | $0.0$ / none |
| `2ch_float_H4` (free $c_{\mathrm{FD}}=0.953$) | 27 | 142 | 146.10 | 1.029 | 47.35 / 65 | 49.32 / 56 | 200.1 | 284.6 | $1.0\times 10^{-14}$ | $0.0$ / none |
| `3ch_psi3770_nofd_H3` ($c_{\mathrm{FD}}=0$) | 23 | 146 | 179.24 | 1.228 | 78.31 / 65 | 49.97 / 56 | 225.2 | 297.2 | $1.1\times 10^{-14}$ | $0.0$ / none |
| `3ch_psi3770_nofd_H4` ($c_{\mathrm{FD}}=0$, +4th pole) | 28 | 141 | 149.32 | 1.059 | 48.87 / 65 | 49.90 / 56 | 205.3 | 293.0 | $1.0\times 10^{-14}$ | $0.0$ / none |
| `3ch_psi3770_float_H3` (free $c_{\mathrm{FD}}=0.987$) | 27 | 142 | 149.31 | 1.051 | 48.76 / 65 | 50.89 / 56 | 203.3 | 287.8 | $1.1\times 10^{-14}$ | $0.0$ / none |
| `3ch_psi3770_nosmear_H3` (no resolution conv.) | 23 | 146 | 150.68 | 1.032 | 49.44 / 65 | 51.38 / 56 | 196.7 | 268.7 | $8.0\times 10^{-15}$ | $0.0$ / none |

### Table 3: Likelihood-Ratio Tests (Wilks $\Delta D = -2\Delta\ln\mathcal{L}$), AIC, and BIC Comparisons

| Hypothesis Test | $D_{\text{null}} \to D_{\text{alt}}$ | $\Delta D$ | $\Delta k$ | $\Delta\mathrm{AIC}$ | $\Delta\mathrm{BIC}$ | Wilks $p$-value ($Z$) | Physics Verdict |
|---|---:|---:|---:|---:|---:|---|---|
| `2ch`: `H0_const` $\to$ `H3_nocontact` | $432.71 \to 158.15$ | **274.56** | 9 | $-256.6$ | $-228.4$ | $6.4\times 10^{-54}$ (**$15.5\sigma$**) | Pure constant cusps ruled out |
| `2ch`: `H0_lin` $\to$ `H3_nocontact` | $279.45 \to 158.15$ | **121.30** | 4 | $-113.3$ | $-100.8$ | $2.8\times 10^{-25}$ (**$10.4\sigma$**) | Linear contact cusps ruled out |
| `2ch`: `H1` $\to$ `H2` $\to$ `H3` (`nocontact`) | $344.32 \to 216.84 \to 158.15$ | **127.47 / 58.70** | 4 / 4 | $-119.5$ / $-50.7$ | $-107.0$ / $-38.2$ | **$10.7\sigma$ / $6.9\sigma$** | All 3 bare poles decisively required |
| `3ch_psi3770`: `H0_lin` $\to$ `H3_nocontact` | $204.44 \to 149.32$ | **55.12** | **0** | **$-55.1$** | **$-55.1$** | — (equal $k=23$) | Poles crush cusps at identical dof |
| `3ch_psi3770`: `H0_lin` $\to$ `H3_contact` | $204.44 \to 140.34$ | **64.10** | 6 | $-52.1$ | $-33.3$ | $6.6\times 10^{-12}$ (**$6.9\sigma$**) | Poles required even w/ contact |
| `3ch_psi3770`: `H0_const` $\to$ `H1` $\to$ `H2` $\to$ `H3` (`contact`) | $229.33 \to 167.81 \to 147.04 \to 140.34$ | **61.51 / 20.77 / 6.70** | 5 / 5 / 5 | $-51.5$ / $-10.8$ / $+3.3$ | $-35.9$ / $+4.9$ / $+18.9$ | **$6.9\sigma$ / $3.3\sigma$ / $1.2\sigma$** | Contact $K$ dynamically mimics 1 broad pole |
| `3ch_chic2`: `H0_lin` $\to$ `H3_nocontact` | $181.44 \to 145.66$ | **35.78** | **0** | **$-35.8$** | **$-35.8$** | — (equal $k=23$) | Poles strongly preferred even w/ $2\chi_{c2}$ |
| `4ch`: `H0_lin` $\to$ `H3_nocontact` | $160.59 \to 143.59$ | **17.01** | **$-6$** | **$-29.0$** | **$-47.8$** | — (fewer params!) | 3 poles beat 4-ch linear cusps w/ 6 fewer params |
| **`2ch`: `H3` $\to$ `H4` (nominal, $c_{\mathrm{FD}}=1$)** | $158.15 \to 146.95$ | 11.20 | 4 | $-3.2$ | **$+9.3$** | $0.0244$ ($2.25\sigma$) | 4th pole **rejected by BIC** |
| **`2ch`: `H3` $\to$ `H4` (`float_bkg`, free $c_{\mathrm{FD}}$)** | $156.18 \to 146.10$ | 10.09 | 4 | $-2.1$ | **$+10.4$** | $0.0390$ ($2.06\sigma$) | 4th pole **rejected by BIC** ($c_{\mathrm{FD}}=0.95$) |
| **`3ch_psi3770`: `H3` $\to$ `H4` (`nocontact` / `contact`)** | $149.32\to 139.73$ / $140.34\to 135.19$ | 9.59 / 5.15 | 5 / 5 | $+0.4$ / $+4.8$ | **$+16.1$ / $+20.5$** | $0.088$ ($1.71\sigma$) / $0.40$ ($0.84\sigma$) | 4th pole **rejected by AIC & BIC** |
| **`2ch`: `H3` $\to$ `H4` (`no_feeddown`, $c_{\mathrm{FD}}=0$)** | $194.23 \to 153.51$ | **40.72** | 4 | **$-32.7$** | **$-20.2$** | $3.1\times 10^{-8}$ (**$5.54\sigma$**) | Omitting feed-down forces $5.5\sigma$ $X(6200)$! |
| **`3ch_psi3770`: `H3` $\to$ `H4` (`no_feeddown`, $c_{\mathrm{FD}}=0$)** | $179.24 \to 149.31$ | **29.93** | 5 | **$-19.9$** | **$-4.3$** | $1.5\times 10^{-5}$ (**$4.32\sigma$**) | Omitting feed-down forces $4.3\sigma$ $X(6200)$! |

**Physical interpretation of `H0` failure (Figure 1) & `3ch_psi3770 H2_contact`:**
- As seen in [fig1_spectra_and_pulls.png](file://figures/fig1_spectra_and_pulls.png), the $J/\psi\psi(2S)$ and $J/\psi\psi(3770)$ thresholds in `H0_lin` can roughly mimic the $6.75\;\mathrm{GeV}$ dip, but pure contact rescattering completely fails to generate the sharp $6.5\sigma$ dip at $7.15\;\mathrm{GeV}$ and narrow $X(7100)$ peak in both $J/\psi J/\psi$ (producing $+3.8\sigma$ / $-3.0\sigma$ residual excursions) and $J/\psi\psi(2S)$. Even in `4ch_H0_lin`—where both $\chi_{c2}\chi_{c2}$ ($7112\;\mathrm{MeV}$) and $J/\psi\psi(3S)$ ($7136\;\mathrm{MeV}$) thresholds sit directly on top of the $7.15\;\mathrm{GeV}$ dip—33 polynomial contact parameters still lose by $\Delta D = +17.01$ ($\Delta\mathrm{BIC} = +47.8$) to the 27-parameter 3-pole model! This directly extends Swanson's Run 2 finding (`2610.15248`, $\chi^2/\mathrm{ndf} = 117/55$ on CMS Run 2) to the 3.6× higher-statistics Run 2+3 coupled dataset.
- Notice why `3ch_psi3770 H2_contact` ($D=147.04$, $k=24$) achieves nearly the same fit quality as `H3_nocontact` ($D=149.32$, $k=23$): the 6 constant contact couplings $c_{ab}^{(0)}$ dynamically generate a broad $X(6600)$/$X(6900)$-region pole while the 2 explicit bare poles supply $X(6900)$ and $X(7100)$. Still, `H3_nocontact` beats `H2_contact` on BIC ($267.3$ vs $270.2$) with zero contact-pole ambiguity, and `H3_contact` ($k=29$) vs `H2_contact` adds only $\Delta D = 6.70$ ($\Delta\mathrm{BIC}=+18.9$).
- **Channel-basis saturation (`2ch -> 3ch -> 4ch`):** Adding $J/\psi\psi(3770)$ improves `H3_nocontact` by $\Delta D = -8.83$ ($158.15 \to 149.32$); adding $\chi_{c2}\chi_{c2}$ (whose $7112\;\mathrm{MeV}$ threshold sits right at the $7.15\;\mathrm{GeV}$ dip) improves it by $\Delta D = -12.49$ ($158.15 \to 145.66$, lowest AIC $= 191.7$); adding a 4th channel $J/\psi\psi(3S)$ yields only $\Delta D = -2.07$ ($145.66 \to 143.59$) for $+4$ parameters ($\Delta\mathrm{AIC}=+5.9$, $\Delta\mathrm{BIC}=+18.5$), demonstrating clean **channel-basis convergence** beyond 3 channels.

---

## 5. Riemann-Sheet Pole Positions, Morgan–Pennington Shadow Poles, Residues & Weinberg Compositeness

### Table 4: Unitary S-Matrix Pole Masses, Widths, Shadow Poles, Residues, and Compositeness Across Channel Bases (250-Replica Parametric Bootstrap 68% CL Uncertainties)

| Model | State (Sheet) | $M_p$ [MeV] (MLE / Boot Med $\pm 1\sigma$) | $\Gamma_p$ [MeV] (MLE / Boot Med $\pm 1\sigma$) | Shadow Pole (Sheet, $M_p$, $\Gamma_p$) [MeV] | Shadow Sep. $|\Delta\sqrt{s_p}|$ [MeV] | $\|g_a\|$ [GeV] | Guo–Oller $\tilde Z$ ($\tilde X_a$) | Sum-Rule Err |
|---|---|---|---|---|---|---|---:|---:|
| **CMS BW** (`2602.02252` T1) | $X(6600)$ / $X(6900)$ / $X(7100)$ | $6593\pm 29$ / $6847\pm 18$ / $7173\pm 16$ | $446\pm 105$ / $135\pm 21$ / $73\pm 19$ | *(Non-unitary BW — no sheets)* | — | — | — | — |
| **`2ch_H3_nocontact`** (CM, lowest BIC) | **$X(6600)$** `(-+)` | **$6520.1$** ($6505^{+43}_{-34}$) | **$583.2$** ($570^{+71}_{-67}$) | — | — | $[4.07, 2.94]$ | **$0.625 \pm 0.066$** ($[0.28, 0.09]$) | $6.5\times 10^{-11}$ |
| | **$X(6900)$** `(--)` | **$6858.0$** ($6859^{+13}_{-14}$) | **$159.2$** ($161^{+24}_{-26}$) | `(-+)` $6824.1$, $100.9$ ($6823^{+11}_{-9}$, $94^{+23}_{-25}$) | **$49.9^{+20.2}_{-18.4}$** | $[1.56, 1.20]$ | **$0.876 \pm 0.028$** ($[0.05, 0.08]$) | $2.8\times 10^{-11}$ |
| | **$X(7100)$** `(--)` | **$7180.1$** ($7181^{+12}_{-11}$) | **$63.5$** ($63^{+21}_{-15}$) | `(-+)` $7183.4$, $68.4$ ($7184^{+14}_{-15}$, $66^{+22}_{-18}$) | **$5.5^{+3.7}_{-2.5}$** | $[0.95, 0.29]$ | **$0.981 \pm 0.008$** ($[0.02, 0.002]$) | $6.1\times 10^{-12}$ |
| **`2ch_irho_H3`** ($-i\rho$) | $X(6600)$ / $X(6900)$ / $X(7100)$ | $6524.5$ / $6856.1$ / $7180.0$ | $580.2$ / $157.2$ / $65.2$ | `(-+)` $6825.8$ ($105.1$); `(-+)` $7183.2$ ($69.1$) | $39.9$ / $3.8$ | $[4.03,2.62]$ / $[1.58,1.16]$ / $[0.97,0.28]$ | $0.588$ / $0.889$ / $0.985$ | $\le 1.6\times 10^{-10}$ |
| **`3ch_psi3770_H3`** (CM, primary 3-ch) | **$X(6600)$** `(-++)` | **$6621.5$** ($6601^{+127}_{-83}$) | **$652.1$** ($649^{+139}_{-121}$) | — | — | $[4.40, 0.62, 3.95]$ | **$0.575 \pm 0.073$** ($[0.27, 0.004, 0.15]$) | $1.1\times 10^{-10}$ |
| | **$X(6900)$** `(--+)` | **$6842.8$** ($6842^{+27}_{-33}$) | **$206.8$** ($212^{+62}_{-48}$) | `(-++)` $6843.4$, $157.3$ ($6841^{+21}_{-20}$, $154^{+53}_{-56}$); `(---)` $6910.4$, $298.6$ | **$28.2^{+41.2}_{-11.3}$** | $[2.25, 1.00, 2.41]$ | **$0.615 \pm 0.123$** ($[0.10, 0.05, 0.23]$) | $1.1\times 10^{-10}$ |
| | **$X(7100)$** `(---)` | **$7191.8$** ($7191^{+11}_{-9}$) | **$44.1$** ($45^{+19}_{-15}$) | `(-+-)` $7192.0$, $45.2$ ($7190^{+11}_{-11}$, $43^{+19}_{-16}$) | **$1.5^{+3.9}_{-0.9}$** | $[0.31, 0.11, 0.95]$ | **$0.969 \pm 0.014$** ($[0.002, 0.0003, 0.03]$) | $8.6\times 10^{-12}$ |
| **`3ch_chic2_H3`** (CM, lowest AIC) | **$X(6600)$** `(-++)` | **$6622.3$** ($6619^{+56}_{-50}$) | **$486.9$** ($507^{+92}_{-81}$) | — | — | $[3.07, 0.64, 0.20]$ | **$0.787 \pm 0.029$** ($[0.20, 0.007, 0.0004]$) | $1.3\times 10^{-10}$ |
| | **$X(6900)$** `(--+)` | **$6771.9$** ($6783^{+25}_{-39}$) | **$173.0$** ($163^{+49}_{-42}$) | `(+-+)` $6759.1$, $183.7$ ($6774^{+32}_{-43}$, $157^{+62}_{-64}$) | **$12.1^{+28.2}_{-7.4}$** | $[0.56, 4.03, 4.06]$ | **$0.462 \pm 0.031$** ($[0.003, 0.41, 0.12]$) | $4.1\times 10^{-10}$ |
| | **$X(7100)$** `(---)` | **$7197.5$** ($7196^{+13}_{-10}$) | **$41.7$** ($40^{+18}_{-12}$) | `(-+-)` $7193.1$, $55.6$ ($7194^{+11}_{-10}$, $53^{+21}_{-17}$) | **$7.8^{+6.7}_{-3.4}$** | $[0.02, 0.36, 1.27]$ | **$0.903 \pm 0.030$** ($[0.000, 0.003, 0.09]$) | $3.2\times 10^{-11}$ |
| **`4ch_H3_nocontact`** (CM, beyond primary) | **$X(6600)$** `(-+++)` | **$6629.7$** | **$485.6$** | — | — | $[3.16, 1.44, 0.63, 0.38]$ | **$0.751$** ($[0.21, 0.04, 0.004, 0.002]$) | $5.3\times 10^{-11}$ |
| | **$X(6900)$** `(--++)` | **$6793.8$** | **$186.9$** | `(+-++)` $6756.0$, $350.1$ | $90.0$ | $[0.94, 2.92, 3.00, 2.06]$ | **$0.473$** ($[0.01, 0.35, 0.12, 0.05]$) | $1.2\times 10^{-10}$ |
| | **$X(7100)$** `(----)` | **$7195.7$** | **$34.8$** | `(+---)` $7195.7$, $34.8$ | **$0.03$** | $[0.01, 0.05, 0.58, 1.25]$ | **$0.882$** ($[0.0, 0.0001, 0.02, 0.10]$) | $4.7\times 10^{-11}$ |
| **`2ch_nofd_H4`** (CM, $c_{\mathrm{FD}}=0$, 200 boot) | **$X(6200)$** `(++)` | **$6072.3$** ($6071^{+50}_{-56}$) | **$0.0$** (bound) | `(+-)` $6076.6$, $0.0$ | $4.3$ | $[1.16, 0.32]$ | **$0.928 \pm 0.120$** ($[0.07, 0.002]$) | $1.9\times 10^{-11}$ |
| | $X(6600)$ / $X(6900)$ / $X(7100)$ | $6568.5$ / $6866.6$ / $7184.9$ | $394.3$ / $154.9$ / $40.7$ | `(-+)` $6822.8$ ($67.5$); `(-+)` $7190.2$ ($44.8$) | $65.1$ / $6.0$ | — | $0.464$ / $0.880$ / $0.988$ | $\le 1.1\times 10^{-10}$ |

**Important systematic notes on `3ch_psi3770` loop/smearing checks and complex Weinberg validity:**
- **Floating-background invariance (`3ch_psi3770_float_H3`):** Floating $c_{\mathrm{FD}}$ (no prior) and CMS-constrained $c_{\mathrm{comb}}, c_{\mathrm{dps}}$ yields $c_{\mathrm{FD}}=0.987$, $c_{\mathrm{comb1}}=0.999$, $c_{\mathrm{dps1}}=0.994$, $c_{\mathrm{comb2}}=1.000$, and shifts the `3ch_psi3770` poles by only $+7.2\;\mathrm{MeV}$ on $X(6600)$ ($6628.7$), $-0.2\;\mathrm{MeV}$ on $X(6900)$ ($6842.7$), and $+0.2\;\mathrm{MeV}$ on $X(7100)$ ($7192.0$).
- **Near-degenerate sub-$J/\psi\psi(2S)$-threshold basin in `3ch_psi3770_irho` and `3ch_psi3770_nosmear`:** While `2ch` CM vs $-i\rho$ agree to $0.1\text{–}4.4\;\mathrm{MeV}$ on all three poles, in `3ch_psi3770`, switching to $-i\rho$ ($D=149.55$) or disabling detector smearing ($D=150.68$) shifts $X(6900)$ into a near-degenerate threshold-dressed basin (`(--+)` $6774.0$, $\Gamma=462.1$; shadow `(+--)` $6766.6$, $\Gamma=33.3$, $\tilde X_{J/\psi\psi(2S)} = 0.64$)—closely paralleling `3ch_chic2` ($6772\;\mathrm{MeV}$) and `4ch` ($6794\;\mathrm{MeV}$)—while $X(7100)$ remains rock-solid at $7190.2\;\mathrm{MeV}$ ($\Gamma=42.2\;\mathrm{MeV}$, $\tilde Z=0.976$) and $7187.0\;\mathrm{MeV}$ ($\Gamma=73.4\;\mathrm{MeV}$, $\tilde Z=0.951$).
- **Strict validity caveat for complex Weinberg compositeness:** For broad resonances far from thresholds ($X(6600)$) or near-threshold poles with strong inelasticity (`3ch_chic2` $X(6900)$, where $\operatorname{Im} Z = -0.96$ is large!), individual complex $X_a$ and $Z$ have large imaginary parts ($\operatorname{Re} X_1 < 0$ for $X(6600)$), so strict single-channel Weinberg probability interpretation does not apply; we therefore anchor our structural conclusions primarily on **Morgan–Pennington pole counting** (adjacent-sheet shadow-pole pairing, verified across 250 bootstrap replicas) and the Guo–Oller normalized magnitude measure $\tilde Z$, which agrees consistently across all models for $X(7100)$ ($|\operatorname{Im} Z| \le 0.14$, $\operatorname{Re} Z \in [0.98, 1.02]$ — strictly in the valid narrow-resonance regime!).

### Table 5: Near-Threshold Effective-Range Parameters $(a_0, r_0)$ and Matuschek $\bar X_A$

| Model | $a_0(J/\psi J/\psi)$ [fm] | $r_0(J/\psi J/\psi)$ [fm] | $\bar X_A(J/\psi J/\psi)$ | $a_0(J/\psi\psi(2S))$ [fm] | $r_0(J/\psi\psi(2S))$ [fm] |
|---|---:|---:|---:|---|---|
| `2ch_H3_nocontact` (250 boot) | $-0.157$ ($-0.162 \pm 0.016$) | $-0.353$ ($-0.352^{+0.025}_{-0.031}$) | $0.427$ ($0.433 \pm 0.028$) | $+0.102 - 0.146i$ | $-0.214 + 0.696i$ |
| `3ch_psi3770_H3` (250 boot) | $-0.139$ ($-0.147^{+0.029}_{-0.027}$) | $-0.323$ ($-0.312^{+0.032}_{-0.050}$) | $0.420$ ($0.439^{+0.042}_{-0.056}$) | $-0.013 - 0.040i$ | $-4.460 + 0.272i$ |
| `3ch_chic2_H3` (250 boot) | $-0.092$ ($-0.094^{+0.014}_{-0.024}$) | $-0.493$ ($-0.474^{+0.075}_{-0.084}$) | $0.293$ ($0.299^{+0.058}_{-0.039}$) | $-0.563 - 0.0004i$ | $-0.464 + 0.005i$ |
| `4ch_H3_nocontact` | $-0.099$ | $-0.441$ | $0.317$ | $-0.389 - 0.000i$ | $-0.459 - 0.004i$ |
| `3ch_psi3770_nofd_H4` ($c_{\mathrm{FD}}=0$) | **$-0.499$** | $-0.317$ | **$0.664$** | $-0.543 - 0.002i$ | $-0.549 - 0.005i$ |
| `2ch_nofd_H4` ($c_{\mathrm{FD}}=0$, deep bound) | $-0.026$ ($-0.051^{+0.182}_{-0.042}$) | $-28.3$ (CDD zero) | $0.021$ ($0.144 \pm 0.12$) | $+0.212 - 0.232i$ | $+0.304 + 0.251i$ |

*(Note how in `3ch_chic2` and `4ch`, $a_0(J/\psi\psi(2S)) \approx -0.39\text{ to }-0.56\;\mathrm{fm}$ is large and nearly real, reflecting the strong $J/\psi\psi(2S)$ molecular dressing of $X(6900)$ right at $6783\;\mathrm{MeV}$!)*

---

## 6. Radial Regge Linearity & Width-Ratio Survival Under Unitarization

CMS (`2602.02252`, Sec. 3.1, Figs. 5–6) argued from its non-unitary BW parameters that $X(6600), X(6900), X(7100)$ ($n=2,3,4$) lie on a linear radial Regge trajectory $n = \beta M_n^2 + \beta_0$ and follow an exponential width decrease $\Gamma(n+1)/\Gamma(n) = 0.37 \pm 0.07$. Table 6 directly tests both claims using exact unitary S-matrix pole parameters (see also [fig4_regge_and_widths.png](file://figures/fig4_regge_and_widths.png)).

### Table 6: Radial Regge Trajectory ($n=2,3,4$) and Width Ratios — CMS Non-Unitary BW vs. Unitary S-Matrix Poles

| Model | Slope $dM^2/dn$ [$\mathrm{GeV}^2$] | $\Delta M_{23}^2$ / $\Delta M_{34}^2$ [$\mathrm{GeV}^2$] | Nonlinearity $\Delta M_{34}^2 - \Delta M_{23}^2$ [$\mathrm{GeV}^2$] | Max $|\Delta M|$ from Line [MeV] | Extrap. $M_{n=1}$ / $M_{n=5}$ [MeV] | $\Gamma_{6900}/\Gamma_{6600}$ | $\Gamma_{7100}/\Gamma_{6900}$ | Exp. Ratio $\Gamma_{n+1}/\Gamma_n$ |
|---|---:|---|---:|---:|---|---:|---:|---:|
| **CMS BW (Table 1)** | $3.992$ | $3.414$ / $4.571$ | $+1.157$ | $28.1$ | $6268$ / $7433$ | $0.303$ | $0.541$ | $0.405$ *(CMS weighted $0.37\pm 0.07$)* |
| **`2ch_H3_nocontact`** (250 boot) | $4.521$ ($4.62^{+0.23}_{-0.26}$) | $4.522$ / $4.521$ | **$-0.000$** ($-0.20^{+0.59}_{-0.58}$) | **$0.0$** ($10.5^{+12.2}_{-7.9}$) | $6164$ ($6143^{+63}_{-53}$) / $7488$ | $0.273$ ($0.284^{+0.054}_{-0.044}$) | $0.399$ ($0.396^{+0.117}_{-0.120}$) | **$0.330$** ($0.331^{+0.054}_{-0.046}$) |
| **`2ch_irho_H3`** | $4.492$ | $4.437$ / $4.546$ | $+0.110$ | $2.7$ | $6169$ / $7485$ | $0.271$ | $0.414$ | **$0.335$** |
| **`3ch_psi3770_H3`** (250 boot) | $3.939$ ($4.06^{+0.57}_{-0.79}$) | $2.980$ / $4.897$ | **$+1.917$** ($+1.54^{+1.85}_{-1.06}$) | $46.5$ ($37.1^{+45.2}_{-21.8}$) | $6292$ ($6262^{+173}_{-124}$) / $7439$ | $0.317$ ($0.325^{+0.151}_{-0.095}$) | $0.213$ ($0.208^{+0.103}_{-0.072}$) | **$0.260$** ($0.272^{+0.071}_{-0.068}$) |
| **`3ch_chic2_H3`** (250 boot) | $3.975$ ($4.00^{+0.33}_{-0.37}$) | $2.004$ / $5.946$ | **$+3.941$** ($+3.77^{+1.37}_{-1.30}$) | **$96.3$** ($92.1^{+34.1}_{-31.6}$) | $6263$ ($6261^{+69}_{-71}$) / $7424$ | $0.355$ ($0.321^{+0.143}_{-0.096}$) | $0.241$ ($0.261^{+0.085}_{-0.095}$) | **$0.293$** ($0.281^{+0.056}_{-0.047}$) |
| **`4ch_H3_nocontact`** | $3.913$ | $2.203$ / $5.623$ | **$+3.419$** | $83.4$ | $6283$ / $7424$ | $0.385$ | $0.186$ | **$0.268$** |

**Key physical takeaway:**
1. **Exponential width narrowing survives unitarization** across all four CM channel bases ($\Gamma_{6600} > \Gamma_{6900} > \Gamma_{7100}$ with $\Gamma_{n+1}/\Gamma_n \in [0.26, 0.34]$; $95\%$ CL entirely below $0.49$), supporting a common compact radial-excitation mechanism where short-range wave-function overlap decreases with $n$.
2. **Radial Regge linearity is preserved (even sharpened to $<0.1\;\mathrm{MeV}$!) in `2ch`**, where $X(6900)$ remains compact-dominated ($\tilde Z=0.88$), but **breaks by $2.9\sigma$ ($+3.77^{+1.37}_{-1.30}\;\mathrm{GeV}^2$, $95\%$ CL $[+1.50, +7.21]\;\mathrm{GeV}^2$) in `3ch_chic2` (and similarly in `4ch`)** where coupled-channel $J/\psi\psi(2S)$/$2\chi_{c2}$ dressing attracts the physical $X(6900)$ pole downward toward the $6783\;\mathrm{MeV}$ threshold! Even in the bare-mass spectrum, coupled-channel self-energy shifts of $50\text{–}100\;\mathrm{MeV}$ near open thresholds must be unfolded before testing linear diquark-Cornell Regge trajectories.

---

## 7. Numerical Convergence, Multi-Start Audit & Scope Caveats

### Table 7: Multi-Start Global Optimization Convergence (`30` vs `60` Restarts) & Mass-Grid Quadrature Convergence

| Model (60-Restart Audit) | $k$ | $D$ after 30 | $D$ after 60 | $\Delta D_{30\to 60}$ | Hits ($\le D_{\min}+0.5$ / $+2.0$) | Valid Causal Restarts |
|---|---:|---:|---:|---:|---|---|
| `2ch_H0_const` / `2ch_H0_lin` | 10 / 15 | 432.71 / 279.45 | 432.71 / 279.45 | $0.0000$ / $0.0000$ | 20 / 7 (within 0.5) | 60 / 20 |
| `2ch_H1` / `2ch_H2` (`nocontact`) | 11 / 15 | 344.32 / 216.84 | 344.32 / 216.84 | $0.0000$ / $0.0000$ | 30 / 4 | 60 / 60 |
| `2ch_H3_nocontact` / `2ch_H3_contact` | 19 / 22 | 162.07 / 147.29 | 158.15 / 146.75 | $+3.9254$ / $+0.5313$ | 1 (2 within 2.0) / 1 (5 within 2.0) | 60 / 60 |
| `2ch_H4_nocontact` | 23 | 146.95 | 146.95 | $0.0000$ | 1 (6 within 2.0) | 60 |
| `3ch_psi3770_H0_const` / `H0_lin` | 14 / 23 | 229.33 / 204.44 | 229.33 / 204.44 | $0.0000$ / $0.0000$ | 4 / 1 | 60 / 24 |
| `3ch_psi3770_H1` / `H2` (`contact`) | 19 / 24 | 168.82 / 149.81 | 167.81 / 147.04 | $+1.0119$ / $+2.7692$ | 2 / 3 | 60 / 60 |
| **`3ch_psi3770_H3_nocontact` / `H3_contact`** | 23 / 29 | **149.32 / 140.34** | **149.32 / 140.34** | **$0.0000$ / $0.0000$** | 2 (3) / 3 (4) | 60 / 60 |
| `3ch_psi3770_H4_nocontact` / `H4_contact` | 28 / 34 | 139.73 / 135.19 | 139.73 / 135.19 | $0.0000$ / $0.0000$ | 1 / 3 (5) | 60 / 60 |
| **`3ch_chic2_H3_nocontact`** | 23 | **145.66** | **145.66** | **$0.0000$** | **6 / 6** | 60 |

- **Mass-grid quadrature convergence (`grid_step` $= 10, 5, 2.5, 1.25\;\mathrm{MeV}$):**
  - `2ch_H3_nocontact`: $D = 158.14771 \to 158.14877 \to 158.15415 \to 158.15728$ ($|\Delta D_{5\to 1.25}| = 0.0085$).
  - `3ch_psi3770_H3_nocontact`: $D = 149.30174 \to 149.32052 \to 149.32229 \to 149.32667$ ($|\Delta D_{5\to 1.25}| = 0.0062$).
- **Cauchy physical-sheet causality:** Notice in `2ch_H0_lin` (20/60 valid) and `3ch_psi3770_H0_lin` (24/60 valid) that linear contact terms $c^{(1)}\hat s$ frequently violate Herglotz positivity and generate acausal 1st-sheet poles; our winding-number filter cleanly rejects all acausal starts. All $k_O \le 0$ models have 60/60 causal starts with exact winding $= 0.000000$.

### Explicit Scope Boundaries & Caveats
1. **Restricted exotic family:** Results apply strictly to the $J^{PC}=2^{++}$ all-charm $T_{cc\bar c\bar c}$ candidates in CMS's $315\;\mathrm{fb}^{-1}$ $J/\psi J/\psi + J/\psi\psi(2S)$ spectra (`2602.02252`); pentaquarks ($P_c$), hidden-charm $Z_c$/$X(3872)$, and doubly charmed $T_{cc}^+$ are outside scope.
2. **Binned $[6.175, 9.0]\;\mathrm{GeV}$ window vs. CMS unbinned $[6.194, 15.0]\;\mathrm{GeV}$ fit:** Because HEPData and event-level four-muon lists are not publicly accessible here, our fits use exact vector-extracted binned counts below $9.0\;\mathrm{GeV}$ with CMS's post-fit NRSPS/DPS/combinatorial/feed-down templates and bounded slope adjustments $|\delta\lambda_{1,2}| \le 0.30\;\mathrm{GeV}^{-1}$ (noting $\delta\lambda_2$ touches $-0.30$ in `2ch` while remaining strictly interior in `3ch_psi3770` and `4ch`).
3. **Unobserved coupled channels & single partial wave:** Our unitary amplitude models the dominant $J^{PC}=2^{++}$ $^5S_2$ partial wave established by CMS Nature 2025 (`2506.07944`), absorbing other partial waves into incoherent NRSPS. Channels 3 and 4 ($J/\psi\psi(3770)$, $\chi_{c2}\chi_{c2}$, $J/\psi\psi(3S)$) have no direct CMS mass-spectrum measurements yet, which allows a near-degenerate sub-$J/\psi\psi(2S)$-threshold vs. above-threshold ambiguity for $X(6900)$ ($6772\text{–}6858\;\mathrm{MeV}$). Light open-charm absorption channels ($D^{(*)}\bar D^{(*)}$) are omitted, as in standard all-charm coupled-channel analyses.

---

## 8. Opened Primary References

1. **CMS Collaboration** (`CMS-BPH-24-003`), *"Observation of a family of all-charm tetraquarks"*, `arXiv:2602.02252v1` (2 Feb 2026; submitted to *Science Advances*; PDF + vector source tarball `src_2602.02252.tar.gz` opened locally).
2. **CMS Collaboration** (`CMS-BPH-24-002`), *"Determination of the spin and parity of all-charm tetraquarks"*, Nature **648**, 58–63 (2025), `arXiv:2506.07944v2` (11 Dec 2025; opened locally).
3. **E. S. Swanson**, *"When hadrons collide: di-$J/\psi$ structure in the final state"*, `arXiv:2610.15248v1` (11 Oct 2026; opened locally).
4. **S.-Q. Kuang, Q. Zhou, D. Guo, Q.-H. Yang, and L.-Y. Dai**, *"Study of $X(6900)$ with unitarized coupled channel scattering amplitudes"*, Eur. Phys. J. C **83**, 383 (2023), `arXiv:2302.03968v2` (5 Mar 2023; opened locally).
5. **R. F. Lebed, T. Skwarnicki** *et al.* (Snowmass 2021 RF07), *"Summary of Topical Group on Hadron Spectroscopy (RF07) Rare Processes and Precision Frontier of Snowmass 2021"*, `arXiv:2207.14594v2` (9 Aug 2022; opened locally).
6. **Z.-B. Liang, J.-J. Liu, M.-Y. Chen, X.-H. Zhong, and Q. Zhao**, *"Hidden charm pentaquarks and the nature of $P_c$ states observed at LHCb"*, `arXiv:2609.19749v2` (28 Sep 2026; opened locally).

*(Standard S-matrix / effective-range / compositeness formalism follows PDG 2024 [CMS Ref. 39], Morgan–Pennington pole counting [Kuang Ref. 40], Chew–Mandelstam dispersion relations, and Weinberg / Guo–Oller / Matuschek–Baru–Guo–Hanhart compositeness definitions; prior Run 2 $X(6200)$ studies cited within CMS `2602.02252` are Dong et al. [Ref. 30] and Song et al. [Ref. 47].)*
