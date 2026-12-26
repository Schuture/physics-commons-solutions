# PC-002623: Quantitative Mechanism Discrimination and Predictive Model for Loss of Uniform Elongation in Neutron-Irradiated Ferritic–Martensitic Steels

## 1. Executive Summary & Main Claim

We quantitatively resolve the competing-mechanism debate for the loss of uniform plastic elongation ($\mathrm{UE}_p$) in neutron-irradiated reduced-activation ferritic–martensitic (RAFM) steel EUROFER97/EUROFER97-3 in the low-temperature irradiation hardening regime ($T_{\mathrm{irr}} \leq 350\,^\circ\mathrm{C}$, doses $0.7\text{–}23.3\ \mathrm{dpa}$, $T_{\mathrm{test}} = 20\text{–}550\,^\circ\mathrm{C}$) by testing four competing continuum–microstructural instability models head-to-head across **43 bulk tensile conditions** spanning **3 independent fission reactors** (BR2, HFIR, BOR-60) and **13 distinct steel/heat-treatment variants**, combined with Bridgman-corrected stereo-DIC true stress–true strain curves ($0$ vs $2.1\ \mathrm{dpa}$) and *in-situ* S/TEM loop-clearance observations ($15\ \mathrm{dpa}$).

### Key Findings

1. **Direct Quantitative Falsification of Pure Strain-Shift / Constant-$\sigma_{\mathrm{PIS}}$ (Model M1, Byun–Farrell hypothesis):**
   - Across **all 33/33 low-$T_{\mathrm{irr}}$ ($\leq 350\,^\circ\mathrm{C}$) hardened bulk conditions**—including **20/20** EUROFER97 variant conditions in Bhattacharya et al. (2021) Tables A1–A2 ($2.94\text{–}3.24\ \mathrm{dpa}$, RT and $300\,^\circ\mathrm{C}$)—the irradiated plastic instability stress $\sigma_{\mathrm{PIS,irr}} = \sigma_{\mathrm{UTS,irr}}(1+\mathrm{UE}_{p,\mathrm{irr}})$ strictly **exceeds** the unirradiated $\sigma_{\mathrm{PIS},0}$ by **$+50.6$ to $+230.7\ \mathrm{MPa}$ ($+8.5\%$ to $+38.5\%$)** in Bhattacharya et al. (2021).
   - Even in the **6/20 sub-threshold** cases where $\sigma_{y,\mathrm{irr}} \leq \sigma_{\mathrm{PIS},0}$ (where M1 predicts $\Delta\sigma_{\mathrm{PIS}} = 0$), every single steel exhibits $\Delta\sigma_{\mathrm{PIS}} = +50.6\text{ to }+85.6\ \mathrm{MPa}$.
   - In the **14/20 super-threshold** cases where $\sigma_{y,\mathrm{irr}} > \sigma_{\mathrm{PIS},0}$ by $+27\text{ to }+166\ \mathrm{MPa}$ (where M1 predicts immediate necking at yield, $\mathrm{UE}_p = 0$ and $\sigma_{\mathrm{UTS}} = \sigma_{\mathrm{YS}}$), **all 14/14** retain positive strain hardening ($\sigma_{\mathrm{UTS}} - \sigma_{\mathrm{YS}} = 21.0\text{–}66.0\ \mathrm{MPa}$) and finite $\mathrm{UE}_p = 0.5\text{–}2.0\%$. Across all 33 low-$T$ conditions, M1 incurs a systematic $\sigma_{\mathrm{PIS}}$ bias of **$-46.6\ \mathrm{MPa}$** ($\mathrm{RMSE}=51.9\ \mathrm{MPa}$) and false-zero $\mathrm{UE}_p$ predictions on 22/33 hardened states.

2. **Direct Quantitative Falsification of Pure Homogeneous Work-Hardening Exhaustion without Softening (Models M2a & M2b):**
   - **Homogeneous additive hardening (M2a)** ($\sigma = \sigma_0(\varepsilon_p) + \Delta\sigma_y$, zero softening) severely overpredicts uniform elongation ($\mathrm{UE}_p\ \mathrm{RMSE} = 3.75\%$, bias $+3.00\%$, $r=0.486$) and overpredicts $\sigma_{\mathrm{PIS}}$ ($\mathrm{RMSE}=75.4\ \mathrm{MPa}$, bias $+62.9\ \mathrm{MPa}$) across the 33 low-$T$ conditions.
   - **Homogeneous root-sum-square (RSS) obstacle superposition (M2b)** ($\sigma = \sigma_{\mathrm{lat}} + \sqrt{\sigma_d(\varepsilon_p)^2 + \sigma_{\mathrm{obs},0}^2}$, zero loop clearance) captures the elevated $\sigma_{\mathrm{PIS}}$ ($\mathrm{RMSE}=26.9\ \mathrm{MPa}$) through obstacle-dilution of $\theta(\varepsilon_p)$, **yet still overpredicts $\mathrm{UE}_p$ by $+2.39\%$ on average ($\mathrm{RMSE}=3.00\%$)**, accounting for only **$\sim 31\text{–}39\%$** of the observed uniform elongation loss.
   - On the Bridgman-corrected stereo-DIC true stress–true strain curve at $2.1\ \mathrm{dpa}$ (Terentyev et al. 2026, Fig. 21a), the measured tangent hardening rate $\theta_{\mathrm{irr}}(\varepsilon)$ exhibits a **non-monotonic dip and recovery**—dropping from $560.8\ \mathrm{MPa}$ ($\varepsilon \in [0.02,0.05]$) to a flat plateau of **$107.1\ \mathrm{MPa}$** ($\varepsilon \in [0.05,0.12]$), then **re-accelerating to $327.4\ \mathrm{MPa}$** ($\varepsilon \in [0.12,0.20]$) and $315.2\ \mathrm{MPa}$ ($[0.20,0.35]$). For any monotonically non-increasing unirradiated $\theta_0(\varepsilon)$, **neither M1, M2a, nor M2b can produce a non-monotonic $\theta(\varepsilon)$ dip-and-recovery**; anchored at yield, M2a and M2b yield full-curve errors of $90.4\ \mathrm{MPa}$ and $50.7\ \mathrm{MPa}$.

3. **Resolution: Coupled Considère Exhaustion + Two-Step Dislocation-Channeling Loop Clearance (Model M3) Predicts All 43 Bulk Conditions Zero-Fit:**
   - Guided directly by *in-situ* S/TEM observations of Yuan et al. (2025) (Stage I isolated loop interaction $\to$ Stage II dislocation–loop network pinning at $\sim 0.5\%$ $\to$ Stage III loop-free channel completion by $\sim 3.5\%$), we derive a **two-step Yuan–Erlang loop-clearance law** $g_{\mathrm{cl}}(\Delta\varepsilon_p) = (1 + \Delta\varepsilon_p/\varepsilon_0)e^{-\Delta\varepsilon_p/\varepsilon_0}$ coupled via RSS to forest hardening and non-clearable irradiation defects (cavities, precipitates, sessile remnants).
   - Calibrating only $(\varepsilon_0, f_{\mathrm{cl}})$ on the **single** Bridgman curve of Terentyev et al. (2026) Fig. 21(a) gives $\varepsilon_0 = 0.0229 \pm 0.0010$, $f_{\mathrm{cl}} = 0.568 \pm 0.008$ (full-curve $\mathrm{RMSE}=7.99\ \mathrm{MPa}$, comparable to specimen-to-specimen scatter). Semi-quantitative microscopic check against Yuan et al. (2025) Table 1 ($d_L = 7.0\ \mathrm{nm}$): (i) the implied Orowan capture efficiency $\chi = b/(M d_L \varepsilon_0) = \mathbf{0.505}$ (order unity), and (ii) the half-clearance strain $1.678\,\varepsilon_0 = \mathbf{3.85\%}$ aligns with Yuan's estimated notched-lamella Stage III loop-free channel strain ($\approx 3.5\%$).
   - **Transferred with ZERO free parameters** to all **43 independent bulk tensile conditions** across BR2 ($0.7\text{–}1.4\ \mathrm{dpa}$), HFIR ($3.1\ \mathrm{dpa}$), and BOR-60 ($19.2\text{–}23.3\ \mathrm{dpa}$), M3 achieves:
     - **All 43 conditions:** $\mathrm{UE}_p\ \mathrm{RMSE} = \mathbf{0.74\%}$ ($\mathrm{MAE}=0.54\%$, $r=+0.883$), $\sigma_{\mathrm{PIS}}\ \mathrm{RMSE} = \mathbf{26.7\ \mathrm{MPa}}$.
     - **Low-$T_{\mathrm{irr}} \leq 350\,^\circ\mathrm{C}$ hardened ($n=33$):** $\mathrm{UE}_p\ \mathrm{RMSE} = \mathbf{0.78\%}$ ($\mathrm{MAE}=0.58\%$, $r=+0.830$; a **$3.8\times$–$4.8\times$ reduction** over M2b/M2a), $\sigma_{\mathrm{PIS}}\ \mathrm{RMSE} = \mathbf{26.4\ \mathrm{MPa}}$ (a **$2.0\times$ reduction** over M1).
     - **High-$T_{\mathrm{irr}} \geq 450\,^\circ\mathrm{C}$ annealed ($n=10$):** exact smooth reduction to unirradiated Considère ($\mathrm{UE}_p\ \mathrm{RMSE}=0.57\%$, $r=+0.982$).

4. **Exact Answer to Which Mechanism Controls Uniform Elongation Loss (Consistent 4-Region Regime Map & Fractional Attribution):**
   - **Neither mechanism acts alone; however, dislocation-channeling loop-clearance softening is the majority driver of uniform elongation loss across the low-temperature irradiation regime ($T_{\mathrm{irr}} \leq 350\,^\circ\mathrm{C}$).**
   - Evaluated via four independent attribution measures across all 33 low-$T$ hardened EUROFER97 conditions:
     - **Order-independent Shapley decomposition of $\Delta\mathrm{UE}_p$:** **68.5% dislocation-channeling softening** (analytic soft-drop counterfactual) / **64.3%** (exact-integrated $\mathcal{S}_{\mathrm{ch}}^{\mathrm{M3}}$ counterfactual) vs **31.5% / 35.7% homogeneous Considère hardening exhaustion**.
     - **Incremental decomposition (homogeneous RSS first, then channeling):** **61.2% channeling softening** vs **38.8% homogeneous exhaustion** ($65.6\%$ at $0.7\text{–}1.4\ \mathrm{dpa}$, $62.6\text{–}63.2\%$ at $3.1\ \mathrm{dpa}$, $42.4\%$ at $21\ \mathrm{dpa}$).
     - **Exact Considère force-balance share at necking $\varepsilon_u$** ($\theta_{\mathrm{hom}}(\varepsilon_u) = \sigma(\varepsilon_u) + \mathcal{S}_{\mathrm{ch}}(\varepsilon_u)$): **54.3% channeling softening** vs **45.7% elevated Considère stress**.
   - **Exact dimensionless instability law** evaluated at the bounded pre-necking reference strain $\varepsilon_{\mathrm{ref}} = \min(\varepsilon_y + \varepsilon_0, \varepsilon_{u0})$: $\Pi_{\mathrm{ex}} + \Pi_{\mathrm{ch}} \geq 1$, cleanly partitioning all 43 states without clipping or post-necking artifacts into **Regime I** ($\Pi_{\mathrm{ex}}+\Pi_{\mathrm{ch}}<1$: $8/33$ low-$T$, $7/10$ high-$T$), **Regime IIa** ($\Pi_{\mathrm{ex}}\ge 1, \Pi_{\mathrm{ch}}<1$: $2/33$ low-$T$, $3/10$ high-$T$), **Regime IIb** ($\Pi_{\mathrm{ex}},\Pi_{\mathrm{ch}}<1,\ \Pi_{\mathrm{ex}}+\Pi_{\mathrm{ch}}\ge 1$: $7/33$ low-$T$, $0/10$ high-$T$), and **Regime III** ($\Pi_{\mathrm{ch}}\ge 1 \iff \theta_{\mathrm{M3}}(\varepsilon_{\mathrm{ref}})\le 0$: **$16/33$ low-$T$, $4/4$ at $21\ \mathrm{dpa}$, $0/10$ high-$T$**; furthermore $23/33$ low-$T$ states reach $\theta_{\mathrm{M3}} < 0$ prior to $\varepsilon_{u0}$).
   - **High-dose ($21\ \mathrm{dpa}$) post-peak evidence via exact-equilibrium implicit 1D Bridgman + Aifantis axisymmetric necking bar ($L_0/D_0=5$, equilibrium residual $\le 1.03\times 10^{-11}$):** After subtracting elastic unloading, Chakin et al.'s (2025) $20.8\text{–}22.1\ \mathrm{dpa}$ $330\,^\circ\mathrm{C}$ curves exhibit super-geometric plastic post-peak slopes $\frac{1}{s_0}\frac{ds}{de_p} = -7.03\text{ to }-11.26$ (strictly steeper than the zero-softening geometric necking bound $-L_0/D_0 = -5.0$ and $15\times\text{–}50\times$ steeper than M2b's $-0.17\text{ to }-0.48$). Zero-fit M3 collapses $\mathrm{UE}_p$ to $0.56\text{–}0.72\%$ and drives super-geometric necking slopes ($-5.22\text{ to }-7.03$ at $\Delta e_p = 2.0\%$).

---

## 2. Opened Sources, Extracted Datasets & Extraction Audit

Every paper cited in our quantitative analysis was opened directly as a full open-access PDF (saved in `.tmp/PC-002623/`). Extracted datasets are stored in `submission/PC-002623/data/` and loaded dynamically by `run_analysis.py` without hardcoded stress/strain literals.

| Source (Opened OA PDF) | Material / Reactor / Geometry | Conditions Extracted | Extraction Method & Audited Accuracy |
| :--- | :--- | :--- | :--- |
| **Bhattacharya et al. (2021)**, *Fusion Eng. Des.* 173, 112935 (`KIT_1000142506`) | 10 EUROFER97 variants (`H,I,J,K,L,M,N,O,P,E`), HFIR, SS-J3 flat | 20 paired conditions: Unirr & $2.94\text{–}3.24\ \mathrm{dpa}$, $T_{\mathrm{irr}}=300\pm 30\,^\circ\mathrm{C}$, $T_{\mathrm{test}}=\mathrm{RT}, 300\,^\circ\mathrm{C}$ | Exact verbatim transcription of printed Appendix D Tables A1–A2 (pp. 46–47), verified cell-by-cell (`160/160` numbers exact). |
| **Terentyev et al. (2026)**, *J. Nucl. Mater.* 635 (2027) 157169, online Oct 2026 (`KIT_1000199188`) | EUROFER97 Batch 3 & Batch 4, BR2, cylindrical $L_0=10\ \mathrm{mm}, D_0=2\ \mathrm{mm}$ | (a) Fig. 21(a): Batch 3 Bridgman stereo-DIC true $\sigma(\varepsilon)$ at $20\,^\circ\mathrm{C}$, $0$ vs $2.1\ \mathrm{dpa}$ ($300\,^\circ\mathrm{C}$); (b) Fig. 19: Batch 4 eng. curves ($1.4\ \mathrm{dpa}$); (c) Fig. 20: **15** complete Batch 4 conditions ($0, 0.7, 1.4\ \mathrm{dpa}$, $T_{\mathrm{irr}}=275\text{–}550\,^\circ\mathrm{C}$: 9 low-$T$, 6 high-$T$) | Fig. 19: exact PDF vector paths (affine grid err $2.5\times 10^{-5}$ strain, $0.08\ \mathrm{MPa}$). Fig. 21(a): native `1750x668` PNG digitization (axis fit err $0.001$ strain, $1.8\ \mathrm{MPa}$; pixel-exact overlay verified; replicate spread $\pm 7\ \mathrm{MPa}$). Fig. 20: native `1957x2650`/`1853x2650` PNG disjoint-RGB dot extraction, **de-jittered by undoing the exact $\pm 15\,^\circ\mathrm{C}$ visual x-offset** (`-15 °C` for `0.7 dpa`, `+15 °C` for `1.4 dpa`; all 109 points align within $\le 0.9\,^\circ\mathrm{C}$ of nominal $T_{\mathrm{test}}$). Unirradiated baseline at $275\,^\circ\mathrm{C}$ (used only for `0.7 dpa 275C->275C`) is linearly interpolated between measured $25\,^\circ\mathrm{C}$ and $300\,^\circ\mathrm{C}$ points in `terentyev2026_fig20_unirr.csv`. Condition `0.7 dpa 300C->25C` ($\mathrm{YS}=740.1\ \mathrm{MPa}$, $\mathrm{UE}=2.64\%$) is excluded solely because its two RT UTS markers in Fig. 20(b) panel `300 °C` are partially occluded behind the purple `0.5 dpa` marker (`~775 MPa`); for completeness, zero-fit M3 predicts $\mathrm{UE}_p=2.28\%$ vs $2.64\%$ observed (M1: $0.00\%$, M2b: $3.47\%$). |
| **Chakin et al. (2025)**, *Nucl. Mater. Energy* 45, 102034 (`KIT_1000187660`) | EUROFER97-3 (`980/780` packet $5.2\ \mu\mathrm{m}$; `1100/700` packet $16.1\ \mu\mathrm{m}$), BOR-60, cylindrical $L_0=10\ \mathrm{mm}, D_0=2\ \mathrm{mm}$ (Fig. 2) | 8 paired conditions (33 full stress–strain curves): Unirr & $19.2\text{–}23.3\ \mathrm{dpa}$, $T_{\mathrm{irr}}=330, 540\,^\circ\mathrm{C}$, $T_{\mathrm{test}}=25, 325, 550\,^\circ\mathrm{C}$ | 100% exact native PDF vector polylines (400–1700 pts/curve; affine grid err $\le 0.002\%$ strain, $\le 0.21\ \mathrm{MPa}$), loaded directly from `chakin2025_extracted_summary.csv`. **Honest cross-audit against Chakin Fig. 7 vector markers** (`chakin2025_fig7_markers.csv`): internal differences exist within Chakin (2025) between the plotted Figs. 4–5 specimen curves and Fig. 7 summary markers due to omitted replicates and broad flat UTS plateaus (`7–32 MPa` in YS and `0.12–2.38%` in UE on unirradiated/$540\,^\circ\mathrm{C}$ states; `0.6–11.9 MPa` in YS and `0.01–0.08%` in UE on $330\,^\circ\mathrm{C}$ irradiated states). Sensitivity check in Sec. 4.2 confirms M3 vs M2b conclusions are invariant under Fig. 7 marker means. |
| **Yuan et al. (2025)**, *Phil. Mag. Lett.* 105(1), 2512307 (`KIT_1000183364`) | EUROFER97 (Heat 83697), BOR-60, $15\ \mathrm{dpa}$ at $330\,^\circ\mathrm{C}$, in-situ S/TEM FIB lamella ($50\text{–}150\ \mathrm{nm}$) | Table 1 defect inventory ($N_L=12.1\pm 0.7\times 10^{21}\ \mathrm{m}^{-3}, d_L=7.0\ \mathrm{nm}$; $N_c=3.0\pm 0.7\times 10^{21}\ \mathrm{m}^{-3}, d_c=2.1\ \mathrm{nm}$; $\rho_{d,0}\approx 10^{14}\ \mathrm{m}^{-2}$) & Sec. 3.2 straining stages (I: $0.1\%$, II network: $0.5\%$, III loop-free channel: $3.5\%$ estimated notched-lamella global strain) | Direct verbatim extraction from Table 1 (p. 5) and Section 3.2 (pp. 5–6). |
| **Bhattacharya et al. (2022)**, *J. Phys. Energy* 4, 034003 (`UKAEA-CCFE-PR2238`) | Review of RAFM (EUROFER97, F82H), FM, and ODS steels | Context on LTHE, critical dose $D_c$, $\sigma_{\mathrm{PIS}}$ vs $\sigma_{\mathrm{YS}}$ (Fig. 5), $\mathrm{UE}$ vs dose (Fig. 6), and Byun–Farrell (2004, 2008) framework | Direct reading of text (pp. 6–8) and visual inspection of Figs. 5–6. |

*(Note: SCK-CEN Kachko 2024 returned HTTP 403 and Springer `10.1007/s00161-023-01193-0` returned HTTP 503; neither was opened and neither is used in our quantitative analysis.)*

---

## 3. Theoretical Formulation & Competing Models

### 3.1 Unirradiated Work-Hardening Calibration (Zero Irradiation Fitting)

For an unirradiated tempered martensitic steel at test temperature $T_{\mathrm{test}}$, the true flow stress $\sigma_0(\varepsilon_p)$ follows the Kocks–Mecking–Estrin (Extended Voce) law referenced to the $0.2\%$-offset plastic yield strain $\varepsilon_y = 0.002$:
$$\sigma_0(\varepsilon_p) = \sigma_{\mathrm{sat}} - (\sigma_{\mathrm{sat}} - \sigma_{y0}) e^{-(\varepsilon_p - \varepsilon_y)/\varepsilon_r} + \theta_{\mathrm{IV}}(\varepsilon_p - \varepsilon_y), \qquad \theta_0(\varepsilon_p) = \frac{\sigma_{\mathrm{sat}} - \sigma_{y0}}{\varepsilon_r} e^{-(\varepsilon_p - \varepsilon_y)/\varepsilon_r} + \theta_{\mathrm{IV}}.$$
On the full Bridgman true stress–true strain curve of Terentyev et al. (2026) Fig. 21(a) ($\varepsilon_p \in [0.008, 0.79]$), this fits to $\mathrm{RMSE} = 4.80\ \mathrm{MPa}$ with $\sigma_{y0}=640.1\ \mathrm{MPa}$, $\sigma_{\mathrm{sat}}=810.9\ \mathrm{MPa}$, $\varepsilon_r=0.0427$, and $\theta_{\mathrm{IV}}=246.5\ \mathrm{MPa}$.

For bulk datasets reporting the three unirradiated tensile observables $(\sigma_{y0}, \sigma_{\mathrm{UTS},0}, \mathrm{UE}_{p,0})$ (with $\varepsilon_{u0} = \ln(1 + \mathrm{UE}_{p,0})$ and $\sigma_{\mathrm{PIS},0} = \sigma_{\mathrm{UTS},0}(1 + \mathrm{UE}_{p,0})$), the Voce law ($\theta_{\mathrm{IV}}=0$, and sensitivity-tested for $\theta_{\mathrm{IV}}/\sigma_{\mathrm{PIS},0} \in \{0, 0.2, 0.3\}$) is **uniquely and exactly inverted with zero free parameters** via the dimensionless curvature index
$$\mathcal{H}_0 \equiv \frac{\sigma_{\mathrm{PIS},0} - \sigma_{y0}}{(\varepsilon_{u0} - \varepsilon_y)\,\sigma_{\mathrm{PIS},0}} = \frac{e^x - 1}{x}, \qquad x \equiv \frac{\varepsilon_{u0} - \varepsilon_y}{\varepsilon_r}.$$
Because $(e^x-1)/x$ increases strictly from $1$ to $\infty$ on $(0,\infty)$, every convex unirradiated hardening curve ($\mathcal{H}_0 > 1$) yields a unique exact root $x$, fixing $\varepsilon_r = (\varepsilon_{u0}-\varepsilon_y)/x$ and $\sigma_{\mathrm{sat}} - \sigma_{y0} = \sigma_{\mathrm{PIS},0}\varepsilon_r e^x$. Checked directly on the full vector unirradiated curves of Chakin et al. (2025), this 3-point Voce inversion reproduces the entire uniform flow curve to $2.4\text{–}9.5\ \mathrm{MPa}$ RMSE.

### 3.2 Four Competing Irradiation Constitutive Models

Given an irradiated yield stress $\sigma_{y,\mathrm{irr}} > \sigma_{y0}$ ($\Delta\sigma_y = \sigma_{y,\mathrm{irr}} - \sigma_{y0}$), the onset of bulk tensile necking is governed by the **first** Considère plastic instability: the smallest plastic strain $\varepsilon_u \ge \varepsilon_y$ where the tangent hardening rate drops to the true stress,
$$\theta(\varepsilon_u) \le \sigma(\varepsilon_u) \quad \Longleftrightarrow \quad \frac{ds}{d\varepsilon_p}\bigg|_{\varepsilon_u} = \left[\theta(\varepsilon_u) - \sigma(\varepsilon_u)\right] e^{-\varepsilon_u} \le 0.$$
*(Accounting for elastic lateral contraction $A = A_0\exp(-\varepsilon_p - 2\nu\sigma/E)$ modifies Considère to $\theta = \sigma/(1 - 2\nu\sigma/E)$; as verified in Sec. 5.3, across all 33 low-$T$ conditions this shifts $\mathrm{UE}_p$ by $\le 0.047\%$ and $\sigma_{\mathrm{PIS}}$ by $\le 0.28\ \mathrm{MPa}$, confirming the standard rigid-plastic Considère criterion is accurate to $<0.05\%$ strain.)*

1. **Model M1 — Strict Strain-Shift / Constant-$\sigma_{\mathrm{PIS}}$ (Byun–Farrell, 0 extra params):**
   $\sigma_{\mathrm{M1}}(\varepsilon_p) = \sigma_0(\varepsilon_p + \varepsilon_{\mathrm{shift}})$ with $\sigma_0(\varepsilon_{\mathrm{shift}} + \varepsilon_y) = \sigma_{y,\mathrm{irr}}$. Predicts $\sigma_{\mathrm{PIS,M1}} = \sigma_{\mathrm{PIS},0}$ for $\sigma_{y,\mathrm{irr}} < \sigma_{\mathrm{PIS},0}$ and immediate necking ($\mathrm{UE}_p = 0$, $\sigma_{\mathrm{PIS,M1}} = \sigma_{y,\mathrm{irr}}$) for $\sigma_{y,\mathrm{irr}} \ge \sigma_{\mathrm{PIS},0}$.

2. **Model M2a — Homogeneous Additive Hardening + Considère (0 extra params):**
   $\sigma_{\mathrm{M2a}}(\varepsilon_p) = \sigma_0(\varepsilon_p) + \Delta\sigma_y$, $\theta_{\mathrm{M2a}}(\varepsilon_p) = \theta_0(\varepsilon_p)$. For Voce hardening, this admits the exact closed-form solution
   $$\varepsilon_{u,\mathrm{M2a}} = \max\!\left(\varepsilon_y,\; \varepsilon_{u0} - \varepsilon_r\ln\!\left(1 + \frac{\Delta\sigma_y}{\sigma_{\mathrm{sat}}}\right)\right), \qquad \Delta\sigma_{\mathrm{PIS,M2a}} = \frac{\Delta\sigma_y}{1 + \varepsilon_r}\quad (\varepsilon_{u,\mathrm{M2a}} > \varepsilon_y).$$

3. **Model M2b — Homogeneous RSS Obstacle Superposition + Considère (0 extra params; fixed athermal fraction $\sigma_{\mathrm{lat}} = 0.45\,\sigma_{y0}$, sensitivity-tested across $[0, 0.60]$ and exponent $p \in [1,3]$):**
   Forest dislocations and static irradiation obstacles of comparable strength superpose in quadrature (Koppenaal–Kuhlmann-Wilsdorf / Kocks):
   $$\sigma_{\mathrm{M2b}}(\varepsilon_p) = \sigma_{\mathrm{lat}} + \sqrt{\sigma_d(\varepsilon_p)^2 + \sigma_{\mathrm{obs},0}^2}, \qquad \sigma_{\mathrm{obs},0}^2 \equiv (\sigma_{y,\mathrm{irr}} - \sigma_{\mathrm{lat}})^2 - (\sigma_{y0} - \sigma_{\mathrm{lat}})^2,$$
   where $\sigma_d(\varepsilon_p) \equiv \sigma_0(\varepsilon_p) - \sigma_{\mathrm{lat}}$. Although no loops are cleared, RSS naturally dilutes the work-hardening rate to $\theta_{\mathrm{M2b}}(\varepsilon_p) = [\sigma_d(\varepsilon_p)/\sigma_{\mathrm{tot}}(\varepsilon_p)]\,\theta_0(\varepsilon_p) < \theta_0(\varepsilon_p)$.

4. **Model M3 — Coupled RSS + Two-Step Yuan–Erlang Dislocation-Channeling Loop Clearance (2 universal microstructural parameters $(\varepsilon_0, f_{\mathrm{cl}})$ calibrated once on Fig. 21a):**
   Split the irradiation obstacle variance $\sigma_{\mathrm{obs},0}^2 \propto \sum_i \alpha_i^2 N_i d_i$ into a **clearable dislocation-loop fraction** $f_{\mathrm{cl}}$ ($\sigma_{\mathrm{cl},0}^2 = f_{\mathrm{cl}}\sigma_{\mathrm{obs},0}^2$) and a **non-clearable residual fraction** $1 - f_{\mathrm{cl}}$ ($\sigma_{\mathrm{res}}^2 = (1-f_{\mathrm{cl}})\sigma_{\mathrm{obs},0}^2$; cavities, precipitates, solute clusters, and sessile $\langle 100\rangle$ reaction remnants).
   
   Following Yuan et al.'s (2025) direct *in-situ* S/TEM sequence (Stage I free loops $N_L^{\mathrm{free}}$ $\to$ Stage II pinned dislocation–loop network complexes $N_L^{\mathrm{net}}$ $\to$ Stage III loop-free channel absorption), the two-step Orowan sweeping chain with characteristic clearance scale $\varepsilon_0 = b/(M\chi d_L)$ obeys
   $$\frac{dN_L^{\mathrm{free}}}{d\varepsilon_p} = -\frac{N_L^{\mathrm{free}}}{\varepsilon_0}, \qquad \frac{dN_L^{\mathrm{net}}}{d\varepsilon_p} = +\frac{N_L^{\mathrm{free}}}{\varepsilon_0} - \frac{N_L^{\mathrm{net}}}{\varepsilon_0} \implies N_L^{\mathrm{tot}}(\Delta\varepsilon_p) = N_{L0}\left(1 + \frac{\Delta\varepsilon_p}{\varepsilon_0}\right)e^{-\Delta\varepsilon_p/\varepsilon_0},$$
   where $\Delta\varepsilon_p = \max(0, \varepsilon_p - \varepsilon_y)$. Substituting $g_{\mathrm{cl}}(\Delta\varepsilon_p) = (1 + \Delta\varepsilon_p/\varepsilon_0)e^{-\Delta\varepsilon_p/\varepsilon_0}$ into RSS gives the exact flow stress and tangent work-hardening rate:
   $$\sigma_{\mathrm{M3}}(\varepsilon_p) = \sigma_{\mathrm{lat}} + \underbrace{\sqrt{\sigma_d(\varepsilon_p)^2 + \sigma_{\mathrm{cl},0}^2\, g_{\mathrm{cl}}(\Delta\varepsilon_p) + \sigma_{\mathrm{res}}^2}}_{\sigma_{\mathrm{tot}}(\varepsilon_p)},$$
   $$\theta_{\mathrm{M3}}(\varepsilon_p) = \underbrace{\frac{\sigma_d(\varepsilon_p)}{\sigma_{\mathrm{tot}}(\varepsilon_p)}\,\theta_0(\varepsilon_p)}_{\theta_{\mathrm{hom}}(\varepsilon_p)} \;-\; \underbrace{\frac{f_{\mathrm{cl}}\,\sigma_{\mathrm{obs},0}^2}{2\,\varepsilon_0^2\,\sigma_{\mathrm{tot}}(\varepsilon_p)}\,\Delta\varepsilon_p\,e^{-\Delta\varepsilon_p/\varepsilon_0}}_{\mathcal{S}_{\mathrm{ch}}(\varepsilon_p)\ \ge\ 0}.$$

### 3.3 Exact Limiting Cases & Consistent Dimensionless Instability Regime Law

- **Limit $f_{\mathrm{cl}} \to 0$ or $\varepsilon_0 \to \infty$:** $\mathcal{S}_{\mathrm{ch}} \equiv 0$, reducing identically to homogeneous RSS Considère (M2b).
- **Limit $\Delta\sigma_y \to 0$ (high-$T_{\mathrm{irr}} \ge 450\,^\circ\mathrm{C}$ thermal defect annealing):** $\sigma_{\mathrm{obs},0} \to 0 \implies \sigma_{\mathrm{M3}} \to \sigma_0$, recovering unirradiated Considère ($\varepsilon_u \to \varepsilon_{u0}$).
- **Limit $\Delta\varepsilon_p \gg \varepsilon_0$ (post-clearance Stage IV recovery):** $g_{\mathrm{cl}} \to 0, \mathcal{S}_{\mathrm{ch}} \to 0$, so $\sigma_{\mathrm{M3}}(\varepsilon_p) \to \sigma_{\mathrm{lat}} + \sqrt{\sigma_d(\varepsilon_p)^2 + \sigma_{\mathrm{res}}^2}$, recovering Stage IV hardening with a persistent residual stress offset $\Delta\sigma_{\mathrm{res}}$—explaining the high-strain recovery in Terentyev et al. (2026) Fig. 21(a).
- **Exact Dimensionless Instability Boundary:** The channeling softening modulus $\mathcal{S}_{\mathrm{ch}}(\Delta\varepsilon_p)$ peaks at $\Delta\varepsilon_p = \varepsilon_0$ ($\varepsilon = \varepsilon_y + \varepsilon_0$). To remain strictly within the pre-necking unirradiated domain (avoiding unphysical post-necking pure-Voce decay when $\varepsilon_{u0} < \varepsilon_y + \varepsilon_0$, e.g., at $T_{\mathrm{test}} = 450\text{–}550\,^\circ\mathrm{C}$), we evaluate the **Hardening-Exhaustion Number** $\Pi_{\mathrm{ex}}$ and **Channeling-Softening Number** $\Pi_{\mathrm{ch}}$ at the bounded pre-necking reference strain $\varepsilon_{\mathrm{ref}} \equiv \min(\varepsilon_y + \varepsilon_0,\; \varepsilon_{u0})$, where $\theta_0(\varepsilon_{\mathrm{ref}}) \ge \sigma_0(\varepsilon_{\mathrm{ref}}) > 0$ strictly:
  $$\Pi_{\mathrm{ex}} \equiv \frac{\sigma_{\mathrm{M3}}(\varepsilon_{\mathrm{ref}})}{\theta_{\mathrm{hom}}(\varepsilon_{\mathrm{ref}})}, \qquad \Pi_{\mathrm{ch}} \equiv \frac{\mathcal{S}_{\mathrm{ch}}(\varepsilon_{\mathrm{ref}})}{\theta_{\mathrm{hom}}(\varepsilon_{\mathrm{ref}})}.$$
  The Considère condition $\theta_{\mathrm{M3}}(\varepsilon_{\mathrm{ref}}) \le \sigma_{\mathrm{M3}}(\varepsilon_{\mathrm{ref}})$ becomes the exact additive criterion
  $$\boxed{\Pi_{\mathrm{ex}} + \Pi_{\mathrm{ch}} \ge 1,}$$
  which uniquely and consistently partitions the entire $(\Pi_{\mathrm{ex}}, \Pi_{\mathrm{ch}})$ plane into four non-overlapping regimes:
  - **Regime I** ($\Pi_{\mathrm{ex}} + \Pi_{\mathrm{ch}} < 1$): stable uniform work hardening past $\varepsilon_{\mathrm{ref}}$.
  - **Regime IIa** ($\Pi_{\mathrm{ex}} \ge 1,\ \Pi_{\mathrm{ch}} < 1$): hardening-exhaustion dominated Considère instability ($\theta_{\mathrm{M3}}(\varepsilon_{\mathrm{ref}}) > 0$; homogeneous hardening exhaustion alone reaches Considère by $\varepsilon_{\mathrm{ref}}$).
  - **Regime IIb** ($\Pi_{\mathrm{ex}} < 1,\ \Pi_{\mathrm{ch}} < 1,\ \Pi_{\mathrm{ex}}+\Pi_{\mathrm{ch}} \ge 1$): synergistic Considère + channeling instability (neither mechanism alone triggers necking by $\varepsilon_{\mathrm{ref}}$, yet their sum crosses $1$).
  - **Regime III** ($\Pi_{\mathrm{ch}} \ge 1 \iff \theta_{\mathrm{M3}}(\varepsilon_{\mathrm{ref}}) \le 0$): **intrinsic material softening ($\theta_{\mathrm{M3}} \le 0$ at $\varepsilon_{\mathrm{ref}}$)** driven by loop-clearance avalanche, triggering immediate plastic instability and super-geometric post-peak load drop.

---

## 4. Quantitative Results

### 4.1 Calibration on Bridgman Stereo-DIC True Curve & Microscopic Consistency

On Terentyev et al. (2026) Fig. 21(a) ($2.1\ \mathrm{dpa}$ at $300\,^\circ\mathrm{C}$, $T_{\mathrm{test}}=20\,^\circ\mathrm{C}$, Fig. 1a–b):

| Model on Fig. 21(a) ($2.1\ \mathrm{dpa}$) | Full-Curve RMSE (MPa) | $\theta[0.02,0.05]$ | $\theta[0.05,0.12]$ | $\theta[0.12,0.20]$ | $\theta[0.20,0.35]$ | $\theta[0.35,0.50]$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **Observed ($2.1\ \mathrm{dpa}$)** | — | **560.8** | **107.1** | **327.4** | **315.2** | **251.9** |
| Unirradiated ($0\ \mathrm{dpa}$ Voce+IV) | 4.80 | 2123.6 | 851.8 | 353.2 | 255.4 | 246.7 |
| M1 (Pure Strain-Shift, $\varepsilon_s=0.232$) | 8.48 | 254.6 | 249.1 | 246.9 | 246.5 | 246.5 |
| M2a (Homog. Additive, yield-anchored) | 90.37 | 2123.6 | 851.8 | 353.2 | 255.4 | 246.7 |
| M2b (Homog. RSS, yield-anchored) | 50.73 | 1647.0 | 692.1 | 294.0 | 216.0 | 212.0 |
| **M3 (2-Step Yuan–Erlang)** | **7.99** | **434.8** | **362.2** | **289.2** | **232.3** | **227.1** |
| M3 (Avrami $p=2$) | 7.39 | 597.5 | 273.4 | 311.9 | 232.9 | 227.1 |

- **Calibrated parameters (M3 Erlang-2, $\sigma_{\mathrm{lat}}=250\ \mathrm{MPa}$):** $\sigma_{\mathrm{cl},0} = 323.6 \pm 5.4\ \mathrm{MPa}$, $\sigma_{\mathrm{res}} = 282.5 \pm 1.2\ \mathrm{MPa}$, $\varepsilon_0 = \mathbf{0.0229 \pm 0.0010}$, $f_{\mathrm{cl}} = \mathbf{0.568 \pm 0.008}$.
- **Non-monotonic dip-and-recovery in continuous $\theta_{\mathrm{M3,Erlang2}}(\varepsilon)$:** As shown by the continuous green curve in Fig. 1(b), $\theta_{\mathrm{M3,Erlang2}}(\varepsilon)$ exhibits an explicit non-monotonic dip to **$338.2\ \mathrm{MPa}$ at $\varepsilon = 0.0502$** followed by recovery to **$370.2\ \mathrm{MPa}$ at $\varepsilon = 0.0862$** (the coarse 5-window averages in the table above appear monotonic solely because the local minimum straddles the $0.05$ window boundary, whereas M3 Avrami $p=2$ places the dip cleanly inside $[0.05, 0.12]$ at $273.4\ \mathrm{MPa} \to 311.9\ \mathrm{MPa}$).
- **Semi-quantitative microscopic consistency (Yuan et al. 2025, $15\ \mathrm{dpa}$):** Using $b=0.248\ \mathrm{nm}$, $M=3.06$, and measured loop diameter $d_L=7.0\ \mathrm{nm}$, $\varepsilon_0 = 0.0229$ yields Orowan loop-capture efficiency $\chi = b/(M d_L \varepsilon_0) = \mathbf{0.505}$ and 50%-clearance strain $1.678\,\varepsilon_0 = \mathbf{3.85\%}$, consistent as a semi-quantitative order-of-magnitude check with Yuan et al.'s estimated notched-lamella Stage III loop-free channel strain ($\approx 3.5\%$).

![Bridgman true stress-strain calibration, continuous theta(eps) non-monotonic dip/recovery, and 20/20 falsification of strict constant-sigma_PIS](figures/fig1_bridgman_and_falsification.png)

### 4.2 Zero-Fit Out-of-Sample Predictions Across All 43 Bulk Conditions (3 Reactors, 0.7–23.3 dpa)

Transferring $(\varepsilon_0 = 0.0229, f_{\mathrm{cl}} = 0.568)$ with **zero parameter adjustment** to all 43 bulk tensile conditions yields (Fig. 2):

| Dataset / Stratum ($n$) | Model | $\mathrm{UE}_p$ RMSE (%) | $\mathrm{UE}_p$ MAE (%) | $\mathrm{UE}_p$ Bias (%) | $\mathrm{UE}_p$ $r$ | $\sigma_{\mathrm{PIS}}$ RMSE (MPa) | $\sigma_{\mathrm{PIS}}$ Bias (MPa) |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **All 43 conditions ($n=43$)** | M1 | 0.98 | 0.81 | $-0.66$ | $+0.900$ | 47.9 | $-41.5$ |
| | M2a | 3.30 | 2.40 | $+2.24$ | $+0.352$ | 66.9 | $+44.4$ |
| | M2b | 2.64 | 1.94 | $+1.76$ | $+0.477$ | 26.5 | $+10.0$ |
| | **M3 (Zero-Fit)** | **0.74** | **0.54** | **$+0.26$** | **$+0.883$** | **26.7** | **$-17.1$** |
| **Low-$T_{\mathrm{irr}} \le 350\,^\circ\mathrm{C}$ ($n=33$)** | M1 | 1.07 | 0.91 | $-0.73$ | $+0.817$ | 51.9 | $-46.6$ |
| | M2a | 3.75 | 3.01 | $+3.00$ | $+0.486$ | 75.4 | $+62.9$ |
| | M2b | 3.00 | 2.40 | $+2.39$ | $+0.598$ | 26.9 | $+18.8$ |
| | **M3 (Zero-Fit)** | **0.78** | **0.58** | **$+0.44$** | **$+0.830$** | **26.4** | **$-16.1$** |
| Bhattacharya 2021 (HFIR, $3.1\ \mathrm{dpa}$, $n=20$) | M1 | 1.24 | 1.13 | $-0.85$ | $+0.808$ | 61.0 | $-59.3$ |
| | M2b | 3.68 | 3.24 | $+3.24$ | $+0.731$ | 26.9 | $+19.5$ |
| | **M3 (Zero-Fit)** | **0.88** | **0.65** | **$+0.55$** | **$+0.828$** | **32.0** | **$-26.6$** |
| Terentyev 2026 B4 (BR2, $0.7\text{–}1.4\ \mathrm{dpa}$, $\le 350\,^\circ\mathrm{C}$, $n=9$) | M1 | 0.84 | 0.68 | $-0.66$ | $+0.913$ | 39.3 | $-34.3$ |
| | M2b | 1.22 | 0.86 | $+0.82$ | $+0.698$ | 25.1 | $+12.2$ |
| | **M3 (Zero-Fit)** | **0.67** | **0.50** | **$+0.24$** | **$+0.887$** | **16.7** | **$-0.5$** |
| Chakin 2025 (BOR-60, $21\ \mathrm{dpa}$, $330\,^\circ\mathrm{C}$, $n=4$) | M1 | 0.31 | 0.30 | $-0.30$ | — | 12.7 | $-11.0$ |
| | M2b | 1.80 | 1.70 | $+1.70$ | $+0.208$ | 30.6 | $+29.7$ |
| | **M3 (Zero-Fit)** | **0.39** | **0.38** | **$+0.38$** | $+0.361$ | **5.4** | **$+1.6$** |
| High-$T_{\mathrm{irr}} \ge 450\,^\circ\mathrm{C}$ annealed ($n=10$) | M3 (Zero-Fit) | **0.57** | **0.43** | $-0.37$ | **$+0.982$** | **27.4** | $-20.4$ |

- **Chakin 2025 Fig. 7 marker-mean sensitivity ($330\,^\circ\mathrm{C}$, $n=4$):** Evaluating M2b and M3 directly on the Fig. 7 summary marker means (`chakin2025_fig7_markers.csv`) instead of the Figs. 4–5 curve means yields **M3 $\mathrm{UE}_p\ \mathrm{RMSE} = 0.43\%$ ($\sigma_{\mathrm{PIS}}\ \mathrm{RMSE} = 7.0\ \mathrm{MPa}$)** vs **M2b $\mathrm{UE}_p\ \mathrm{RMSE} = 2.24\%$ ($\sigma_{\mathrm{PIS}}\ \mathrm{RMSE} = 38.0\ \mathrm{MPa}$)**, confirming complete invariance to Chakin's internal Figs. 4–5 vs Fig. 7 replicate differences.

![Parity plots of predicted vs measured UE_p and sigma_PIS across all 43 bulk conditions](figures/fig2_bulk_predictions_43cond.png)

### 4.3 Leave-One-Dataset-Out (LODO) & Leave-One-Variant-Out (LOVO) Cross-Validation

- **LODO hold-out Terentyev 2026 B4 ($n=9$):** trained on HFIR + BOR-60 ($\varepsilon_0=0.0322, f_{\mathrm{cl}}=0.990$) $\to$ $\mathrm{UE}_p\ \mathrm{RMSE} = \mathbf{0.67\%}$, $\mathrm{MAE}=0.51\%$, $\sigma_{\mathrm{PIS}}\ \mathrm{RMSE}=\mathbf{17.3\ \mathrm{MPa}}$.
- **LODO hold-out Chakin 2025 ($n=4$):** trained on HFIR + BR2 ($\varepsilon_0=0.0320, f_{\mathrm{cl}}=0.989$) $\to$ $\mathrm{UE}_p\ \mathrm{RMSE} = \mathbf{0.41\%}$, $\mathrm{MAE}=0.40\%$, $\sigma_{\mathrm{PIS}}\ \mathrm{RMSE}=\mathbf{5.5\ \mathrm{MPa}}$.
- **LODO hold-out Bhattacharya 2021 ($n=20$):** trained only on 13 BR2+BOR-60 low-$T$ points ($\varepsilon_0=0.0076, f_{\mathrm{cl}}=0.473$) $\to$ $\mathrm{UE}_p\ \mathrm{RMSE} = 1.68\%$, $\mathrm{MAE}=1.20\%$, $\sigma_{\mathrm{PIS}}\ \mathrm{RMSE}=48.1\ \mathrm{MPa}$ — highlighting why anchoring $(\varepsilon_0, f_{\mathrm{cl}})$ with post-necking true flow data (Fig. 21a, which achieves $0.88\%$ RMSE on Bhattacharya!) resolves the $(\varepsilon_0, f_{\mathrm{cl}})$ degeneracy inherent in small low-$\mathrm{UE}_p$ bulk-only subsets.
- **LOVO across all 10 Bhattacharya variants ($n=20$):** $\varepsilon_0 = 0.0317 \pm 0.0027$, $f_{\mathrm{cl}} = 0.954 \pm 0.109$ $\to$ $\mathrm{UE}_p\ \mathrm{RMSE} = \mathbf{0.88\%}$, $\mathrm{MAE}=0.68\%$, $\sigma_{\mathrm{PIS}}\ \mathrm{RMSE}=\mathbf{34.2\ \mathrm{MPa}}$.

### 4.4 Fractional Mechanism Decomposition & Consistent Regime Phase Diagram

| Dose / Condition Group ($n$) | Mean $\Delta\sigma_y$ (MPa) | $\mathrm{UE}_0 \to \mathrm{UE}_{\mathrm{obs}}$ (M3) | Incremental [Hom / Chan] | **Shapley Analytic [Hom / Chan]** | **Shapley Exact-Int [Hom / Chan]** | Considère Force @ $\varepsilon_u$ [Hom / Chan] | Mean $(\Pi_{\mathrm{ex}}, \Pi_{\mathrm{ch}})$ | Regimes `[I / IIa / IIb / III]` |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| Terentyev $0.7\text{–}1.4\ \mathrm{dpa}$ ($275\text{–}350\,^\circ\mathrm{C}$, $n=9$) | $+101$ | $2.83\% \to 1.69\%$ ($1.93\%$) | 34.4% / **65.6%** | 25.6% / **74.4%** | 30.1% / **69.9%** | 56.9% / 43.1% | $(1.00, 1.05)$ | `3 / 2 / 0 / 4` |
| Bhattacharya $3.1\ \mathrm{dpa}$ RT ($25\,^\circ\mathrm{C}$, $n=10$) | $+222$ | $8.18\% \to 1.94\%$ ($2.31\%$) | 37.4% / **62.6%** | 35.7% / **64.3%** | 41.1% / **58.9%** | 42.2% / **57.8%** | $(0.51, 0.94)$ | `3 / 0 / 4 / 3` |
| Bhattacharya $3.1\ \mathrm{dpa}$ $300\,^\circ\mathrm{C}$ ($n=10$) | $+173$ | $4.56\% \to 1.23\%$ ($1.96\%$) | 36.8% / **63.2%** | 28.3% / **71.7%** | 32.6% / **67.4%** | 40.2% / **59.8%** | $(0.70, 1.16)$ | `2 / 0 / 3 / 5` |
| Chakin $20.8\text{–}22.1\ \mathrm{dpa}$ ($330\,^\circ\mathrm{C}$, $n=4$) | $+543$ | $3.82\% \to 0.30\%$ ($0.68\%$) | 57.6% / 42.4% | 42.2% / **57.8%** | 42.7% / **57.3%** | 43.1% / **56.9%** | $(1.61, 4.58)$ | `0 / 0 / 0 / 4` |
| **All low-$T_{\mathrm{irr}} \le 350\,^\circ\mathrm{C}$ ($n=33$)** | **$+213$** | **$5.09\% \to 1.46\%$ ($1.90\%$)** | **38.8% / 61.2%** | **31.5% / 68.5%** | **35.7% / 64.3%** | **45.7% / 54.3%** | **$(0.83, 1.48)$** | **`8 / 2 / 7 / 16`** |

- All 10 high-$T_{\mathrm{irr}} \ge 450\,^\circ\mathrm{C}$ annealed conditions lie cleanly outside Regime III (`7` in Regime I, `3` in Regime IIa with $\Pi_{\mathrm{ch}} \le 0.25$ and $\min_{\varepsilon \le \varepsilon_{u0}} \theta_{\mathrm{M3}} \ge +278.6\ \mathrm{MPa}$).
- Across the 33 low-$T$ hardened conditions, **16/33** (including **4/4** at $\sim 21\ \mathrm{dpa}$) enter **Regime III** ($\Pi_{\mathrm{ch}} \ge 1 \iff \theta_{\mathrm{M3}}(\varepsilon_{\mathrm{ref}}) \le 0$) directly at $\varepsilon_{\mathrm{ref}}$, **7/33** lie in **Regime IIb** (synergistic), **2/33** in **Regime IIa**, and **8/33** in **Regime I**; as a separate diagnostic, **23/33** reach $\theta_{\mathrm{M3}}(\varepsilon) < 0$ at some strain strictly prior to $\varepsilon_{u0}$.

![Exact 4-region instability regime phase diagram and fractional attribution of uniform elongation loss](figures/fig3_regime_map_and_decomposition.png)

### 4.5 High-Dose ($21\ \mathrm{dpa}$) Exact-Equilibrium 1D Axisymmetric Necking Bar ($L_0/D_0=5.0$)

To verify whether geometric necking alone can account for the abrupt post-peak drop in Chakin et al. (2025) Figs. 4–5 (cylindrical gauge $L_0=10\ \mathrm{mm}, D_0=2\ \mathrm{mm}$, Fig. 2), we solve the **implicit Backward-Euler 1D axisymmetric viscoplastic necking PDE** satisfying **exact local axial force equilibrium** at every axial station $z_0 \in [0, L_0]$ and every strain step:
$$F(z_0) = A(z_0)\,B(\zeta(z_0))\,\sigma_{\mathrm{eff}}(z_0)\,\left(\frac{\dot{\varepsilon}(z_0)}{\dot{\varepsilon}_0}\right)^m = F_{\mathrm{macro}} = \text{const}, \qquad \frac{1}{L_0}\int_0^{L_0} e^{\varepsilon(z_0)}\,dz_0 = 1 + e_{\mathrm{macro}},$$
with exact local incompressibility $A(z_0) = A_0(z_0) e^{-\varepsilon(z_0)}$, exact local Eulerian Bridgman triaxiality $B(\zeta) = (1+2/\zeta)\ln(1+\zeta/2)$ ($\zeta = a\,d^2a/dz^2 > 0$), and Aifantis (1984) explicit gradient hardening stress $\sigma_{\mathrm{eff}}(z_0) = \sigma_{\mathrm{const}}(\varepsilon) - c_{\mathrm{aif}}\sigma_{\mathrm{ref}}\ell_g^2\,\partial_{z_0}^2\varepsilon$ ($c_{\mathrm{aif}}=0.25, \ell_g = D_0/2 = 1.0\ \mathrm{mm}$, homogeneous Neumann BCs $\partial_{z_0}\varepsilon|_{0,L_0}=0$, $m=0.008$, $\delta_0=10^{-3}$). Across all simulations below, the maximum equilibrium residual $\max_{z_0}|F(z_0) - F_{\mathrm{macro}}|/F_{\mathrm{macro}} \le \mathbf{1.03\times 10^{-11}}$ (Fig. 4).

For an apples-to-apples comparison to the rigid-plastic 1D bar, Chakin's experimental post-peak slopes are computed **after subtracting elastic unloading** ($\frac{1}{s_0}\frac{ds}{de_p}$):

| Chakin 2025 ($330\,^\circ\mathrm{C}$, ~21 dpa) | Exp. $\mathrm{UE}_p$ | Exp. $\frac{1}{s_0}\frac{ds}{de_p}$ ($0.5\%, 1.0\%$) | M2b (No Softening): $\mathrm{UE}_p$, slope @ $1.0\%$ | M3 (Zero-Fit Erlang-2): $\mathrm{UE}_p$, slope @ $0.5\%, 1.0\%, 2.0\%$ | Max Eq. Residual |
| :--- | :---: | :---: | :---: | :---: | :---: |
| `980/780` $25\,^\circ\mathrm{C}$ ($20.8\ \mathrm{dpa}$) | $0.31\%$ | $-7.68,\ -9.07$ | $2.72\%,\ -0.17$ | $0.56\%,\ -0.73,\ -1.39,\ -5.51$ | $1.0\times 10^{-11}$ |
| `980/780` $325\,^\circ\mathrm{C}$ ($20.8\ \mathrm{dpa}$) | $0.21\%$ | $-11.26,\ -9.31$ | $1.67\%,\ -0.32$ | $0.64\%,\ -0.93,\ -2.09,\ -7.03$ | $1.0\times 10^{-11}$ |
| `1100/700` $25\,^\circ\mathrm{C}$ ($22.1\ \mathrm{dpa}$) | $0.41\%$ | $-7.13,\ \text{frac.}$ | $1.79\%,\ -0.28$ | $0.72\%,\ -0.77,\ -1.48,\ -5.22$ | $1.0\times 10^{-11}$ |
| `1100/700` $325\,^\circ\mathrm{C}$ ($22.1\ \mathrm{dpa}$) | $0.30\%$ | $-7.03,\ -6.84$ | $1.17\%,\ -0.48$ | $0.70\%,\ -1.13,\ -2.53,\ -6.23$ | $1.0\times 10^{-11}$ |

- M2b (no softening) fails decisively both on $\mathrm{UE}_p$ ($4\times\text{–}9\times$ too high) and post-peak slope ($-0.17\text{ to }-0.48$, $15\times\text{–}50\times$ too flat).
- Zero-fit M3 collapses $\mathrm{UE}_p$ into $0.56\text{–}0.72\%$ and drives **super-geometric post-peak softening slopes** ($-5.22\text{ to }-7.03$ at $\Delta e_p = 2.0\%$, exceeding the zero-softening geometric bound $-L_0/D_0 = -5.0$ on all four conditions), matching the $325\,^\circ\mathrm{C}$ load drop closely beyond $2\%$ strain. The steeper initial drop at $\Delta e_p = 0.5\%$ in Chakin's $20.8\text{–}22.1\ \mathrm{dpa}$ curves ($\frac{1}{s_0}\frac{ds}{de_p} = -7.03\text{ to }-11.26$) compared to M3 ($\approx -0.73\text{ to }-1.13$ at $0.5\%$) indicates a shorter high-dose clearance incubation strain than at $2.1\ \mathrm{dpa}$ and/or 3D oblique shear-band localization.

![Exact-equilibrium 1D axisymmetric necking bar simulations vs Chakin 2025 extracted vector curves](figures/fig4_chakin_1d_necking_bar.png)

---

## 5. Convergence & Sensitivity Audit

### 5.1 Considère Root-Finder Grid Convergence (Low-$T$, $n=33$)
Relied resolution: $n_{\mathrm{grid}}=5001$; verified up to $n_{\mathrm{grid}}=20001$:
- $n_{\mathrm{grid}} = 501 \to 2001 \to 5001 \to 10001 \to 20001$: $\max|\Delta\mathrm{UE}_p| \le 2.5\times 10^{-12}\%$, $\max|\Delta\sigma_{\mathrm{PIS}}| \le 2.3\times 10^{-11}\ \mathrm{MPa}$.

### 5.2 Exact-Equilibrium 1D Axisymmetric Necking Bar Convergence (M3, `980/780` $325\,^\circ\mathrm{C}$, $c_{\mathrm{aif}}=0.25, \ell_g=1.0\ \mathrm{mm}$)
Relied resolution: $N_z=161, \Delta e = 10^{-4}$; verified two refinements beyond up to $N_z=641, \Delta e = 2.5\times 10^{-5}$:

| Mesh $N_z$ | Step $\Delta e$ | $\mathrm{UE}_p$ (%) | UTS (MPa) | Slope @ $0.5\%$ | Slope @ $1.0\%$ | Slope @ $2.0\%$ | Max Eq. Residual | Max Length Residual |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 41 | $4.0\times 10^{-4}$ | 0.6370 | 932.632 | $-0.9371$ | $-2.3175$ | $-7.1770$ | $9.88\times 10^{-12}$ | $2.84\times 10^{-13}$ |
| 81 | $2.0\times 10^{-4}$ | 0.6369 | 932.631 | $-0.9341$ | $-2.1517$ | $-7.0711$ | $9.99\times 10^{-12}$ | $2.98\times 10^{-14}$ |
| **161** | **$1.0\times 10^{-4}$** | **0.6368** | **932.631** | **$-0.9332$** | **$-2.0921$** | **$-7.0297$** | **$1.03\times 10^{-11}$** | **$2.51\times 10^{-14}$** |
| 321 | $5.0\times 10^{-5}$ | 0.6368 | 932.631 | $-0.9329$ | $-2.0664$ | $-7.0148$ | $1.00\times 10^{-11}$ | $2.22\times 10^{-15}$ |
| 641 | $2.5\times 10^{-5}$ | 0.6368 | 932.631 | $-0.9327$ | $-2.0546$ | $-7.0072$ | $9.99\times 10^{-12}$ | $4.44\times 10^{-16}$ |

Across $N_z = 161 \to 641$, $\mathrm{UE}_p$ (`0.6368%`) and $\mathrm{UTS}$ (`932.631 MPa`) are invariant to 4–6 significant digits, `sl@0.5%` and `sl@2.0%` change by $<0.32\%$, and `sl@1.0%` converges monotonically within $1.8\%$ (`-2.092 -> -2.066 -> -2.055`) while holding exact axial equilibrium to $\le 1.03\times 10^{-11}$.

### 5.3 Model & Parameter Sensitivity (Zero-Fit Transfer on Low-$T$ $n=33$)
- **Elastic Considère correction ($\theta(1 - 2\nu\sigma/E(T)) = \sigma$, $\nu=0.30$, $E(T)=219-0.073T\ \mathrm{GPa}$):** across all 33 low-$T$ conditions, $\max|\Delta\mathrm{UE}_p| = \mathbf{0.047\%}$ and $\max|\Delta\sigma_{\mathrm{PIS}}| = \mathbf{0.28\ \mathrm{MPa}}$.
- **Athermal stress fraction $\sigma_{\mathrm{lat}}/\sigma_{y0}$:** across $0.00 \to 0.30 \to 0.45$, M3 $\mathrm{UE}_p$ RMSE remains tightly clustered at **$0.75\% \to 0.77\% \to 0.78\%$** ($\sigma_{\mathrm{PIS}}$ RMSE $23.6\text{–}26.4\ \mathrm{MPa}$, $r=0.830\text{–}0.845$), vs M2b $3.00\text{–}3.18\%$ throughout. Only at unrealistically high $\sigma_{\mathrm{lat}}/\sigma_{y0}=0.60$ does RMSE rise to $1.32\%$.
- **Obstacle-superposition RSS exponent $p \in \{1.0, 1.5, 2.0, 2.5, 3.0\}$ (each re-calibrated on Fig. 21a and transferred zero-fit to all 33 low-$T$ states):** M3 achieves $\mathrm{UE}_p$ RMSE $= 0.79\%\ (p=1.0),\ \mathbf{0.76\%}\ (p=1.5),\ \mathbf{0.78\%}\ (p=2.0),\ 0.85\%\ (p=2.5),\ 0.97\%\ (p=3.0)$ ($\sigma_{\mathrm{PIS}}$ RMSE $22.5\text{–}35.0\ \mathrm{MPa}$), confirming robustness across the entire physical superposition family.
- **Clearance kernel choice:** `erlang2` ($0.78\%$ RMSE, $26.4\ \mathrm{MPa}$, $r=0.830$) outperforms 1-step `exp` ($1.20\%$ RMSE, $39.5\ \mathrm{MPa}$, $r=0.617$, because $p=1$ softens prematurely at yield), while `avrami15` ($1.01\%$, $25.3\ \mathrm{MPa}$) and `avrami20` ($0.92\%$, $21.1\ \mathrm{MPa}$, $r=0.869$) confirm that the physical two-stage delayed clearance structure is essential and robust.
- **Stage-IV ratio $\theta_{\mathrm{IV}}/\sigma_{\mathrm{PIS},0} \in \{0.00, 0.20, 0.30\}$:** M3 $\mathrm{UE}_p$ RMSE improves mildly from $0.78\% \to 0.74\% \to 0.72\%$ ($r = 0.830 \to 0.851$).
- **Exact-equilibrium 1D bar sensitivity:** Across $m \in [0.005, 0.012]$, $\delta_0 \in [2\times 10^{-4}, 3\times 10^{-3}]$, and $c_{\mathrm{aif}} \in [0.0, 0.50]$ (including pure local Bridgman $c_{\mathrm{aif}}=0$!), $\mathrm{UE}_p = 0.628\text{–}0.638\%$ and $\mathrm{UTS} = 931.6\text{–}933.0\ \mathrm{MPa}$ remain invariant with equilibrium residual $\le 1.03\times 10^{-11}$, while sharper localization (smaller $m=0.005$ or larger $\delta_0=3\times 10^{-3}$) steepens the post-peak drop at $\Delta e_p = 1.0\%$ to $-5.55$ to $-6.33$ (approaching Chakin's $-9.31$).

---

## 6. Scope, Limitations & Open Questions

- **Exact scope:** Quantitative validation is performed exclusively on **EUROFER97 / EUROFER97-3 / EUROFER97-variant** bulk tensile data (43 conditions across 13 steel variants, 3 reactors, $0.7\text{–}23.3\ \mathrm{dpa}$, $T_{\mathrm{irr}}=275\text{–}540\,^\circ\mathrm{C}$, $T_{\mathrm{test}}=20\text{–}550\,^\circ\mathrm{C}$), Bridgman stereo-DIC at $2.1\ \mathrm{dpa}$, and S/TEM at $15\ \mathrm{dpa}$. Extension to F82H and conventional 9–12Cr FM steels (e.g., T91, HT9, 9Cr-2WVTa) is supported qualitatively by the identical low-$T_{\mathrm{irr}}$ LTHE scaling in Bhattacharya et al. (2022) Figs. 5–6, but raw curve-level extraction for F82H/T91 remains for future work.
- **Identified residual discrepancies (`weakest_step`):**
  1. Transferring the $20\,^\circ\mathrm{C}$-calibrated $\varepsilon_0=0.0229$ unchanged to $T_{\mathrm{test}}=300\text{–}325\,^\circ\mathrm{C}$ yields a mild positive $\mathrm{UE}_p$ bias ($+0.5\text{–}0.7\%$), likely reflecting thermally assisted loop unpinning/cross-slip and dynamic strain aging (evident as serrated flow in Chakin Fig. 4c at $325\,^\circ\mathrm{C}$).
  2. At $20\text{–}22\ \mathrm{dpa}$, the experimental post-peak drop initiates steeper immediately after yield than the $2.1\ \mathrm{dpa}$-calibrated Erlang-2 delay, indicating mild dose-dependence of $\varepsilon_0(D)$ and 3D oblique shear-band localization not captured by a 1D axisymmetric bar.
  3. The model takes $\sigma_{y,\mathrm{irr}}(D, T_{\mathrm{irr}}, T_{\mathrm{test}})$ as input rather than predicting $\Delta\sigma_y$ from first-principles cascade/DBH kinetics.

---

## 7. Reproduction Command

All calculations, cross-validations, convergence tables, CSVs (`results/master_43cond_zero_fit.csv`, `results/mechanism_decomposition.csv`, `results/summary_metrics.json`), and all four figures (`figures/fig1_*.png`–`fig4_*.png`) reproduce deterministically in ~80 s on 2 CPU cores via:

```bash
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 python3 submission/PC-002623/run_analysis.py
```
