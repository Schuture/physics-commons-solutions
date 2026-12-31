# Strictly Unitary Coupled-Channel $J^{PC}=2^{++}$ $K$-Matrix / Chew–Mandelstam Analysis of the 2026 CMS $315\;\mathrm{fb}^{-1}$ All-Charm Tetraquark Spectra ($J/\psi J/\psi + J/\psi\psi(2S)$)

**Problem ID:** `PC-000165` (*Internal structure of heavy-quark tetraquark and pentaquark candidates*)  
**Sharp Scope:** Strictly unitary, analytic coupled-channel $J^{PC}=2^{++}$ ($^5S_2$, $L=0$) $K$-matrix / Chew–Mandelstam / $P$-vector analysis of the February 2026 CMS $315\;\mathrm{fb}^{-1}$ Run 2+3 coupled $J/\psi J/\psi$ ($36{,}594$ candidates in $6.175\text{–}9.000\;\mathrm{GeV}$) and $J/\psi\psi(2S)$ ($380$ candidates in $6.760\text{–}9.000\;\mathrm{GeV}$) spectra (`CMS-BPH-24-003`, `arXiv:2602.02252v1`), building on CMS's Nature 2025 $J^{PC}=2^{++}$ determination (`arXiv:2506.07944v2`). Hidden-charm pentaquarks ($P_c$), $Z_c$, $X(3872)$, and $T_{cc}^+$ lie outside this scope.

---

## Executive Summary & Main Quantitative Findings

1. **Verified Vector-PDF Data Extraction & CMS Pull-Panel Calibration (`extract_cms_data.py`):**
   - Exact integer bin counts and individual CMS background curves (`NRSPS`, `DPS`, `Combinatorial`, `Feed-down`, `BW0`) were extracted from the raw vector streams of `Figure_003.pdf`, `Figure_004.pdf`, `FigureS_001-a.pdf`, and `FigureS_002-a.pdf` (`arXiv:2602.02252v1`), with **0 integer mismatches** across all $113$ $J/\psi J/\psi$ bins ($\max|\text{float}-\text{int}| = 0.0012$) and all $56$ $J/\psi\psi(2S)$ bins ($\max|\text{float}-\text{int}| = 0.0000$).
   - **Pull-panel calibration passed:** Reconstructed CMS pulls $(N - F)/\sqrt{N}$ match CMS's vector pull markers to **`0.0292 sigma` RMS** across $J/\psi J/\psi$ ($0.0234\sigma$ for $<7.8\;\mathrm{GeV}$) and **`0.00003 sigma` RMS** (max $|\Delta| = 0.00009\sigma$) across $J/\psi\psi(2S)$, reproducing CMS's published $\chi^2/n_{\text{bin}} = 52/65$ ($52.42/65$ Neyman, $51.84/65$ Baker–Cousins deviance, $51.65/65$ Pearson on bin-averaged curve; $51.55/64$ from CMS pull markers) and $57/56$ ($57.29/56$ Baker–Cousins deviance).

2. **Zero-Bare-Pole Contact Rescattering (`H0`) vs. Bare-Pole Models — Basis- and Criterion-Dependent Discrimination:**
   - **In the 2-channel and both 3-channel bases** (`2ch`, `3ch_psi3770`, `3ch_chic2`), all tested zero-bare-pole contact models (`H0_const` constant contact and `H0_lin` constant+linear contact $K, P$) perform substantially worse on deviance, AIC, and BIC than the corresponding bare-pole models, failing primarily in the $7.0\text{–}7.4\;\mathrm{GeV}$ ($X(7100)$) region ($26$ bins: $16$ $J/\psi J/\psi$ + $10$ $J/\psi\psi(2S)$):
     - **`2ch`:** `H0_const` ($D=432.71$, $k=10$, BIC $=484.0$) and `H0_lin` ($D=279.45$, $k=15$, BIC $=356.4$, $D_{[7.0,7.4]}=109.27$) lose strongly to `H3_nocontact` ($D=158.15$, $k=19$, AIC $=196.1$, BIC $=255.6$, $D_{[7.0,7.4]}=23.61$; $\Delta D=121.30$, $\Delta\mathrm{AIC}=-113.3$, $\Delta\mathrm{BIC}=-100.8$ vs `H0_lin`).
     - **`3ch_psi3770`:** `H0_const` ($D=229.33$, $k=14$, BIC $=301.1$, $D_{[7.0,7.4]}=83.03$) and `H0_lin` ($D=204.44$, $k=23$, BIC $=322.4$, $D_{[7.0,7.4]}=68.48$) lose strongly to `H3_nocontact` ($D=149.32$, $k=23$, AIC $=195.3$, BIC $=267.3$, $D_{[7.0,7.4]}=19.74$; $\Delta D=55.12$ at equal $k=23$).
     - **`3ch_chic2`:** `H0_const` ($D=220.51$, $k=14$, AIC $=248.5$, BIC $=292.3$, $D_{[7.0,7.4]}=75.76$) and warm-started `H0_lin` ($D=169.16$, $k=23$, AIC $=215.2$, BIC $=287.1$, $D_{[7.0,7.4]}=37.73$) lose to `H3_nocontact` ($D=145.66$, $k=23$, lowest `H3_nocontact` AIC $=191.7$, BIC $=263.6$, $D_{[7.0,7.4]}=18.17$; $\Delta D=74.86$ vs `H0_const`, $\Delta D=23.50$ at equal $k=23$ vs `H0_lin`).
   - **In the 4-channel basis (`4ch`, adding $\chi_{c2}\chi_{c2}$ at $7112\;\mathrm{MeV}$ and $J/\psi\psi(3S)$ at $7136\;\mathrm{MeV}$), pure constant-contact rescattering is NOT excluded by BIC:**
     - `4ch_H0_const` ($0$ bare poles, $k=19$) achieves **$D = 170.89$** ($D/\mathrm{dof} = 1.139$, AIC $= 208.9$, **BIC $= 268.4$**), which **BIC prefers by $13.7$ over `4ch_H3_nocontact`** ($D = 143.59$, $k=27$, AIC $= 197.6$, BIC $= 282.1$) and by $9.4$ over `4ch_H1_contact` ($D=149.48$, $k=25$, AIC $=199.5$, BIC $=277.7$), although **AIC still prefers `4ch_H3_nocontact`** ($\Delta\mathrm{AIC} = -11.3$) and `4ch_H1_contact` ($\Delta\mathrm{AIC}=-9.4$), and several 2- and 3-channel bare-pole models achieve lower BIC overall ($250.9\text{–}267.3$).
     - Crucially, `4ch_H0_const` achieves its $6.2\text{–}7.0\;\mathrm{GeV}$ fit ($D_{[6.2,6.6]}=15.74$, $D_{[6.6,7.0]}=14.13$) by **dynamically generating genuine physical-adjacent S-matrix poles** ($\tilde Z \equiv 0$) at **$6498.3\;\mathrm{MeV}$** (`-+++`, $\Gamma=601.5\;\mathrm{MeV}$) and **$6864.5\;\mathrm{MeV}$** (`--++`, $\Gamma=277.7\;\mathrm{MeV}$, $\tilde X_{2\chi_{c2}}=0.80$), plus a non-ghost physical-sheet bound state at $6126.3\;\mathrm{MeV}$. It has **no pole near $7.1\text{–}7.2\;\mathrm{GeV}$ on the physical-adjacent `(---+)` or `(----)` sheets**, and **$77\%$ of its total deviance penalty vs `4ch_H3_nocontact` ($\Delta D_{[7.0,7.4]} = 21.08$ out of $27.30$)** comes from the $7.0\text{–}7.4\;\mathrm{GeV}$ window ($D_{[7.0,7.4]} = 35.50$ vs $14.42$).
     - Warm-started `4ch_H0_lin` ($k=33$) gives $D=157.27$ (AIC $=223.3$, BIC $=326.6$, $D_{[7.0,7.4]}=32.74$), losing to `4ch_H3_nocontact` by $\Delta D=13.68$ with 6 more parameters.
   - Every single one of the $40$ reported unitary models satisfies $\max \|S^\dagger S - I\|_F \le 3.4 \times 10^{-14}$, zero complex physical-sheet poles in the UHP box $[5.5,8.5]\times[0.003,1.2]\;\mathrm{GeV}$ (globally in $\mathbb{C}\setminus\mathbb{R}$ for all $k_O \le 0$ models by Herglotz–Nevanlinna positivity), and strictly positive real residues ($g_a^2 > 0$, non-ghost) for every real-axis physical-sheet bound state.

3. **Number of Required Bare Poles — Trade-Off Between Bare Poles and Contact Rescattering:**
   - The requirement for all **three** bare poles (`H1 -> H2 -> H3`) holds **only within the no-contact ($B(s)\equiv 0$) ladder**.
   - Once constant or linear contact $K$-matrix terms are permitted, **one or two bare poles already match or improve upon the three-bare-pole-no-contact fits** on deviance, AIC, or BIC because contact rescattering dynamically generates (or assists) the lower-mass $X(6600)$ and/or $X(6900)$ structures:
     - **`2ch_H2_contact`** ($2$ bare poles + const $K$, $k=18$): $D = 158.54$, AIC $= 194.5$, **BIC $= 250.9$** (lowest BIC across all tested models; beats `2ch_H3_nocontact` on both AIC and BIC).
     - **`2ch_H2_lin`** ($2$ bare poles + linear $K,P$, $k=23$): **$D = 145.87$** ($D/\mathrm{dof}=0.999$, **AIC $= 191.9$**, BIC $= 263.9$); **AIC prefers it to `2ch_H3_nocontact`** ($191.9$ vs $196.1$), while **BIC prefers `2ch_H3_nocontact`** ($255.6$ vs $263.9$).
     - **`3ch_psi3770_H1_contact`** ($1$ bare pole at $7.05\;\mathrm{GeV}$ + const $K$, $k=19$): $D = 167.81$, AIC $= 205.8$, **BIC $= 265.3$** (lower BIC than `3ch_psi3770_H3_nocontact`'s $267.3$, though worse on AIC by $10.5$ and locally $D_{[7.0,7.4]}=33.47$ vs $19.74$, placing its single bare-pole resonance lower and broader at $7103.4\;\mathrm{MeV}$, $\Gamma=89.3\;\mathrm{MeV}$).
     - **`3ch_psi3770_H2_contact`** ($2$ bare poles + const $K$, $k=24$): $D = 147.04$, AIC $= 195.0$, BIC $= 270.2$ (comparable to `3ch_psi3770_H3_nocontact` $D=149.32$, $k=23$; adding a 3rd bare pole gives only $\Delta D=6.70$ for $\Delta k=5$).
     - **`3ch_chic2_H1_contact`** ($1$ bare pole at $7.21\;\mathrm{GeV}$ + const $K$, $k=19$): $D = 157.52$, AIC $= 195.5$, **BIC $= 255.0$** (beating `3ch_chic2_H3_nocontact` on BIC by $8.6$).
     - **`3ch_chic2_H2_contact`** ($2$ bare poles + const $K$, $k=24$): **$D = 145.39$** ($D/\mathrm{dof}=1.003$, AIC $= 193.4$, BIC $= 268.5$, zero bound states), matching `3ch_chic2_H3_nocontact` ($D=145.66$, $k=23$; adding a 3rd bare pole gives only $\Delta D=4.06$ for $\Delta k=5$).
     - **`4ch_H1_contact`** ($1$ bare pole at $7.21\;\mathrm{GeV}$ + const $K$, $k=25$): $D=149.48$, AIC $=199.5$, BIC $=277.7$, dropping $D_{[7.0,7.4]}$ from $35.50$ (`4ch_H0_const`) to $16.49$.
   - All model comparisons strictly separate **nested** pairs (the only pairs for which approximate Wilks reference statistics are reported) from **non-nested** pairs (compared solely by $\Delta D$, $\Delta\mathrm{AIC}$, $\Delta\mathrm{BIC}$, and regional $\Delta D_{[7.0,7.4]}$).

4. **Feed-Down Sensitivity (`H3` vs `H4`) & Conditional Status of the Near-Threshold $X(6200)$:**
   - **With CMS's Run 2+3 $X(6900)\to J/\psi\psi(2S)$ feed-down template included (`nominal`, $c_{\mathrm{FD}}=1$) or floating freely (`float_bkg`, no prior on $c_{\mathrm{FD}}$):**
     - Adding a 4th bare pole (`H3 -> H4`) is **rejected by BIC** across every basis: `2ch` $\Delta D = 11.20$ ($\Delta\mathrm{BIC}=+9.3$), `3ch_psi3770` $\Delta D = 9.59$ ($\Delta\mathrm{BIC}=+16.1$; with contact: $\Delta D = 5.15$, $\Delta\mathrm{BIC}=+20.5$), `3ch_chic2` $\Delta D = 3.12$ ($\Delta\mathrm{BIC}=+22.5$).
     - Floating $c_{\mathrm{FD}}$ freely independently recovers CMS's PYTHIA feed-down yield: **$c_{\mathrm{FD}} = 0.987$** (`3ch_psi3770 H3`, $\Delta D = 0.01$ vs nominal) and **$1.185$** (`2ch H3`) / **$0.953$** (`2ch H4`).
     - In all `H3_nocontact` models, $a_0(J/\psi J/\psi) = -0.092\text{ to }-0.157\;\mathrm{fm}$ with **zero physical-sheet bound states** and no required $X(6200)$ pole (note that several contact-term models do place a subthreshold non-ghost physical-sheet bound state near $5.86\text{–}6.14\;\mathrm{GeV}$).
   - **When CMS's feed-down template is omitted (`no_feeddown`, $c_{\mathrm{FD}} = 0$):**
     - Three bare poles (`H3`) can no longer simultaneously describe the unsubtracted near-threshold excess near $6.24\;\mathrm{GeV}$ and the full $\{X(6600), X(6900), X(7100)\}$ triplet: `H3` degrades sharply ($D = 194.23$ in `2ch`, $D = 179.24$ in `3ch_psi3770`), and in **both** bases the 3-pole optimizer sacrifices $X(6600)$ to place a subthreshold virtual pole on the adjacent sheet (`2ch_nofd_H3`: `(-+)` at $5950.0\;\mathrm{MeV}$, $a_0=-0.332\;\mathrm{fm}$, no $X(6600)$; `3ch_psi3770_nofd_H3`: `(-++)` at $6142.8\;\mathrm{MeV}$, $a_0=-0.675\;\mathrm{fm}$, no $X(6600)$).
     - Adding a 4th bare pole (`H3 -> H4`) is then preferred by BIC in both bases ($\Delta D = 40.72$, $\Delta\mathrm{BIC} = -20.2$ in `2ch`; $\Delta D = 29.93$, $\Delta\mathrm{BIC} = -4.3$ in `3ch_psi3770`) to accommodate the threshold enhancement alongside $X(6600)$, **but the pole realization differs between the two bases** (Table 4C):
       - In **`2ch_nofd_H4`** ($D = 153.51$), the 4-pole fit simultaneously produces $X(6600)$ (`(-+)` at $6568.5\;\mathrm{MeV}$, $\Gamma = 394.3\;\mathrm{MeV}$) **and** a non-ghost physical-sheet $X(6200)$ bound state on `(++)` at **$M_p = 6072.3\;\mathrm{MeV}$** (bootstrap $6071^{+50}_{-56}\;\mathrm{MeV}$, plus `(-+)` virtual partner at $5952.9\;\mathrm{MeV}$).
       - In **`3ch_psi3770_nofd_H4`** ($D = 149.32$), by contrast, the 4th bare pole **restores $X(6600)$** (`(-++)` at **$6537.7\;\mathrm{MeV}$**, $\Gamma = 293.3\;\mathrm{MeV}$) alongside $X(6900)$ and $X(7100)$ while retaining a large attractive scattering length ($a_0 = -0.499\;\mathrm{fm}$, $\bar X_A = 0.664$) from a bare pole at $6.204\;\mathrm{GeV}$, **but has no near-threshold pole on the physical `(+++)` or adjacent `(-++)` sheet** (placing a subthreshold pole only on the non-adjacent `(++-)` sheet at $6067.1\;\mathrm{MeV}$). Thus, the $\Delta D = 29.93$ gain in `3ch_psi3770_nofd` shows that three bare poles fail to describe both the unsubtracted threshold excess and $X(6600)$ simultaneously (restoring $X(6600)$ in `H4`), rather than demonstrating a preference for a fourth physical- or adjacent-sheet $X(6200)$ pole; a physical-sheet $X(6200)$ pole appears only in `2ch_nofd_H4` and is unnecessary once CMS feed-down is included or floated.

5. **Internal-Structure Verdict — Explicitly Conditional on the Bare-Pole Parametrization (250-Replica Parametric Bootstrap):**
   - **Parametrization dependence:** Compactness weights $(\tilde Z, \tilde X_a)$ depend on whether the $K$-matrix includes bare poles vs. pure contact terms. In `4ch_H0_const` ($N_p=0, B'(s)=0$), $\tilde Z \equiv 0$ by construction and there is no adjacent-sheet pole near $7.1\text{–}7.2\;\mathrm{GeV}$; since BIC does not exclude `4ch_H0_const` relative to `4ch_H3_nocontact`, **no compactness assignment is claimed unconditionally**.
   - **$X(7100)$ — Bare-Pole-Dominated When Present, With Model-Dependent Mass/Width Spread Across Contact and 4-Pole Fits:**
     - Across all four CM `H3_nocontact` channel bases, $X(7100)$ lies at **$M_p = 7180\text{–}7198\;\mathrm{MeV}$**, **$\Gamma_p = 35\text{–}64\;\mathrm{MeV}$** ($35\text{–}65\;\mathrm{MeV}$ including $-i\rho$), with a tight Morgan–Pennington shadow-pole pair ($0.03\text{–}8.3\;\mathrm{MeV}$ MLE separation; bootstrap medians $1.5\text{–}7.8\;\mathrm{MeV}$) and Guo–Oller **$\tilde Z = 0.88\text{–}0.98$** ($0.882\text{–}0.985$ including $-i\rho$).
     - Across **all tested nominal 1- and 2-bare-pole + contact models**, the pole behavior is **not** uniform: `2ch_H1_contact` ($D=225.43$, BIC $=297.3$, $D_{[7.0,7.4]}=82.49$) has **no $X(7100)$ pole**; `3ch_psi3770_H1_contact` ($D=167.81$, **BIC $=265.3 < 267.3$** of `3ch_psi3770_H3_nocontact`, $D_{[7.0,7.4]}=33.47$) places its single bare-pole resonance lower and broader at **$M_p = 7103.4\;\mathrm{MeV}$, $\Gamma_p = 89.3\;\mathrm{MeV}$, $\tilde Z = 0.936$**; and the remaining seven 1–2 bare-pole + contact models—all those achieving a good local $7.0\text{–}7.4\;\mathrm{GeV}$ fit ($D_{[7.0,7.4]} = 10.1\text{–}21.7$)—yield $M_p = 7187\text{–}7212\;\mathrm{MeV}$, $\Gamma_p = 27\text{–}65\;\mathrm{MeV}$, and $\tilde Z = 0.85\text{–}0.99$.
     - Across **all tested nominal 3- and 4-bare-pole models** (`H3_nocontact`, `H3_contact`, `H4_nocontact`, `H4_contact`), $X(7100)$ spans $M_p = 7180\text{–}7207\;\mathrm{MeV}$, **$\Gamma_p = 30\text{–}83\;\mathrm{MeV}$** (reaching $66.3\;\mathrm{MeV}$ in `2ch_H3_contact` and **$82.5\;\mathrm{MeV}$ in `2ch_H4_nocontact`**), and $\tilde Z = 0.88\text{–}0.98$ ($0.882\text{–}0.985$ with $-i\rho$). Combining every tested nominal smeared bare-pole model that possesses an adjacent $X(7100)$ pole ($21$ models; `2ch_H1_nocontact`, `2ch_H2_nocontact`, and `2ch_H1_contact` have none), $X(7100)$ remains bare-pole-dominated ($\tilde Z = 0.85\text{–}0.99$) with full range $M_p = 7103\text{–}7212\;\mathrm{MeV}$ and $\Gamma_p = 27\text{–}89\;\mathrm{MeV}$. By contrast, `4ch_H0_const` has $\tilde Z \equiv 0$ and no adjacent $7.1\text{–}7.2\;\mathrm{GeV}$ pole, at the cost of a substantially worse $7.0\text{–}7.4\;\mathrm{GeV}$ fit ($D_{[7.0,7.4]} = 35.50$ vs $14.42$ for `4ch_H3_nocontact` and $16.49$ for `4ch_H1_contact`).
   - **$X(6900)$ — Strongly Basis- and Parametrization-Dependent:** Within CM `H3_nocontact`, $X(6900)$ forms an adjacent-sheet pole pair spanning $M_p = 6772\text{–}6858\;\mathrm{MeV}$ and $\tilde Z = 0.46\text{–}0.88$ (`2ch`: $6858^{+13}_{-14}\;\mathrm{MeV}$, $\tilde Z=0.876\pm 0.028$; `3ch_psi3770`: $6843^{+27}_{-33}\;\mathrm{MeV}$, $\tilde Z=0.615\pm 0.123$; `3ch_chic2`/`4ch`: $6772^{+25}_{-39}$/$6794\;\mathrm{MeV}$, $\tilde Z=0.46\text{–}0.47$). Across all 3- and 4-channel constant-contact fits that contain an adjacent $X(6900)$ pole ($10$ models, Table 4B), $\tilde Z$ spans **$0.00\text{–}0.43$**: dropping to $0.00\text{–}0.19$ in `3ch_chic2_H0_const` ($0.000$), `4ch_H0_const` ($0.000$), `4ch_H1_contact` ($0.055$), `3ch_chic2_H2_contact` ($0.130$), `3ch_psi3770_H3_contact` ($0.174$), `3ch_chic2_H1_contact` ($0.184$), and `3ch_psi3770_H2_contact` ($0.186$), while rising to **$0.202$ in `3ch_chic2_H3_contact`**, **$0.269$ in `4ch_H2_contact`**, and **$0.432$ in `3ch_psi3770_H4_contact`** (and $0.61\text{–}0.87$ in 2-channel constant-contact fits).
   - **$X(6600)$ — Strongly Parametrization-Dependent:** Within CM `H3_nocontact`, $M_p = 6520\text{–}6630\;\mathrm{MeV}$, $\Gamma_p = 486\text{–}652\;\mathrm{MeV}$, $\tilde Z = 0.57\text{–}0.79$ ($0.575\text{–}0.787$). Across **all** constant-contact fits containing an adjacent `(-+...)` pole ($15$ models, Table 4B), $\tilde Z$ spans the full range **$0.00\text{–}0.75$**: $0.00\text{–}0.23$ in the ten fits where contact rescattering dominates the `(-+...)` pole (`4ch_H0_const`/`H1`/`H2`: $0.000\text{–}0.074$; `3ch_psi3770_H0`/`H1`/`H2`/`H3`: $0.000\text{–}0.197$; `3ch_chic2_H0`/`H1`: $0.000\text{–}0.045$; `2ch_H2_contact`: $0.231$), versus **$0.55\text{–}0.75$** in the remaining five constant-contact fits where a bare pole couples strongly to that pole (`2ch_H1_contact`: $0.548$, `3ch_psi3770_H4_contact`: $0.633$ [narrow $3.9\;\mathrm{MeV}$ pole at $6471.6\;\mathrm{MeV}$], `3ch_chic2_H3_contact`: $0.661$, `2ch_H3_contact`: $0.664$, and **`3ch_chic2_H2_contact`: $0.755$**).

6. **Radial Regge Trajectory & Width-Ratio Survival (Conditional on 3-Bare-Pole Fits):**
   - Across all four Chew–Mandelstam `H3_nocontact` bases (and `2ch_irho_H3`), monotonic exponential width narrowing survives unitarization ($\Gamma_{n+1}/\Gamma_n = 0.26\text{–}0.33$, or $0.26\text{–}0.34$ including `2ch_irho_H3`), whereas radial Regge linearity ($M_n^2 = an+b$) is exact in `2ch` ($\max|\Delta M|=0.0\;\mathrm{MeV}$ at MLE) but acquires $+3.77^{+1.37}_{-1.30}\;\mathrm{GeV}^2$ curvature ($2.9\sigma$) in `3ch_chic2` (and $+3.42\;\mathrm{GeV}^2$ in `4ch`) from coupled-channel dressing of $X(6900)$.

---

## 1. Exact Reproduction & Deliverables

All unitarity/causality tests, multi-start nested optimizations (including all zero-pole constant/linear contact fits and 1–4 bare-pole ladders with and without contact terms), channel-basis & systematic scans, grid convergence, 250-replica parametric bootstraps, programmatic cross-model range audits (`pole_range_audit`), and figure generation execute from a single deterministic offline command (from the submission directory):

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 \
  python3 run_analysis.py
```

- Optional `--workers 2` parallelizes the 4 independent Step 6 bootstrap chains across 2 CPU cores using identical per-model RNG seeds, producing bit-for-bit identical output in `2138.8 s` (~35.6 min; ~44 min on 1 core), exit code `0`, zero warnings.
- **Self-contained offline operation:** `run_analysis.py` loads the verified CSVs and calibration JSON from `data/` directly (and re-extracts from the arXiv source tarball if supplied via `--tarball`).

### File Index
- Extraction & calibration: [extract_cms_data.py](file://extract_cms_data.py)
- Unitary $K$-matrix / Chew–Mandelstam engine (exact adjoint gradients, all-sheet pole finder, Weinberg sum rule, regional deviance breakdown): [unitary_kmatrix.py](file://unitary_kmatrix.py)
- Multi-start nested optimizer & S-matrix audit module: [fit_engine.py](file://fit_engine.py)
- Master one-command pipeline: [run_analysis.py](file://run_analysis.py)
- Independent mathematical, adjoint-gradient, and Cauchy winding-number certificate verifier: [verify_certificates.py](file://verify_certificates.py), [nonexistence_certificates.json](file://nonexistence_certificates.json)
- Verified extracted datasets & calibration report: [cms_run23_jpsi_jpsi.csv](file://data/cms_run23_jpsi_jpsi.csv), [cms_run23_jpsi_psi2s.csv](file://data/cms_run23_jpsi_psi2s.csv), [extraction_calibration.json](file://data/extraction_calibration.json)
- Complete machine-readable results (including `pole_range_audit`): [results_summary.json](file://results_summary.json)
- Figures: [fig1_spectra_and_pulls.png](file://figures/fig1_spectra_and_pulls.png), [fig2_model_selection_and_feeddown.png](file://figures/fig2_model_selection_and_feeddown.png), [fig3_riemann_poles_and_bootstrap.png](file://figures/fig3_riemann_poles_and_bootstrap.png), [fig4_regge_and_widths.png](file://figures/fig4_regge_and_widths.png)

---

## 2. Vector-PDF Data Extraction & CMS Pull-Panel Calibration

CMS `arXiv:2602.02252v1` provides `Figure_003.pdf` ($J/\psi J/\psi$, $[6.175, 9.000]\;\mathrm{GeV}$, $25\;\mathrm{MeV}$ bins, $113$ bins), `Figure_004.pdf` ($J/\psi\psi(2S)$, $[6.760, 9.000]\;\mathrm{GeV}$, $40\;\mathrm{MeV}$ bins, $56$ bins), and supplementary figures `FigureS_001-a.pdf` / `FigureS_002-a.pdf` displaying every individual background component (`NRSPS`, `DPS`, `Combinatorial`, `Feed-down`, `BW0`) as distinct color/dash vector polylines. We parse exact vector tick-mark coordinates, marker centers, pull markers, and polylines directly via `pymupdf` (`extract_cms_data.py`), cross-checking every bin between main and supplementary PDFs.

### Table 1: Data Extraction Integrity & Mandatory Pull-Panel Calibration

| Dataset | Bins / Range | Total Events | Max $\|\text{float}-\text{int}\|$ (Main / Supp) | Main vs Supp Int Diff | Pull RMS vs CMS Markers (Formula) | Reproduced $\chi^2/n_{\text{bin}}$ vs CMS Published |
|---|---|---:|---:|---:|---|---|
| **$J/\psi J/\psi$** (`Fig. 3` & `Fig. S1a`) | $113$ bins, $25\;\mathrm{MeV}$, $[6.175, 9.000]\;\mathrm{GeV}$ | $36{,}594$ | $0.0012$ / $0.0011$ | **$0 / 113$** | **`0.0292 sigma`** (`bin_center`, $(N-F)/\sqrt{N}$, 112 markers); `0.0234 sigma` ($<7.8\;\mathrm{GeV}$) | **$<7.8\;\mathrm{GeV}$ (65 bins):** `52.42/65` Neyman, `51.84/65` Deviance, `51.65/65` Pearson (`bin_avg`); `51.55/64` CMS pulls — **matches CMS `52/65`** |
| **$J/\psi\psi(2S)$** (`Fig. 4` & `Fig. S2a`) | $56$ bins, $40\;\mathrm{MeV}$, $[6.760, 9.000]\;\mathrm{GeV}$ | $380$ | $0.0000$ / $0.0000$ | **$0 / 56$** | **`0.00003 sigma`** (`bin_center`, $(N-F)/\sqrt{N}$, max $\lvert\Delta\rvert=0.00009\sigma$, 55 nonzero + 1 zero bin) | **$<9.0\;\mathrm{GeV}$ (56 bins):** **`57.29/56`** Deviance, `55.51/56` Pearson, `53.87/55` Neyman (`bin_center`) — **matches CMS `57/56`** |

**Curve-closure & background integrals verified:**
- **$J/\psi J/\psi$ ($6.175\text{–}9.000\;\mathrm{GeV}$):** $\max|\text{Full} - (\text{Bkg}+\text{Interfering }X)| = 0.93$ events (out of $574$ peak). Exact component sums (bin-averaged): `NRSPS` $= 16{,}665.5$, `Combinatorial` $= 10{,}065.4$, `Interfering Xs` $= 6{,}704.2$, `DPS` $= 2{,}030.4$, `Feed-down` $= 960.1$ (peaking at $139.8$ events/bin at $m = 6.2375\;\mathrm{GeV}$ directly from $\text{Bkg} - (\text{NRSPS}+\text{DPS}+\text{Comb}+\text{BW}_0)$), and CMS's ad hoc `BW0` $= 167.3$ (peaking at $52.4$ events/bin at $m = 6.2875\;\mathrm{GeV}$). Bin 0 ($[6.175, 6.200]\;\mathrm{GeV}$, $N=30$) straddles the $2m_{J/\psi} = 6.1938\;\mathrm{GeV}$ threshold, giving `cms_full_model_avg[0] = 32.97` vs bin-center `0.28`.
- **$J/\psi\psi(2S)$ ($6.760\text{–}9.000\;\mathrm{GeV}$):** $\max|\text{Full} - (\text{Bkg}+\text{Interfering }X)| = 0.021$, $\max|\text{Bkg} - (\text{NRSPS}+\text{DPS}+\text{Comb})| = 0.0028$. Component sums: `NRSPS` $= 171.0$, `Interfering Xs` $= 108.2$, `Combinatorial` $= 89.3$, `DPS` $= 1.2$. Bin 28 ($m=7.90\;\mathrm{GeV}$) has $N=0$, motivating exact Poisson deviance rather than Gaussian $\chi^2$.

---

## 3. Strictly Unitary Coupled-Channel Formalism & Exact S-Matrix Diagnostics

### 3.1 Channel Bases & Thresholds ($J^{PC}=2^{++}$, $^5S_2$, $L=0$)
Using PDG 2024 masses ($m_{J/\psi}=3.096900$, $m_{\psi(2S)}=3.686109$, $m_{\psi(3770)}=3.773700$, $m_{\chi_{c2}}=3.556170$, $m_{\psi(3S)}=4.039000\;\mathrm{GeV}$), all four nested bases couple to $2^{++}$ in $S$-wave ($L=0$, $S=2$):
1. **`2ch`**: $\{J/\psi J/\psi\;(6193.8\;\mathrm{MeV}),\; J/\psi\psi(2S)\;(6783.0\;\mathrm{MeV})\}$
2. **`3ch_psi3770` (primary 3-ch)**: `2ch` $+ J/\psi\psi(3770)\;(6870.6\;\mathrm{MeV})$
3. **`3ch_chic2` (alt 3-ch)**: `2ch` $+ \chi_{c2}\chi_{c2}\;(7112.3\;\mathrm{MeV})$
4. **`4ch`**: `2ch` $+ \chi_{c2}\chi_{c2}\;(7112.3\;\mathrm{MeV}) + J/\psi\psi(3S)\;(7135.9\;\mathrm{MeV})$

### 3.2 Exact Analytic Chew–Mandelstam Loop & Singularity-Free Block Solver
With $\rho_a^{\mathrm{phys}}(s) = i\sqrt{s_{+a}-s}\sqrt{s-s_{-a}}/s$ ($s_{\pm a} = (m_{a1}\pm m_{a2})^2$, branch cut on $[s_{+a},\infty)$ so $\rho_a^{\mathrm{phys}}(x+i0^+) = +\rho_a(x) > 0$ for $x > s_{+a}$), the once-subtracted Chew–Mandelstam dispersive loop function $\Sigma_a^{(I)}(s) = \frac{s-s_{+a}}{\pi}\int_{s_{+a}}^\infty \frac{\rho_a(s')}{(s'-s_{+a})(s'-s-i0^+)}\,ds'$ has exact closed form (verified against `scipy.integrate.quad` to $\le 1.5\times 10^{-12}$ across $\mathbb{C}$):
$$\Sigma_a^{(I)}(s) = \frac{\rho_a^{\mathrm{phys}}(s)}{\pi}\ln\!\left(\frac{i\sqrt{s_{+a}-s}-\sqrt{s-s_{-a}}}{i\sqrt{s_{+a}-s}+\sqrt{s-s_{-a}}}\right) - \frac{m_{a1}^2 - m_{a2}^2}{\pi}\ln\!\left(\frac{m_{a1}}{m_{a2}}\right)\left(\frac{1}{s}-\frac{1}{s_{+a}}\right).$$
Exact continuation to Riemann sheet $\eta = (\eta_1,\dots,\eta_{N_c}) \in \{0,1\}^{N_c}$ (`+` for $\eta_a=0$, `-` for $\eta_a=1$) is $\Sigma_a^{(\eta)}(s) = \Sigma_a^{(I)}(s) - 2i\eta_a\,\rho_a^{\mathrm{phys}}(s)$. For the $-i\rho$ systematic check, $\Sigma_a^{(\eta)}(s) = (1 - 2\eta_a)\,i\rho_a^{\mathrm{phys}}(s)$.

For real symmetric $K_{ab}(s) = \sum_{\alpha=1}^{N_p}\frac{g_{\alpha a}g_{\alpha b}}{m_\alpha^2 - s} + B_{ab}(s)$ and $P_a(s) = \sum_{\alpha=1}^{N_p}\frac{\beta_\alpha g_{\alpha a}}{m_\alpha^2 - s} + D_a(s)$ (with polynomials $B(s), D(s)$ in $\hat s = (s-s_0)/s_0$, $s_0 = 6.8^2\;\mathrm{GeV}^2$), we eliminate all $0/0$ cancellations at $s = m_\alpha^2$ via the exact $(N_c + N_p)\times(N_c + N_p)$ Schur block operator:
$$\mathcal{A}^{(\eta)}(s) = \begin{pmatrix} I - B(s)\Sigma^{(\eta)}(s) & -G \\ -G^T \Sigma^{(\eta)}(s) & \mathrm{diag}(m_\alpha^2 - s) \end{pmatrix}, \qquad \mathcal{A}\begin{pmatrix} F \\ x \end{pmatrix} = \begin{pmatrix} D \\ \beta \end{pmatrix}, \qquad \mathcal{A}\begin{pmatrix} T \\ Y \end{pmatrix} = \begin{pmatrix} B \\ G^T \end{pmatrix},$$
matching $[I-K\Sigma]^{-1}P$ and $[K^{-1}-\Sigma]^{-1}$ to $1.4\times 10^{-15}$, staying analytic at $s=m_\alpha^2$, guaranteeing $S^\dagger S = I$ on open channels, and yielding exact pole equations $\det\mathcal{A}^{(\eta)}(s_p)=0$. By Herglotz–Nevanlinna positivity ($\operatorname{Im}\Sigma^{(I)}(s) \succ 0$ and $\operatorname{Im} K(s) \succeq 0$ for $\operatorname{Im} s > 0$ whenever $k_O \le 0$), complex physical-sheet poles in $\mathbb{C}\setminus\mathbb{R}$ are mathematically forbidden for **all** zero-contact and constant-contact models ($k_O \in \{-1, 0\}$). For $k_O \ge 1$ (`H0_lin`, `2ch_H2_lin`), causality in the physical energy domain is enforced via the Cauchy argument principle winding number on the UHP box $\mathrm{Re}\sqrt{s}\in[5.5,8.5]\;\mathrm{GeV}$, $\mathrm{Im}\sqrt{s}\in[0.003,1.2]\;\mathrm{GeV}$ (noting that unconstrained negative eigenvalues of $c^{(1)}$ in $k_O=1$ models can still produce distant complex poles outside this box—e.g. in `3ch_chic2_H0_lin` and `4ch_H0_lin` on $[4.5,9.5]\times[0.001,2.0]\;\mathrm{GeV}$—whereas all $k_O \le 0$ models are globally causal). Real-axis physical-sheet bound states on $[5.5, 6.1937]\;\mathrm{GeV}$ are checked for strictly positive real residues ($g_a^2 > 0$, non-ghost).

### 3.3 Coherent $2^{++}$ NRSPS Interference, Detector Smearing, and Likelihood
Using the smooth phase-space-weighted CMS NRSPS densities $N_{\mathrm{NRSPS}}^{(a)}(M)$ ($a=1,2$) as the parton-luminosity $\times$ acceptance envelope, the coherent $2^{++}$ differential rates are
$$\frac{dN_{\mathrm{coh}}^{(1)}}{dM} = N_{\mathrm{NRSPS}}^{(1)}(M)\,e^{-\delta\lambda_1(M-M_{\mathrm{th},1})}\,|F_1(M^2)|^2, \qquad \frac{dN_{\mathrm{coh}}^{(2)}}{dM} = r_{21}\,N_{\mathrm{NRSPS}}^{(2)}(M)\,e^{-\delta\lambda_2(M-M_{\mathrm{th},2})}\,|F_2(M^2)|^2,$$
convolved with CMS's $M$-dependent Gaussian mass resolution ($\sigma_m/M$ linear from $0.15\%$ at $6.5\;\mathrm{GeV}$ to $0.30\%$ at $7.3\;\mathrm{GeV}$, `2602.02252` Sec. 2.1.1) and analytically bin-integrated via exact `erf` weights on a $5\;\mathrm{MeV}$ grid (convergence verified down to $1.25\;\mathrm{MeV}$). Incoherent backgrounds ($c_{\mathrm{NRSPS,inc}}^{(a)}\ge 0$ for non-$2^{++}$ partial waves, plus CMS's exact `DPS`, `Comb`, and `Feed-down` templates—with **no ad hoc `BW0`**) are added incoherently, with $\delta\lambda_{1,2} \in [-0.30, +0.30]\;\mathrm{GeV}^{-1}$. Parameters are estimated by minimizing the exact Baker–Cousins binned Poisson deviance $D = -2\ln(\mathcal{L}/\mathcal{L}_{\mathrm{sat}})$ across all $169$ bins ($113$ $J/\psi J/\psi$ + $56$ $J/\psi\psi(2S)$) using exact reverse-mode adjoint gradients in Numba (`FastObjective.val_and_grad`). To diagnose local fit quality around $X(7100)$, we also compute the exact regional deviance $D_{[7.0,7.4]}$ across the $26$ bins in $[7.0, 7.4]\;\mathrm{GeV}$ ($16$ in $J/\psi J/\psi$ + $10$ in $J/\psi\psi(2S)$).

### 3.4 Exact Singularity-Free Residues, ERE, and Weinberg Compositeness Sum Rule
At every pole $\sqrt{s_p} = M_p - i\Gamma_p/2$ on sheet $\eta$, complex residues $R_{ab} = -\frac{1}{2\pi i}\oint_{|s-s_p|=10^{-4}} T_{ab}^{(\eta)}(s)\,ds = g_a g_b$ are verified rank-1 (SVD $\sigma_2/\sigma_1 \le 3\times 10^{-16}$ on every non-decoupled reported resonance/bound pole). From the symmetric block operator $L(s) = \begin{pmatrix} \Sigma^{-1}-B(s) & -G \\ -G^T & M_D(s) \end{pmatrix}$, exact generalized complex Weinberg compositeness holds **without inverting $K(s)$**:
$$X_a = +g_a^2 \left.\frac{\partial \Sigma_a^{(\eta)}}{\partial s}\right|_{s_p}, \qquad Z = \sum_{\alpha=1}^{N_p} \left(\frac{(G^T \Sigma^{(\eta)}(s_p) g)_\alpha}{m_\alpha^2 - s_p}\right)^2 + (\Sigma g)^T B'(s_p)(\Sigma g), \qquad \sum_{a=1}^{N_c} X_a + Z \equiv 1,$$
verified to $\le 1.3\times 10^{-9}$ on every non-decoupled reported resonance/bound pole (the sole outlier is the virtually decoupled zero-width bare pole at $6314.3\;\mathrm{MeV}$ in the BIC-rejected `3ch_chic2_H4_nocontact` fit, where fixed $r_c = 10^{-4}$ straddles the nearly coincident conjugate pair). Notice the crucial structural identity: when $N_p = 0$ and $B'(s) = 0$ (`H0_const`), **$Z \equiv 0$ identically by construction** for any dynamically generated pole. We report the Guo–Oller probabilistic real weights $\tilde X_a = |X_a|/(\sum_b |X_b| + |Z|)$, $\tilde Z = |Z|/(\sum_b |X_b| + |Z|)$, and at $J/\psi J/\psi$ and $J/\psi\psi(2S)$ thresholds the exact $S$-wave effective-range parameters $1/f_{aa}(k) + ik = -1/a_0 + \frac{1}{2}r_0 k^2 + \mathcal{O}(k^4)$ ($a_0 < 0$ attractive unbound/virtual, $a_0 > 0$ bound state) and Matuschek–Baru–Guo–Hanhart measure $\bar X_A = (1 + |2r_0/a_0|)^{-1/2}$.

---

## 4. Complete Model Comparison: Contact Rescattering, Bare-Pole Ladders & Feed-Down Sensitivity

### Table 2: Simultaneous Fit Quality Across All Channel Bases, Contact/Bare-Pole Ladders, and Systematics ($n_{\text{bins}} = 169$)

| Model (`basis` / poles / contact / loop / bkg) | $k$ | dof | Total $D$ | $D/\mathrm{dof}$ | $J/\psi J/\psi < 7.8$ ($\chi^2/65$) | $J/\psi\psi(2S)$ ($D/56$) | $[7.0,7.4]\;\mathrm{GeV}$ $D$ ($26$ bins) | AIC | BIC | $\max\|S^\dagger S - I\|_F$ | Bound State(s) [GeV] |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| **2-ch Ladders (CM, nominal)** | | | | | | | | | | | |
| `2ch_H0_const` (0 poles, const $K$) | 10 | 159 | 432.71 | 2.721 | 309.90 / 65 | 67.54 / 56 | 108.14 | 452.7 | 484.0 | $2.7\times 10^{-15}$ | none |
| `2ch_H0_lin` (0 poles, lin $K,P$) | 15 | 154 | 279.45 | 1.815 | 146.69 / 65 | 72.18 / 56 | 109.27 | 309.4 | 356.4 | $2.0\times 10^{-15}$ | $6.019$ |
| `2ch_H1_nocontact` (1 pole) | 11 | 158 | 344.32 | 2.179 | 160.59 / 65 | 129.66 / 56 | 100.78 | 366.3 | 400.7 | $4.2\times 10^{-15}$ | none |
| `2ch_H2_nocontact` (2 poles) | 15 | 154 | 216.84 | 1.408 | 90.96 / 65 | 75.84 / 56 | 76.23 | 246.8 | 293.8 | $4.4\times 10^{-15}$ | none |
| `2ch_H3_nocontact` (3 poles, no contact) | 19 | 150 | **158.15** | 1.054 | 55.33 / 65 | 50.25 / 56 | 23.61 | 196.1 | 255.6 | $7.3\times 10^{-15}$ | none |
| `2ch_H4_nocontact` (4 poles, no contact) | 23 | 146 | 146.95 | 1.006 | 47.61 / 65 | 49.87 / 56 | 19.98 | 192.9 | 264.9 | $7.7\times 10^{-15}$ | none |
| `2ch_H1_contact` (1 pole + const $K$) | 14 | 155 | 225.43 | 1.454 | 96.20 / 65 | 78.82 / 56 | 82.49 | 253.4 | 297.3 | $5.7\times 10^{-15}$ | none |
| **`2ch_H2_contact` (2 poles + const $K$, lowest BIC)** | 18 | 151 | **158.54** | 1.050 | 54.17 / 65 | 51.43 / 56 | 20.19 | 194.5 | **250.9** | $9.7\times 10^{-15}$ | $6.105$ |
| **`2ch_H2_lin` (2 poles + lin $K,P$)** | 23 | 146 | **145.87** | **0.999** | 48.06 / 65 | 48.29 / 56 | 19.25 | **191.9** | 263.9 | $1.6\times 10^{-14}$ | $6.002$ |
| `2ch_H3_contact` (3 poles + const $K$, lowest AIC) | 22 | 147 | 146.76 | 0.998 | 47.04 / 65 | 50.34 / 56 | 19.98 | **190.8** | 259.6 | $9.9\times 10^{-15}$ | $6.006$ |
| **3-ch $+J/\psi\psi(3770)$ Ladders (CM, nominal)** | | | | | | | | | | | |
| `3ch_psi3770_H0_const` (0 poles, const $K$) | 14 | 155 | 229.33 | 1.480 | 110.71 / 65 | 66.20 / 56 | 83.03 | 257.3 | 301.1 | $3.6\times 10^{-15}$ | none |
| `3ch_psi3770_H0_lin` (0 poles, lin $K,P$) | 23 | 146 | 204.44 | 1.400 | 98.04 / 65 | 56.98 / 56 | 68.48 | 250.4 | 322.4 | $3.4\times 10^{-15}$ | none |
| `3ch_psi3770_H1_contact` (1 pole + const $K$) | 19 | 150 | 167.81 | 1.119 | 63.94 / 65 | 53.95 / 56 | 33.47 | 205.8 | **265.3** | $7.8\times 10^{-15}$ | none |
| `3ch_psi3770_H2_contact` (2 poles + const $K$) | 24 | 145 | **147.04** | 1.014 | 47.98 / 65 | 48.87 / 56 | 15.94 | **195.0** | 270.2 | $2.1\times 10^{-14}$ | $6.079$ |
| **`3ch_psi3770_H3_nocontact` (3 poles, primary 3-ch)** | 23 | 146 | **149.32** | 1.023 | 48.74 / 65 | 50.91 / 56 | 19.74 | 195.3 | 267.3 | $1.3\times 10^{-14}$ | none |
| `3ch_psi3770_H3_contact` (3 poles + const $K$) | 29 | 140 | 140.34 | 1.002 | 45.04 / 65 | 45.88 / 56 | 16.36 | 198.3 | 289.1 | $1.7\times 10^{-14}$ | $5.859$ |
| `3ch_psi3770_H4_nocontact` (4 poles) | 28 | 141 | 139.73 | 0.991 | 40.09 / 65 | 49.65 / 56 | 19.00 | 195.7 | 283.4 | $2.1\times 10^{-14}$ | none |
| `3ch_psi3770_H4_contact` (4 poles + const $K$) | 34 | 135 | 135.20 | 1.001 | 39.16 / 65 | 46.67 / 56 | 18.01 | 203.2 | 309.6 | $1.9\times 10^{-14}$ | none |
| **3-ch $+\chi_{c2}\chi_{c2}$ Ladders (CM, nominal)** | | | | | | | | | | | |
| `3ch_chic2_H0_const` (0 poles, const $K$) | 14 | 155 | **220.51** | 1.423 | 103.02 / 65 | 65.22 / 56 | 75.76 | 248.5 | 292.3 | $7.0\times 10^{-15}$ | $6.142$ |
| `3ch_chic2_H0_lin` (0 poles, lin $K,P$) | 23 | 146 | 169.16 | 1.159 | 70.80 / 65 | 49.46 / 56 | 37.73 | 215.2 | 287.1 | $1.9\times 10^{-14}$ | $6.081$ |
| **`3ch_chic2_H1_contact` (1 pole + const $K$)** | 19 | 150 | **157.52** | 1.050 | 52.87 / 65 | 52.86 / 56 | 21.65 | 195.5 | **255.0** | $1.1\times 10^{-14}$ | $6.120$ |
| **`3ch_chic2_H2_contact` (2 poles + const $K$)** | 24 | 145 | **145.39** | 1.003 | 45.67 / 65 | 49.98 / 56 | 17.68 | 193.4 | 268.5 | $1.4\times 10^{-14}$ | none |
| **`3ch_chic2_H3_nocontact` (3 poles, lowest H3 AIC)** | 23 | 146 | **145.66** | **0.998** | 46.36 / 65 | 49.57 / 56 | 18.17 | **191.7** | 263.6 | $1.3\times 10^{-14}$ | none |
| `3ch_chic2_H3_contact` (3 poles + const $K$) | 29 | 140 | 141.33 | 1.009 | 43.45 / 65 | 48.23 / 56 | 12.79 | 199.3 | 290.1 | $3.4\times 10^{-14}$ | none |
| `3ch_chic2_H4_nocontact` (4 poles) | 28 | 141 | 142.54 | 1.011 | 43.19 / 65 | 49.48 / 56 | 17.88 | 198.5 | 286.2 | $1.2\times 10^{-14}$ | none |
| **4-ch $+\chi_{c2}\chi_{c2}+J/\psi\psi(3S)$ Ladders (CM, nominal)** | | | | | | | | | | | |
| **`4ch_H0_const` (0 poles, const $K$, best 4-ch BIC)** | 19 | 150 | **170.89** | 1.139 | 67.72 / 65 | 53.44 / 56 | **35.50** | 208.9 | **268.4** | $4.8\times 10^{-15}$ | $6.126$ |
| `4ch_H0_lin` (0 poles, lin $K,P$) | 33 | 136 | 157.27 | 1.156 | 64.09 / 65 | 46.49 / 56 | 32.74 | 223.3 | 326.6 | $3.8\times 10^{-15}$ | $5.919$ |
| `4ch_H1_contact` (1 pole + const $K$) | 25 | 144 | 149.48 | 1.038 | 50.48 / 65 | 49.37 / 56 | 16.49 | 199.5 | 277.7 | $1.6\times 10^{-14}$ | $6.128$ |
| `4ch_H2_contact` (2 poles + const $K$) | 31 | 138 | 140.82 | 1.020 | 43.09 / 65 | 48.19 / 56 | 10.06 | 202.8 | 299.8 | $1.5\times 10^{-14}$ | $6.090$ |
| **`4ch_H3_nocontact` (3 poles, best 4-ch AIC)** | 27 | 142 | **143.59** | 1.011 | 46.20 / 65 | 47.73 / 56 | **14.42** | **197.6** | 282.1 | $1.6\times 10^{-14}$ | none |
| **Loop, Feed-Down, Floating-Bkg & Resolution Checks** | | | | | | | | | | | |
| `2ch_irho_H3_nocontact` ($-i\rho$) | 19 | 150 | 158.44 | 1.056 | 55.42 / 65 | 50.32 / 56 | 23.70 | 196.4 | 255.9 | $7.5\times 10^{-15}$ | none |
| `3ch_psi3770_irho_H3_nocontact` ($-i\rho$) | 23 | 146 | 149.55 | 1.024 | 49.70 / 65 | 49.88 / 56 | 21.03 | 195.5 | 267.5 | $1.4\times 10^{-14}$ | none |
| `2ch_nofd_H3` ($c_{\mathrm{FD}}=0$) | 19 | 150 | 194.23 | 1.295 | 92.00 / 65 | 50.59 / 56 | 21.42 | 232.2 | 291.7 | $8.5\times 10^{-15}$ | none |
| `2ch_nofd_H4` ($c_{\mathrm{FD}}=0$, +4th pole) | 23 | 146 | 153.51 | 1.051 | 53.37 / 65 | 49.87 / 56 | 21.42 | 199.5 | 271.5 | $1.5\times 10^{-14}$ | **$6.072$** |
| `2ch_float_H3` (free $c_{\mathrm{FD}}=1.185$) | 23 | 146 | 156.18 | 1.070 | 54.40 / 65 | 49.84 / 56 | 22.16 | 202.2 | 274.2 | $9.7\times 10^{-15}$ | none |
| `2ch_float_H4` (free $c_{\mathrm{FD}}=0.953$) | 27 | 142 | 146.10 | 1.029 | 47.35 / 65 | 49.32 / 56 | 20.54 | 200.1 | 284.6 | $1.0\times 10^{-14}$ | none |
| `3ch_psi3770_nofd_H3` ($c_{\mathrm{FD}}=0$) | 23 | 146 | 179.24 | 1.228 | 78.31 / 65 | 49.97 / 56 | 22.05 | 225.2 | 297.2 | $1.1\times 10^{-14}$ | none |
| `3ch_psi3770_nofd_H4` ($c_{\mathrm{FD}}=0$, +4th pole) | 28 | 141 | 149.32 | 1.059 | 48.87 / 65 | 49.90 / 56 | 21.33 | 205.3 | 293.0 | $1.0\times 10^{-14}$ | none |
| `3ch_psi3770_float_H3` (free $c_{\mathrm{FD}}=0.987$) | 27 | 142 | 149.31 | 1.051 | 48.76 / 65 | 50.89 / 56 | 19.72 | 203.3 | 287.8 | $1.1\times 10^{-14}$ | none |
| `3ch_psi3770_nosmear_H3` (no resolution conv.) | 23 | 146 | 150.68 | 1.032 | 49.44 / 65 | 51.38 / 56 | 20.60 | 196.7 | 268.7 | $8.0\times 10^{-15}$ | none |

*(All 40/40 audited models have physical-sheet UHP winding $= 0.000000$ in $[5.5,8.5]\times[0.003,1.2]\;\mathrm{GeV}$ and verified non-ghost positive real residues $g_a^2 > 0$ on every listed physical-sheet bound state.)*

### Table 3: Model Comparisons — Strictly Nested vs. Non-Nested Pairs

Wilks asymptotic $\chi^2_{\Delta k}$ reference values are reported **only for strictly nested parametric submodels** (enforced programmatically via `is_strictly_nested()` in `run_analysis.py`); all non-nested comparisons are evaluated solely via $\Delta D$, regional $\Delta D_{[7.0,7.4]}$, $\Delta\mathrm{AIC}$, and $\Delta\mathrm{BIC}$. *(Note that even for nested pole additions, Wilks $\chi^2_{\Delta k}$ is an approximate reference because the added pole mass is unidentifiable on the null boundary $g_{\alpha a}=0$.)*

| Comparison (`null` $\to$ `alt`) | Nested? | $D_{\text{null}} \to D_{\text{alt}}$ | $\Delta D$ | $\Delta D_{[7.0,7.4]}$ | $\Delta k$ | $\Delta\mathrm{AIC}$ | $\Delta\mathrm{BIC}$ | Wilks Ref. $p$ ($Z$) | Verdict |
|---|---|---:|---:|---:|---:|---:|---:|---|---|
| **Non-Nested Zero-Pole vs. Bare-Pole Comparisons** | | | | | | | | | |
| `2ch`: `H0_const` vs `H3_nocontact` | No | $432.71 \to 158.15$ | 274.56 | 84.53 | +9 | $-256.6$ | $-228.4$ | — *(non-nested)* | `H3` strongly preferred (AIC & BIC) |
| `2ch`: `H0_lin` vs `H3_nocontact` | No | $279.45 \to 158.15$ | 121.30 | 85.66 | +4 | $-113.3$ | $-100.8$ | — *(non-nested)* | `H3` strongly preferred (AIC & BIC) |
| `3ch_psi3770`: `H0_const` vs `H3_nocontact` | No | $229.33 \to 149.32$ | 80.01 | 63.29 | +9 | $-62.0$ | $-33.8$ | — *(non-nested)* | `H3` strongly preferred (AIC & BIC) |
| `3ch_psi3770`: `H0_lin` vs `H3_nocontact` | No | $204.44 \to 149.32$ | 55.12 | 48.73 | 0 | $-55.1$ | $-55.1$ | — *(non-nested)* | `H3` strongly preferred at equal $k=23$ |
| `3ch_psi3770`: `H0_lin` vs `H3_contact` | No | $204.44 \to 140.34$ | 64.10 | 52.12 | +6 | $-52.1$ | $-33.3$ | — *(non-nested)* | `H3_contact` preferred (AIC & BIC) |
| `3ch_chic2`: `H0_const` vs `H3_nocontact` | No | $220.51 \to 145.66$ | 74.86 | 57.58 | +9 | $-56.9$ | $-28.7$ | — *(non-nested)* | `H3` strongly preferred (AIC & BIC) |
| `3ch_chic2`: `H0_lin` vs `H3_nocontact` | No | $169.16 \to 145.66$ | 23.50 | 19.55 | 0 | $-23.5$ | $-23.5$ | — *(non-nested)* | `H3` preferred at equal $k=23$ |
| **`4ch`: `H0_const` vs `H3_nocontact`** | **No** | **$170.89 \to 143.59$** | **27.30** | **21.08** | **+8** | **$-11.3$** | **$+13.7$** | — *(non-nested)* | **BIC prefers `H0_const`; AIC prefers `H3`** |
| `4ch`: `H0_lin` vs `H3_nocontact` | No | $157.27 \to 143.59$ | 13.68 | 18.32 | $-6$ | $-25.7$ | $-44.5$ | — *(non-nested)* | `H3` preferred (6 fewer params) |
| **Non-Nested Fewer-Pole + Contact vs. 3-Pole-No-Contact** | | | | | | | | | |
| `2ch`: `H2_contact` vs `H3_nocontact` | No | $158.54 \to 158.15$ | 0.39 | $-3.42$ | +1 | $+1.6$ | $+4.7$ | — *(non-nested)* | `H2_contact` beats `H3` on AIC & BIC |
| `2ch`: `H3_nocontact` vs `H2_lin` | No | $158.15 \to 145.87$ | 12.28 | 4.36 | +4 | **$-4.3$** | **$+8.2$** | — *(non-nested)* | **AIC prefers `H2_lin`; BIC prefers `H3`** |
| `3ch_chic2`: `H3_nocontact` vs `H2_contact` | No | $145.66 \to 145.39$ | 0.27 | 0.49 | +1 | $+1.7$ | $+4.9$ | — *(non-nested)* | Comparable $D$; `H3` slight AIC/BIC edge |
| **Strictly Nested Ladders (Without & With Contact Terms)** | | | | | | | | | |
| `2ch` (no contact): `H1` $\to$ `H2` $\to$ `H3` | Yes | $344.32 \to 216.84 \to 158.15$ | 127.47 / 58.70 | 24.55 / 52.62 | 4 / 4 | $-119.5$ / $-50.7$ | $-107.0$ / $-38.2$ | $10.7\sigma$ / $6.9\sigma$ | 3 bare poles needed *without contact* |
| `2ch` (const $K$): `H0c` $\to$ `H1c` $\to$ `H2c` $\to$ `H3c` | Yes | $432.71\to 225.43\to 158.54\to 146.76$ | 207.3 / 66.9 / 11.8 | 25.7 / 62.3 / 0.2 | 4/4/4 | $-199.3$/$-58.9$/$-3.8$ | $-186.8$/$-46.4$/$+8.7$ | $13.9\sigma$/$7.4\sigma$/$2.4\sigma$ | BIC stops at **2 bare poles** (`H2_contact`) |
| `2ch` (lin $K,P$): `H0_lin` $\to$ `H2_lin` | Yes | $279.45 \to 145.87$ | 133.58 | 90.02 | +8 | $-117.6$ | $-92.5$ | $5.1\times 10^{-25}$ ($10.3\sigma$) | 2 bare poles strongly beat `H0_lin` |
| `3ch_psi3770` (const $K$): `H0c` $\to$ `H1c` $\to$ `H2c` $\to$ `H3c` | Yes | $229.33\to 167.81\to 147.04\to 140.34$ | 61.5 / 20.8 / 6.7 | 49.6 / 17.5 / $-0.4$ | 5/5/5 | $-51.5$/$-10.8$/$+3.3$ | $-35.9$/$+4.9$/$+19.0$ | $6.9\sigma$/$3.3\sigma$/$1.2\sigma$ | BIC stops at 1, AIC at **2 bare poles** |
| `3ch_chic2` (const $K$): `H0c` $\to$ `H1c` $\to$ `H2c` $\to$ `H3c` | Yes | $220.51\to 157.52\to 145.39\to 141.33$ | 63.0 / 12.1 / 4.1 | 54.1 / 4.0 / 4.9 | 5/5/5 | $-53.0$/$-2.1$/$+5.9$ | $-37.3$/$+13.5$/$+21.6$ | $7.0\sigma$/$2.1\sigma$/$0.6\sigma$ | BIC stops at 1, AIC at **2 bare poles** |
| `4ch` (const $K$): `H0c` $\to$ `H1c` $\to$ `H2c` | Yes | $170.89 \to 149.48 \to 140.82$ | 21.41 / 8.65 | 19.01 / 6.43 | 6 / 6 | $-9.4$ / $+3.3$ | $+9.4$ / $+22.1$ | $3.17\sigma$ / $1.30\sigma$ | BIC stops at **0**, AIC at **1 bare pole** |
| **Feed-Down Sensitivity (`H3` $\to$ `H4`)** | | | | | | | | | |
| `2ch`: `H3` $\to$ `H4` (nominal / `float_bkg`) | Yes | $158.15\to 146.95$ / $156.18\to 146.10$ | 11.20 / 10.09 | 3.63 / 1.62 | 4 / 4 | $-3.2$ / $-2.1$ | **$+9.3$ / $+10.4$** | $2.25\sigma$ / $2.06\sigma$ | 4th pole **rejected by BIC** |
| `3ch_psi3770`: `H3` $\to$ `H4` (no-K / const $K$) | Yes | $149.32\to 139.73$ / $140.34\to 135.20$ | 9.59 / 5.15 | 0.75 / $-1.66$ | 5 / 5 | $+0.4$ / $+4.9$ | **$+16.1$ / $+20.5$** | $1.71\sigma$ / $0.84\sigma$ | 4th pole **rejected by AIC & BIC** |
| `2ch`: `H3` $\to$ `H4` (`no_feeddown`, $c_{\mathrm{FD}}=0$) | Yes | $194.23 \to 153.51$ | **40.72** | $-0.01$ | 4 | **$-32.7$** | **$-20.2$** | $3.1\times 10^{-8}$ ($5.54\sigma$) | 4th pole preferred: restores $X(6600)$ + `(++)` $X(6200)$ ($6072\;\mathrm{MeV}$) |
| `3ch_psi3770`: `H3` $\to$ `H4` (`no_feeddown`, $c_{\mathrm{FD}}=0$) | Yes | $179.24 \to 149.32$ | **29.93** | 0.72 | 5 | **$-19.9$** | **$-4.3$** | $1.5\times 10^{-5}$ ($4.32\sigma$) | 4th pole preferred: restores $X(6600)$ (no phys./adj. $X(6200)$ pole) |

**Key physical takeaways from Tables 2–3 and Figures 1–2:**
1. **Why `4ch_H0_const` is competitive on BIC yet loses in $[7.0, 7.4]\;\mathrm{GeV}$:** Adding $\chi_{c2}\chi_{c2}$ ($7112\;\mathrm{MeV}$) and $J/\psi\psi(3S)$ ($7136\;\mathrm{MeV}$) gives `4ch_H0_const` $10$ constant contact couplings ($k=19$ total), enough to dynamically generate physical-adjacent poles near $6.50$ and $6.86\;\mathrm{GeV}$ and reproduce the $[6.2, 7.0]\;\mathrm{GeV}$ spectra almost identically to `4ch_H3_nocontact` ($D_{[6.2,6.6]}=15.74$ vs $14.42$, $D_{[6.6,7.0]}=14.13$ vs $11.62$). Consequently, BIC prefers `4ch_H0_const` ($268.4$) over `4ch_H3_nocontact` ($282.1$, $k=27$). However, as clearly visible in [fig1_spectra_and_pulls.png](file://figures/fig1_spectra_and_pulls.png), without an adjacent-sheet pole near $7.1\text{–}7.2\;\mathrm{GeV}$, `4ch_H0_const` struggles to generate the sharp $7.15\;\mathrm{GeV}$ dip and $X(7100)$ peak simultaneously in $J/\psi J/\psi$ and $J/\psi\psi(2S)$, incurring $D_{[7.0,7.4]} = 35.50$ ($26.10$ in $J/\psi J/\psi$ + $9.40$ in $J/\psi\psi(2S)$) vs $14.42$ ($10.75 + 3.67$) for `4ch_H3_nocontact` ($\Delta D_{[7.0,7.4]} = 21.08$, $77\%$ of the total $\Delta D = 27.30$). Adding just one bare pole at $7.21\;\mathrm{GeV}$ (`4ch_H1_contact`) eliminates $19.01$ of that $21.08$ local excess ($D_{[7.0,7.4]} = 16.49$).
2. **Why three bare poles are NOT uniquely required once contact terms are allowed:** Across every basis, once constant (or linear) contact terms are enabled, 1–2 bare poles already match or outperform `H3_nocontact` on BIC (`2ch_H2_contact`: $250.9$, `3ch_chic2_H1_contact`: $255.0$, `3ch_psi3770_H1_contact`: $265.3$ vs $267.3$) or AIC (`2ch_H2_lin`: $191.9$, `3ch_psi3770_H2_contact`: $195.0$) or deviance (`3ch_chic2_H2_contact`: $145.39$ vs $145.66$). In all seven 1- and 2-bare-pole + contact models achieving $D_{[7.0,7.4]} \le 21.7$, a bare pole is placed at $7.15\text{–}7.22\;\mathrm{GeV}$ to produce $X(7100)$ near $7.19\text{–}7.21\;\mathrm{GeV}$, while `3ch_psi3770_H1_contact` ($D_{[7.0,7.4]}=33.47$) places its single bare pole lower ($7.05\;\mathrm{GeV}$, pole at $7103.4\;\mathrm{MeV}$) and `2ch_H1_contact` ($D_{[7.0,7.4]}=82.49$) places its single bare pole at $6.49\;\mathrm{GeV}$ with no $X(7100)$ pole.

---

## 5. Riemann-Sheet Pole Positions, Shadow Poles, Residues & Conditional Weinberg Compositeness

### Table 4A: Three-Bare-Pole (`H3_nocontact`) S-Matrix Poles and Compositeness Across Channel Bases (250-Replica Parametric Bootstrap 68% CL Uncertainties)

| Model | State (Sheet) | $M_p$ [MeV] (MLE / Boot Med $\pm 1\sigma$) | $\Gamma_p$ [MeV] (MLE / Boot Med $\pm 1\sigma$) | Shadow Pole (Sheet, $M_p$, $\Gamma_p$) [MeV] | Shadow Sep. [MeV] | $\|g_a\|$ [GeV] | Guo–Oller $\tilde Z$ ($\tilde X_a$) | Sum-Rule Err |
|---|---|---|---|---|---|---|---:|---:|
| **CMS BW** (`2602.02252` T1) | $X(6600)$ / $X(6900)$ / $X(7100)$ | $6593\pm 29$ / $6847\pm 18$ / $7173\pm 16$ | $446\pm 105$ / $135\pm 21$ / $73\pm 19$ | *(Non-unitary BW — no sheets)* | — | — | — | — |
| **`2ch_H3_nocontact`** (CM) | **$X(6600)$** `(-+)` | **$6520.1$** ($6505^{+43}_{-34}$) | **$583.2$** ($570^{+71}_{-67}$) | — | — | $[4.07, 2.94]$ | **$0.625 \pm 0.066$** ($[0.28, 0.09]$) | $6.5\times 10^{-11}$ |
| | **$X(6900)$** `(--)` | **$6858.0$** ($6859^{+13}_{-14}$) | **$159.2$** ($161^{+24}_{-26}$) | `(-+)` $6824.1$, $100.9$ ($6823^{+11}_{-9}$, $94^{+23}_{-25}$) | $49.9^{+20.2}_{-18.4}$ | $[1.56, 1.20]$ | **$0.876 \pm 0.028$** ($[0.05, 0.08]$) | $2.8\times 10^{-11}$ |
| | **$X(7100)$** `(--)` | **$7180.1$** ($7181^{+12}_{-11}$) | **$63.5$** ($63^{+21}_{-15}$) | `(-+)` $7183.4$, $68.4$ ($7184^{+14}_{-15}$, $66^{+22}_{-18}$) | $5.5^{+3.7}_{-2.5}$ | $[0.95, 0.29]$ | **$0.981 \pm 0.008$** ($[0.02, 0.002]$) | $6.1\times 10^{-12}$ |
| **`2ch_irho_H3`** ($-i\rho$) | $X(6600)$ / $X(6900)$ / $X(7100)$ | $6524.5$ / $6856.1$ / $7180.0$ | $580.2$ / $157.2$ / $65.2$ | `(-+)` $6825.8$ ($105.1$); `(-+)` $7183.2$ ($69.1$) | $39.9$ / $3.8$ | $[4.03,2.62]$ / $[1.58,1.16]$ / $[0.97,0.28]$ | $0.588$ / $0.889$ / $0.985$ | $\le 1.6\times 10^{-10}$ |
| **`3ch_psi3770_H3`** (CM) | **$X(6600)$** `(-++)` | **$6621.5$** ($6601^{+127}_{-83}$) | **$652.1$** ($649^{+139}_{-121}$) | — | — | $[4.40, 0.62, 3.95]$ | **$0.575 \pm 0.073$** ($[0.27, 0.004, 0.15]$) | $1.1\times 10^{-10}$ |
| | **$X(6900)$** `(--+)` | **$6842.8$** ($6842^{+27}_{-33}$) | **$206.8$** ($212^{+62}_{-48}$) | `(-++)` $6843.4$, $157.3$; `(---)` $6910.4$, $298.6$ | $28.2^{+41.2}_{-11.3}$ | $[2.25, 1.00, 2.41]$ | **$0.615 \pm 0.123$** ($[0.10, 0.05, 0.23]$) | $1.1\times 10^{-10}$ |
| | **$X(7100)$** `(---)` | **$7191.8$** ($7191^{+11}_{-9}$) | **$44.1$** ($45^{+19}_{-15}$) | `(-+-)` $7192.0$, $45.2$ ($7190^{+11}_{-11}$, $43^{+19}_{-16}$) | $1.5^{+3.9}_{-0.9}$ | $[0.31, 0.11, 0.95]$ | **$0.969 \pm 0.014$** ($[0.002, 0.0003, 0.03]$) | $8.6\times 10^{-12}$ |
| **`3ch_chic2_H3`** (CM) | **$X(6600)$** `(-++)` | **$6622.3$** ($6619^{+56}_{-50}$) | **$486.9$** ($507^{+92}_{-81}$) | — | — | $[3.07, 0.64, 0.20]$ | **$0.787 \pm 0.029$** ($[0.20, 0.007, 0.0004]$) | $1.3\times 10^{-10}$ |
| | **$X(6900)$** `(--+)` | **$6771.9$** ($6783^{+25}_{-39}$) | **$173.0$** ($163^{+49}_{-42}$) | `(+-+)` $6759.1$, $183.7$ ($6774^{+32}_{-43}$, $157^{+62}_{-64}$) | $12.1^{+28.2}_{-7.4}$ | $[0.56, 4.03, 4.06]$ | **$0.462 \pm 0.031$** ($[0.003, 0.41, 0.12]$) | $4.1\times 10^{-10}$ |
| | **$X(7100)$** `(---)` | **$7197.5$** ($7196^{+13}_{-10}$) | **$41.7$** ($40^{+18}_{-12}$) | `(-+-)` $7193.1$, $55.6$ ($7194^{+11}_{-10}$, $53^{+21}_{-17}$) | $7.8^{+6.7}_{-3.4}$ | $[0.02, 0.36, 1.27]$ | **$0.903 \pm 0.030$** ($[0.000, 0.003, 0.09]$) | $3.2\times 10^{-11}$ |
| **`4ch_H3_nocontact`** (CM) | **$X(6600)$** `(-+++)` | **$6629.7$** | **$485.6$** | — | — | $[3.16, 1.44, 0.63, 0.38]$ | **$0.751$** ($[0.21, 0.04, 0.004, 0.002]$) | $5.3\times 10^{-11}$ |
| | **$X(6900)$** `(--++)` | **$6793.8$** | **$186.9$** | `(+-++)` $6756.0$, $350.1$ | $90.0$ | $[0.94, 2.92, 3.00, 2.06]$ | **$0.473$** ($[0.01, 0.35, 0.12, 0.05]$) | $1.2\times 10^{-10}$ |
| | **$X(7100)$** `(----)` | **$7195.7$** | **$34.8$** | `(+---)` $7195.7$, $34.8$ | $0.03$ | $[0.01, 0.05, 0.58, 1.25]$ | **$0.882$** ($[0.0, 0.0001, 0.02, 0.10]$) | $4.7\times 10^{-11}$ |
| **`2ch_nofd_H4`** ($c_{\mathrm{FD}}=0$, 200 boot) | **$X(6200)$** `(++)` | **$6072.3$** ($6071^{+50}_{-56}$) | **$0.0$** (bound) | `(+-)` $6076.6$, $0.0$ | $4.3$ | $[1.16, 0.32]$ | **$0.928 \pm 0.120$** ($[0.07, 0.002]$) | $1.9\times 10^{-11}$ |

### Table 4B: Complete Physical-Adjacent Pole & Compositeness Inventory Across All Audited Contact-Term Models (`k_order >= 0`, Nominal)

| Model ($N_p$, contact, $k$, $D$, BIC) | $X(6600)$ Pole (Sheet, $M_p$, $\Gamma_p$, $\tilde Z$) | $X(6900)$ Pole (Sheet, $M_p$, $\Gamma_p$, $\tilde Z$) | $X(7100)$ Pole (Sheet, $M_p$, $\Gamma_p$, $\tilde Z$) | $D_{[7.0,7.4]}$ |
|---|---|---|---|---:|
| `2ch_H1_contact` ($1$p, const $K$, $k=14$, $D=225.43$, BIC $297.3$) | `(-+)` $6637.0$, $317.2$, $\tilde Z = 0.548$ | `(--)` $6861.5$, $166.2$, $\tilde Z = 0.781$ | ***None*** | 82.49 |
| **`2ch_H2_contact`** ($2$p, const $K$, $k=18$, $D=158.54$, BIC $250.9$) | `(-+)` $6536.4$, $495.4$, $\tilde Z = 0.231$ | `(--)` $6868.1$, $178.7$, $\tilde Z = 0.870$ | `(--)` $7187.0$, $65.1$, **$\tilde Z = 0.976$** | 20.19 |
| **`2ch_H2_lin`** ($2$p, lin $K,P$, $k=23$, $D=145.87$, BIC $263.9$) | `(-+)` $6540.2$, $456.5$, $\tilde Z = 0.466$ | `(--)` $6878.0$, $214.1$, $\tilde Z = 0.810$ | `(--)` $7194.3$, $31.1$, **$\tilde Z = 0.987$** | 19.25 |
| `2ch_H3_contact` ($3$p, const $K$, $k=22$, $D=146.76$, BIC $259.6$) | `(-+)` $6583.8$, $466.6$, $\tilde Z = 0.664$ | `(--)` $6793.9$, $116.9$, $\tilde Z = 0.614$ | `(--)` $7206.6$, $66.3$, **$\tilde Z = 0.955$** | 19.98 |
| `3ch_psi3770_H0_const` ($0$p, const $K$, $k=14$, $D=229.33$, BIC $301.1$) | `(-++)` $6697.2$, $405.8$, **$\tilde Z \equiv 0.000$** | ***None*** | ***None*** | 83.03 |
| **`3ch_psi3770_H1_contact`** ($1$p, const $K$, $k=19$, $D=167.81$, BIC $265.3$) | `(-++)` $6596.8$, $531.0$, $\tilde Z = 0.029$ | ***None*** | `(---)` **$7103.4$, $89.3$**, **$\tilde Z = 0.936$** | **33.47** |
| **`3ch_psi3770_H2_contact`** ($2$p, const $K$, $k=24$, $D=147.04$, BIC $270.2$) | `(-++)` $6562.1$, $473.5$, $\tilde Z = 0.033$ | `(--+)` $6779.5$, $148.6$, $\tilde Z = 0.186$ | `(---)` $7211.8$, $27.1$, **$\tilde Z = 0.982$** | 15.94 |
| `3ch_psi3770_H3_contact` ($3$p, const $K$, $k=29$, $D=140.34$, BIC $289.1$) | `(-++)` $6595.1$, $431.5$, $\tilde Z = 0.197$ | `(--+)` $6727.0$, $156.8$, $\tilde Z = 0.174$ | `(---)` $7205.9$, $30.3$, **$\tilde Z = 0.979$** | 16.36 |
| `3ch_psi3770_H4_contact` ($4$p, const $K$, $k=34$, $D=135.20$, BIC $309.6$) | `(-++)` $6471.6$, $3.9$, $\tilde Z = 0.633$ | `(--+)` $6829.6$, $220.4$, **$\tilde Z = 0.432$** | `(---)` $7204.9$, $54.2$, **$\tilde Z = 0.962$** | 18.01 |
| **`3ch_chic2_H0_const`** ($0$p, const $K$, $k=14$, $D=220.51$, BIC $292.3$) | `(-++)` $6513.4$, $437.6$, **$\tilde Z \equiv 0.000$** | `(--+)` $6870.1$, $149.7$, **$\tilde Z \equiv 0.000$** ($\tilde X_{2\chi_{c2}}=0.89$) | ***None on `(---)`*** | **75.76** |
| **`3ch_chic2_H1_contact`** ($1$p, const $K$, $k=19$, $D=157.52$, BIC $255.0$) | `(-++)` $6525.2$, $528.9$, $\tilde Z = 0.045$ | `(--+)` $6872.6$, $223.3$, $\tilde Z = 0.184$ | `(---)` $7189.9$, $43.2$, **$\tilde Z = 0.894$** | 21.65 |
| **`3ch_chic2_H2_contact`** ($2$p, const $K$, $k=24$, $D=145.39$, BIC $268.5$) | `(-++)` $6636.2$, $487.8$, **$\tilde Z = 0.755$** | `(--+)` $6806.2$, $126.2$, $\tilde Z = 0.130$ | `(---)` $7196.2$, $38.6$, **$\tilde Z = 0.913$** | 17.68 |
| `3ch_chic2_H3_contact` ($3$p, const $K$, $k=29$, $D=141.33$, BIC $290.1$) | `(-++)` $6655.7$, $499.3$, $\tilde Z = 0.661$ | `(--+)` $6806.1$, $102.0$, **$\tilde Z = 0.202$** | `(---)` $7188.5$, $30.0$, **$\tilde Z = 0.934$** | 12.79 |
| **`4ch_H0_const`** ($0$p, const $K$, $k=19$, $D=170.89$, BIC $268.4$) | `(-+++)` $6498.3$, $601.5$, **$\tilde Z \equiv 0.000$** | `(--++)` $6864.5$, $277.7$, **$\tilde Z \equiv 0.000$** ($\tilde X_{2\chi_{c2}}=0.80$) | ***None on `(---+)` / `(----)`*** | **35.50** |
| **`4ch_H1_contact`** ($1$p, const $K$, $k=25$, $D=149.48$, BIC $277.7$) | `(-+++)` $6504.3$, $630.4$, $\tilde Z = 0.037$ | `(--++)` $6865.7$, $241.0$, $\tilde Z = 0.055$ | `(----)` $7203.9$, $27.8$, **$\tilde Z = 0.953$** | 16.49 |
| `4ch_H2_contact` ($2$p, const $K$, $k=31$, $D=140.82$, BIC $299.8$) | `(-+++)` $6545.8$, $620.1$, $\tilde Z = 0.074$ | `(--++)` $6871.5$, $217.2$, **$\tilde Z = 0.269$** | `(----)` $7192.5$, $54.2$, **$\tilde Z = 0.848$** | 10.06 |

*(Note: `2ch_H0_const` has no resonance poles in $[5.95, 7.50]\;\mathrm{GeV}$. In `3ch_chic2_H3_contact`, an additional narrow pole sits near $2\chi_{c2}$ threshold at $7121.1\;\mathrm{MeV}$, $\Gamma=7.0\;\mathrm{MeV}$, $\tilde Z=0.858$.)*

### Table 4C: Nominal `H4_nocontact` Fits and `no_feeddown` ($c_{\mathrm{FD}}=0$) Pole Inventory

| Model ($k$, $D$, BIC) | Near-Threshold Pole (Phys./Adj. Sheet) | Other Subthreshold Poles ($<6250\;\mathrm{MeV}$) | $X(6600)$ Pole (Sheet, $M_p$, $\Gamma_p$, $\tilde Z$) | $X(6900)$ Pole (Sheet, $M_p$, $\Gamma_p$, $\tilde Z$) | $X(7100)$ Pole (Sheet, $M_p$, $\Gamma_p$, $\tilde Z$) | $D_{[7.0,7.4]}$ |
|---|---|---|---|---|---|---:|
| `2ch_H4_nocontact` ($23$, $146.95$, $264.9$) | none | none | `(-+)` $6600.6$, $515.4$, $0.752$ | `(--)` $6796.9$, $104.5$, $0.632$ | `(--)` **$7206.5$, $82.5$**, $0.940$ | 19.98 |
| `3ch_psi3770_H4_nocontact` ($28$, $139.73$, $283.4$) | none | none | `(-++)` $6581.6$, $750.6$, $0.552$ | `(--+)` $6858.3$, $205.3$, $0.651$ | `(---)` $7194.4$, $42.8$, $0.968$ | 19.00 |
| `3ch_chic2_H4_nocontact` ($28$, $142.54$, $286.2$) | `(-++)` $6314.3$, $0.0$, $0.994$ *(decoupled)* | `(--+)` $6234.4$, $14.4$ | `(-++)` $6592.3$, $504.3$, $0.774$ | `(--+)` $6779.5$, $169.0$, $0.458$ | `(---)` $7197.3$, $44.1$, $0.898$ | 17.88 |
| **`2ch_nofd_H3`** ($19$, $194.23$, $291.7$) | **`(-+)` $5950.0$, $0.0$, $0.343$** | — | ***None*** | `(--)` $6861.2$, $209.6$, $0.806$ | `(--)` $7174.9$, $63.2$, $0.979$ | 21.42 |
| **`2ch_nofd_H4`** ($23$, $153.51$, $271.5$) | **`(++)` $6072.3$, $0.0$, $0.928$** | `(-+)` $5952.9$; `(+-)` $6076.6$; `(--)` $5994.0$ | `(-+)` $6568.5$, $394.3$, $0.464$ | `(--)` $6866.6$, $154.9$, $0.880$ | `(--)` $7184.9$, $40.6$, $0.988$ | 21.42 |
| **`3ch_psi3770_nofd_H3`** ($23$, $179.24$, $297.2$) | **`(-++)` $6142.8$, $0.0$, $0.305$** | `(--+)` $6143.1$, $0.0$ | ***None*** | `(--+)` $6773.4$, $142.3$, $0.563$ | `(---)` $7183.7$, $54.5$, $0.964$ | 22.05 |
| **`3ch_psi3770_nofd_H4`** ($28$, $149.32$, $293.0$) | ***None on `(+++)` / `(-++)`*** | `(++-)` $6067.1$, $0.0$, $0.748$ *(non-adj.)* | **`(-++)` $6537.7$, $293.3$, $0.512$** | `(--+)` $6775.5$, $148.4$, $0.488$ | `(---)` $7189.6$, $55.8$, $0.962$ | 21.33 |

**Structural summary & strict validity caveats:**
- Tables 4A–4C make the **conditional nature** of our compactness and pole-content conclusions completely transparent:
  1. For **$X(6600)$** and **$X(6900)$**, constant-contact models span very wide $\tilde Z$ ranges across bases and bare-pole counts: $\tilde Z \in [0.00, 0.43]$ for $X(6900)$ across all 3- and 4-channel constant-contact fits ($0.00\text{–}0.19$ in `3ch_chic2_H0_const`, `4ch_H0_const`, `4ch_H1_contact`, `3ch_chic2_H1_contact`, `3ch_chic2_H2_contact`, `3ch_psi3770_H2_contact`, `3ch_psi3770_H3_contact`, rising to $0.202$ in `3ch_chic2_H3_contact`, $0.269$ in `4ch_H2_contact`, and $0.432$ in `3ch_psi3770_H4_contact`, and $0.61\text{–}0.87$ in 2-channel constant-contact fits), and $\tilde Z \in [0.00, 0.75]$ for $X(6600)$ across all constant-contact fits ($0.00\text{–}0.23$ in the ten contact-dominated fits vs. $0.55\text{–}0.75$ in the remaining five constant-contact fits, reaching $0.755$ in `3ch_chic2_H2_contact`). Thus, their compact vs. molecular weights cannot be pinned down from the $J/\psi J/\psi + J/\psi\psi(2S)$ spectra alone without constraining unobserved coupled channels and contact terms.
  2. For **$X(7100)$**, the bare-pole models show a clear distinction between models that describe $[7.0, 7.4]\;\mathrm{GeV}$ well and under-parameterized 1-pole models:
     - `2ch_H1_nocontact`, `2ch_H2_nocontact`, and `2ch_H1_contact` ($D_{[7.0,7.4]} = 76.2\text{–}100.8$) have **no adjacent $X(7100)$ pole**.
     - `3ch_psi3770_H1_contact` ($D=167.81$, BIC $=265.3 < 267.3$ of `3ch_psi3770_H3_nocontact`, $D_{[7.0,7.4]}=33.47$) has a bare-pole-dominated `(---)` pole at **$M_p = 7103.4\;\mathrm{MeV}$, $\Gamma_p = 89.3\;\mathrm{MeV}$, $\tilde Z = 0.936$**.
     - All remaining $20$ nominal smeared bare-pole models (4 CM + 2 $-i\rho$ `H3_nocontact`, 7 remaining 1–2 bare-pole + contact models, 3 `H3_contact`, and 4 `H4` models; $D_{[7.0,7.4]} = 10.1\text{–}23.7$) yield a bare-pole-dominated $X(7100)$ pole with $M_p \in [7180, 7212]\;\mathrm{MeV}$ and $\tilde Z \in [0.85, 0.99]$, with width $\Gamma_p \in [27, 65]\;\mathrm{MeV}$ in 18 of those 20 models (including all 4 CM `H3_nocontact` fits: $35\text{–}64\;\mathrm{MeV}$, and all 7 good-$D_{[7.0,7.4]}$ 1–2 pole + contact fits: $27\text{–}65\;\mathrm{MeV}$), rising to $66.3\;\mathrm{MeV}$ in `2ch_H3_contact` and **$82.5\;\mathrm{MeV}$ in `2ch_H4_nocontact`** (and $73.4\;\mathrm{MeV}$ without CMS resolution smearing in `3ch_psi3770_nosmear_H3`).
     - Because `4ch_H0_const` (zero bare poles, $\tilde Z \equiv 0$, no adjacent $7.1\text{–}7.2\;\mathrm{GeV}$ pole) is still preferred by BIC over `4ch_H3_nocontact` ($268.4$ vs $282.1$) despite describing $[7.0,7.4]\;\mathrm{GeV}$ substantially worse ($D_{[7.0,7.4]} = 35.50$ vs $14.42$), **the compactness of $X(7100)$ is established conditionally on the bare-pole parametrization** (or on AIC / local $[7.0,7.4]\;\mathrm{GeV}$ fit preference), not unconditionally.
  3. For **$X(6200)$ under omitted feed-down** (Table 4C), both `2ch_nofd_H3` and `3ch_psi3770_nofd_H3` already drop $X(6600)$ to place a subthreshold virtual pole ($5950.0$ and $6142.8\;\mathrm{MeV}$), and adding a 4th bare pole restores $X(6600)$ in both bases—yielding a simultaneous physical-sheet bound state `(++)` at $6072.3\;\mathrm{MeV}$ in `2ch_nofd_H4`, but leaving **no near-threshold pole on the physical `(+++)` or adjacent `(-++)` sheet** in `3ch_psi3770_nofd_H4` (only a non-adjacent `(++-)` pole at $6067.1\;\mathrm{MeV}$ alongside $a_0 = -0.499\;\mathrm{fm}$).
- **Floating-background invariance (`3ch_psi3770_float_H3`):** Floating $c_{\mathrm{FD}}$ (no prior) and CMS-constrained $c_{\mathrm{comb}}, c_{\mathrm{dps}}$ recovers $c_{\mathrm{FD}}=0.987$ and shifts the `3ch_psi3770` poles by only $+7.2$, $-0.2$, and $+0.2\;\mathrm{MeV}$.
- **Complex Weinberg validity caveat:** For broad resonances ($X(6600)$) or near-threshold strongly coupled states (`3ch_chic2` $X(6900)$), individual complex $X_a, Z$ carry substantial imaginary parts, so probabilistic interpretations rely on Morgan–Pennington pole counting and the normalized Guo–Oller weight $\tilde Z$ (whereas $X(7100)$ in bare-pole fits lies in the narrow-resonance regime $|\operatorname{Im} Z| \le 0.14$).

### Table 5: Near-Threshold Effective-Range Parameters $(a_0, r_0)$ and Matuschek $\bar X_A$

| Model | $a_0(J/\psi J/\psi)$ [fm] | $r_0(J/\psi J/\psi)$ [fm] | $\bar X_A(J/\psi J/\psi)$ | $a_0(J/\psi\psi(2S))$ [fm] | $r_0(J/\psi\psi(2S))$ [fm] |
|---|---:|---:|---:|---|---|
| `2ch_H3_nocontact` (250 boot) | $-0.157$ ($-0.162 \pm 0.016$) | $-0.353$ ($-0.352^{+0.025}_{-0.031}$) | $0.427$ ($0.433 \pm 0.028$) | $+0.102 - 0.146i$ | $-0.214 + 0.696i$ |
| `3ch_psi3770_H3` (250 boot) | $-0.139$ ($-0.147^{+0.029}_{-0.027}$) | $-0.323$ ($-0.312^{+0.032}_{-0.050}$) | $0.420$ ($0.439^{+0.042}_{-0.056}$) | $-0.013 - 0.040i$ | $-4.460 + 0.272i$ |
| `3ch_chic2_H3` (250 boot) | $-0.092$ ($-0.094^{+0.014}_{-0.024}$) | $-0.493$ ($-0.474^{+0.075}_{-0.084}$) | $0.293$ ($0.299^{+0.058}_{-0.039}$) | $-0.563 - 0.0004i$ | $-0.464 + 0.005i$ |
| `4ch_H3_nocontact` | $-0.099$ | $-0.441$ | $0.317$ | $-0.389 - 0.000i$ | $-0.459 - 0.004i$ |
| `4ch_H0_const` (bound $6126\;\mathrm{MeV}$) | $+0.333$ | $-0.323$ | $0.583$ | $+0.035 - 0.306i$ | $+0.426 + 0.497i$ |
| `3ch_psi3770_nofd_H3` ($c_{\mathrm{FD}}=0$, virt. $6143\;\mathrm{MeV}$) | **$-0.675$** | $-0.266$ | **$0.748$** | $-0.628 - 0.002i$ | $-0.541 - 0.001i$ |
| `3ch_psi3770_nofd_H4` ($c_{\mathrm{FD}}=0$, no phys./adj. $X(6200)$) | **$-0.499$** | $-0.317$ | **$0.664$** | $-0.543 - 0.002i$ | $-0.549 - 0.005i$ |
| `2ch_nofd_H3` ($c_{\mathrm{FD}}=0$, virt. $5950\;\mathrm{MeV}$) | $-0.332$ | $-0.161$ | $0.713$ | $+0.007 - 0.409i$ | $-0.219 + 0.505i$ |
| `2ch_nofd_H4` ($c_{\mathrm{FD}}=0$, bound $6072\;\mathrm{MeV}$) | $-0.026$ ($-0.051^{+0.182}_{-0.042}$) | $-28.3$ (CDD zero) | $0.021$ ($0.144 \pm 0.12$) | $+0.212 - 0.232i$ | $+0.304 + 0.251i$ |

---

## 6. Radial Regge Linearity & Width-Ratio Survival (Conditional on 3-Bare-Pole Fits)

CMS (`2602.02252`, Sec. 3.1, Figs. 5–6) argued from its non-unitary BW parameters that $X(6600), X(6900), X(7100)$ ($n=2,3,4$) lie on a linear radial Regge trajectory $n = \beta M_n^2 + \beta_0$ and follow an exponential width decrease $\Gamma(n+1)/\Gamma(n) = 0.37 \pm 0.07$. Table 6 tests both claims using unitary S-matrix pole parameters from the `H3_nocontact` fits (see [fig4_regge_and_widths.png](file://figures/fig4_regge_and_widths.png)).

### Table 6: Radial Regge Trajectory ($n=2,3,4$) and Width Ratios — CMS Non-Unitary BW vs. Unitary `H3_nocontact` Poles

| Model | Slope $dM^2/dn$ [$\mathrm{GeV}^2$] | $\Delta M_{23}^2$ / $\Delta M_{34}^2$ [$\mathrm{GeV}^2$] | Nonlinearity $\Delta M_{34}^2 - \Delta M_{23}^2$ [$\mathrm{GeV}^2$] | Max $\lvert\Delta M\rvert$ from Line [MeV] | Extrap. $M_{n=1}$ / $M_{n=5}$ [MeV] | $\Gamma_{6900}/\Gamma_{6600}$ | $\Gamma_{7100}/\Gamma_{6900}$ | Exp. Ratio $\Gamma_{n+1}/\Gamma_n$ |
|---|---:|---|---:|---:|---|---:|---:|---:|
| **CMS BW (Table 1)** | $3.992$ | $3.414$ / $4.571$ | $+1.157$ | $28.1$ | $6268$ / $7433$ | $0.303$ | $0.541$ | $0.405$ *(CMS $0.37\pm 0.07$)* |
| **`2ch_H3_nocontact`** (250 boot) | $4.521$ ($4.62^{+0.23}_{-0.26}$) | $4.522$ / $4.521$ | **$-0.000$** ($-0.20^{+0.59}_{-0.58}$) | **$0.0$** ($10.5^{+12.2}_{-7.9}$) | $6164$ ($6143^{+63}_{-53}$) / $7488$ | $0.273$ ($0.284^{+0.054}_{-0.044}$) | $0.399$ ($0.396^{+0.117}_{-0.120}$) | **$0.330$** ($0.331^{+0.054}_{-0.046}$) |
| **`2ch_irho_H3`** | $4.492$ | $4.437$ / $4.546$ | $+0.110$ | $2.7$ | $6169$ / $7485$ | $0.271$ | $0.414$ | **$0.335$** |
| **`3ch_psi3770_H3`** (250 boot) | $3.939$ ($4.06^{+0.57}_{-0.79}$) | $2.980$ / $4.897$ | **$+1.917$** ($+1.54^{+1.85}_{-1.06}$) | $46.5$ ($37.1^{+45.2}_{-21.8}$) | $6292$ ($6262^{+173}_{-124}$) / $7439$ | $0.317$ ($0.325^{+0.151}_{-0.095}$) | $0.213$ ($0.208^{+0.103}_{-0.072}$) | **$0.260$** ($0.272^{+0.071}_{-0.068}$) |
| **`3ch_chic2_H3`** (250 boot) | $3.975$ ($4.00^{+0.33}_{-0.37}$) | $2.004$ / $5.946$ | **$+3.941$** ($+3.77^{+1.37}_{-1.30}$) | **$96.3$** ($92.1^{+34.1}_{-31.6}$) | $6263$ ($6261^{+69}_{-71}$) / $7424$ | $0.355$ ($0.321^{+0.143}_{-0.096}$) | $0.241$ ($0.261^{+0.085}_{-0.095}$) | **$0.293$** ($0.281^{+0.056}_{-0.047}$) |
| **`4ch_H3_nocontact`** | $3.913$ | $2.203$ / $5.623$ | **$+3.419$** | $83.4$ | $6283$ / $7424$ | $0.385$ | $0.186$ | **$0.268$** |

Conditional on the three-pole Chew–Mandelstam description (and `2ch_irho_H3`), monotonic exponential width narrowing survives across all four bases ($\Gamma_{n+1}/\Gamma_n \in [0.26, 0.34]$), whereas radial Regge linearity is sharp in `2ch` ($\max|\Delta M| = 0.0\;\mathrm{MeV}$) but develops $+3.77^{+1.37}_{-1.30}\;\mathrm{GeV}^2$ curvature ($2.9\sigma$) in `3ch_chic2` (and $+3.42\;\mathrm{GeV}^2$ in `4ch`) from coupled-channel threshold shifts of $X(6900)$.

---

## 7. Numerical Convergence, Multi-Start Audit & Scope Caveats

### Table 7: Multi-Start Global Optimization Convergence & Mass-Grid Quadrature Convergence

| Model | $k$ | Restarts | $D$ after 30 | Final $D$ | $\Delta D_{30\to\text{final}}$ | Hits ($\le D_{\min}+0.5$ / $+2.0$) | Valid Causal Restarts |
|---|---:|---:|---:|---:|---:|---|---|
| `2ch_H0_const` / `2ch_H0_lin` | 10 / 15 | 60 / 60 | 432.71 / 279.45 | 432.71 / 279.45 | $0.0000$ / $0.0000$ | 20 (29) / 7 (7) | 60 / 20 |
| `2ch_H2_contact` / `2ch_H2_lin` | 18 / 23 | 80 / 80 | 158.54 / 148.47 | **158.54 / 145.87** | $0.0000$ / $+2.5999$ | 1 (1) / 1 (3) | 80 / 50 |
| `2ch_H3_nocontact` / `2ch_H3_contact` | 19 / 22 | 60 / 60 | 162.07 / 147.29 | **158.15 / 146.76** | $+3.9254$ / $+0.5313$ | 1 (2) / 1 (5) | 60 / 60 |
| `3ch_psi3770_H0_const` / `H0_lin` | 14 / 23 | 60 / 60 | 229.33 / 204.44 | 229.33 / 204.44 | $0.0000$ / $0.0000$ | 4 (4) / 1 (1) | 60 / 24 |
| `3ch_psi3770_H1_contact` / `H2_contact` | 19 / 24 | 60 / 60 | 168.82 / 149.81 | **167.81 / 147.04** | $+1.0119$ / $+2.7692$ | 2 (4) / 3 (4) | 60 / 60 |
| `3ch_psi3770_H3_nocontact` / `H3_contact` | 23 / 29 | 60 / 60 | 149.32 / 140.34 | **149.32 / 140.34** | $0.0000$ / $0.0000$ | 2 (3) / 3 (4) | 60 / 60 |
| `3ch_chic2_H0_const` / `H0_lin` | 14 / 23 | 160 / 120 | 235.05 / 185.94 | **220.51 / 169.16** | $+14.5359$ / $+16.7802$ | 1 (1) / 1 (1) | 160 / 17 |
| `3ch_chic2_H1_contact` / `H2_contact` | 19 / 24 | 60 / 120 | 157.52 / 145.39 | **157.52 / 145.39** | $0.0000$ / $0.0000$ | 2 (2) / 1 (8) | 60 / 120 |
| `3ch_chic2_H3_nocontact` / `H3_contact` | 23 / 29 | 60 / 60 | 145.66 / 141.33 | **145.66 / 141.33** | $0.0000$ / $0.0000$ | 6 (6) / 2 (9) | 60 / 60 |
| `4ch_H0_const` / `4ch_H0_lin` | 19 / 33 | 160 / 120 | 172.40 / 157.27 | **170.89 / 157.27** | $+1.5058$ / $0.0000$ | 4 (12) / 2 (4) | 160 / 26 |
| `4ch_H1_contact` / `4ch_H3_nocontact` | 25 / 27 | 60 / 60 | 149.48 / 143.59 | **149.48 / 143.59** | $0.0000$ / $0.0000$ | 3 (5) / 2 (9) | 60 / 60 |

- **Mass-grid quadrature convergence (`grid_step` $= 10, 5, 2.5, 1.25\;\mathrm{MeV}$):**
  - `2ch_H3_nocontact`: $D = 158.14771 \to 158.14877 \to 158.15415 \to 158.15728$ ($|\Delta D_{5\to 1.25}| = 0.0085$).
  - `3ch_psi3770_H3_nocontact`: $D = 149.30174 \to 149.32052 \to 149.32229 \to 149.32667$ ($|\Delta D_{5\to 1.25}| = 0.0062$).
  - `4ch_H0_const`: $D = 171.10025 \to 170.89122 \to 170.91237 \to 170.91784$ ($|\Delta D_{5\to 1.25}| = 0.0266$).
- **Independent mathematical, adjoint-gradient, and topological pole non-existence certificates (`verify_certificates.py` $\to$ `nonexistence_certificates.json`, $287.3\;\mathrm{s}$):**
  - All $7$ mathematical self-tests in `unitary_kmatrix.py` pass, and exact Numba reverse-mode adjoint gradients match centered finite differences across $21$ model specs (all $4$ bases, $k_O\in\{-1,0,1\}$, CM/$-i\rho$, all background and smearing modes) to worst relative error $2.18\times 10^{-6}$.
  - Exact Cauchy argument-principle contour winding numbers prove zero poles (`winding = 0.000000`) for every pole non-existence entry across Tables 4B–4C: on `(---+)` and `(----)` in $[6.95, 7.50]\times[-0.80, -0.0005]\;\mathrm{GeV}$ for `4ch_H0_const`; on `(---)` in $[7.00, 7.45]\times[-0.50, -0.001]\;\mathrm{GeV}$ for `3ch_chic2_H0_const`; on `(-+)` and `(--)` in $[5.95, 7.50]\times[-0.55, -0.001]\;\mathrm{GeV}$ for `2ch_H0_const`; on `(--+)` ($[6.70, 7.00]\;\mathrm{GeV}$) and `(---)` ($[6.70, 7.45]\;\mathrm{GeV}$) for `3ch_psi3770_H0_const`; on `(--+)` and `(---)` in $[6.70, 7.00]\;\mathrm{GeV}$ for `3ch_psi3770_H1_contact` (with exact winding $+1.000000$ in $[7.00, 7.45]\;\mathrm{GeV}$ for the $7103.4\;\mathrm{MeV}$ pole); on `(--)` in $[7.00, 7.45]\;\mathrm{GeV}$ for `2ch_H1_nocontact`, `2ch_H2_nocontact`, and `2ch_H1_contact`; and on `(-+)` / `(-++)` in $[6.30, 6.75]\times[-0.55, -0.001]\;\mathrm{GeV}$ for `2ch_nofd_H3` and `3ch_psi3770_nofd_H3` (confirming both lack an $X(6600)$ pole).
  - For the exact submitted `3ch_psi3770_nofd_H4` ($D = 149.3154$), real-axis bisection over $[4.5, 6.194]\;\mathrm{GeV}$ and Cauchy winding numbers confirm zero poles on the physical `(+++)` sheet (`LHP`/`UHP` winding $= 0.000000$) and zero near-threshold poles on the adjacent `(-++)` sheet in $[5.95, 6.25]\times[-0.50, 0.0]\;\mathrm{GeV}$ (`winding` $= 0.000000$; the only subthreshold `(-++)` poles sit far below threshold at $5918.8\;\mathrm{MeV}$ and $5686.6\;\mathrm{MeV}$, $\Gamma = 876.9\;\mathrm{MeV}$, i.e., $275\text{–}507\;\mathrm{MeV}$ below $2m_{J/\psi}$).

### Explicit Scope Boundaries & Caveats
1. **Restricted exotic family:** Results apply strictly to the $J^{PC}=2^{++}$ all-charm $T_{cc\bar c\bar c}$ candidates in CMS's $315\;\mathrm{fb}^{-1}$ $J/\psi J/\psi + J/\psi\psi(2S)$ spectra (`2602.02252`); pentaquarks ($P_c$), hidden-charm $Z_c$/$X(3872)$, and doubly charmed $T_{cc}^+$ are outside scope.
2. **Binned $[6.175, 9.0]\;\mathrm{GeV}$ window vs. CMS unbinned $[6.194, 15.0]\;\mathrm{GeV}$ fit:** Our fits use exact vector-extracted binned counts below $9.0\;\mathrm{GeV}$ with CMS's post-fit background templates and bounded slope adjustments $|\delta\lambda_{1,2}| \le 0.30\;\mathrm{GeV}^{-1}$.
3. **Unobserved coupled channels, contact/bare-pole degeneracy & single partial wave:** Channels 3 and 4 ($J/\psi\psi(3770)$, $\chi_{c2}\chi_{c2}$, $J/\psi\psi(3S)$) lack direct exclusive CMS spectra, which underlies both the `4ch_H0_const` vs `4ch_H3_nocontact` BIC/AIC tension, the trade-off between contact terms and bare poles for $X(6600)$/$X(6900)$, and the $[6772, 6858]\;\mathrm{MeV}$ channel-basis spread for $X(6900)$ in `H3_nocontact`. Light open-charm absorption ($D^{(*)}\bar D^{(*)}$) and non-$2^{++}$ coherent partial waves are omitted.

---

## 8. Primary References

1. **CMS Collaboration** (`CMS-BPH-24-003`), *"Observation of a family of all-charm tetraquarks"*, `arXiv:2602.02252v1` (2 Feb 2026).
2. **CMS Collaboration** (`CMS-BPH-24-002`), *"Determination of the spin and parity of all-charm tetraquarks"*, Nature **648**, 58–63 (2025), `arXiv:2506.07944v2`.
3. **E. S. Swanson**, *"When hadrons collide: di-$J/\psi$ structure in the final state"*, `arXiv:2610.15248v1` (11 Oct 2026).
4. **S.-Q. Kuang, Q. Zhou, D. Guo, Q.-H. Yang, and L.-Y. Dai**, *"Study of $X(6900)$ with unitarized coupled channel scattering amplitudes"*, Eur. Phys. J. C **83**, 383 (2023), `arXiv:2302.03968v2`.
5. **R. F. Lebed, T. Skwarnicki** *et al.* (Snowmass 2021 RF07), *"Summary of Topical Group on Hadron Spectroscopy (RF07)"*, `arXiv:2207.14594v2`.
6. **Z.-B. Liang, J.-J. Liu, M.-Y. Chen, X.-H. Zhong, and Q. Zhao**, *"Hidden charm pentaquarks and the nature of $P_c$ states observed at LHCb"*, `arXiv:2609.19749v2`.
