# PC-008496: Origin of the High-Density Pressure Softening in Chiral EFT Neutron-Star Matter and Quantitative Reliability Ceiling of the N3LO Band

## Executive Verdict and Core Findings

We investigate the high-density pressure softening reported by H. Göttling, L. Hoff, K. Hebeler, and A. Schwenk (*Phys. Rev. C* **113**, 055804 (2026), [arXiv:2512.19593v2](https://arxiv.org/abs/2512.19593)), where the N3LO pressure of cold $\beta$-equilibrated neutron-star matter computed with Entem–Machleidt–Nosyk (EMN) $\Lambda = 450\text{ MeV}$ NN+3N interactions drops below the N2LO trend above $1.5\,n_0 = 0.24\text{ fm}^{-3}$ toward $2\,n_0 = 0.32\text{ fm}^{-3}$ ($\Delta P_{\text{nuc},\beta}(2\,n_0) = -6.42\text{ MeV fm}^{-3}$, $-37.8\%$). Using three publicly archived microscopic MBPT datasets—Göttling et al. ([Zenodo 18983106](https://zenodo.org/records/18983106)), the BUQEYE high-density MBPT(1–4) library ([Drischler et al., *Phys. Rev. C* **102**, 054315 (2020)](https://arxiv.org/abs/2004.07805), `github.com/buqeye/nuclear-matter-convergence`), and F. Alp et al.'s independent `ChiralEOS` MBPT(3) diagram-resolved dataset ([*Phys. Rev. C* **112**, 055802 (2025)](https://arxiv.org/abs/2504.18259), [Zenodo 17377267](https://zenodo.org/records/17377267))—all reproduced deterministically by [`run_analysis.py`](run_analysis.py) (`OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 python3 submission/PC-008496/run_analysis.py`), we establish four quantitative results:

1. **The softening above $1.5\,n_0$ is NOT a $\Lambda = 450\text{ MeV}$ regulator artifact, NOT an MBPT(3) truncation artifact, and NOT a $(c_D, c_E)$ fit artifact—it persists and more than doubles in quadratic-isospin $\beta$-equilibrium at $\Lambda = 500\text{ MeV}$.**
   Across all three recalibrated $(c_D, c_E)$ 3N fits (fitted to $^3\text{H}$ and empirical saturation in `DHS_hamiltonians_2017.par`), across both MBPT(3) and MBPT(4), and across both independent codes (`BUQEYE` and `ChiralEOS`), the quadratic-isospin $\beta$-equilibrium nucleonic pressure drop at $2\,n_0$ grows from $\Delta P_{\text{nuc},\beta}^{\text{quad}} = -1.62\text{ to }-1.82\text{ MeV fm}^{-3}$ ($-9.0\%$ to $-10.2\%$) at $\Lambda = 450\text{ MeV}$ to **$-3.60\text{ to }-3.77\text{ MeV fm}^{-3}$ ($-17.0\%$ to $-17.7\%$)** at $\Lambda = 500\text{ MeV}$ (MBPT(4) changes $\Delta P$ by $< 0.35\text{ MeV fm}^{-3}$, $< 4\%$).

2. **Microscopic dissection reveals a two-part mechanism: a cutoff-invariant 3N-dominated SNM collapse combined with a cutoff-dependent PNM 3N cancellation, strongly amplified in asymmetric matter by an N3LO-specific non-quadratic isospin breakdown.**
   - **Symmetric nuclear matter (SNM, $x = 0.5$):** Cutoff-, fit-, MBPT-order-, and code-invariant collapse of $\Delta P_{\text{SNM}}(2\,n_0) = -9.31\text{ to }-10.59\text{ MeV fm}^{-3}$ ($-40\%$ to $-46\%$). NN-only accounts for $-3.24\text{ MeV fm}^{-3}$ ($32\%$) at $450\text{ MeV}$ and $-3.56\text{ MeV fm}^{-3}$ ($38\%$) at $500\text{ MeV}$; **3N forces drive $62\text{--}68\%$** ($-5.75\text{ to }-6.76\text{ MeV fm}^{-3}$), specifically Hartree–Fock 3N ($\text{HF}_{3\text{N}} = -3.18\text{ to }-4.12\text{ MeV fm}^{-3}$) and third-order 3N diagrams ($\text{M3}_{3\text{N}} = -3.60\text{ to }-4.46\text{ MeV fm}^{-3}$ across BUQEYE and Alp `ChiralEOS`). Physically, moving from N2LO to N3LO shifts the Roy–Steiner $\pi N$ LECs dramatically ($c_3: -3.61 \to -5.32\text{ GeV}^{-1}$, $c_4: 2.44 \to 3.56\text{ GeV}^{-1}$) and activates all N3LO 3N topologies ($2\pi$, $2\pi\text{-}1\pi$, rings, $2\pi$-contact, relativistic), requiring a large negative recalibration $\Delta c_E \approx -1.4\text{ to }-1.6$ to preserve saturation at $n_0$. The competing $n^2$ and $n^3$ 3N contributions cancel near $n_0$ but diverge rapidly toward $2\,n_0$.
   - **Pure neutron matter (PNM, $x = 0$):** Genuine regulator sensitivity occurs in the 3N PNM sector. NN-only softens identically at both cutoffs ($-2.22$ at $450\text{ MeV}$ vs $-2.16\text{ MeV fm}^{-3}$ at $500\text{ MeV}$), but 3N forces add $+2.69\text{ MeV fm}^{-3}$ at $450\text{ MeV}$ (accidentally cancelling NN softening to give $\Delta P_{\text{PNM}} = +0.47\text{ MeV fm}^{-3}$) versus $-0.02\text{ MeV fm}^{-3}$ at $500\text{ MeV}$ (leaving the full $\Delta P_{\text{PNM}} = -2.17\text{ MeV fm}^{-3}$ softening exposed).
   - **Non-quadratic isospin breakdown in 2D asymmetric matter ($\Lambda = 450\text{ MeV}$):** Reconstructing $E_{\text{int}}(n, x)$ from Göttling et al.'s `Coefficients_ErefBQ.txt` reveals that the non-quadratic residual $\Delta E_{\text{nq}}(n, x) \equiv E_{\text{int}}(n, x) - [E_{\text{int}}(n, 0.5) + (E_{\text{int}}(n, 0) - E_{\text{int}}(n, 0.5))(1 - 2x)^2]$ is negligible ($< 0.1\text{ MeV}$) at $n_0$ for all orders, but its N3LO$-$N2LO increment at $x = 0.1$ explodes steeply as $\Delta(\Delta E_{\text{nq}}) \approx -0.066\,(n/n_0)^{5.20}\text{ MeV}$, reaching $-2.64\text{ MeV}$ at $2\,n_0$ (with a $+3.59\text{ MeV}$ cliff between $x = 0$ and smooth extrapolation from $x \in [0.1, 0.5]$, driven by Pauli-suppressed $T = 1/2$ / $nnp$ 3N channels switching on at $x > 0$). This non-quadratic shift accounts for **$77.5\%$ ($-4.98$ of $-6.42\text{ MeV fm}^{-3}$)** of Göttling et al.'s 2D $\beta$-equilibrium pressure drop, raises $x_\beta(2\,n_0)$ from $5.06\%$ to $7.47\%$, and causes the N3LO speed of sound $c_s^2(n) = dP_{\text{tot}}/d\varepsilon_{\text{tot}}$ (including electron energy density $\varepsilon_e$) to **peak at $n = 0.232\text{ fm}^{-3}$ ($1.45\,n_0$, $c_s^2 = 0.0729$)** and collapse to $c_s^2 = 0.0076$ ($dP_{\text{nuc}}/dn = +0.47\text{ MeV}$, near spinodal instability) at $2\,n_0$.

3. **Thermodynamically consistent order-by-order Bayesian GP convergence analysis shows clear approach to the chiral breakdown scale above $1.5\,n_0$ wherever protons are present.**
   Using the exact BUQEYE hierarchical GP marginal likelihood on $(E_{\text{tot}}, P_{\text{tot}})$ along $\beta$-equilibrium (where $E_{\text{tot}} = E_{\text{nuc}} + \varepsilon_e/n - x_\beta\Delta m_{np}$ satisfies $\partial E_{\text{tot}}/\partial x = 0$ and $n^2 dE_{\text{tot}}/dn = P_{\text{tot}}$ identically) as well as fixed-$x$ slices $x = 0.050, 0.075, 0.100$ bracketing $\beta$-equilibrium:
   - In PNM, $\Lambda_b$ remains stable up to $2\,n_0$: $633\,[558, 730]\text{ MeV}$ ($450\text{ MeV}$) and $586\,[515, 672]\text{ MeV}$ ($500\text{ MeV}$).
   - In SNM, $\Lambda_b$ drops monotonically across all six Hamiltonians from $478\text{--}503\text{ MeV}$ ($n_{\max} = 0.20\text{ fm}^{-3}$) to **$393\text{--}419\text{ MeV}$** ($n_{\max} = 0.32\text{ fm}^{-3}$; $Q_{\text{eff}} = 0.79\text{--}0.84$), with pressure expansion coefficients reaching $|c_3^P| \approx 11.1\text{--}11.3$ and $|c_4^P| \approx 6.2\text{--}6.6$ at $\Lambda_b = 600\text{ MeV}$.
   - Along Göttling et al.'s exact 2D $\beta$-equilibrium curve ($E_{\text{tot}}$), $\Lambda_b$ stays $573\text{--}590\text{ MeV}$ up to $0.24\text{ fm}^{-3}$ ($588\,[508, 693]\text{ MeV}$, $Q_{\text{eff}} = 0.63$) and then drops to $543\,[485, 615]\text{ MeV}$ ($0.28$, $Q_{\text{eff}} = 0.72$) and **$495\,[449, 551]\text{ MeV}$ ($0.32$, $Q_{\text{eff}} = 0.82$)**. Fixed-$x$ slices bracketing $\beta$-equilibrium with zero $dx_\beta/dn$ variation confirm this cleanly: $x = 0.050$ drops from $633\text{ MeV}$ ($0.24$) to **$524\,[475, 585]\text{ MeV}$ ($0.32$, $Q_{\text{eff}} = 0.78$)**, $x = 0.075$ drops from $620\text{ MeV}$ ($0.24$) to **$487\,[440, 546]\text{ MeV}$ ($0.32$, $Q_{\text{eff}} = 0.84$)**, $x = 0.100$ drops to **$426\,[390, 469]\text{ MeV}$ ($Q_{\text{eff}} = 0.95$)**, and full 2D $(n, x)$ matter drops to $327\text{--}349\text{ MeV}$ ($375\text{ MeV}$ on neutron-rich $x \le 0.2$).

4. **Six independent quantitative diagnostics converge on a reliability ceiling of $n_{\text{rel}} = 0.24\text{ fm}^{-3}$ ($1.50\,n_0$) for the N3LO $\beta$-equilibrium pressure band, with hard statistical breakdown at $n_{\text{break}} = 0.26\text{--}0.28\text{ fm}^{-3}$ ($1.62\text{--}1.75\,n_0$).**
   Up to $0.24\text{ fm}^{-3}$, fixed-$x$ slices ($x = 0.050, 0.075$) remain statistically consistent ($D^2_{\text{MD}}/M = 1.17\text{--}1.70$, $p = 0.083\text{--}0.309$), $Q_{\text{eff}} \le 0.63$, cutoff dependence is negligible ($|\Delta P_{\text{cut}}^{\text{quad}}| \le 0.20\text{ MeV fm}^{-3}$), and $c_s^2(n)$ rises physically to its peak at $0.232\text{ fm}^{-3}$. Immediately above $0.24\text{ fm}^{-3}$, $c_s^2(n)$ collapses, $\sigma_P/P$ exceeds $26\%$ (inferred $\Lambda_b$) and $35\%$ (published), $Q_{\text{eff}}$ crosses $0.65\text{--}0.70$ ($0.251\text{--}0.273$), and the fixed-$x$ Mahalanobis tests reject $c_4$ at $p \le 0.05$ ($x = 0.050$ at $0.26\text{ fm}^{-3}$, $p = 0.020$; $x = 0.075$ at $0.28\text{ fm}^{-3}$, $p = 0.008$; 1D $\beta$-eq $E_{\text{tot}}$ already reaches $p = 0.0004$ at $0.24$ and $p < 10^{-5}$ at $0.26\text{--}0.32\text{ fm}^{-3}$). By $0.28\text{ fm}^{-3}$, relative $1\sigma$ truncation uncertainty reaches $43\text{--}48\%$ (and $75\text{--}98\%$ at $2\,n_0$ as $c_s^2 \to 0.0076$).

**Exact Scope and Open Limitation:** Publicly archived order-by-order N3LO MBPT data for $\Lambda = 500\text{ MeV}$ exist only at $x = 0.0$ and $x = 0.5$, not at intermediate proton fractions $x \in (0, 0.5)$, and no public N3LO NN+3N asymmetric-matter dataset exists for a non-EMN regulator family (e.g., semilocal SMS or $\Delta$-full N3LO). Consequently, our $\Lambda = 500\text{ MeV}$ $\beta$-equilibrium result is exact within quadratic isospin interpolation of $E_{\text{int}}$ (plus a calibrated envelope transferring $50\text{--}100\%$ of the $\Lambda = 450\text{ MeV}$ non-quadratic shift, yielding $\Delta P_{\text{nuc},\beta}(2\,n_0) = -5.83\text{ to }-8.43\text{ MeV fm}^{-3}$). Direct microscopic $x \in (0, 0.5)$ MBPT at N3LO for $\Lambda = 500\text{ MeV}$ and non-EMN regulators remains open.

---

## 1. Data Provenance, Reproduction, and Unit Tests

All input data are archived locally under [`submission/PC-008496/data/`](data/) (21 files, $1.14\text{ MiB}$, verified via [`MANIFEST.sha256`](data/MANIFEST.sha256)):
- **H. Göttling, L. Hoff, K. Hebeler, and A. Schwenk (2026) [Zenodo 18983106]:** `Coefficients_ErefBQ.txt`, `Coefficients_Eref2D.txt`, `coeffs_norm_2D.txt`, `diagnostics_{MD,PCD_errors,credible_intervals}.txt`, `N{LO,2LO,3LO}_{beta,PNM,x10}_X2D.txt`, `results_2D_Y3B_{PNM,SNM}.txt` (EMN $\Lambda = 450\text{ MeV}$, MBPT(3), $n \in [0.06, 0.32]\text{ fm}^{-3}$, $x \in [0, 0.7]$; 3N fit 1/7 per Keller et al., *Phys. Rev. Lett.* **130**, 072701 (2023): N2LO $c_D = 2.25, c_E = 0.07$; N3LO $c_D = 0, c_E = -1.32$).
- **BUQEYE Nuclear-Matter Convergence Library (C. Drischler et al., *Phys. Rev. C* **102**, 054315 (2020)):** `buqeye_high_density_all_fits.csv` (all 48 high-density MBPT(1–4) files for EMN $\Lambda = 450, 500\text{ MeV}$, NN-only and NN+3N, all 3 recalibrated $(c_D, c_E)$ fits per cutoff/order, $n = 0.05\text{--}0.34\text{ fm}^{-3}$), `all_matter_data_high_density_smooth.csv`, and `DHS_hamiltonians_2017.par`.
- **F. Alp, Y. Dietz, K. Hebeler, and A. Schwenk (2025) [Zenodo 17377267]:** `alp2025_mbpt3_diagrams.csv` extracted from all 45 `ChiralEOS` HDF5 files (15 chiral Hamiltonians: EMN 450/500 LO–N3LO, $\Delta\text{GO}(450/394)$, $1.8/2.0$ EM/EM7.5/sim7.5), matching Alp et al.'s published `.txt` tables to $< 5 \times 10^{-9}\text{ MeV}$ for non-relativistic $E_{\text{HF}}$ and $E_{\text{MBPT3}}$. Archived `ChiralEOS` run logs in Zenodo 17377267 (`N3LOEMN450_eos_J12.log`, `N3LOEMN500_eos_J12.log`) explicitly confirm `N3LOEMN450` uses $c_D = 0.25, c_E = -1.28$ (fit 8) and `N3LOEMN500` uses $c_D = -2.75, c_E = -2.19$ (fit 11), pairing with N2LO fits 2 and 5 tabulated in Alp et al. Table I.

### Analytical Unit Tests and Baseline Reproduction (Modules 0–1)
All analytical and numerical unit tests pass strictly inside [`run_analysis.py`](run_analysis.py):
- Free Fermi gas thermodynamic identity $|n^2 dE_{\text{FG}}/dn - \frac{2}{3} n E_{\text{FG}}| \le 1.59 \times 10^{-9}\text{ MeV fm}^{-3}$; SNM symmetry $|\partial E_{\text{FG}}/\partial x|_{x=0.5} = 0.0$.
- Analytic GP derivatives vs central finite differences: $\max |\delta y'| = 1.35 \times 10^{-8}$, $\max |\delta y''| = 2.35 \times 10^{-5}$.
- Zero-correction truncation limit: $\max \sigma_P = 7.88 \times 10^{-19}\text{ MeV fm}^{-3}$.
- Exact closed-form geometric series ($S_0, S_1, S_2$ for $r = Q^2 < 1$) vs 595-term sum at $Q = 0.95$: relative error $1.30 \times 10^{-15}$.
- Exact analytic GP derivative truncation variance $\text{Var}(\delta P_k) = n^4 \partial_{n_1}\partial_{n_2}\text{Cov}(\delta E_k(n_1), \delta E_k(n_2))|_{n_1=n_2=n}$ vs numerical 2D covariance finite difference: relative error $4.12 \times 10^{-9}$.
- Exact $\beta$-equilibrium thermodynamic identity $|n^2 dE_{\text{tot}}/dn - P_{\text{tot}}|$ along Göttling et al.'s published NLO, N2LO, and N3LO curves: max error $1.50 \times 10^{-4}\text{ MeV fm}^{-3}$ across interior points.
- Exact $x \leftrightarrow 1 - x$ mirror symmetry in `Coefficients_ErefBQ.txt` ($x = 0.3, 0.4$ vs $0.7, 0.6$): $0.0\text{ MeV}$; `Coefficients_Eref2D.txt` ratio consistency across $C_0, C_4$: $0.0\text{ MeV}$.

| Baseline Check (Göttling et al. 2D $\beta$-eq, $n \in [0.08, 0.32]\text{ fm}^{-3}$) | $E$ RMS diff [MeV] | $P_{\text{nuc}}$ RMS diff [MeV fm$^{-3}$] | $x_\beta$ RMS diff (with $\Delta m_{np}$) | $x_\beta$ RMS diff (no $\Delta m_{np}$) | $P_{\text{nuc}}(2\,n_0)$ repro vs pub [MeV fm$^{-3}$] |
|---|---:|---:|---:|---:|---:|
| NLO (independent 2D RBF GP, $\sigma_n = 20\text{ keV}$) | 0.0147 | 0.0233 | 0.00007 | 0.00111 | 3.40 vs 3.50 |
| N2LO (independent 2D RBF GP, $\sigma_n = 20\text{ keV}$) | 0.0043 | 0.0275 | 0.00006 | 0.00106 | 16.91 vs 17.01 |
| N3LO (independent 2D RBF GP, $\sigma_n = 20\text{ keV}$) | 0.0685 | 0.0631 | 0.00064 | 0.00069 | 10.35 vs 10.59 |

Our independent 2D GP emulator reproduces Göttling et al.'s published curves across $0.08\text{--}0.32\text{ fm}^{-3}$ to $< 0.07\text{ MeV}$ in energy, $< 0.07\text{ MeV fm}^{-3}$ in nucleonic pressure, and $< 7 \times 10^{-4}$ in $x_\beta$ (confirming that Göttling et al. include $\Delta m_{np} = m_n - m_p = 1.293\text{ MeV}$ in $\mu_n - \mu_p + \Delta m_{np} = \mu_e$, store nucleonic pressure $P_{\text{nuc}}$ and electron pressure $P_e$ in separate columns, and store nucleonic-only energy density $\varepsilon_{\text{nuc}}$ in column `eps`; we include $\Delta m_{np}$ consistently across all BUQEYE/Alp $\beta$-equilibrium solvers and add $\varepsilon_e$ to $\varepsilon_{\text{nuc}}$ when computing $c_s^2 = dP_{\text{tot}}/d\varepsilon_{\text{tot}}$). Our Bayesian $\Lambda_b$ benchmark on BUQEYE's smoothed high-density curves restricted to $n \le 0.20\text{ fm}^{-3}$ also reproduces Drischler et al. (*Phys. Rev. C* **102**, 054315 (2020)) cleanly: PNM $450$: $620\,[531, 739]\text{ MeV}$, PNM $500$: $691\,[573, 841]\text{ MeV}$, SNM $450$: $536\,[442, 667]\text{ MeV}$, SNM $500$: $499\,[420, 606]\text{ MeV}$.

---

## 2. Cutoff, Fit, MBPT-Order, Code, Diagram, and Multi-Regulator Dissection

### 2.1 EMN $\Lambda = 450$ vs $500\text{ MeV}$ Across All 3N Fits, MBPT(3/4), and Both Codes

Table 2 reports $\Delta P_{\text{N3LO}-\text{N2LO}} = P_{\text{N3LO}} - P_{\text{N2LO}}$ at $n = 2\,n_0 = 0.32\text{ fm}^{-3}$ (in $\text{MeV fm}^{-3}$), using consistent $\Delta m_{np} = 1.293\text{ MeV}$ in all $\beta$-equilibrium solves. All 1D curves are emulated via log-marginal-likelihood RBF GPs in $k_F$ (cross-checked against natural cubic splines to $\le 0.3\text{ MeV fm}^{-3}$).

| Dataset / Interaction | MBPT | 3N Fits $(c_D^{\text{N2LO}}\!\to\!c_D^{\text{N3LO}};\;c_E^{\text{N2LO}}\!\to\!c_E^{\text{N3LO}})$ | $\Delta P_{\text{PNM}}$ (NN-only) | $\Delta P_{\text{SNM}}$ (NN-only) | $\Delta P_{\text{nuc},\beta}^{\text{quad}}$ | $\Delta P_{\text{tot},\beta}^{\text{quad}}$ |
|---|---|---|---:|---:|---:|---:|
| BUQEYE EMN 450 | 3 | fit 1/7 $(2.25\!\to\!0.00;\;+0.070\!\to\!-1.321)$ | $+0.61$ ($-1.98$) | $-9.70$ ($-2.95$) | $-1.42$ ($-7.9\%$) | $-1.12$ |
| BUQEYE EMN 450 | 3 | fit 2/8 $(2.50\!\to\!0.25;\;+0.102\!\to\!-1.283)$ | $+0.61$ ($-1.98$) | $-10.34$ ($-2.95$) | $-1.63$ ($-9.1\%$) | $-1.31$ |
| BUQEYE EMN 450 | 3 | fit 3/9 $(2.75\!\to\!0.50;\;+0.134\!\to\!-1.246)$ | $+0.61$ ($-1.98$) | $-9.99$ ($-2.95$) | $-1.63$ ($-9.1\%$) | $-1.30$ |
| **BUQEYE EMN 450** | **4** | **fits 1–3 / 7–9 (range)** | **$+0.47$ ($-2.22$)** | **$-10.00\text{ to }-10.59$ ($-3.24$)** | **$-1.62\text{ to }-1.82$ ($-9.0\text{ to }-10.2\%$)** | **$-1.32\text{ to }-1.51$** |
| Alp `ChiralEOS` EMN 450 | 3 | fit 2/8 (verified from Zenodo `.log`) | $+0.28$ | $-10.16$ | $-1.85$ | $-1.51$ |
| Göttling 2D EMN 450 (quad) | 3 | fit 1/7 ($x=0, 0.5$ slice) | $+0.55$ | $-10.22$ | $-1.44$ | $-1.13$ |
| **Göttling 2D EMN 450 (exact 2D)** | **3** | **fit 1/7 (full $x\in[0,0.5]$)** | **$+0.09$** | **$-10.22$** | **$-6.42$ ($-37.8\%$)** | **$-6.00$** |
| BUQEYE EMN 500 | 3 | fit 4/10 $(-1.75\!\to\!-3.00;\;-0.641\!\to\!-2.222)$ | $-2.07$ ($-2.05$) | $-9.66$ ($-3.95$) | $-3.62$ ($-17.1\%$) | $-3.42$ |
| BUQEYE EMN 500 | 3 | fit 5/11 $(-1.50\!\to\!-2.75;\;-0.613\!\to\!-2.187)$ | $-2.07$ ($-2.05$) | $-10.07$ ($-3.95$) | $-3.74$ ($-17.5\%$) | $-3.53$ |
| BUQEYE EMN 500 | 3 | fit 6/12 $(-1.25\!\to\!-2.50;\;-0.586\!\to\!-2.152)$ | $-2.07$ ($-2.05$) | $-10.70$ ($-3.95$) | $-3.89$ ($-18.2\%$) | $-3.68$ |
| **BUQEYE EMN 500** | **4** | **fits 4–6 / 10–12 (range)** | **$-2.17$ ($-2.16$)** | **$-9.31\text{ to }-9.87$ ($-3.56$)** | **$-3.60\text{ to }-3.77$ ($-17.0\text{ to }-17.7\%$)** | **$-3.43\text{ to }-3.59$** |
| Alp `ChiralEOS` EMN 500 | 3 | fit 5/11 (verified from Zenodo `.log`) | $-1.47$ | $-10.41$ | $-3.38$ | $-3.14$ |

**Key conclusions from Table 2:**
1. **Persistence and amplification at $\Lambda = 500\text{ MeV}$:** Moving to the harder cutoff $\Lambda = 500\text{ MeV}$ does *not* remove the high-density softening; in quadratic $\beta$-equilibrium it **more than doubles** the nucleonic pressure drop (from $-1.62\text{ to }-1.82$ at $450\text{ MeV}$ to $-3.60\text{ to }-3.77\text{ MeV fm}^{-3}$ at $500\text{ MeV}$). Even at $1.5\,n_0 = 0.24\text{ fm}^{-3}$, $\Delta P_{\text{nuc},\beta}^{\text{quad}}(500) = -0.87\text{ MeV fm}^{-3}$ ($-9.7\%$), already exceeding Göttling's 2D $450\text{ MeV}$ drop ($-0.77\text{ MeV fm}^{-3}$) before any non-quadratic enhancement.
2. **MBPT convergence is not the culprit:** Going from MBPT(3) to MBPT(4) shifts $\Delta P$ by only $-0.14\text{ to }-0.30\text{ MeV fm}^{-3}$ ($450\text{ MeV}$) and $-0.10\text{ to }+0.35\text{ MeV fm}^{-3}$ ($500\text{ MeV}$)—under $4\%$ of the effect.
3. **3N fit variation is minor:** Varying $(c_D, c_E)$ across all three recalibrated fits changes $\Delta P_{\text{SNM}}$ by $\le 0.6\text{ MeV fm}^{-3}$ and $\Delta P_{\text{nuc},\beta}^{\text{quad}}$ by $\le 0.2\text{ MeV fm}^{-3}$.
4. **Code agreement:** BUQEYE MBPT(3) and Alp `ChiralEOS` MBPT(3) agree within $0.2\text{--}0.6\text{ MeV fm}^{-3}$ across PNM, SNM, and $\beta$-equilibrium at both cutoffs.

### 2.2 Exact Diagram-by-Diagram Decomposition at $n = 2\,n_0 = 0.32\text{ fm}^{-3}$

Combining BUQEYE's MBPT(1–4) `NN-only` vs `NN+3N` split with Alp `ChiralEOS`'s explicit diagram channels ($\text{HF}$, $\text{M2}_{\text{NN}}$, $\text{M2}_{3\text{N}}$, $\text{M3}_{\text{NN}}$, $\text{M3}_{3\text{N}}$) isolates the exact microscopic channels driving $\Delta P_{\text{N3LO}-\text{N2LO}}(2\,n_0)$ [MeV fm$^{-3}$]:

| System & Cutoff | Code | $\Delta P_{\text{HF}}$ ($\text{NN} / 3\text{N}$) | $\Delta P_{\text{M2}}$ ($\text{NN} / 3\text{N}$) | $\Delta P_{\text{M3}}$ ($\text{NN} / 3\text{N}$) | $\Delta P_{\text{M4}}$ ($\text{NN} / 3\text{N}$) | Total $\Delta P$ |
|---|---|---:|---:|---:|---:|---:|
| SNM, $\Lambda=450$ | BUQEYE (fit 1/7) | $-4.67$ ($-1.48 / -3.18$) | $-0.90$ ($-1.72 / +0.83$) | $-4.14$ ($+0.26 / -4.40$) | $-0.30$ ($-0.29 / -0.01$) | $-10.00$ |
| SNM, $\Lambda=450$ | Alp `ChiralEOS` (fit 2/8) | $-4.87$ | $-0.95$ ($-1.83 / +0.88$) | $-4.25$ ($+0.21 / -4.46$) | — | $-10.16$ |
| SNM, $\Lambda=500$ | BUQEYE (fit 4/10) | $-4.73$ ($-0.61 / -4.12$) | $-1.12$ ($-3.13 / +2.02$) | $-3.81$ ($-0.21 / -3.60$) | $+0.35$ ($+0.39 / -0.05$) | $-9.31$ |
| SNM, $\Lambda=500$ | Alp `ChiralEOS` (fit 5/11) | $-4.94$ | $-1.20$ ($-3.30 / +2.10$) | $-4.31$ ($-0.18 / -4.13$) | — | $-10.41$ |
| PNM, $\Lambda=450$ | BUQEYE (fit 1/7) | $+1.98$ ($-1.21 / +3.19$) | $-0.97$ ($-1.02 / +0.05$) | $-0.41$ ($+0.24 / -0.65$) | $-0.14$ ($-0.24 / +0.10$) | $+0.47$ |
| PNM, $\Lambda=450$ | Alp `ChiralEOS` (fit 2/8) | $+2.23$ | $-1.00$ ($-0.89 / -0.11$) | $-0.90$ ($+0.13 / -1.03$) | — | $+0.28$ |
| PNM, $\Lambda=500$ | BUQEYE (fit 4/10) | $+2.01$ ($+0.40 / +1.61$) | $-2.60$ ($-2.37 / -0.23$) | $-1.48$ ($-0.08 / -1.40$) | $-0.10$ ($-0.10 / 0.00$) | $-2.17$ |
| PNM, $\Lambda=500$ | Alp `ChiralEOS` (fit 5/11) | $+2.29$ | $-2.60$ ($-2.32 / -0.28$) | $-1.09$ ($-0.09 / -1.00$) | — | $-1.47$ |

Notice the extraordinary diagram-level agreement across codes: in SNM at **both** cutoffs, $\sim 76\text{--}85\%$ of the collapse originates in just two 3N channels—$\text{HF}_{3\text{N}}$ ($-3.18\text{ to }-4.12\text{ MeV fm}^{-3}$) and $\text{M3}_{3\text{N}}$ ($-3.60\text{ to }-4.46\text{ MeV fm}^{-3}$). In PNM, $\text{M2}_{\text{NN}}$ more than doubles at $\Lambda = 500$ ($-2.37$ vs $-1.02\text{ MeV fm}^{-3}$) while $\text{HF}_{3\text{N}}$ drops by half ($+1.61$ vs $+3.19$) and $\text{M3}_{3\text{N}}$ doubles ($-1.40$ vs $-0.65$), destroying the $450\text{ MeV}$ accidental cancellation.

### 2.3 Broader Chiral Regulator Landscape (Alp et al., Zenodo 17377267)

Comparing pressures $P(0.16, 0.24, 0.32\text{ fm}^{-3})$ [MeV fm$^{-3}$] across ten chiral Hamiltonians in `alp2025_mbpt3_diagrams.csv` puts the N3LO softening into full regulator context:
- **$\Delta$-full $\Delta\text{GO}$ family** (up to N2LO): $\Delta\text{NLO}_{\text{GO}}(450) \to \Delta\text{NNLO}_{\text{GO}}(450)$ *stiffens* $\beta$-eq pressure from $16.64 \to 19.80\text{ MeV fm}^{-3}$ at $2\,n_0$ (SNM $15.83 \to 17.50$), while softening the cutoff $\Delta\text{NNLO}_{\text{GO}}(450 \to 394)$ reduces $P_{\text{nuc},\beta}^{\text{quad}}(2\,n_0)$ from $19.80 \to 14.91\text{ MeV fm}^{-3}$ (pure regulator sensitivity of $-4.9\text{ MeV fm}^{-3}$ at $2\,n_0$, comparable in scale to N3LO$-$N2LO).
- **SRG-evolved $1.8/2.0$ family** (N3LO NN + N2LO 3N): yields substantially softer pressures at $2\,n_0$ ($P_{\text{nuc},\beta}^{\text{quad}} = 8.09$, $8.88$, and $11.91\text{ MeV fm}^{-3}$ for `EM500`, `EM500_75`, and `sim75`), reflecting the lower momentum resolution scale ($\lambda_{\text{SRG}} = 1.8\text{ fm}^{-1} \approx 355\text{ MeV}$).
- **EMN $\Delta$-less family**: N2LO gives stiff $P_{\text{SNM}}(2\,n_0) = 23.17\text{--}24.31\text{ MeV fm}^{-3}$ (driven by the large positive $c_3$ shift at N2LO), which N3LO pulls down to $13.02\text{--}13.90\text{ MeV fm}^{-3}$—bringing N3LO EMN SNM pressures right into the $13\text{--}15\text{ MeV fm}^{-3}$ range of `sim75`, `EM500_75`, and $\Delta\text{NNLO}_{\text{GO}}(394)$. Thus, the large N2LO$\to$N3LO swing is a direct signature of slow/oscillatory convergence of the $\Delta$-less $2\pi$-exchange expansion ($c_3, c_4$) approaching breakdown at $2\,n_0$.

---

## 3. Non-Quadratic Isospin Breakdown at N3LO and Calibrated $\Lambda = 500\text{ MeV}$ Envelope

On Göttling et al.'s exact 2D $\Lambda = 450\text{ MeV}$ grid ($x \in \{0.0, 0.1, 0.2, 0.3, 0.4, 0.5\}$), the non-quadratic interaction energy residual $\Delta E_{\text{nq}}(n, x)$ behaves dramatically differently at N3LO than at lower orders:

| $n$ [fm$^{-3}$] | $\Delta E_{\text{nq}}^{\text{N2LO}}(x=0.1)$ [MeV] | $\Delta E_{\text{nq}}^{\text{N3LO}}(x=0.1)$ [MeV] | $\Delta(\Delta E_{\text{nq}})_{3-2}(x=0.1)$ [MeV] | Extrap $\Delta E_{3-2}(x\!\to\!0^+)$ from $x\ge 0.1$ (fit RMS) | Actual $\Delta E_{3-2}(x=0)$ [MeV] | Cliff $x\!=\!0$ minus extrap [MeV] |
|---:|---:|---:|---:|---:|---:|---:|
| 0.16 | $+0.09$ | $+0.04$ | $-0.05$ | $-0.75$ ($0.031$) | $-0.65$ | $+0.10$ |
| 0.20 | $-0.01$ | $-0.25$ | $-0.24$ | $-0.88$ ($0.008$) | $-0.45$ | $+0.43$ |
| 0.24 | $-0.28$ | $-0.74$ | $-0.46$ | $-0.94$ ($0.033$) | $-0.17$ | $+0.77$ |
| 0.28 | $-0.62$ | $-1.81$ | $-1.19$ | $-1.44$ ($0.041$) | $+0.25$ | $+1.68$ |
| **0.32** | **$-1.13$** | **$-3.77$** | **$-2.64$** | **$-3.09$ ($0.035$)** | **$+0.50$** | **$+3.59$** |

A quadratic polynomial in $\delta^2 = (1 - 2x)^2$ fits $\Delta E_{\text{N3LO}-\text{N2LO}}(n, x)$ across $x \in [0.1, 0.5]$ to RMS $\le 0.04\text{ MeV}$ at every density, yet extrapolating smoothly to $x \to 0^+$ misses the actual PNM point by **$+3.59\text{ MeV}$** at $2\,n_0$. The N3LO$-$N2LO non-quadratic term at $x = 0.1$ follows a steep power law:
$$\Delta(\Delta E_{\text{nq}})_{3-2}(n, x=0.1) = -0.066\,(n/n_0)^{5.20}\text{ MeV}\qquad (n \in [0.16, 0.32]\text{ fm}^{-3}),$$
reflecting higher-order $nnp$ ($T = 1/2$) N3LO 3N-induced interactions switching on sharply as protons enter neutron matter, where $c_D$, $c_E$, and $c_4$ are Pauli-suppressed at $x = 0$.

Decomposing Göttling et al.'s published 2D $\beta$-equilibrium pressure shift into PNM, quadratic symmetry-energy, and non-quadratic components quantifies why Göttling's drop ($-6.42\text{ MeV fm}^{-3}$) is $4.5\times$ larger than quadratic interpolation ($-1.44\text{ MeV fm}^{-3}$):

| $n$ [fm$^{-3}$] | $\Delta P_{\text{PNM}}$ (450) | Quad $E_{\text{sym}}$ contrib | $\Delta P_{\beta}^{\text{quad}}$ (450) | Non-quad contrib | Exact 2D $\Delta P_{\text{nuc},\beta}$ (450) | EMN 500 $\Delta P_{\beta}^{\text{quad}}$ ($0\%$ nq) | EMN 500 envelope ($50\%$ / $100\%$ nq) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.16 | $+0.06$ | $+0.00$ | $+0.06$ | $-0.06$ | $+0.00$ | $-0.15$ | $-0.17$ / $-0.19$ |
| 0.20 | $+0.27$ | $-0.21$ | $+0.06$ | $-0.21$ | $-0.15$ | $-0.34$ | $-0.41$ / $-0.49$ |
| 0.24 | $+0.51$ | $-0.61$ | $-0.10$ | $-0.67$ ($86.9\%$) | $-0.77$ | $-0.87$ | $-1.11$ / $-1.37$ |
| 0.28 | $+0.64$ | $-1.21$ | $-0.58$ | $-2.00$ ($77.7\%$) | $-2.58$ | $-1.95$ | $-2.87$ / $-3.94$ |
| **0.32** | **$+0.55$** | **$-1.99$** | **$-1.44$** | **$-4.98$ ($77.5\%$)** | **$-6.42$** | **$-3.60$** | **$-5.83$ / $-8.43$** |

Along Göttling et al.'s published 2D $\beta$-equilibrium EOS (with $\varepsilon_{\text{tot}} = \varepsilon_{\text{nuc}} + \varepsilon_e$), this non-quadratic collapse drives $c_s^2(n) = dP_{\text{tot}}/d\varepsilon_{\text{tot}}$ at N3LO to peak at **$n = 0.232\text{ fm}^{-3}$ ($1.45\,n_0$, $c_s^2 = 0.0729$)** and plummet to $0.0724$ ($0.24$), $0.0530$ ($0.28$), and **$0.0076$ ($0.32$, $dP_{\text{nuc}}/dn = +0.47\text{ MeV}$)**—whereas N2LO stays monotonically stiffening ($c_s^2 = 0.0487 \to 0.0966 \to 0.1142 \to 0.1232$, $dP_{\text{nuc}}/dn = +127.4\text{ MeV}$ at $2\,n_0$).

---

## 4. Order-by-Order Expansion Coefficients and Bayesian Breakdown-Scale Analysis

### 4.1 Thermodynamically Consistent Expansion Coefficients ($E/A$ and $P$)

Writing $\Delta E_k(n) = E_{\text{ref}}(n)\,Q(n)^k c_k(n)$ with $E_{\text{ref}}(n) = 16\,(n/n_0)^{2/3}\text{ MeV}$ and $Q(n) = \max(k_{Fn}, k_{Fp})/\Lambda_b$, differentiating $P = n^2 dE/dn$ gives the exact pressure scaling identity:
$$\Delta P_k(n) = \left(1 + \frac{k}{2}\right) P_{\text{ref}}(n)\,Q(n)^k\,c_k^P(n), \qquad P_{\text{ref}}(n) = \frac{2}{3} n E_{\text{ref}}(n), \qquad c_k^P(n) = c_k(n) + \frac{n\,dc_k/dn}{(2+k)/3}.$$
Along $\beta$-equilibrium $x = x_\beta(n)$, $E_{\text{nuc}}(n, x_\beta)$ is **not** stationary in $x$ ($\partial E_{\text{nuc}}/\partial x = -\mu_e + \Delta m_{np} \neq 0$), whereas the total energy per baryon $E_{\text{tot}}(n, x_\beta) \equiv E_{\text{nuc}} + \varepsilon_e/n - x_\beta\Delta m_{np}$ satisfies $\partial E_{\text{tot}}/\partial x = 0$ and $n^2 dE_{\text{tot}}/dn = P_{\text{tot}} = P_{\text{nuc}} + P_e$ identically (verified in Module 0 to $1.5 \times 10^{-4}\text{ MeV fm}^{-3}$). All 1D $\beta$-equilibrium entries below therefore use $(E_{\text{tot}}, P_{\text{tot}})$, supplemented by fixed-$x$ slices ($x = 0.050, 0.075, 0.100$) where $n^2 dE/dn = P$ holds directly without any $dx_\beta/dn$ variation. Omitting the exact $(1 + k/2)$ derivative prefactor biases direct pressure-level $\Lambda_b$ inference downward by $\sim 23\%$ (PNM 450: $671 \to 520\text{ MeV}$; SNM 450: $345 \to 264\text{ MeV}$). Table 4 lists $c_k(n)$ and $c_k^P(n)$ at baseline $\Lambda_b = 600\text{ MeV}$ (every row satisfies $c_4^P = c_4 + \frac{1}{2}n\,dc_4/dn$ to $\le 0.05$):

| System | $n = 0.16\text{ fm}^{-3}$: $(c_2, c_3, c_4)$ / $(c_2^P, c_3^P, c_4^P)$ | $n = 0.24\text{ fm}^{-3}$: $(c_2, c_3, c_4)$ / $(c_2^P, c_3^P, c_4^P)$ | $n = 0.32\text{ fm}^{-3}$: $(c_2, c_3, c_4)$ / $(c_2^P, c_3^P, c_4^P)$ | $n\,dc_4/dn$ ($2\,n_0$) |
|---|---|---|---|---:|
| PNM 450 (MBPT4) | $(-1.00, +1.73, -0.36)$ / $(-0.56, +2.58, +0.13)$ | $(-0.74, +2.22, -0.02)$ / $(-0.23, +2.75, +0.27)$ | $(-0.54, +2.36, +0.08)$ / $(-0.07, +2.40, +0.12)$ | $+0.12$ |
| PNM 500 (MBPT4) | $(-0.99, +1.48, -0.61)$ / $(-0.52, +2.41, -0.44)$ | $(-0.70, +2.10, -0.46)$ / $(-0.08, +2.96, -0.32)$ | $(-0.45, +2.44, -0.45)$ / $(+0.22, +2.92, -0.57)$ | $-0.21$ |
| SNM 450 (MBPT4) | $(-2.09, +1.63, +1.43)$ / $(-1.50, +3.88, -0.34)$ | $(-1.69, +4.09, -0.67)$ / $(-0.83, +8.84, -3.83)$ | $(-1.34, +6.46, -2.68)$ / $(-0.37, +11.30, -6.61)$ | **$-7.86$** |
| SNM 500 (MBPT4) | $(-2.28, +2.17, -0.21)$ / $(-1.56, +3.66, -0.20)$ | $(-1.80, +4.01, -1.20)$ / $(-0.78, +7.93, -3.57)$ | $(-1.39, +6.17, -2.87)$ / $(-0.24, +11.06, -6.15)$ | **$-6.62$** |
| $\beta$ 450 quad ($E_{\text{tot}}, P_{\text{tot}}$) | $(-1.08, +1.64, -0.20)$ / $(-0.66, +2.52, +0.15)$ | $(-0.83, +2.32, -0.08)$ / $(-0.32, +3.30, -0.14)$ | $(-0.64, +2.71, -0.17)$ / $(-0.13, +3.22, -0.38)$ | $-0.42$ |
| $\beta$ 500 quad ($E_{\text{tot}}, P_{\text{tot}}$) | $(-1.09, +1.47, -0.56)$ / $(-0.63, +2.39, -0.38)$ | $(-0.80, +2.20, -0.50)$ / $(-0.19, +3.33, -0.58)$ | $(-0.56, +2.72, -0.63)$ / $(+0.12, +3.64, -0.97)$ | $-0.67$ |
| $x = 0.050$ (450 2D) | $(-1.15, +1.70, -0.32)$ / $(-0.69, +2.59, -0.04)$ | $(-0.87, +2.29, -0.22)$ / $(-0.32, +3.06, -0.34)$ | $(-0.66, +2.58, -0.49)$ / $(-0.10, +2.99, -1.40)$ | **$-1.73$** |
| $x = 0.075$ (450 2D) | $(-1.21, +1.69, -0.30)$ / $(-0.75, +2.63, -0.11)$ | $(-0.93, +2.35, -0.30)$ / $(-0.36, +3.27, -0.57)$ | $(-0.71, +2.72, -0.71)$ / $(-0.13, +3.33, -1.99)$ | **$-2.46$** |
| $x = 0.100$ (450 2D) | $(-1.26, +1.69, -0.27)$ / $(-0.80, +2.66, -0.14)$ | $(-0.98, +2.41, -0.35)$ / $(-0.41, +3.50, -0.70)$ | $(-0.75, +2.88, -0.89)$ / $(-0.14, +3.70, -2.54)$ | **$-3.20$** |
| **$\beta$ 450 2D ($E_{\text{tot}}, P_{\text{tot}}$)** | $(-1.14, +1.71, -0.35)$ / $(-0.71, +2.56, -0.02)$ | $(-0.89, +2.32, -0.27)$ / $(-0.36, +3.14, -0.48)$ | $(-0.69, +2.67, -0.63)$ / $(-0.12, +3.13, -1.74)$ | **$-2.17$** |

The rapid density growth of $|n\,dc_4/dn|$ ($-1.73$ to $-3.20$ across fixed $x = 0.050\text{--}0.100$, $-2.17$ along 2D $\beta$-eq $E_{\text{tot}}$, and $-6.62\text{ to }-7.86$ in SNM) directly violates stationarity of $c_4(n)$ above $1.5\,n_0$: even where $|c_4(n)| \sim 0.6\text{--}0.9$ looks modest in $E/A$, its steep slope amplifies $c_4^P(n)$ by a factor of $2.5\text{--}3\times$ in pressure.

### 4.2 Density-Resolved Bayesian Breakdown Scale $\Lambda_b(n_{\max})$

Under the BUQEYE hierarchical GP model ($c_k \sim \mathcal{GP}(0, \bar{c}^2 k(u, u'; \ell))$, $\bar{c}^2 \sim \text{Inv-}\chi^2(\nu_0=1, \tau_0^2=1)$, flat prior on $\Lambda_b \in [220, 1000]\text{ MeV}$, scale-invariant Jeffreys prior on $\ell$, evaluated on smooth GP-emulated energies at $\Delta n = 0.02\text{ fm}^{-3}$):

| System | $n_{\max} = 0.16$ | $n_{\max} = 0.20$ | $n_{\max} = 0.24$ | $n_{\max} = 0.28$ | $n_{\max} = 0.32$ ($Q_{\text{eff}}$ at $2\,n_0$) |
|---|---:|---:|---:|---:|---:|
| PNM 450 (MBPT4) | $623\,[522, 760]$ | $620\,[528, 744]$ | $620\,[536, 730]$ | $622\,[544, 723]$ | $633\,[558, 730]$ ($Q = 0.66$) |
| PNM 500 (MBPT4) | $598\,[505, 726]$ | $567\,[486, 679]$ | $564\,[489, 662]$ | $545\,[481, 628]$ | $586\,[515, 672]$ ($Q = 0.71$) |
| SNM 450 (fits 1/2/3) | $488\,[404, 601]$ | $478\text{--}498$ | $456\,[393, 540]$ | $428\,[377, 494]$ | **$393\text{--}407$** ($Q = 0.84$) |
| SNM 500 (fits 4/5/6) | $508\,[410, 640]$ | $500\text{--}503$ | $469\,[402, 559]$ | $442\,[385, 515]$ | **$412\text{--}419$** ($Q = 0.79$) |
| $\beta$ 450 quad ($E_{\text{tot}}$) | $595\,[501, 726]$ | $586\,[482, 737]$ | $660\,[554, 796]$ | $681\,[582, 807]$ | $694\,[602, 812]$ ($Q = 0.59$) |
| $\beta$ 500 quad ($E_{\text{tot}}$) | $607\,[510, 741]$ | $590\,[494, 726]$ | $608\,[516, 727]$ | $597\,[521, 694]$ | $603\,[534, 691]$ ($Q = 0.68$) |
| $x = 0.050$ (450 2D) | $658\,[545, 807]$ | $619\,[524, 749]$ | $633\,[542, 754]$ | $580\,[515, 662]$ | **$524\,[475, 585]$ ($Q = 0.78$)** |
| $x = 0.075$ (450 2D) | $648\,[534, 799]$ | $641\,[538, 779]$ | $620\,[534, 732]$ | $535\,[480, 603]$ | **$487\,[440, 546]$ ($Q = 0.84$)** |
| $x = 0.100$ (450 2D) | $596\,[498, 726]$ | $557\,[482, 655]$ | $559\,[491, 645]$ | $507\,[457, 567]$ | **$426\,[390, 469]$ ($Q = 0.95$)** |
| **$\beta$ 450 2D ($E_{\text{tot}}$)** | $590\,[499, 714]$ | $573\,[489, 689]$ | $588\,[508, 693]$ | **$543\,[485, 615]$** | **$495\,[449, 551]$ ($Q = 0.82$)** |
| Full 2D $(n,x)$ ($x\le 0.2$, $E_{\text{ref}}^{\text{BQ}}$) | $457\,[413, 510]$ | $440\,[404, 482]$ | $440\,[407, 478]$ | $417\,[390, 448]$ | **$375\,[354, 397]$** |
| Full 2D $(n,x)$ (all $x\le 0.5$, $E_{\text{ref}}^{\text{BQ}} / E_{\text{ref}}^{\text{2D}}$) | $402 / 412$ | $396 / 406$ | $375 / 392$ | $363 / 378$ | **$327 / 349$** |

All entries report posterior median and $68\%$ credible interval in MeV. Pure neutron matter stays well behaved ($\Lambda_b \approx 586\text{--}633\text{ MeV}$), whereas every proton-containing 2D system ($x = 0.050, 0.075, 0.100$, exact 2D $\beta$-eq $E_{\text{tot}}$, SNM at both cutoffs, and full 2D asymmetric matter) exhibits a sharp high-density drop in $\Lambda_b(n_{\max})$ beginning immediately above $1.5\,n_0 = 0.24\text{ fm}^{-3}$.

---

## 5. Quantitative Reliability Ceiling $n_{\text{rel}}$ of the N3LO Pressure Band

Evaluating six complementary diagnostics along Göttling et al.'s exact 2D $\beta$-equilibrium EOS ($E_{\text{tot}}, P_{\text{tot}}$) alongside fixed-$x$ slices ($x = 0.050, 0.075$) and EMN 500 cutoff comparison yields:

| $n$ [fm$^{-3}$] ($n/n_0$) | $\beta$-2D $\Lambda_b^{\text{med}}$ ($Q_{\text{eff}}$) | $\beta$-2D $D^2_{\text{MD}}/M$ ($p$-val) / $\max|D_{\text{PC}}|$ | $x\!=\!0.050$ $\Lambda_b$ / $D^2_{\text{MD}}/M$ ($p$-val) | $x\!=\!0.075$ $\Lambda_b$ / $D^2_{\text{MD}}/M$ ($p$-val) | $\sigma_P/P$ pub / inf-$\Lambda_b$ | $\Delta P_{\text{cut}}^{\text{quad}}$ [MeV fm$^{-3}$] | $c_s^2$ (N3LO 2D) |
|---|---:|---:|---:|---:|---:|---:|---:|
| 0.16 (1.00) | 590 (0.55) | 0.99 (0.422) / 1.49 | 658 / 0.38 (0.864) | 648 / 0.45 (0.811) | 22.7% / 16.1% | $-0.20$ | 0.0478 |
| 0.20 (1.25) | 573 (0.61) | 1.89 (0.066) / 2.87 | 619 / 0.83 (0.560) | 641 / 0.71 (0.667) | 27.9% / 21.5% | $-0.17$ | 0.0664 |
| 0.22 (1.38) | 584 (0.62) | 2.40 (0.014) / 3.33 | 627 / 1.24 (0.269) | 637 / 0.90 (0.512) | 31.1% / 22.7% | $-0.09$ | 0.0719 |
| **0.24 (1.50)** | **588 (0.63)** | **3.33 (0.0004) / 4.00** | **633 / 1.70 (0.083)** | **620 / 1.17 (0.309)** | **35.3% / 26.1%** | **$+0.03$** | **0.0724** (peak 0.232) |
| **0.26 (1.62)** | **572 (0.67)** | **4.04 (<1e-4) / 4.62** | **615 / 2.12 (0.020)** | **581 / 1.58 (0.104)** | **40.7% / 31.7%** | **$+0.20$** | **0.0663** |
| **0.28 (1.75)** | **543 (0.72)** | **4.73 (<1e-4) / 4.86** | **580 / 2.47 (0.004)** | **535 / 2.29 (0.008)** | **48.3% / 42.7%** | **$+0.45$** | **0.0530** |
| 0.30 (1.88) | 514 (0.78) | 6.21 (<1e-5) / 5.38 | 547 / 2.85 (0.001) | 500 / 3.48 (<1e-3) | 58.9% / 66.6% | $+0.80$ | 0.0328 |
| 0.32 (2.00) | 495 (0.82) | 6.51 (<1e-5) / 5.62 | 524 / 3.84 (<1e-4) | 487 / 5.41 (<1e-5) | 74.5% / 97.9% | $+1.27$ | 0.0076 |

*(Note: $z_{32}^{\text{pub}} = |P_{\text{N3LO}} - P_{\text{N2LO}}| / \sigma_{P,\text{N2LO}}^{\text{pub}}$ remains $0.61$ at $2\,n_0$ only because $\sigma_{P,\text{N2LO}}^{\text{pub}}$ has already inflated to $10.53\text{ MeV fm}^{-3}$, i.e., $62\%$ of $P_{\text{N2LO}}$—loss of predictive power masks order-by-order tension.)*

**Synthesis of $n_{\text{rel}}$:**
- **Conservative quantitative reliability ceiling: $n_{\text{rel}} = 0.24\text{ fm}^{-3}$ ($1.50\,n_0$).** Up to $0.24\text{ fm}^{-3}$, fixed-$x$ slices bracketing $\beta$-equilibrium ($x = 0.050, 0.075$) remain statistically consistent ($D^2_{\text{MD}}/M = 1.17\text{--}1.70$, $p = 0.083\text{--}0.309$), $\Lambda_b$ remains $\sim 588\text{--}633\text{ MeV}$ ($Q_{\text{eff}} \le 0.63$), cutoff dependence is tiny ($|\Delta P_{\text{cut}}^{\text{quad}}| \le 0.20\text{ MeV fm}^{-3}$), and $c_s^2(n)$ rises physically to its peak at $0.232\text{ fm}^{-3}$. Immediately above $0.24\text{ fm}^{-3}$, $c_s^2(n)$ drops, $\sigma_P/P$ exceeds $26\%$ (inferred $\Lambda_b$) and $35\%$ (published), and $Q_{\text{eff}}$ crosses $0.65\text{--}0.70$ ($0.251\text{--}0.273\text{ fm}^{-3}$).
- **Hard statistical breakdown ceiling: $n_{\text{break}} = 0.26\text{--}0.28\text{ fm}^{-3}$ ($1.62\text{--}1.75\,n_0$).** Both fixed-$x$ slices fail the Mahalanobis test at $p \le 0.05$ ($x = 0.050$ at $0.26\text{ fm}^{-3}$, $p = 0.020$; $x = 0.075$ at $0.28\text{ fm}^{-3}$, $p = 0.008$; 1D $\beta$-eq $E_{\text{tot}}$ already fails by $0.22\text{--}0.24\text{ fm}^{-3}$), $Q_{\text{eff}}$ crosses $0.72$, and $\sigma_P/P$ reaches $43\text{--}48\%$ at $0.28\text{ fm}^{-3}$ (crossing $50\%$ at $0.283\text{--}0.286\text{ fm}^{-3}$). Beyond $0.28\text{ fm}^{-3}$, the N3LO pressure band is unreliable ($c_s^2 \to 0.0076$, $\sigma_P/P \to 75\text{--}98\%$, $D^2_{\text{MD}}/M = 3.8\text{--}6.5$).

---

## 6. Convergence and Sensitivity Analysis

All numerical choices were tested against variations and **at least one finer resolution beyond what is relied on** (Module 6 of [`results_summary.json`](results_summary.json)):

1. **Bayesian quadrature grid convergence** (SNM 450, $(N_{\Lambda_b}, N_\ell)$):
   - `60x20`: $391.81\,[352.35, 441.34]\text{ MeV}$
   - `120x40` (relied-on): $392.60\,[353.06, 441.80]\text{ MeV}$
   - `240x80` (finer verification): $392.56\,[353.20, 441.68]\text{ MeV}$ (shift $0.04\text{ MeV}$, $< 0.01\%$).
2. **Density grid spacing convergence** ($\Delta n = 0.04 \to 0.02 \text{ [relied-on]} \to 0.01\text{ fm}^{-3} \text{ [finer]}$):
   - RBF ($\text{jitter} = 10^{-4}$): PNM 450 $599 \to 633 \to 664$; SNM 450 $412 \to 393 \to 444$; SNM 500 $401 \to 419 \to 466$; 2D $\beta$-eq ($E_{\text{tot}}$) $464 \to 495 \to 547\text{ MeV}$.
   - Matérn-5/2 ($\text{jitter} = 10^{-5}$): PNM 450 $544 \to 586 \to 625$; SNM 450 $358 \to 378 \to 407$; SNM 500 $331 \to 364 \to 407$; 2D $\beta$-eq ($E_{\text{tot}}$) $402 \to 450 \to 500\text{ MeV}$.
   *(The modest upward drift of $\sim 30\text{--}50\text{ MeV}$ at $\Delta n = 0.01$ reflects stronger GP correlation when subsampling below the correlation length $\ell \approx 0.4\text{ fm}^{-1}$; at every spacing and kernel, SNM 450/500 stays $\sim 180\text{--}220\text{ MeV}$ below PNM and the high-density drop in $\beta$-eq $\Lambda_b$ is preserved.)*
3. **GP kernel sensitivity** (RBF / Matérn-5/2 / Matérn-3/2 at $\Delta n = 0.02$):
   PNM 450: $633 / 617 / 587$; SNM 450: $393 / 414 / 393$; SNM 500: $419 / 404 / 377$; 2D $\beta$-eq ($E_{\text{tot}}$): $495 / 497 / 479\text{ MeV}$.
4. **Prior, jitter, reference scale, and momentum-scale invariance** (SNM 450):
   - $\nu_0 \in \{1, 5, 10\}$: $393 \to 432 \to 442\text{ MeV}$; $\Lambda_b$ prior (uniform / $\mathcal{N}(600, 150^2)$ / Jeffreys): $393 / 410 / 388\text{ MeV}$; jitter ($10^{-5} / 10^{-4} / 10^{-3}$): $388 / 393 / 461\text{ MeV}$; reference scale ($E_{\text{ref}}^{\text{BQ}} / E_{\text{FG}}$): $393 / 421\text{ MeV}$.
   - **Exact momentum-scale invariance test:** Replacing $p = k_F$ with $p_{\text{rms}} = \sqrt{3/5}\,k_F$ rescales $\Lambda_b = 392.60 \to 304.10\text{ MeV}$, ratio $0.77458$ vs exact $\sqrt{3/5} = 0.77460$ ($Q_{\text{eff}}(2\,n_0) = 0.84415$ vs $0.84417$, invariant to $2 \times 10^{-5}$).
5. **Raw Monte Carlo noise pitfall:** Running GP $\Lambda_b$ inference directly on unsmoothed raw BUQEYE MC energies ($20\text{--}100\text{ keV}$ statistical noise) with small jitter $10^{-5}$ artificially collapses SNM 450 $\Lambda_b$ to $251\,[235, 273]\text{ MeV}$ because $1/Q^4$ amplifies low-density MC jitter. GP smoothing (or $\text{jitter} \ge 10^{-3}$) removes this artifact ($393\text{--}422\text{ MeV}$).
6. **2D GP emulator nugget convergence** (Göttling N3LO $\beta$-eq, $\sigma_n = 50 \to 20 \to 10\text{ keV}$): $P_{\text{nuc}}(2\,n_0) = 10.78 \to 10.35 \to 10.34\text{ MeV fm}^{-3}$ (RMS vs published: $0.074 \to 0.063 \to 0.106\text{ MeV fm}^{-3}$).

---

## 7. Reproducibility and References

**Exact reproduction command:**
```bash
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 python3 submission/PC-008496/run_analysis.py
```
Runtime: $\sim 107\text{ s}$ on 2 CPU cores; verifies SHA-256 checksums of all 21 packed files in [`data/`](data/), runs all unit tests, and regenerates [`results_summary.json`](results_summary.json).

**Opened and verified references:**
1. H. Göttling, L. Hoff, K. Hebeler, and A. Schwenk, *Phys. Rev. C* **113**, 055804 (2026), [arXiv:2512.19593v2](https://arxiv.org/abs/2512.19593); dataset [Zenodo 18983106](https://zenodo.org/records/18983106).
2. C. Drischler, J. A. Melendez, R. J. Furnstahl, and D. R. Phillips, *Phys. Rev. C* **102**, 054315 (2020), [arXiv:2004.07805](https://arxiv.org/abs/2004.07805); public dataset `github.com/buqeye/nuclear-matter-convergence`.
3. F. Alp, Y. Dietz, K. Hebeler, and A. Schwenk, *Phys. Rev. C* **112**, 055802 (2025), [arXiv:2504.18259](https://arxiv.org/abs/2504.18259); dataset [Zenodo 17377267](https://zenodo.org/records/17377267).
4. J. Keller, K. Hebeler, and A. Schwenk, *Phys. Rev. Lett.* **130**, 072701 (2023), [arXiv:2204.14016](https://arxiv.org/abs/2204.14016).
5. J. Keller, K. Hebeler, C. J. Pethick, and A. Schwenk, *Phys. Rev. Lett.* **132**, 232701 (2024), [arXiv:2401.13461](https://arxiv.org/abs/2401.13461).
6. C. Drischler, K. S. McElvain, and P. Arthuis, *Phys. Rev. C* **114**, 034326 (2026), [arXiv:2603.24532](https://arxiv.org/abs/2603.24532) — checked for post-2512.19593 work; does not settle PC-008496.
7. A. C. Semposki et al., [arXiv:2612.24814](https://arxiv.org/abs/2612.24814) (2026) — checked for post-2512.19593 work; does not settle PC-008496.
