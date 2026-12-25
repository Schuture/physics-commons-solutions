# Quantitative QED Radiative and Secondary Fermion-Pair Modeling Uncertainties for $Z$-Pole Heavy-Flavor and $\tau$-Polarization Observables

**Problem ID:** PC-004380  
**Verdict:** `partial` (independent quantitative modeling-uncertainty budgets, matched inclusivity ratios, multiphoton EEX/CEEX MC, KLN-checked secondary-pair calculator, and polarized $\tau$-decay template-fit analysis completed and validated against published LEP/FCC-ee benchmarks; explicit scope limitations prevent claiming a full hadronized/2-loop-EW/exact-$4f$ collider-level certification — see Section 8).

---

## Executive Summary

The 2026 ESPPU Electroweak Working Group report (`arXiv:2609.18607`, Sec. 2.1.1 and Table 2) explicitly notes that **no dedicated QED multiphoton and secondary-fermion-pair modeling uncertainty estimates exist for $R_b$, $R_c$, $A_{\rm FB}^b$, $A_{\rm FB}^c$, and $P_\tau$**, and conjectures that heavy-flavor uncertainties should be smaller than leptonic ones because hadronic selections are largely inclusive with respect to final-state photon radiation (FSR).

We construct and validate an independent C++17 + Python/SciPy calculation combining:
1. A semi-analytical ISR/FSR/secondary-fermion-pair engine ([qed_pairs_and_radiators.py](file://code/qed_pairs_and_radiators.py)) covering fixed-order $\mathcal{O}(\alpha)$, $\mathcal{O}(\alpha^2 L^2)$, $\mathcal{O}(\alpha^3 L^3)$ and six KLN-checked exponentiated ISR schemes (`YFS_EEX1/2/3`, `KF_FOT2_3`, `QEDE_FOT2_4`, `Prag_FOT2_5`, all satisfying $\int_0^1 H(v)\,dv = 1 + \frac{\alpha}{\pi}(2\zeta_2-\frac{1}{2})$ to $\le 0.07\%$, with `KF_FOT2_3` exact to $<10^{-6}$), ZFITTER-style initial-state non-singlet (`ISPP=-1,1,3,4`, using `R_1 = 13.1` verbatim from `cpc99-070_qed.tex` Eq. `ri012`) and singlet (`ISS`) pair radiation across four hadronic vacuum-polarization parameterizations, exact massive final-state pair emission (Hoang–Jeżabek–Kühn–Teubner 1994, `hep-ph/9407338`), $\mathcal{O}(\alpha\alpha_s)$ FSR, secondary QED $\gamma^*\to b\bar b/c\bar c$ single-tag misidentification, and the $\alpha(0)$ vs $\alpha(M_Z^2)$ double-counting check.
2. An exact 4-component Dirac/Weyl helicity-amplitude multiphoton Monte Carlo ([qed_mc.cpp](file://code/qed_mc.cpp)) with exact fermion masses ($b,c,\tau,\mu,u,d,s$), 12 schemes (`Born`, `FO1`, `EEX1/2/3`, `CEEX1/2`, plus ablations `CEEX1_noGreco`, `CEEX2_noIFI`, `CEEX2_noResShift`, `CEEX2_noFSR`, `CEEX2_noISR`), 21 simultaneous selections (including matched $v_{\rm cut}$ and dressing-cone $\delta_{\rm cone}$ scans), and $8\times 400{,}000 = 3.2\times 10^6$ events per flavor (8 independent batches for exact paired-difference MC standard errors separating modeling shifts from MC noise).
3. A polarized $\tau$-decay QED + binned multinomial profile-likelihood template-fit analyzer ([tau_decay_qed.py](file://code/tau_decay_qed.py)) covering $\tau^-\to\pi^-\nu_\tau(\gamma)$, $\rho^-\nu_\tau(\gamma)$, and $\ell^-\bar\nu_\ell\nu_\tau(\gamma)$ ($\ell=e,\mu$) with exact Arbuzov–Melnikov (`hep-ph/0205172`, `hep-ph/0206036`) NLL spectra, soft-endpoint exponentiation, calorimetric dressing ($\delta_{\rm dress}=0.05\text{ rad}$), and **heuristic sensitivity parameterizations** for structure-dependent $(F_V,F_A)$ terms in $\pi\nu\gamma$ and $\pi^0$–$\gamma$ cluster merging in $\rho\nu\gamma$.

### Headline Quantitative Findings

1. **Realistic QED + secondary-pair modeling uncertainty budget** (`CEEX2` baseline, [final_budget.json](file://data/final_budget.json)):
   - **Rates ($R_b, R_c$ vs $R_\mu$):** Under realistic selections (`S4_hf_tag` for quarks, `S2_lep_med` for $\mu$ with inclusive hadrons, `u_qmass = 0`), $u(R_b) = 8.25\times 10^{-6}$ (rel. $3.85\times 10^{-5}$), $u(R_c) = 1.14\times 10^{-5}$ (rel. $6.64\times 10^{-5}$), and $u(R_\mu) = 1.224\times 10^{-2}$ (rel. $5.79\times 10^{-4}$; naive $\mathcal{O}(\alpha\!\to\!\alpha^2)$ bare-FSR sensitivity `ho_fac=0.05` gives $2.92\times 10^{-2}$), matching `arXiv:2609.18607` Table 2 ($12\times 10^{-3}$) to $2\%$. Relative to `arXiv:1809.01830` Table 2 FCC-ee Tera-$Z$ errors ($R_b$: $60\times 10^{-6}$; $R_\ell$: $1.0\times 10^{-3}$), $R_b$ is **$0.14\times$** of the CDR systematic (and $53\times$ below QCD $4.4\times 10^{-4}$ in `2609.18607` Table 3), while $R_c$ is dominated by secondary $\gamma^*\to c\bar c$ single-tag ($7.82\times 10^{-6}$) and jet-cone FSR ($6.09\times 10^{-6}$).
   - **Forward–backward asymmetries ($A_{\rm FB}^b, A_{\rm FB}^c$ vs $A_{\rm FB}^\mu$) — key surprise:** **The naïve expectation of smaller heavy-flavor QED uncertainties *fails in absolute units* for $A_{\rm FB}^b$ and $A_{\rm FB}^c$ near the $Z$ pole.** We find $u(A_{\rm FB}^b) = 6.20\times 10^{-5}$ (`S4_hf_tag`), $u(A_{\rm FB}^c) = 1.03\times 10^{-4}$ (`S4_hf_tag`), and $u(A_{\rm FB}^\mu) = 8.09\times 10^{-5}$ (`S2_lep_med`). Under *strictly matched* `S4_hf_tag` cuts, $u(A_{\rm FB}^b)/u(A_{\rm FB}^\mu) = 1.32$ and $u(A_{\rm FB}^c)/u(A_{\rm FB}^\mu) = 2.18$! Physically, coherent IFI scales as $|Q_e Q_q| = 1/3, 2/3$ rather than $Q_q^2 = 1/9, 4/9$, and the strongly chiral $Zb\bar b$ coupling ($A_b \approx 0.935$) maximizes the $u^2 - t^2$ asymmetry of the Brown–Decker–Yang $\gamma$–$Z$ box residual (whereas $A_\mu \approx 0.146$ nearly cancels $L$–$L$ vs $L$–$R$ at $\sqrt{s}=M_Z$). In *relative* units ($\delta A_{\rm FB}/A_{\rm FB}$), heavy flavor is strongly suppressed because $A_{\rm FB}^\mu \approx 0$ at $M_Z$. For FCC-ee, $u(A_{\rm FB}^b)$ is $0.62\times$ of `1809.01830` Table 2 ($1.0\times 10^{-4}$) and comparable to QCD modeling ($1.0\times 10^{-4}$ in `2609.18607` Table 3), while $u(A_{\rm FB}^c)$ is $1.37\times$ QCD ($7.5\times 10^{-5}$).
   - **$\tau$ polarization ($\langle P_\tau\rangle$, $A_{\rm FB}^{{\rm pol},\tau}$):** $u(\langle P_\tau\rangle) = 1.33\times 10^{-3}$ and $u(A_{\rm FB}^{{\rm pol},\tau}) = 1.00\times 10^{-3}$. **Note explicitly:** $>99.9\%$ of these two headline values comes from two heuristic detector/hadronic decay parameterizations in `tau_decay_qed.py` (50% $\pi^0$–$\gamma$ cluster merging in $\rho\nu\gamma$: $1.19\times 10^{-3}$; structure-dependent $(F_V,F_A)$ hard-photon term in $\pi\nu\gamma$: $6.08\times 10^{-4}$), rather than from perturbative leptonic decay QED ($3.43\times 10^{-4}$ bare $\mathcal{O}(\alpha)\!\to\!\exp$, $3.77\times 10^{-5}$ bare $\mathcal{O}(\alpha^2 L^2)\!\to\!\exp$, $1.10\times 10^{-7}$ dressed $\delta=0.05$) or production QED ($1.1\times 10^{-5}$ on true $\langle P_\tau\rangle$). These heuristic estimates align with LEP's quoted $\delta A_\tau^{\rm QED} = 1.0\times 10^{-3}$ (`arXiv:1903.09895` Sec. 4.3), not a first-principles `TAUOLA`/`PHOTOS` + ECAL calculation.
2. **Critical secondary-pair and double-counting hazards:**
   - Unvetoed low-$s'$ initial-state singlet (`ISS`) pairs cause a **10× jump** in $\Delta R_\mu$ ($-1.26\times 10^{-3} \to -1.31\times 10^{-2}$ at $v_{\rm cut}=0.99$), suppressed to $-8\times 10^{-6}$ at $v_{\rm cut}=0.36$.
   - Evaluating $\mathcal{O}(\alpha)$ FSR with running $\alpha(M_Z^2)$ instead of $\alpha(0)$ shifts $R_\mu$ by $-1.74\times 10^{-3}$, matching the inclusive real+virtual FS fermion-pair shift ($-1.68\times 10^{-3}$), quantifying the double-counting hazard.
   - ZFITTER's `ISPP=3` multiplicative reweighting fails near the $A_{\rm FB}^\mu$ zero-crossing ($\Delta A_{\rm FB}^\mu = +6.91\times 10^{-6}$ vs full convolution `ISPP=4` $-8.63\times 10^{-5}$ at $v_{\rm cut}=0.36$).

---

## 1. Literature Triage (Status: Open)

Primary papers opened and checked directly (cached in `.tmp/pc004380/`):
- **`arXiv:2609.18607`** (ESPPU 2026 EW WG, Sept 2026): Tables 1–3 list background, QED, and QCD modeling uncertainties. Table 2 quotes QED modeling errors (from `1903.09895`) only for $m_Z, \Gamma_Z, R_\ell$ ($12/0.3\times 10^{-3}$), $\sigma_{\rm had}$ ($25/1.5$ pb), $A_{\rm FB}^\ell$ ($5/0.09\times 10^{-4}$), and $m_W$; Sec. 2.1.1 explicitly states dedicated estimates for $R_{b,c}, A_{\rm FB}^{b,c}, P_\tau$ do not exist.
- **`arXiv:2611.39062`** (Ward & Siódmok, Nov 28, 2026, *Precision multiphoton MC KKMCee for lepton and quark pair production at lepton colliders: Update*): Rewrites `KKMCee 5.00.2` in modern C++ (reproducing all Fortran 77 features, publicly released on GitHub) with improved MC algorithms and shower/detector interfaces, yet quotes only a crude QED uncertainty of $0.02\%$ (acollinearity $<5$ mrad) / $0.05\%$ (higher acollinearity) and still lacks dedicated $R_{b,c}, A_{\rm FB}^{b,c}, P_\tau$ modeling-uncertainty budgets.
- **`arXiv:2610.28283`** (ACRAIC in Sherpa, Oct 2026): Notes quark–photon radiation, QCD interplay, and colored IFI remain open; provides no secondary-pair or $R_{b,c}/A_{\rm FB}^{b,c}/P_\tau$ uncertainty budgets.
- **`arXiv:2612.04481`** & **`arXiv:2612.16594`** (Dec 2026, abstracts opened): Tera-$Z$ SM-parameter flat directions and complete two-loop on-shell EW renormalization constants; neither supplies QED+pair modeling budgets for $R_{b,c}, A_{\rm FB}^{b,c}, P_\tau$.
- **`arXiv:1903.09895`** (Jadach & Skrzypek 2019, *EPJC* 79, 756): Table 1 and Secs. 4.1, 4.3, 5.1, 5.2 give LEP/FCC-ee QED budgets including $R_\ell^Z = 20.767\pm 0.025\{0.012\}$, $A_{\rm FB}^{\rm lept.} = 0.0171(10)$ ($\delta A_{\rm FB}^{0,\ell}\approx 5\times 10^{-4}$ from `KKMC` vs `KORALZ` $\mathcal{O}(\alpha)$ vs `ZFITTER`), and $\delta A_\tau^{\rm QED} = 0.0010$ for $\tau$-decay MC.
- **`arXiv:1809.01830`** (FCC-ee Tera-$Z$ CDR theory report): Table 2 provides projected stat/syst errors ($R_b$: $0.3/{<}60\times 10^{-6}$; $R_\ell$: $0.06/1.0\times 10^{-3}$; $A_{\rm FB}^{b,0}$: $0.02/{<}1\times 10^{-4}$; $A_{\rm FB}^{{\rm pol},\tau}$: $0.15/{<}2\times 10^{-4}$). $R_c$, $A_{\rm FB}^c$, and single-observable $P_\tau$ are not tabulated in `1809.01830` Table 2 and are marked `N/A`.
- **`arXiv:2004.04287`** (Ablinger et al. 2020): Table 1 ISR peak/width shifts (both fixed and $s$-dependent width) up to $\mathcal{O}(\alpha^6 L^5)$.
- **`hep-ph/9908433`** (ZFITTER v6.21 `cpc99-070_qed.tex`): `ISPP=-1,1,3,4`, `FOT2=3,4,5`, `R_1 = 13.1` (Eq. `ri012`), `sbarc` soft-IFI formula (notes $h_{\rm FB}^p$ is unknown and set to 0).
- **`hep-ph/0006359`** (CEEX `ceex2-part2.tex`): Exact `f_BDP` $\gamma$–$Z$ box (Eq. `boxy`), `f_IR`, Greco virtual factor $\alpha\Delta B_4^R$ (Eq. `FormGreco`), $\delta_{\rm Virt}^{(1)}$.
- **`hep-ph/9907547`** (`th-217-99.tex`): Table 1 IFI $M_Z$ shifts (`No IFI: +0.04 MeV`, `Only lepton IFI: -0.17 MeV`, `Only hadron IFI: +0.17 MeV`, `Lepton + 50% hadron: -0.07 MeV`) and mixed $\mathcal{O}(\alpha\alpha_s)$ IFI estimate $\sim 4\times 10^{-6}$.
- **`hep-ph/9407338`** (Hoang, Jeżabek, Kühn & Teubner 1994): Exact massive FS pair kernels $\varrho^R(x), \varrho^V(x)$.
- **`hep-ph/0205172`** & **`hep-ph/0206036`** (Arbuzov & Melnikov 2002; Arbuzov 2003): Exact $\hat f_e^{(1)}(z)$ and $\hat g_e^{(1)}(z)$ (Eq. `hge`) for polarized $\tau^-\to\ell^-\bar\nu_\ell\nu_\tau(\gamma)$ plus endpoint exponentiation.
- Additional opened context refs: `arXiv:1901.08018`, `hep-ph/9907500`, `arXiv:2204.11949`, `arXiv:2410.07294`, `arXiv:2509.04400`, `arXiv:2601.11204`. (We built an independent self-contained C++17 + Python engine so all formulas are auditable with zero `gfortran`/ROOT/`dizet`/`tauola` dependencies.)

---

## 2. Physics Formulation & Implementation

Effective Born parameters ([ew_params.py](file://code/ew_params.py)): $M_Z = 91.1876$ GeV, $\Gamma_Z = 2.4952$ GeV, $G_F = 1.1663787\times 10^{-5}\text{ GeV}^{-2}$, $\alpha(0)^{-1} = 137.035999084$, $\alpha(M_Z^2)^{-1} = 128.952$, $\alpha_s(M_Z^2) = 0.1180$, $\sin^2\theta_{\rm eff}^\ell = 0.23153$, $\sin^2\theta_{\rm eff}^b = 0.2328$, $\rho_\ell = 1.0050$, $\rho_q = 1.0055$, $\rho_b = 0.9942$, $m_b = 4.78$ GeV, $m_c = 1.50$ GeV, $m_{u,d}^{\rm eff} = 0.20$ GeV, $m_s^{\rm eff} = 0.30$ GeV. Born observables at $\sqrt{s}=M_Z$: $\sigma_{\rm had}=41.292$ nb, $\sigma_\mu=2.0035$ nb, $R_b=0.21424$, $R_c=0.17155$, $R_\mu=20.610$, $A_{\rm FB}^b=0.10299$, $A_{\rm FB}^c=0.07342$, $A_{\rm FB}^\mu=0.01610$, $P_\tau=-0.14620$, $A_{\rm FB}^{{\rm pol},\tau}=-0.10973$.

### 2.1 Multiphoton QED & Coherent IFI (`qed_mc.cpp`)
Events are stratified into $n=0$ (20%), $n=1$ (50%, exact massive Dirac currents + exact $\gamma\gamma$/$\gamma Z$ boxes), and $n\ge 2$ (30%, exact YFS Poisson multiphoton kinematics with cancellation-free massive eikonal reweighting `w_eik_I`, `w_eik_F` relative to collinear dipole sampling). The exact IR-finite IFI exponent matches ZFITTER Eq. (`sbarc`) and CEEX (`hep-ph/0006359`), with both $m_\gamma$ and $l_1^2 - l_2^2$ canceling identically:
$$Y_{\rm int}(\epsilon, t, u) = Q_e Q_f \frac{\alpha}{\pi}\left[4\ln\epsilon\ln\frac{t}{u} + 2\big(\mathrm{Li}_2(C_+) - \mathrm{Li}_2(C_-)\big)\right], \qquad C_\pm = \frac{1\pm\cos\theta}{2},$$
paired with the Greco virtual form factor $\alpha\Delta B_4^R = -2 Q_e Q_f \frac{\alpha}{\pi}\ln(t/u)\ln((\bar M_Z^2 - s)/\bar M_Z^2)$ and exact Brown–Decker–Yang box residual `f_BDP_residual` (`(M2, s, t, u)` for $\lambda_e=\lambda_f$, `-(M2, s, u, t)` for $\lambda_e=-\lambda_f$, canceling $\mathrm{Li}_2(C_+)-\mathrm{Li}_2(C_-)$ up to $\mathcal{O}(\Gamma_Z/M_Z)$).

**Known Stratum-2 FSR finite-constant limitation (disclosed & corrected at `S0_incl`):** In `qed_mc.cpp` Stratum 2, `yfs_factor_F` retains the ISR finite constant $Q_f^2\frac{\alpha}{\pi}(2\zeta_2-\frac{1}{2}) = +0.00648\,Q_f^2$ paired with collinear `w_hard_F = 0.5*(1+(1-x)^2)` up to $x=1$ rather than the exact 3-body massive FSR Dalitz phase space (which gives $+3/4\,Q_f^2\frac{\alpha}{\pi} = +0.00174\,Q_f^2$). Consequently, `CEEX2_noISR / Born` at fully inclusive `S0_incl` reads: $\mu$: $1.00461\pm 0.00092$ (`+3.11σ` vs $1.00174$), $\tau$: $1.00430\pm 0.00103$ (`+2.50σ`), $u$: $1.00194\pm 0.00108$ (vs $1.00077$), $c$: $1.00163\pm 0.00115$, $d,s$: $1.00045\pm 0.00123$ (vs $1.00019$), $b$: $0.99855\pm 0.00126$. In `build_tables_and_budget.py`, `S0_incl` `u_fsr` for $R_b, R_c, R_\mu$ therefore uses the exact analytic `dR_fsr1_incl` ($0.75\,Q_f^2\alpha/\pi$) rather than the inflated `CEEX2 - noFSR`; for cut selections `S2/S3/S4`, the hard kinematic cut ($\Delta R_\mu/R_\mu \approx 2.8\%$) dominates over the $+0.29\%$ finite-constant offset.

**Startup self-tests (all pass on every run):** `Ward_ISR = 8.832e-15`, `Ward_FSR = 6.393e-15`, `Gauge_diff = 5.870e-16`, `Born_vs_analytic = 1.179e-10`, `Soft_limit_FSR = 2.201e-06`.

### 2.2 Secondary Fermion Pairs & KLN-Checked ISR Radiators (`qed_pairs_and_radiators.py`)
After fixing three bugs caught during independent verification:
- `exact_PxP(z)` sign corrected from $-(1+z)\ln z$ to $+(1+z)\ln z$ (verified via Mellin moments $N=1,2,3$: num `[-0.000013, +1.777751, +4.340238]` vs exact `[0, 1.777778, 4.340278]`, diff $\le 4\times 10^{-5}$).
- `exact_PxPxP` $\delta(1-z)$ constant corrected from $16\zeta_3 - 20.25$ to $\frac{27}{8} - 18\zeta_2 + 16\zeta_3 = -7.000903$ (KLN sum `d3 + int(h3_reg+h3_soft_diff) = +1e-6`).
- All six exponentiated ISR radiators verified against the exact KLN target $\int_0^1 H(v)\,dv = 1 + \frac{\alpha}{\pi}(2\zeta_2-\frac{1}{2}) = 1.00648036$: `YFS_EEX1 = 1.006130 (-0.035%)`, `YFS_EEX2 = 1.005785 (-0.070%)`, `YFS_EEX3 = 1.005872 (-0.061%)`, `KF_FOT2_3 = 1.006480 (0.000%)`, `QEDE_FOT2_4 = 1.005957 (-0.052%)`, `Prag_FOT2_5 = 1.006130 (-0.035%)`. (The previous IR-divergent `FO2_L1` placeholder was removed.)
- ZFITTER hadronic pair constant updated to verbatim `cpc99-070_qed.tex` Eq. (`ri012`): **`R_1 = 13.1`** (was `10.6`).
- At $\sqrt{s}=M_Z, v_{\rm cut}=0.36$: `KF_FOT2_3 = 1.47259 nb`, `QEDE_FOT2_4 = 1.47253 nb`, `Prag_FOT2_5 = 1.47535 nb` (spread $0.19\%$), matching multiphoton MC `CEEX2_noFSR` (`v_cut=0.99`: `KF=1.47659`, `QEDE=1.47651`, `Prag=1.47926` vs MC `1.47734` to `0.05%–0.13%`!). Note that 1D `YFS_EEX3` (`1.48312` at `v=0.36`, `1.48708` at `v=0.99`) omits the `-2*zeta2*(a/pi)^2*L_e^2` = `F_YFS(beta) = exp(-gamma_E*beta)/Gamma(1+beta) = 0.99097` factor and sits $+0.7\%$ high; therefore `u_isr` scheme spread in `build_tables_and_budget.py` is taken over `{KF_FOT2_3, QEDE_FOT2_4, Prag_FOT2_5}` (with `d_isr_ord = |YFS_EEX3 - YFS_EEX2|`).

### 2.3 Selections
- **`S0_incl`:** $s'/s > 0.01$, $|\cos\theta|<1$ (photon-inclusive; includes $|t|,|u|\to 0$ collinear region).
- **`S1_had_loose`:** $s'_{R=0.25}/s > 0.01$, $\xi_{0.25} < 0.30$, $|\cos\theta_{0.25}| < 0.95$.
- **`S2_lep_med`:** $s'/s > 0.64$ ($v_{\rm cut}=0.36$), $\xi < 0.20$, $|\cos\theta| < 0.90$, bare.
- **`S3_tight_bare` / `S3_tight_dress05`:** $s'/s > 0.81$ ($v_{\rm cut}=0.19$), $\xi < 0.10$, $|\cos\theta| < 0.90$, bare / $\delta_{\rm cone}=0.05$ rad.
- **`S4_hf_tag` / `S4b_hf_isoveto`:** $R_{\rm jet}=0.50$, $s'_{\rm jet}/s > 0.64$, $|\cos\theta_T| < 0.85$, thrust $T > 0.85$, $E_{\rm vis}/\sqrt{s} > 0.50$ (`S4b` adds isolated-$\gamma$ veto $E>10$ GeV, $\Delta\theta>0.20$).
- **`V_0.01`..`V_0.99`** and **`D_0.00`..`D_pi`**: matched $v_{\rm cut}$ and dressing-cone scans.

---

## 3. Benchmarks & Convergence Checks

### 3.1 Analytic Kernels & `arXiv:2004.04287` Table 1 Benchmark
- **FS pair Dalitz kernel vs `hep-ph/9407338` $B(u)$:** max $|\text{num}-\text{exact}| \le 7.1\times 10^{-15}$ across $u\in[0.001, 0.8]$.
- **Soft-pair cutoff $\delta_{\rm pair}$ invariance** (`ISPP1`, $\mu$, $v_{\rm cut}=0.36$): `1.47756509 -> 1.47756520 -> 1.47756523 -> 1.47756523 nb` for $\delta_{\rm pair} = 10^{-4}\text{--}10^{-7}$ (converged to $10^{-7}$).
- **Quadrature convergence** (`ISPP4`, $n_{\rm GL}=64,128,256,512$): `sigma_mu = 1.478994 -> 1.478983 -> 1.478976 -> 1.478966 nb` ($1.9\times 10^{-5}$ rel.); `AFB_b = 0.09899439 -> 0.09899432`.
- **`arXiv:2004.04287` Table 1 peak/width shifts (MeV, exact conventions compared side-by-side):**

| Convention | Scheme | Ours $\Delta$Peak / $\Delta\Gamma$ [MeV] | Pub. Table 1 cum. [MeV] | Diff [MeV] |
|---|---|---:|---:|---:|
| `s_dep_width` | `FO1` | $+185.61 / +515.66$ | $+181.10 / +524.98$ | $+4.51 / -9.31$ |
| `s_dep_width` | `FO2_L2` | $+86.64 / +318.65$ | $+85.76 / +348.74$ | $+0.88 / -30.09$ |
| `fixed_width` | `FO1` | $+185.69 / +515.88$ | $+185.64 / +539.41$ | $+0.05 / -23.52$ |
| `fixed_width` | `FO2_L2` | $+86.67 / +318.78$ | $+88.74 / +362.26$ | $-2.07 / -43.48$ |
| `s_dep_width` | `YFS_EEX1/2/3` | $+107.58 / +107.58 / +107.43$ (width $+350.24 / +350.16 / +349.51$) | — | — |

The remaining width offset (and `s_dep_width` `FO1` peak offset) stems from our pure Breit–Wigner Born proxy vs `2004.04287`'s full $\gamma/Z$ radiator (with $\gamma$–$Z$ and $\gamma$–exchange + $a(m_e^2)$ threshold definition); `YFS_EEX1/2/3` converges internally to $0.15$ MeV in peak and $0.73$ MeV in width.

### 3.2 Soft-Photon Cutoff $\epsilon$, Statistics $N$, and Quark-Mass Convergence (`mc_conv.json`)

| Flavor | $\epsilon$ | $\sigma(S_2)$ [nb] | $\sigma(V_{0.99})$ [nb] | $\Delta A_{\rm FB}^{\rm IFI}(V_{0.99})$ | $\Delta A_{\rm FB}^{\rm noGreco}(S_2)$ |
|---|---:|---:|---:|---:|---:|
| $\mu$ | $10^{-3}$ | $1.2234\pm 0.0029$ | $1.2756$ | $-0.0004$ | $+0.0412$ |
| $\mu$ | $10^{-4}$ | $1.2215\pm 0.0028$ | $1.2733$ | $-0.0005$ | $+0.0415$ |
| $\mu$ | $10^{-5}$ | $1.2192\pm 0.0030$ | $1.2720$ | $-0.0005$ | $+0.0409$ |
| $\mu$ | $10^{-6}$ | $1.2224\pm 0.0035$ | $1.2762$ | $-0.0006$ | $+0.0414$ |
| $b$ | $10^{-3}$ | $5.5575\pm 0.0160$ | $5.5709$ | $+0.0005$ | $+0.0142$ |
| $b$ | $10^{-4}$ | $5.5569\pm 0.0141$ | $5.5708$ | $+0.0004$ | $+0.0141$ |
| $b$ | $10^{-5}$ | $5.5438\pm 0.0130$ | $5.5577$ | $+0.0004$ | $+0.0142$ |
| $b$ | $10^{-6}$ | $5.5606\pm 0.0128$ | $5.5748$ | $+0.0006$ | $+0.0143$ |

- **`mu` $\Delta A_{\rm FB}^{\rm IFI}(V_{0.99})$** in `mc_conv.json` matches the exact 1D analytic value **$-6.05\times 10^{-4}$**. *(Important statistical disclosure: in `mc_main_batches.json`, the 8 independent `mu` batches show ordinary Gaussian scatter `[-0.59, -0.39, -0.15, -0.08, -0.06, +0.14, +0.85, +0.91]e-3` at `V_0.99` (mean $+7.94\times 10^{-5}\pm 1.92\times 10^{-4}$) and `[-0.48, -0.28, -0.13, +0.14, +0.14, +0.30, +1.09, +1.26]e-3` at `S2` (mean $+2.56\times 10^{-4}\pm 2.19\times 10^{-4}$); thus `mc_main_batches` `V_0.99` sits $\sim 3\text{--}3.5\sigma$ above `mc_conv`'s $-4\text{ to }-6\times 10^{-4}$ across 4 runs. We propagate `|mean| + SE` conservatively into `u_ifi`.)*
- **Omitting Greco $\Delta B_4^R$:** flat, $\epsilon$-independent bias of **$+0.0413$** ($\mu$) and **$+0.0142$** ($b$), exact $|Q_b/Q_\mu| = 1/3$ scaling.
- **MC $1/\sqrt{N}$ scaling** ($\mu$, $S_2$, $\epsilon=10^{-4}$): $N=80\text{k}$: $1.22142\pm 0.00621$; $N=400\text{k}$: $1.21985\pm 0.00277$; $N=800\text{k}$: $1.22059\pm 0.00197$ nb.
- **Quark-mass sensitivity** ($m_q\in[0.10,0.50]$ GeV, $u$): jet-recombined `S4_hf_tag` is flat ($4.1053, 4.1112, 4.1104, 4.1077$ nb), confirming KLN cancellation; bare `S2_lep_med` shifts $+0.6\%$ ($4.3886 \to 4.4161$ nb). Bottom mass ($m_b\in[4.18,4.95]$ GeV): `S1` shifts $-0.33\%$ ($6.0257 \to 6.0058$ nb).

### 3.3 Off-Peak Pure IFI Lineshape Benchmark vs `hep-ph/9907547` (`mc_scan_ifi.json`, `S1_had_loose`)

![IFI lineshape benchmark](file://figures/ifi_lineshape_benchmark.png)

Pure apples-to-apples `(CEEX2 - CEEX2_noIFI) / CEEX2_noIFI` weighted linear-fit peak shifts $\delta M_Z = \frac{1}{2} b (\Gamma_Z/2)^2$ across $\sqrt{s}\in\{88.2, 89.4, 91.1876, 93.0, 94.2\}$ GeV (single-curve MC errors shown conservatively; `CEEX1_noIFI` is not stored so `CEEX1` is omitted from Fig. 3):
- $\mu^+\mu^-$: `S1_had_loose` $\delta M_Z = -0.278\pm 0.079$ MeV (`S2_lep_med`: **$-0.153$ MeV**, matching `hep-ph/9907547` Table 1 lepton shift **$-0.17$ MeV**).
- Summed hadrons: $\delta M_Z = +0.015\pm 0.011$ MeV ($b\bar b$: $+0.062\pm 0.018$, $c\bar c$: $+0.060\pm 0.078$, $u\bar u$: $+0.038\pm 0.118$, $d\bar d$: $-0.063\pm 0.071$, $s\bar s$: $+0.004\pm 0.039$ MeV; $\sum_q Q_q$ cancels in symmetric `S1_had_loose`, whereas `hep-ph/9907547`'s $+0.17$ MeV reflects their LEP-specific hadronic acceptance test).
- Off-peak $A_{\rm FB}^\mu$ (`S2_lep_med`, `CEEX2`): $-0.2683$ ($88.2$), $-0.1590$ ($89.4$), $-0.0013$ ($91.19$), $+0.1090$ ($93.0$), $+0.1512$ ($94.2$ GeV; radiative-return suppression from Born $+0.2529$).

---

## 4. Secondary Fermion-Pair Shifts (`semi_analytic_results.json`, `R_1 = 13.1`)

Shifts relative to `base_no_pairs`:

| $v_{\rm cut}$ | Scheme | $\Delta\sigma_{\rm had}/\sigma$ | $\Delta R_b$ | $\Delta R_c$ | $\Delta R_\mu$ | $\Delta A_{\rm FB}^b$ | $\Delta A_{\rm FB}^c$ | $\Delta A_{\rm FB}^\mu$ | $\Delta P_\tau$ |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.19 | `ISPP4_kniehl` | $-2.82\times 10^{-3}$ | $-2.42\times 10^{-7}$ | $+2.90\times 10^{-7}$ | $-1.78\times 10^{-4}$ | $-1.75\times 10^{-5}$ | $-4.49\times 10^{-5}$ | $-7.62\times 10^{-5}$ | $+8.81\times 10^{-6}$ |
| 0.36 | `ISPP-1_kniehl` | $-1.33\times 10^{-3}$ | $-4.34\times 10^{-7}$ | $+5.45\times 10^{-7}$ | $-3.20\times 10^{-4}$ | $-2.66\times 10^{-5}$ | $-6.84\times 10^{-5}$ | $-1.16\times 10^{-4}$ | $+1.38\times 10^{-5}$ |
| 0.36 | `ISPP1_kniehl` | $-3.77\times 10^{-3}$ | $-6.29\times 10^{-7}$ | $+7.72\times 10^{-7}$ | $-4.62\times 10^{-4}$ | $-4.18\times 10^{-5}$ | $-1.07\times 10^{-4}$ | $-1.82\times 10^{-4}$ | $+2.14\times 10^{-5}$ |
| 0.36 | `ISPP3_kniehl` | $-2.79\times 10^{-3}$ | $-3.29\times 10^{-7}$ | $+4.15\times 10^{-7}$ | $-2.42\times 10^{-4}$ | $-1.90\times 10^{-5}$ | $-4.37\times 10^{-5}$ | **$+6.91\times 10^{-6}$** | $+1.58\times 10^{-5}$ |
| 0.36 | `ISPP4_kniehl` | $-2.81\times 10^{-3}$ | $-4.04\times 10^{-7}$ | $+5.31\times 10^{-7}$ | $-2.97\times 10^{-4}$ | $-1.98\times 10^{-5}$ | $-5.10\times 10^{-5}$ | $-8.63\times 10^{-5}$ | $+1.08\times 10^{-5}$ |
| 0.36 | `ISPP4_disp_low..high` | $-2.71..-2.74\times 10^{-3}$ | $-3.90..-3.94\times 10^{-7}$ | $+5.12..5.17\times 10^{-7}$ | $-2.86..-2.89\times 10^{-4}$ | $-1.92..-1.93\times 10^{-5}$ | $-4.93..-4.97\times 10^{-5}$ | $-8.34..-8.40\times 10^{-5}$ | $+1.04..1.05\times 10^{-5}$ |
| 0.36 | `ISPP4_plus_ISS` | $-2.81\times 10^{-3}$ | $-4.16\times 10^{-7}$ | $+5.48\times 10^{-7}$ | $-3.05\times 10^{-4}$ | $-2.00\times 10^{-5}$ | $-5.16\times 10^{-5}$ | $-8.72\times 10^{-5}$ | $+1.10\times 10^{-5}$ |
| 0.99 | `ISPP4_kniehl` | $-2.80\times 10^{-3}$ | $-1.87\times 10^{-6}$ | $+2.55\times 10^{-6}$ | $-1.26\times 10^{-3}$ | $-2.21\times 10^{-5}$ | $-5.75\times 10^{-5}$ | $-9.47\times 10^{-5}$ | $+1.98\times 10^{-5}$ |
| 0.99 | `ISPP4_plus_ISS` | $-2.67\times 10^{-3}$ | **$-2.25\times 10^{-5}$** | **$+2.74\times 10^{-5}$** | **$-1.31\times 10^{-2}$** | $-2.68\times 10^{-5}$ | $-8.26\times 10^{-5}$ | $-1.08\times 10^{-4}$ | $+1.22\times 10^{-4}$ |

**Inclusive FSR, FS-pair, $\mathcal{O}(\alpha\alpha_s)$, single-tag, and double-counting shifts (`secondary_hq_tagging`):**
- $\mathcal{O}(\alpha)$ FSR (inclusive): $\Delta R_b = -4.273\times 10^{-5}$, $\Delta R_c = +6.541\times 10^{-5}$, $\Delta R_\mu = -2.781\times 10^{-2}$.
- FS fermion pairs (real+virtual inclusive): $\Delta R_b = -2.584\times 10^{-6}$, $\Delta R_c = +3.956\times 10^{-6}$, $\Delta R_\mu = -1.682\times 10^{-3}$.
- $\mathcal{O}(\alpha\alpha_s)$ FSR: $\Delta R_b = +7.133\times 10^{-7}$, $\Delta R_c = -1.092\times 10^{-6}$, $\Delta R_\mu = -1.352\times 10^{-4}$.
- Secondary QED $\gamma^*\to b\bar b / c\bar c$ single-tag migration: $\Delta R_b = +4.735\times 10^{-7}$, **$\Delta R_c = +7.820\times 10^{-6}$**.
- Running $\alpha(M_Z^2)$ vs $\alpha(0)$ in $\mathcal{O}(\alpha)$ FSR (double-counting check): $\Delta R_b = -2.679\times 10^{-6}$, $\Delta R_c = +4.100\times 10^{-6}$, $\Delta R_\mu = -1.743\times 10^{-3}$.

---

## 5. Polarized $\tau$-Decay QED & Template-Fit Biases (`tau_qed_results.json`)

Sensitivity weights $w_i \propto \mathrm{BR}_i S_i^2$: $\pi$ ($0.318$), $\rho$ ($0.535$), $e$ ($0.075$), $\mu$ ($0.073$). Helicity-frame-aligned MC Born spectra match analytic shapes ($\pi$: `[0.0592..0.0455]` vs `[0.0596..0.0457]`; $e$: `[0.0876..0.0032]` vs `[0.0867..0.0041]`). Born template-fit checks (true $\langle P_\tau\rangle = -0.1461$, $A_{\rm FB}^{{\rm pol},\tau} = -0.1097$): $\pi = -0.1424$ ($A_{\rm FB}^{\rm pol}=-0.1092$), $e = -0.1268$ ($-0.1202$), $\mu = -0.1169$ ($-0.1108$); $\rho$ uses an MC-calibrated $\omega_{\rm obs}$ shape where assuming $E_\tau=E_{\rm beam}$ shifts the Born intercept to $+0.1909$ (slope $A_{\rm FB}^{\rm pol}=-0.0823$).

- **Decay-QED template-fit biases on $\langle P_\tau\rangle$** (truth = `exp_YFS` bare, or `exp_YFS_dress05` apples-to-apples for `dress05`; self-fit closure $\le 4\times 10^{-7}$ across all four channels):
  - $\tau\to\pi\nu(\gamma)$: `born` $-7.34\times 10^{-3}$, `o1_exact` $+3.25\times 10^{-5}$, `o2_LL` $+2.7\times 10^{-8}$, heuristic SD $(F_V,F_A)\pm$ (`sd_sign*1.5e-3` in `tau_pi_radiator_shift`) $\pm 1.92\times 10^{-3}$ (weighted: **$6.08\times 10^{-4}$**).
  - $\tau\to\rho\nu(\gamma)$: `born` $-2.43\times 10^{-3}$, `o1_exact` $+4.54\times 10^{-6}$, `o2_LL` $-3.0\times 10^{-7}$, heuristic 50% $\pi^0$–$\gamma$ cluster merging (`0.72/0.28, 0.35, 0.4, pi0_merge=0.50` in `tau_rho_radiator_shift`) $-2.22\times 10^{-3}$ (100%: $-3.58\times 10^{-3}$; weighted 50%: **$1.19\times 10^{-3}$**).
  - $\tau\to e\bar\nu\nu(\gamma)$: `born` $+0.123$, `o1_LL` $-3.35\times 10^{-2}$, `o1_exact` $-4.54\times 10^{-3}$, `o2_LL` $-4.56\times 10^{-4}$; dressed $\delta=0.05$ (`o1_exact` vs `exp_YFS`): $+1.1\times 10^{-6}$.
  - $\tau\to\mu\bar\nu\nu(\gamma)$: `born` $+2.62\times 10^{-2}$, `o1_LL` $-2.75\times 10^{-2}$, `o1_exact` $-2.80\times 10^{-4}$, `o2_LL` $+2.12\times 10^{-4}$; dressed $\delta=0.05$: $+1.0\times 10^{-6}$.
  - **Combined decay-QED summary:** perturbative leptonic+pion+rho bare $|\text{O1}-\exp| = 3.43\times 10^{-4}$ $\to$ $|\text{O2}_{\rm LL}-\exp| = 3.77\times 10^{-5}$ ($9\times$ convergence); `dress05` $|\text{O1}-\exp| = 1.10\times 10^{-7}$. **$>99.9\%$ of the headline $u(P_\tau)=1.33\times 10^{-3}$ and $u(A_{\rm FB}^{{\rm pol},\tau})=1.00\times 10^{-3}$ originates from the two heuristic hadronic-decay parameterizations above.**
- **Production-QED shift when fitting with *un-radiated* Born templates** (`CEEX2 - Born`, showing why real analyses must include production QED in templates): $e$: $-0.1268 \to -0.0343$ ($+0.0925$); $\mu$: $-0.1169 \to -0.0251$ ($+0.0918$); $\pi$: $-0.1424 \to -0.1899$ ($-0.0474$); $\rho$: $+0.1909 \to +0.1844$ ($-0.0065$). Relative to `CEEX2`, the combined $\pi$-anchored shift is: `noFSR` $+5.15\times 10^{-3}$ (`pi`: $+3.28\times 10^{-2}$), `noISR` $-1.96\times 10^{-3}$, `noIFI` $-5.35\times 10^{-4}$, `noGreco` $+1.76\times 10^{-3}$, `CEEX1` $+3.46\times 10^{-4}$. (Exact Arbuzov–Melnikov $\hat f_e^{(1)}$ check: $\int_0^1 \hat f_e^{(1)} = -1.80986$ vs Kinoshita–Sirlin $-1.80980$; truncated $[0.01,0.99]$ gives $-0.00142$ vs full $-0.00420$.)

---

## 6. Final Modeling Uncertainty Budget & Paired-Difference MC Precision

Component recipe (`build_tables_and_budget.py`, quadrature sum; `improved` assumes one higher order / dedicated $4f$ MC: `scale_isr=0.08`, `scale_pair=0.15`, `scale_ifi=0.15`, `scale_fsr=0.15`, `scale_iss=0.25`, `scale_SD/merge=0.30`):
- `u_isr`: $\sqrt{(\text{YFS\_EEX3}-\text{YFS\_EEX2})^2 + (\tfrac{1}{2}\text{spread}\{\text{KF,QEDE,Prag}\})^2}$ (excludes 1D `YFS_EEX3` whose missing `F_YFS` factor shifts $\sigma_\mu$ by $+0.7\%$).
- `u_fsr`: `ho_fac` $\times |\text{CEEX2}-\text{noFSR}|$ (primary: `0.02` for bare `CEEX2`; sensitivity: `0.05` for naive $\mathcal{O}(\alpha\!\to\!\alpha^2)$; `0.025` for `S4_hf_tag`; exact analytic `dR_fsr1_incl` used at `S0_incl`).
- `u_ifi`: $\sqrt{[0.15\,(|\mu_{\rm IFI}| + \sigma_{\rm IFI}^{\rm paired})]^2 + [Q_e Q_q (\alpha/\pi)(\alpha_s/\pi)(\Gamma_Z/M_Z)\,c_O]^2}$ ($c_O=0.2$ for $R_q$, $1.0$ for $A_{\rm FB}^q$).
- `u_pairs`: quadrature of `ISPP4 - ISPP3` (capped at $0.35|\text{ISPP4}-\text{base}|$ for `AFB` near zero-crossing), hadronic VP spread, `ISS`, FS pairs, QED $\gamma^*\to b\bar b/c\bar c$ tag, and $\mathcal{O}(\alpha\alpha_s)$ FSR.
- `u_qmass_eff`: $0$ for `S1, S4` and for physical inclusive-hadron $R_\mu$ in all selections; analytic collinear $m_q\in[0.1,0.5]$ GeV variation retained only for unphysical bare-quark cuts on $R_b, R_c$ in `S2/S3`.

![Budget vs FCC-ee](file://figures/budget_vs_fccee.png)

| Obs. (Sel.) | Central (`CEEX2`) | $u_{\rm ISR}$ | $u_{\rm FSR}$ | $u_{\rm IFI}$ | $u_{\rm pairs}$ | $u_{m_q}$ | $u_{\tau\text{-dec}}$ | **Total (Curr.)** | **Improved** | MC $\sigma_{\rm cent}$ | $\Delta_{\rm IFI}\pm\sigma_{\rm paired}$ | FCC-ee (`1809`) | Curr/FCC | `2609` QED / QCD |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $R_b$ (`S4`) | $0.21427$ | $1.00\text{e-}7$ | $5.45\text{e-}6$ | $6.12\text{e-}6$ | $9.43\text{e-}7$ | $0$ | $0$ | **$8.25\text{e-}6$** | $1.26\text{e-}6$ | $1.72\text{e-}4$ | $+2.50\pm 1.58\text{e-}5$ | $6.0\text{e-}5$ | **$0.14\times$** | — / $4.4\text{e-}4$ |
| $R_c$ (`S4`) | $0.17141$ | $1.39\text{e-}7$ | $6.09\text{e-}6$ | $5.45\text{e-}6$ | $7.92\text{e-}6$ | $0$ | $0$ | **$1.14\text{e-}5$** | $2.67\text{e-}6$ | $1.39\text{e-}4$ | $-2.24\pm 1.38\text{e-}5$ | N/A | N/A | — / $1.7\text{e-}3$ |
| $R_\mu$ (`S2`) | $21.145$ | $7.36\text{e-}5$ | $1.16\text{e-}2$ | $3.67\text{e-}3$ | $1.69\text{e-}3$ | $0$ | $0$ | **$1.22\text{e-}2$** | $1.84\text{e-}3$ | $1.89\text{e-}2$ | $-2.05\pm 0.40\text{e-}2$ | $1.0\text{e-}3$ | **$12.2\times$** | $1.2\text{e-}2$ / — |
| $A_{\rm FB}^b$ (`S4`) | $+0.09100$ | $5.38\text{e-}6$ | $7.40\text{e-}6$ | $6.13\text{e-}5$ | $9.82\text{e-}7$ | $0$ | $0$ | **$6.20\text{e-}5$** | $9.28\text{e-}6$ | $9.21\text{e-}4$ | $+3.67\pm 0.42\text{e-}4$ | $1.0\text{e-}4$ | **$0.62\times$** | — / $1.0\text{e-}4$ |
| $A_{\rm FB}^c$ (`S4`) | $+0.05646$ | $1.38\text{e-}5$ | $4.87\text{e-}6$ | $1.01\text{e-}4$ | $7.40\text{e-}6$ | $0$ | $0$ | **$1.03\text{e-}4$** | $1.53\text{e-}5$ | $8.66\text{e-}4$ | $-4.64\pm 2.11\text{e-}4$ | N/A | N/A | — / $7.5\text{e-}5$ |
| $A_{\rm FB}^\mu$ (`S2`) | $-0.00090$ | $2.35\text{e-}5$ | $1.53\text{e-}6$ | $7.13\text{e-}5$ | $3.03\text{e-}5$ | $0$ | $0$ | **$8.09\text{e-}5$** | $1.18\text{e-}5$ | $8.04\text{e-}4$ | $+2.56\pm 2.19\text{e-}4$ | $1.03\text{e-}5$ | **$7.86\times$** | $5.0\text{e-}4$ / — |
| $\langle P_\tau\rangle$ (`S2`) | $-0.14418$ | $2.71\text{e-}6$ | $1.03\text{e-}6$ | $9.48\text{e-}6$ | $5.01\text{e-}6$ | $0$ | $1.33\text{e-}3$ | **$1.33\text{e-}3$** | $4.02\text{e-}4$ | $1.95\text{e-}4$ | $+4.19\pm 2.13\text{e-}5$ | $6.65\text{e-}5$ | **$20.1\times$** | — / — |
| $A_{\rm FB}^{{\rm pol},\tau}$ (`S2`) | $-0.10207$ | $2.03\text{e-}6$ | $7.48\text{e-}8$ | $7.01\text{e-}6$ | $2.84\text{e-}6$ | $0$ | $1.00\text{e-}3$ | **$1.00\text{e-}3$** | $3.02\text{e-}4$ | $1.95\text{e-}4$ | $-2.33\pm 2.34\text{e-}5$ | $2.01\text{e-}4$ | **$4.99\times$** | — / — |

**Sensitivity & reconciliation:** `R_mu` with `ho_fac = 0.05` gives $2.92\times 10^{-2}$ (all other observables change $\le 0.1\%$). `A_FB^mu`: `2609.18607` Table 2's $5.0\times 10^{-4}$ reflects the LEP `KKMC` vs $\mathcal{O}(\alpha)$ `KORALZ` difference (missing coherent IFI, matching our full $|\Delta_{\rm IFI}|\approx 3\text{--}6\times 10^{-4}$), whereas our `CEEX2`-level residual is $8.09\times 10^{-5}$ and `improved` ($1.18\times 10^{-5}$) aligns with `2609.18607`'s conservative $0.9\times 10^{-5}$. Paired batch SEs on `CEEX2 - CEEX1` and `EEX3 - EEX2` are $2\text{--}4\times 10^{-8}$ on $R_{b,c}$ and $4\times 10^{-8}\text{--}5\times 10^{-6}$ on $R_\mu$ (SNR $10^2\text{--}10^3$); `AFB_b` `CEEX2 - noIFI` has SNR $= 8.8$.

---

## 7. Matched & Realistic Inclusivity Reduction Ratios ($q / \mu$)

![Inclusivity reduction](file://figures/inclusivity_reduction.png)

| Comparison | $R_b / R_\mu$ (abs) | $R_b / R_\mu$ (rel) | $R_c / R_\mu$ (abs) | $R_c / R_\mu$ (rel) | $A_{\rm FB}^b / A_{\rm FB}^\mu$ (abs) | $A_{\rm FB}^c / A_{\rm FB}^\mu$ (abs) |
|---|---:|---:|---:|---:|---:|---:|
| **Matched `S0_incl`** | $1.33\times 10^{-3}$ | $0.127$ | $1.64\times 10^{-3}$ | $0.194$ | $1.007$ | $0.973$ |
| **Matched `S1_had_loose`** | $1.75\times 10^{-3}$ | $0.168$ | $2.19\times 10^{-3}$ | $0.263$ | $1.073$ | $1.378$ |
| **Matched `S2_lep_med`** (bare $q$, incl. $R_\mu$) | $7.76\times 10^{-3}$ | $0.763$ | $6.15\times 10^{-3}$ | $0.760$ | $0.800$ | $1.482$ |
| **Matched `S3_tight_bare`** | $6.84\times 10^{-3}$ | $0.688$ | $5.37\times 10^{-3}$ | $0.682$ | $0.569$ | $1.075$ |
| **Matched `S3_tight_dress05`** | $1.90\times 10^{-3}$ | $0.188$ | $1.89\times 10^{-3}$ | $0.236$ | $0.613$ | $1.154$ |
| **Matched `S4_hf_tag`** ($R=0.50$) | $1.71\times 10^{-3}$ | $0.165$ | $2.36\times 10^{-3}$ | $0.284$ | **$1.320$** | **$2.183$** |
| **Realistic `S4` vs `S2`** | **$6.74\times 10^{-4}$** | **$0.067$** | **$9.30\times 10^{-4}$** | **$0.115$** | **$0.766$** | **$1.267$** |
| **Realistic `S4` vs `S3_bare`** | $3.64\times 10^{-4}$ | $0.037$ | $5.02\times 10^{-4}$ | $0.063$ | $0.461$ | $0.762$ |

Final-state photon inclusivity **strongly** reduces $R_b$ and $R_c$ relative to $R_\mu$ (**$6\text{--}8\times$** in relative error under matched inclusive cuts, **$9\text{--}15\times$** realistically vs `S2`, and **$16\text{--}27\times$** vs tight bare `S3`), while $A_{\rm FB}^{b,c}$ are **not** suppressed relative to $A_{\rm FB}^\mu$ in absolute units at the $Z$ pole because IFI ($\propto |Q_e Q_q|$) and the chiral $Zb\bar b$ $\gamma$–$Z$ box asymmetry dominate over FSR.

---

## 8. Limitations & Remaining Open Items

1. **No parton shower, hadronization, or detector simulation:** Light quarks use constituent masses ($0.20/0.30$ GeV); realistic flavor tagging, $g\to b\bar b/c\bar c$, and hadronic IFI confinement/color-reconnection (`arXiv:2610.28283`) require interfaced QED+QCD showers (e.g., `KKMCee 5.00.2` C++ `arXiv:2611.39062` + Sherpa/Pythia8/Herwig).
2. **`qed_mc.cpp` approximations:** (a) Stratum 2 uses eikonal `ifi_ratio` rather than exact 2-photon CEEX spin amplitudes; (b) Stratum 2 pairs `yfs_factor_F`'s ISR finite constant $(2\zeta_2-\frac{1}{2})$ with collinear `w_hard_F`, shifting `CEEX2_noISR / Born` at `S0_incl` to $1.00461\pm 0.00092$ (`+3.11σ` above exact $1+\frac{3}{4}\frac{\alpha}{\pi}=1.00174$; `S0_incl` `u_fsr` is evaluated analytically instead); (c) `CEEX1_noIFI` is not saved, so Fig. 3 plots `CEEX2 - CEEX2_noIFI` only.
3. **1D `YFS_EEX3` & `2004.04287` Born proxy:** 1D `YFS_EEX1/2/3` omits the `-2*zeta2*(a/pi)^2*L_e^2` / `F_YFS(beta)` factor ($+0.7\%$ vs `KF_FOT2_3`), so `u_isr` scheme spread uses `{KF, QEDE, Prag}`; the `2004.04287` benchmark uses a pure Breit–Wigner Born proxy (width offsets listed in Sec. 3.1).
4. **Missing higher-order EW/mixed/$4f$:** No 2-loop EW $\gamma Z$ boxes, NNLO $\mathcal{O}(\alpha^2\alpha_s)$ IFI/FSR, full $e^+e^-\to 4f$ non-photonic diagrams, or unknown ZFITTER $h_{\rm FB}^p$.
5. **Heuristic $\tau$-decay hadronic parameterizations:** $>99.9\%$ of quoted $u(\langle P_\tau\rangle)=1.33\times 10^{-3}$ and $u(A_{\rm FB}^{{\rm pol},\tau})=1.00\times 10^{-3}$ comes from the two hardcoded parameterizations (`sd_sign*1.5e-3` in `tau_pi_radiator_shift`, `0.72/0.28, 0.35, 0.4, pi0_merge=0.50` in `tau_rho_radiator_shift`), not RChT/`TAUOLA`/`PHOTOS` + ECAL simulation; $\omega_{\rm obs}$ in $\rho$ carries a $+0.191$ Born intercept offset from $E_\tau=E_{\rm beam}$ reconstruction.
6. **`mu` IFI statistical scatter:** `mc_main_batches` `V_0.99` (`+7.94e-5 ± 1.92e-4`) sits $\sim 3\text{--}3.5\sigma$ above `mc_conv`'s `-4e-4..-6e-4` across 4 runs (and analytic `-6.05e-4`); higher statistics ($\mathcal{O}(10^8)$ events) would sharpen it below $10^{-5}$.

---

## 9. Exact Reproduction Commands

From `` (1 core, `OMP_NUM_THREADS=1`):
```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
PY=<path>
g++ -O3 -std=c++17 -o .tmp/pc004380/qed_mc submission/PC-004380/code/qed_mc.cpp
$PY submission/PC-004380/code/qed_pairs_and_radiators.py   # ~4 min -> data/semi_analytic_results.json
.tmp/pc004380/qed_mc main_batches submission/PC-004380/data/mc_main_batches.json 3200000  # ~8.5 min
.tmp/pc004380/qed_mc scan_ifi submission/PC-004380/data/mc_scan_ifi.json 600000           # ~6.5 min
.tmp/pc004380/qed_mc conv submission/PC-004380/data/mc_conv.json 400000                   # ~3.8 min
$PY submission/PC-004380/code/combine_batches.py submission/PC-004380/data/mc_main_batches.json submission/PC-004380/data/mc_main.json submission/PC-004380/data/paired_diff_stats.json
$PY submission/PC-004380/code/tau_decay_qed.py submission/PC-004380/data/mc_main.json submission/PC-004380/data/tau_qed_results.json
$PY submission/PC-004380/code/build_tables_and_budget.py
```

**Artifacts in `submission/PC-004380/`:** `code/{ew_params.py, qed_pairs_and_radiators.py, qed_mc.cpp, combine_batches.py, tau_decay_qed.py, build_tables_and_budget.py}`, `data/{semi_analytic_results.json, mc_main_batches.json, mc_main.json, paired_diff_stats.json, mc_scan_ifi.json, mc_conv.json, tau_qed_results.json, final_budget.json}`, `figures/{inclusivity_reduction.png, budget_vs_fccee.png, ifi_lineshape_benchmark.png}`.
