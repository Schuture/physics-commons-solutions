# PC-015119: Parameterization and Prior Robustness of the DESI DR2 Dark-Energy History

**Verdict:** `partial` (rigorous, unified, exact-likelihood comparison across 9 two-parameter forms, 3-parameter generalized Padé, algebraic thawing, Chebyshev $N=1\text{--}5$, natural cubic splines $K=3\text{--}6$, and exact Karhunen–Loève Gaussian processes across 3 kernels and 4 hyperpriors on DESI DR2 BAO + compressed CMB + all four public Type Ia SN compilations + no-SN; **scoped to compressed early-Universe CMB priors**, leaving full Planck/ACT/SPT $C_\ell$ + lensing perturbation refits open).

---

## 1. Summary of Findings and Answer to What Is Still Open

Using a single unified background likelihood — **DESI DR2 BAO** (full $13\times 13$ covariance), **DESI DR2 CamSpec PR4 compressed early-Universe CMB prior** $(\theta_*, \omega_b, \omega_{bc})$ (arXiv:2503.14738, Eqs. 35–36; cross-checked against Planck 2018 $(R, \ell_A, \omega_b)$ from Chen, Huang & Wang 2019, arXiv:1808.05724), and **exact full-STAT+SYS $M_B$-marginalized SN Ia likelihoods** (via $G=40$ Chebyshev projection, $\le 5.8\times 10^{-8}$ error in $\chi^2$) for **Pantheon+** ($N=1590$, $z_{\rm HD}>0.01$), **DES-Dovekie** ($N=1820$), **Union3** ($N=22$ bins), **DESY5** ($N=1829$), plus **no-SN** (`DESI+CMB`) — we evaluate Bayesian evidences $\ln B_{M/\Lambda\mathrm{CDM}}$, exact crossing Bayes factors $\ln B_{\mathrm{free}/(w\ge -1)}$, posterior probabilities $P(w(0)>-1)$ and $P_{\rm cross}(z\le 1)$, crossing redshifts $z_c$, and pointwise $w(z)$ across smooth and flexible non-CPL histories. All numerical runs use Student-$t$ mixture Adaptive Importance Sampling (AIS) verified against independent tempered Sequential Monte Carlo (SMC), with every low-ESS run ($\mathrm{ESS}<200$ or $\sigma_{\ln Z}>0.10$) replaced by dual independent SMC.

Six quantitative results directly answer which features survive functional-form and prior variations:

1. **Raw box priors severely distort published Bayes factors across 2-parameter forms (by 2.1–2.2 nats); matched functional priors collapse this spread by 8–9$\times$.** Across the 7 non-JBP/non-Padé[0/1] two-parameter forms (`CPL`, `BA`, `EXP`, `LOG`, `LOGb`, `Padé-1`, `SIN`), the parameter-scale factor $|g(z=1)|$ varies by $6.95\times$ (from `0.14384` in `LOGb` to `1.00000` in `BA`). Under Li et al. 2026b's uniform box $w_0\in[-3,2], w_a\in[-8,3]$ (`arXiv:2511.22512`), $\ln B$ spans **2.07–2.24 nats** on all four SN datasets (e.g., DESY5: `+0.804` `BA` to `+2.990` `LOGb`; DES-Dovekie: `-2.805` to `-0.596`), nearly an entire Jeffreys tier. Matching the prior standard deviation of both $w(0)$ and $\Delta w(0\to 1)\equiv w(z=1)-w(0)$ (`Mz1`, $\sigma=1.0$) collapses the spread to **0.232–0.277 nats** on DES-Dovekie (`[-0.701, -0.425]`), Union3 (`[+1.225, +1.457]`), and DESY5 (`[+2.872, +3.132]`) — and `0.435` nats on no-SN (`[-1.140, -0.705]`), `1.011` nats on Pantheon+ (`[-2.473, -1.462]`, where `SIN` genuinely improves $\Delta\chi^2$ by $-1.40$ over `CPL`). Matching the $L^2([0,2])$ RMS evolution (`ML2`, $\sigma=1.0$) gives the same collapse (`0.290`–`0.511` nats except Pantheon+ `1.223`). DESI DR2's box $w_0\in[-3,1], w_a\in[-3,2], w_0+w_a<0$ also induces a **1.79–2.16 nat** spread on DESY5/Dovekie/Pantheon+ and clips `LOGb`, `JBP`, and `Padé-1`.
2. **Prior flexibility width dominates functional form by 5–12$\times$.** Sweeping the matched evolution width $\sigma\in\{0.25, 0.5, 1.0, 2.0\}$ in `CPL` swings $\ln B$ by **1.35 nats** (no-SN), **2.10 nats** (Union3), **2.68 nats** (DESY5), **3.13 nats** (DES-Dovekie: `+1.239` at $\sigma=0.25$ down to `-1.893` at $\sigma=2.0$), and **3.43 nats** (Pantheon+: `-0.062` to `-3.491`). Thus, with recalibrated `DES-Dovekie` and compressed CMB, the Bayes factor flips sign solely from prior width.
3. **Dataset-dependent dynamical evidence survives all non-parametric generalizations, and $\Delta\chi^2$ plateaus at 2 parameters.** Under hierarchical exact Karhunen–Loève GPs marginalized over $(\sigma_f, \ell_a)$ across 3 kernels (`RBF`, `Matérn-5/2`, `Matérn-3/2`) and 4 hyperpriors (`U×LogU`, `U×U`, `sf=1×LogU`, `sf=1×GIG_DESI`), marginalized $\ln B$ clusters tightly within **0.21–0.86 nats** per dataset:
   - `DESI+CMB` (no SN): **`[-0.981, -0.769]`** (weak/inconclusive, slightly favoring $\Lambda$CDM)
   - `+Pantheon+`: **`[-1.731, -1.188]`** (weakly favors $\Lambda$CDM)
   - `+DES-Dovekie`: **`[-1.041, -0.180]`** (inconclusive)
   - `+Union3`: **`[+0.785, +1.508]`** (inconclusive to weak for DDE)
   - `+DESY5`: **`[+2.422, +3.268]`** (moderate for DDE)
   Chebyshev expansions ($N=1\text{--}5$) confirm $\Delta\chi^2$ plateaus by $N=1$ (2 parameters) on `Union3` (`-13.73` to `-14.06`), `DESY5` (`-18.13` to `-18.39`), and `DES-Dovekie` (`-11.19` to `-11.37`), with only mild gains on `no-SN` (`-7.15` to `-8.89`) and `Pantheon+` (`-8.85` to `-10.70`), so $\ln B$ drops by ~1.2–1.5 nats per extra mode. Generalized 3-parameter Padé improves $\Delta\chi^2$ by **$\le 0.03$ over `CPL` ($b=0$) for $b\in[0,5]$** ($b=2.19\text{--}2.42\pm 1.45\text{--}1.51$), and by **$-0.03$ (`no-SN`), $-0.13$ (`Union3`), $-0.21$ (`DESY5`), $-0.34$ (`DES-Dovekie`), and $-0.97$ (`Pantheon+`, peaking at $b=-0.8$, $\Delta\chi^2=-8.57$ vs. `CPL` $-7.59$) when extended to $b\in[-0.8,5]$** ($b=1.54\text{--}1.94\pm 1.64\text{--}1.74$), showing that $b$ is weakly constrained and high-$z$ saturation is indistinguishable from `CPL` on current data except for a modest low-$z$ bending gain on `Pantheon+`.
4. **What is stable vs. unstable in $w(z)$:**
   - **Most stable quantitative quantities:** $w(z=0.2)$ and $w(z=0.7)$. Across all 13 smooth models (`CPL`, `BA`, `JBP`, `EXP`, `LOGb`, `Padé-1`, `Padé[0/1]`, `SIN`, `Cheb3`, `Cheb4`, `Spl4_rw`, `GP_RBF_0.4`, `GP_RBF_1.0`), posterior medians stay within **0.02–0.04**: $w(0.2)\in[-0.86,-0.84]$ (Union3), $[-0.92,-0.89]$ (DESY5), $[-0.95,-0.92]$ (DES-Dovekie); $w(0.7)\in[-1.11,-1.07]$ (Union3), $[-1.10,-1.07]$ (DESY5, DES-Dovekie). Even an oscillatory unregularized 6-knot spline (`Spl6_iid`), which flips $w(0.2)$ below $-1$ (`-1.16` DESY5, `-1.19` Dovekie, `-1.00` Union3) and pulls $w(0)$ to `-0.14` to `-0.31`, leaves **$w(0.7)\le -1.08$** (`-1.08` DESY5/Dovekie, `-1.15` Union3).
   - **Unstable/ansatz-dependent quantities:** $w(0)$ and the crossing redshift $z_c$. Across 2-parameter forms alone, median $w(0)$ shifts by **0.12–0.44** (e.g., DESY5: `-0.68` `JBP` to `-0.83` `SIN`; no-SN: `-0.32` `JBP` to `-0.76` `Padé[0/1]`), and $z_c$ shifts by **0.17–0.19** (`DESY5`: `0.330` `JBP` to `0.519` `SIN`; `DES-Dovekie`: `0.300` to `0.469`; `Union3`: `0.355` to `0.544`; `Pantheon+`: `0.295` to `0.471`).
   - **Flexibility collapse of $P(w(0)>-1)$ and $P_{\rm cross}(z\le 1)$:** In 2-parameter forms, $P(w(0)>-1)\ge 0.95$ and $P_{\rm cross}(z\le 1)\ge 0.91$ on every dataset. Under hierarchical GP, these remain high on `DESY5` (`0.969–0.996` / `0.958–0.989`), `DES-Dovekie` (`0.935–0.985` / `0.922–0.974`), and `Union3` (`0.923–0.993` / `0.919–0.988`), but drop to `0.747–0.946` (`no-SN`) and `0.732–0.921` (`Pantheon+`). Under unregularized Chebyshev $N=4\text{--}5$ ($\sigma_w=1, \alpha=0$), $P(w(0)>-1)$ collapses to **`0.403`** (`no-SN`, $N=5$) and **`0.355–0.393`** (`Pantheon+`, $N=4\text{--}5$), while remaining `0.816–0.943` on `Union3`/`DESY5` and `0.814–0.891` on `DES-Dovekie`.
5. **Sharp bifurcation in phantom-crossing evidence (smooth families vs. sharp ultra-low-$z$ thawing):**
   - **Within every tested smooth/moderate-flexibility family** (`CPL`, `BA`, `JBP`, `EXP`, `LOGb`, `Padé-1`, `Cheb2`, `Cheb3`, `GP_RBF_0.5`), restricting to non-crossing $w(z)\ge -1$ on $[0,3.5]$ strongly degrades the fit (`dchi2_gain = +1.84 to +11.88`) and yields **strictly positive** $\ln B_{\mathrm{free}/(w\ge -1)}$ (`+3.86` to `+9.61` no-SN; `+1.58` to `+7.27` Pantheon+; `+2.63` to `+7.02` Dovekie; `+3.38` to `+8.31` Union3; `+2.95` to `+7.55` DESY5) and **strictly negative** $\ln B_{\mathrm{NC}/\Lambda\mathrm{CDM}}$ (`-0.885` to `-12.091`) on all 45 model$\times$dataset pairs.
   - **However**, the DESI DR2 algebraic thawing form $w(z)=-1+(1+w_0)a^p$ ($w_0\in[-1,1], p\in[0,30]$, strictly $w(z)\ge -1$, zero crossing) **beats `CPL` (`Mz1`, $\sigma=1.0$) in global $\ln B_{M/\Lambda\mathrm{CDM}}$ on every dataset** (no-SN: `-0.229` vs `-0.789`; Pantheon+: `-0.030` vs `-2.150`; DES-Dovekie: `+1.974` vs `-0.569`; Union3: `+2.501` vs `+1.376`; DESY5: **`+5.479`** vs `+3.022`). Exact probe decomposition reveals why: `Thawing_alg` achieves this by placing a sharp jump in $f_{\rm DE}(z)$ at $z\lesssim 0.1$ ($p=12\text{--}30$, peaking at $p=31.6$ when relaxed to $p\le 100$ on both DESY5 and DES-Dovekie), beating `CPL` on the **SN likelihood alone** on all four compilations (`DESY5`: `-13.82` vs `-11.45`; `Dovekie`: `-7.07` vs `-5.40`; `Union3`: `-7.35` vs `-6.82`; `Pantheon+`: `-3.24` vs `-2.71`), while **losing to `CPL` by 4.67–6.47 $\chi^2$ units on BAO+CMB** (and scoring only `-0.48` vs `-7.94` on no-SN). Thus, *the apparent requirement for phantom crossing is driven by DESI DR2 BAO+CMB and by smoothness priors excluding sharp $z\lesssim 0.1$ thawing spikes* — not by SNe alone.
6. **Baseline robustness checks:** Switching CMB compression from DESI DR2 $(\theta_*, \omega_b, \omega_{bc})$ to Planck 2018 $(R, \ell_A, \omega_b)$ shifts `CPL` $\ln B$ by only `-0.12` to `-0.18` nats across all five datasets. Setting $\sum m_\nu=0$ instead of `0.06 eV` weakens `CPL` $\ln B$ by **0.54–1.08 nats** (`none`: `-1.865` vs `-0.789`; `Pantheon+`: `-2.685` vs `-2.150`; `Union3`: `+0.596` vs `+1.376`; `DESY5`: `+2.483` vs `+3.022`; `Dovekie`: `-1.175` vs `-0.569`) — **2–4$\times$ larger** than the entire matched-prior spread across smooth 2-parameter forms. Finally, on `DESI+CMB+Pantheon+`, our unified background likelihood does **not** reproduce the anomalous `-7.3` $\chi^2$ jump between `BA` (`-15.2`) and `CPL` (`-7.9`) listed in Table 2 of Li et al. 2026b (`arXiv:2511.22512`); we obtain `BA = -7.78` vs `CPL = -7.59` ($\Delta = -0.19$), matching the tight clustering seen on `Union3`, `DESY5`, and `DES-Dovekie`.

---

## 2. Prior Literature and What Is New Here

We opened and read the primary source and review papers (plus earlier foundational references cited below):

- **DESI Collaboration, arXiv:2503.14738v3 (2025)** (*DESI DR2 Results II*): publishes the DESI DR2 BAO data, Table 5 $w_0w_a$CDM constraints, and Appendix A CamSpec PR4 compressed CMB prior $(\theta_*, \omega_b, \omega_{bc})$ (Eqs. 35–36), noting explicitly that full CMB lensing/late-ISW shifts $\Delta\chi^2_{\rm MAP}$ appreciably while leaving $(w_0, w_a)$ posteriors nearly unchanged.
- **Lodha et al. / DESI Collaboration, arXiv:2503.14743v2 (2025), PRD 10.1103/w4c6-1r5j**: compares `BA`, `EXP`, `LOG`, `JBP`, `CPL` on `DESI+CMB+Union3` ($\Delta\chi^2 = -17.3, -17.5, -17.6, -13.6, -17.4$; Table 2), Chebyshev $N=3$, binning, GP (`GIG(p=3,b=2)`), algebraic thawing ($w_0\in[-1,1], p\in[0,30]$, quoting $\Delta\chi^2$ and $\Delta\mathrm{DIC}$, not $\ln B$), and `PolyChord` Bayes factors for `CPL` only ($\ln B = -0.66\pm0.44$ Pantheon+, $+3.03\pm0.44$ Union3, $+4.88\pm0.44$ DESY5; Table 4).
- **Li et al. 2026b, arXiv:2511.22512v2 (2026), PDU 52, 102254**: closest prior paper comparing 6 two-parameter forms (`CPL`, `JBP`, `BA`, `EXP`, `LOGb`, `SIN`) with joint ACT+SPT+Planck + DESI DR2 + (`Pantheon+`, `Union3`, `DESY5`) using `MCEvidence` under a single raw box prior $w_0\in[-3,2], w_a\in[-8,3]$. It omits `DES-Dovekie`, Padé forms, matched functional priors, non-crossing Bayes factors, and Chebyshev/spline/GP hyperprior sweeps.
- **Popovic et al. 2026, arXiv:2511.07517v3**: introduces the recalibrated `DES-Dovekie` sample, reporting `w0=-0.803±0.054, wa=-0.72±0.21` (`3.2σ`, odds $\approx 5{:}1$ vs. $\Lambda$CDM) with full Planck+ACT+SPT + DESI DR2.
- **Settled items in `problems.json`:** Li, Mu & Zhou (`arXiv:2607.23593v2`, hierarchical GP with CC + compressed Planck + Pantheon+: $w(0)=-0.80^{+0.26}_{-0.23}$, CPL $\Delta\chi^2\sim 1$); Maqsood, Alam & Hossain (`arXiv:2608.24433`, GP with CC + DR2 BAO + SN, finding compilation-dependent mild crossing); Mouta, Sousa-Neto & Alcaniz (`arXiv:2611.41500`, exhaustive symbolic regression with compressed $\gamma_{\rm CMB}$ prior favoring $X(z)=1$ by MDL); Li et al. (`arXiv:2606.21826v2`, RAA 26, 084002 review).
- **Ong, Yallup & Handley 2026, arXiv:2603.05472v2** (`unimpeded`, full-Planck `PolyChord`): independently reports $\ln B_{w_0w_a/\Lambda\mathrm{CDM}} = -0.57\pm 0.26$ (`DESI DR2+Planck`), $-0.30\pm 0.19$ (`+DES-Dovekie`), and $+3.32\pm 0.27$ (`+DES-SN5YR`), agreeing with our compressed-CMB `CPL` (`Mz1_1.0`: `-0.789`, `-0.569`, `+3.022`) to `0.22–0.30` nats.
- **Wang, Wang & Zhang 2026, arXiv:2609.10567v2**: compares `CPL`, `BA`, `EXP`, `LOG`, `JBP` on `DESI DR2 + Planck + ACT DR6` + (`Pantheon+`, `Union3`, `DES-Dovekie`), finding $2.1\sigma\text{--}3.7\sigma$ ($\sim 3\sigma$ on `DES-Dovekie`) preference for evolving DE (without matched functional priors, non-crossing Bayes factors, or hierarchical GPs).
- **Supporting methods opened:** Chen, Huang & Wang (`arXiv:1808.05724`, Planck 2018 $(R,\ell_A,\omega_b)$ distance priors); Aizpuru, Arjona & Nesseris (`arXiv:2106.00428v2`, CLASS+HYREC-2 calibrated $z_d, z_*$ fits); Bansal & Huterer (`arXiv:2502.07185v2`, abstract read for context).

**What is new here:** (i) first unified apples-to-apples comparison across 2-param, 3-param Padé, algebraic thawing, Chebyshev $N=1\text{--}5$, cubic splines $K=3\text{--}6$, and exact KL GPs (3 kernels $\times$ 4 hyperpriors) on the **same** likelihood including **DES-Dovekie**; (ii) diagnosis and exact removal of the 2.1–2.2 nat raw box-prior distortion via matched functional-RMS priors; (iii) exact direct-SMC/AIS Bayes factors $\ln B_{\mathrm{free}/(w\ge -1)}$ contrasted against `Thawing_alg`'s BAO+CMB vs. SN probe decomposition (and $p=31.6$ peak); (iv) identification of $w(0.2)$ and $w(0.7)$ as invariant pivots versus shifting $w(0)$, $z_c$, and `Spl6_iid` sign reversal; and (v) flagging the `arXiv:2511.22512` `Pantheon+` `BA`-vs-`CPL` discrepancy on the background likelihood.

---

## 3. Data, Likelihood, and Cosmology Pipeline

All public datasets were downloaded from `CobayaSampler/bao_data` and `CobayaSampler/sn_data` (and `des-science/DES-SN5YR` for likelihood-format verification of `DES-Dovekie`):

- **DESI DR2 BAO** (`data/desi_dr2_{mean,cov}.txt`): 13 measurements ($D_V/r_d$ at $z=0.295$; $D_M/r_d, D_H/r_d$ at $z=0.510, 0.706, 0.934, 1.321, 1.484, 2.330$) with full $13\times 13$ covariance ($\lambda_{\min}=0.00579$).
- **Compressed CMB (baseline `desi25`)**: DESI DR2 CamSpec PR4 early-Universe Gaussian prior on $(\theta_*, \omega_b, \omega_{bc})$ from `arXiv:2503.14738` Eqs. (35)–(36): $\mu = (0.01041, 0.02223, 0.14208)$, $\mathbf{C}=10^{-9}\begin{pmatrix}0.006621 & 0.12444 & -1.1929\\ 0.12444 & 21.344 & -94.001\\ -1.1929 & -94.001 & 1488.4\end{pmatrix}$.
- **Compressed CMB (cross-check `chen19`)**: Planck 2018 TT,TE,EE+lowE $\Lambda$CDM distance priors $(R, \ell_A, \omega_b) = (1.7502\pm 0.0046,\, 301.471\pm 0.090,\, 0.02236\pm 0.00015)$ with correlations $r_{R,\ell_A}=0.46$, $r_{R,\omega_b}=-0.66$, $r_{\ell_A,\omega_b}=-0.33$ (`arXiv:1808.05724`, Table 1).
- **Type Ia SN (full STAT+SYS covariances, exact analytic $M_B$ marginalization):** `Pantheon+` ($1590$ SNe, $z_{\rm HD}>0.01$), `DESY5` ($1829$ SNe, `covsys + diag(MUERR_FINAL^2)`), `DES-Dovekie` ($1820$ SNe, upper-triangular `covtot_inv_000.npz` + `zHD`/`zHEL` relativistic $\mu=5\log_{10}((1+z_{\rm hel})D_M(z_{\rm hd}))+25$), and `Union3` ($22$ bins, full $22\times 22$ covariance). Because $g(z)=5\log_{10}(D_M(z)/(z\,\mathrm{Mpc}))$ is $C^\infty$ on $[0, 2.3]$, projecting the exact precision matrix $Q = C^{-1} - (C^{-1}\mathbf{1})(C^{-1}\mathbf{1})^T/(\mathbf{1}^T C^{-1}\mathbf{1})$ onto $G=40$ Chebyshev–Lobatto nodes (`build_reduced_sn.py`) compresses all 4 SN likelihoods to `<10 KB` each while matching the full uncompressed $N_{\rm SN}\times N_{\rm SN}$ $\chi^2$ to $\le 5.8\times 10^{-8}$ (Table 7).

**Flat-FLRW background and sound horizon:** Standard radiation $\omega_\gamma = 2.47282\times 10^{-5}$ ($T_{\rm CMB}=2.7255\,\mathrm{K}$), $N_{\rm eff}=3.044$, and 1 massive neutrino eigenstate $\sum m_\nu=0.06\,\mathrm{eV}$ ($\omega_\nu = \sum m_\nu/93.14$, Komatsu et al. transition matched to $\omega_\nu(1)$). Drag redshift $z_d$ uses Aizpuru, Arjona & Nesseris (2021, Eq. 14). Crucially, Aizpuru+21 Eq. (16) fits the **visibility-peak** decoupling redshift ($z_*\approx 1088.85$), which is offset by $-1.075$ from CAMB's **optical-depth $\tau(z_*)=1$** definition ($1089.92$); we use `z_star_aizpuru` for `chen19` and `z_star_tau1` = Hu & Sugiyama (1996) $-1.988$ for `desi25`, matching all three Planck 2018 Table 2 columns to $|\Delta z_*|\le 0.016$ ($|\Delta r_*|\le 0.016$ Mpc, $|\Delta r_d|\le 0.016$ Mpc; Table 7). Comoving distances use composite spectral Gauss–Legendre quadrature (`n_gl_low=36, n_gl_high=48`, max $|\Delta\chi^2|=4.0\times 10^{-9}$ vs. `(96, 128)`), achieving **36,258 evals/s** on 1 CPU core.

**Identical base priors across all models:** $\omega_b\in[0.015,0.030]$, $\omega_{bc}\in[0.10,0.20]$, $h\in[0.40,1.00]$ (uniform; cancels in all Bayes factors vs. $\Lambda$CDM). Models with extreme early DE ($\Omega_{\rm DE}(z_*)>0.2$) or $E^2(z)\le 0$ are rejected ($\chi^2=\infty$).

**Models tested** (`cosmology.py`, all analytic $\ln f_{\rm DE}$ verified against GL-128 to $\le 1.4\times 10^{-14}$):
- Baseline: $\Lambda$CDM ($w=-1$), $w$CDM ($w=w_0$).
- Two-parameter $w(a)=w_0+w_a g(a)$ with $g(1)=0$: `CPL` ($1-a$), `BA` ($(1-a)/(a^2+(1-a)^2)$), `JBP` ($a(1-a)$), `EXP` ($e^{1-a}-1$), `LOG` ($-\ln a$), `LOGb` ($-[a\ln(1+1/a)-\ln 2]$), `Padé-1` ($(1-a)/(2-a)$), `SIN` ($-[a\sin(1/a)-\sin 1]$); plus non-affine `Padé[0/1]` ($w_0/[1+w_a(1-a)]$, $w_a>-0.99$).
- Three-parameter generalized Padé: $w(a)=w_0 + w_a(1-a)/[1+b(1-a)]$ (evaluated by exact 1D trapezoidal quadrature over $b\in[0,5]$ and $[-0.8,5]$ with matched-$z=1$ 2D AIS at each $b$, fixing the curved-ridge miss flagged by SMC).
- Algebraic thawing ($w\ge -1$): $w(a)=-1+(1+w_0)a^p$ (fixed $p=1,2$ with half-normal $\sigma=0.5$, and DESI DR2 Table 1 $w_0\in[-1,1], p\in[0,30]$).
- Chebyshev polynomials ($N=1\text{--}5$): $w(z)=-1+\sum_{k=0}^N c_k T_k(x)$, $x=2z/z_{\max}-1$ ($z_{\max}=3.5$; cross-checked at $2.5$ and Gaussian taper back to $-1$), $c_k\sim\mathcal{N}(0,\sigma_w^2(1+k^2)^{-\alpha})$ with $\sigma_w\in\{0.25,0.5,1.0,2.0\}$, $\alpha\in\{0,1,2\}$.
- Natural cubic splines ($K=3\text{--}6$ uniform knots in $a\in[1/4.5,1]$): i.i.d. $\mathcal{N}(0,\sigma_w^2)$ and random-walk $\delta_0\sim\mathcal{N}(0,1), \Delta\delta_j\sim\mathcal{N}(0,\sigma_\Delta^2)$.
- Exact Karhunen–Loève GPs on $w(a)=-1+\sigma_f\sum_{j=1}^r \sqrt{\lambda_j(\ell_a)}\xi_j\psi_j(a)$, $\xi_j\sim\mathcal{N}(0,1)$: kernels `RBF`, `Matérn-5/2`, `Matérn-3/2`, 30-point grid $\sigma_f\in\{0.25,0.5,1.0,1.5,2.0\}\times\ell_a\in\{0.15,0.25,0.40,0.65,1.0,2.0\}$ (`var_tol=1e-4` for RBF/M52, `1e-3` for M32, cap $r\le 16$), plus $z$-space RBF cross-check. Marginalized over 4 hyperpriors: `U(sf)×LogU(l)`, `U(sf)×U(l)`, `sf=1×LogU(l)`, and `sf=1×GIG(p=3,b=2)` on $\ell_z=4.5\ell_a$ (DESI DR2 Eq. 30).

**Benchmark reproduction vs. DESI DR2 Table 5 (`arXiv:2503.14738`):** Comparing our **`CPL__DESI_box` posterior means** (and MAP values in parentheses) directly to DESI DR2 Table 5 posterior means: `DESI+(θ*,ωb,ωbc)` gives `Ωm=0.3510, H0=63.80±1.91, w0=-0.442±0.215, wa=-1.678±0.627` (MAP `-0.444, -1.648`) vs. `0.353±0.022, 63.7^{+1.7}_{-2.2}, -0.43±0.22, -1.72±0.64`; `+Pantheon+` gives `0.3109, 67.51±0.60, -0.849±0.056, -0.549±0.219` (MAP `-0.853, -0.523`) vs. `0.3114±0.0057, 67.51±0.59, -0.838±0.055, -0.62^{+0.22}_{-0.19}`; `+Union3` gives `0.3269, 65.95±0.84, -0.678±0.091, -1.034±0.312` (MAP `-0.686, -0.995`) vs. `0.3275±0.0086, 65.91±0.84, -0.667±0.088, -1.09^{+0.31}_{-0.27}`; and `+DESY5` gives `0.3188, 66.74±0.56, -0.761±0.059, -0.808±0.239` (MAP `-0.766, -0.779`) vs. `0.3191±0.0056, 66.74±0.56, -0.752±0.057, -0.86^{+0.23}_{-0.20}`. On `DES-Dovekie`, `CPL__DESI_box` yields `Ωm=0.3132, H0=67.32±0.55, w0=-0.815±0.057, wa=-0.673±0.234`, and $\Delta\chi^2=-10.81$ ($\sqrt{10.81}=3.29\sigma$), matching Popovic et al. (2026)'s $3.2\sigma$. On `Union3`, relative $\Delta\chi^2$ offsets vs. `CPL` (`BA +0.04, EXP -0.12, LOG -0.14, JBP +2.44`) match DESI DR2 Table 2 (`+0.1, -0.1, -0.2, +3.8`), with the uniform $\sim 3.5$ shift arising from omitted full-CMB lensing/late-ISW (`2503.14738` App. A).

---

## 4. Main Results

### Table 1: Matched-Prior vs. Raw Box-Prior Spread ($\ln B_{M/\Lambda\mathrm{CDM}}$) Across Smooth 2-Parameter Forms

Shape norms (`g(0.5)`, `g_L2([0,2])`): `CPL` `(0.5000, 0.4845)`, `BA` `(1.0000, 0.9226)`, `JBP` `(0.2500, 0.2222)`, `EXP` `(0.6487, 0.6493)`, `LOG` `(0.6932, 0.7174)`, `LOGb` `(0.1438, 0.1498)`, `Padé-1` `(0.3333, 0.3144)`, `SIN` `(0.3868, 0.4571)`, `Padé[0/1]` linearized `(0.5000, 0.4845)`. Spread below is across the 7 non-JBP/non-Padé[0/1] models (`CPL`, `BA`, `EXP`, `LOG`, `LOGb`, `Padé-1`, `SIN`):

| Dataset ($\Lambda$CDM $\chi^2_{\rm MAP}$, $\ln Z$) | `Li26_box` spread | `DESI_box` spread | `Mz1(1.0)` spread | `ML2(1.0)` spread | `CPL` $\sigma=0.25\to 2.0$ swing | `Thawing_alg` $\ln B$ ($\Delta\chi^2$) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `DESI+CMB` (no SN) (`15.196`, `-21.390`) | `[-2.415, -0.847]` (**1.569**) | `[-1.154, -0.497]` (**0.657**) | `[-1.140, -0.705]` (**0.435**) | `[-1.039, -0.749]` (**0.290**) | `-0.555` to `-1.764` (**1.354**; max `-0.410`) | **-0.229** (`-0.48`) |
| `+Pantheon+` (`1420.985`, `-724.306`) | `[-4.191, -1.950]` (**2.241**) | `[-2.927, -0.765]` (**2.161**) | `[-2.473, -1.462]` (**1.011**) | `[-2.529, -1.306]` (**1.223**) | `-0.062` to `-3.491` (**3.429**) | **-0.030** (`-3.45`) |
| `+DES-Dovekie` (`1650.304`, `-838.976`) | `[-2.805, -0.596]` (**2.210**) | `[-1.537, +0.483]` (**2.020**) | `[-0.701, -0.425]` (**0.277**) | `[-0.777, -0.266]` (**0.511**) | `+1.239` to `-1.893` (**3.132**) | **+1.974** (`-7.50`) |
| `+Union3` (`43.623`, `-35.609`) | `[-0.686, +1.389]` (**2.074**) | `[+0.581, +1.692]` (**1.111**) | `[+1.225, +1.457]` (**0.232**) | `[+1.181, +1.488]` (**0.306**) | `+2.157` to `+0.136` (**2.104**; max `+2.240`) | **+2.501** (`-7.88`) |
| `+DESY5` (`1664.689`, `-846.162`) | `[+0.804, +2.990]` (**2.186**) | `[+2.067, +3.857]` (**1.790**) | `[+2.872, +3.132]` (**0.260**) | `[+2.805, +3.210]` (**0.405**) | `+4.405` to `+1.724` (**2.681**) | **+5.479** (`-14.61`) |

*(Note: `none` `JBP__DESI_box = -2.199±0.065` and `Pade1__DESI_box = -0.595±0.059`, plus `none Thawing_alg = -0.229±0.008`, were computed with dual independent SMC `3000×2` after AIS ESS auditing. `PadeGen` yields $\ln B = -1.016/-0.989$ (no-SN), $-2.637/-2.502$ (Pantheon+), $-0.727/-0.691$ (Dovekie), $+1.078/+1.132$ (Union3), and $+2.847/+2.883$ (DESY5) for `b∈[0,5]` / `[-0.8,5]`; `b∈[0,5]` gives $\Delta\chi^2$ gain $\le 0.03$ over `CPL` ($b=2.19\text{--}2.42\pm 1.45\text{--}1.51$), while `b∈[-0.8,5]` gives gains of $-0.03$ (no-SN), $-0.97$ (Pantheon+, `-8.57` vs `-7.59`), $-0.34$ (Dovekie, `-11.15`), $-0.13$ (Union3, `-13.94`), and $-0.21$ (DESY5, `-18.21`), with $b=1.54\text{--}1.94\pm 1.64\text{--}1.74$.)*

### Table 2: Per-Model Summary Under `Mz1(1.0)` (Plus `JBP`, `Padé[0/1]`, `wCDM`)

| Dataset | Model | $\Delta\chi^2$ | $\ln B$ (`Mz1_1.0`) | $P(w_0>-1)$ | $P_{\rm cr}(z\le 1)$ | $z_c$ (med) | $w(0)$ | $w(0.2)$ | $w(0.7)$ |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `DESI+CMB` | `CPL` | `-7.94` | `-0.789` | `0.994` | `0.992` | `0.498` | `-0.51` | `-0.75` | `-1.12` |
| `DESI+CMB` | `BA` | `-8.17` | `-0.705` | `0.993` | `0.991` | `0.504` | `-0.57` | `-0.74` | `-1.13` |
| `DESI+CMB` | `JBP` | `-5.81` | `-2.017` | `0.952` | `0.944` | `0.384` | `-0.32` | `-0.79` | `-1.14` |
| `DESI+CMB` | `EXP` | `-7.84` | `-0.819` | `0.993` | `0.991` | `0.518` | `-0.58` | `-0.77` | `-1.10` |
| `DESI+CMB` | `LOGb` | `-7.69` | `-0.889` | `0.992` | `0.990` | `0.527` | `-0.63` | `-0.78` | `-1.10` |
| `DESI+CMB` | `Padé-1` | `-7.94` | `-0.836` | `0.992` | `0.989` | `0.470` | `-0.38` | `-0.75` | `-1.12` |
| `DESI+CMB` | `Padé[0/1]` | `-7.52` | `-1.795` | `0.970` | `0.961` | `0.530` | `-0.76` | `-0.86` | `-1.06` |
| `DESI+CMB` | `SIN` | `-7.25` | `-1.140` | `0.990` | `0.988` | `0.563` | `-0.73` | `-0.82` | `-1.07` |
| `DESI+CMB` | `wCDM` | `-0.52` | `-2.957` | `0.212` | `0.000` | — | `-1.03` | `-1.03` | `-1.03` |
| `+Pantheon+` | `CPL` | `-7.59` | `-2.150` | `0.997` | `0.976` | `0.381` | `-0.85` | `-0.94` | `-1.07` |
| `+Pantheon+` | `BA` | `-7.78` | `-2.075` | `0.997` | `0.980` | `0.399` | `-0.87` | `-0.93` | `-1.08` |
| `+Pantheon+` | `JBP` | `-4.98` | `-3.386` | `0.987` | `0.910` | `0.295` | `-0.83` | `-0.96` | `-1.06` |
| `+Pantheon+` | `LOGb` | `-8.37` | `-1.776` | `0.998` | `0.984` | `0.420` | `-0.87` | `-0.93` | `-1.07` |
| `+Pantheon+` | `Padé-1` | `-6.88` | `-2.473` | `0.996` | `0.965` | `0.350` | `-0.83` | `-0.95` | `-1.07` |
| `+Pantheon+` | `SIN` | `-8.99` | `-1.462` | `0.998` | `0.985` | `0.471` | `-0.89` | `-0.93` | `-1.06` |
| `+DES-Dovekie` | `CPL` | `-10.81` | `-0.569` | `1.000` | `0.990` | `0.380` | `-0.82` | `-0.93` | `-1.09` |
| `+DES-Dovekie` | `BA` | `-10.61` | `-0.701` | `1.000` | `0.990` | `0.398` | `-0.85` | `-0.92` | `-1.10` |
| `+DES-Dovekie` | `JBP` | `-9.06` | `-1.382` | `0.999` | `0.970` | `0.300` | `-0.75` | `-0.95` | `-1.09` |
| `+DES-Dovekie` | `EXP` | `-10.97` | `-0.501` | `0.999` | `0.991` | `0.404` | `-0.84` | `-0.93` | `-1.08` |
| `+DES-Dovekie` | `LOGb` | `-11.09` | `-0.441` | `1.000` | `0.991` | `0.418` | `-0.85` | `-0.93` | `-1.08` |
| `+DES-Dovekie` | `Padé-1` | `-10.53` | `-0.680` | `0.999` | `0.985` | `0.350` | `-0.79` | `-0.94` | `-1.09` |
| `+DES-Dovekie` | `Padé[0/1]` | `-11.03` | `-0.594` | `0.999` | `0.986` | `0.419` | `-0.85` | `-0.93` | `-1.08` |
| `+DES-Dovekie` | `SIN` | `-11.15` | `-0.425` | `0.999` | `0.994` | `0.469` | `-0.87` | `-0.92` | `-1.07` |
| `+Union3` | `CPL` | `-13.81` | `+1.376` | `1.000` | `0.997` | `0.456` | `-0.69` | `-0.85` | `-1.10` |
| `+Union3` | `BA` | `-13.77` | `+1.323` | `1.000` | `0.998` | `0.466` | `-0.73` | `-0.84` | `-1.11` |
| `+Union3` | `JBP` | `-11.36` | `+0.172` | `1.000` | `0.987` | `0.355` | `-0.57` | `-0.88` | `-1.11` |
| `+Union3` | `LOGb` | `-13.95` | `+1.454` | `1.000` | `0.997` | `0.494` | `-0.74` | `-0.85` | `-1.09` |
| `+Union3` | `Padé-1` | `-13.48` | `+1.225` | `1.000` | `0.995` | `0.425` | `-0.63` | `-0.86` | `-1.10` |
| `+Union3` | `SIN` | `-13.70` | `+1.346` | `1.000` | `0.997` | `0.544` | `-0.78` | `-0.86` | `-1.07` |
| `+DESY5` | `CPL` | `-18.00` | `+3.022` | `1.000` | `0.994` | `0.424` | `-0.77` | `-0.90` | `-1.09` |
| `+DESY5` | `BA` | `-17.75` | `+2.872` | `1.000` | `0.995` | `0.439` | `-0.80` | `-0.89` | `-1.10` |
| `+DESY5` | `JBP` | `-16.04` | `+2.064` | `1.000` | `0.980` | `0.330` | `-0.68` | `-0.92` | `-1.09` |
| `+DESY5` | `EXP` | `-18.12` | `+3.078` | `1.000` | `0.995` | `0.447` | `-0.79` | `-0.89` | `-1.09` |
| `+DESY5` | `LOGb` | `-18.19` | `+3.132` | `1.000` | `0.994` | `0.467` | `-0.80` | `-0.89` | `-1.08` |
| `+DESY5` | `Padé-1` | `-17.75` | `+2.907` | `1.000` | `0.991` | `0.391` | `-0.73` | `-0.90` | `-1.09` |
| `+DESY5` | `Padé[0/1]` | `-18.18` | `+2.898` | `1.000` | `0.992` | `0.473` | `-0.80` | `-0.90` | `-1.08` |
| `+DESY5` | `SIN` | `-18.06` | `+3.075` | `1.000` | `0.994` | `0.519` | `-0.83` | `-0.89` | `-1.07` |

*(Full JSON for all 9 models $\times$ 8 priors, including `EXP`/`LOG`/`Padé[0/1]` on `Pantheon+`/`Union3`, is in `results/block2_parametric.json`. See `figures/fig1_prior_vs_form_lnB.png` and `figures/fig2_wz_and_zc_robustness.png`.)*

### Table 3: Smooth-Family Crossing Bayes Factors $\ln B_{\mathrm{free}/(w\ge -1)}$ (and $\ln B_{\mathrm{NC}/\Lambda\mathrm{CDM}}$)

Prior probabilities $\pi_{\rm NC}=P_{\rm prior}(w(z)\ge -1\ \forall z\in[0,3.5])$ (`3×10^5` draws): `CPL` `0.34193`, `BA` `0.36098`, `JBP` `0.37610`, `EXP` `0.33115`, `LOGb` `0.31917`, `Padé-1` `0.35453`, `Cheb2` `0.14437`, `Cheb3` `0.07879`, `GP_RBF_0.5` `0.27754`. All 19 low-ESS constrained AIS cases were replaced by dual independent SMC `3000×2` (with `none Cheb3` independently confirmed: AIS `+9.648` vs. dual-SMC `+9.609`).

| Model | `DESI+CMB` | `+Pantheon+` | `+DES-Dovekie` | `+Union3` | `+DESY5` |
| :--- | :---: | :---: | :---: | :---: | :---: |
| `CPL` | `+6.430` (`-7.214`) | `+3.869` (`-6.023`) | `+4.936` (`-5.505`) | `+6.790` (`-5.411`) | `+6.228` (`-3.202`) |
| `BA` | `+6.108` (`-6.821`) | `+3.580` (`-5.656`) | `+4.385` (`-5.090`) | `+6.129` (`-4.811`) | `+5.361` (`-2.488`) |
| `JBP` | `+3.857` (`-5.877`) | `+1.580` (`-4.963`) | `+2.626` (`-4.008`) | `+3.379` (`-3.208`) | `+2.947` (`-0.885`) |
| `EXP` | `+6.561` (`-7.383`) | `+4.286` (`-6.212`) | `+5.240` (`-5.738`) | `+7.168` (`-5.731`) | `+6.670` (`-3.584`) |
| `LOGb` | `+6.654` (`-7.536`) | `+4.625` (`-6.400`) | `+5.509` (`-5.950`) | `+7.459` (`-6.005`) | `+7.053` (`-3.929`) |
| `Padé-1` | `+6.057` (`-6.888`) | `+3.235` (`-5.711`) | `+4.408` (`-5.083`) | `+6.108` (`-4.886`) | `+5.488` (`-2.581`) |
| `Cheb2` | `+7.565` (`-9.346`) | `+5.525` (`-8.200`) | `+5.886` (`-7.511`) | `+7.494` (`-7.219`) | `+6.905` (`-5.006`) |
| `Cheb3` | `+9.609` (`-12.091`) | `+7.271` (`-11.120`) | `+7.021` (`-10.207`) | `+8.311` (`-9.456`) | `+7.553` (`-7.235`) |
| `GP_RBF_0.5` | `+7.589` (`-8.228`) | `+6.009` (`-7.650`) | `+5.569` (`-6.497`) | `+6.532` (`-5.384`) | `+5.795` (`-3.183`) |

### Table 4: `CPL` vs. `Thawing_alg` ($w(z)=-1+(1+w_0)a^p\ge -1$) Probe Decomposition

| Dataset | `CPL` $\Delta\chi^2 = \mathrm{BAO}+\mathrm{CMB}+\mathrm{SN}$ | `Thawing_alg` ($p\le 30$) $\Delta\chi^2 = \mathrm{BAO}+\mathrm{CMB}+\mathrm{SN}$ | `Thawing_alg` MAP $(w_0, p)$ | `p≤100` peak $(w_0, p, \Delta\chi^2)$ | $f_{\rm DE}(0.05, 0.1, 0.2)$ at $p\le 30$ MAP |
| :--- | :---: | :---: | :---: | :---: | :---: |
| `Pantheon+` | `-7.59 = -2.68 - 2.20 - 2.71` | `-3.45 = -0.62 + 0.41 - 3.24` | `(-0.461, 28.76)` | `(+1.000, 74.9, -3.77)` | `(1.043, 1.054, 1.058)` |
| `DES-Dovekie` | `-10.81 = -3.12 - 2.29 - 5.40` | `-7.50 = -1.53 + 1.10 - 7.07` | `(-0.042, 30.00)` | `(+0.029, 31.6, -7.50)` | `(1.076, 1.095, 1.100)` |
| `Union3` | `-13.81 = -4.23 - 2.77 - 6.82` | `-7.88 = -1.86 + 1.33 - 7.35` | `(-0.357, 12.00)` | `(-0.357, 12.0, -7.88)` | `(1.074, 1.116, 1.153)` |
| `DESY5` | `-18.00 = -4.57 - 1.98 - 11.45` | `-14.61 = -2.22 + 1.43 - 13.82` | `(+0.334, 30.00)` | `(+0.430, 31.6, -14.61)` | `(1.108, 1.134, 1.142)` |

### Table 5: Flexible Reconstructions — Chebyshev ($N=1\text{--}5$), Splines ($K=3\text{--}6$), and Hierarchical KL GP

**Chebyshev** ($\sigma_w=1.0, \alpha=0$; $\ln B$ / $\Delta\chi^2$ / $P(w_0>-1)$):

| Dataset | $N=1$ | $N=2$ | $N=3$ | $N=4$ | $N=5$ | $N=3, \sigma_w=0.25$ | $N=3, \alpha=2$ | $N=3, z_{\max}=2.5$ | $N=3$, taper |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `DESI+CMB` | `-0.99/-7.15/.984` | `-1.78/-7.90/.969` | `-2.47/-8.58/.928` | `-3.12/-8.58/.663` | `-3.79/-8.89/.403` | `+0.08/-7.78/.945` | `-0.95/-7.51/.949` | `-2.81/-8.64/.878` | `-2.27/-8.51/.899` |
| `+Pantheon+` | `-1.12/-8.85/.998` | `-2.68/-8.96/.964` | `-3.84/-9.58/.706` | `-4.60/-10.66/.355` | `-5.85/-10.70/.393` | `-0.87/-8.65/.913` | `-1.36/-8.92/.952` | `-4.27/-10.02/.566` | `-3.53/-9.58/.681` |
| `+DES-Dovekie` | `-0.00/-11.19/1.00` | `-1.60/-11.12/.989` | `-3.18/-11.11/.927` | `-4.51/-11.11/.814` | `-5.38/-11.37/.891` | `+0.25/-10.63/.979` | `-0.29/-11.05/.984` | `-3.77/-11.13/.889` | `-3.01/-11.06/.905` |
| `+Union3` | `+1.63/-13.73/1.00` | `+0.28/-13.89/.998` | `-1.15/-13.90/.969` | `-2.29/-14.05/.847` | `-3.43/-14.06/.816` | `+2.10/-13.47/.996` | `+1.46/-13.85/.997` | `-1.72/-13.92/.949` | `-0.95/-13.86/.968` |
| `+DESY5` | `+3.45/-18.13/1.00` | `+1.88/-18.12/.999` | `+0.33/-18.13/.980` | `-0.97/-18.13/.908` | `-1.84/-18.39/.943` | `+3.74/-17.67/.998` | `+3.19/-18.09/.999` | `-0.25/-18.16/.967` | `+0.51/-18.07/.978` |

*(Exact values for all Chebyshev, `K=3..6` spline, and `rbf_zspace` configs are stored in `results/block4_flexible.json`. Note: `Spl6_iid` yields $\Delta\chi^2=-16.1, \ln B=-2.28$ on `Pantheon+`, `-15.4/-2.51` on `Dovekie`, `-22.1/+0.85` on `DESY5`, with oscillatory medians $w(0)=-0.14\text{--}-0.31$, $w(0.2)=-1.00\text{--}-1.19$, $w(0.5)=-0.78\text{--}-0.85$, $w(0.7)=-1.08\text{--}-1.15$ — illustrating that even $w(0.2)>-1$ requires smoothness regularization, whereas $w(0.7)<-1$ persists.)*

**Hierarchical KL GP** (marginalized over $\sigma_f\in[0.25,2.0], \ell_a\in[0.15,2.0]$; range covers all 3 kernels $\times$ 4 hyperpriors):

| Dataset | Full range $\ln B_{\rm marg}$ | `U×LogU` (`RBF` / `M52` / `M32`) | `sf=1×GIG_DESI` (`RBF` / `M52` / `M32`) | $P(w_0>-1)$ range | $P_{\rm cr}(z\le 1)$ range | $\langle\ell_a\rangle,\langle\sigma_f\rangle$ (`RBF U×LogU`) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `DESI+CMB` | `[-0.981, -0.769]` | `-0.872 / -0.857 / -0.862` | `-0.844 / -0.771 / -0.769` | `[0.747, 0.946]` | `[0.744, 0.941]` | `0.63, 0.84` |
| `+Pantheon+` | `[-1.731, -1.188]` | `-1.324 / -1.249 / -1.196` | `-1.489 / -1.454 / -1.438` | `[0.732, 0.921]` | `[0.725, 0.902]` | `0.73, 0.66` |
| `+DES-Dovekie` | `[-1.041, -0.180]` | `-0.346 / -0.447 / -0.522` | `-0.208 / -0.445 / -0.664` | `[0.935, 0.985]` | `[0.922, 0.974]` | `0.86, 0.69` |
| `+Union3` | `[+0.785, +1.508]` | `+1.233 / +1.148 / +1.084` | `+1.508 / +1.367 / +1.175` | `[0.923, 0.993]` | `[0.919, 0.988]` | `0.76, 0.78` |
| `+DESY5` | `[+2.422, +3.268]` | `+3.019 / +2.912 / +2.825` | `+3.268 / +3.045 / +2.815` | `[0.969, 0.996]` | `[0.958, 0.989]` | `0.83, 0.74` |

### Table 6: CMB Compression (`chen19` vs. `desi25`) and Neutrino Mass ($\sum m_\nu=0$ vs. `0.06 eV`)

| Dataset | `DESI25` `CPL` $\ln B$ ($\Delta\chi^2$) | `Chen19` `CPL` $\ln B$ ($\Delta\chi^2$) | `Chen19` `BA` / `JBP` / `Cheb3` / `GP0.5` | $\sum m_\nu=0$ `CPL` $\ln B$ ($\Delta\chi^2$) |
| :--- | :---: | :---: | :---: | :---: |
| `DESI+CMB` | `-0.789` (`-7.94`) | `-0.971` (`-7.50`) | `-0.895 / -2.115 / -2.659 / -0.809` | `-1.865` (`-5.72`) |
| `+Pantheon+` | `-2.150` (`-7.59`) | `-2.275` (`-7.31`) | `-2.199 / -3.442 / -4.033 / -1.804` | `-2.685` (`-6.60`) |
| `+DES-Dovekie` | `-0.569` (`-10.81`) | `-0.710` (`-10.49`) | `-0.843 / -1.459 / -3.349 / -1.080` | `-1.175` (`-9.64`) |
| `+Union3` | `+1.376` (`-13.81`) | `+1.219` (`-13.45`) | `+1.163 / +0.090 / -1.320 / +0.986` | `+0.596` (`-12.26`) |
| `+DESY5` | `+3.022` (`-18.00`) | `+2.876` (`-17.69`) | `+2.730 / +1.991 / +0.159 / +2.462` | `+2.483` (`-16.95`) |

---

## 5. Verification and Convergence Tables

### Table 7: Planck 2018 Calibration, Quadrature, and SN Compression Convergence

- **Planck 2018 Table 2 calibration** (`z_star_tau1`, `z_drag_aizpuru`, GL-128 $r_s$):
  - `TT+lowE`: $z_*=1090.315$ (`1090.30`), $z_d=1059.359$ (`1059.62`), $r_*=144.476$ (`144.46`), $r_d=147.226$ (`147.21`), $100\theta_*=1.04100$ (`1.04077`).
  - `TT,TE,EE+lowE+lensing`: $z_*=1089.920$ (`1089.92`), $z_d=1059.896$ (`1059.94`), $r_*=144.442$ (`144.43`), $r_d=147.106$ (`147.09`), $100\theta_*=1.04119$ (`1.04110`).
  - `TT,TE,EE+lowE`: $z_*=1089.951$ (`1089.95`), $z_d=1059.887$ (`1059.93`), $r_*=144.398$ (`144.39`), $r_d=147.064$ (`147.05`), $100\theta_*=1.04115$ (`1.04109`).
- **Analytic vs. GL-128 $\ln f_{\rm DE}(z)$:** `CPL`, `BA`, `JBP`, `LOG`, `Padé-1`, `Padé[0/1]`, `Thawing` all agree to $2.2\times 10^{-16}$–$1.4\times 10^{-14}$; `Pade_gen(b=0)` = `CPL` ($1.8\times 10^{-15}$), `Pade_gen(b=1)` = `Padé-1` ($2.2\times 10^{-16}$).
- **Distance quadrature** (`DESY5 CPL`, 500 draws vs. `(96,128)`): `(24,32)`: `2.33e-8`; **`(36,48)` [used]**: `4.00e-9`; `(72,96)`: `3.52e-9`.
- **SN Chebyshev compression** (max $|\Delta\chi^2_{\rm full - red}|$): `G=25, 40, 60`: `Pantheon+` (`6.8e-9, 8.9e-9, 1.2e-8`), `DESY5` (`2.5e-8, 1.6e-8, 2.8e-8`), `DES-Dovekie` (`2.8e-8, 5.8e-8, 5.6e-8`), `Union3 G=40` (`3.2e-9`). Test-point $\chi^2$ agrees to `<2e-5` across `G=25,40,60`.

### Table 8: Sampler (AIS $N$-Sweep, AIS vs. SMC) and GP KL Truncation Convergence

| Check | Low setting | Production setting | Beyond production | Max drift |
| :--- | :---: | :---: | :---: | :---: |
| AIS `desy5_CPL` | `N=20k`: `-843.1373±0.0038` | `60k`: `-843.1377±0.0022` | `200k`: `-843.1406±0.0012` | `0.0033` |
| AIS `none_CPL` | `N=20k`: `-22.1794±0.0052` | `60k`: `-22.1773±0.0032` | `200k`: `-22.1731±0.0020` | `0.0063` |
| AIS `desy5_Cheb3` | `N=20k`: `-845.8345±0.0121` | `60k`: `-845.8321±0.0053` | `200k`: `-845.8337±0.0041` | `0.0024` |
| AIS `desy5_GP_RBF_0.4` | `N=20k`: `-843.9470±0.0066` | `60k`: `-843.9495±0.0037` | `200k`: `-843.9471±0.0020` | `0.0025` |
| SMC `desy5_CPL` | `Np=2k`: `-843.0496` | `4k`: `-843.0708` | `8k`: `-843.1309` | vs AIS `-843.1406` |
| SMC `desy5_Cheb3` | `Np=2k`: `-845.8642` | `4k`: `-845.7197` | `8k`: `-845.9056` | vs AIS `-845.8337` |
| GP `rbf` ($\ell_a=0.25$) | `r=4,ng=60`: `-844.8246±0.0035` | `r=5,ng=80`: `-844.7295±0.0066` | `r=6,ng=100`: `-844.7309±0.0043` | `0.0014` (5→6) |
| GP `matern52` ($\ell_a=0.25$) | `r=5,ng=60`: `-844.9088±0.0105` | `r=8,ng=80`: `-844.8115±0.0057` | `r=13,ng=100`: `-844.8188±0.0086` | `0.0073` (8→13) |
| GP `matern32` ($\ell_a=0.25$) | `r=7,ng=60`: `-844.8492±0.0056` | `r=14,ng=80`: `-844.9028±0.0086` | `r=16,ng=100`: `-844.9022±0.0181` | `0.0006` (14→16) |

**Independent AIS vs. SMC cross-check (12 models):** `none LCDM` (`+0.007`), `none CPL` (`-0.084`), `pantheonplus CPL` (`+0.027`), `union3 BA` (`+0.146`, 4k-particle SMC noise), `desy5 LCDM` (`+0.017`), `desy5 CPL` (`-0.012`), `desy5 JBP` (`-0.018`), `desy5 Cheb3` (`+0.047`), `desy5 Spline5` (`+0.040`), `desy5 GP_RBF_0.4` (`-0.029`), `dovekie CPL` (`+0.052`). On 3D `desy5 Pade_gen`, raw 3D AIS missed the flat curved $b$-ridge (`-844.701±0.125` vs. SMC `-843.053`, diff `-1.648`); replacing it with 1D quadrature over $b$ with 2D AIS gave `-843.075` (diff **`-0.021`** vs. SMC). Five remaining high-dimensional $\ell_a=0.15\text{--}0.25$ GP corner entries had dual-SMC half-differences `0.106–0.177` nats: `none rbf sf1.0_l0.15` (`0.1281`) carries `4.89%` posterior weight under `sf1__LogU_ell` and `1.30%` under `U_sf__LogU_ell` (implied shift `~0.006` nats), while the other four carry `<0.6%` weight each. Also note two minor GP grid details: (i) the `GIG_DESI` grid $\ell_a\le 2.0$ ($\ell_z\le 9.0$) retains `79.9%` of the $\mathrm{GIG}(p=3,b=2)$ prior mass (truncating `20.0%` upper tail; note `2503.14743` Eq. 30 prints $b^{+p/2}$ instead of $b^{-p/2}$, which cancels on grid normalization); and (ii) capping `Matérn-3/2` at $r=16$ (`l=0.15`, `vc=0.9973`) vs. $r=28, n_{\rm grid}=140$ (`vc=0.9995`) shifts independent `DESY5` SMC-3k $\ln B$ by only `0.04` nats (`+0.662` vs `+0.702`; `Matérn-5/2` $r=20$: `+0.984` vs `+0.784`, consistent with `~0.1–0.2` SMC noise at $d=19\text{--}23$).

---

## 6. Scope, Caveats, and Weakest Step

1. **Weakest step — compressed CMB vs. full Planck/ACT/SPT $C_\ell$ + lensing perturbation likelihoods:** Following `arXiv:2503.14738` App. A, using $(\theta_*, \omega_b, \omega_{bc})$ (or `chen19` $(R,\ell_A,\omega_b)$) reproduces $(w_0, w_a)$ posteriors within $\sim 0.1\text{--}0.3\sigma$ and relative model orderings accurately, but omits late-ISW and CMB-lensing sensitivity to $\Phi+\Psi$ and dark-energy perturbations. This leaves an approximately $+3\text{ to }+3.5$ shift in $-\Delta\chi^2_{\rm MAP}$ (e.g., `CPL` on `Union3`: `-13.8` compressed vs. `-17.4` full CMB in `2503.14743`). In particular, repeating the **`Thawing_alg` vs. `CPL` global $\ln B$ comparison** with full Planck/ACT/SPT lensing + PPF perturbations (which could penalize `p=30` less or favor `CPL` more by $\sim 1.5\text{--}2$ nats) is the single highest-priority next check.
2. **DESI DR2 `z_star_tau1` calibration & midpoint CMB integration:** Uses Hu & Sugiyama (1996) minus `1.988`, calibrated on 3 Planck 2018 Table 2 points rather than running CAMB/CLASS recombination at every point (`<0.02` in $z_*$, `<0.002%` in $\theta_*$). The high-$z$ midpoint step from $z_{\rm ref}=1090$ to $z_*$ in `likelihood.py` agrees to `-8.7e-4` in $\chi^2_{\rm CMB}$ on `CPL` (larger only in unphysical $w_0+w_a\approx 0$ corners already suppressed at $\chi^2\sim 10^5$). Note also that on `Pantheon+`, multi-start `Thawing_alg` ($p\le 30$) reaches `(-0.437, 30.00)` with $\Delta\chi^2=-3.484 = -0.84+0.60-3.24$ (vs. `-3.45 = -0.62+0.41-3.24` from our AIS best point `(-0.461, 28.76)` in Table 4).
3. **High-$z$ boundary & early-DE guard:** Non-parametric models clamp $w(z>3.5)=w(3.5)$ (cross-checked against tapering to $-1$, shifting `Cheb3` $\ln B$ by only `+0.17` to `+0.31` nats) and reject $\Omega_{\rm DE}(z_*)>0.2$. `LOG` diverges at $a\to 0$ (unlike bounded `LOGb`), though the CMB prior suppresses $w_a>0$.
4. **No claims about physical microphysics or SN systematics:** Effective background $w(z)$ does not distinguish quintom fields, modified gravity, interacting dark energy, or residual low-$z$ SN anchor offsets (e.g., `Thawing_alg` peaking at $p=31.6$ on both DESY5 and DES-Dovekie is consistent with either a rapid low-$z$ dark-energy thaw or a residual $z\lesssim 0.08$ luminosity-distance offset).
5. **What remains open:** (a) Full Boltzmann-code (`CAMB`/`CLASS`) nested-sampling Bayes factors with Planck PR4 + ACT DR6 + SPT-3G + lensing for matched-prior smooth forms, sharp `Thawing_alg`, and hierarchical GPs (especially checking whether `Thawing_alg` still beats `CPL` in $\ln B$); (b) testing the `arXiv:2511.22512` `Pantheon+` `BA` (`-15.2`) vs. `CPL` (`-7.9`) discrepancy with full CMB perturbations; (c) joint marginalization over $\sum m_\nu$ and $\Omega_k$ across parameterizations; and (d) repeating with `Union3.1` and future DESI DR3/Euclid/Rubin data.

---

## 7. Files and Exact Reproduction Command

- `submission/PC-015119/download_data.py` — downloads raw DESI DR2 + 4 SN datasets (caches in `.tmp/PC-015119/data/`).
- `submission/PC-015119/build_reduced_sn.py` — compresses full STAT+SYS SN covariances via exact $G=40$ Chebyshev projection (`sn_*_G40.npz`, verified $\le 5.8\times 10^{-8}$ in $\chi^2$).
- `submission/PC-015119/cosmology.py`, `likelihood.py`, `inference.py` — flat-FLRW background, sound horizon, models, vectorized likelihood, AIS & tempered SMC engines.
- `submission/PC-015119/run_all.py`, `run_parallel_b4b5_and_b3fix.py`, `patch_low_ess.py`, `run_thawing_p100_diag.py`, `make_figures.py` — experiment drivers and plotting.
- `submission/PC-015119/data/` — `desi_dr2_{mean,cov}.txt`, `union3_{lcparam,cov}.txt`, `sn_{pantheonplus,union3,desy5,dovekie}_G40.npz`.
- `submission/PC-015119/results/` — `block{1_validation,2_parametric,3_noncrossing,4_flexible,5_robustness}.json`.
- `submission/PC-015119/figures/` — `fig1_prior_vs_form_lnB.png`, `fig2_wz_and_zc_robustness.png`, `fig3_flexible_and_gp_hyperpriors.png`, `fig4_crossing_vs_thawing_and_conv.png`.

**Exact reproduce command** (pre-compressed SN matrices in `data/` run fully offline; optional raw rebuild uses `download_data.py` + `build_reduced_sn.py`):

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 TMPDIR=$PWD/.tmp/PC-015119
# Optional raw SN rebuild (verified <6e-8 in chi2):
# python3 submission/PC-015119/download_data.py .tmp/PC-015119/data && python3 submission/PC-015119/build_reduced_sn.py .tmp/PC-015119/data submission/PC-015119/data 40
# Full suite (use 1 core for b1 b2 b3 (~50 min) or run_parallel_b4b5_and_b3fix.py on 6 cores (~16 min) + patch_low_ess.py (~2.4 min)):
python3 -u submission/PC-015119/run_all.py b1 b2 b3
python3 -u submission/PC-015119/run_parallel_b4b5_and_b3fix.py
python3 -u submission/PC-015119/patch_low_ess.py
python3 submission/PC-015119/run_thawing_p100_diag.py
python3 submission/PC-015119/make_figures.py
```
