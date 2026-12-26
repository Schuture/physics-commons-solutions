# PC-015573: Multi-Probe Sequential E-Value Test of Flat $\Lambda$CDM vs CPL Dark Energy Across BAO, Supernova, and CMB Release Histories

**Verdict: `partial`**

We construct, mathematically analyze, audit by simulation, and evaluate on real public likelihoods a multi-probe sequential e-value test of flat $\Lambda$CDM ($w_0 = -1, w_a = 0$) against CPL dynamical dark energy ($w(a) = w_0 + w_a(1-a)$) across:
- **DESI BAO**: DR1 (2024, 12 measurements) $\to$ DR2 (2025, 13 measurements), full published Gaussian covariances;
- **Type Ia supernovae (three non-independent lineages; never multiplied across lineages)**, using the **full public distance-modulus likelihoods and STAT+SYS covariances** with exact $M_B$- and $h$-invariant contrast projection:
  - Pantheon lineage: Pantheon (2018, $N=1048$) $\to$ Pantheon+ (2022, $N=1590$, $z_{\mathrm{HD}} > 0.01$);
  - DES lineage: DES-SN5YR (2024, $N=1829$) $\to$ DES-Dovekie (2025, $N=1820$);
  - Union lineage: Union3 (2023, 22 bins) $\to$ Union3.1 UNITY1.7 (2026, 22 bins; UNITY1.8 also checked);
- **CMB (compressed, NOT full $C_\ell$ + lensing likelihoods — see explicit scope caveat in Section 7)**:
  - Planck 2015 TT+lowP distance priors $(l_A, R, \omega_b)$ (Wang & Dai 2016, arXiv:1509.02198);
  - Planck 2018 PR3 TT,TE,EE+lowE distance priors $(R, l_A, \omega_b)$ (Chen, Huang & Wang 2019, arXiv:1808.05724);
  - Planck PR4 CamSpec early-Universe compression $(\theta_*, \omega_b, \omega_{bc})$ (Lemos & Lewis 2023, arXiv:2302.12911; DESI DR2 arXiv:2503.14738 Eqs. A.1–A.2).

All three probes treat the shared background parameters $\phi = (\Omega_m, h, \omega_b)$ (and derived $z_*, r_s(z_*), r_d$, plus SN absolute magnitude $M_B$) **consistently with zero Planck double-counting**.

### Headline Answer (Default box $[-1.5, -0.5] \times [-2.0, 1.0]$, $30 \times 30$ grid, threshold $1/\alpha = 20$ at $\alpha = 0.05$)

1. **With full public BAO + full public SN + compressed Planck PR4 early-Universe CMB (`CamSpec_PR4`)**, **no current SN lineage reaches threshold 20** — neither at the latest single look nor under pre-registered future-reserved release weights:
   - **Pantheon+ (2022) + DESI DR2 + CamSpec PR4**: $E_{\mathrm{mix\text{-}PLR}} = 0.490$ ($\mathrm{BF}_{\mathrm{broad}} = 0.491$, $\Delta\chi^2_{\mathrm{MAP}} = 7.59$, $2.28\sigma$); Cartesian equal-weight average across DR1/DR2 $\times$ Pantheon/Pantheon+ $\times$ P15/P18/PR4 $= 0.212$; future-reserved $= 0.056$.
   - **DES-Dovekie (2025) + DESI DR2 + CamSpec PR4**: $E_{\mathrm{mix\text{-}PLR}} = 2.450$ ($\mathrm{BF}_{\mathrm{broad}} = 2.457$, $\Delta\chi^2_{\mathrm{MAP}} = 10.81$, $2.84\sigma$); future-reserved Cartesian average $= 8.244$. By contrast, the **superseded DES-SN5YR (2024)** yields $94.565$ at DR2 (and $26.2$–$36.9$ at DR1), dragging the unreserved equal-weight DES-lineage Cartesian average to $26.541 > 20$ even though DES-Dovekie drops the latest value by $38.6\times$ to $2.450$.
   - **Union3.1 UNITY1.7 (2026) + DESI DR2 + CamSpec PR4**: $E_{\mathrm{mix\text{-}PLR}} = 3.629$ ($\mathrm{BF}_{\mathrm{broad}} = 3.638$, $\Delta\chi^2_{\mathrm{MAP}} = 10.52$, $2.79\sigma$; UNITY1.8 $= 2.741$); Cartesian equal-weight $= 6.801$; future-reserved $= 2.047$. Superseded Union3 (2023) yields $19.751$ at DR2 + PR4 (still $<20$).
   - **Alternative strictly finite-sample composite-null constructions** (exact mixture-over-profile $E_{\mathrm{mix\text{-}prof}}$, prior-free cross-probe universal inference $\bar E_{\mathrm{UI}}$, and literal independent per-probe product $E_{\mathrm{BAO}} E_{\mathrm{SN}} E_{\mathrm{CMB}}$) are all $\le 1$ on all three current SN lineages (and even on superseded DES-SN5YR, $E_{\mathrm{prof}} = 2.89\times 10^{-4}$, $\bar E_{\mathrm{UI}} = 0.272$, $E_{\mathrm{prod}} = 0.567$).
2. **Why `partial` rather than `result`:** Full Planck/ACT/SPT $C_\ell$ + CMB-lensing likelihoods (requiring a Boltzmann solver such as CAMB/CLASS and 8D integration infeasible on 1 core within budget) add $+2.69$ to $+3.88$ to $\Delta\chi^2_{\mathrm{MAP}}$ relative to early-Universe $(\theta_*, \omega_b, \omega_{bc})$ compression (comparing published exact values in arXiv:2503.14738, 2511.07517v3, and 2601.19424v2, where 2503.14738 and 2601.19424v2 both use Planck PR4 CamSpec + simall/Commander + Planck+ACT DR6 lensing). A Laplace-calibrated scaling check (Section 6.5 — **not** a full $C_\ell$ e-value) puts **Pantheon+** ($\sim 2.32$) and **DES-Dovekie** ($\sim 9.42$ Planck+ACT+SPT, $\sim 14.05$ CamSpec+Planck+ACT DR6 lensing) safely below 20, while **Union3.1 UNITY1.7** sits near the boundary ($\sim 25.31$ single-look DR2, $\sim 21.48$ equal-weight DR1+DR2, $\sim 10.40$ future-reserved weights $1/9, 3/9$, before any slight Fisher-tightening reduction). Thus resolving whether Union3.1 crosses 20 under single-look or equal-weight full-CMB+lensing e-values remains open.

---

## 1. Literature Search & Relationship to Prior Work (up to Dec 2026)

We searched arXiv, INSPIRE-HEP, Zenodo, and GitHub up to December 2026:
- **Kim, Mota & Tamosiunas (2026), arXiv:2607.28918v3** (Oct 2026; GitHub `jinyoungkim927/desi-evalue-paper`; INSPIRE recid 3185170): **0 citations** in INSPIRE as of Dec 2026. They compute fixed-Planck DESI BAO mixture e-values ($M_{\mathrm{DR1}}=1.05$, $M_{\mathrm{DR2}}=33.97$, equal-weight $17.51$, observing-time $11.44$, no-LRG2 $0.49$) and one fixed-background joint DESI DR2 + compressed Planck 2018 (Chen et al. 2019) e-value ($2.19$ Default box), plus cross-prediction against published SN+CMB posteriors. They explicitly leave the multi-probe sequential e-value test using full SN and CMB likelihoods and consistent background treatment undone (Appendix B.6).
- **DESI Collaboration (2025), arXiv:2503.14738**: DESI DR2 BAO and cosmological constraints, providing Table I, Table III ($\Delta\chi^2_{\mathrm{MAP}}$), Eq. (2) ($r_d$ scaling), and Appendix A Eqs. (A.1)–(A.2) (CamSpec PR4 early-Universe compression $(\theta_*, \omega_b, \omega_{bc})$ from Lemos & Lewis 2023, arXiv:2302.12911).
- **Popovic et al. (2025), arXiv:2511.07517v3**: DES-Dovekie recalibration of DES-SN5YR, reducing DESI DR2 + CMB + DES from $4.2\sigma$ ($\Delta\chi^2=-21.0$) to $3.2\sigma$ ($\Delta\chi^2=-13.5$, $\Delta\log\mathcal{Z}=-1.7$, Table 11) with Planck+ACT+SPT.
- **Hoyt et al. (2026), arXiv:2601.19424v2**: Union3.1 (UNITY1.7 headline; UNITY1.8 two-population sensitivity), reducing DESI DR2 + Planck + Union from $3.8\sigma$ ($\Delta\chi^2=-17.4$) to $3.4\sigma$ ($\Delta\chi^2=-14.4$), and reporting $\Delta\chi^2=-14.3$ ($3.4\sigma$) for DES-Dovekie and $-13.2$ ($3.2\sigma$) for their updated Pantheon+ host-mass correction (the latter updated Pantheon+ catalog is not yet in `CobayaSampler/sn_data`).
- **Chen, Huang & Wang (2019), arXiv:1808.05724**: Planck 2018 PR3 TT,TE,EE+lowE distance priors (Table 1 and Appendix A unrounded inverse covariance).
- **Wang & Dai (2016), arXiv:1509.02198**: Planck 2015 TT+lowP distance priors (Eqs. 9–10).
- Web/INSPIRE/GitHub/Zenodo queries (`"e-value" DESI`, `"sequential" "e-value" cosmology`, `"2607.28918"`) found no subsequent paper performing a multi-probe sequential e-value test across BAO, SN, and CMB release histories.

### Reproduction of arXiv:2607.28918v3 (Sanity Check)

`verify_evalue_property.py` reproduces every key benchmark from Kim, Mota & Tamosiunas (2026) v3:

| Quantity | This work | arXiv:2607.28918v3 |
|---|---:|---:|
| $M_{\mathrm{DR1}}$ (Default box, $30\times 30$) | 1.0535 | 1.05 |
| $M_{\mathrm{DR2}}$ (Default box, $30\times 30$) | 33.9738 | 33.97 |
| $M_{\mathrm{DR2}}^{\mathrm{no\,LRG2}}$ (Default box) | 0.4930 | 0.49 |
| Equal-weight $(M_{\mathrm{DR1}}+M_{\mathrm{DR2}})/2$ | 17.5137 | 17.51 |
| Observing-time $(1/9)M_{\mathrm{DR1}}+(3/9)M_{\mathrm{DR2}}$ | 11.4417 | 11.44 |
| Joint BAO+CHW19 (Default box, fixed $r_s^*=144.65$) | 2.1923 | 2.19 |
| Joint BAO+CHW19 (Table 1 Narrow $[-1.2,-0.8]\times[-1.0,0.5]$) | 5.1375 | — |
| Joint BAO+CHW19 (repo Narrow $[-1.0,-0.5]\times[-1.5,0.0]$) | 7.2003 | 7.2 |

*Minor audit note:* Appendix B.7 of arXiv:2607.28918v3 states that its joint BAO+CMB Narrow box matches Table 1, whereas its public script `code/joint_cmb_analysis.py` actually defines `narrow = ((-1.0, -0.5), (-1.5, 0.0))` (reproducing $7.2003$). We use Table 1's boxes consistently throughout our multi-probe analysis.

---

## 2. Mathematical Theory: Composite-Null Multi-Probe E-Values & Release Merging

Let $\theta = (w_0, w_a)$ with null $\theta_0 = (-1, 0)$ (flat $\Lambda$CDM), and let $\phi = (\Omega_m, h, \omega_b) \in \Phi$ be the shared background nuisance parameters (with $\Phi = [0.18, 0.50] \times [0.52, 0.85] \times [0.019, 0.025]$, volume $V_\Phi = 6.336 \times 10^{-4}$). The composite null hypothesis is $\mathcal{P}_0 = \{P_{\theta_0, \phi} : \phi \in \Phi\}$. A nonnegative statistic $E(D) \ge 0$ is a **valid composite-null e-value** if
$$\sup_{\phi \in \Phi} \mathbb{E}_{\theta_0, \phi}[E(D)] \le 1,$$
which by Markov's inequality implies $\sup_{\phi \in \Phi} \mathbb{P}_{\theta_0, \phi}(E(D) \ge 1/\alpha) \le \alpha$ (threshold $20$ for $\alpha = 0.05$).

### 2.1 Exact $M_B$- and $h$-Invariant SN Likelihood Projection

For an SN Ia compilation of $N$ distances with observed vector $\hat\mu$, covariance $C$, and theory $\mu_{\mathrm{th}}(z;\theta,\Omega_m,h,M_B) = 5\log_{10}[(1+z_{\mathrm{hel}})\chi(z_{\mathrm{HD}};\theta,\Omega_m)] + (M_B - 5\log_{10} h + 25)\mathbf{1}$, let $P$ be any $(N-1)\times N$ full-row-rank contrast matrix satisfying $P\mathbf{1} = 0$. Then $D_{\mathrm{SN}}^\perp = P\hat\mu \sim \mathcal{N}(P\mu_{\mathrm{th}}(\theta,\Omega_m), PCP^T)$ is **strictly independent of both $M_B$ and $h$**, with no improper prior needed. By the Sherman–Morrison identity,
$$P^T (P C P^T)^{-1} P = C^{-1} - \frac{C^{-1}\mathbf{1}\mathbf{1}^T C^{-1}}{\mathbf{1}^T C^{-1}\mathbf{1}} \equiv C_\perp^+,$$
matching Cobaya's `_marginalize_abs_mag()` operator identically. The constant determinant $\det(2\pi P C P^T)^{-1/2}$ cancels in every likelihood ratio. Thus $D = (D_{\mathrm{BAO}}, D_{\mathrm{SN}}^\perp, D_{\mathrm{CMB}})$ forms a strictly independent 3-probe Gaussian likelihood with shared parameters $(\theta, \phi)$ and zero double counting.

### 2.2 Why Fixed-Planck Plug-In Fails (Analytic Proof & Quantification)

Suppose an analyst estimates $\hat\phi_{\mathrm{CMB}} = \phi^* + \delta\phi$ from the CMB with $\delta\phi \sim \mathcal{N}(0, \Sigma_\phi)$ independent of BAO noise $\varepsilon_B \sim \mathcal{N}(0, C_B)$, and plugs $\hat\phi_{\mathrm{CMB}}$ into the BAO likelihood ratio at a fixed alternative $\theta$ with signal offset $d = \mu_B(\theta,\phi^*) - \mu_B(\theta_0,\phi^*)$ and Jacobian $J_B = \partial\mu_B/\partial\phi$. Writing $w = C_B^{-1} d$ and $V_{\mathrm{shift}} = w^T (J_B \Sigma_\phi J_B^T) w$, linearization gives
$$\mathbb{E}_{\theta_0,\phi^*}\!\left[\frac{L_B(D_B\mid\theta,\hat\phi_{\mathrm{CMB}})}{L_B(D_B\mid\theta_0,\hat\phi_{\mathrm{CMB}})}\right] = \exp\!\left(+\frac{1}{2} V_{\mathrm{shift}}\right) > 1,$$
and actual threshold-20 exceedance probability $\mathbb{P}_{\theta_0,\phi^*}(E \ge 20) = 1 - \Phi\!\left(\frac{\ln 20 + \frac{1}{2} d^T w}{\sqrt{d^T w + V_{\mathrm{shift}}}}\right)$. With CamSpec PR4 (`sqrt(diag(Sigma_phi)) = [0.00802, 0.00579, 0.000146]`):
- At the DR2 MLE $(-0.856, -0.430)$: $d^T w = 16.43$, $V_{\mathrm{shift}} = 49.06$, $\mathbb{E}_{H_0}[E] = 4.49 \times 10^{10}$, and **$\mathbb{P}_{H_0}(E \ge 20) = 0.0830 > 0.05$**.
- Over the Default box ($15\times 15$, $20{,}000$ MC draws): **$\mathbb{P}_{H_0}(E_{\mathrm{plug\text{-}in}} \ge 20) = 0.0552 \pm 0.0016 > 0.05$** (a $100\times$ inflation relative to the oracle fixed-background rate $0.00055$!).
(Note: Kim, Mota & Tamosiunas's BAO-only e-value is valid for the *point* null $(\theta_0, \phi_{\mathrm{Planck}})$, not as a factor multiplied by Planck's own CMB likelihood.)

### 2.3 Five Composite-Null Constructions Compared

1. **Profile-likelihood-ratio mixture (`E_mix_PLR`, primary)**:
   $$E_{\mathrm{mix\text{-}PLR}}(D) = \frac{1}{J} \sum_{j=1}^J \frac{\sup_{\phi \in \Phi} L(D\mid\theta_j,\phi)}{\sup_{\phi \in \Phi} L(D\mid\theta_0,\phi)} = \frac{1}{J}\sum_{j=1}^J \exp\!\left(\frac{\chi^2_{\mathrm{prof}}(\theta_0) - \chi^2_{\mathrm{prof}}(\theta_j)}{2}\right).$$
   *Exact linear-nuisance theorem:* If $\mu(\theta,\phi) = \mu_\theta + A\phi$ with fixed full-rank $A$ and Gaussian covariance $C$, define $M = C^{-1}(I - P_A)$ where $P_A = A(A^T C^{-1} A)^{-1} A^T C^{-1}$. Then $MA = 0$ and $MCM = M$, so for every $\theta_j$ and every $\phi^* \in \mathbb{R}^3$,
   $$\mathbb{E}_{\theta_0,\phi^*}\!\left[\exp\!\left(b_j^T M Y - \tfrac{1}{2} b_j^T M b_j\right)\right] = \exp\!\left(0 + \tfrac{1}{2} b_j^T M C M b_j - \tfrac{1}{2} b_j^T M b_j\right) = 1.$$
   In our mildly nonlinear cosmological model, we audit $\mathbb{E}_{\theta_0,\phi^*}[E_{\mathrm{PLR}}]$ directly by variance-reduced exact nonlinear importance sampling (Section 4).
2. **Exact broad-prior Bayes factor (`BF_broad`)**: $\int L(D|\theta,\phi)\pi(\theta)\pi_\Phi(\phi)\,d\theta\,d\phi \big/ \int L(D|\theta_0,\phi)\pi_\Phi(\phi)\,d\phi$ with flat $\pi_\Phi(\phi) = V_\Phi^{-1}$ on $\Phi$ (3D Gauss–Hermite quadrature). By Laplace expansion, $\mathrm{BF}_{\mathrm{broad}} \approx \frac{1}{J}\sum_j E_{\mathrm{PLR}}(\theta_j)\sqrt{|H_0|/|H_j|}$, removing the nuisance Occam factor in the interior of $\Phi$. Valid in prior expectation under $\pi_\Phi$, *not* uniformly if a *narrow* misspecified prior is chosen (demonstrated in Section 4).
3. **Exact finite-sample mixture-over-profile (`E_mix_prof`)**:
   $$E_{\mathrm{mix\text{-}prof}}(D) = \frac{\int L(D\mid\theta,\phi)\pi(\theta)\pi(\phi)\,d\theta\,d\phi}{\sup_{\phi\in\Phi} L(D\mid\theta_0,\phi)}.$$
   Since $\sup_{\phi\in\Phi} L(D|\theta_0,\phi) \ge L(D|\theta_0,\phi^*)$ pointwise, $\mathbb{E}_{\theta_0,\phi^*}[E_{\mathrm{mix\text{-}prof}}] \le \int \pi(\theta,\phi)\,d\theta\,d\phi = 1$ holds **without Gaussianity, linearity, or Wilks asymptotics for every $\phi^* \in \Phi$**. However, it pays the full 3D nuisance Occam factor $\mathrm{occam}_{\phi,0} \approx (2\pi)^{3/2}|H_0|^{-1/2}/V_\Phi \approx 3\times 10^{-6}$ (broad box) or $\approx 7.7\times 10^{-5}$ (pre-Planck Gaussian $\mathcal{N}([0.29,0.70,0.0223], \mathrm{diag}[0.04,0.05,0.0007]^2)$).
4. **Cross-probe universal inference (`E_UI`)** (Wasserman, Ramdas & Balakrishnan 2020): Fit $(\hat\theta,\hat\phi)$ on two probes, score the held-out third probe divided by $\sup_\phi L_{\mathrm{held\text{-}out}}(\theta_0,\phi)$, and average the 3 splits (`CS->B`, `BC->S`, `BS->C`). Strictly $\le 1$ in expectation for every $\phi^* \in \Phi$ with zero prior on $\theta$ or $\phi$.
5. **Independent per-probe product (`E_prod_indep`)**: $E_{\mathrm{mix\text{-}PLR}}^{\mathrm{BAO}} \cdot E_{\mathrm{mix\text{-}PLR}}^{\mathrm{SN}^\perp} \cdot E_{\mathrm{mix\text{-}PLR}}^{\mathrm{CMB}}$. Zero double counting, but pays a three-fold nuisance/degeneracy penalty; notably, compressed CMB alone has 3 observables and 3 nuisance parameters, so $\chi^2_{\mathrm{prof}}^{\mathrm{CMB}}(\theta_0)=0$ identically and $E_{\mathrm{CMB}}^{\mathrm{indep}} \le 1$ always!

### 2.4 Sequential Merging Across Superseding Releases

For deterministic nonnegative weights summing to at most 1 ($\sum_{t_B} w_{t_B}^{\mathrm{BAO}} \le 1$, $\sum_{t_S} w_{t_S}^{\mathrm{SN}} \le 1$, $\sum_{t_C} w_{t_C}^{\mathrm{CMB}} \le 1$, or chronological snapshot weights $\sum_m w_m \le 1$),
$$S_T = \sum_{(t_B, t_S, t_C) \in \mathcal{R}_T} w_{t_B}^{\mathrm{BAO}} w_{t_S}^{\mathrm{SN}} w_{t_C}^{\mathrm{CMB}} E(t_B, t_S, t_C)$$
is nondecreasing in $T$ and satisfies $\sup_{\phi^*\in\Phi} \mathbb{E}_{\theta_0,\phi^*}[\sup_T S_T] \le \sum w \le 1$ by linearity of expectation under **arbitrary cross-release dependence** within each survey (provided each release's own likelihood is correctly specified under $H_0$). Hence $\sup_{\phi^*\in\Phi}\mathbb{P}_{\theta_0,\phi^*}(\sup_T S_T \ge 20) \le 0.05$.

---

## 3. Data, Physical Conventions, and Likelihood Validation

### 3.1 Public Datasets (SHA-256 verified in `fetch_data.py`)

- **DESI BAO** (`CobayaSampler/bao_data`, copied into `submission/PC-015573/data/`): DR1 (`12` pts, `2024`) and DR2 (`13` pts, `2025`) full block-diagonal Gaussian covariances.
- **SN Ia** (`CobayaSampler/sn_data` and `rubind/union3_release`; Union3/3.1 copied into `data/sn_small/`): Pantheon (`1048`), Pantheon+ (`1590`, $z_{\mathrm{HD}}>0.01$, no SH0ES calibrators), DES-SN5YR (`1829`), DES-Dovekie (`1820`), Union3 (`22` bins), Union3.1 UNITY1.7 (`22` bins, headline) and UNITY1.8 (`22` bins, sensitivity). We verified Cobaya's exact likelihood definitions (`pantheonplus.py`, `desy5.py`, `desdovekie.py`, `union3.py`, `sn.py`), including $d_L = (1+z_{\mathrm{hel}}) D_M(z_{\mathrm{HD}})$.
- **SN Chebyshev compression check**: Representing $g(z)=5\log_{10}(\chi(z)/z)$ on 16 $\sqrt{z}$-Chebyshev nodes reduces each SN quadratic form to $16\times 16$, with max $|\chi^2_{\mathrm{cheb}} - \chi^2_{\mathrm{direct}}| \le 9.73\times 10^{-6}$ (Pantheon: $9.73\times 10^{-6}$, Pantheon+: $2.60\times 10^{-6}$, DESY5: $1.04\times 10^{-8}$, DES-Dovekie: $9.95\times 10^{-9}$, Union3: $6.40\times 10^{-7}$, Union3.1: $8.61\times 10^{-7}$, UNITY1.8: $3.42\times 10^{-7}$).

**Flat $\Lambda$CDM SN-only validation:**

| Compilation | $N$ | This work $\Omega_m$ | $\chi^2_{\min}$ | Published $\Omega_m$ |
|---|---:|---:|---:|---|
| Pantheon (2018) | 1048 | $0.2989 \pm 0.0219$ | 1025.63 | $0.298 \pm 0.022$ |
| Pantheon+ (2022) | 1590 | $0.3314 \pm 0.0182$ | 1402.92 | $0.334 \pm 0.018$ |
| DES-SN5YR (2024) | 1829 | $0.3518 \pm 0.0168$ | 1640.08 | $0.352 \pm 0.017$ |
| DES-Dovekie (2025) | 1820 | $0.3302 \pm 0.0153$ | 1631.42 | $0.330 \pm 0.015$ |
| Union3 (2023) | 22 | $0.3558 \pm 0.0270$ | 23.96 | $0.356 \pm 0.028$ |
| Union3.1 UNITY1.7 (2026) | 22 | $0.3422 \pm 0.0258$ | 22.60 | $0.344^{+0.026}_{-0.025}$ |

### 3.2 Early-Universe Background, Sound Horizon ($r_s, r_d$), and Compressed CMB Validation

We include photons ($T_{\mathrm{CMB}}=2.7255\,\mathrm{K}$), two massless neutrinos, and one massive $m_\nu = 0.06\,\mathrm{eV}$ neutrino ($N_{\mathrm{eff}}=3.046$, $\omega_\nu = 0.06/93.14 = 6.442\times 10^{-4}$). We compute $z_*$ with Hu & Sugiyama (1996) Eq. (E-1) (using the exact coefficient $0.0783$) shifted by the constant RecFast/Planck offset $-1.99$, integrate $r_s(z_*)$ with 64-pt Gauss–Legendre quadrature including the massive-neutrino transition, and compute $r_d$ with Aubourg et al. (2015) scaled to Planck 2018 Table 2 (`aubourg_cal`: $55.228\exp[-72.3(\omega_\nu+0.0006)^2]/(\omega_m^{0.25351}\omega_b^{0.12807})$ Mpc).

**Calibration check against Planck 2018 Table 2 and exact sound-horizon integral** (with $z_d = z_d^{\mathrm{EH98}} + 39.22$):

| Model / Column | $z_*$ (Planck) | $r_*$ [Mpc] (Planck) | $r_d^{\mathrm{aub}}$ [Mpc] (Planck) | $r_d^{\mathrm{brieden}}$ [Mpc] |
|---|---|---|---|---|
| TT,TE,EE+lowE | 1089.949 (1089.95) | 144.389 (144.39) | 147.052 (147.05) | 147.021 |
| +lensing | 1089.918 (1089.92) | 144.433 (144.43) | 147.093 (147.09) | 147.057 |
| +lensing+BAO | 1089.793 (1089.80) | 144.568 (144.57) | 147.210 (147.21) | 147.159 |

Exact numerical logarithmic derivatives of the sound-horizon integral at Planck give $\partial\ln r_d/\partial\ln\omega_m = -0.2580$ (Aubourg: $-0.2535$, DESI DR2 Eq. (2) rounded Brieden: $-0.23$) and $\partial\ln r_d/\partial\ln\omega_b = -0.1288$ (Aubourg: $-0.1281$, Brieden: $-0.13$). At the Union3.1 compromise $\Lambda$CDM fit ($\omega_m=0.14058, \omega_b=0.02239$), `aubourg_cal` gives $147.717\,\mathrm{Mpc}$ vs exact integral $147.726\,\mathrm{Mpc}$ ($0.006\%$ error), while rounded Brieden gives $147.621\,\mathrm{Mpc}$ ($0.071\%$ error).

**DESI DR2 + `CamSpec_PR4` early-Universe check:** $\Delta\chi^2_{\mathrm{MAP}} = 8.02$ ($2.37\sigma$) vs DESI DR2 Table III published $\Delta\chi^2_{\mathrm{MAP}} = 8.0$ ($2.4\sigma$), with $(w_0, w_a) = (-0.437, -1.666)$ (`results_main.json`, `DR2|NO_SN|CamSpec_PR4`) vs published $(-0.43 \pm 0.22, -1.72 \pm 0.64)$!

---

## 4. Verification of the E-Value Property ($\mathbb{E}_{\Lambda\mathrm{CDM},\phi^*}[E] \le 1$)

1. **Linear-nuisance exact check** (`verify_evalue_property.py`): On a random $20\times 3$ correlated Gaussian linear-nuisance model, $\max|MA| = 6.98\times 10^{-16}$, $\max|MCM-M| = 6.66\times 10^{-16}$, and $5\times 10^4$ MC draws give $\hat{\mathbb{E}}[E_{\mathrm{PLR}}] = 0.990 \pm 0.034$ ($\phi^*=0$), $0.964 \pm 0.025$ ($\phi^*=[5,-3,2]$), and $1.036 \pm 0.057$ ($\phi^*=[50,-30,20]$).
2. **Variance-reduced exact nonlinear importance-sampling audit** on the actual 37-dim contrast likelihood (`DESI DR2 + Union3.1 + CamSpec_PR4`): Because far-corner likelihood ratios have exponentially rare tails that starve forward MC, we use the null-matched alternative proposal $Q_k = \mathcal{N}(\mu(\theta_k,\phi_k^*), C)$ so that $W_k(y) = \exp(-\frac{1}{2}[\chi^2(\theta_0,\phi^*)-\chi^2(\theta_k,\phi_k^*)+\chi^2_{\mathrm{prof}}(\theta_k)-\chi^2_{\mathrm{prof}}(\theta_0)]) \equiv 1$ identically in the linear limit. At the interior joint-fit point $(-0.74, -0.85)$ ($n_{\mathrm{IS}} = 200$ exact nonlinear 3D LM solves per $\phi^*$):

| True $\Lambda$CDM $\phi^* = (\Omega_m, h, \omega_b)$ | $c_{\mathrm{mis}}$ | IS $\mathbb{E}[E_{\mathrm{PLR}}]$ | IS $\mathbb{E}[\mathrm{BF}_{\mathrm{broad}}]$ | Fwd $\mathbb{P}(E_{\mathrm{mix\text{-}PLR}} \ge 20)$ | Fwd $\mathbb{E}[E_{\mathrm{prof}}]$ | Fwd $\mathbb{E}[\mathrm{BF}_{\mathrm{narrow}}]$ |
|---|---:|---:|---:|---:|---:|---:|
| Planck18+lensing $(0.3153, 0.6736, 0.02237)$ | 9.44 | $0.9938 \pm 0.0072$ | $0.9937 \pm 0.0073$ | 0.0002 | $4.03\times 10^{-7}$ | $3.02\times 10^{-2}$ |
| DESI compromise $(0.3027, 0.6817, 0.02225)$ | 10.04 | $0.9971 \pm 0.0068$ | $0.9992 \pm 0.0068$ | 0.0008 | $4.19\times 10^{-7}$ | $3.86\times 10^{-1}$ |
| Low-$\Omega_m$/high-$h$ $(0.2900, 0.6950, 0.02210)$ | 10.71 | $0.9999 \pm 0.0071$ | $1.0042 \pm 0.0072$ | 0.0006 | $4.60\times 10^{-7}$ | $4.12\times 10^{5}$ |
| High-$\Omega_m$/low-$h$ $(0.3400, 0.6500, 0.02260)$ | 8.34 | $0.9926 \pm 0.0063$ | $0.9882 \pm 0.0063$ | 0.0008 | $5.86\times 10^{-7}$ | $5.82\times 10^{5}$ |
| SH0ES-like $(0.2700, 0.7300, 0.02230)$ | 12.03 | $0.9920 \pm 0.0081$ | $1.0003 \pm 0.0082$ | 0.0002 | $2.60\times 10^{-7}$ | $7.13\times 10^{25}$ |

*Key findings:* (i) Across all five $\phi^*$ spanning $\pm 5\sigma$ and SH0ES $h=0.73$, both $E_{\mathrm{PLR}}$ and $\mathrm{BF}_{\mathrm{broad}}$ satisfy $\mathbb{E}[E] = 1.00$ within $\le 1.2\sigma$ ($\mathrm{SE} \le 0.0082$); (ii) forward Type-I error ($N=5000$ draws, $15\times 15$ grid) is $0.0002$–$0.0008$, i.e. $60$–$250\times$ below the Markov bound $0.05$; (iii) $E_{\mathrm{mix\text{-}prof}}$ is strictly $\le 1$ ($\sim 4\times 10^{-7}$); (iv) a **narrow misspecified** Bayes factor (`BF_narrow`, Planck-like $\sigma=[0.006, 0.005, 0.00015]$) catastrophically fails uniformity ($\mathbb{E}[E] = 4\times 10^5$ to $7\times 10^{25}$ when $\phi^*$ shifts!); (v) cross-probe universal inference ($n_{\mathrm{MC}} = 80$, `CS->B` on exact nonlinear 37-dim likelihood) gives $\hat{\mathbb{E}}[E_{\mathrm{UI}}] = 0.128 \pm 0.031$, $\mathbb{P}(E \ge 20) = 0$. (In the full 25-point $5\times 5$ IS sweep saved in `results_verify.json` at $n_{\mathrm{IS}}=80$, `mean_25pt = 0.909 ± 0.070` with `max_pt = 1.933` at `(-0.75,+0.25)` for `Planck18_lensing`, and `mean_25pt = 0.898 ± 0.073` with `max_pt = 2.736` at `(-1.0,-2.0)` for `SH0ES_h073`, while boundary-clipped / far-corner points with $w_0+w_a > 0$ hit the `exp(-50) = 1.93e-22` clip floor due to heavy-tailed proposal mismatch at $c_{\mathrm{mis}} \ge 165$ rather than a validity violation.)

![Method comparison and nonlinear IS audit](figures/fig2_methods_and_null_audit.png)

---

## 5. Full Release-History Evaluation (36 Tuples, Default $30\times 30$ Box)

Values below use `aubourg_cal` $r_d$, Default box $[-1.5,-0.5]\times[-2.0,1.0]$ ($30\times 30$ endpoint grid matching arXiv:2607.28918v3), and broad flat nuisance box $\Phi$ (for $E_{\mathrm{prof}}$ and $\mathrm{BF}_{\mathrm{broad}}$). **Threshold is $20$ ($\alpha=0.05$); Markov bound is $p \le 1/E$.**

| DESI | SN Compilation | CMB | $\Delta\chi^2_{\mathrm{MAP}}$ | $\sigma_{\mathrm{Wilks}}$ | $E_{\mathrm{mix\text{-}PLR}}$ | $\mathrm{BF}_{\mathrm{broad}}$ | $E_{\mathrm{prof}}$ | Reject? |
|---|---|---|---:|---:|---:|---:|---:|:---:|
| DR1 | Pantheon (2018) | P15 | 1.91 | 0.87 | 0.060 | 0.061 | $3.68\times 10^{-7}$ | |
| DR1 | Pantheon (2018) | P18 | 3.19 | 1.27 | 0.115 | 0.118 | $6.50\times 10^{-7}$ | |
| DR1 | Pantheon (2018) | PR4 | 3.52 | 1.37 | 0.134 | 0.136 | $5.88\times 10^{-7}$ | |
| DR1 | Pantheon+ (2022) | P15 | 5.32 | 1.81 | 0.238 | 0.240 | $1.45\times 10^{-6}$ | |
| DR1 | Pantheon+ (2022) | P18 | 5.91 | 1.94 | 0.322 | 0.326 | $1.79\times 10^{-6}$ | |
| DR1 | Pantheon+ (2022) | PR4 | 6.26 | 2.02 | 0.378 | 0.381 | $1.64\times 10^{-6}$ | |
| DR1 | DES-SN5YR (2024)* | P15 | 14.58 | 3.40 | **26.193** | 26.317 | $1.59\times 10^{-4}$ | $\checkmark$* |
| DR1 | DES-SN5YR (2024)* | P18 | 14.83 | 3.43 | **29.922** | 30.231 | $1.65\times 10^{-4}$ | $\checkmark$* |
| DR1 | DES-SN5YR (2024)* | PR4 | 15.29 | 3.49 | **36.895** | 37.152 | $1.59\times 10^{-4}$ | $\checkmark$* |
| DR1 | DES-Dovekie (2025) | P15 | 8.40 | 2.43 | 1.136 | 1.148 | $6.80\times 10^{-6}$ | |
| DR1 | DES-Dovekie (2025) | P18 | 9.04 | 2.55 | 1.571 | 1.596 | $8.59\times 10^{-6}$ | |
| DR1 | DES-Dovekie (2025) | PR4 | 9.46 | 2.62 | 1.899 | 1.919 | $8.10\times 10^{-6}$ | |
| DR1 | Union3 (2023)* | P15 | 10.31 | 2.76 | 5.428 | 5.487 | $3.39\times 10^{-5}$ | |
| DR1 | Union3 (2023)* | P18 | 11.25 | 2.91 | 8.637 | 8.773 | $4.92\times 10^{-5}$ | |
| DR1 | Union3 (2023)* | PR4 | 11.69 | 2.98 | 10.539 | 10.637 | $4.67\times 10^{-5}$ | |
| DR1 | Union3.1 (2026) | P15 | 7.48 | 2.26 | 1.264 | 1.281 | $7.88\times 10^{-6}$ | |
| DR1 | Union3.1 (2026) | P18 | 8.47 | 2.45 | 2.095 | 2.132 | $1.19\times 10^{-5}$ | |
| DR1 | Union3.1 (2026) | PR4 | 8.89 | 2.52 | 2.532 | 2.560 | $1.12\times 10^{-5}$ | |
| DR2 | Pantheon (2018) | P15 | 1.36 | 0.66 | 0.029 | 0.029 | $1.21\times 10^{-7}$ | |
| DR2 | Pantheon (2018) | P18 | 2.53 | 1.08 | 0.052 | 0.053 | $2.04\times 10^{-7}$ | |
| DR2 | Pantheon (2018) | PR4 | 2.85 | 1.17 | 0.060 | 0.060 | $1.85\times 10^{-7}$ | |
| DR2 | Pantheon+ (2022) | P15 | 6.38 | 2.04 | 0.272 | 0.273 | $1.14\times 10^{-6}$ | |
| DR2 | Pantheon+ (2022) | P18 | 7.12 | 2.19 | 0.396 | 0.398 | $1.54\times 10^{-6}$ | |
| DR2 | Pantheon+ (2022) | PR4 | 7.59 | 2.28 | 0.490 | 0.491 | $1.50\times 10^{-6}$ | |
| DR2 | DES-SN5YR (2024)* | P15 | 16.75 | 3.68 | **51.296** | 51.272 | $2.14\times 10^{-4}$ | $\checkmark$* |
| DR2 | DES-SN5YR (2024)* | P18 | 17.35 | 3.76 | **69.423** | 69.662 | $2.69\times 10^{-4}$ | $\checkmark$* |
| DR2 | DES-SN5YR (2024)* | PR4 | 18.01 | 3.84 | **94.565** | 94.550 | $2.89\times 10^{-4}$ | $\checkmark$* |
| DR2 | DES-Dovekie (2025) | P15 | 9.42 | 2.61 | 1.247 | 1.251 | $5.19\times 10^{-6}$ | |
| DR2 | DES-Dovekie (2025) | P18 | 10.25 | 2.75 | 1.891 | 1.904 | $7.29\times 10^{-6}$ | |
| DR2 | DES-Dovekie (2025) | PR4 | 10.81 | 2.84 | 2.450 | 2.457 | $7.46\times 10^{-6}$ | |
| DR2 | Union3 (2023)* | P15 | 12.01 | 3.03 | 8.237 | 8.258 | $3.49\times 10^{-5}$ | |
| DR2 | Union3 (2023)* | P18 | 13.22 | 3.21 | 15.108 | 15.198 | $5.93\times 10^{-5}$ | |
| DR2 | Union3 (2023)* | PR4 | 13.81 | 3.29 | 19.751 | 19.770 | $6.12\times 10^{-5}$ | |
| DR2 | Union3.1 (2026) | P15 | 8.79 | 2.50 | 1.554 | 1.560 | $6.58\times 10^{-6}$ | |
| DR2 | Union3.1 (2026) | P18 | 9.98 | 2.71 | 2.842 | 2.863 | $1.12\times 10^{-5}$ | |
| DR2 | Union3.1 (2026) | PR4 | 10.52 | 2.79 | 3.629 | 3.638 | $1.12\times 10^{-5}$ | |

*Asterisks mark superseded SN releases (replaced by DES-Dovekie and Union3.1). Pre-Planck Gaussian nuisance priors (`NUIS_GAUSS_PRE`) on DR2+PR4 give `E_prof` $= 3.24\times 10^{-5}$ (Pantheon+), $1.54\times 10^{-4}$ (DES-Dovekie), $1.81\times 10^{-4}$ (Union3.1). BAO+CMB without SN gives $E_{\mathrm{mix\text{-}PLR}} = 1.030$ (DR1+PR4) and $1.335$ (DR2+PR4). Union3.1 UNITY1.8 gives $2.741$ (DR2+PR4) and $2.155$ (DR2+P18). `Planck2018_AL` (lensing-marginalized CHW19 row 4) lowers DR2 results further: $0.177$ (Pantheon+), $0.696$ (DES-Dovekie), $0.746$ (Union3.1), $3.689$ (Union3), $28.465$ (DESY5).*

**Best-fit 5D parameters at DR2 + `CamSpec_PR4`:**
- Pantheon+: $(\Omega_m, h, \omega_b, w_0, w_a) = (0.3109, 0.6750, 0.0223, -0.8531, -0.5208)$, Markov $p \le 1$ ($E=0.490$).
- DES-Dovekie: $(0.3129, 0.6733, 0.0223, -0.8205, -0.6410)$, Markov $p \le 0.408$.
- Union3.1: $(0.3214, 0.6646, 0.0223, -0.7382, -0.8498)$, Markov $p \le 0.276$.
- DES-SN5YR*: $(0.3187, 0.6673, 0.0223, -0.7660, -0.7770)$, Markov $p \le 0.0106$.
- Union3*: $(0.3267, 0.6594, 0.0223, -0.6849, -0.9940)$, Markov $p \le 0.0506$.

![Release history e-values](figures/fig1_release_history.png)

### 5.1 Pre-Registered Future Weights & Historical Weight Sensitivity

Historical release weights can no longer be pre-registered; we fix the **future-release weighting rule** now (ahead of DESI DR3, Roman/Rubin SN compilations, and joint CMB-S4/SO/Planck+ACT+SPT releases):
- **DESI BAO**: observing-time shares $(1/9, 3/9, 5/9)$ for (DR1, DR2, DR3), matching arXiv:2607.28918v3;
- **SN lineage**: $(1/3, 1/3, 1/3)$ for (previous release, current release, next major compilation);
- **CMB**: $(1/6, 2/6, 2/6, 1/6)$ for (Planck 2015, Planck 2018 PR3, CamSpec PR4, next joint CMB release).
- **Chronological joint-snapshot alternative**: $(1/9, 3/9, 5/9)$ for (DR1-era, DR2-era, DR3-era).

| SN Lineage | Latest DR2+PR4 | Oracle Max (invalid) | Cart. Eq. | BAO×SN Eq. (PR4) | Chrono-2 (PR4) | Future-Res. Cart. | Future-Res. Chrono | $E_{\mathrm{DR3}}$ needed for 20 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Pantheon (P→P+) | 0.490 | 0.490 | 0.212 | 0.265 | 0.312 | 0.056 | 0.178 | 35.7 |
| DES (Y5→Dovekie) | 2.450 | 94.565 | **26.541** | **33.952** | 19.673 | 8.244 | 4.916 | 27.2 |
| Union (U3→U3.1) | 3.629 | 19.751 | 6.801 | 9.113 | 7.084 | 2.047 | 2.381 | 31.7 |

**Important methodological lesson on superseded systematic errors:** In the DES lineage, an equal-weight Cartesian average across all 12 `(DR1, DR2) × (DESY5, Dovekie) × (P15, P18, PR4)` tuples hits `26.541 > 20` **solely because of the superseded DES-SN5YR (2024) release** (which Popovic et al. 2025 showed had a low-$z$ calibration offset that inflated $\Delta\chi^2$ by $+7.2$!). Fixed-weight averaging preserves $\frac{1}{2} E_1$ permanently — underscoring that validity relies strictly on each release's own likelihood being unbiased under $H_0$. Scanning the historical SN weight $w_{\mathrm{SN2}}$ at DR2+PR4 interpolates linearly from $94.565$ ($w_{\mathrm{Dov}}=0$) to $2.450$ ($w_{\mathrm{Dov}}=1$), crossing $20$ at $w_{\mathrm{Dov}} = 0.809$; for Union it runs from $19.751$ to $3.629$. Scanning $w_{\mathrm{DR2}}$ at latest SN+PR4 stays strictly below $20$ for every weight $w_{\mathrm{DR2}} \in [0, 1]$ (`P+`: $0.378$–$0.490$; `Dovekie`: $1.899$–$2.450$; `Union3.1`: $2.532$–$3.629$).

---

## 6. Alternative Valid Constructions, Sensitivities & Full-CMB+Lensing Check

### 6.1 Prior-Free Cross-Probe Universal Inference & Independent Per-Probe Product (DR2 + CamSpec PR4)

| SN Sample | $E_{\mathrm{UI}}^{\mathrm{CS}\to\mathrm{B}}$ | $E_{\mathrm{UI}}^{\mathrm{BC}\to\mathrm{S}}$ | $E_{\mathrm{UI}}^{\mathrm{BS}\to\mathrm{C}}$ | $\bar E_{\mathrm{UI}}$ (avg 3) | $E_{\mathrm{BAO}}^{\mathrm{ind}}$ | $E_{\mathrm{SN}}^{\mathrm{ind}}$ | $E_{\mathrm{CMB}}^{\mathrm{ind}}$ | $E_{\mathrm{prod}}^{\mathrm{ind}}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Pantheon+ | 0.003 | 0.000 | 0.000 | 0.001 | 0.517 | 0.374 | 0.833 | 0.161 |
| DES-Dovekie | 0.483 | 0.000 | 0.000 | 0.161 | 0.517 | 0.950 | 0.833 | 0.409 |
| Union3.1 | 0.934 | 0.001 | 0.000 | 0.312 | 0.517 | 0.830 | 0.833 | 0.357 |
| Union3* | 0.687 | 0.027 | 0.000 | 0.238 | 0.517 | 1.171 | 0.833 | 0.504 |
| DES-SN5YR* | 0.817 | 0.000 | 0.000 | 0.272 | 0.517 | 1.319 | 0.833 | 0.567 |

Because `BAO+CMB` alone prefers $(-0.45, -1.64)$, far from SN's $w_0 \approx -0.8$, $E_{\mathrm{UI}}^{\mathrm{BC}\to\mathrm{S}} \approx 0$. And because compressed CMB has 3 obs and 3 nuisance params, $E_{\mathrm{CMB}}^{\mathrm{ind}} = 0.833 < 1$ identically.

### 6.2 Prior-Specification Sensitivity ($E_{\mathrm{mix\text{-}PLR}}$, DR2 + CamSpec PR4)

| SN Sample | Narrow | Default | Wide | Ong | Thawing ($40\times 25$) | Freezing ($80\times 80$) |
|---|---:|---:|---:|---:|---:|---:|
| Pantheon+ | 2.060 | 0.490 | 0.147 | 0.068 | 6.405 | 0.006 |
| DES-Dovekie | 8.031 | 2.450 | 0.735 | 0.376 | 16.454 | 0.009 |
| Union3.1 | 4.290 | 3.629 | 1.092 | 0.546 | 8.455 | 0.006 |
| Union3* | 9.801 | 19.751 | 6.032 | 3.015 | 16.935 | 0.011 |
| DES-SN5YR* | 139.088 | 94.565 | 28.372 | 14.444 | 221.148 | 0.121 |

Remarkably, **none of the three current SN lineages reaches 20 under any of the six specifications** — not even the narrowly aligned Caldwell–Linder thawing band! (Even the superseded DES-SN5YR drops below 20 under the Ong box, $14.444$.)

### 6.3 LRG2 Removal Sensitivity (DR2 without LRG2 + CamSpec PR4, Default box)

Removing DESI DR2's LRG2 bin ($z_{\mathrm{eff}}=0.706$) collapses every SN lineage by $3.0$–$6.3\times$:
- Pantheon+: $\Delta\chi^2 = 5.30$, $E_{\mathrm{mix\text{-}PLR}} = 0.166$ ($\mathrm{BF}=0.167$);
- DES-Dovekie: $\Delta\chi^2 = 7.96$, $E_{\mathrm{mix\text{-}PLR}} = 0.627$ ($\mathrm{BF}=0.630$);
- Union3.1: $\Delta\chi^2 = 7.44$, $E_{\mathrm{mix\text{-}PLR}} = 0.829$ ($\mathrm{BF}=0.832$);
- Union3*: $\Delta\chi^2 = 10.19$, $E_{\mathrm{mix\text{-}PLR}} = 3.470$;
- DES-SN5YR*: $\Delta\chi^2 = 14.20$, $E_{\mathrm{mix\text{-}PLR}} = 15.003$ (falls below 20!).

![Prior, weight, and LRG2 sensitivity](figures/fig3_sensitivity.png)

### 6.4 Sound-Horizon ($r_d$) Formula Sensitivity

Switching from `aubourg_cal` (matches Planck 2018 Table 2 to $0.002\%$ and exact integral to $0.006\%$) to DESI DR2 Eq. (2)'s rounded `brieden` formula ($\omega_m^{-0.23}$ instead of $-0.2535$) shifts $r_d$ by $-0.096\,\mathrm{Mpc}$ at the Union3.1 $\Lambda$CDM fit vs $-0.060\,\mathrm{Mpc}$ at the $w_0w_a$CDM fit, raising $\Delta\chi^2$ by $+0.35$ to $+0.49$ and $E_{\mathrm{mix\text{-}PLR}}$ by $+19\%$ to $+28\%$:
- Pantheon+: $0.490 \to 0.584$; DES-Dovekie: $2.450 \to 3.032$; Union3.1: $3.629 \to 4.423$; DESY5*: $94.565 \to 121.077$. No threshold decision changes.

### 6.5 Approximate Full-CMB+Lensing Upper-Bound Sensitivity (NOT a Full $C_\ell$ E-Value)

Full Planck/ACT/SPT $C_\ell$ + lensing likelihoods increase $\Delta\chi^2_{\mathrm{MAP}}$ relative to early-Universe compression by $+2.69$ to $+3.88$. Scaling $E_{\mathrm{mix\text{-}PLR}}$ by $\exp(\Delta\Delta\chi^2/2)$ yields an approximate upper bound (CMB lensing also tightens the 2D $(w_0,w_a)$ ellipse, reducing the Occam factor slightly — e.g. DESI DR2 Table I gives $\sigma_{w_0}\sigma_{w_a}$ ratio $0.86$ for BAO+CMB, closer to $0.90$–$0.98$ with SN):

| Dataset (Source of published full $\Delta\chi^2$) | Early $\Delta\chi^2$ | Full $\Delta\chi^2$ ($\sigma$) | Boost $\times$ | Scaled $E_{\mathrm{DR2}}$ | Scaled eq(DR1,DR2) | Scaled fut($\frac{1}{9},\frac{3}{9}$) |
|---|---:|---:|---:|---:|---:|---:|
| Pantheon+ (2503.14738, CamSpec+P+ACT lens.) | 7.59 | 10.70 (2.8$\sigma$) | 4.74 | 2.32 | 2.06 | 0.97 |
| DES-Dovekie (2511.07517v3, P+ACT+SPT) | 10.81 | 13.50 (3.2$\sigma$) | 3.84 | 9.42 | 8.36 | 3.95 |
| DES-Dovekie (2601.19424v2, CamSpec+P+ACT lens.) | 10.81 | 14.30 (3.4$\sigma$) | 5.73 | 14.05 | 12.47 | 5.89 |
| **Union3.1 UNITY1.7 (2601.19424v2, CamSpec+P+ACT lens.)** | **10.52** | **14.40 (3.4$\sigma$)** | **6.97** | **25.31** | **21.48** | **10.40** |
| Union3* (2503.14738, CamSpec+P+ACT lens.) | 13.81 | 17.40 (3.8$\sigma$) | 6.03 | 119.14 | 91.36 | 46.78 |
| DES-SN5YR* (2503.14738, CamSpec+P+ACT lens.) | 18.01 | 21.00 (4.2$\sigma$) | 4.46 | 421.67 | 293.09 | 158.84 |

(Note: Hoyt et al. 2026 also report $\Delta\chi^2 = -13.2$ ($3.2\sigma$) for an updated Pantheon+ host-mass reanalysis whose catalog is not yet in `CobayaSampler/sn_data`; applying the same gap gives $E_{\mathrm{DR2}}\sim 8.1 < 20$.) Thus only **Union3.1** under single-look or equal-weight full-CMB+lensing (and before accounting for the Union3$\to$Union3.1 or CMB-history averaging penalties and Fisher tightening) sits near threshold 20.

---

## 7. Convergence Tables & Weakest Step

**Prior-grid convergence** (`DR2 + SN + CamSpec_PR4`, Default box): Endpoint grids (`np.linspace`) carry the exact $(n/(n-1))^2$ endpoint spacing factor relative to the continuum integral (`(30/29)^2 / (120/119)^2 = 1.0524`, matching `ep30/ep120 = 0.9502 = 1/1.0524`); midpoint grids converge to 5 digits by $n=30$:

| SN Sample | ep $n=15$ | ep $n=30$ | ep $n=60$ | ep $n=120$ | mid $n=15$ | mid $n=30$ | mid $n=60$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| Pantheon+ | 0.4665 | 0.4900 | 0.5071 | 0.5157 | 0.52581 | 0.52441 | 0.52441 |
| DES-Dovekie | 2.3270 | 2.4500 | 2.5352 | 2.5783 | 2.64210 | 2.62185 | 2.62185 |
| Union3.1 | 3.4127 | 3.6292 | 3.7515 | 3.8132 | 3.87082 | 3.87593 | 3.87535 |
| DES-SN5YR* | 89.3024 | 94.5651 | 97.8537 | 99.5189 | 101.11047 | 101.19845 | 101.19827 |

**3D Gauss–Hermite nuisance-integral convergence** ($\mathrm{BF}_{\mathrm{broad}}$, $q^3$ nodes):

| SN Sample | $q=1$ (Laplace) | $q=3$ | $q=5$ | $q=7$ |
|---|---:|---:|---:|---:|
| DES-Dovekie | 2.45710 | 2.45721 | 2.45720 | 2.45720 |
| Union3.1 | 3.63823 | 3.63827 | 3.63827 | 3.63827 |
| DES-SN5YR* | 94.55151 | 94.55049 | 94.55037 | 94.55037 |

![Grid and Gauss-Hermite convergence](figures/fig4_convergence.png)

### Weakest Step / Scope Limitations

1. **Compressed CMB rather than full $C_\ell$ + lensing likelihood** (the reason our verdict is `partial`): Our compressed CMB likelihoods omit late-ISW and CMB-lensing $\Delta\chi^2$ power ($+2.7$ to $+3.9$), and full Planck/ACT/SPT Boltzmann integration across 8 parameters cannot be run on 1 CPU core without CAMB/CLASS in budget. Section 6.5 bounds that gap approximately, identifying Union3.1 (single-look/equal-weight) as the sole borderline case.
2. **Nonlinearity in $E_{\mathrm{mix\text{-}PLR}}$**: Exact $\mathbb{E}[E_{\mathrm{PLR}}] = 1$ holds in the linear-nuisance Gaussian limit; our exact nonlinear IS audit checks the interior point $(-0.74, -0.85)$ to $\pm 0.007$ across 5 $\phi^*$ values (all $\approx 0.992$–$1.000$), rather than proving a global analytic upper bound over all $(\theta_j, \phi^*) \in \mathcal{G}\times\Phi$. (For an unconditional finite-sample guarantee, use `E_mix_prof` or `E_UI`, both strictly $\le 1$ mathematically and well below $1$ on all datasets.)
3. **Cross-lineage SN overlap & superseded-release contamination**: Pantheon+, DES-Dovekie, and Union3.1 share low-$z$ SNe and cannot be multiplied; superseded releases with subsequently corrected systematics (DES-SN5YR) permanently elevate fixed-weight arithmetic averages.
4. **Conditioning on CPL and Gaussian BAO likelihoods**: As in arXiv:2607.28918v3, results assume flat $w_0w_a$CDM and DESI's published Gaussian BAO covariance. Also, Hoyt et al. (2026)'s corrected Pantheon+ catalog is not yet in `CobayaSampler/sn_data`.

---

## 8. Exact Reproduce Command & File Inventory

Files in `submission/PC-015573/`:
- `cosmology_likelihoods.py` — self-consistent flat $w_0w_a$CDM + $0.06\,\mathrm{eV}$ $\nu$ cosmology, BAO, $M_B$-invariant SN (Chebyshev-compressed), and compressed CMB likelihoods;
- `sequential_evalue.py` — batched Levenberg–Marquardt 3D profiler, 3D Gauss–Hermite integrator, 36-tuple matrix, UI, independent product, prior/LRG2/weight sensitivities, convergence suite;
- `verify_evalue_property.py` — arXiv:2607.28918v3 reproduction, linear-nuisance exact check, nonlinear IS audit, double-counting violation proof/MC, UI null check;
- `extra_checks.py` — midpoint convergence, exact published full-CMB+lensing scaling table, $r_d$ formula check, interior IS audit across 5 $\phi^*$ points;
- `fetch_data.py` — downloads and SHA-256 verifies all public BAO & SN datasets;
- `make_figures.py` — produces `figures/fig1..fig4_*.png`;
- `data/` — small BAO (`dr1/`, `dr2/`) and Union3/Union3.1 (`sn_small/`) data files;
- `results/` — `results_main.json`, `results_verify.json`, `results_extra.json`.

To reproduce from scratch (1 CPU core, `<3 GB` RAM; ~12 min total including downloads):
```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
export TMPDIR=$PWD/.tmp/PC-015573
python3 submission/PC-015573/fetch_data.py --bao-dir .tmp/PC-015573/bao_data --sn-dir .tmp/PC-015573/sn_data
python3 -u submission/PC-015573/cosmology_likelihoods.py
python3 -u submission/PC-015573/sequential_evalue.py --bao-dir submission/PC-015573/data --sn-dir .tmp/PC-015573/sn_data --out .tmp/PC-015573/results_main.json
python3 -u submission/PC-015573/verify_evalue_property.py --bao-dir submission/PC-015573/data --sn-dir .tmp/PC-015573/sn_data --out .tmp/PC-015573/results_verify.json --n-is 80 --n-fwd 5000
python3 -u submission/PC-015573/extra_checks.py --bao-dir submission/PC-015573/data --sn-dir .tmp/PC-015573/sn_data --main-json .tmp/PC-015573/results_main.json --out .tmp/PC-015573/results_extra.json
python3 submission/PC-015573/make_figures.py --main-json .tmp/PC-015573/results_main.json --verify-json .tmp/PC-015573/results_verify.json --extra-json .tmp/PC-015573/results_extra.json --out-dir submission/PC-015573/figures
```
