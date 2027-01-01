# PC-015573: Multi-Probe Sequential E-Value Test of Flat $\Lambda$CDM vs CPL Dark Energy Across BAO, Supernova, and CMB Release Histories

**Verdict: `partial`**

We construct, mathematically prove finite-sample validity for, audit by simulation, and evaluate on real public likelihoods a multi-probe sequential e-value test of flat $\Lambda$CDM ($w_0 = -1, w_a = 0$) against CPL dynamical dark energy ($w(a) = w_0 + w_a(1-a)$) across:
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

### Headline Answer (Default box $[-1.5, -0.5] \times [-2.0, 1.0]$, threshold $1/\alpha = 20$ at $\alpha = 0.05$)

Our **primary composite-null e-value** is the **Rao–Blackwellized Gaussian Data-Fission Split-LRT** $\bar{E}_{\mathrm{fiss}}$ with canonical $1/3:2/3$ Fisher-information split ($\tau = \sqrt{2}$, $\mathrm{Cov}(D_1) = 3 C$, $\mathrm{Cov}(D_2) = \frac{3}{2} C$), evaluated via antithetic 5D-focused importance sampling ($M = 1200$ draws, which is itself an exact finite-sample e-value for every $M \ge 1$ by Tonelli's theorem; Section 2.3). Unlike the profile-likelihood-ratio mixture $R_{\mathrm{mix\text{-}PLR}}$ — which we prove violates $\mathbb{E}_{H_0}[R] \le 1$ because the cosmological nuisance Jacobian $A_\theta$ varies with $(w_0, w_a)$ and therefore relabel strictly as an **approximate benchmark, not an e-value** — $\bar{E}_{\mathrm{fiss}}$ has a complete finite-sample proof of $\sup_{\phi^* \in \Phi} \mathbb{E}_{\Lambda\mathrm{CDM}, \phi^*}[\bar{E}_{\mathrm{fiss}}] \le 1$ under the exact Gaussian likelihood model with **zero linearity or constant-Jacobian assumption**, while retaining genuine detection power above threshold 20.

1. **With full public BAO + full public SN + compressed Planck PR4 early-Universe CMB (`CamSpec_PR4`)**, **no current SN lineage reaches threshold 20 under any proved finite-sample e-value** — neither at the latest single look nor under any release-merging weighting rule:
   - **Pantheon+ (2022) + DESI DR2 + CamSpec PR4**: $\bar{E}_{\mathrm{fiss}} = 0.562 \pm 0.013$ ($\Delta\chi^2_{\mathrm{MAP}} = 7.59$, $2.28\sigma$); Cartesian equal-weight average across DR1/DR2 $\times$ Pantheon/Pantheon+ $\times$ P15/P18/PR4 $= 0.231 \pm 0.002$; future-reserved Cartesian $= 0.065$; future-reserved chronological $= 0.200$.
   - **DES-Dovekie (2025) + DESI DR2 + CamSpec PR4**: $\bar{E}_{\mathrm{fiss}} = 1.767 \pm 0.041$ ($\Delta\chi^2_{\mathrm{MAP}} = 10.81$, $2.84\sigma$); Cartesian equal-weight $= 7.314 \pm 0.071 < 20$; future-reserved Cartesian $= 2.283$; future-reserved chronological $= 1.553$. By contrast, the **superseded DES-SN5YR (2024)** achieves $\bar{E}_{\mathrm{fiss}} = 24.006 \pm 0.541 > 20$ at DR2+PR4 (confirming genuine detection power above threshold 20!), before DES-Dovekie drops the latest value by $13.6\times$ to $1.767$.
   - **Union3.1 UNITY1.7 (2026) + DESI DR2 + CamSpec PR4**: $\bar{E}_{\mathrm{fiss}} = 1.593 \pm 0.036$ ($\Delta\chi^2_{\mathrm{MAP}} = 10.52$, $2.79\sigma$; UNITY1.8 $= 1.284 \pm 0.030$); Cartesian equal-weight $= 1.990 \pm 0.017$; future-reserved Cartesian $= 0.609$; future-reserved chronological $= 0.802$. Superseded Union3 (2023) yields $\bar{E}_{\mathrm{fiss}} = 5.265 \pm 0.123 < 20$ at DR2+PR4.
   - **Deterministic, distribution-free strictly finite-sample composite-null e-values** (requiring not even Gaussianity): posterior-mixture cross-probe Universal Inference $\bar{E}_{\mathrm{UI,mix}}$ ($\le 0.480$ on the 3 current lineages; $0.453$ on DESY5*), point-MLE cross-probe UI $\bar{E}_{\mathrm{UI}}$ ($\le 0.312$), exact mixture-over-profile $E_{\mathrm{mix\text{-}prof}}$ ($\le 1.12\times 10^{-5}$ broad $\Phi$; $\le 1.81\times 10^{-4}$ pre-Planck Gaussian), and strictly finite-sample independent per-probe products $E_{\mathrm{prod}}^{\mathrm{fiss}}$ ($\le 0.047$) and $E_{\mathrm{prod}}^{\mathrm{prof}}$ ($\le 8.13\times 10^{-10}$) are all strictly $< 1$ on all three current SN lineages.
   - **Relabeled approximate benchmarks (NOT proved e-values)**: the $30\times 30$ profile-likelihood-ratio mixture $R_{\mathrm{mix\text{-}PLR}}$ gives $0.490$ (Pantheon+), $2.450$ (DES-Dovekie), $3.629$ (Union3.1), $19.751$ (Union3*), and $94.565$ (DES-SN5YR*), closely tracking $\mathrm{BF}_{\mathrm{broad}}$ ($0.491, 2.457, 3.638, 19.770, 94.550$). Because $A_\theta$ varies with $\theta$, $R_{\mathrm{mix\text{-}PLR}}$ has null expectation strictly $> 1$ (e.g., $1.0428 \pm 0.0009$ at $(-0.6724, 0.4828)$ on DR2+Union3+PR4; linearized box mean $1.069$–$1.076$ across $\Phi$), and the independent per-probe PLR product $R_{\mathrm{prod}}^{\mathrm{indep}}$ ($\le 0.567$) has the same gap in its BAO and SN factors and is removed from the strictly finite-sample list.
2. **Why `partial` rather than `result`:** Full Planck/ACT/SPT $C_\ell$ + CMB-lensing likelihoods (requiring a Boltzmann solver such as CAMB/CLASS and 8D integration infeasible within our CPU budget) add $+2.69$ to $+3.88$ to $\Delta\chi^2_{\mathrm{MAP}}$ relative to early-Universe $(\theta_*, \omega_b, \omega_{bc})$ compression (comparing published exact values in arXiv:2503.14738, 2511.07517v3, and 2601.19424v2). A Laplace-calibrated scaling check (Section 6.4 — **not** a full $C_\ell$ e-value) keeps our primary proved $\bar{E}_{\mathrm{fiss}}$ well below 20 across all three current SN lineages (Pantheon+ $\sim 1.74$, DES-Dovekie $\sim 4.70$–$6.29$, Union3.1 $\sim 6.54$ single-look DR2 and $\sim 2.58$ future-reserved), while the approximate benchmark $R_{\mathrm{mix\text{-}PLR}}$ puts Union3.1 near the boundary ($\sim 25.31$ single-look, $\sim 21.48$ equal-weight DR1+DR2, $\sim 10.40$ future-reserved). Evaluating an exact full-$C_\ell$+lensing composite-null e-value remains open.

---

## 1. Literature Search & Relationship to Prior Work (up to Dec 2026)

We searched arXiv, INSPIRE-HEP, Zenodo, and GitHub up to December 2026:
- **Kim, Mota & Tamosiunas (2026), arXiv:2607.28918v3** (Oct 2026; GitHub `jinyoungkim927/desi-evalue-paper`; INSPIRE recid 3185170): **0 citations** in INSPIRE as of Dec 2026. They compute fixed-Planck DESI BAO mixture e-values ($M_{\mathrm{DR1}}=1.05$, $M_{\mathrm{DR2}}=33.97$, equal-weight $17.51$, observing-time $11.44$, no-LRG2 $0.49$) and one fixed-background joint DESI DR2 + compressed Planck 2018 (Chen et al. 2019) e-value ($2.19$ Default box), plus cross-prediction against published SN+CMB posteriors. They explicitly leave the multi-probe sequential e-value test using full SN and CMB likelihoods and consistent background treatment undone (Appendix B.6).
- **Composite-null e-value & data-fission methodology**: Wasserman, Ramdas & Balakrishnan (2020, *PNAS* 117:16880, arXiv:1912.11436, Universal Inference / Split-LRT); Rasines & Young (2023, *Biometrika* 110:597, arXiv:2102.02159, Gaussian data splitting); Leiner, Duan, Wasserman & Ramdas (2025, *JASA* 120:155, arXiv:2112.11079, Data Fission).
- **Cosmological datasets and likelihoods**: DESI Collaboration (2025, arXiv:2503.14738, DESI DR2 Table I/III, Eq. 2, Appendix A CamSpec PR4 compression from Lemos & Lewis 2023, arXiv:2302.12911); Popovic et al. (2025, arXiv:2511.07517v3, DES-Dovekie); Hoyt et al. (2026, arXiv:2601.19424v2, Union3.1 UNITY1.7/1.8); Chen, Huang & Wang (2019, arXiv:1808.05724, Planck 2018 PR3); Wang & Dai (2016, arXiv:1509.02198, Planck 2015).
- Web/INSPIRE/GitHub/Zenodo queries found no subsequent paper performing a multi-probe sequential e-value test across BAO, SN, and CMB release histories.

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

*Audit note:* Appendix B.7 of arXiv:2607.28918v3 states that its joint BAO+CMB Narrow box matches Table 1, whereas its public script `code/joint_cmb_analysis.py` defines `narrow = ((-1.0, -0.5), (-1.5, 0.0))` (reproducing $7.2003$). We use Table 1's boxes consistently throughout.

---

## 2. Mathematical Theory: Proved Composite-Null E-Values vs Approximate PLR Benchmarks

Let $\theta = (w_0, w_a)$ with null $\theta_0 = (-1, 0)$ (flat $\Lambda$CDM), and let $\phi = (\Omega_m, h, \omega_b) \in \Phi$ be the shared background nuisance parameters ($\Phi = [0.18, 0.50] \times [0.52, 0.85] \times [0.019, 0.025]$, volume $V_\Phi = 6.336 \times 10^{-4}$). The composite null hypothesis is $\mathcal{P}_0 = \{P_{\theta_0, \phi} : \phi \in \Phi\}$. A nonnegative statistic $E(D) \ge 0$ is a **valid composite-null e-value** if
$$\sup_{\phi \in \Phi} \mathbb{E}_{\theta_0, \phi}[E(D)] \le 1,$$
which by Markov's inequality implies $\sup_{\phi \in \Phi} \mathbb{P}_{\theta_0, \phi}(E(D) \ge 1/\alpha) \le \alpha$ (threshold $20$ for $\alpha = 0.05$).

### 2.1 Exact $M_B$- and $h$-Invariant SN Likelihood Projection

For an SN Ia compilation of $N$ distances with observed vector $\hat\mu$, covariance $C$, and theory $\mu_{\mathrm{th}}(z;\theta,\Omega_m,h,M_B) = 5\log_{10}[(1+z_{\mathrm{hel}})\chi(z_{\mathrm{HD}};\theta,\Omega_m)] + (M_B - 5\log_{10} h + 25)\mathbf{1}$, let $P$ be any $(N-1)\times N$ full-row-rank contrast matrix satisfying $P\mathbf{1} = 0$. Then $D_{\mathrm{SN}}^\perp = P\hat\mu \sim \mathcal{N}(P\mu_{\mathrm{th}}(\theta,\Omega_m), PCP^T)$ is **strictly independent of both $M_B$ and $h$**, with no improper prior needed. By the Sherman–Morrison identity,
$$P^T (P C P^T)^{-1} P = C^{-1} - \frac{C^{-1}\mathbf{1}\mathbf{1}^T C^{-1}}{\mathbf{1}^T C^{-1}\mathbf{1}} \equiv C_\perp^+,$$
matching Cobaya's `_marginalize_abs_mag()` operator identically. Thus $D = (D_{\mathrm{BAO}}, D_{\mathrm{SN}}^\perp, D_{\mathrm{CMB}}) \sim \mathcal{N}(\mu(\theta, \phi), C)$ with block-diagonal known covariance $C = \mathrm{diag}(C_{\mathrm{BAO}}, C_{\mathrm{SN}}^\perp, C_{\mathrm{CMB}})$ forms a strictly independent 3-probe Gaussian likelihood with shared parameters $(\theta, \phi)$ and zero double counting.

### 2.2 Why Fixed-Planck Plug-In Fails (Analytic Proof & Quantification)

If an analyst estimates $\hat\phi_{\mathrm{CMB}} = \phi^* + \delta\phi$ from the CMB with $\delta\phi \sim \mathcal{N}(0, \Sigma_\phi)$ independent of BAO noise $\varepsilon_B \sim \mathcal{N}(0, C_B)$ and plugs $\hat\phi_{\mathrm{CMB}}$ into the BAO likelihood ratio at a fixed alternative $\theta$ with signal offset $d = \mu_B(\theta,\phi^*) - \mu_B(\theta_0,\phi^*)$ and Jacobian $J_B = \partial\mu_B/\partial\phi$, writing $w = C_B^{-1} d$ and $V_{\mathrm{shift}} = w^T (J_B \Sigma_\phi J_B^T) w$ gives
$$\mathbb{E}_{\theta_0,\phi^*}\!\left[\frac{L_B(D_B\mid\theta,\hat\phi_{\mathrm{CMB}})}{L_B(D_B\mid\theta_0,\hat\phi_{\mathrm{CMB}})}\right] = \exp\!\left(+\frac{1}{2} V_{\mathrm{shift}}\right) > 1, \qquad \mathbb{P}_{\theta_0,\phi^*}(E \ge 20) = 1 - \Phi\!\left(\frac{\ln 20 + \frac{1}{2} d^T w}{\sqrt{d^T w + V_{\mathrm{shift}}}}\right).$$
With CamSpec PR4 (`sqrt(diag(Sigma_phi)) = [0.00802, 0.00579, 0.000146]`): at the DR2 MLE $(-0.856, -0.430)$, $d^T w = 16.43$, $V_{\mathrm{shift}} = 49.06$, $\mathbb{E}_{H_0}[E] = 4.49 \times 10^{10}$, and **$\mathbb{P}_{H_0}(E \ge 20) = 0.0830 > 0.05$**; over the Default box ($15\times 15$, $20{,}000$ MC draws), **$\mathbb{P}_{H_0}(E_{\mathrm{plug\text{-}in}} \ge 20) = 0.0552 \pm 0.0016 > 0.05$** ($100\times$ the oracle fixed-background rate $0.00055$).

### 2.3 Strictly Finite-Sample Proved Composite-Null E-Values (Primary & Secondary)

We construct **four** strictly finite-sample proved composite-null e-values and contrast them against **three** clearly relabeled approximate benchmarks:

| Construction | Finite-sample proof of $\sup_{\phi\in\Phi}\mathbb{E}_{\theta_0,\phi}[E]\le 1$? | Exact assumptions | DR2+DESY5*+PR4 (Power test) |
|---|---|---|---|
| **$\bar{E}_{\mathrm{fiss}}$ (Data-Fission Split-LRT, primary)** | **Yes (Theorem 1 below)** | Exact Gaussian $D\sim\mathcal{N}(\mu,C)$ with known $C$; **no** linearity or constant-Jacobian assumption | **$24.01 \pm 0.54$ ($>20$)** |
| **$\bar{E}_{\mathrm{UI,mix}}, \bar{E}_{\mathrm{UI}}$ (Cross-probe UI)** | **Yes (Theorem 2 below)** | Probe independence only (deterministic, distribution-free) | $0.453$ / $0.272$ |
| **$E_{\mathrm{mix\text{-}prof}}$ (Mixture-over-profile)** | **Yes (Theorem 3 below)** | Likelihood specification only (deterministic, distribution-free) | $2.89\times 10^{-4}$ (3D Occam) |
| **$E_{\mathrm{prod}}^{\mathrm{fiss}}, E_{\mathrm{prod}}^{\mathrm{prof}}$ (Proved per-probe products)** | **Yes (product of independent valid e-values)** | Probe independence (+ Gaussian $C$ for fission) | $0.066$ / $8.65\times 10^{-10}$ |
| $R_{\mathrm{mix\text{-}PLR}}$ *(approx. benchmark, NOT an e-value)* | **No** (exceeds 1 when $A_\theta \neq A_0$; Theorem 4) | Exact $=1$ only if $A_\theta \equiv A_0$ independent of $\theta$ | $94.565$ |
| $\mathrm{BF}_{\mathrm{broad}}$ *(Bayes factor, NOT uniform e-value)* | **No** (valid in $\pi_\Phi$-average, not $\sup_{\phi\in\Phi}$) | Flat prior $\pi_\Phi$ on $\Phi$ | $94.550$ |
| $R_{\mathrm{prod}}^{\mathrm{indep}}$ *(approx. benchmark, NOT an e-value)* | **No** (same $A_\theta \neq A_0$ gap in BAO and SN factors) | Exact $=1$ only if $A_\theta \equiv A_0$ per probe | $0.567$ |

#### Theorem 1 (Primary Construction: Rao–Blackwellized Gaussian Data-Fission Split-LRT $\bar{E}_{\mathrm{fiss}}$)

Let $D \sim \mathcal{N}(\mu(\theta_0, \phi^*), C)$ with known symmetric positive-definite covariance $C \in \mathbb{R}^{r \times r}$ (the exact joint likelihood of BAO, $M_B$-projected SN, and compressed CMB), and let $Z \sim \mathcal{N}(0, C)$ be independent of $D$. For any fixed $\tau > 0$, define
$$D_1(Z) = D + \tau Z, \qquad D_2(Z) = D - \tau^{-1} Z.$$
Since $\mathrm{Cov}(D_1, D_2) = C - \tau\tau^{-1} C = 0$ and $(D_1, D_2)$ are jointly Gaussian, **$D_1$ and $D_2$ are strictly independent** with exact distributions $D_1 \sim \mathcal{N}(\mu(\theta_0,\phi^*), (1+\tau^2)C)$ and $D_2 \sim \mathcal{N}(\mu(\theta_0,\phi^*), (1+\tau^{-2})C)$ (Rasines & Young 2023; Leiner, Duan, Wasserman & Ramdas 2025). Let $\hat\psi(D_1) = (\hat\theta(D_1), \hat\phi(D_1)) \in \Theta_{\mathrm{spec}} \times \Phi$ be **any** measurable estimator computed solely from $D_1$ (with strictly fixed, data-independent optimizer initializations so zero information from $D_2$ enters $\hat\psi$). Define the Split-LRT statistic (Wasserman, Ramdas & Balakrishnan 2020):
$$E_{\mathrm{fiss}}(D, Z) = \frac{L_2\!\left(D_2(Z) \mid \hat\theta(D_1(Z)), \hat\phi(D_1(Z))\right)}{\sup_{\phi \in \Phi} L_2\!\left(D_2(Z) \mid \theta_0, \phi\right)} \ge 0,$$
where $L_2(\cdot \mid \theta, \phi)$ is the exact Gaussian density with covariance $(1+\tau^{-2})C$.

**Proof of exact finite-sample validity for every $\phi^* \in \Phi$:**
1. Condition on $D_1$: since $D_2 \perp D_1$ and $\sup_{\phi\in\Phi} L_2(D_2 \mid \theta_0, \phi) \ge L_2(D_2 \mid \theta_0, \phi^*)$ pointwise,
   $$\mathbb{E}_{\theta_0,\phi^*}\!\left[E_{\mathrm{fiss}}(D, Z) \,\middle|\, D_1\right] \le \int_{\mathbb{R}^r} \frac{L_2(d_2 \mid \hat\psi(D_1))}{L_2(d_2 \mid \theta_0, \phi^*)} L_2(d_2 \mid \theta_0, \phi^*)\, dd_2 = \int_{\mathbb{R}^r} L_2(d_2 \mid \hat\psi(D_1))\, dd_2 = 1.$$
2. Taking the outer expectation over $D_1$ yields $\mathbb{E}_{D, Z}[E_{\mathrm{fiss}}(D, Z)] \le 1$ for every $\phi^* \in \Phi$ (in fact for every $\phi^* \in \mathbb{R}^3$).
3. Define the **deterministic Rao–Blackwellized e-value** $\bar{E}_{\mathrm{fiss}}(D) = \mathbb{E}_Z[E_{\mathrm{fiss}}(D, Z) \mid D] \ge 0$. By Tonelli's theorem,
   $$\mathbb{E}_{D \sim P_{\theta_0,\phi^*}}[\bar{E}_{\mathrm{fiss}}(D)] = \mathbb{E}_{D, Z}[E_{\mathrm{fiss}}(D, Z)] \le 1 \qquad \forall \phi^* \in \Phi.$$
4. **Exact finite-$M$ importance-sampling validity:** Let $Z = L z$ ($L L^T = C$) with standard normal density $\varphi_r(z)$. For any strictly positive Gaussian proposal density $q_D(z) > 0$ on $\mathbb{R}^r$ (even depending on $D$) and any finite $M \ge 1$ draws $z^{(1)}, \dots, z^{(M)}$ marginally distributed as $q_D$ (including antithetic pairs), the estimator
   $$\hat{E}_{\mathrm{fiss}, M}(D) = \frac{1}{M}\sum_{m=1}^M \frac{\varphi_r(z^{(m)})}{q_D(z^{(m)})}\, E_{\mathrm{fiss}}(D, L z^{(m)}) \ge 0$$
   satisfies $\mathbb{E}_{z \sim q_D}[\hat{E}_{\mathrm{fiss}, M}(D) \mid D] = \bar{E}_{\mathrm{fiss}}(D)$ identically, hence $\sup_{\phi^* \in \Phi} \mathbb{E}_{D, z}[\hat{E}_{\mathrm{fiss}, M}(D)] = \sup_{\phi^* \in \Phi} \mathbb{E}_D[\bar{E}_{\mathrm{fiss}}(D)] \le 1$ **exactly for every finite $M \ge 1$**. $\square$

*Canonical split choice $\tau = \sqrt{2}$ and optimality of $\lambda = 0$ point-estimate Rao–Blackwellization (first-principles, pre-specifiable):* In the linearized 5-parameter Gaussian regime with signal $\Delta\chi^2$, integrating out $Z$ gives closed-form scaling $\bar{E}_{\mathrm{fiss}}^{\mathrm{lin}} = (2+\tau^2)^{-3/2}(2+\tau^2 - (1+\tau^2)^{-1})^{-1} \exp\!\left(\frac{\tau^2(2+\tau^2)}{2[(1+\tau^2)(2+\tau^2)-1]}\Delta\chi^2\right)$. Maximizing this at a threshold-20 target ($\Delta\chi^2 \approx 16$) yields $\tau^2 \approx 2$, i.e., the canonical **$1/3 : 2/3$ Fisher-information split** ($\tau = \sqrt{2}$, $\mathrm{Cov}(D_1) = 3 C$, $\mathrm{Cov}(D_2) = \frac{3}{2} C$), which retains $8/11 \approx 72.7\%$ of $\Delta\chi^2/2$ and pays a modest $3/88 \approx 0.034$ total 5D penalty (instead of $10^{-6}$). Furthermore, replacing the point estimator $\hat\psi(D_1)$ with a Gaussian posterior-predictive mixture $\mathcal{N}(\hat\psi(D_1), \lambda \Sigma_1)$ ($\lambda > 0$) strictly lowers the Rao–Blackwellized e-value by the factor $[(2+\tau^2)/(2+(1+\lambda)\tau^2)]^{d/2} < 1$ because integrating over $Z$ already averages over the uncertainty of $\hat\psi(D_1)$. Sensitivity across $\tau \in \{1.0, \sqrt{2}, 2.0\}$ is reported in Section 6.2.

*Exact SN sufficient-space fission:* Under the Chebyshev SN basis $\mu_{\mathrm{SN}}(\theta,\phi) = B g(\theta,\phi)$ (Section 3.1), $(y_2 - Bg)^T C_\perp^+ (y_2 - Bg) = y_2^T C_\perp^+ y_2 - 2 v_2^T g + g^T Q g$, where $y_2^T C_\perp^+ y_2$ cancels identically in every likelihood ratio and $v_2 = B^T C_\perp^+ (y_{\mathrm{red}} - \tau^{-1} Z_{\mathrm{SN}})$ has exact noise covariance $B^T C_\perp^+ C_{\mathrm{SN}} C_\perp^+ B = B^T C_\perp^+ B = Q$ (rank 15). Direct 22D vs 15D fission agrees to $1.76\times 10^{-6}$ in $\Delta\chi^2$ (`extra_checks.py`).

#### Theorem 2 & 3 (Deterministic, Distribution-Free Proved Constructions)

- **Cross-probe Universal Inference** ($\bar{E}_{\mathrm{UI}}$ point-MLE and $\bar{E}_{\mathrm{UI,mix}}$ posterior-mixture): Partition independent probes into $D_1$ and $D_2$, build any normalized distribution $\hat{q}(\theta, \phi \mid D_1)$ (either a point mass at the 5D MLE on $D_1$ or an exact normalized discrete posterior over the Default $30\times 30$ box and 27 Gauss–Hermite nuisance nodes), and evaluate $\int L(D_2 \mid \theta,\phi)\,d\hat{q}(\theta,\phi \mid D_1) / \sup_{\phi\in\Phi} L(D_2 \mid \theta_0, \phi)$. By the same 2-line conditioning proof, $\sup_{\phi^*\in\Phi}\mathbb{E}_{\theta_0,\phi^*}[E] \le 1$ with **zero Gaussianity or linearity assumption** and **zero external randomization**.
- **Exact Mixture-over-Profile** ($E_{\mathrm{mix\text{-}prof}}$): $E_{\mathrm{mix\text{-}prof}}(D) = \iint L(D\mid\theta,\phi)\pi(\theta)\pi(\phi)\,d\theta\,d\phi \big/ \sup_{\phi\in\Phi} L(D\mid\theta_0,\phi) \le 1$ in expectation for every $\phi^* \in \Phi$ (zero Gaussianity/linearity/randomization), at the cost of the 3D nuisance Occam factor $\approx 3\times 10^{-6}$ (broad $\Phi$) or $\approx 7.7\times 10^{-5}$ (pre-Planck Gaussian).
- **Strictly finite-sample independent per-probe products**: Multiplying valid composite-null e-values constructed independently on BAO, SN, and CMB yields strictly valid e-values: $E_{\mathrm{prod}}^{\mathrm{fiss}} = \bar{E}_{\mathrm{fiss}}^{\mathrm{BAO}} \cdot \bar{E}_{\mathrm{fiss}}^{\mathrm{SN}} \cdot \bar{E}_{\mathrm{fiss}}^{\mathrm{CMB}}$ and $E_{\mathrm{prod}}^{\mathrm{prof}} = E_{\mathrm{prof}}^{\mathrm{BAO}} \cdot E_{\mathrm{prof}}^{\mathrm{SN}} \cdot E_{\mathrm{prof}}^{\mathrm{CMB}}$.

### 2.4 Theorem 4: Why Profile-Likelihood-Ratio Mixtures ($R_{\mathrm{mix\text{-}PLR}}$ and $R_{\mathrm{prod}}^{\mathrm{indep}}$) Are NOT Exact Composite-Null E-Values

Consider the profile-likelihood-ratio statistic at a fixed alternative $\theta_j$:
$$R_{\mathrm{PLR}}(\theta_j; D) = \frac{\sup_{\phi\in\Phi} L(D\mid\theta_j,\phi)}{\sup_{\phi\in\Phi} L(D\mid\theta_0,\phi)} = \exp\!\left(-\frac{1}{2}\left[\chi^2_{\mathrm{prof}}(\theta_j) - \chi^2_{\mathrm{prof}}(\theta_0)\right]\right), \qquad R_{\mathrm{mix\text{-}PLR}}(D) = \frac{1}{J}\sum_{j=1}^J R_{\mathrm{PLR}}(\theta_j; D).$$
In a linearized Gaussian model $\mu(\theta, \phi) = \mu_\theta + A_\theta \phi$ with full-rank $A_\theta \in \mathbb{R}^{n\times d}$, let $Z = C^{-1/2}(D - \mu(\theta_0, \phi^*)) \sim \mathcal{N}(0, I_n)$ and let $\Pi_0, \Pi_j$ be the orthogonal projections onto the whitened column spaces $V_0 = \mathrm{col}(C^{-1/2} A_0)$ and $V_j = \mathrm{col}(C^{-1/2} A_j)$, with principal angles $\alpha_1, \dots, \alpha_d \in [0, \pi/2)$. Let $\delta_j = C^{-1/2}(\mu(\theta_0,\phi^*) - \mu_j)$. Then
$$-\frac{1}{2}\left[\chi^2_{\mathrm{prof}}(\theta_j) - \chi^2_{\mathrm{prof}}(\theta_0)\right] = -\frac{1}{2}\delta_j^T(I-\Pi_j)\delta_j - \delta_j^T(I-\Pi_j) Z + \frac{1}{2} Z^T(\Pi_j - \Pi_0) Z.$$
Let $B = I + \Pi_0 - \Pi_j$. Decomposing $\mathbb{R}^n$ into Jordan principal-angle planes yields $\det(B) = \prod_{r=1}^d \cos^2\alpha_r$ and, for every $v \in V_j^\perp$, the exact identity $v^T B^{-1} v = \|v\|^2$. Hence the exponential shift term cancels identically for every $\delta_j$ and $\phi^*$, leaving:
$$\mathbb{E}_{\theta_0, \phi^*}[R_{\mathrm{PLR}}(\theta_j; D)] = \det(I + \Pi_0 - \Pi_j)^{-1/2} = \prod_{r=1}^d \frac{1}{\cos\alpha_r} = \frac{\sqrt{\det(A_0^T C^{-1} A_0)\det(A_j^T C^{-1} A_j)}}{|\det(A_0^T C^{-1} A_j)|} \ge 1.$$
- **Constant-Jacobian special case ($A_j = A_0$)**: $\alpha_r = 0$, $\Pi_j = \Pi_0$, and $\mathbb{E}[R_{\mathrm{PLR}}] = 1$ identically.
- **Varying-Jacobian general case ($A_j \neq A_0$, which holds in CPL cosmology!)**: $\mathbb{E}[R_{\mathrm{PLR}}(\theta_j)] > 1$ strictly whenever $\mathrm{col}(A_j) \neq \mathrm{col}(A_0)$! Moreover, the same mechanism affects single-probe $R_{\mathrm{PLR}}^{\mathrm{BAO}}$ ($d=2$ identifiable nuisances) and $R_{\mathrm{PLR}}^{\mathrm{SN}}$ ($d=1$ nuisance $\Omega_m$), so the independent per-probe PLR product $R_{\mathrm{prod}}^{\mathrm{indep}} = R_{\mathrm{mix\text{-}PLR}}^{\mathrm{BAO}} R_{\mathrm{mix\text{-}PLR}}^{\mathrm{SN}} R_{\mathrm{mix\text{-}PLR}}^{\mathrm{CMB}}$ inherits the same validity gap.
- **Why we do not divide $R_{\mathrm{mix\text{-}PLR}}$ by an empirical bound**: Compactness of $\Phi$ guarantees finiteness of $\sup_{\phi^*\in\Phi}\mathbb{E}_{\theta_0,\phi^*}[R_{\mathrm{mix\text{-}PLR}}]$ only with an exponentially loose analytic bound, whereas numerical IS over a finite set of $\phi^*$ points is not a proof over the continuum $\Phi$. Accordingly, we promote the strictly proved $\bar{E}_{\mathrm{fiss}}$ (alongside $\bar{E}_{\mathrm{UI,mix}}, \bar{E}_{\mathrm{UI}}, E_{\mathrm{mix\text{-}prof}}, E_{\mathrm{prod}}^{\mathrm{fiss}}, E_{\mathrm{prod}}^{\mathrm{prof}}$) to primary status and report $R_{\mathrm{mix\text{-}PLR}}$, $\mathrm{BF}_{\mathrm{broad}}$, and $R_{\mathrm{prod}}^{\mathrm{indep}}$ strictly as clearly labeled approximate benchmarks.

### 2.5 Sequential Merging Across Superseding Releases

For deterministic nonnegative weights summing to at most 1 ($\sum_{t_B} w_{t_B}^{\mathrm{BAO}} \le 1$, $\sum_{t_S} w_{t_S}^{\mathrm{SN}} \le 1$, $\sum_{t_C} w_{t_C}^{\mathrm{CMB}} \le 1$, or chronological snapshot weights $\sum_m w_m \le 1$), any valid per-release e-value $E(t_B, t_S, t_C)$ (including $\bar{E}_{\mathrm{fiss}}$ and $\hat{E}_{\mathrm{fiss}, M}$) yields the running process
$$S_T = \sum_{(t_B, t_S, t_C) \in \mathcal{R}_T} w_{t_B}^{\mathrm{BAO}} w_{t_S}^{\mathrm{SN}} w_{t_C}^{\mathrm{CMB}} E(t_B, t_S, t_C),$$
which is nondecreasing in $T$ and satisfies $\sup_{\phi^*\in\Phi}\mathbb{E}_{\theta_0,\phi^*}[\sup_T S_T] \le \sum w \le 1$ by linearity of expectation under **arbitrary cross-release dependence** within each survey (provided each release's own likelihood is correctly specified under $H_0$). Hence $\sup_{\phi^*\in\Phi}\mathbb{P}_{\theta_0,\phi^*}(\sup_T S_T \ge 20) \le 0.05$.

---

## 3. Data, Physical Conventions, and Likelihood Validation

### 3.1 Public Datasets (SHA-256 verified in `fetch_data.py`)

- **DESI BAO** (`CobayaSampler/bao_data`, included in `data/`): DR1 (`12` pts, `2024`) and DR2 (`13` pts, `2025`) full block-diagonal Gaussian covariances.
- **SN Ia** (`CobayaSampler/sn_data` and `rubind/union3_release`; Union3/3.1 included in `data/sn_small/`): Pantheon (`1048`), Pantheon+ (`1590`, $z_{\mathrm{HD}}>0.01$, no SH0ES calibrators), DES-SN5YR (`1829`), DES-Dovekie (`1820`), Union3 (`22` bins), Union3.1 UNITY1.7 (`22` bins, headline) and UNITY1.8 (`22` bins, sensitivity), matching Cobaya's exact likelihood definitions including $d_L = (1+z_{\mathrm{hel}}) D_M(z_{\mathrm{HD}})$.
- **SN Chebyshev compression check**: Representing $g(z)=5\log_{10}(\chi(z)/z)$ on 16 $\sqrt{z}$-Chebyshev nodes reduces each SN quadratic form to $16\times 16$ (rank 15 after $M_B$ contrast projection), with max $|\chi^2_{\mathrm{cheb}} - \chi^2_{\mathrm{direct}}| \le 9.73\times 10^{-6}$ across all 7 catalogs, and direct-22D vs Chebyshev-15D SN fission matching to $1.76\times 10^{-6}$ in $\Delta\chi^2$ (with $\max|B^T C_\perp^+ C_{\mathrm{SN}} C_\perp^+ B - Q| = 5.46\times 10^{-12}$).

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

We include photons ($T_{\mathrm{CMB}}=2.7255\,\mathrm{K}$), two massless neutrinos, and one massive $m_\nu = 0.06\,\mathrm{eV}$ neutrino ($N_{\mathrm{eff}}=3.046$, $\omega_\nu = 0.06/93.14 = 6.442\times 10^{-4}$). We compute $z_*$ via Hu & Sugiyama (1996) Eq. (E-1) shifted by $-1.99$, integrate $r_s(z_*)$ via 64-pt Gauss–Legendre quadrature, and compute $r_d$ via Aubourg et al. (2015) scaled to Planck 2018 Table 2 (`aubourg_cal`, matching Planck 2018 Table 2 to $\le 0.002\%$ and the exact sound-horizon integral to $0.006\%$). On DESI DR2 + `CamSpec_PR4` alone, we recover $\Delta\chi^2_{\mathrm{MAP}} = 8.02$ ($2.37\sigma$) vs DESI DR2 Table III published $\Delta\chi^2_{\mathrm{MAP}} = 8.0$ ($2.4\sigma$), with $(w_0, w_a) = (-0.437, -1.666)$ vs published $(-0.43 \pm 0.22, -1.72 \pm 0.64)$.

---

## 4. Verification of Composite-Null Validity ($\mathbb{E}_{\Lambda\mathrm{CDM},\phi^*}[E] \le 1$) and Diagnosis of PLR Excess

All numerical checks in this section are reproduced by `verify_evalue_property.py` (`results/results_verify.json`).

1. **Linear-nuisance theorem verification**:
   - *Constant Jacobian ($A_1 = A_0$)*: $\max|M_0 A_0| = 6.98\times 10^{-16}$, $\max|M_0 C M_0 - M_0| = 6.66\times 10^{-16}$, and $5\times 10^4$ MC draws give $\hat{\mathbb{E}}[R_{\mathrm{PLR}}] = 0.995\pm 0.012$ ($\phi^*=0$), $0.988\pm 0.011$ ($\phi^*=[5,-3,2]$), and $1.007\pm 0.014$ ($\phi^*=[50,-30,20]$).
   - *Varying Jacobian ($A_1 \neq A_0$)*: On a random $20\times 3$ correlated Gaussian model, Theorem 4 predicts $\prod_{r=1}^3 (\cos\alpha_r)^{-1} = 1.11796132077156$. Optimal-tilted IS recovers $1.11796132077157 \pm 8.4\times 10^{-17}$ (exact zero-variance identity to 15 digits!), and $10^5$ direct forward MC draws confirm $1.1211 \pm 0.0026$.
2. **Direct nonlinear quantification of the $R_{\mathrm{mix\text{-}PLR}}$ and $R_{\mathrm{prod}}^{\mathrm{indep}}$ validity gap**:
   - **Joint 3-probe (`DR2 + Union3 (2023) + CamSpec PR4`)** at the $\Lambda$CDM best fit $\phi_{\mathrm{best}} = (0.3017, 0.6827, 0.02239)$ and $30\times 30$ grid point $(-0.6724, 0.4828)$: using the exact envelope-theorem tilted mode $y^* = \mu_0 + \mu(\theta_j, \hat\phi_j) - \mu(\theta_0, \hat\phi_0)$ and tilted covariance $C^{1/2}(I + \Pi_0 - \Pi_j)^{-1} C^{1/2}$ ($n_{\mathrm{IS}} = 600$ exact nonlinear 3D solves),
     $$\mathbb{E}_{\Lambda\mathrm{CDM}, \phi_{\mathrm{best}}}[R_{\mathrm{PLR}}(-0.6724, 0.4828)] = \mathbf{1.04278 \pm 0.00088} \quad (+48.6\sigma \text{ above } 1),$$
     with linearized principal-angle factor $1.03140$. Across the unconstrained linearized $30\times 30$ Default box, $\frac{1}{J}\sum_j \prod_r (\cos\alpha_r)^{-1}$ is $1.069$–$1.076$ across five $\phi^*$ points spanning $\Phi$ (max $2.17$–$3.40$ at $(-0.5, 1.0)$). In an exact nonlinear tilted-IS sweep (`extra_checks.py`, $n_{\mathrm{IS}}=160$ per point), **$24/36$ points** of a $6\times 6$ Default-box grid exceed 1 at $>3\sigma$ (max $1.0424 \pm 0.0019$ at $(-1.30, -2.00)$; mean over the 31 interior points $= \mathbf{1.00685 \pm 0.00076}$, $+9.0\sigma$ above 1, while 5 far-corner points hit $\partial\Phi$ and pull the 36-pt Default average to $0.8671 \pm 0.0007$). On the **Narrow box** $[-1.2,-0.8]\times[-1.0,0.5]$ ($5\times 5$ grid, all 25/25 points strictly interior with zero boundary clipping), $19/25$ points exceed 1 at $>3\sigma$ and the **full nonlinear mixture expectation itself** strictly exceeds 1: $\mathbb{E}_{\Lambda\mathrm{CDM},\phi_{\mathrm{best}}}[R_{\mathrm{mix\text{-}PLR}}^{\mathrm{Narrow}}] = \mathbf{1.00525 \pm 0.00011}$ ($+47.7\sigma$ above 1). *(Note: an un-tilted IS proposal centered at $\mu(\theta_k, \phi_{\mathrm{matched}})$ with covariance $C$ misses the tilted mode $y^*$ when $A_k \neq A_0$ and $c_{\mathrm{mis}}$ is large, severely underestimating $\mathbb{E}[R_{\mathrm{PLR}}]$.)*
   - **Single-probe factors (why $R_{\mathrm{prod}}^{\mathrm{indep}}$ is NOT strictly finite-sample valid)**:
     - Single-probe **DESI DR2 BAO** (2D identifiable nuisance): linearized $30\times 30$ mean $1.0103$, max $1.6530$ at $(-0.5, 1.0)$; exact nonlinear tilted IS at interior point $(-1.5, 1.0)$ yields **$1.01517 \pm 0.00071$** ($+21.3\sigma$ above $1$, linearized $1.00387$).
     - Single-probe **SN** (1D nuisance $\Omega_m$): linearized $30\times 30$ mean $1.0015$–$1.0030$, max $1.016$–$1.030$ at $(-0.5, 1.0)$; exact nonlinear tilted IS on **Union3** at $(-1.5, 1.0)$ yields **$1.02622 \pm 0.00109$** ($+24.0\sigma$ above $1$, linearized $1.01000$).
     - Only compressed CMB alone has $\chi^2_{\mathrm{prof}}(\theta_0) = 0$ identically (3 observables, 3 nuisances), so $R_{\mathrm{CMB}}^{\mathrm{indep}} \le 1$ pointwise.
3. **Empirical null audit of our PRIMARY strictly proved $\bar{E}_{\mathrm{fiss}}$** ($N = 1000$ exact nonlinear simulated $\Lambda$CDM universes per $\phi^*$ on `DR2 + Union3.1 + CamSpec PR4`, $\tau = \sqrt{2}$, Default box), alongside `E_prof_broad` and misspecified `BF_narrow`:

| True $\Lambda$CDM $\phi^* = (\Omega_m, h, \omega_b)$ | Proved $\hat{\mathbb{E}}[E_{\mathrm{fiss}}]$ ($N=1000$) | Proved $\hat{\mathbb{P}}(E_{\mathrm{fiss}} \ge 20)$ | Proved $\hat{\mathbb{E}}[E_{\mathrm{prof}}]$ | Misspecified $\hat{\mathbb{E}}[\mathrm{BF}_{\mathrm{narrow}}]$ |
|---|---:|---:|---:|---:|
| Planck18+lensing $(0.3153, 0.6736, 0.02237)$ | $0.1062 \pm 0.0122$ | 0.0000 | $3.64\times 10^{-7}$ | $2.42\times 10^{-2}$ |
| DESI compromise $(0.3027, 0.6817, 0.02225)$ | $0.1016 \pm 0.0157$ | 0.0000 | $1.35\times 10^{-6}$ | $3.09$ |
| Low-$\Omega_m$/high-$h$ $(0.2900, 0.6950, 0.02210)$ | $0.1305 \pm 0.0202$ | 0.0000 | $3.53\times 10^{-7}$ | $5.53\times 10^{4}$ |
| High-$\Omega_m$/low-$h$ $(0.3400, 0.6500, 0.02260)$ | $0.1999 \pm 0.1038$ | 0.0010 | $4.90\times 10^{-7}$ | $8.49\times 10^{5}$ |
| SH0ES-like $(0.2700, 0.7300, 0.02230)$ | $0.1171 \pm 0.0191$ | 0.0000 | $3.39\times 10^{-7}$ | $7.36\times 10^{23}$ |
| Corner $\Phi$ $(0.4500, 0.5600, 0.02400)$ | $0.0801 \pm 0.0152$ | 0.0000 | — | — |

Across all $6{,}000$ simulated $\Lambda$CDM universes spanning $\Phi$, $\hat{\mathbb{E}}[E_{\mathrm{fiss}}] \in [0.080, 0.200] \ll 1$ (matching the linear-null theory $(2+\tau^2)^{-3/2} = 0.125$) and only 1 draw reached 20 ($\hat{\mathbb{P}} = 1.7\times 10^{-4}$, $300\times$ below the Markov bound $0.05$). Furthermore, a **correlated 2-era sequential null simulation** (`extra_checks.py`, $N = 500$ correlated histories across Era 1 `DR1+Union3+P18` and Era 2 `DR2+Union3.1+PR4` with cross-release noise correlations $\rho_B=0.70, \rho_S=0.85, \rho_C=0.90$, Spearman $\rho_S(E_1,E_2) = 0.222$) confirms $\hat{\mathbb{E}}[S_{\mathrm{eq}}] = 0.176 \pm 0.078 \ll 1$ ($\hat{\mathbb{P}} \ge 20 = 0.002$) and $\hat{\mathbb{E}}[S_{\mathrm{fut}}] = 0.097 \pm 0.052 \ll 1$ ($\hat{\mathbb{P}} \ge 20 = 0.002$). Cross-probe Universal Inference (`CS->B`, $n_{\mathrm{MC}}=80$) yields $\hat{\mathbb{E}}[E_{\mathrm{UI}}] = 0.128 \pm 0.031$, $\hat{\mathbb{P}}(E \ge 20) = 0$.

![Method comparison and composite-null audit](figures/fig2_methods_and_null_audit.png)

---

## 5. Full Release-History Evaluation (36 Tuples, Default Box)

Primary column is our strictly finite-sample proved **$\bar{E}_{\mathrm{fiss}}$** ($\tau = \sqrt{2}$, Default box $[-1.5,-0.5]\times[-2.0,1.0]$, $M = 1200$ antithetic 5D-focused IS draws; exact finite-sample e-value with $\pm$ SE shown), alongside deterministic distribution-free **$E_{\mathrm{prof}}$** (broad $\Phi$) and clearly separated **approximate benchmarks** $R_{\mathrm{mix\text{-}PLR}}$ and $\mathrm{BF}_{\mathrm{broad}}$ (NOT proved e-values; $30\times 30$ endpoint grid). **Threshold is $20$ ($\alpha=0.05$); valid Markov bound is $p \le 1/\bar{E}_{\mathrm{fiss}}$.**

| DESI | SN Compilation | CMB | $\Delta\chi^2_{\mathrm{MAP}}$ | $\sigma_{\mathrm{Wilks}}$ | **$\bar{E}_{\mathrm{fiss}}$ (proved)** | **$E_{\mathrm{prof}}$ (proved)** | *Approx. $R_{\mathrm{mix\text{-}PLR}}$* | *$\mathrm{BF}_{\mathrm{broad}}$* | Reject ($\bar{E}_{\mathrm{fiss}}\ge 20$)? |
|---|---|---|---:|---:|---:|---:|---:|---:|:---:|
| DR1 | Pantheon (2018) | P15 | 1.91 | 0.87 | $0.067 \pm 0.002$ | $3.68\times 10^{-7}$ | 0.060 | 0.061 | |
| DR1 | Pantheon (2018) | P18 | 3.19 | 1.27 | $0.108 \pm 0.002$ | $6.50\times 10^{-7}$ | 0.115 | 0.118 | |
| DR1 | Pantheon (2018) | PR4 | 3.52 | 1.37 | $0.118 \pm 0.003$ | $5.88\times 10^{-7}$ | 0.134 | 0.136 | |
| DR1 | Pantheon+ (2022) | P15 | 5.32 | 1.81 | $0.239 \pm 0.006$ | $1.45\times 10^{-6}$ | 0.238 | 0.240 | |
| DR1 | Pantheon+ (2022) | P18 | 5.91 | 1.94 | $0.296 \pm 0.007$ | $1.79\times 10^{-6}$ | 0.322 | 0.326 | |
| DR1 | Pantheon+ (2022) | PR4 | 6.26 | 2.02 | $0.345 \pm 0.008$ | $1.64\times 10^{-6}$ | 0.378 | 0.381 | |
| DR1 | DES-SN5YR (2024)* | P15 | 14.58 | 3.40 | $6.889 \pm 0.162$ | $1.58\times 10^{-4}$ | 26.193 | 26.317 | |
| DR1 | DES-SN5YR (2024)* | P18 | 14.83 | 3.43 | $7.187 \pm 0.169$ | $1.65\times 10^{-4}$ | 29.922 | 30.231 | |
| DR1 | DES-SN5YR (2024)* | PR4 | 15.29 | 3.49 | $8.674 \pm 0.204$ | $1.59\times 10^{-4}$ | 36.895 | 37.152 | |
| DR1 | DES-Dovekie (2025) | P15 | 8.40 | 2.43 | $0.696 \pm 0.017$ | $6.80\times 10^{-6}$ | 1.136 | 1.148 | |
| DR1 | DES-Dovekie (2025) | P18 | 9.04 | 2.55 | $0.882 \pm 0.021$ | $8.59\times 10^{-6}$ | 1.571 | 1.596 | |
| DR1 | DES-Dovekie (2025) | PR4 | 9.46 | 2.62 | $1.090 \pm 0.025$ | $8.10\times 10^{-6}$ | 1.899 | 1.919 | |
| DR1 | Union3 (2023)* | P15 | 10.31 | 2.76 | $1.444 \pm 0.034$ | $3.39\times 10^{-5}$ | 5.428 | 5.487 | |
| DR1 | Union3 (2023)* | P18 | 11.25 | 2.91 | $1.966 \pm 0.048$ | $4.92\times 10^{-5}$ | 8.637 | 8.773 | |
| DR1 | Union3 (2023)* | PR4 | 11.69 | 2.98 | $2.441 \pm 0.054$ | $4.67\times 10^{-5}$ | 10.539 | 10.637 | |
| DR1 | Union3.1 (2026) | P15 | 7.48 | 2.26 | $0.515 \pm 0.012$ | $7.88\times 10^{-6}$ | 1.264 | 1.281 | |
| DR1 | Union3.1 (2026) | P18 | 8.47 | 2.45 | $0.718 \pm 0.017$ | $1.19\times 10^{-5}$ | 2.095 | 2.132 | |
| DR1 | Union3.1 (2026) | PR4 | 8.89 | 2.52 | $0.870 \pm 0.020$ | $1.12\times 10^{-5}$ | 2.532 | 2.560 | |
| DR2 | Pantheon (2018) | P15 | 1.36 | 0.66 | $0.055 \pm 0.001$ | $1.21\times 10^{-7}$ | 0.029 | 0.029 | |
| DR2 | Pantheon (2018) | P18 | 2.53 | 1.08 | $0.088 \pm 0.002$ | $2.04\times 10^{-7}$ | 0.052 | 0.053 | |
| DR2 | Pantheon (2018) | PR4 | 2.85 | 1.17 | $0.097 \pm 0.002$ | $1.85\times 10^{-7}$ | 0.060 | 0.060 | |
| DR2 | Pantheon+ (2022) | P15 | 6.38 | 2.04 | $0.343 \pm 0.008$ | $1.14\times 10^{-6}$ | 0.272 | 0.273 | |
| DR2 | Pantheon+ (2022) | P18 | 7.12 | 2.19 | $0.460 \pm 0.011$ | $1.54\times 10^{-6}$ | 0.396 | 0.398 | |
| DR2 | Pantheon+ (2022) | PR4 | 7.59 | 2.28 | $0.562 \pm 0.013$ | $1.50\times 10^{-6}$ | 0.490 | 0.491 | |
| DR2 | DES-SN5YR (2024)* | P15 | 16.75 | 3.68 | $14.773 \pm 0.353$ | $2.14\times 10^{-4}$ | 51.296 | 51.272 | |
| DR2 | DES-SN5YR (2024)* | P18 | 17.35 | 3.76 | $19.352 \pm 0.451$ | $2.69\times 10^{-4}$ | 69.423 | 69.662 | |
| DR2 | DES-SN5YR (2024)* | PR4 | 18.01 | 3.84 | **$24.006 \pm 0.541$** | $2.89\times 10^{-4}$ | 94.565 | 94.550 | **$\checkmark$*** |
| DR2 | DES-Dovekie (2025) | P15 | 9.42 | 2.61 | $1.061 \pm 0.024$ | $5.18\times 10^{-6}$ | 1.247 | 1.251 | |
| DR2 | DES-Dovekie (2025) | P18 | 10.25 | 2.75 | $1.393 \pm 0.034$ | $7.29\times 10^{-6}$ | 1.891 | 1.904 | |
| DR2 | DES-Dovekie (2025) | PR4 | 10.81 | 2.84 | $1.767 \pm 0.041$ | $7.46\times 10^{-6}$ | 2.450 | 2.457 | |
| DR2 | Union3 (2023)* | P15 | 12.01 | 3.03 | $2.763 \pm 0.064$ | $3.49\times 10^{-5}$ | 8.237 | 8.258 | |
| DR2 | Union3 (2023)* | P18 | 13.22 | 3.21 | $4.228 \pm 0.102$ | $5.93\times 10^{-5}$ | 15.108 | 15.198 | |
| DR2 | Union3 (2023)* | PR4 | 13.81 | 3.29 | $5.265 \pm 0.123$ | $6.12\times 10^{-5}$ | 19.751 | 19.770 | |
| DR2 | Union3.1 (2026) | P15 | 8.79 | 2.50 | $0.848 \pm 0.020$ | $6.58\times 10^{-6}$ | 1.554 | 1.560 | |
| DR2 | Union3.1 (2026) | P18 | 9.98 | 2.71 | $1.229 \pm 0.028$ | $1.12\times 10^{-5}$ | 2.842 | 2.863 | |
| DR2 | Union3.1 (2026) | PR4 | 10.52 | 2.79 | $1.593 \pm 0.036$ | $1.12\times 10^{-5}$ | 3.629 | 3.638 | |

*Asterisks mark superseded SN releases (replaced by DES-Dovekie and Union3.1). Pre-Planck Gaussian nuisance priors (`NUIS_GAUSS_PRE`) on DR2+PR4 give $E_{\mathrm{prof}} = 3.24\times 10^{-5}$ (Pantheon+), $1.54\times 10^{-4}$ (DES-Dovekie), $1.81\times 10^{-4}$ (Union3.1). BAO+CMB without SN gives $\bar{E}_{\mathrm{fiss}} = 0.340 \pm 0.009$ (DR1+PR4) and $0.714 \pm 0.016$ (DR2+PR4; approx. $R_{\mathrm{mix\text{-}PLR}} = 1.030, 1.335$). Union3.1 UNITY1.8 gives $\bar{E}_{\mathrm{fiss}} = 1.284 \pm 0.030$ (DR2+PR4) and $1.100 \pm 0.026$ (DR2+P18). `Planck2018_AL` lowers DR2 $\bar{E}_{\mathrm{fiss}}$ further: $0.260$ (Pantheon+), $0.682$ (DES-Dovekie), $0.484$ (Union3.1), $1.479$ (Union3*), $9.818$ (DESY5*).*

**Best-fit 5D parameters and valid finite-sample Markov bounds ($p \le 1/\bar{E}_{\mathrm{fiss}}$) at DR2 + `CamSpec_PR4`:**
- Pantheon+: $(0.3109, 0.6750, 0.0223, -0.8531, -0.5208)$, $\bar{E}_{\mathrm{fiss}} = 0.562$, Markov $p \le 1$.
- DES-Dovekie: $(0.3129, 0.6733, 0.0223, -0.8205, -0.6410)$, $\bar{E}_{\mathrm{fiss}} = 1.767$, Markov $p \le 0.566$.
- Union3.1: $(0.3214, 0.6646, 0.0223, -0.7382, -0.8498)$, $\bar{E}_{\mathrm{fiss}} = 1.593$, Markov $p \le 0.628$.
- DES-SN5YR*: $(0.3187, 0.6673, 0.0223, -0.7660, -0.7770)$, $\bar{E}_{\mathrm{fiss}} = 24.006$, Markov $p \le 0.0417 < 0.05$.
- Union3*: $(0.3267, 0.6594, 0.0223, -0.6849, -0.9940)$, $\bar{E}_{\mathrm{fiss}} = 5.265$, Markov $p \le 0.190$.

![Release history proved e-values](figures/fig1_release_history.png)

### 5.1 Pre-Registered Future Weights & Historical Weight Sensitivity

Historical release weights can no longer be pre-registered; we fix the **future-release weighting rule** now (ahead of DESI DR3, Roman/Rubin SN compilations, and joint CMB-S4/SO/Planck+ACT+SPT releases):
- **DESI BAO**: observing-time shares $(1/9, 3/9, 5/9)$ for (DR1, DR2, DR3), matching arXiv:2607.28918v3;
- **SN lineage**: $(1/3, 1/3, 1/3)$ for (previous release, current release, next major compilation);
- **CMB**: $(1/6, 2/6, 2/6, 1/6)$ for (Planck 2015, Planck 2018 PR3, CamSpec PR4, next joint CMB release).
- **Chronological joint-snapshot alternative**: $(1/9, 3/9, 5/9)$ for (DR1-era, DR2-era, DR3-era).

**Primary proved $\bar{E}_{\mathrm{fiss}}$ sequential release averages** (with approximate $R_{\mathrm{mix\text{-}PLR}}$ in parentheses where informative):

| SN Lineage | Latest DR2+PR4 | Oracle Max (invalid) | Cart. Eq. (12 tuples) | BAO$\times$SN Eq. (PR4) | Chrono-2 (PR4) | Future-Res. Cart. | Future-Res. Chrono | $\bar{E}_{\mathrm{DR3}}$ needed for 20 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Pantheon (P$\to$P+) | $0.562$ | $0.562$ | $0.231 \pm 0.002$ | $0.280 \pm 0.004$ | $0.340 \pm 0.006$ | $0.065$ | $0.200$ | $35.6$ |
| DES (Y5$\to$Dovekie) | $1.767$ | $24.006$ | $7.314 \pm 0.071$ | $8.884 \pm 0.145$ | $5.220 \pm 0.104$ | $2.283$ | $1.553$ | $33.2$ |
| Union (U3$\to$U3.1) | $1.593$ | $5.265$ | $1.990 \pm 0.017$ | $2.542 \pm 0.035$ | $2.017 \pm 0.032$ | $0.609$ | $0.802$ | $34.6$ |

**Important methodological observation:** Under our strictly proved $\bar{E}_{\mathrm{fiss}}$, **every release-merging average across all three lineages stays well below 20** — even the unreserved equal-weight DES-lineage Cartesian average is $7.314 \pm 0.071 < 20$ (whereas the unproved approximate $R_{\mathrm{mix\text{-}PLR}}$ equal-weight DES average reached $26.541$ due to superseded DES-SN5YR's $94.565$). Scanning $w_{\mathrm{DR2}} \in [0, 1]$ at latest SN+PR4 stays strictly below 20 everywhere (`P+`: $0.345$–$0.562$; `Dovekie`: $1.090$–$1.767$; `Union3.1`: $0.870$–$1.593$). Even scanning historical SN weight $w_{\mathrm{Dov}} \in [0, 1]$ at DR2+PR4 drops below 20 once $w_{\mathrm{Dov}} \ge 0.180$ (interpolating from $24.006$ to $1.767$).

---

## 6. Deterministic Alternative E-Values, Sensitivities & Full-CMB+Lensing Check

### 6.1 Cross-Probe Universal Inference & Per-Probe Products (DR2 + CamSpec PR4)

Here we explicitly separate **strictly finite-sample proved** constructions from the **relabeled approximate** per-probe PLR product $R_{\mathrm{prod}}^{\mathrm{indep}}$:

| SN Sample | Proved $\bar{E}_{\mathrm{UI}}$ (pt, avg3) | Proved $\bar{E}_{\mathrm{UI,mix}}$ (`CS->B` / `BC->S` / avg2) | Proved $E_{\mathrm{prod}}^{\mathrm{fiss}}$ ($\bar{E}_{\mathrm{B}}\bar{E}_{\mathrm{S}}\bar{E}_{\mathrm{C}}$) | Proved $E_{\mathrm{prod}}^{\mathrm{prof}}$ | *Approx. $R_{\mathrm{prod}}^{\mathrm{indep}}$ (not e-val)* |
|---|---:|---|---:|---:|---:|
| Pantheon+ | 0.001 | $0.129$ / $0.085$ / **$0.107$** | $0.0130 \pm 0.0012$ | $2.47\times 10^{-10}$ | *0.161* |
| DES-Dovekie | 0.161 | $0.189$ / $0.280$ / **$0.235$** | $0.0468 \pm 0.0041$ | $5.54\times 10^{-10}$ | *0.409* |
| Union3.1 | 0.312 | $0.273$ / $0.687$ / **$0.480$** | $0.0237 \pm 0.0020$ | $8.13\times 10^{-10}$ | *0.357* |
| Union3* | 0.238 | $0.395$ / $1.560$ / **$0.977$** | $0.0390 \pm 0.0034$ | $1.22\times 10^{-9}$ | *0.504* |
| DES-SN5YR* | 0.272 | $0.290$ / $0.617$ / **$0.453$** | $0.0658 \pm 0.0061$ | $8.65\times 10^{-10}$ | *0.567* |

Upgrading cross-probe UI from point-MLE to $D_1$-posterior mixture (`E_UI_mix`) lifts `BC->S` from $\approx 0$ to $0.085$–$1.560$, yet all averages remain $< 1$. Similarly, a deterministic distribution-free **cross-probe test martingale** $E_{\mathrm{chain}} = \frac{1}{2}[E_2(D_{\mathrm{BAO}}|D_{\mathrm{CMB}})E_3(D_{\mathrm{SN}}^\perp|D_{\mathrm{CMB}},D_{\mathrm{BAO}}) + E_2(D_{\mathrm{SN}}^\perp|D_{\mathrm{CMB}})E_3(D_{\mathrm{BAO}}|D_{\mathrm{CMB}},D_{\mathrm{SN}}^\perp)]$ (valid by the tower property across independent probes; `extra_checks.py`) yields $0.0045$ (Pantheon+), $0.0165$ (DES-Dovekie), $0.0410$ (Union3.1), $0.0955$ (Union3*), and $0.0361$ (DESY5*).

**Strictly finite-sample proved exact $30\times 30$ Default-box uniform mixture via 3D-only anisotropic Gaussian fission ($\bar{E}_{\mathrm{aniso\text{-}box}}$):** To test whether our headline conclusion holds for the *exact uniform $30\times 30$ Default-box mixture* (without using a 5D MLE on $D_1$), we also evaluate anisotropic Gaussian fission restricted solely to the 3D fixed, data-independent reference nuisance tangent space $Q_{\mathrm{ref}}$ at $\phi_{\mathrm{ref}}=(0.30,0.70,0.022)$: $y_1 = Q_{\mathrm{ref}}^T y + \tau_\parallel z_\parallel \in \mathbb{R}^3$ and $y_2 = y - \tau_\parallel^{-1} Q_{\mathrm{ref}} z_\parallel \in \mathbb{R}^r$ satisfy $\mathrm{Cov}(y_1, y_2) = 0$ identically, retaining **100% of Fisher information** in the $(r-3)$-dimensional orthogonal signal subspace while reducing Rao–Blackwellization to 3D (`eval_aniso_box_evalue` in `data_fission_evalue.py`; `extra_checks.py`). At $\tau_\parallel = 0.7$ on DR2 + CamSpec PR4 ($30\times 30$ Default box, $M=40$), $\bar{E}_{\mathrm{aniso\text{-}box}} = 0.118 \pm 0.008$ (Pantheon+), $0.556 \pm 0.064$ (DES-Dovekie), $0.954 \pm 0.072$ (Union3.1), $5.082 \pm 0.497$ (Union3*), and **$26.369 \pm 2.261 > 20$** (DES-SN5YR*), with $\Lambda$CDM null check $\hat{\mathbb{E}}[E_{\mathrm{aniso\text{-}box}}] = 0.035 \pm 0.013$ ($\hat{\mathbb{P}}\ge 20 = 0$, $N=40$). (In the zero-randomization limit $\tau_\parallel \to 0^+$, projecting out $Q_{\mathrm{ref}}$ completely allows $\inf_{\phi\in\Phi}\chi^2_\perp(\theta_0,\phi)$ to drift to $\Omega_m \approx 0.48$ and absorb $7.6$–$12.5$ units of nonlinear curvature $\chi^2$, keeping $E_{\mathrm{orth}} \le 0.29$.)

Both strictly finite-sample proved independent per-probe products ($E_{\mathrm{prod}}^{\mathrm{fiss}}$ and $E_{\mathrm{prod}}^{\mathrm{prof}}$) are $\le 0.066$ because compressed CMB alone has 3 observables and 3 nuisances ($\bar{E}_{\mathrm{fiss}}^{\mathrm{CMB}} \approx 0.127$, $E_{\mathrm{prof}}^{\mathrm{CMB}} = 5.36\times 10^{-6}$) and separate per-probe profiling cannot exploit the cross-probe $\Lambda$CDM $\Omega_m$–$h r_d$ tension.

### 6.2 Prior-Domain & Split-Ratio ($\tau$) Sensitivity (DR2 + CamSpec PR4)

**Primary proved $\bar{E}_{\mathrm{fiss}}$ ($\tau = \sqrt{2}$) across 7 parameter domains** (all with $\sim 2.3\%$ SE):

| SN Sample | Narrow | Default | Wide | Ong | Thawing | Freezing | Unconstrained |
|---|---:|---:|---:|---:|---:|---:|---:|
| Pantheon+ | 0.562 | 0.562 | 0.566 | 0.550 | 0.875 | 0.216 | 0.530 |
| DES-Dovekie | 1.855 | 1.767 | 1.732 | 1.779 | 1.855 | 0.331 | 1.792 |
| Union3.1 | 1.637 | 1.593 | 1.568 | 1.563 | 1.291 | 0.138 | 1.612 |
| Union3* | 4.202 | 5.265 | 4.925 | 5.252 | 2.018 | 0.220 | 5.250 |
| DES-SN5YR* | **24.598** | **24.006** | **23.581** | **24.385** | 12.127 | 0.806 | **23.175** |

A major advantage of $\bar{E}_{\mathrm{fiss}}$ is **near-invariance to box width** (Narrow, Default, Wide, Ong, and Unconstrained all agree to within a few percent, avoiding the $30\times$ box-volume fragility of static mixtures, where approximate $R_{\mathrm{mix\text{-}PLR}}$ varies from $0.068$ to $6.405$ on Pantheon+ and $0.376$ to $16.454$ on DES-Dovekie). **None of the three current SN lineages reaches 20 under any domain.**

**Split-ratio $\tau$ sensitivity of $\bar{E}_{\mathrm{fiss}}$** (Default box, $M=1200$):

| SN Sample | $\tau = 1.0$ (50/50 split) | $\tau = \sqrt{2}$ (1/3–2/3, canonical) | $\tau = 2.0$ (1/5–4/5 split) |
|---|---:|---:|---:|
| Pantheon+ | $0.770 \pm 0.016$ | $0.562 \pm 0.013$ | $0.291 \pm 0.009$ |
| DES-Dovekie | $2.009 \pm 0.042$ | $1.767 \pm 0.041$ | $1.033 \pm 0.036$ |
| Union3.1 | $1.839 \pm 0.040$ | $1.593 \pm 0.036$ | $0.917 \pm 0.030$ |
| Union3* | $4.742 \pm 0.103$ | $5.265 \pm 0.123$ | $3.843 \pm 0.126$ |
| DES-SN5YR* | $16.995 \pm 0.358$ | **$24.006 \pm 0.541$** | **$20.366 \pm 0.704$** |

No current SN lineage reaches 20 for any $\tau \in \{1.0, \sqrt{2}, 2.0\}$, and the analytical optimum $\tau = \sqrt{2}$ indeed maximizes power near threshold 20 (DES-SN5YR*).

### 6.3 LRG2 Removal & Sound-Horizon ($r_d$) Sensitivity (DR2 + CamSpec PR4, Default Box)

- **Removing DESI DR2 LRG2 ($z_{\mathrm{eff}}=0.706$)** drops $\bar{E}_{\mathrm{fiss}}$ by $2.3$–$4.1\times$ across every SN sample: Pantheon+ $0.562 \to 0.243 \pm 0.006$ ($\Delta\chi^2=5.30$), DES-Dovekie $1.767 \to 0.604 \pm 0.014$ ($\Delta\chi^2=7.96$), Union3.1 $1.593 \to 0.490 \pm 0.012$ ($\Delta\chi^2=7.44$), Union3* $5.265 \to 1.389 \pm 0.033$, and DES-SN5YR* $24.006 \to 5.901 \pm 0.141$ (falls far below 20!).
- **Switching from `aubourg_cal` to rounded `brieden` $r_d$** shifts $\bar{E}_{\mathrm{fiss}}$ modestly upward without changing any threshold decision: Pantheon+ $0.562 \to 0.627 \pm 0.015$, DES-Dovekie $1.767 \to 2.099 \pm 0.050$, Union3.1 $1.593 \to 1.817 \pm 0.044$, DES-SN5YR* $24.006 \to 28.404 \pm 0.660$.

![Prior, weight, and LRG2 sensitivity](figures/fig3_sensitivity.png)

### 6.4 Approximate Full-CMB+Lensing Scaling Check (NOT a Full $C_\ell$ E-Value)

Full Planck/ACT/SPT $C_\ell$ + lensing likelihoods add $+2.69$ to $+3.88$ to $\Delta\chi^2_{\mathrm{MAP}}$ relative to early-Universe compression. Applying the closed-form linear scaling $\exp(\frac{4}{11}\Delta\Delta\chi^2)$ to $\bar{E}_{\mathrm{fiss}}$ (and $\exp(\frac{1}{2}\Delta\Delta\chi^2)$ to approximate $R_{\mathrm{mix\text{-}PLR}}$):

| Dataset (Source of published full $\Delta\chi^2$) | Early $\Delta\chi^2$ | Full $\Delta\chi^2$ ($\sigma$) | Scaled $\bar{E}_{\mathrm{fiss}}$ DR2 | Scaled $\bar{E}_{\mathrm{fiss}}$ eq(1,2) | Scaled $\bar{E}_{\mathrm{fiss}}$ fut($\frac{1}{9},\frac{3}{9}$) | *Approx. $R_{\mathrm{PLR}}$ DR2 / eq* |
|---|---:|---:|---:|---:|---:|---:|
| Pantheon+ (2503.14738, Planck) | 7.59 | 10.70 (2.8$\sigma$) | 1.74 | 1.41 | 0.70 | *2.32 / 2.06* |
| DES-Dovekie (2511.07517v3, P+ACT+SPT) | 10.81 | 13.50 (3.2$\sigma$) | 4.70 | 3.80 | 1.89 | *9.42 / 8.36* |
| DES-Dovekie (2601.19424v2, Planck) | 10.81 | 14.30 (3.4$\sigma$) | 6.29 | 5.09 | 2.53 | *14.05 / 12.47* |
| Union3.1 UNITY1.7 (2601.19424v2, Planck) | 10.52 | 14.40 (3.4$\sigma$) | 6.54 | 5.06 | 2.58 | *25.31 / 21.48* |
| Union3* (2503.14738, Planck) | 13.81 | 17.40 (3.8$\sigma$) | 19.45 | 14.24 | 7.49 | *119.14 / 91.36* |
| DES-SN5YR* (2503.14738, Planck) | 18.01 | 21.00 (4.2$\sigma$) | 71.20 | 48.46 | 26.59 | *421.67 / 293.09* |

Under this approximate scaling check, our proved $\bar{E}_{\mathrm{fiss}}$ stays comfortably below 20 for all three current SN lineages (even Union3.1 $\sim 6.54$), while the unproved approximate $R_{\mathrm{mix\text{-}PLR}}$ sits near 20 for Union3.1 ($\sim 25.31$). Because full $C_\ell$ + lensing likelihoods are not evaluated directly here, our verdict remains `partial`.

---

## 7. Convergence Tables & Weakest Step

**Primary $\bar{E}_{\mathrm{fiss}}$ convergence** (`DR2 + SN + CamSpec_PR4`, Default box, $\tau = \sqrt{2}$, independent RNG seeds across columns) — Focused IS ($M = 200 \to 2400$) vs un-tilted Direct MC ($M = 3000$):

| SN Sample | Focused IS $M=200$ | Focused IS $M=600$ | Focused IS $M=1200$ | Focused IS $M=2400$ | Direct MC $M=3000$ |
|---|---:|---:|---:|---:|---:|
| Pantheon+ | 0.523 | 0.566 | 0.544 | $0.563 \pm 0.009$ | $0.584 \pm 0.034$ |
| DES-Dovekie | 1.724 | 1.726 | 1.763 | $1.781 \pm 0.028$ | $1.719 \pm 0.096$ |
| Union3.1 | 1.439 | 1.521 | 1.588 | $1.580 \pm 0.026$ | $1.609 \pm 0.092$ |
| DES-SN5YR* | 25.772 | 22.303 | 23.466 | $24.737 \pm 0.402$ | $25.108 \pm 1.302$ |

All four datasets match un-tilted Direct MC within $\le 0.6\sigma$, and batched LM vs `L-BFGS-B` on `DR2+Union3.1+PR4` fission draws matches to `1.62e-8` (null) and `1.84e-9` (alt). High-precision verification at $M = 4000$ (`extra_checks.py`, $1.25\%$ SE) confirms every headline DR2+PR4 value within $\le 0.8\sigma$ (`Pantheon+`: $0.5581 \pm 0.0070$, `DES-Dovekie`: $1.7964 \pm 0.0225$, `Union3.1`: $1.5675 \pm 0.0199$, `Union3*`: $5.1505 \pm 0.0660$, `DES-SN5YR*`: $24.238 \pm 0.302$) and confirms that `DR2+DES-SN5YR*+Planck2018_PR3` ($19.097 \pm 0.242$) lies $3.7\sigma$ below 20.

**3D Gauss–Hermite nuisance-integral convergence** ($E_{\mathrm{prof}}$ and $\mathrm{BF}_{\mathrm{broad}}$, $q^3$ nodes): $q = 5$ matches $q = 7$ to $< 2\times 10^{-8}$ relative error (e.g., $\mathrm{BF}_{\mathrm{broad}}$: DES-Dovekie $2.45720$, Union3.1 $3.63827$, DESY5* $94.55037$). For approximate $R_{\mathrm{mix\text{-}PLR}}$, midpoint grids converge to 5 digits by $n=30$ (`Pantheon+: 0.52441`, `DES-Dovekie: 2.62185`, `Union3.1: 3.87593`, `DESY5*: 101.19845`), while endpoint grids carry the expected $(n/(n-1))^2$ spacing factor.

![Convergence of E_fiss and 3D Gauss-Hermite quadrature](figures/fig4_convergence.png)

### Weakest Step / Scope Limitations

1. **Compressed CMB rather than full $C_\ell$ + lensing likelihood** (the reason our verdict is `partial`): Our compressed CMB likelihoods omit late-ISW and CMB-lensing information ($+2.69$ to $+3.88$ in $\Delta\chi^2_{\mathrm{MAP}}$ relative to full Planck/ACT/SPT); full Boltzmann integration (CAMB/CLASS) over 6+2 cosmological parameters plus foreground nuisances is outside our CPU budget. Note that Gaussian data fission requires Gaussianity of the data vector $D$ with known covariance $C$; for non-Gaussian full low-$\ell$ CMB likelihoods, either Gaussian fission of the high-$\ell$ bandpowers / lensing combined with split-probe UI, or deterministic split/mixture-over-profile e-values would be needed.
2. **Exact Gaussianity assumption in $\bar{E}_{\mathrm{fiss}}$**: Theorem 1 is exact for the published Gaussian BAO, contrast-projected SN, and compressed CMB likelihoods, and our evaluation of $\bar{E}_{\mathrm{fiss}}$ via antithetic 5D-focused IS ($\sim 2.3\%$ SE at $M=1200$) is itself an exact finite-sample e-value for every $M \ge 1$ (though finite-$M$ realizations carry $\sim 2\%$ Monte Carlo scatter around the deterministic integral $\bar{E}_{\mathrm{fiss}}(D)$). For zero-Gaussianity, zero-randomization guarantees, see $\bar{E}_{\mathrm{UI,mix}}$, $\bar{E}_{\mathrm{UI}}$, $E_{\mathrm{mix\text{-}prof}}$, and $E_{\mathrm{prod}}^{\mathrm{prof}}$ (all $< 1$ on current lineages).
3. **Cross-lineage SN overlap & superseded-release contamination**: Pantheon+, DES-Dovekie, and Union3.1 share low-$z$ SNe and cannot be multiplied; fixed-weight historical averaging retains weight on superseded releases such as DES-SN5YR.
4. **Conditioning on CPL and published catalogs**: Results assume flat $w_0w_a$CDM, DESI's published Gaussian BAO covariance, and currently public SN catalogs (Hoyt et al. 2026's host-mass-updated Pantheon+ catalog is not yet in `CobayaSampler/sn_data`).

---

## 8. Exact Reproduce Command & File Inventory

Files in this folder:
- `cosmology_likelihoods.py` — self-consistent flat $w_0w_a$CDM + $0.06\,\mathrm{eV}$ $\nu$ cosmology, BAO, $M_B$-invariant SN (Chebyshev-compressed), and compressed CMB likelihoods;
- `data_fission_evalue.py` — strictly finite-sample proved Rao–Blackwellized Gaussian Data-Fission Split-LRT ($\bar{E}_{\mathrm{fiss}}$), deterministic posterior-mixture cross-probe UI ($\bar{E}_{\mathrm{UI,mix}}$), and strictly proved per-probe products ($E_{\mathrm{prod}}^{\mathrm{fiss}}$, $E_{\mathrm{prod}}^{\mathrm{prof}}$);
- `sequential_evalue.py` — 36-tuple release matrix, sequential weight summaries, prior/$\tau$/LRG2/$r_d$ sensitivities, convergence suite, and approximate $R_{\mathrm{mix\text{-}PLR}}/\mathrm{BF}_{\mathrm{broad}}/R_{\mathrm{prod}}^{\mathrm{indep}}$ benchmarks;
- `verify_evalue_property.py` — arXiv:2607.28918v3 reproduction, constant- vs varying-Jacobian theorem check, exact nonlinear tilted-IS quantification of the $R_{\mathrm{mix\text{-}PLR}}$ and single-probe BAO/SN excess ($>1$), empirical null audit of $\bar{E}_{\mathrm{fiss}}$ across 6 $\phi^*$ points ($6{,}000$ null universes), double-counting violation proof/MC, and UI/$\mathrm{BF}_{\mathrm{narrow}}$ checks;
- `extra_checks.py` — midpoint convergence, direct-22D vs Chebyshev-15D SN fission equivalence, $\tau$-sensitivity, full-CMB+lensing scaling table, Planck Table 2 $r_d$ check, exact nonlinear $6\times 6$ Default-box and $5\times 5$ Narrow-box $R_{\mathrm{PLR}}$ sweeps, deterministic cross-probe test martingale $E_{\mathrm{chain}}$, $M=4000$ high-precision verification, and correlated 2-era sequential null simulation;
- `fetch_data.py` — downloads and SHA-256 verifies all public BAO & SN datasets;
- `make_figures.py` — produces `figures/fig1..fig4_*.png`;
- `data/` — BAO (`dr1/`, `dr2/`) and Union3/Union3.1 (`sn_small/`) data files;
- `results/` — `results_main.json`, `results_verify.json`, `results_extra.json`.

To reproduce from scratch (1–2 CPU cores, `<3 GB` RAM):
```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
python3 fetch_data.py --bao-dir data --sn-dir sn_data
python3 -u sequential_evalue.py --bao-dir data --sn-dir sn_data --out results/results_main.json --fiss-draws 1200
python3 -u verify_evalue_property.py --bao-dir data --sn-dir sn_data --out results/results_verify.json --n-is 600 --n-null 1000
python3 -u extra_checks.py --bao-dir data --sn-dir sn_data --main-json results/results_main.json --out results/results_extra.json
python3 make_figures.py --main-json results/results_main.json --verify-json results/results_verify.json --extra-json results/results_extra.json --out-dir figures
```
