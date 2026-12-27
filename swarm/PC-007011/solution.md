# PC-007011: Valid Scale Cuts for Comparing Field-Level and Correlator-Based Galaxy Inference ($f_{\rm NL}^{\rm loc}$ and $f_{\rm NL}^{\rm eq}$)

## Verdict: `partial`

Full TreePM N-body halo/galaxy catalogs with local and equilateral primordial non-Gaussianity (e.g., Quijote-PNG, AbacusPNG) are gated behind Globus authentication (`Quijote_simulation2` / `Quijote_simulations`), with no direct HTTPS mirrors found on Zenodo or HuggingFace; following access-control rules, we do not bypass authentication and therefore **do not claim results for full TreePM N-body halos**. Instead, this work provides a rigorous partial solution combining:

1. **Exact theory and numerical verification of correlator-organized multi-cutoff field-level likelihoods (`hyb-FLP` and `SM-FLP`)**, extending Pietroni & Schmidt (2026, `arXiv:2604.25385v2`) with a globally positive-definite Hermitian matrix-exponential conditional covariance $C_{HH}(\delta_S) = W_2^{1/2}\exp[M(\delta_S)]W_2^{1/2}$ ($\mathrm{tr}\,M=0$), exact 3-mode verification ($N=3\times 10^5$), and an exact separable 3D FFT operator verified to machine precision (Hermiticity $1.9\times 10^{-16}$; $M_0$ and $\partial_{f_{\rm NL}}M$ ratios $1.000000000000000$ / $1.000000000000002$ local, $1.000000000000047$ equilateral) evaluated with full-reorthogonalized Lanczos + symmetric Gauss–Legendre Duhamel quadrature.
2. **Controlled 3D cosmological `FastPM` dark-matter + Lagrangian biased-tracer mock benchmarks** ($L = 1000\,h^{-1}\mathrm{Mpc}$, $z = 0.5$, $\bar{n} = 3\times 10^{-4}\,(h/\mathrm{Mpc})^3$, Quijote fiducial $\Lambda$CDM) comparing $P(k_P)$, matched $P(k)+B(k)$, asymmetric $P(k_P)+B(k_B)$, composite-operator extensions $P+B+\mathrm{OC}$ / $P+B+\mathrm{OC}_2$, exact 3D Yoshida IR-preconditioned HMC checks (`N_g = 32^3`), and correlator-organized $(L,H,H)$ likelihood increments (`N_g = 48^3`) under **identical** 2nd-order Lagrangian EFT bias model, nuisance priors, **flat $f_{\rm NL}$ prior** (primary, with Andrews+2026 Gaussian $f_{\rm NL}$ priors retained as a secondary ablation), and Gaussian noise model:
   - **Shared Gaussian-IC ($f_{\rm NL}=0$) baseline suites:** All $f_{\rm NL}=0$ bias-test mocks (`run_pb_analysis.py`, `n_mock=128`, `n_cov=1000`, `n_poiss=16`, as well as the `N_g=48^3`, `N_g=32^3`, $\bar{n}$-scaling, `SM-FLP`, and `HMC` runs) are generated with **Gaussian initial conditions ($f_{\rm NL}=0$)**, so on all $f_{\rm NL}=0$ suites the local and equilateral analyses use **identical mock data and identical covariance realizations** and differ only in the forward-model $f_{\rm NL}$ response derivatives (and optional Gaussian prior).
   - **Distinct nonzero-$f_{\rm NL}$ PNG mock suites (`run_nonzero_fnl_pb.py`):** Dedicated 3D `FastPM(96^3)` suites with genuine **local PNG ($f_{\rm NL}^{\rm loc,true}=+50$, including $b_\phi, b_{\phi\delta}$)** and genuine **equilateral PNG ($f_{\rm NL}^{\rm eq,true}=+500$, Scoccimarro+2012 separable kernel)** (`n_mock=64`, `n_cov=640`, `n_poiss=16` each), directly validating signal recovery and bias-threshold compliance at nonzero $f_{\rm NL}$.

*(Scope statement: every empirical mock result below applies strictly to 3D `FastPM` dark-matter + controlled cubic-bias + Poisson-count mocks, NOT to full TreePM N-body halo catalogs or redshift-space HOD galaxies.)*

---

## 1. Executive Summary

Using the problem's bias-validity criterion $|\Delta f_{\rm NL}| / \sigma(f_{\rm NL}) \le 0.25$ at fixed volume $V = 1\,(h^{-1}\mathrm{Gpc})^3$, $z=0.5$, $\bar{n}=3\times 10^{-4}\,(h/\mathrm{Mpc})^3$, 2nd-order Lagrangian EFT bias $\{b_{1L}, b_{2L}, b_{K^2,L}, b_{\nabla^2\delta}, \ln P_\epsilon\}$ (fiducial $b_{1L}=1.0, b_{2L}=0.5, b_{K^2,L}=-0.3, b_{\nabla^2\delta}=0$; unmodeled cubic bias $b_{3L}=0.8, b_{\delta K^2,L}=-0.5$), Andrews et al. (2026, `arXiv:2603.20855v1`) nuisance priors ($b_{2L},b_{K^2,L}\sim\mathcal{N}(b_{\rm fid},3^2)$, $b_{\nabla^2\delta}\sim\mathcal{N}(0,5^2)$, flat $b_{1L},\ln P_\epsilon$), and a **flat $f_{\rm NL}$ prior** as our primary estimator (eliminating zero-centered prior shrinkage so an exact model recovers $100\%$ of any nonzero $f_{\rm NL}$ signal), our main quantitative findings are:

- **Why a flat $f_{\rm NL}$ prior is necessary for a meaningful bias test at nonzero $f_{\rm NL}$:** With the zero-centered Andrews+2026 Gaussian $f_{\rm NL}$ priors ($\mathcal{N}(0,100^2)$ local, $\mathcal{N}(0,1000^2)$ equilateral), linear signal recovery is $R = 1 - \sigma_{\rm post}^2/\sigma_{\rm prior}^2$ (only $51\text{--}68\%$ at the headline cuts). At $f_{\rm NL}^{\rm true}=0$, this artificially shrinks $|\Delta f_{\rm NL}/\sigma|$ by $\sqrt{R} \approx 0.71\text{--}0.82$; at nonzero $f_{\rm NL}^{\rm true}$, prior pull alone introduces bias $-\sqrt{1-R}\,f_{\rm NL}^{\rm true}/\sigma_{\rm prior}$, which **fails $|\Delta f_{\rm NL}/\sigma|\le 0.25$ even on a zero-mismatch exact model** at both $f_{\rm NL}^{\rm loc}=+50$ (`51.1–66.4%` recovery, $\Delta/\sigma=-0.285$ to $-0.341$) and $f_{\rm NL}^{\rm eq}=+500$ (`52.3–59.0%` recovery, $\Delta/\sigma=-0.319$ to $-0.343$).
- **Matched vs asymmetric $P(k_P)+B(k_B)$ scale cuts under flat $f_{\rm NL}$ prior (`N_g=64^3, N_{\rm PM}=96^3`, 10 steps, 16 Poisson draws minus 16 paired Gaussian control draws/box):**
  - **Shared Gaussian-IC ($f_{\rm NL}=0$) suite (`n_mock=128`, `n_cov=1000`, `n_der=48`; identical mock data for local & equilateral, differing only in model):**
    - **Local model (`gb3_poiss`):** $P$-only stays valid through bin label `0.20` (center $0.1876\,h/\mathrm{Mpc}$, $\sigma=80.1$, $+0.202\pm 0.013$). Matched $P+B$ breaks at $k=0.10$ ($-0.304\pm 0.016$), capping at $k=0.08$ ($\sigma=89.1$, $-0.123\pm 0.016$). Asymmetric $P(0.20)+B(0.10)$ stays valid ($-0.160\pm 0.016$) with $\sigma=68.8$, giving gain **$1.296\times$** (5000-resample mock bootstrap 68% & 90% CI `[1.296, 1.296]`, $99.98\%$ reproducibility; 400-resample joint mock+covariance bootstrap median `1.304`, 68% CI `[1.269, 1.332]`, 90% CI `[1.088, 1.354]`). Across bias thresholds $\tau\in[0.15, 0.50]$, the gain stays at `1.296` over $\tau\in[0.20, 0.30]$ and drops to `1.081` at $\tau\in[0.33, 0.40]$ (range **`1.08–1.30`**). Under Gaussian noise (`gb3`), matched `0.12` (`66.9`) vs `0.14_0.12` (`66.6`) gives ratio `1.005` (threshold range `1.005–1.068`).
    - **Equilateral model (`gb3_poiss`):** $P$-only carries minimal standalone sensitivity ($\sigma=3454.7$ at `0.20`, $-0.190\pm 0.015$, because $b_\psi=0$), acting instead to break bias degeneracies in $P+B$. Matched $P+B$ caps at $k=0.10$ ($\sigma=1001.9$, $+0.076\pm 0.018$), while $k=0.12$ sits right on the boundary at $+0.260\pm 0.019$ ($\sigma=865.5$). Asymmetric $P(0.20)+B(0.12)$ stays valid ($+0.153\pm 0.018$) with $\sigma=836.5$, giving point gain **$1.198\times$** with mock bootstrap 68% & 90% CI **`[1.035, 1.198]`** (`69.6%` at `1.198`, `30.4%` at `1.035`; joint mock+cov bootstrap median `1.108`, 68% CI `[1.031, 1.215]`, 90% CI `[1.028, 1.234]`). Across $\tau\in[0.15, 0.50]$, the gain is `1.198` for $\tau\in[0.20, 0.25]$ (100% bootstrap at `0.20`) and `1.035` for $\tau\in[0.28, 0.50]$ (range **`1.035–1.20`**). Under Gaussian noise (`gb3`), `0.16` (`738.6`) vs `0.20_0.16` (`733.8`) gives `1.007` (threshold range `1.007–1.095`).
    - *(Gaussian $f_{\rm NL}$ prior ablation on the same 128 boxes: $\sqrt{R}$ bias shrinkage lets matched $k=0.10$ local and $k=0.12$ equilateral slip inside $|\Delta/\sigma|\le 0.25$, collapsing the apparent `gb3_poiss` gains to `1.053` local and `1.020` equilateral!)*
  - **Distinct nonzero-$f_{\rm NL}$ PNG suites (`n_mock=64`, `n_cov=640`, `n_der=32`, flat $f_{\rm NL}$ prior):**
    - **Local PNG ($f_{\rm NL}^{\rm loc,true}=+50$):** Matched `0.08` ($\sigma=93.5$, $-0.194\pm 0.019$) vs asymmetric `0.18_0.10` ($\sigma=70.1$, $-0.239\pm 0.021$; `0.20_0.08` gives $\sigma=75.8$, $+0.050\pm 0.020$, recovering $\hat f_{\rm NL}=+53.7=107.4\%$) yields gain **$1.333\times$** (68% & 90% bootstrap `[1.233, 1.347]`, threshold range `1.053–1.347` for $\tau\in[0.20, 0.50]$), closely confirming the $f_{\rm NL}=0$ local gain (`1.296`).
    - **Equilateral PNG ($f_{\rm NL}^{\rm eq,true}=+500$):** Matched `0.12` sits just inside threshold ($\sigma=874.8$, $+0.242\pm 0.028$; `0.10` gives $\sigma=940.9$, $+0.137\pm 0.029$) vs asymmetric `0.20_0.12` ($\sigma=829.2$, $+0.228\pm 0.028$; `0.20_0.10` gives $\sigma=879.3$, $+0.071\pm 0.028$, recovering $\hat f_{\rm NL}=+564.8=113.0\%$), yielding gain **$1.055\times$** (68% & 90% bootstrap `[1.055, 1.135]`, threshold range `1.055–1.126` over $\tau\in[0.15, 0.50]$), squarely inside the $f_{\rm NL}=0$ range `[1.035, 1.20]`.
  - **Combined range summary (`gb3_poiss`, flat $f_{\rm NL}$ prior):** Separate $P$ and $B$ cutoffs tighten $\sigma(f_{\rm NL})$ over matched cuts by **`1.23–1.35×` for local PNG** at $\tau\in[0.20, 0.30]$ (`1.05–1.08×` at $\tau\ge 0.33\text{--}0.40$) and **`1.035–1.20×` for equilateral PNG** across $\tau\in[0.15, 0.50]$, with the discrete jump near $\tau\approx 0.25$ driven by matched $k=0.12$ sitting right at $+0.24\text{--}0.26\sigma$.
- **Non-Gaussian shot-noise density scaling ($\bar{n} = 10^{-4} \to 3\times 10^{-4} \to 10^{-3}\,(h/\mathrm{Mpc})^3$, $f_{\rm NL}=0$, flat $f_{\rm NL}$ prior, `N_pm=64^3`, $\Delta k_B=0.03$):** Unmodeled Poisson bispectrum $B_\epsilon = 1/\bar{n}^2$ drives $k=0.18$ matched $P+B$ bias from $-4.63\sigma \to -2.03\sigma \to -0.99\sigma$ (local) and $+4.29\sigma \to +2.35\sigma \to +1.59\sigma$ (equilateral), directly confirming the non-Gaussian noise warning of Akitsu et al. (2025, `arXiv:2509.09673v2`, Sec. VII) for PNG.
- **Composite-operator trispectrum proxy ($\mathrm{OC}_2 = P_{\delta_R^2,\delta_R^2}$, flat $f_{\rm NL}$ prior):** Adding $\mathrm{OC}_2$ tightens equilateral $\sigma$ by $14.8\%$ (`0.14_0.14`: $803.1\to 684.0$) to $19.7\%$ (`0.18_0.18`: $656.2\to 527.0$), **but** inflates cubic-bias `gb3` mismatch from $-0.031\sigma \to +1.194\sigma$ (`0.14`) and $+0.636\sigma \to +2.772\sigma$ (`0.18`). We also observe an exact algebraic redundancy: $\mathrm{OC}_1 = P_{\delta_R,\delta_R^2}$ is a linear combination of the $B$ bins when $k_B = k_{\rm OC} = 0.14$, producing correlation-matrix eigenvalue $-7.2\times 10^{-16}$.
- **Can a correlator-organized field-level likelihood recover discarded information?**
  1. **Analytically and in exact 3-mode tests (`verify_theory.py`):** YES. Factoring $\mathcal{L}_{\rm FLP} = \mathcal{L}_{\rm FLI}(k_F)\,\mathcal{L}_g(k_F<k\le k_P \mid \delta_S)$ using the globally positive-definite matrix-exponential covariance $C_{HH}(\delta_S)=W_2^{1/2}\exp[M(\delta_S)]W_2^{1/2}$ ($\mathrm{tr}\,M=0$) retains all $(L,H,H)$ triangles with $k_L \le k_S \le k_F$ while discarding $(H,H,H)$ triangles and $W_4^{HHHH}$. At moderate coupling ($b_2=0.4, c^2=0.35$), naive $O(M^2)$ quadratic expansion suffers a $45\sigma$ score bias ($b/s=-0.0819$), whereas `SM-FLP (expm PD)` cuts bias $27\times$ ($b/s=-0.0030$), stays $3.83\times$ tighter than `hyb-FLP` ($\sigma_G=2.84$ vs $10.88$; exact FLI $2.65$), and remains unbiased under skewed high-$k$ noise ($\mathrm{skew}=1.5$).
  2. **In 3D cosmology (`N_g=48^3`, $f_{\rm NL}=0$ shared mocks):** We identify two real-world obstructions for naive truncated Edgeworth or raw `exp(M)` FLPs:
     - **100% Edgeworth negativity (`edgeworth_neg_frac = 20/20`):** Even at $k_S = 0.06\,h/\mathrm{Mpc}$, the realized 3D operator $M(\delta_S)$ has Ritz eigenvalues spanning $[-1.47, +2.99]$ (`[-1.51, +3.40]` at `0.08`, `[-1.47, +3.37]` at `0.10`), so $I+M$ is **never** positive definite on any box in our ensemble. Full-reorthogonalized Lanczos ($m=10$, residual $\le 7.1\times 10^{-6}$) evaluates $\exp(-M)z$ globally without divergence.
     - **Nonzero `O(M^2)` 2LPT score mean & `dP_g(k_L)/df_NL` double-counting:** Because 3D 2LPT conditional covariance differs from $\exp(M_{\rm tree})$ at $O(M^2)$, raw `exp(-M)` yields a nonzero model expectation requiring Godambe score-calibration (`s_cal = s - E_model[s]`) and holding $P_g$ fixed inside the conditional increment. At `(k_F,k_S)=(0.06,0.04)` local (`k_P=0.14`), `SM_expm` cuts raw self-bias $14\times$ ($\mu_{\rm SM}=-0.099$ vs $\mu_{\rm OM}=+1.409$) and modulation variance $3.1\times$ ($J_{00}=3.07\times 10^{-3}$ vs $9.42\times 10^{-3}$), while marginalized `P+wSM` (`65.8` flat / `55.5` Gauss) remains statistically indistinguishable from `P_full` (`67.2` flat / `55.8` Gauss) at `n_cov=14, n_resp=2, n_mock=6` — so **no 3D marginalized precision recovery over `P_full` is claimed**.
- **Exact 3D HMC & Laplace log-det pitfall (`N_g=32^3, k_F=0.095`, $f_{\rm NL}=0$):** Using a 4th-order symmetric Yoshida integrator with analytical IR-bulk-flow preconditioning (`eps=0.20, n_leap=3, n_burn=45, n_prod=65`, `acc=1.00`, `rho1=0.39`, `ESS=28.6`, 2 boxes), raw `MAP` local score is $+1.7086$ (true $f_{\rm NL}=0$); adding analytic linear Wiener log-det ($-1.4639$) leaves $+0.2447$ ($\gg \sqrt{F_{\rm lin}}=0.0233$) vs converged 3D HMC $+0.0362\pm 0.0393$ (`burn_end=+0.0251`, consistent with $0$; equilateral: $+0.0290$ vs $+0.0042\pm 0.0011$, `rho1=0.59, ESS=16.7`).

---

## 2. Literature Audit and Novelty Check

All 7 sources listed in the problem entry plus 6 newer 2025–2026 papers were downloaded from `arxiv.org/html/` or `/abs/` and read locally. No paper up to December 2026 compares field-level vs $P+B$ inference at bias-validated asymmetric scale cuts for **both** local and equilateral $f_{\rm NL}$, nor tests correlator-organized multi-cutoff field-level likelihoods on mismatched PNG mocks.

| arXiv ID (version, date) | Authors & Title | Locator read | Relevance / gap |
|---|---|---|---|
| `2603.22415v2` (02 Apr 2026) | E. Chen, D. Green, V. S. H. Lee — *Primordial Non-Gaussianity and the Field-Level Cramér-Rao Bound* | Sec. 3, Sec. 5 | Field-level CR bound; BOSS/DESI/MegaMapper forecasts at fixed $k_{\max}^P=0.22, k_{\max}^B=0.11$; no valid-scale-cut FLI vs $P+B$ ratio. |
| `2405.02252v2` (15 Jul 2026) | Beyond-2pt Collaboration — *A Parameter-Masked Mock Data Challenge...* | Sec. V.2, V.3, VI.3 | Real-space HOD $\sigma_8$ (no $f_{\rm NL}$); EFT FBI ($k_{\max}=0.1$) vs $P+B$ ($k^P\le 0.3, k^B\le 0.15$) plus post-unmasking `P+B restricted` / `FBI extended`. |
| `2410.18039v2` (09 Feb 2025) | J. M. Sullivan et al. — *Local Primordial Non-Gaussian Bias at the Field Level* | Sec. 3–4 | Field-level $b_\phi, b_{\delta\phi}$ at fixed phases; warns freeing $b_\phi$ degrades $f_{\rm NL}^{\rm loc}$ by $2\text{--}3\times$ (reproduced in our Sec. 5.5: $2.45\times$). |
| `2509.09673v2` (24 Sep 2025) | K. Akitsu et al. — *Cosmology inference with perturbative forward modeling at the field level...* | Sec. III, VI, VII | Perturbative mocks for $\{A,\omega_{\rm cdm},H_0\}$, no $f_{\rm NL}$; `P(0.2)+B(0.08)` matches `FLI(0.12)`; Sec. VII shows Poisson noise biases Gaussian FLI. |
| `2603.20855v1` (21 Mar 2026) | A. Andrews et al. — *Field-Level Inference of Primordial Non-Gaussianity with the Quijote Simulation Suite* | Sec. 2.1–2.4, 4.2, Eqs. (7)–(8) | Closest PNG N-body study: BORG on 30 Quijote-PNG local halo boxes ($1\,(h^{-1}\mathrm{Gpc})^3, z=0.5, N=32^3, k_{\max}\approx 0.1, \bar{n}=1.015\times 10^{-4}$); $\sigma(f_{\rm NL}^{\rm loc})=23$ vs Fisher $P+B$ $27\text{--}29$ ($\sim 1.3\times$). Fixed $\sigma_G^2=1.2$, universality $p=1.322$. No equilateral, no asymmetric scale cuts, no FLP. |
| `2604.25385v2` (14 Sep 2026) | M. Pietroni & F. Schmidt — *On the Relation Between Field-Level Posteriors, Correlators, and their Likelihoods* | Sec. 2–4, Eqs. (22)–(24), (30)–(32), (41)–(49), (82)–(84) | Exact FLP expansion in connected $W_n$, Fisher decomposition, $P+B$ cross-cov Schur complement, separates $k_{\max}$ from $\Lambda$. Does not test per-correlator cutoffs or PNG mocks. |
| `2609.16719v1` (15 Sep 2026) | J. Stadler — *Cosmological information from field-level analysis in redshift space* | Sec. 2, Table 3, App. C | LEFTfield vs $P+B$ Fisher at *matched* $k_{\max}=0.14$ on synthetic LEFTfield mocks (no mismatch, no $f_{\rm NL}$). Gains on $\alpha=\sqrt{A_s/A_s^{\rm fid}}$: $1.7\text{--}3.1\times$. |
| `2606.18227v1` (16 Jun 2026) | I. Nikolac, F. Schmidt, B. Tucci — *Field-level vs summaries: convergence of information...* | Sec. 3–4 | Composite-operator correlators (OCs) vs FLI on minimal local quadratic model; motivates our $\mathrm{OC}_1/\mathrm{OC}_2$ tests. |
| `2507.05378v1` (07 Jul 2025) | F. Spezzati et al. — *Equivalence of the field-level inference and conventional analyses on large scales* | Sec. III–IV | $P+B+T$ vs FLI for $A$ in real space ($T$ improves $20\text{--}30\%$). |
| `2511.14677v1` (18 Nov 2025) | D. Sharma et al. — *Equilateral non-Gaussian Bias at the Field Level* | Sec. II.2–II.3, Eqs. (5)–(10), (19) | Equilateral bias $b_\psi$, $\Delta b(k)=f_{\rm NL}b_\psi(k/k_{\rm NL})^2/\mathcal{M}(k)$; motivates our $b_\psi=1$ ablation. |
| `2510.12715v1` (14 Oct 2025) | M. S. Cagliari et al. — *Hierarchical summaries for primordial non-Gaussianities* | Sec. 2–3 | PatchNet hybrid summaries on Quijote-PNG local halos. |
| `2610.08908v1` (06 Oct 2026) | B. Tucci & O. H. E. Philcox — *Full-Shape Analysis of the Redshift-Space Galaxy Trispectrum in the EFTofLSS* | Sec. 2–3 | EFT trispectrum full-shape benchmark (no valid-cut FLI vs $P+B$ ratio). |
| `2611.21718v1` (16 Nov 2026) | J. Adolff & U. Seljak — *Efficient and Optimal Analysis of Galaxy Surveys on Large Scales* | Sec. 2–4 | Fast window-coupled $P(k)$ inference for local $f_{\rm NL}$ on large Gaussian scales. |

**Data-access check (no bypass):** `quijote-simulations.readthedocs.io/en/latest/{png,index,access}.html` confirm Quijote-PNG halo catalogs are distributed via Globus/Binder only. Zenodo and HuggingFace dataset API searches returned no direct HTTPS Quijote-PNG or AbacusPNG halo catalogs.

---

## 3. Correlator-Organized Multi-Cutoff Field-Level Likelihood (Theory & Exact Verification)

### 3.1 Exact Factorization and PD Matrix-Exponential `SM-FLP`

Partition Fourier modes into low-$k$ $L=\{0<|\mathbf{k}|\le k_F\}$, a squeezed conditioning subset $S=\{0<|\mathbf{k}|\le k_S\}\subseteq L$, and high-$k$ $H=\{k_F<|\mathbf{k}|\le k_P\}$. Exact factorization $\mathcal{L}[\delta_L,\delta_H]=\mathcal{L}_{\rm FLI}[\delta_L]\,\mathcal{L}[\delta_H\mid \delta_L]$ motivates three nested likelihoods with separate correlator cutoffs:

1. **`FLI(k_F)`:** full forward-model field-level posterior on $|\mathbf{k}|\le k_F$ (retains all $W_n$ up to $k_F$).
2. **`hyb-FLP(k_F, k_P)`:** $\mathcal{L}_{\rm FLI}[\delta_L]\,\mathcal{L}_g[\delta_H]$, where $\mathcal{L}_g[\delta_H]$ is the diagonal Gaussian likelihood with model $P_g(k;\theta)$ on $H$. Discards all cross-scale $W_{n\ge 3}(L,\dots,H)$ and high-$k$ non-Gaussianity, keeping $W_2(k)$ up to $k_P$.
3. **`SM-FLP(k_F, k_S, k_P)`:** $\mathcal{L}_{\rm FLI}[\delta_L]\,\mathcal{L}_{\rm SM}[\delta_H\mid \delta_S]$, with globally positive-definite conditional covariance
   $$C_{HH}(\delta_S;\theta) = W_2^{1/2}\,\exp\!\bigl[M(\delta_S;\theta)\bigr]\,W_2^{1/2}, \qquad \mathrm{tr}\,M = 0,$$
   where the Hermitian zero-trace operator $M$ acting on whitened $z(\mathbf{k})=\delta_d(\mathbf{k})/\sqrt{W_2(\mathbf{k})}$ is
   $$(Mz)(\mathbf{k}_1) = \mathbf{1}_H(\mathbf{k}_1)\sum_{\mathbf{k}_L\in S}\frac{\delta_d(\mathbf{k}_L)}{W_2(\mathbf{k}_L)}\frac{W_3(\mathbf{k}_L,\mathbf{k}_1-\mathbf{k}_L,-\mathbf{k}_1)}{\sqrt{W_2(\mathbf{k}_1)W_2(\mathbf{k}_1-\mathbf{k}_L)}}\,z(\mathbf{k}_1-\mathbf{k}_L).$$
   Because $\det\exp(M)=\exp(\mathrm{tr}\,M)=1$, the log-determinant reduces strictly to $\ln\det W_2$ while retaining all $(L,H,H)$ bispectrum triangles ($k_L\le k_S$, $k_{1,2}\in(k_F,k_P]$) and discarding $(H,H,H)$ triangles and $W_4^{HHHH}$. Its score is immune at leading order to non-Gaussian high-$k$ noise ($W_3^{HHH}, W_4^{HHHH}$).

   **Subtlety discovered in 3D:** If the true data satisfy $E[zz^\dagger\mid\delta_S]=\exp(M)$, the raw score satisfies $E[\partial_\theta(-\frac12 z^\dagger e^{-M}z)]=0$ identically. When $C_{\rm true}(H\mid S)$ differs from $\exp(M_{\rm tree})$ at $O(M^2)$ (which occurs in 3D 2LPT whenever $\|M\|_2 \gtrsim 1$), the raw score acquires a nonzero mean $\mu_{\rm SM}=E_{\rm model}[s_{\rm SM}]$ and must be used in score-calibrated Godambe M-estimation form:
   $$s^{\rm cal}(d)=s(d)-E_{\rm model}[s], \qquad H_{\rm true}=\left.\frac{\partial E_{\rm model}[s(d(\theta))]}{\partial\theta^T}\right|_{\theta_0}, \qquad \mathrm{Cov}(\hat\theta)=(H_{\rm true}+P^{-1})^{-1}(J+P^{-1})(H_{\rm true}+P^{-1})^{-T}.$$

   **Exact separable 3D FFT implementation:** Using $Z_2$ scalar/dipole/quadrupole factorization and Scoccimarro et al. (2012) separable equilateral weights, `SqueezedModulatedLikelihood.apply_M` applies $M$ in ~15 FFTs without forming a dense matrix. We compute $\exp(-tM)z$ simultaneously at symmetric Gauss–Legendre nodes via full-reorthogonalized Lanczos and evaluate $\partial_\theta[-\frac12 z^\dagger(e^{-M}-I)z]$ via the symmetric Duhamel integral.

### 3.2 Exact 3-Mode Verification (`verify_theory.py` -> `verify_theory_results.json`)

For a coupled 3-mode system $(L, H_1, H_2)$ with $N=300{,}000$ draws and exact Gauss–Hermite quadrature for `Exact FLI`, comparing `hyb`, truncated $O(M^2)$ `SM-FLP (quad)`, globally PD `SM-FLP (expm PD)`, and `Exact FLI` (naive truncated Edgeworth PDF negativity fraction also recorded):

| Regime | Analytic $F_{W_2}/F_{W_3}$ | `hyb` $\sigma_G$ ($b/s$) | `SM quad` $\sigma_G$ ($b/s$) | `SM expm PD` $\sigma_G$ ($b/s$) | `Exact FLI` $\sigma_G$ ($b/s$) | Edgeworth PDF$\le 0$ |
|---|---:|---:|---:|---:|---:|---:|
| Weak ($b_2=0.1, c^2=0.1$) | $4.81\times 10^{-5} / 8.85\times 10^{-3}$ | $124.08$ ($-0.0012$) | $10.39$ ($-0.0007$) | $10.66$ ($+0.0002$) | $10.64$ ($+0.0004$) | $0.0047\%$ |
| Moderate ($b_2=0.4, c^2=0.35$) | $0.0101 / 0.1254$ | $10.88$ ($-0.0003$) | $2.12$ (**$-0.0819$, 45$\sigma$**) | **$2.84$ ($-0.0030$)** | $2.65$ ($+0.0010$) | $0.149\%$ |
| Skewed $H$ noise ($\mathrm{skew}=1.5$, weak) | $4.81\times 10^{-5} / 8.85\times 10^{-3}$ | $194.96$ ($+0.0015$) | $10.38$ ($-0.0003$) | $10.66$ ($+0.0006$) | $10.61$ ($+0.0006$) | $0.0073\%$ |
| Skewed $H$ noise ($\mathrm{skew}=1.5$, mod.) | $0.0101 / 0.1254$ | $11.19$ ($+0.0017$) | $2.13$ (**$-0.0804$**) | **$2.87$ ($-0.0019$)** | $2.70$ ($+0.0030$) | $0.183\%$ |
| Pure $f_{\rm NL}=0, b_2=0, c^2=0.2$ | $0 / 0.04610$ | — ($H=2.7\times 10^{-5}, J=0$) | $4.66$ ($+0.0005$) | $4.66$ ($+0.0005$) | $4.67$ ($+0.0005$) | $0\%$ |

In the moderate-coupling regime, `SM-FLP (expm PD)` cuts score bias **$27\times$** relative to `SM quad` ($-0.00088\pm 0.00054$ vs $-0.02028\pm 0.00045$), recovers $3.83\times$ tighter $\sigma_G$ than `hyb`, and remains unbiased under skewed non-Gaussian high-$k$ noise.

---

## 4. 3D Simulation Pipeline, Mock Disclosure, Unit Validation, and Convergence

- **Cosmology & ICs (`sim_fastpm.py`):** Eisenstein–Hu (1998) transfer function with BAO wiggles; Quijote fiducial $\Lambda$CDM ($\Omega_m=0.3175, \Omega_b=0.049, h=0.6711, n_s=0.9624, \sigma_8=0.834, A_\phi=1.3525\times 10^{-8}$, $D(0.5)=0.76823, f(0.5)=0.76290$). Initial conditions generated up to $k_{\rm ic}=0.195\,h/\mathrm{Mpc}$ (`N_g=64^3`), $0.145$ (`48^3`), $0.095$ (`32^3`).
- **Explicit Mock-Data Disclosure ($f_{\rm NL}=0$ vs nonzero-$f_{\rm NL}$ suites):**
  1. **Shared Gaussian-IC ($f_{\rm NL}=0$) suites:** In `run_pb_analysis.py` (`N_g=64^3, N_{\rm PM}=96^3`, `n_mock=128`, `n_cov=1000`, `n_der=48`), `run_n48_matched_pb.py`, `run_n32_matched_pb.py`, `run_bonus_ablations.py` ($\bar{n}$-scaling), `run_sm_quick_final.py`, and `run_hmc_map_vs_exact.py`, all bias-test mocks and covariance realizations are generated with **Gaussian initial conditions ($f_{\rm NL}=0$)**. Thus on all $f_{\rm NL}=0$ suites, the local and equilateral analyses use **identical mock data and identical covariance matrices** and differ only in the forward-model $f_{\rm NL}$ response $\partial\mu/\partial f_{\rm NL}$ (and optional Gaussian prior).
  2. **Distinct nonzero-$f_{\rm NL}$ PNG suites (`run_nonzero_fnl_pb.py`):** To test signal recovery and bias at nonzero $f_{\rm NL}$ with genuinely non-Gaussian initial conditions, we additionally generate two separate `FastPM(96^3, 10 steps)` mock suites (`n_mock=64`, `n_cov=640`, `n_der=32` each): (i) a **local PNG suite** at $f_{\rm NL}^{\rm loc,true}=+50$ with $\phi_{\rm NG}=\phi_G+f_{\rm NL}(\phi_G^2-\langle\phi_G^2\rangle)$ and Lagrangian scale-dependent bias $b_\phi=2\delta_c(1+b_{1L}-p_{\rm univ})$, $b_{\phi\delta}$, and (ii) an **equilateral PNG suite** at $f_{\rm NL}^{\rm eq,true}=+500$ using the Scoccimarro et al. (2012) separable equilateral potential kernel ($b_\psi=0$).
- **Dynamics, Tracers & Variance Reduction (`sim_fastpm.py`, `field_model.py`, `run_pb_analysis.py`):** $C^1$-smooth TSC `FastPM` ($N_p=N_m$, kick-drift-kick, $z_{\rm in}=29\to z_{\rm out}=0.5$). Four mock types on paired white-noise seeds (control-variate variance reduction **$1321\times$** local and **$2038\times$** equilateral at `0.14_0.14`):
  - `null`: independent matched 2LPT + 2nd-order bias + Gaussian white noise ($P_\epsilon=1/\bar{n}=3333.3\,(h^{-1}\mathrm{Mpc})^3$).
  - `grav`: `FastPM` gravity + 2nd-order bias + paired Gaussian noise.
  - `gb3`: `FastPM` gravity + unmodeled cubic bias ($b_{3L}=0.8, b_{\delta K^2,L}=-0.5$) + paired Gaussian noise.
  - `gb3_poiss`: `FastPM` gravity + unmodeled cubic bias + discrete cell Poisson counts $\lambda(\mathbf{x})=\bar{n}\,\Delta V\max(1+\delta_g(\mathbf{x}),0)$. On `N_g=64^3`, we average `n_poiss=16` independent Poisson draws per box minus `n_poiss=16` independent Gaussian noise draws on the paired 2LPT control box (strictly unbiased in expectation, reducing uncancelled shot-noise variance $10\times$ per box relative to 4 Poisson vs 1 Gaussian draw, and cutting overall bias SE by $6\times$ to $\pm 0.013\text{--}0.019\sigma$ across 128 boxes). FastPM particle displacements are computed once per seed and reused across `grav` and `gb3` (verified identical to `~6e-13`).
- **Unit validations:**
  - `ForwardModel2LPT` vs `build_fastpm_tracer_k(use_fastpm=False)` at nonzero $f_{\rm NL}$: relative error $7.52\times 10^{-15}$ (local $+50$) and $7.44\times 10^{-15}$ (equilateral $+500$).
  - `ForwardModel2LPT` exact analytical adjoint directional-derivative error: $9.56\times 10^{-8}$ (local), $6.90\times 10^{-7}$ (equilateral); bias-marginalization optimality $3.64\times 10^{-8}$.
  - Linear injection recovery ($\delta f_{\rm NL}=+50$ local / $+500$ eq at `0.14_0.14`, `ablations_*.json`): flat-prior relative error **`2.76e-14`** (local) and **`1.00e-14`** (equilateral); Gaussian-prior recovery fraction matches analytic $R=1-\sigma_{\rm post}^2/\sigma_{\rm prior}^2$ identically (`0.736/0.736` local, `0.608/0.608` equilateral).
  - `SqueezedModulatedLikelihood.apply_M`: Hermiticity `rel_err = 1.940e-16` (local), `1.993e-16` (equilateral); single-triangle exact ratio vs analytic tree-level 2LPT bispectrum: `M0 = 1.000000000000000`, `dM = 1.000000000000002` (local), `1.000000000000047` (equilateral).
  - Full-reorthogonalized Lanczos ($m=14$) vs Gauss–Legendre Duhamel (`GL4`) vs central FD ($m=18$) at `N=48^3, kS=0.06`: Krylov residual $2.81\times 10^{-11}$, `f_NL` rel. err. $6.33\times 10^{-9}$.
- **Exact bin centers (`pb_arrays_local.npz`, `N_g=64^3, k_{\rm ic}=0.195`):**
  - `k_P_c` (16 bins): `[0.0089, 0.0170, 0.0259, 0.0366, 0.0495, 0.0647, 0.0817, 0.0979, 0.1127, 0.1278, 0.1429, 0.1578, 0.1727, 0.1876, 0.2024, 0.2173]`. Label `kP=0.18` includes up to center `0.1727` (edge `0.180`), and label **`0.20`** includes up to center **`0.1876`** (edge `0.195`; higher bins empty since `k_ic=0.195`).
  - `k_B_c` (9 shells, 115 triangles): `[0.0155, 0.0320, 0.0515, 0.0713, 0.0908, 0.1105, 0.1304, 0.1504, 0.1703]`.
  - `k_OC_c` (6 bins, $k_{\rm OC}=0.14$): `[0.0185, 0.0400, 0.0641, 0.0887, 0.1105, 0.1304]`.

### 4.1 `FastPM` Grid and Timestep Convergence (`fastpm_convergence.json`, 4 seeds, vs `PM128_s10`)

$k$-bin centers: `[0.0297, 0.0643, 0.0908, 0.1105, 0.1304, 0.1504, 0.1703, 0.1903]`. Tracked triangles: squeezed `(0.023, 0.122, 0.122)`, equil-mid `(0.083, 0.083, 0.083)`, equil-high `(0.162, 0.162, 0.162)`.

| Config (`s/box`) | $P/P_{128}$ (8 bins) | $r(k)$ vs `PM128` | $B/B_{128}$ (3 tris) |
|---|---|---|---|
| `PM64_s10` ($2.32$) | `0.9824, 0.9279, 0.8699, 0.8262, 0.7920, 0.7747, 0.7949, 0.8787` | `1.0000, 0.9997, 0.9987, 0.9957, 0.9893, 0.9755, 0.9508, 0.9246` | `0.8681, 0.8257, 0.6020` |
| **`PM96_s10` ($4.99$, prod.)** | `0.9968, 0.9859, 0.9721, 0.9583, 0.9444, 0.9307, 0.9202, 0.9218` | `1.0000, 1.0000, 0.9999, 0.9998, 0.9993, 0.9982, 0.9963, 0.9922` | `0.9598, 0.9585, 0.8665` |
| `PM96_s20` ($9.64$) | `0.9968, 0.9860, 0.9723, 0.9585, 0.9444, 0.9307, 0.9203, 0.9229` | `1.0000, 1.0000, 0.9999, 0.9997, 0.9993, 0.9982, 0.9962, 0.9921` | `0.9669, 0.9714, 0.8792` |

**Honest convergence note:** Timestep integration is converged to $10^{-4}$ (`PM96_s10` vs `PM96_s20`). Although `sim_fastpm.py:535` deconvolves $W_{\rm TSC}^2$, the finite $N_m=N_p$ force mesh leaves a $2.8\text{--}8.0\%$ softening deficit in $P(k)$ at $k=0.09\text{--}0.17$ relative to `PM128` (while phase cross-correlation remains $r\ge 0.9963$ up to $k=0.17$).

### 4.2 Covariance Sample-Size (`n_cov`) and Triangle-Binning Convergence (Flat $f_{\rm NL}$ Prior)

From `ablations_{local,equilateral}.json` (Hartlap-corrected $\sigma_{\rm flat}(f_{\rm NL})$ vs raw, up to `n_cov=1000`) and `bonus_ablations.json` ($\Delta k_B = 0.020$ vs $0.030$, flat $f_{\rm NL}$ prior):

| Shape & $(k_P, k_B)$ | `n_cov=240` (H / raw) | `360` | `480` | `640` | `800` | `1000` (prod.) |
|---|---:|---:|---:|---:|---:|---:|
| Local `(0.10, 0.10)` | `69.6 / 64.1` | `73.4 / 69.5` | `75.0 / 72.1` | `76.3 / 74.0` | `76.3 / 74.6` | `74.4 / 73.0` |
| Local `(0.14, 0.14)` | `55.3 / 46.2` | `58.0 / 51.8` | `59.8 / 55.1` | `60.4 / 56.9` | `60.1 / 57.3` | `59.9 / 57.7` |
| Local `(0.18, 0.18)` | `49.4 / 33.5` | `52.3 / 41.8` | `52.7 / 45.0` | `52.6 / 47.0` | `52.1 / 47.7` | `51.3 / 47.9` |
| Local `(0.20, 0.10)` | `65.3 / 59.3` | `68.0 / 63.9` | `69.4 / 66.3` | `70.6 / 68.3` | `70.5 / 68.6` | `68.8 / 67.3` |
| Equil `(0.10, 0.10)` | `977.1 / 903.9` | `1010.3 / 960.5` | `1016.5 / 979.4` | `1002.4 / 975.0` | `1003.2 / 981.3` | `1001.9 / 984.5` |
| Equil `(0.14, 0.14)` | `771.7 / 661.4` | `804.1 / 729.5` | `819.4 / 764.3` | `802.7 / 762.3` | `796.6 / 765.1` | `803.1 / 777.7` |
| Equil `(0.18, 0.18)` | `611.4 / 423.3` | `658.5 / 533.7` | `640.4 / 552.1` | `638.5 / 574.3` | `651.5 / 600.1` | `656.2 / 615.1` |
| Equil `(0.20, 0.10)` | `843.3 / 773.0` | `881.0 / 833.4` | `887.9 / 852.4` | `886.1 / 859.5` | `896.8 / 875.5` | `904.0 / 886.8` |

Triangle-bin width convergence ($\sigma_{0.030}/\sigma_{0.020}$ at $k=0.10, 0.12, 0.14, 0.16, 0.18$, flat $f_{\rm NL}$ prior): local `1.058, 1.080, 1.044, 1.143, 1.031`; equilateral `1.191, 1.101, 1.034, 1.121, 1.028` (finer $\Delta k_B=0.020$ captures shape dependence $3\text{--}19\%$ better, especially at low $k$ where fewer triangles fit inside coarse bins).

---

## 5. Production $P(k_P)$ vs $P(k_P)+B(k_B)$ Scale-Cut Results (`N_g=64^3, N_{\rm PM}=96^3`)

### 5.1 Shared Gaussian-IC ($f_{\rm NL}=0$) Suite Under Primary Flat $f_{\rm NL}$ Prior (`pb_results_{local,equilateral}.json`)

All mocks in this table have **true $f_{\rm NL}=0$** (`n_mock=128`, `n_cov=1000`, `n_poiss=16`); local and equilateral analyses use **identical mock fields and identical covariance realizations** and differ only in $\partial\mu/\partial f_{\rm NL}$. Entries show flat-$f_{\rm NL}$-prior $\sigma_{\rm flat}(f_{\rm NL})$ and $(\Delta f_{\rm NL}/\sigma_{\rm flat})\pm\mathrm{SE}$ (paired control-variate SE for `grav`, `gb3`, `gb3_poiss`; unpaired cosmic-variance SE for `null`).

**Local model ($f_{\rm NL}^{\rm true}=0$, flat $f_{\rm NL}$ prior; label `0.20` = $k_P \le 0.1876$):**

| $k_{\max}$ | `null` $P+B$ | `grav` $P+B$ | `gb3` $P$ | `gb3` $P+B$ | `gb3` $P(0.20)+B$ | `gb3_poiss` $P$ | `gb3_poiss` $P+B$ | `gb3_poiss` $P(0.20)+B$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `0.06` | `101.6 (-0.036±0.090)` | `101.6 (-0.013±0.000)` | `109.4 (-0.006±0.002)` | `101.6 (-0.015±0.002)` | `78.9 (-0.143±0.002)` | `109.4 (+0.066±0.013)` | `101.6 (+0.061±0.014)` | `78.9 (+0.180±0.013)` |
| `0.08` | `89.1 (-0.081±0.092)` | `89.1 (-0.029±0.001)` | `107.1 (-0.006±0.002)` | `89.1 (-0.058±0.003)` | `74.5 (-0.201±0.003)` | `107.1 (+0.057±0.013)` | **`89.1 (-0.123±0.016)`** | `74.5 (+0.076±0.014)` |
| `0.10` | `74.4 (-0.029±0.104)` | `74.4 (-0.067±0.001)` | `91.5 (-0.023±0.002)` | `74.4 (-0.139±0.004)` | `68.8 (-0.287±0.004)` | `91.5 (+0.139±0.013)` | `74.4 (-0.304±0.016)` | **`68.8 (-0.160±0.016)`** |
| `0.12` | `66.9 (-0.047±0.107)` | `66.9 (-0.099±0.002)` | `86.0 (-0.041±0.002)` | **`66.9 (-0.229±0.005)`** | `63.7 (-0.395±0.005)` | `86.0 (+0.190±0.013)` | `66.9 (-0.628±0.019)` | `63.7 (-0.517±0.020)` |
| `0.14` | `59.9 (-0.098±0.105)` | **`59.9 (-0.169±0.003)`** | `84.2 (-0.053±0.003)` | `59.9 (-0.436±0.007)` | `57.8 (-0.594±0.007)` | `84.2 (+0.159±0.013)` | `59.9 (-1.293±0.022)` | `57.8 (-1.169±0.022)` |
| `0.16` | `54.7 (-0.125±0.105)` | `54.7 (-0.264±0.004)` | `80.6 (-0.110±0.003)` | `54.7 (-0.627±0.010)` | `53.6 (-0.735±0.010)` | `80.6 (+0.185±0.013)` | `54.7 (-1.919±0.024)` | `53.6 (-1.738±0.024)` |
| `0.18` | `51.3 (-0.104±0.110)` | `51.3 (-0.397±0.006)` | `80.1 (-0.122±0.002)` | `51.3 (-0.845±0.013)` | `50.4 (-0.926±0.013)` | `80.1 (+0.201±0.013)` | `51.3 (-3.103±0.028)` | `50.4 (-2.808±0.029)` |

`P_only` at label `0.20`: `gb3` `80.1 (-0.121±0.002)`, `gb3_poiss` `80.1 (+0.202±0.013)`. Best valid $|\Delta/\sigma|\le 0.25$ cuts: `grav` matched `0.14` (`59.9`) vs asym `0.16_0.14` (`59.3`, ratio `1.009`); `gb3` matched `0.12` (`66.9`) vs asym `0.14_0.12` (`66.6`, ratio `1.005`); `gb3_poiss` matched `0.08` (`89.1`) vs asym `0.20_0.10` (`68.8`, ratio **`1.296`**). At $|\Delta/\sigma|\le 0.50$: `gb3` `0.14` (`59.9`) vs `0.18_0.14` (`58.9`, `1.017`); `gb3_poiss` `0.10` (`74.4`) vs `0.18_0.12` (`64.9`, `1.146`).

**Equilateral model ($f_{\rm NL}^{\rm true}=0$, flat $f_{\rm NL}$ prior; label `0.20` = $k_P \le 0.1876$):**

| $k_{\max}$ | `null` $P+B$ | `grav` $P+B$ | `gb3` $P$ | `gb3` $P+B$ | `gb3` $P(0.20)+B$ | `gb3_poiss` $P$ | `gb3_poiss` $P+B$ | `gb3_poiss` $P(0.20)+B$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `0.06` | `1768.6 (+0.187±0.088)` | `1768.6 (-0.012±0.000)` | `15546.9 (+0.001±0.002)` | `1768.6 (-0.022±0.002)` | `1398.0 (+0.144±0.002)` | `15546.9 (+0.026±0.013)` | `1768.6 (+0.040±0.015)` | `1398.0 (-0.012±0.014)` |
| `0.08` | `1309.3 (+0.190±0.086)` | `1309.3 (-0.035±0.001)` | `15073.3 (+0.002±0.002)` | `1309.3 (-0.070±0.003)` | `1104.3 (+0.051±0.003)` | `15073.3 (+0.034±0.012)` | `1309.3 (+0.003±0.017)` | `1104.3 (-0.148±0.017)` |
| `0.10` | `1001.9 (+0.142±0.096)` | `1001.9 (-0.053±0.001)` | `7996.9 (+0.032±0.003)` | `1001.9 (-0.139±0.004)` | `904.0 (-0.101±0.004)` | `7996.9 (-0.146±0.014)` | **`1001.9 (+0.076±0.018)`** | `904.0 (-0.109±0.018)` |
| `0.12` | `865.5 (+0.139±0.095)` | `865.5 (-0.045±0.002)` | `5583.6 (+0.063±0.003)` | `865.5 (-0.143±0.004)` | `836.5 (-0.153±0.004)` | `5583.6 (-0.224±0.017)` | `865.5 (+0.260±0.019)` | **`836.5 (+0.153±0.018)`** |
| `0.14` | `803.1 (+0.122±0.091)` | `803.1 (-0.005±0.002)` | `4675.6 (+0.088±0.003)` | `803.1 (-0.031±0.004)` | `786.4 (-0.065±0.005)` | `4675.6 (-0.116±0.016)` | `803.1 (+0.757±0.019)` | `786.4 (+0.592±0.018)` |
| `0.16` | `738.6 (+0.135±0.090)` | **`738.6 (+0.155±0.003)`** | `3595.4 (+0.198±0.003)` | **`738.6 (+0.243±0.006)`** | **`733.8 (+0.207±0.006)`** | `3595.4 (-0.148±0.015)` | `738.6 (+1.512±0.020)` | `733.8 (+1.409±0.020)` |
| `0.18` | `656.2 (+0.124±0.096)` | `656.2 (+0.460±0.005)` | `3575.7 (+0.207±0.003)` | `656.2 (+0.636±0.009)` | `656.0 (+0.613±0.009)` | `3575.7 (-0.162±0.014)` | `656.2 (+3.346±0.024)` | `656.0 (+3.394±0.024)` |

`P_only` at label `0.20`: `gb3` `3454.7 (+0.171±0.004)`, `gb3_poiss` `3454.7 (-0.190±0.015)`. Best valid $|\Delta/\sigma|\le 0.25$ cuts: `grav` matched `0.16` (`738.6`) vs asym `0.20_0.16` (`733.8`, `1.007`); `gb3` matched `0.16` (`738.6`) vs asym `0.20_0.16` (`733.8`, `1.007`); `gb3_poiss` matched `0.10` (`1001.9`) vs asym `0.20_0.12` (`836.5`, ratio **`1.198`**, with `0.12_0.12` sitting right on the boundary at $+0.260\pm 0.019$, see Sec. 5.3).

### 5.2 Distinct Nonzero-$f_{\rm NL}$ PNG Suites & Signal-Recovery Verification (`pb_nonzero_results_{local,equilateral}.json`)

To make the bias test directly meaningful at nonzero $f_{\rm NL}$ and test genuine distinct PNG mocks, `run_nonzero_fnl_pb.py` generates two separate `FastPM(96^3, 10 steps)` suites (`n_mock=64`, `n_cov=640`, `n_der=32`, `n_poiss=16`): local PNG at $f_{\rm NL}^{\rm loc,true}=+50$ and equilateral PNG at $f_{\rm NL}^{\rm eq,true}=+500$. We evaluate both (a) exact local bias & cut selection at $\theta_{\rm true}$ under a flat $f_{\rm NL}$ prior, and (b) full 6-parameter nonlinear profile-likelihood recovery starting from $f_{\rm NL}=0$ (using exact cubic Hermite interpolation matching $\mu$ and $\partial_{f_{\rm NL}}\mu$ identically at both $0$ and $f_{\rm NL}^{\rm true}$), comparing the **flat $f_{\rm NL}$ prior** against the **Andrews+2026 Gaussian $f_{\rm NL}$ prior** ($\mathcal{N}(0,100^2)$ / $\mathcal{N}(0,1000^2)$):

**Nonzero-$f_{\rm NL}$ cut validation (`gb3_poiss`, flat $f_{\rm NL}$ prior, $\theta_{\rm true}$):**

| $k_{\max}$ | Local ($+50$) matched `gb3_poiss` | Local ($+50$) $P(0.20)+B$ | Equil ($+500$) matched `gb3_poiss` | Equil ($+500$) $P(0.20)+B$ |
|---:|---:|---:|---:|---:|
| `0.06` | `112.5 (+0.014±0.017)` | `84.6 (+0.132±0.020)` | `1618.5 (+0.037±0.022)` | `1503.0 (+0.036±0.021)` |
| `0.08` | **`93.5 (-0.194±0.019)`** | `75.8 (+0.051±0.020)` | `1178.5 (-0.010±0.028)` | `1096.2 (-0.055±0.025)` |
| `0.10` | `73.1 (-0.362±0.021)` | `69.4 (-0.261±0.021)`* | `940.9 (+0.137±0.029)` | `879.3 (+0.071±0.028)` |
| `0.12` | `65.3 (-0.628±0.027)` | `63.7 (-0.535±0.027)` | **`874.8 (+0.242±0.028)`** | **`829.2 (+0.228±0.028)`** |
| `0.14` | `59.3 (-1.176±0.031)` | `57.8 (-1.054±0.031)` | `781.5 (+0.732±0.029)` | `764.9 (+0.676±0.029)` |
| `0.16` | `55.3 (-2.140±0.033)` | `54.0 (-1.942±0.034)` | `691.8 (+1.488±0.028)` | `689.3 (+1.553±0.029)` |
| `0.18` | `52.1 (-3.264±0.037)` | `50.8 (-2.990±0.038)` | `602.8 (+4.103±0.039)` | `603.1 (+4.121±0.040)` |

*For local $+50$ at $|\Delta/\sigma|\le 0.25$, `0.18_0.10` is valid ($\sigma=70.1$, $-0.239\pm 0.021$), giving ratio **`1.333`** (`93.5/70.1`, 68% & 90% bootstrap `[1.233, 1.347]`); `0.20_0.10` sits just outside at $-0.261\pm 0.021$ ($\sigma=69.4$), while `0.20_0.08` is cleanly unbiased ($+0.051\pm 0.020$, ratio `1.233`). For equilateral $+500$, `0.12_0.12` sits just inside at $+0.242\pm 0.028$ vs `0.20_0.12` ($+0.228\pm 0.028$), giving ratio **`1.055`** (68% & 90% bootstrap `[1.055, 1.135]`, threshold range `1.055–1.126`). Unpaired `null` mocks are consistent with zero across all cuts (`+0.088±0.127` to `+0.269±0.141` local; `-0.166±0.149` to `+0.001±0.119` equil); `grav` and `gb3` ratios are `1.005` / `1.005` (local) and `1.004` / `1.004` (equilateral).

**Direct nonlinear signal recovery from $f_{\rm NL}=0$ (flat $f_{\rm NL}$ prior vs Andrews+2026 Gaussian $f_{\rm NL}$ prior):**

| Suite & Cut | Flat: `exact_model` rec. ($b/\sigma$) | Flat: `gb3` rec. ($b/\sigma$) | Flat: `gb3_poiss` $\hat f_{\rm NL}$ (rec., $b/\sigma$) | Gauss prior: `exact_model` rec. ($b/\sigma$) | Gauss prior: `gb3_poiss` $\hat f_{\rm NL}$ (rec., $b/\sigma$) |
|---|---:|---:|---:|---:|---:|
| Local $+50$ (`0.08_0.08`) | `100.0% (0.000)` | `88.6% (-0.060)` | `+31.7 (63.4%, -0.188±0.018)` | **`51.1% (-0.341)`** | `+15.8 (31.6%, -0.476)` |
| Local $+50$ (`0.10_0.10`) | `100.0% (0.000)` | `78.6% (-0.143)` | `+23.6 (47.3%, -0.346±0.021)` | **`63.8% (-0.295)`** | `+14.8 (29.6%, -0.570)` |
| Local $+50$ (`0.20_0.08`) | `100.0% (0.000)` | `74.8% (-0.161)` | `+53.7 (107.4%, +0.050±0.020)` | **`62.3% (-0.302)`** | `+34.0 (68.0%, -0.259)` |
| Local $+50$ (`0.20_0.10`) | `100.0% (0.000)` | `64.0% (-0.248)` | `+32.4 (64.8%, -0.251±0.021)` | **`66.4% (-0.285)`** | `+21.4 (42.9%, -0.486)` |
| Equil $+500$ (`0.08_0.08`) | `100.0% (0.000)` | `79.3% (-0.087)` | `+488.4 (97.7%, -0.010±0.027)` | **`40.7% (-0.382)`** | `+200.4 (40.1%, -0.387)` |
| Equil $+500$ (`0.10_0.10`) | `100.0% (0.000)` | `71.9% (-0.149)` | `+626.1 (125.2%, +0.137±0.028)` | **`52.3% (-0.343)`** | `+332.1 (66.4%, -0.243)` |
| Equil $+500$ (`0.20_0.10`) | `100.0% (0.000)` | `76.7% (-0.133)` | `+564.8 (113.0%, +0.073±0.028)` | **`56.1% (-0.331)`** | `+312.2 (62.4%, -0.280)` |
| Equil $+500$ (`0.20_0.12`) | `100.0% (0.000)` | `64.9% (-0.212)` | `+693.8 (138.8%, +0.234±0.028)` | **`59.0% (-0.319)`** | `+405.7 (81.1%, -0.145)`* |

*Note the accidental cancellation at equilateral `0.20_0.12` under the Gaussian prior: the positive Poisson bias ($+0.234\sigma$) cancels half of the negative prior-shrinkage bias ($-0.319\sigma$), giving $-0.145\sigma$ for $f_{\rm NL}^{\rm eq}=+500$. We directly verified the sign flip with negative-$f_{\rm NL}$ FastPM(`96^3`) mocks (`run_nonzero_fnl_pb.py --tag neg`, `n_mock=16`, `n_cov=320`, `n_der=16`, `n_poiss=16` $\to$ `pb_nonzero_neg_results_{local,equilateral}.json`): at $f_{\rm NL}^{\rm eq}=-500$, the Gaussian-prior shrinkage bias ($+0.305\sigma$) and positive Poisson bias **add constructively** to $+0.502\sigma$ at `0.20_0.12` (`36.8%` recovery, failing $|\Delta/\sigma|\le 0.25$ on every cut from `+0.284` to `+0.502`), whereas the flat-$f_{\rm NL}$-prior estimator stays unbiased (`0.10_0.10`: $+0.095\pm 0.064$, `0.20_0.12`: $+0.241\pm 0.058$, gain `1.144×`, 68% boot `[1.067, 1.144]`). Similarly, at $f_{\rm NL}^{\rm loc}=-50$, the flat-$f_{\rm NL}$-prior estimator yields matched `0.08` ($\sigma=68.5$, $-0.126\pm 0.047$; smaller $\sigma$ because negative $f_{\rm NL}^{\rm loc}$ suppresses low-$k$ $P_g$ cosmic variance) vs asymmetric `0.20_0.10` ($\sigma=54.6$, $-0.227\pm 0.050$), gain `1.255×` (68% boot `[1.189, 1.283]`), confirming full sign symmetry under the flat prior (see `figures/fig5_nonzero_and_thresholds.png`).

### 5.3 Cutoff-Gain Uncertainty, Threshold Dependence, and Sample-Size Convergence

Because the $(k_P, k_B)$ grid is discrete ($\Delta k = 0.02\,h/\mathrm{Mpc}$), the gain $\sigma_{\rm matched}/\sigma_{\rm asym}$ exhibits step jumps whenever a cut crosses the bias threshold $\tau = |\Delta f_{\rm NL}/\sigma|_{\max}$. Below we report the complete threshold sweep ($\tau \in [0.15, 0.50]$), 5000-resample mock bootstraps, 400-resample joint `(mock + covariance)` bootstraps, and sample-size convergence across $n_{\rm mock} = 32, 64, 96, 128$ (all on `gb3_poiss`, flat $f_{\rm NL}$ prior, plus the Gaussian-prior ablation for comparison):

**Threshold dependence of `gb3_poiss` cutoff gain $\sigma_{\rm matched}/\sigma_{\rm asym}$ (format: `ratio (k_eq / k_P_k_B)`):**

| $\tau$ | Local $f_{\rm NL}=0$ (flat, 128) | Local $+50$ (flat, 64) | Local $f_{\rm NL}=0$ (Gauss ablation) | Equil $f_{\rm NL}=0$ (flat, 128) | Equil $+500$ (flat, 64) | Equil $f_{\rm NL}=0$ (Gauss ablation) |
|---:|---:|---:|---:|---:|---:|---:|
| `0.15` | `1.280 (0.08 / 0.18_0.10)` | `1.484 (0.06 / 0.20_0.08)` | `1.174 (0.08 / 0.20_0.10)` | `1.108 (0.10 / 0.20_0.10)` | `1.070 (0.10 / 0.20_0.10)` | `1.103 (0.10 / 0.20_0.12)` |
| `0.20` | `1.296 (0.08 / 0.20_0.10)` | `1.233 (0.08 / 0.20_0.08)` | `1.174 (0.08 / 0.20_0.10)` | `1.198 (0.10 / 0.20_0.12)` | `1.070 (0.10 / 0.20_0.10)` | `1.020 (0.12 / 0.20_0.12)` |
| `0.22` | `1.296 (0.08 / 0.20_0.10)` | `1.233 (0.08 / 0.20_0.08)` | `1.174 (0.08 / 0.20_0.10)` | `1.198 (0.10 / 0.20_0.12)` | `1.126 (0.10 / 0.16_0.12)` | `1.020 (0.12 / 0.20_0.12)` |
| **`0.25`** | **`1.296 (0.08 / 0.20_0.10)`** | **`1.333 (0.08 / 0.18_0.10)`** | `1.053 (0.10 / 0.20_0.10)` | **`1.198 (0.10 / 0.20_0.12)`** | **`1.055 (0.12 / 0.20_0.12)`** | `1.020 (0.12 / 0.20_0.12)` |
| `0.28` | `1.296 (0.08 / 0.20_0.10)` | `1.347 (0.08 / 0.20_0.10)` | `1.053 (0.10 / 0.20_0.10)` | `1.035 (0.12 / 0.20_0.12)` | `1.055 (0.12 / 0.20_0.12)` | `1.020 (0.12 / 0.20_0.12)` |
| `0.30` | `1.296 (0.08 / 0.20_0.10)` | `1.347 (0.08 / 0.20_0.10)` | `1.053 (0.10 / 0.20_0.10)` | `1.035 (0.12 / 0.20_0.12)` | `1.055 (0.12 / 0.20_0.12)` | `1.020 (0.12 / 0.20_0.12)` |
| `0.33` | `1.081 (0.10 / 0.20_0.10)` | `1.347 (0.08 / 0.20_0.10)` | `1.053 (0.10 / 0.20_0.10)` | `1.035 (0.12 / 0.20_0.12)` | `1.055 (0.12 / 0.20_0.12)` | `1.020 (0.12 / 0.20_0.12)` |
| `0.40` | `1.081 (0.10 / 0.20_0.10)` | `1.053 (0.10 / 0.20_0.10)` | `1.053 (0.10 / 0.20_0.10)` | `1.035 (0.12 / 0.20_0.12)` | `1.055 (0.12 / 0.20_0.12)` | `1.020 (0.12 / 0.20_0.12)` |
| `0.50` | `1.146 (0.10 / 0.18_0.12)` | `1.053 (0.10 / 0.20_0.10)` | `1.110 (0.10 / 0.20_0.12)` | `1.035 (0.12 / 0.20_0.12)` | `1.055 (0.12 / 0.20_0.12)` | `1.059 (0.12 / 0.20_0.14)` |

**Bootstrap uncertainty & mock sample-size convergence at $\tau=0.25$ (`gb3_poiss`, flat $f_{\rm NL}$ prior):**

| Suite / Resampling | Point ratio | Median | 68% CI | 90% CI | Dominant cut-pair frequencies |
|---|---:|---:|---:|---:|---|
| Local $f_{\rm NL}=0$ (`n=32`, 16-draw) | `1.296` | `1.296` | `[1.296, 1.296]` | `[1.081, 1.296]` | `0.08 / 0.20_0.10` |
| Local $f_{\rm NL}=0$ (`n=64 / 96 / 128`) | `1.296` | `1.296` | `[1.296, 1.296]` | `[1.296, 1.296]` | `0.08 / 0.20_0.10` (`99.98%` at `n=128`) |
| Local $f_{\rm NL}=0$ joint `(mock+cov)` (`n=128,1000`) | `1.296` | `1.304` | `[1.269, 1.332]` | `[1.088, 1.354]` | `0.08/0.20_0.10` (`88.0%`), `0.10/0.20_0.10` (`8.8%`) |
| Local $f_{\rm NL}=+50$ (`n=64`, mock boot) | `1.333` | `1.333` | `[1.233, 1.347]` | `[1.233, 1.347]` | `0.08/0.18_0.10` (`39.3%`), `0.08/0.20_0.10` (`30.5%`), `0.08/0.20_0.08` (`30.1%`) |
| Equil $f_{\rm NL}=0$ (`n=32`, 16-draw) | `1.035` | `1.035` | `[1.035, 1.198]` | `[1.035, 1.198]` | splits `0.10` vs `0.12` matched |
| Equil $f_{\rm NL}=0$ (`n=64 / 96 / 128`) | `1.198` | `1.198` | `[1.035, 1.198]` | `[1.035, 1.198]` | `0.10/0.20_0.12` (`69.6%`), `0.12/0.20_0.12` (`30.4%`) at `n=128` |
| Equil $f_{\rm NL}=0$ joint `(mock+cov)` (`n=128,1000`) | `1.198` | `1.108` | `[1.031, 1.215]` | `[1.028, 1.234]` | `0.10/0.20_0.12` (`46.3%`), `0.12/0.20_0.12` (`43.8%`), `0.10/0.20_0.10` (`9.3%`) |
| Equil $f_{\rm NL}=+500$ (`n=64`, mock boot) | `1.055` | `1.055` | `[1.055, 1.135]` | `[1.055, 1.135]` | `0.12/0.20_0.12` (`60.3%`), `0.10/0.20_0.12` (`18.5%`), `0.10/0.16_0.12` (`12.3%`) |

*(Continuity note vs earlier 32-box Gaussian-prior submission: on the earlier 32-box stored arrays with `n_cov=640`, switching to a flat $f_{\rm NL}$ prior gave `96.4 vs 73.4` [local] and `982.4 vs 880.0` [equilateral]. Increasing `n_cov` $640\to 1000$, `n_mock` $32\to 128$, and `n_poiss` $4\to 16$ tightens the Hartlap-corrected errors to `89.1 vs 68.8` [local] and `1001.9 vs 836.5` [equilateral], reduces bias SE $6\times$, locks the local flat-prior gain across $\tau\in[0.20, 0.30]$, and clarifies why equilateral oscillates between `1.035–1.055` and `1.135–1.198` around $\tau=0.25$ because matched $k=0.12$ sits right at $+0.24\text{--}0.26\sigma$. We also verified in `ablations_{local,equilateral}.json` that: (i) monotone-prefix cut selection produces **identical** matched and asymmetric cuts to unconstrained selection for both shapes (`monotone_prefix_check_gb3_poiss_025.identical = true`); and (ii) a weak-prior width sweep confirms local converges to `0.08` vs `0.20_0.10` for $\sigma_{\rm prior}\ge 200$ [`R>=0.83`, `ratio=1.251–1.296`, requiring $\sigma_{\rm prior}\ge 300$ for $|{\rm pull}|<0.05\sigma$ at $f_{\rm NL}=50$], while equilateral requires $\sigma_{\rm prior}\ge 5000$ [`R>=0.96`, `ratio=1.191–1.198`] to avoid nudging `0.12_0.12` below `0.25`.)*

### 5.4 Covariance, Composite-Operator, and Prior/Marginalization Ablations (`ablations_{local,equilateral}.json`)

Correlation-matrix whitening plus `pinv(rcond=1e-10)` fixes the exact algebraic redundancy of $\mathrm{OC}_1$ inside $B$ at $k_B=k_{\rm OC}=0.14$ (minimum correlation eigenvalue $-7.24\times 10^{-16}$). All columns below use the **primary flat $f_{\rm NL}$ prior** except `Gauss prior`, which shows the Andrews+2026 Gaussian $f_{\rm NL}$ prior and its exact signal-recovery factor $R = 1 - \sigma_{\rm post}^2/\sigma_{\rm prior}^2$:

| Shape $(k_P, k_B)$ | `P` | `PB_full` (`gb3 b/s`) | `no_cross` | `gauss` | `PB+OC` (`b/s`) | `PB+OC2` (`b/s`) | `Gauss prior (R)` | `fix Peps` | `fix b2,K2` | `unmarg` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Local `(0.08,0.08)` | `107.1` | `89.1 (-0.058)` | `77.5` | `65.7` | `69.2 (-0.097)` | `81.8 (-0.046)` | `66.5 (R=0.56)` | `78.3` | `87.1` | `42.9` |
| Local `(0.10,0.10)` | `91.5` | `74.4 (-0.139)` | `62.5` | `46.1` | `64.3 (+0.226)` | `70.4 (+0.104)` | `59.7 (R=0.64)` | `71.3` | `71.8` | `34.6` |
| Local `(0.14,0.14)` | `84.2` | `59.9 (-0.436)` | `52.1` | `28.4` | `58.5 (+0.000)` | `58.5 (-0.031)` | `51.4 (R=0.74)` | `59.7` | `56.8` | `29.4` |
| Local `(0.18,0.18)` | `80.1` | `51.3 (-0.845)` | `46.6` | `19.7` | `50.8 (-0.418)` | `50.8 (-0.459)` | `45.6 (R=0.79)` | `51.0` | `48.7` | `24.4` |
| Local `(0.20,0.08)` | `80.1` | `74.5 (-0.201)` | `64.2` | `56.8` | `63.0 (+0.043)` | `70.4 (-0.476)` | `59.7 (R=0.64)` | `69.9` | `70.0` | `23.7` |
| Local `(0.20,0.10)` | `80.1` | `68.8 (-0.287)` | `57.2` | `43.9` | `61.0 (+0.094)` | `66.8 (-0.117)` | `56.7 (R=0.68)` | `65.0` | `66.8` | `23.3` |
| Local `(0.20,0.12)` | `80.1` | `63.7 (-0.395)` | `53.1` | `34.5` | `58.8 (-0.023)` | `61.5 (+0.109)` | `53.8 (R=0.71)` | `60.9` | `62.3` | `23.2` |
| Equil `(0.08,0.08)` | `15073.3` | `1309.3 (-0.070)` | `1292.1` | `1191.8` | `991.5 (-0.103)` | `1032.1 (-0.059)` | `794.7 (R=0.37)` | `1227.8` | `586.5` | `363.4` |
| Equil `(0.10,0.10)` | `7996.9` | `1001.9 (-0.139)` | `995.4` | `934.9` | `850.2 (+0.626)` | `910.0 (+0.548)` | `707.8 (R=0.50)` | `944.7` | `412.8` | `270.1` |
| Equil `(0.14,0.14)` | `4675.6` | `803.1 (-0.031)` | `804.4` | `770.2` | `685.4 (+1.203)` | `684.0 (+1.194)` | `626.2 (R=0.61)` | `698.3` | `331.7` | `197.9` |
| Equil `(0.18,0.18)` | `3575.7` | `656.2 (+0.636)` | `678.0` | `600.5` | `528.1 (+2.741)` | `527.0 (+2.772)` | `548.6 (R=0.70)` | `585.5` | `252.1` | `155.1` |
| Equil `(0.20,0.08)` | `3454.7` | `1104.3 (+0.051)` | `1197.4` | `1112.9` | `766.8 (+0.639)` | `957.1 (+0.062)` | `741.3 (R=0.45)` | `1102.0` | `369.4` | `161.1` |
| Equil `(0.20,0.10)` | `3454.7` | `904.0 (-0.101)` | `964.9` | `911.5` | `726.6 (+0.971)` | `797.1 (+0.886)` | `670.6 (R=0.55)` | `883.7` | `355.0` | `157.9` |
| Equil `(0.20,0.12)` | `3454.7` | `836.5 (-0.153)` | `862.0` | `822.4` | `696.9 (+1.147)` | `697.0 (+1.182)` | `641.6 (R=0.59)` | `753.9` | `334.4` | `155.2` |

Key physics: (i) omitting $\Sigma_{PB}$ and non-Gaussian $PP/BB$ underestimates local $\sigma_{\rm flat}$ by $46\%$ (`0.20,0.12`: $34.5$ vs $63.7$) and $62\%$ (`0.18,0.18`: $19.7$ vs $51.3$), whereas on equilateral `(0.20,0.10)` $\Sigma_{PB}$ *tightens* $\sigma_{\rm flat}$ by $6.3\%$ ($964.9\to 904.0$); (ii) marginalizing $b_{2L},b_{K^2,L}$ dominates equilateral ($331.7\to 803.1$, $2.42\times$); (iii) higher-order $\mathrm{OC}_2$ tightens equilateral $14.8\text{--}19.7\%$ while inflating cubic-bias mismatch $4.4\text{--}38\times$.

### 5.5 Number-Density, $b_\phi$-Prior, and $b_\psi$ Ablations (`bonus_ablations.json`, Flat $f_{\rm NL}$ Prior, `N_pm=64^3, dkB=0.03`)

- **Number density $\bar{n}$ (`gb3_poiss`, shared $f_{\rm NL}=0$ mocks, matched $P+B$, flat $f_{\rm NL}$ prior):**
  - Local `k=0.06/0.09/0.12/0.15/0.18`: $\bar{n}=10^{-4}$: `126.0(-0.04)/100.5(-0.64)/80.0(-1.55)/73.1(-3.31)/71.1(-4.63)`; $\bar{n}=3\times 10^{-4}$: `112.6(+0.03)/92.4(-0.13)/70.8(-0.35)/64.7(-1.21)/61.5(-2.03)`; $\bar{n}=10^{-3}$: `107.7(+0.09)/90.1(+0.06)/67.6(-0.02)/62.0(-0.50)/57.0(-0.99)`.
  - Equilateral: $\bar{n}=10^{-4}$: `3035.3(+0.05)/1420.5(-0.13)/1154.6(-0.35)/994.3(+1.03)/885.8(+4.29)`; $\bar{n}=3\times 10^{-4}$: `2646.6(+0.16)/1156.9(+0.27)/939.1(+0.49)/805.3(+1.35)/667.4(+2.35)`; $\bar{n}=10^{-3}$: `2501.1(+0.07)/1080.3(+0.43)/860.1(+0.81)/738.6(+1.30)/580.9(+1.59)`.
  *(At $\bar{n}=10^{-4}$, matching `2603.20855`, unmodeled Poisson $B_\epsilon=1/\bar{n}^2$ biases `0.09` local by $-0.64\sigma$ while asymmetric `P(0.195)+B(0.09)` stays at $\sigma=86.9, -0.08\sigma$.)*
- **$b_\phi$ prior @ $f_{\rm NL}^{\rm loc}=50$ ($b_\phi^{\rm fid}=2.286$, `0.14_0.14`, flat $f_{\rm NL}$ / prior `100`):** `fixed_univ` `54.3/47.7`, $\sigma(b_\phi)=0.5$: `54.8/48.1`, $1.0$: `56.4/49.1`, $2.0$: `62.0/52.7`, `flat_bphi`: `133.3/80.0` (**$2.45\times$** flat-prior loss; cf. `2410.18039`). At `0.18_0.10`: `63.5/53.6` $\to$ `206.2/90.0` ($3.25\times$); at `0.18_0.18`: `46.5/42.2` $\to$ `97.1/69.7` ($2.09\times$).
- **Equilateral $b_\psi=1.0$ (`2511.14677`, flat $f_{\rm NL}$ prior):** `P+B` shifts `953->1049` (`0.12`), `830->920` (`0.15`), `675->699` (`0.18`) due to slight anti-correlation with $b_{\nabla^2\delta}k^2\delta$ and the primordial equilateral bispectrum.

---

## 6. 3D Correlator-Organized `SM-FLP` and Exact HMC `FLI` Benchmarks (Shared $f_{\rm NL}=0$ Mocks)

*(All mocks in Sec. 6 were generated with Gaussian initial conditions, $f_{\rm NL}=0$, so local and equilateral runs share identical mock data and differ only in the model.)*

### 6.1 Apples-to-Apples `N_g=48^3` `P+B` Baseline (`n48_pb_matched_{local,equilateral}.json`, $N_{\rm PM}=96^3$, Flat $f_{\rm NL}$ Prior)

| Shape | `kF=0.06` (`PB_eq` / `P(0.14)+B`) | `0.08` | `0.10` | `0.12` | `0.14` |
|---|---|---|---|---|---|
| Local (`gb3`, `poiss`) | `100.0 (-0.027, -0.047)` / `78.1 (-0.171, -0.122)` | `82.0 (-0.083, -0.400)` / `72.2 (-0.192, -0.369)` | `68.5 (-0.201, -0.547)` / `67.9 (-0.255, -0.600)` | `60.7 (-0.401, -1.198)` | `52.5 (-0.993, -3.365)` |
| Equil (`gb3`, `poiss`) | `1897.5 (-0.026, +0.128)` / `1551.1 (+0.290, +0.479)` | `1287.0 (-0.131, +0.017)` / `1123.9 (+0.095, +0.170)` | `969.5 (-0.275, -0.101)` / `889.9 (-0.140, +0.006)` | `793.5 (-0.346, +0.109)` | `712.9 (-0.341, +1.030)` |

### 6.2 Edgeworth Positivity Breakdown & Score-Calibration Diagnosis (`sm_cal_{local,equilateral}_kSkF_N48.json`)

Evaluating the exact Lanczos-GL2 operator on 20 2LPT realizations at `N_g=48^3, kP_high=0.14`:
- **`kF=kS=0.06`:** Ritz spectrum `[-1.47, +2.99]`, `edgeworth_neg_frac = 20/20 (100%)`, Krylov residual $\le 7.1\times 10^{-6}$, raw `mu_SM_0 = -0.318±0.007` (local), `-0.039` (equilateral).
- **`kF=kS=0.08`:** Ritz spectrum `[-1.51, +3.40]`, `edgeworth_neg_frac = 20/20 (100%)`, raw `mu_SM_0 = -0.119` (local), `-0.021` (equilateral).
- **`kF=kS=0.10`:** Ritz spectrum `[-1.47, +3.37]`, `edgeworth_neg_frac = 20/20 (100%)`, raw `mu_SM_0 = +0.442` (local), `+0.041` (equilateral).

We also identified a score-definition trap in `run_sm_cal_n48.py` (diagnostic only, not used for headline numbers): allowing $\partial_{f_{\rm NL}}P_g(k_L)$ to vary inside `u_L = delta_d / P_g` partially cancels the positive $(L,H,H)$ bispectrum response. Section 6.3 therefore holds $P_g$ fixed at $\theta_{\rm fid}$ inside the conditional increment while $L_g(k\le 0.14)$ carries the full $P_g(\theta)$ Fisher information.

### 6.3 Clean Pure-$(L,H,H)$ `O(M)` and Lanczos `SM-FLP` Recovery (`sm_pure_n48_*.json`)

Clean fixed-$P_g$ runs (`run_sm_quick_final.py`, `N_g=48^3, N_{\rm PM}=96^3, k_P=0.14`, `n_cov=24, n_resp=4, n_mock=8` for `O(M)`, and `n_cov=14, n_resp=2, n_mock=6, m_lanczos=8, GL2` for `SM_expm` at `kF=0.06, kS=0.04`, $f_{\rm NL}=0$ mocks). The table reports the Andrews+2026 Gaussian-prior $\sigma_G$ (with flat-$f_{\rm NL}$-prior values noted below; note `hf6 = 23/16 = 1.4375`, and `13/6 = 2.167` for `SM_expm`):

| Shape & $(k_F, k_S)$ | Estimator | $H_{00}$ (inc) | $J_{00}$ (inc) | $\mu_0$ | $\alpha^*$ | $\sigma_G$ (Gauss) | `grav` $b/s$ | `gb3` $b/s$ | `gb3_poiss` $b/s$ |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Local `(0.06, 0.04)` | `P_full` | $1.955\times 10^{-3}$ | — | — | — | `55.8` (`67.2` flat) | `-0.174±0.003` | `-0.170±0.005` | `-0.147±0.161` |
| Local `(0.06, 0.04)` | `P+wOM` | $+2.944\times 10^{-3}$ | $9.417\times 10^{-3}$ | $+1.409$ | `0.313` | `65.0` (`75.1` flat) | `-0.105±0.016` | `-0.097±0.023` | `-0.204±0.188` |
| Local `(0.06, 0.04)` | `P+wSM` (`neg=1/14`) | $+8.461\times 10^{-4}$ | $3.069\times 10^{-3}$ | **$-0.099$** | `0.276` | `55.5` (`65.8` flat) | `-0.212±0.015` | `-0.209±0.023` | `-0.418±0.299` |
| Local `(0.06, 0.06)` | `P+wOM` | $+3.790\times 10^{-3}$ | $1.359\times 10^{-2}$ | $+2.388$ | `0.279` | `59.8` (`68.2` flat) | `-0.179±0.015` | `-0.189±0.024` | `-0.411±0.198` |
| Local `(0.08, 0.08)` | `P+wOM` | $+3.379\times 10^{-3}$ | $1.018\times 10^{-2}$ | $+2.257$ | `0.332` | `58.9` (`66.8` flat) | `-0.352±0.013` | `-0.372±0.023` | `-0.956±0.246` |
| Local `(0.10, 0.10)` | `P+wOM` | $+2.195\times 10^{-3}$ | $4.302\times 10^{-3}$ | $+1.423$ | `0.510` | `71.7` (`80.8` flat) | `-0.835±0.018` | `-0.841±0.017` | `-2.981±0.431` |
| Equil `(0.06, 0.04)` | `P_full` | $1.912\times 10^{-5}$ | — | — | — | `977.4` (`4625.4` flat) | `+0.100±0.003` | `+0.091±0.003` | `+0.095±0.037` |
| Equil `(0.06, 0.04)` | `P+wOM` | $+5.950\times 10^{-6}$ | $1.369\times 10^{-5}$ | $+0.052$ | `0.435` | `958.1` (`2785.8` flat) | `+0.007±0.007` | `-0.061±0.010` | `-0.117±0.142` |
| Equil `(0.06, 0.04)` | `P+wSM` (`neg=1/14`) | $+3.000\times 10^{-6}$ | $3.211\times 10^{-6}$ | **$-0.002$** | `0.934` | `1068.2` (`3302.5` flat) | `-0.040±0.014` | `-0.141±0.015` | `-0.200±0.275` |
| Equil `(0.06, 0.06)` | `P+wOM` | $+2.213\times 10^{-5}$ | $6.945\times 10^{-5}$ | $+0.160$ | `0.319` | `956.7` (`2109.8` flat) | `-0.078±0.008` | `-0.151±0.012` | `-0.081±0.165` |
| Equil `(0.08, 0.08)` | `P+wOM` | $+3.035\times 10^{-5}$ | $7.636\times 10^{-5}$ | $+0.202$ | `0.397` | `959.9` (`2039.8` flat) | `+0.131±0.009` | `+0.118±0.011` | `+0.663±0.207` |
| Equil `(0.10, 0.10)` | `P+wOM` | $+2.447\times 10^{-5}$ | $5.137\times 10^{-5}$ | $+0.152$ | `0.476` | `989.0` (`2117.9` flat) | `+0.454±0.019` | `+0.506±0.022` | `+2.109±0.253` |

*(Here $H_{00}$ for `P_full` is the Gaussian $P(0.14)$ Fisher diagonal; for `P+wOM`/`P+wSM`, $H_{00}$ and $J_{00}$ are the increment terms alone. Even at `k_S=0.04`, $1/14$ (`7.1%`) of realizations violate Edgeworth positivity $I+M\succ 0$. On local `(0.06,0.04)`, `SM_expm` cuts raw self-bias $14\times$ and `J_00` $3.1\times$, while marginalized `P+wSM` (`65.8` flat / `55.5` Gauss) is statistically indistinguishable from `P_full` (`67.2` flat / `55.8` Gauss) at `n_cov=14, n_resp=2, n_mock=6`; on equilateral, `P_full` under the Gaussian prior (`977.4`) is 95.5% prior-dominated (`4625.4` flat because $b_\psi=0$), so while `P+wOM`/`P+wSM` reduce the flat-prior error relative to $P$-only (`2109.8–3302.5`, `gb3/poiss` unbiased at `k_S<=0.06`), they remain far weaker than full `P(0.14)+B(k_B)` (`889.9–1551.1`) because squeezed $(L,H,H)$ configurations suppress the equilateral shape. Thus no 3D recovery competitive with full $P+B$ is claimed.)*

### 6.4 Exact 3D HMC vs MAP+Wiener-det & `N_g=32^3` Matched `P+B` (`n32_pb_matched_*.json`, `hmc_map_vs_exact_n32.json`)

Apples-to-apples `N_g=32^3, N_{\rm PM}=64^3` `P` and `P+B` baselines ($f_{\rm NL}=0$ shared mocks, **flat $f_{\rm NL}$ prior**):
- Local: `kF=0.06`: `P=114.5`, `P+B(14)=106.1` (`grav=-0.069, gb3=-0.075, poiss=+0.023`); `0.08`: `P=110.2`, `P+B(24)=97.3` (`-0.123, -0.147, -0.288`); `0.095`: `P=102.9`, `P+B(38)=85.9` (`-0.567, -0.607, -0.894`).
- Equilateral: `kF=0.06`: `P=43091.0`, `P+B(14)=1766.6` (`-0.071, -0.077, +0.122`); `0.08`: `P=13287.2`, `P+B(24)=1256.3` (`-0.225, -0.248, -0.152`); `0.095`: `P=8443.2`, `P+B(38)=965.7` (`-0.461, -0.515, -0.801`).

Exact 3D Yoshida IR-preconditioned HMC check (`run_hmc_map_vs_exact.py` $\to$ `hmc_map_vs_exact_n32.json`, $N=32^3, k_F=0.095, L=1000, z=0.5, P_\epsilon=3333.3$, 2 boxes, $f_{\rm NL}=0$, `n_burn=45, n_prod=65, eps=0.20, n_leap=3`, `acc=1.00`):

| Shape | `d_wiener_logdet` | `MAP` | `MAP + Wiener det` | `burn_end` | `rho1 / ESS` | Exact 3D Yoshida HMC ($\pm$ box SE) |
|---|---:|---:|---:|---:|---:|---:|
| Local | `-1.4639` | `+1.7086` | `+0.2447` | `+0.0251` | `0.39 / 28.6` | **`+0.0362 ± 0.0393`** |
| Equilateral | `0.0000` | `+0.0290` | `+0.0290` | `+0.0109` | `0.59 / 16.7` | **`+0.0042 ± 0.0011`** |

*(Even with analytic linear Wiener log-det correction, local `MAP+Wiener = +0.2447` exceeds the single-box linear score SD $\sqrt{F_{\rm lin}} \approx 0.0233$ by $>10\times$, whereas the converged Yoshida HMC chain drops to `burn_end = +0.0251` and mean `+0.0362 ± 0.0393`, consistent with zero.)*

---

## 7. Weakest Step and `still_open`

- **Weakest step:** Our mocks are 3D `FastPM` dark-matter particle-mesh fields ($N_{\rm PM}=96^3$, finite $N_m=N_p$ force mesh with $2.8\text{--}8.0\%$ $P(k)$ softening at $k=0.09\text{--}0.17$ vs `PM128`) weighted by Lagrangian EFT bias operators ($b_{3L}=0.8, b_{\delta K^2,L}=-0.5$) and cell Poisson counts — **not** full TreePM N-body halo/galaxy catalogs with halo exclusion, assembly bias, or redshift-space fingers-of-god. In addition, the full 3D exact HMC FLI sweep over `N_g=64^3` is computationally prohibitive on 2 CPU cores, so full 3D HMC verification is restricted to `N_g=32^3` ($k_F \le 0.095\,h/\mathrm{Mpc}$, `n_boxes=2`), and the `SM-FLP` 3D test uses `N_g=48^3` ($k_P=0.14$, `f_NL=0`) with finite `n_cov` (`14` for `SM_expm`, `24` for `O(M)`) where marginalized `P+wSM` is statistically indistinguishable from `P_full`. Finally, on equilateral `gb3_poiss`, matched $k=0.12$ sits right at $+0.24\text{--}0.26\sigma$, making the equilateral cutoff gain intrinsically bimodal (`1.035–1.055` vs `1.135–1.198`) across $\tau=0.25$ and bootstrap resamplings.
- **Still open:**
  1. Direct evaluation of the valid-scale-cut $\sigma(f_{\rm NL}^{\rm FLI})/\sigma(f_{\rm NL}^{P+B})$ ratio on public TreePM N-body halo catalogs (Quijote-PNG, AbacusPNG) in both real and redshift space, for both local and equilateral PNG (requires Globus access / multi-core GPU HMC/LEFTfield).
  2. Full 3D HMC-based `FLI(k_F)` + `SM-FLP(k_F, k_S, k_P)` joint posterior sampling at $k_P \ge 0.20\,h/\mathrm{Mpc}$ with $N_g \ge 64^3$ and explicit Poisson / sub-Poisson likelihood (removing the Gaussian-noise mismatch).
  3. Perturbative 1-loop/resummed modeling of $M(\delta_S)$ inside `SM-FLP` so that $\mu_{\rm SM}=E[s_{\rm SM}]$ vanishes naturally without score calibration at $k_S \gtrsim 0.04\,h/\mathrm{Mpc}$.

---

## 8. Reproduction Commands (<= 2 CPU cores, `<3.5 GB` RAM)

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
python3 verify_theory.py                               # ~5 s   -> verify_theory_results.json
python3 run_convergence.py                             # ~2.5 m -> fastpm_convergence.json
python3 run_pb_analysis.py --ng 64 --npm 96 --k-ic 0.195 --n-der 48 --n-cov 1000 --n-mock 128 --n-poiss 16 --workers 2  # ~14 m -> pb_{results,arrays}_{local,equilateral}.{json,npz}
python3 run_nonzero_fnl_pb.py --ng 64 --npm 96 --k-ic 0.195 --n-der 32 --n-cov 640 --n-mock 64 --n-poiss 16 --fnl-local 50 --fnl-equil 500 --workers 2  # ~16 m -> pb_nonzero_{results,arrays}_{local,equilateral}.{json,npz}
python3 run_nonzero_fnl_pb.py --ng 64 --npm 96 --k-ic 0.195 --n-der 16 --n-cov 320 --n-mock 16 --n-poiss 16 --fnl-local -50 --fnl-equil -500 --workers 2 --tag neg  # ~5 m -> pb_nonzero_neg_{results,arrays}_{local,equilateral}.{json,npz}
python3 run_ablations.py                               # ~10 s  -> ablations_{local,equilateral}.json
python3 run_bonus_ablations.py                         # ~11 m  -> bonus_ablations.json
python3 run_n32_matched_pb.py                          # ~3 m   -> n32_pb_matched_{local,equilateral}.json
python3 run_n48_matched_pb.py                          # ~7.5 m -> n48_pb_matched_{local,equilateral}.json
python3 -u run_sm_quick_final.py                       # ~28 m  -> sm_pure_n48_{local,equilateral}.json
python3 -u run_hmc_map_vs_exact.py                     # ~2.5 m -> hmc_map_vs_exact_n32.json
python3 make_figures.py                                # ~5 s   -> figures/*.png
```

Dependencies pinned in `requirements.txt` (`numpy==2.2.6`, `scipy==1.15.3`, `numba==0.61.2`, `matplotlib==3.10.8`).
