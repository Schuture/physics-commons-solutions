# PC-007011: Valid Scale Cuts for Comparing Field-Level and Correlator-Based Galaxy Inference ($f_{\rm NL}^{\rm loc}$ and $f_{\rm NL}^{\rm eq}$)

## Verdict: `partial`

Full TreePM N-body halo/galaxy catalogs with local and equilateral primordial non-Gaussianity (e.g., Quijote-PNG, AbacusPNG) are gated behind Globus authentication (`Quijote_simulation2` / `Quijote_simulations`), with no direct HTTPS mirrors found on Zenodo or HuggingFace; following access-control rules, we do not bypass authentication and therefore **do not claim results for full TreePM N-body halos**. Instead, this work provides a rigorous partial solution combining:

1. **Exact theory and numerical verification of correlator-organized multi-cutoff field-level likelihoods (`hyb-FLP` and `SM-FLP`)**, extending Pietroni & Schmidt (2026, `arXiv:2604.25385v2`) with a globally positive-definite Hermitian matrix-exponential conditional covariance $C_{HH}(\delta_S) = W_2^{1/2}\exp[M(\delta_S)]W_2^{1/2}$ ($\mathrm{tr}\,M=0$), exact 3-mode verification ($N=3\times 10^5$), and an exact separable 3D FFT operator verified to machine precision (Hermiticity $1.9\times 10^{-16}$; $M_0$ and $\partial_{f_{\rm NL}}M$ ratios $1.000000000000000$ / $1.000000000000002$ local, $1.000000000000047$ equilateral) evaluated with full-reorthogonalized Lanczos + symmetric Gauss–Legendre Duhamel quadrature.
2. **Controlled 3D cosmological `FastPM` dark-matter + Lagrangian biased-tracer mock suites** ($L = 1000\,h^{-1}\mathrm{Mpc}$, $z = 0.5$, $\bar{n} = 3\times 10^{-4}\,(h/\mathrm{Mpc})^3$, Quijote fiducial $\Lambda$CDM, both local and equilateral PNG) comparing $P(k_P)$, matched $P(k)+B(k)$, asymmetric $P(k_P)+B(k_B)$, composite-operator extensions $P+B+\mathrm{OC}$ / $P+B+\mathrm{OC}_2$, exact 3D Yoshida IR-preconditioned HMC checks (`N_g = 32^3`), and correlator-organized $(L,H,H)$ likelihood increments (`N_g = 48^3`) under **identical** 2nd-order Lagrangian EFT bias model, priors, and Gaussian noise model.

*(Scope statement: every empirical mock result below applies strictly to 3D `FastPM` dark-matter + controlled cubic-bias + Poisson-count mocks, NOT to full TreePM N-body halo catalogs or redshift-space HOD galaxies.)*

---

## 1. Executive Summary

Using the problem's bias-validity criterion $|\Delta f_{\rm NL}| / \sigma(f_{\rm NL}) \le 0.25$ at fixed volume $V = 1\,(h^{-1}\mathrm{Gpc})^3$, $z=0.5$, $\bar{n}=3\times 10^{-4}\,(h/\mathrm{Mpc})^3$, 2nd-order Lagrangian EFT bias $\{b_{1L}, b_{2L}, b_{K^2,L}, b_{\nabla^2\delta}, \ln P_\epsilon\}$ (fiducial $b_{1L}=1.0, b_{2L}=0.5, b_{K^2,L}=-0.3, b_{\nabla^2\delta}=0$, unmodeled cubic bias $b_{3L}=0.8, b_{\delta K^2,L}=-0.5$), and Andrews et al. (2026, `arXiv:2603.20855v1`) priors ($f_{\rm NL}^{\rm loc}\sim\mathcal{N}(0,100^2)$, $f_{\rm NL}^{\rm eq}\sim\mathcal{N}(0,1000^2)$, $b_{2L},b_{K^2,L}\sim\mathcal{N}(b_{\rm fid},3^2)$, $b_{\nabla^2\delta}\sim\mathcal{N}(0,5^2)$, flat $b_{1L},\ln P_\epsilon$), our main quantitative findings are:

- **Matched vs asymmetric $P(k_P)+B(k_B)$ scale cuts (`N_g=64^3, N_{\rm PM}=96^3`, 10 steps, `n_cov=640`, 32 paired boxes, 4 Poisson draws/box):**
  - **Local PNG (`gb3_poiss`):** $P$-only remains unbiased through $k_P \le 0.1876\,h/\mathrm{Mpc}$ (bin label `0.20`, $\sigma=64.6$, $\Delta/\sigma=+0.145$). Matched $P(k)+B(k)$ breaks at $k=0.10$ ($\Delta/\sigma=-0.328\pm0.056$), capping at $k=0.08$ ($\sigma=69.4$, $\Delta/\sigma=-0.090\pm0.057$). Asymmetric $P(0.20)+B(0.10)$ stays valid ($\Delta/\sigma=-0.197\pm0.066$) with $\sigma=59.2$ (**$1.173\times$** tighter than matched $P+B$; $P(0.18)+B(0.08)$ gives $\sigma=62.7$, $\Delta/\sigma=+0.043$). Under Gaussian noise (`gb3`), matched $k=0.12$ ($\sigma=57.6$, $-0.215\pm0.010$) vs asymmetric `0.14_0.12` ($\sigma=57.5$, $-0.215\pm0.010$) gives ratio **$1.001\times$**.
  - **Equilateral PNG (`gb3_poiss`):** $P$-only stays unbiased through `0.20` ($\sigma=961.2$, $\Delta/\sigma=-0.020$). Matched $P+B$ breaks at $k=0.12$ ($+0.287\pm0.073$), capping at $k=0.10$ ($\sigma=700.8$, $+0.080\pm0.056$). Asymmetric $P(0.20)+B(0.12)$ stays valid ($+0.239\pm0.085$) with $\sigma=629.5$ (**$1.113\times$** tighter). Under Gaussian noise (`gb3`), matched $k=0.14$ ($\sigma=620.4$, $+0.012\pm0.007$) vs asymmetric `0.20_0.16` ($\sigma=584.5$, $+0.221\pm0.012$) gives ratio **$1.061\times$**.
- **Non-Gaussian shot-noise density scaling ($\bar{n} = 10^{-4} \to 3\times 10^{-4} \to 10^{-3}\,(h/\mathrm{Mpc})^3$, `N_pm=64^3`, $\Delta k_B=0.03$):** Unmodeled Poisson bispectrum $B_\epsilon = 1/\bar{n}^2$ drives $k=0.18$ matched $P+B$ bias from $-3.78\sigma \to -1.73\sigma \to -0.86\sigma$ (local) and $+3.21\sigma \to +1.95\sigma \to +1.37\sigma$ (equilateral), directly confirming the non-Gaussian noise warning of Akitsu et al. (2025, `arXiv:2509.09673v2`, Sec. VII) for PNG.
- **Composite-operator trispectrum proxy ($\mathrm{OC}_2 = P_{\delta_R^2,\delta_R^2}$):** Adding $\mathrm{OC}_2$ tightens equilateral $\sigma$ by $11.8\%$ (`0.14_0.14`: $620.4\to 547.1$) to $17.1\%$ (`0.18_0.18`: $540.2\to 447.7$), **but** inflates cubic-bias `gb3` mismatch from $+0.012\sigma \to +1.165\sigma$ (`0.14`) and $+0.595\sigma \to +2.747\sigma$ (`0.18`). We also prove/observe an exact algebraic redundancy: $\mathrm{OC}_1 = P_{\delta_R,\delta_R^2}$ is a linear combination of the $B$ bins when $k_B = k_{\rm OC} = 0.14$, producing correlation-matrix eigenvalue $-7.2\times 10^{-16}$.
- **Can a correlator-organized field-level likelihood recover discarded information?**
  1. **Analytically and in exact 3-mode tests (`verify_theory.py`):** YES. Factoring $\mathcal{L}_{\rm FLP} = \mathcal{L}_{\rm FLI}(k_F)\,\mathcal{L}_g(k_F<k\le k_P \mid \delta_S)$ using the globally positive-definite matrix-exponential covariance $C_{HH}(\delta_S)=W_2^{1/2}\exp[M(\delta_S)]W_2^{1/2}$ ($\mathrm{tr}\,M=0$) retains all $(L,H,H)$ triangles with $k_L \le k_S \le k_F$ while discarding $(H,H,H)$ triangles and $W_4^{HHHH}$. At moderate coupling ($b_2=0.4, c^2=0.35$), naive $O(M^2)$ quadratic expansion suffers a $45\sigma$ score bias ($b/s=-0.0819$), whereas `SM-FLP (expm PD)` cuts bias $27\times$ ($b/s=-0.0030$), stays $3.83\times$ tighter than `hyb-FLP` ($\sigma_G=2.84$ vs $10.88$; exact FLI $2.65$), and remains unbiased under skewed high-$k$ noise ($\mathrm{skew}=1.5$).
  2. **In 3D cosmology (`N_g=48^3`):** We discover two fundamental real-world obstructions for naive truncated Edgeworth or raw `exp(M)` FLPs:
     - **100% Edgeworth negativity (`edgeworth_neg_frac = 20/20`):** Even at $k_S = 0.06\,h/\mathrm{Mpc}$, the realized 3D operator $M(\delta_S)$ has Ritz eigenvalues spanning $[-1.47, +2.99]$ (`[-1.51, +3.40]` at `0.08`, `[-1.47, +3.37]` at `0.10`), so $I+M$ is **never** positive definite on any box in our ensemble. Full-reorthogonalized Lanczos ($m=10$, residual $\le 7.1\times 10^{-6}$) evaluates $\exp(-M)z$ globally without divergence.
     - **Nonzero `O(M^2)` 2LPT score mean & `dP_g(k_L)/df_NL` double-counting:** Because 3D 2LPT conditional covariance differs from $\exp(M_{\rm tree})$ at $O(M^2)$, raw `exp(-M)` yields a nonzero model expectation $\mu_{\rm SM,0} = -0.318\pm0.007$ (`0.06`), $-0.119$ (`0.08`), $+0.442$ (`0.10`) local (and $-0.099$ at `kS=0.04`), requiring explicit Godambe score-calibration (`s_cal = s - E_model[s]`) and holding $P_g$ fixed inside the conditional increment to avoid cancelling the $(L,H,H)$ response against $\partial_{f_{\rm NL}}P_g(k_L)$. In clean fixed-$P_g$ tests (`N_g=48^3, k_P=0.14`), `H_om` and `H_sm` are strictly positive everywhere: at `(k_F,k_S)=(0.06,0.04)` local, `P+wSM` reduces raw self-bias $14\times$ ($\mu_{\rm SM}=-0.099$ vs $\mu_{\rm OM}=+1.409$), cuts modulation variance $3.1\times$ ($J_{00}=3.07\times 10^{-3}$ vs $9.42\times 10^{-3}$), and is statistically indistinguishable from `P_full` ($\sigma_G=55.5$ vs $55.8$, $0.5\%$ difference at `n_cov=14, n_resp=2, n_mock=6`, vs `wOM` $65.0$ where `J_00=8.664e-3` reflects `hf6` and positive `Cov(S_P, S_om)`; note `O(M)` has $3.95\times$ larger raw local SNR $H_{00}^2/J_{00}=9.20\times 10^{-4}$ vs $2.33\times 10^{-4}$, equilateral $0.92\times$), while exposing Poisson bias ($-0.418$ vs $-0.147$). On equilateral, `P+wOM` improves `P_full` at `k_F=0.06` ($977.4\to 956.7\text{--}958.1$, all mocks $|\Delta/\sigma|\le 0.15$) before Poisson breaks at `k_F=0.08` ($+0.663$).
- **Exact 3D HMC & Laplace log-det pitfall (`N_g=32^3, k_F=0.095`):** Using a 4th-order symmetric Yoshida integrator with analytical IR-bulk-flow preconditioning (`eps=0.20, n_leap=3, n_burn=45, n_prod=65`, `acc=1.00`, `rho1=0.39`, `ESS=28.6`, 2 boxes), raw `MAP` local score is $+1.7086$ (true $f_{\rm NL}=0$); adding analytic linear Wiener log-det ($-1.4639$) leaves $+0.2447$ ($\gg \sqrt{F_{\rm lin}}=0.0233$!) vs converged 3D HMC $+0.0362\pm 0.0393$ (`burn_end=+0.0251`, consistent with $0$; equilateral: $+0.0290$ vs $+0.0042\pm 0.0011$, `rho1=0.59, ESS=16.7`).

---

## 2. Literature Audit and Novelty Check

All 7 sources listed in the problem entry plus 6 newer 2025–2026 papers were downloaded from `arxiv.org/html/` or `/abs/` and read locally (saved in `.tmp/PC-007011/papers/`). No paper up to December 2026 compares field-level vs $P+B$ inference at bias-validated asymmetric scale cuts for **both** local and equilateral $f_{\rm NL}$, nor tests correlator-organized multi-cutoff field-level likelihoods on mismatched PNG mocks.

| arXiv ID (version, date) | Authors & Title | Locator read | Relevance / gap |
|---|---|---|---|
| `2603.22415v2` (02 Apr 2026) | E. Chen, D. Green, V. S. H. Lee — *Primordial Non-Gaussianity and the Field-Level Cramér-Rao Bound* | Sec. 3, Sec. 5 | Field-level CR bound; BOSS/DESI/MegaMapper forecasts at fixed $k_{\max}^P=0.22, k_{\max}^B=0.11$; no valid-scale-cut FLI vs $P+B$ ratio. |
| `2405.02252v2` (15 Jul 2026) | Beyond-2pt Collaboration — *A Parameter-Masked Mock Data Challenge...* | Sec. V.2, V.3, VI.3 | Real-space HOD $\sigma_8$ (no $f_{\rm NL}$); EFT FBI ($k_{\max}=0.1$) vs $P+B$ ($k^P\le 0.3, k^B\le 0.15$) plus post-unmasking `P+B restricted` / `FBI extended`. |
| `2410.18039v2` (09 Feb 2025) | J. M. Sullivan et al. — *Local Primordial Non-Gaussian Bias at the Field Level* | Sec. 3–4 | Field-level $b_\phi, b_{\delta\phi}$ at fixed phases; warns freeing $b_\phi$ degrades $f_{\rm NL}^{\rm loc}$ by $2\text{--}3\times$ (reproduced in our Sec. 5.3: $2.48\times$). |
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

**Search log (all executed queries):**
- Web search: `"field-level" "bispectrum" "scale cuts" "f_NL" primordial non-Gaussianity 2025 2026 arXiv`; `"field-level likelihood" correlators "2604.25385" OR "2609.16719" OR "2603.20855"`; `Quijote-PNG OR Quijote primordial non-Gaussianity public download halo catalog globus OR flatiron OR huggingface`; `site:arxiv.org "field-level" "power spectrum and bispectrum" "scale cut" 2025 OR 2026`.
- INSPIRE-HEP API (`inspirehep.net/api/literature`; `export.arxiv.org` returned HTTP 429): `field-level and "primordial non-Gaussianity" and d 2026`; `"Quijote" and "field-level" and "non-Gaussianity" and d 2025->2026`; `"field-level" and "bispectrum" and d 2025->2026`; author searches (`Stadler`, `Fabian Schmidt`, `Pietroni`, `Simonovic`, `Akitsu`) + `"field-level" and d 2025->2026`; `"scale cuts" and "field-level" and d 2024->2026`; `"correlator" and "field-level" and "likelihood" and d 2026`; `"2604.25385" or "2609.16719" or "2603.20855"`; `"non-Gaussianity" and "field-level" and "equilateral" and d 2025->2026`.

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

   **Important subtlety discovered in 3D:** If the true data satisfy $E[zz^\dagger\mid\delta_S]=\exp(M)$, the raw score satisfies $E[\partial_\theta(-\frac12 z^\dagger e^{-M}z)]=0$ identically. When $C_{\rm true}(H\mid S)$ differs from $\exp(M_{\rm tree})$ at $O(M^2)$ (which occurs in 3D 2LPT whenever $\|M\|_2 \gtrsim 1$), the raw score acquires a nonzero mean $\mu_{\rm SM}=E_{\rm model}[s_{\rm SM}]$ and must be used in score-calibrated Godambe M-estimation form:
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

## 4. 3D Simulation Pipeline, Unit Validation, and Convergence

- **Cosmology & ICs (`sim_fastpm.py`):** Eisenstein–Hu (1998) transfer function with BAO wiggles; Quijote fiducial $\Lambda$CDM ($\Omega_m=0.3175, \Omega_b=0.049, h=0.6711, n_s=0.9624, \sigma_8=0.834, A_\phi=1.3525\times 10^{-8}$, $D(0.5)=0.76823, f(0.5)=0.76290$). Local and equilateral (Scoccimarro et al. 2012 separable kernel) PNG ICs generated up to $k_{\rm ic}=0.195\,h/\mathrm{Mpc}$ (`N_g=64^3`), $0.145$ (`48^3`), $0.095$ (`32^3`).
- **Dynamics & Tracers (`sim_fastpm.py`, `field_model.py`):** $C^1$-smooth TSC `FastPM` ($N_p=N_m$, kick-drift-kick, $z_{\rm in}=29\to z_{\rm out}=0.5$). Four mock types on paired white-noise seeds (control variate variance reduction **$761.4\times$** local and **$2185.3\times$** equilateral at `0.14_0.14`!):
  - `null`: independent matched 2LPT + 2nd-order Lagrangian bias + Gaussian white noise ($P_\epsilon=1/\bar{n}=3333.3\,(h^{-1}\mathrm{Mpc})^3$).
  - `grav`: `FastPM` gravity + 2nd-order bias + matched Gaussian noise.
  - `gb3`: `FastPM` gravity + unmodeled cubic bias ($b_{3L}=0.8, b_{\delta K^2,L}=-0.5$) + matched Gaussian noise.
  - `gb3_poiss`: `FastPM` gravity + unmodeled cubic bias + discrete cell Poisson counts $\lambda(\mathbf{x})=\bar{n}\,\Delta V\max(1+\delta_g(\mathbf{x}),0)$ (averaged over 4 Poisson draws/box on `N_g=64^3`).
- **Unit validations:**
  - `ForwardModel2LPT` exact analytical adjoint directional-derivative error: $9.56\times 10^{-8}$ (local), $6.90\times 10^{-7}$ (equilateral); bias-marginalization optimality $3.64\times 10^{-8}$.
  - Linear injection recovery ($\delta f_{\rm NL}=+50$ local / $+200$ eq): relative error **`4.04e-13`** (local) and **`6.26e-11`** (equilateral) in `ablations_{local,equilateral}.json`.
  - `SqueezedModulatedLikelihood.apply_M`: Hermiticity `rel_err = 1.940e-16` (local), `1.993e-16` (equilateral); single-triangle exact ratio vs analytic tree-level 2LPT bispectrum: `M0 = 1.000000000000000`, `dM = 1.000000000000002` (local), `1.000000000000047` (equilateral). Note: an earlier `b_{1E}^3` vs `b_{1E}^2` bug in `Z_2` and `b_{\phi\delta}` was caught by this test (`ratio = 2.000000000000001`) and fixed before all production `SM-FLP` runs.
  - Full-reorthogonalized Lanczos ($m=14$) vs Gauss–Legendre Duhamel (`GL4`) vs central FD ($m=18$) at `N=48^3, kS=0.06`: Krylov residual $2.81\times 10^{-11}$, `f_NL` rel. err. $6.33\times 10^{-9}$, `b1L` $2.26\times 10^{-4}$, `b2L` $7.56\times 10^{-5}$. `GL2` ($m=10$) matches `GL4` ($m=12$) to $\le 10^{-4}$ relative error across all 6 parameters.
- **Exact bin centers (`pb_arrays_local.npz`, `N_g=64^3, k_{\rm ic}=0.195`):**
  - `k_P_c` (16 bins): `[0.0089, 0.0170, 0.0259, 0.0366, 0.0495, 0.0647, 0.0817, 0.0979, 0.1127, 0.1278, 0.1429, 0.1578, 0.1727, 0.1876, 0.2024, 0.2173]`. Thus label `kP=0.18` includes up to center `0.1727` (edge `0.180`), and label **`0.20`** includes up to center **`0.1876`** (edge `0.195`; higher bins empty since `k_ic=0.195`).
  - `k_B_c` (9 shells, 115 triangles): `[0.0155, 0.0320, 0.0515, 0.0713, 0.0908, 0.1105, 0.1304, 0.1504, 0.1703]`.
  - `k_OC_c` (6 bins, $k_{\rm OC}=0.14$): `[0.0185, 0.0400, 0.0641, 0.0887, 0.1105, 0.1304]`.

### 4.1 `FastPM` Grid and Timestep Convergence (`fastpm_convergence.json`, 4 seeds, vs `PM128_s10`)

$k$-bin centers: `[0.0297, 0.0643, 0.0908, 0.1105, 0.1304, 0.1504, 0.1703, 0.1903]`. Tracked triangles: squeezed `(0.023, 0.122, 0.122)`, equil-mid `(0.083, 0.083, 0.083)`, equil-high `(0.162, 0.162, 0.162)`.

| Config (`s/box`) | $P/P_{128}$ (8 bins) | $r(k)$ vs `PM128` | $B/B_{128}$ (3 tris) |
|---|---|---|---|
| `PM64_s10` ($2.32$) | `0.9824, 0.9279, 0.8699, 0.8262, 0.7920, 0.7747, 0.7949, 0.8787` | `1.0000, 0.9997, 0.9987, 0.9957, 0.9893, 0.9755, 0.9508, 0.9246` | `0.8681, 0.8257, 0.6020` |
| **`PM96_s10` ($4.99$, prod.)** | `0.9968, 0.9859, 0.9721, 0.9583, 0.9444, 0.9307, 0.9202, 0.9218` | `1.0000, 1.0000, 0.9999, 0.9998, 0.9993, 0.9982, 0.9963, 0.9922` | `0.9598, 0.9585, 0.8665` |
| `PM96_s20` ($9.64$) | `0.9968, 0.9860, 0.9723, 0.9585, 0.9444, 0.9307, 0.9203, 0.9229` | `1.0000, 1.0000, 0.9999, 0.9997, 0.9993, 0.9982, 0.9962, 0.9921` | `0.9669, 0.9714, 0.8792` |

**Honest convergence note:** Timestep integration is converged to $10^{-4}$ (`PM96_s10` vs `PM96_s20`). Although `sim_fastpm.py:535` deconvolves $W_{\rm TSC}^2$ (`np.where(W2 > 0.05, taper / W2, 0.0)`), the finite $N_m=N_p$ force mesh (no sub-grid force mesh / aliasing suppression) leaves a $2.8\text{--}8.0\%$ softening deficit in $P(k)$ at $k=0.09\text{--}0.17$ relative to `PM128` (while phase cross-correlation remains $r\ge 0.9963$ up to $k=0.17$). This contributes modestly to the `grav` bias at high $k$ (and more strongly at `k=0.095` in `N_pm=64^3` tests).

### 4.2 Covariance Sample-Size (`n_cov`) and Triangle-Binning Convergence

From `ablations_{local,equilateral}.json` (Hartlap-corrected $\sigma(f_{\rm NL})$ vs raw) and `bonus_ablations.json` ($\Delta k_B = 0.020$ vs $0.030$):

| Shape & $(k_P, k_B)$ | `n_cov=240` (H / raw) | `360` | `480` | `640` (prod.) |
|---|---:|---:|---:|---:|
| Local `(0.10, 0.10)` | `58.6 / 55.4` | `60.6 / 58.6` | `61.5 / 59.9` | `62.1 / 61.0` |
| Local `(0.14, 0.14)` | `49.7 / 43.2` | `51.5 / 47.3` | `52.5 / 49.4` | `53.0 / 50.7` |
| Local `(0.18, 0.18)` | `45.0 / 32.4` | `47.2 / 39.4` | `47.4 / 41.8` | `47.4 / 43.3` |
| Equil `(0.10, 0.10)` | `695.7 / 667.2` | `704.6 / 686.4` | `705.7 / 692.3` | `700.8 / 690.8` |
| Equil `(0.14, 0.14)` | `607.0 / 547.8` | `622.2 / 584.8` | `628.6 / 602.0` | `620.4 / 600.5` |
| Equil `(0.18, 0.18)` | `526.7 / 394.6` | `552.0 / 473.0` | `541.6 / 485.7` | `540.2 / 500.1` |

Triangle-bin width convergence ($\sigma_{0.030}/\sigma_{0.020}$ at $k=0.10, 0.12, 0.14, 0.16, 0.18$): local `0.995, 1.018, 0.999, 1.072, 0.987` (converged $\sim 1\text{--}2\%$); equilateral `1.094, 1.071, 1.029, 1.082, 1.035` (finer $\Delta k_B=0.020$ captures equilateral shape dependence $3\text{--}9\%$ better).

---

## 5. Production $P(k_P)$ vs $P(k_P)+B(k_B)$ Scale-Cut Results (`N_g=64^3, N_{\rm PM}=96^3`)

### 5.1 Full Matched vs Asymmetric Tables (`pb_results_{local,equilateral}.json`)

Entries show $\sigma(f_{\rm NL})$ and $(\Delta f_{\rm NL}/\sigma) \pm \mathrm{SE}$ (paired control-variate SE for `grav`, `gb3`, `gb3_poiss`; unpaired cosmic-variance SE for `null`, where the local draws reflect a single $\sim 1.7\sigma$ realization fluctuation across correlated cuts).

**Local $f_{\rm NL}$** (label `0.20` = $k_P \le 0.1876$):

| $k_{\max}$ | `null` $P+B$ | `grav` $P+B$ | `gb3` $P$ | `gb3` $P+B$ | `gb3` $P(0.20)+B$ | `gb3_poiss` $P$ | `gb3_poiss` $P+B$ | `gb3_poiss` $P(0.20)+B$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `0.06` | `73.9 (-0.089±0.094)` | `73.9 (-0.009±0.000)` | `76.3 (-0.001±0.003)` | `73.9 (-0.009±0.003)` | `64.1 (-0.122±0.004)` | `76.3 (+0.069±0.037)` | `73.9 (+0.050±0.043)` | `64.1 (+0.110±0.073)` |
| `0.08` | `69.4 (-0.252±0.110)` | `69.4 (-0.021±0.001)` | `75.5 (-0.001±0.003)` | `69.4 (-0.039±0.004)` | `62.4 (-0.167±0.005)` | `75.5 (+0.080±0.037)` | **`69.4 (-0.090±0.057)`** | `62.4 (+0.057±0.071)` |
| `0.10` | `62.1 (-0.226±0.128)` | `62.1 (-0.058±0.002)` | `70.8 (-0.013±0.003)` | `62.1 (-0.132±0.006)` | `59.2 (-0.262±0.007)` | `70.8 (+0.105±0.044)` | `62.1 (-0.328±0.056)` | **`59.2 (-0.197±0.066)`** |
| `0.12` | `57.6 (-0.230±0.157)` | `57.6 (-0.089±0.003)` | `68.5 (-0.026±0.004)` | **`57.6 (-0.215±0.010)`** | `55.8 (-0.357±0.010)` | `68.5 (+0.146±0.064)` | `57.6 (-0.626±0.076)` | `55.8 (-0.515±0.084)` |
| `0.14` | `53.0 (-0.270±0.160)` | `53.0 (-0.157±0.006)` | `67.9 (-0.033±0.004)` | `53.0 (-0.419±0.015)` | `51.6 (-0.557±0.015)` | `67.9 (+0.113±0.068)` | `53.0 (-1.253±0.090)` | `51.6 (-1.113±0.097)` |
| `0.16` | `49.4 (-0.255±0.153)` | **`49.4 (-0.244±0.010)`** | `65.4 (-0.093±0.004)` | `49.4 (-0.580±0.022)` | `48.7 (-0.677±0.022)` | `65.4 (+0.122±0.072)` | `49.4 (-1.557±0.095)` | `48.7 (-1.341±0.102)` |
| `0.18` | `47.4 (-0.279±0.166)` | `47.4 (-0.352±0.012)` | `64.6 (-0.113±0.004)` | `47.4 (-0.724±0.026)` | `46.7 (-0.793±0.026)` | `64.6 (+0.143±0.067)` | `47.4 (-2.283±0.091)` | `46.7 (-1.954±0.098)` |

`P_only` at label `0.20`: `gb3` `64.6 (-0.114)`, `gb3_poiss` `64.6 (+0.145)`. Best valid $|\Delta/\sigma|\le 0.25$ cuts (`best_cuts`): `grav` matched `0.16` (`49.4`) vs asym `0.16_0.16` (`49.4`, ratio `1.000`); `gb3` matched `0.12` (`57.6`) vs asym `0.14_0.12` (`57.5`, ratio `1.001`); `gb3_poiss` matched `0.08` (`69.4`) vs asym `0.20_0.10` (`59.2`, ratio **`1.173`**). At $|\Delta/\sigma|\le 0.50$: `gb3` `0.14` (`53.0`) vs `0.18_0.14` (`52.3`, `1.014`); `gb3_poiss` `0.10` (`62.1`) vs `0.20_0.10` (`59.2`, `1.050`).

**Equilateral $f_{\rm NL}$** (label `0.20` = $k_P \le 0.1876$):

| $k_{\max}$ | `null` $P+B$ | `grav` $P+B$ | `gb3` $P$ | `gb3` $P+B$ | `gb3` $P(0.20)+B$ | `gb3_poiss` $P$ | `gb3_poiss` $P+B$ | `gb3_poiss` $P(0.20)+B$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `0.06` | `862.9 (+0.076±0.076)` | `862.9 (-0.006±0.000)` | `995.5 (+0.000±0.000)` | `862.9 (-0.008±0.002)` | `807.7 (+0.097±0.003)` | `995.5 (-0.001±0.005)` | `862.9 (+0.022±0.036)` | `807.7 (+0.011±0.052)` |
| `0.08` | `785.8 (+0.094±0.086)` | `785.8 (-0.020±0.001)` | `995.5 (+0.000±0.000)` | `785.8 (-0.042±0.003)` | `734.4 (+0.037±0.004)` | `995.5 (-0.002±0.005)` | `785.8 (+0.007±0.041)` | `734.4 (-0.072±0.069)` |
| `0.10` | `700.8 (+0.136±0.126)` | `700.8 (-0.043±0.002)` | `990.6 (+0.004±0.001)` | `700.8 (-0.106±0.005)` | `660.6 (-0.095±0.006)` | `990.6 (-0.016±0.010)` | **`700.8 (+0.080±0.056)`** | `660.6 (-0.040±0.087)` |
| `0.12` | `644.2 (+0.146±0.156)` | `644.2 (-0.031±0.002)` | `986.9 (+0.009±0.001)` | `644.2 (-0.093±0.006)` | `629.5 (-0.111±0.007)` | `986.9 (-0.031±0.017)` | `644.2 (+0.287±0.073)` | **`629.5 (+0.239±0.085)`** |
| `0.14` | `620.4 (+0.188±0.157)` | `620.4 (+0.004±0.003)` | `984.0 (+0.013±0.001)` | **`620.4 (+0.012±0.007)`** | `608.4 (-0.027±0.008)` | `984.0 (-0.013±0.019)` | `620.4 (+0.734±0.088)` | `608.4 (+0.610±0.098)` |
| `0.16` | `589.3 (+0.092±0.182)` | **`589.3 (+0.159±0.007)`** | `966.5 (+0.054±0.002)` | `589.3 (+0.270±0.012)` | **`584.5 (+0.221±0.012)`** | `966.5 (-0.022±0.028)` | `589.3 (+1.325±0.090)` | `584.5 (+1.236±0.091)` |
| `0.18` | `540.2 (+0.040±0.197)` | `540.2 (+0.435±0.010)` | `964.7 (+0.063±0.002)` | `540.2 (+0.595±0.018)` | `539.6 (+0.564±0.018)` | `964.7 (-0.031±0.025)` | `540.2 (+2.751±0.100)` | `539.6 (+2.848±0.102)` |

`P_only` at label `0.20`: `gb3` `961.2 (+0.055)`, `gb3_poiss` `961.2 (-0.020)`. Best valid $|\Delta/\sigma|\le 0.25$ cuts: `grav` matched `0.16` (`589.3`) vs asym `0.20_0.16` (`584.5`, `1.008`); `gb3` matched `0.14` (`620.4`) vs asym `0.20_0.16` (`584.5`, **`1.061`**); `gb3_poiss` matched `0.10` (`700.8`) vs asym `0.20_0.12` (`629.5`, **`1.113`**).

### 5.2 Covariance, Composite-Operator, and Marginalization Ablations (`ablations_{local,equilateral}.json`)

Correlation-matrix whitening plus `pinv(rcond=1e-10)` fixes the exact algebraic redundancy of $\mathrm{OC}_1$ inside $B$ at $k_B=k_{\rm OC}=0.14$ (where $R$ has minimum eigenvalue $-7.24\times 10^{-16}$). Note: use `ablations_*.json` rather than un-whitened `PBOT` in `pb_results_*.json`.

| Shape $(k_P, k_B)$ | `P` | `PB_full` (`gb3 b/s`) | `no_cross` | `gauss` | `PB+OC` (`b/s`) | `PB+OC2` (`b/s`) | `flat f_NL` | `fix Peps` | `fix b2,K2` | `unmarg` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Local `(0.10,0.10)` | `70.8` | `62.1 (-0.132)` | `55.9` | `43.0` | `55.9 (+0.146)` | `60.1 (+0.014)` | `79.3` | `60.6` | `60.3` | `32.9` |
| Local `(0.14,0.14)` | `67.9` | `53.0 (-0.419)` | `48.8` | `28.0` | `52.3 (-0.103)` | `52.4 (-0.127)` | `62.6` | `53.0` | `50.8` | `28.6` |
| Local `(0.18,0.18)` | `64.6` | `47.4 (-0.724)` | `44.5` | `19.7` | `47.1 (-0.426)` | `47.2 (-0.463)` | `53.8` | `47.3` | `45.0` | `24.3` |
| Local `(0.18,0.10)` | `64.6` | `59.7 (-0.195)` | `52.4` | `41.3` | `54.8 (+0.157)` | `58.3 (-0.099)` | `74.5` | `58.5` | `57.8` | `25.1` |
| Local `(0.18,0.12)` | `64.6` | `56.5 (-0.268)` | `49.8` | `33.5` | `53.3 (-0.008)` | `55.3 (+0.084)` | `68.4` | `55.4` | `54.8` | `25.0` |
| Equil `(0.10,0.10)` | `990.6` | `700.8 (-0.106)` | `701.1` | `677.3` | `647.3 (+0.510)` | `674.1 (+0.451)` | `982.4` | `677.8` | `372.3` | `253.6` |
| Equil `(0.14,0.14)` | `984.0` | `620.4 (+0.012)` | `623.5` | `610.3` | `547.4 (+1.177)` | `547.1 (+1.165)` | `791.0` | `569.2` | `314.6` | `188.4` |
| Equil `(0.18,0.18)` | `964.7` | `540.2 (+0.595)` | `558.1` | `524.1` | `448.9 (+2.716)` | `447.7 (+2.747)` | `641.9` | `498.5` | `243.9` | `153.3` |
| Equil `(0.18,0.10)` | `964.7` | `662.8 (-0.054)` | `692.6` | `670.0` | `585.7 (+1.005)` | `616.1 (+0.868)` | `885.0` | `651.7` | `349.2` | `168.6` |
| Equil `(0.18,0.12)` | `964.7` | `633.6 (-0.043)` | `647.8` | `635.0` | `559.5 (+1.150)` | `560.3 (+1.166)` | `818.9` | `590.7` | `326.0` | `164.2` |

Key physics: (i) omitting $\Sigma_{PB}$ and non-Gaussian $PP/BB$ underestimates local $\sigma$ by $41\%$ (`0.18,0.12`: $33.5$ vs $56.5$) and $58\%$ (`0.18,0.18`: $19.7$ vs $47.4$!), whereas on equilateral `(0.18,0.10)` $\Sigma_{PB}$ *tightens* $\sigma$ by $4.5\%$ ($692.6\to 662.8$); (ii) marginalizing $b_{2L},b_{K^2,L}$ dominates equilateral ($314.6\to 620.4$, $1.97\times$); (iii) higher-order $\mathrm{OC}_2$ tightens equilateral $11.8\text{--}17.1\%$ while inflating cubic-bias mismatch $4.6\text{--}94\times$!

### 5.3 Number-Density, $b_\phi$-Prior, and $b_\psi$ Ablations (`bonus_ablations.json`, `N_pm=64^3, dkB=0.03`)

- **Number density $\bar{n}$ (`gb3_poiss`, matched $P+B$):**
  - Local `k=0.06/0.09/0.12/0.15/0.18`: $\bar{n}=10^{-4}$: `78.3(-0.02)/70.9(-0.45)/62.5(-1.21)/59.0(-2.67)/57.9(-3.78)`; $\bar{n}=3\times 10^{-4}$: `74.8(+0.02)/67.8(-0.10)/57.8(-0.29)/54.3(-1.02)/52.4(-1.73)`; $\bar{n}=10^{-3}$: `73.3(+0.06)/67.0(+0.04)/56.0(-0.02)/52.7(-0.43)/49.5(-0.86)`.
  - Equilateral: $\bar{n}=10^{-4}$: `949.8(+0.02)/817.7(-0.08)/755.9(-0.23)/705.1(+0.73)/663.1(+3.21)`; $\bar{n}=3\times 10^{-4}$: `935.5(+0.06)/756.5(+0.18)/684.6(+0.36)/627.2(+1.05)/555.1(+1.95)`; $\bar{n}=10^{-3}$: `928.5(+0.03)/733.8(+0.29)/652.1(+0.62)/594.1(+1.05)/502.3(+1.37)`.
  *(Note: at $\bar{n}=10^{-4}$, matching `2603.20855`, unmodeled Poisson $B_\epsilon=1/\bar{n}^2$ biases `0.09` local by $-0.45\sigma$ while asymmetric `P(0.195)+B(0.09)` stays at $\sigma=65.6, -0.06\sigma$.)*
- **$b_\phi$ prior @ $f_{\rm NL}^{\rm loc}=50$ ($b_\phi^{\rm fid}=2.286$, `0.14_0.14`, $f_{\rm NL}$ prior `100` / flat):** `fixed_univ` `47.9/54.6`, $\sigma(b_\phi)=0.5$: `48.3/55.1`, $1.0$: `49.3/56.7`, $2.0$: `52.8/62.2`, `flat_bphi`: `80.4/135.4` (**$2.48\times$** flat-prior loss; cf. `2410.18039`). At `0.18_0.10`: `54.8/65.5` $\to$ `90.4/211.9` ($3.24\times$); at `0.18_0.18`: `43.1/47.8` $\to$ `71.3/101.8` ($2.13\times$).
- **Equilateral $b_\psi=1.0$ (`2511.14677`):** `P+B` shifts `690->724` (`0.12`), `639->677` (`0.15`), `559->573` (`0.18`) due to slight anti-correlation with $b_{\nabla^2\delta}k^2\delta$ and the primordial equilateral bispectrum.

---

## 6. 3D Correlator-Organized `SM-FLP` and Exact HMC `FLI` Benchmarks

### 6.1 Apples-to-Apples `N_g=48^3` `P+B` Baseline (`n48_pb_matched_{local,equilateral}.json`, $N_{\rm PM}=96^3$)

| Shape | `kF=0.06` (`PB_eq` / `P(0.14)+B`) | `0.08` | `0.10` | `0.12` | `0.14` |
|---|---|---|---|---|---|
| Local (`gb3`, `poiss`) | `70.7 (-0.019, -0.033)` / `61.6 (-0.135, -0.096)` | `63.4 (-0.065, -0.310)` / `58.5 (-0.156, -0.299)` | `56.5 (-0.166, -0.452)` / `56.2 (-0.211, -0.497)` | `51.9 (-0.343, -1.025)` | `46.5 (-0.879, -2.980)` |
| Equil (`gb3`, `poiss`) | `884.7 (-0.012, +0.060)` / `840.5 (+0.157, +0.260)` | `789.7 (-0.080, +0.010)` / `747.1 (+0.063, +0.113)` | `696.1 (-0.198, -0.072)` / `664.8 (-0.104, +0.004)` | `621.6 (-0.271, +0.085)` | `580.5 (-0.278, +0.839)` |

### 6.2 Edgeworth Positivity Breakdown & Score-Calibration Diagnosis (`sm_cal_{local,equilateral}_kSkF_N48.json`)

Evaluating the exact Lanczos-GL2 operator on 20 2LPT realizations at `N_g=48^3, kP_high=0.14`:
- **`kF=kS=0.06`:** Ritz spectrum `[-1.47, +2.99]`, `edgeworth_neg_frac = 20/20 (100%)`, Krylov residual $\le 7.1\times 10^{-6}$, raw `mu_SM_0 = -0.318±0.007` (local), `-0.039` (equilateral).
- **`kF=kS=0.08`:** Ritz spectrum `[-1.51, +3.40]`, `edgeworth_neg_frac = 20/20 (100%)`, raw `mu_SM_0 = -0.119` (local), `-0.021` (equilateral).
- **`kF=kS=0.10`:** Ritz spectrum `[-1.47, +3.37]`, `edgeworth_neg_frac = 20/20 (100%)`, raw `mu_SM_0 = +0.442` (local), `+0.041` (equilateral).

We also identified a subtle score-definition trap in `run_sm_cal_n48.py` (whose output files record this diagnostic explicitly and are **not** used for the headline recovery numbers): allowing $\partial_{f_{\rm NL}}P_g(k_L)$ to vary inside `u_L = delta_d / P_g` in the conditional increment partially cancels the positive $(L,H,H)$ bispectrum response (`pure dM = +1.18e-3` vs `with dPg = -7.04e-5` on single `N=32^3` boxes). Section 6.3 therefore holds $P_g$ fixed at $\theta_{\rm fid}$ inside the conditional increment while $L_g(k\le 0.14)$ carries the full $P_g(\theta)$ Fisher information.

### 6.3 Clean Pure-$(L,H,H)$ `O(M)` and Lanczos `SM-FLP` Recovery (`sm_pure_n48_*.json`)

Clean fixed-$P_g$ runs (`run_sm_quick_final.py`, `N_g=48^3, N_{\rm PM}=96^3, k_P=0.14`, `n_cov=24, n_resp=4, n_mock=8` for `O(M)`, and `n_cov=14, n_resp=2, n_mock=6, m_lanczos=8, GL2` for `SM_expm` at `kF=0.06, kS=0.04`). Note that the `6×6` Hartlap factor on `J` is `hf6 = 23/16 = 1.4375` (`13/6 = 2.167` for `SM_expm`), so marginalized `sig_G` conservatively reflects finite `n_cov` sampling noise alongside cross-covariance with $b_{2L}, b_{K^2,L}$.

| Shape & $(k_F, k_S)$ | Estimator | $H_{00}$ (inc) | $J_{00}$ (inc) | $\mu_0$ | $\alpha^*$ | $\sigma_G$ | `grav` $b/s$ | `gb3` $b/s$ | `gb3_poiss` $b/s$ |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Local `(0.06, 0.04)` | `P_full` | $1.955\times 10^{-3}$ | — | — | — | `55.8` | `-0.174±0.003` | `-0.170±0.005` | `-0.147±0.161` |
| Local `(0.06, 0.04)` | `P+wOM` | $+2.944\times 10^{-3}$ | $9.417\times 10^{-3}$ | $+1.409$ | `0.313` | `65.0` | `-0.105±0.016` | `-0.097±0.023` | `-0.204±0.188` |
| Local `(0.06, 0.04)` | **`P+wSM` (`neg=1/14`)** | $+8.461\times 10^{-4}$ | $3.069\times 10^{-3}$ | **$-0.099$** | `0.276` | **`55.5`** | `-0.212±0.015` | `-0.209±0.023` | `-0.418±0.299` |
| Local `(0.06, 0.06)` | `P+wOM` | $+3.790\times 10^{-3}$ | $1.359\times 10^{-2}$ | $+2.388$ | `0.279` | `59.8` | `-0.179±0.015` | `-0.189±0.024` | `-0.411±0.198` |
| Local `(0.08, 0.08)` | `P+wOM` | $+3.379\times 10^{-3}$ | $1.018\times 10^{-2}$ | $+2.257$ | `0.332` | `58.9` | `-0.352±0.013` | `-0.372±0.023` | `-0.956±0.246` |
| Local `(0.10, 0.10)` | `P+wOM` | $+2.195\times 10^{-3}$ | $4.302\times 10^{-3}$ | $+1.423$ | `0.510` | `71.7` | `-0.835±0.018` | `-0.841±0.017` | `-2.981±0.431` |
| Equil `(0.06, 0.04)` | `P_full` | $1.912\times 10^{-5}$ | — | — | — | `977.4` | `+0.100±0.003` | `+0.091±0.003` | `+0.095±0.037` |
| Equil `(0.06, 0.04)` | **`P+wOM`** | $+5.950\times 10^{-6}$ | $1.369\times 10^{-5}$ | $+0.052$ | `0.435` | **`958.1`** | `+0.007±0.007` | `-0.061±0.010` | `-0.117±0.142` |
| Equil `(0.06, 0.04)` | `P+wSM` (`neg=1/14`) | $+3.000\times 10^{-6}$ | $3.211\times 10^{-6}$ | **$-0.002$** | `0.934` | `1068.2` | `-0.040±0.014` | `-0.141±0.015` | `-0.200±0.275` |
| Equil `(0.06, 0.06)` | **`P+wOM`** | $+2.213\times 10^{-5}$ | $6.945\times 10^{-5}$ | $+0.160$ | `0.319` | **`956.7`** | `-0.078±0.008` | `-0.151±0.012` | `-0.081±0.165` |
| Equil `(0.08, 0.08)` | `P+wOM` | $+3.035\times 10^{-5}$ | $7.636\times 10^{-5}$ | $+0.202$ | `0.397` | `959.9` | `+0.131±0.009` | `+0.118±0.011` | `+0.663±0.207` |
| Equil `(0.10, 0.10)` | `P+wOM` | $+2.447\times 10^{-5}$ | $5.137\times 10^{-5}$ | $+0.152$ | `0.476` | `989.0` | `+0.454±0.019` | `+0.506±0.022` | `+2.109±0.253` |

*(Here $H_{00}$ for `P_full` is the Gaussian $P(0.14)$ Fisher diagonal; for `P+wOM`/`P+wSM`, $H_{00}$ and $J_{00}$ are the increment terms alone. Even at `k_S=0.04`, $1/14$ (`7.1%`) of realizations violate Edgeworth positivity $I+M\succ 0$. For raw single-parameter SNR$^2$ $H_{00}^2/J_{00}$ on local `(0.06,0.04)`, `O(M)` gives $9.20\times 10^{-4}$ vs `SM_expm` $2.33\times 10^{-4}$ ($3.95\times$; equilateral `0.92x`), while `SM_expm` cuts raw self-bias $14\times$ and `J_00` $3.1\times$. Note `H_sm` col 5 is held at 0 while `S_sm[:,5]` varies `ln P_eps`, and `P+wOM` `J_00=8.664e-3` vs `H_00=2.976e-3` reflects `hf6` plus positive `Cov(S_P, S_om)`; `P+wSM` (`55.5`) vs `P_full` (`55.8`) is statistically indistinguishable at `n_cov=14, n_resp=2, n_mock=6`.)*

### 6.4 Exact 3D HMC vs MAP+Wiener-det & `N_g=32^3` Matched `P+B` (`n32_pb_matched_*.json`, `hmc_map_vs_exact_n32.json`)

Apples-to-apples `N_g=32^3, N_{\rm PM}=64^3` `P` and `P+B` baselines:
- Local: `kF=0.06`: `P=75.3`, `P+B(14)=72.8` (`grav=-0.047, gb3=-0.052, poiss=+0.016`); `0.08`: `P=74.0`, `P+B(24)=69.7` (`-0.088, -0.105, -0.206`); `0.095`: `P=71.7`, `P+B(38)=65.1` (`-0.430, -0.461, -0.678`).
- Equilateral: `kF=0.06`: `P=999.7`, `P+B(14)=870.2` (`-0.035, -0.038, +0.060`); `0.08`: `P=997.2`, `P+B(24)=782.4` (`-0.140, -0.155, -0.095`); `0.095`: `P=993.1`, `P+B(38)=694.7` (`-0.331, -0.370, -0.576`).

Exact 3D Yoshida IR-preconditioned HMC check (`run_hmc_map_vs_exact.py` $\to$ `hmc_map_vs_exact_n32.json`, $N=32^3, k_F=0.095, L=1000, z=0.5, P_\epsilon=3333.3$, 2 boxes, `n_burn=45, n_prod=65, eps=0.20, n_leap=3`, `acc=1.00`):

| Shape | `d_wiener_logdet` | `MAP` | `MAP + Wiener det` | `burn_end` | `rho1 / ESS` | Exact 3D Yoshida HMC ($\pm$ box SE) |
|---|---:|---:|---:|---:|---:|---:|
| Local | `-1.4639` | `+1.7086` | `+0.2447` | `+0.0251` | `0.39 / 28.6` | **`+0.0362 ± 0.0393`** |
| Equilateral | `0.0000` | `+0.0290` | `+0.0290` | `+0.0109` | `0.59 / 16.7` | **`+0.0042 ± 0.0011`** |

*(Even with analytic linear Wiener log-det correction, local `MAP+Wiener = +0.2447` exceeds the single-box linear score SD $\sqrt{F_{\rm lin}} \approx 0.0233$ by $>10\times$, whereas the converged Yoshida HMC chain drops to `burn_end = +0.0251` and mean `+0.0362 ± 0.0393`, consistent with zero — confirming that production 3D FLI requires exact sampling rather than Laplace+Wiener-det approximations.)*

*(Note: on `N=32^3`, we also verified an analytical IR-bulk-flow-preconditioned 4th-order symmetric Yoshida HMC integrator: adding $\frac{1}{3}k^{-2}P_L(k)\langle|\nabla\delta|^2\rangle/P_\epsilon$ to the diagonal mass matrix reduces the fundamental-mode Hessian ratio from `3.80` to `~1.0` and cuts leapfrog energy error $\Delta H$ from `+6.6` (`eps=0.10` 2nd-order) to **`-0.0624`** (`eps=0.15, n_s=2` Yoshida, $T=0.30$).)*

---

## 7. Weakest Step and `still_open`

- **Weakest step:** Our mocks are 3D `FastPM` dark-matter particle-mesh fields ($N_{\rm PM}=96^3$, finite $N_m=N_p$ force mesh with $2.8\text{--}8.0\%$ $P(k)$ softening at $k=0.09\text{--}0.17$ vs `PM128`) weighted by Lagrangian EFT bias operators ($b_{3L}=0.8, b_{\delta K^2,L}=-0.5$) and cell Poisson counts — **not** full TreePM N-body halo/galaxy catalogs with halo exclusion, assembly bias, or redshift-space fingers-of-god. In addition, the full 3D exact HMC FLI sweep over `N_g=64^3` is computationally prohibitive on 1 CPU core in ~2 h, so full 3D HMC verification is restricted to `N_g=32^3` ($k_F \le 0.095\,h/\mathrm{Mpc}$, `n_boxes=2`), and the `SM-FLP` 3D test uses `N_g=48^3` ($k_P=0.14$) with `n_cov=24, n_resp=4, n_mock=8` for `O(M)` and `n_cov=14, n_resp=2, n_mock=6` (`hf6=2.167`) for `SM_expm`.
- **Still open:**
  1. Direct evaluation of the valid-scale-cut $\sigma(f_{\rm NL}^{\rm FLI})/\sigma(f_{\rm NL}^{P+B})$ ratio on public TreePM N-body halo catalogs (Quijote-PNG, AbacusPNG) in both real and redshift space, for both local and equilateral PNG (requires Globus access / multi-core GPU HMC/LEFTfield).
  2. Full 3D HMC-based `FLI(k_F)` + `SM-FLP(k_F, k_S, k_P)` joint posterior sampling at $k_P \ge 0.20\,h/\mathrm{Mpc}$ with $N_g \ge 64^3$ and explicit Poisson / sub-Poisson likelihood (removing the Gaussian-noise mismatch).
  3. Perturbative 1-loop/resummed modeling of $M(\delta_S)$ inside `SM-FLP` so that $\mu_{\rm SM}=E[s_{\rm SM}]$ vanishes naturally without score calibration at $k_S \gtrsim 0.04\,h/\mathrm{Mpc}$.

---

## 8. Reproduction Commands (1 CPU core, `<3.5 GB` RAM)

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 TMPDIR=$PWD/.tmp/PC-007011
cd submission/PC-007011
python3 verify_theory.py                               # ~5 s   -> verify_theory_results.json
python3 run_convergence.py                             # ~2.5 m -> fastpm_convergence.json
python3 run_pb_analysis.py --ng 64 --npm 96 --k-ic 0.195 --n-der 24 --n-cov 640 --n-mock 32   # ~17 m -> pb_{results,arrays}_{local,equilateral}.{json,npz}
python3 run_ablations.py                               # ~3 s   -> ablations_{local,equilateral}.json
python3 run_bonus_ablations.py                         # ~9.5 m -> bonus_ablations.json
python3 run_n32_matched_pb.py                          # ~2.5 m -> n32_pb_matched_{local,equilateral}.json
python3 run_n48_matched_pb.py                          # ~5.5 m -> n48_pb_matched_{local,equilateral}.json
python3 -u run_sm_quick_final.py                       # ~8 m   -> sm_pure_n48_{local,equilateral}.json
python3 -u run_hmc_map_vs_exact.py                     # ~2.5 m -> hmc_map_vs_exact_n32.json
python3 make_figures.py                                # ~5 s   -> figures/*.png
```

*(Verification scope note: fast scripts `verify_theory.py`, `run_ablations.py`, and `run_hmc_map_vs_exact.py` were independently rerun byte-identically by `@ver-png`; longer scripts `run_pb_analysis.py` (~17 m), `run_bonus_ablations.py` (~9.5 m), `run_sm_quick_final.py` (~8 m), `run_n48_matched_pb.py` (~5.5 m), `run_n32_matched_pb.py` (~2.5 m), and `run_convergence.py` (~2.5 m) were audited in code and JSON rather than re-run end-to-end.)*

Dependencies pinned in `requirements.txt` (`numpy==2.2.6`, `scipy==1.15.3`, `numba==0.61.2`, `matplotlib==3.10.8`).
