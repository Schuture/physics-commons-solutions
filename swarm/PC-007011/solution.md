# PC-007011: Valid Scale Cuts for Comparing Field-Level and Correlator-Based Galaxy Inference ($f_{\rm NL}^{\rm loc}$ and $f_{\rm NL}^{\rm eq}$)

## Verdict: `partial`

Full TreePM N-body halo/galaxy catalogs with local and equilateral primordial non-Gaussianity (e.g., Quijote-PNG, AbacusPNG) are gated behind Globus authentication (`Quijote_simulation2` / `Quijote_simulations`), with no direct HTTPS mirrors found on Zenodo or HuggingFace; following access-control rules, we do not bypass authentication and therefore **do not claim results for full TreePM N-body halos**. Instead, this work provides a rigorous partial solution combining:

1. **Exact theory and numerical verification of correlator-organized multi-cutoff field-level likelihoods (`hyb-FLP` and `SM-FLP`)**, extending Pietroni & Schmidt (2026, `arXiv:2604.25385v2`) with a globally positive-definite Hermitian matrix-exponential conditional covariance $C_{HH}(\delta_S) = W_2^{1/2}\exp[M(\delta_S)]W_2^{1/2}$ ($\mathrm{tr}\,M=0$), exact 3-mode verification ($N=3\times 10^5$), and an exact separable 3D FFT operator verified to machine precision (Hermiticity $1.9\times 10^{-16}$; $M_0$ and $\partial_{f_{\rm NL}}M$ ratios $1.000000000000000$ / $1.000000000000002$ local, $1.000000000000047$ equilateral) evaluated with full-reorthogonalized Lanczos + symmetric Gauss–Legendre Duhamel quadrature.
2. **Controlled 3D cosmological `FastPM` dark-matter + Lagrangian biased-tracer mock benchmarks** ($L = 1000\,h^{-1}\mathrm{Mpc}$, $z = 0.5$, $\bar{n} = 3\times 10^{-4}\,(h/\mathrm{Mpc})^3$, Quijote fiducial $\Lambda$CDM) comparing $P(k_P)$, matched $P(k)+B(k)$, asymmetric $P(k_P)+B(k_B)$, composite-operator extensions $P+B+\mathrm{OC}$ / $P+B+\mathrm{OC}_2$, exact 3D Yoshida IR-preconditioned HMC checks (`N_g = 32^3`), and correlator-organized $(L,H,H)$ likelihood increments (`N_g = 48^3`) under **identical** 2nd-order Lagrangian EFT bias model, nuisance priors, **flat $f_{\rm NL}$ prior**, and the **standard EFTofLSS / Poisson stochastic $P+B$ noise model** — explicitly including $P_\epsilon$ in $P(k)$ and the **two standard stochastic bispectrum terms** $A_{\rm shot,0}/\bar{n}^2$ and $B_{\rm shot}[P_g^{\rm det}(k_1)+P_g^{\rm det}(k_2)+P_g^{\rm det}(k_3)]/\bar{n}$ in $B(k_1,k_2,k_3)$ (with flat primary priors on $(A_{\rm shot,0}, B_{\rm shot})$, plus full informative Poisson-centered EFT prior sweeps, matched Poisson-covariance checks, void-clipping vs. pure-Poisson component separation, and an extended-$k$ test up to $k_P=0.285, k_B=0.24\,h/\mathrm{Mpc}$):
   - **Shared Gaussian-IC ($f_{\rm NL}=0$) baseline suites:** All $f_{\rm NL}=0$ bias-test mocks (`run_pb_analysis.py`, `n_mock=128`, `n_cov=1000`, `n_poiss=16`, as well as the extended-$k$ `N_g=96^3`, `N_g=48^3`, `N_g=32^3`, $\bar{n}$-scaling, `SM-FLP`, and `HMC` runs) are generated with **Gaussian initial conditions ($f_{\rm NL}=0$)**, so on all $f_{\rm NL}=0$ suites the local and equilateral analyses use **identical mock data and identical covariance realizations** and differ only in the forward-model $f_{\rm NL}$ response derivatives (and optional Gaussian prior).
   - **Distinct nonzero-$f_{\rm NL}$ PNG mock suites (`run_nonzero_fnl_pb.py`):** Dedicated 3D `FastPM(96^3)` suites with genuine **local PNG ($f_{\rm NL}^{\rm loc,true}=+50$, including $b_\phi, b_{\phi\delta}$, plus $-50$ sign check)** and genuine **equilateral PNG ($f_{\rm NL}^{\rm eq,true}=+500$, Scoccimarro+2012 separable kernel, plus $-500$ sign check)** (`n_mock=64`, `n_cov=640`, `n_poiss=16` each for $+50/+500$; `n_mock=16`, `n_cov=320` for $-50/-500$), directly validating signal recovery and bias-threshold compliance at nonzero $f_{\rm NL}$.

*(Scope statement: every empirical mock result below applies strictly to 3D `FastPM` dark-matter + controlled cubic-bias + Poisson-count mocks, NOT to full TreePM N-body halo catalogs or redshift-space HOD galaxies.)*

---

## 1. Executive Summary

Using the problem's bias-validity criterion $|\Delta f_{\rm NL}| / \sigma(f_{\rm NL}) \le 0.25$ at fixed volume $V = 1\,(h^{-1}\mathrm{Gpc})^3$, $z=0.5$, $\bar{n}=3\times 10^{-4}\,(h/\mathrm{Mpc})^3$, 2nd-order Lagrangian EFT bias $\{b_{1L}, b_{2L}, b_{K^2,L}, b_{\nabla^2\delta}, \ln P_\epsilon\}$ (fiducial $b_{1L}=1.0, b_{2L}=0.5, b_{K^2,L}=-0.3, b_{\nabla^2\delta}=0$; unmodeled cubic bias $b_{3L}=0.8, b_{\delta K^2,L}=-0.5$), Andrews et al. (2026, `arXiv:2603.20855v1`) deterministic nuisance priors ($b_{2L},b_{K^2,L}\sim\mathcal{N}(b_{\rm fid},3^2)$, $b_{\nabla^2\delta}\sim\mathcal{N}(0,5^2)$, flat $b_{1L},\ln P_\epsilon$), a **flat $f_{\rm NL}$ prior**, and the **two standard stochastic bispectrum terms** (Desjacques, Jeong & Schmidt 2018; Ivanov et al. 2022, `arXiv:2110.10161`; Philcox et al. 2022, `arXiv:2206.02800v2`; Cabass et al. 2022, `arXiv:2201.07238`, `arXiv:2204.01781`; D'Amico et al. 2022, `arXiv:2206.08327`):
$$B_{\rm stoch}(k_1, k_2, k_3) = \frac{A_{\rm shot,0}}{\bar{n}^2} + \frac{B_{\rm shot}}{\bar{n}}\bigl[P_g^{\rm det}(k_1) + P_g^{\rm det}(k_2) + P_g^{\rm det}(k_3)\bigr], \qquad P_g^{\rm det}(k) \equiv \max\!\bigl(P_{\rm model}(k) - \bar{n}^{-1}, 0\bigr)$$
(exact Poisson limit $A_{\rm shot,0} = B_{\rm shot} = 1$), with **flat primary priors** on $(A_{\rm shot,0}, B_{\rm shot})$ matching the flat priors on $f_{\rm NL}, b_{1L}, \ln P_\epsilon$, our main quantitative findings are:

- **Adding the two standard stochastic bispectrum terms eliminates the large apparent asymmetric-over-matched $P+B$ cutoff gains on Poisson-sampled mocks (primary 8-parameter flat-prior result, `N_g=64^3, N_{\rm PM}=96^3`, $k_P \le 0.20, k_B \le 0.18\,h/\mathrm{Mpc}$):**
  - Previously, omitting $B_{\rm stoch}$ from the $P+B$ model left large unmodeled Poisson shot-noise bias (`-3.10 sigma` local, `+3.35 sigma` equilateral at $k=0.18$), forcing matched $P+B$ down to `k=0.08–0.12` and producing apparent gains of `1.296×`, `1.198×`, `1.333×`, and `1.055×` (and `1.173×`/`1.113×` in an earlier 32-box Gaussian-prior draft).
  - Once $(A_{\rm shot,0}, B_{\rm shot})$ are included with **flat priors**, marginalizing them absorbs pure Poisson shot noise **and** most of the high-$k$ cubic-bias/gravity bispectrum mismatch (even on Gaussian-noise `gb3`, $k=0.18$ bias drops from $-0.845\sigma \to -0.255\sigma$ local and $+0.636\sigma \to +0.128\sigma$ equilateral). Consequently, matched $P+B$ reaches our highest bispectrum cutoff $k_{\max} = 0.18\,h/\mathrm{Mpc}$ across all four primary suites (`gb3_poiss`, $|\Delta f_{\rm NL}/\sigma| \le 0.25$, unconstrained selection), yielding near-unity asymmetric-to-matched cutoff gains and **tighter** absolute valid errors than the old unmodeled-shot-noise asymmetric cuts despite the $+6.0\%$ (local) / $+13.8\%$ (equilateral) marginalization penalty at fixed $k=0.18$:
    - **Shared $f_{\rm NL}=0$ local (`128` boxes, `1000` cov):** matched `0.18` ($\sigma=54.4$, $+0.218\pm 0.024\sigma$) vs. asymmetric `0.18_0.18` ($\sigma=54.4$) $\rightarrow$ gain **`1.000×`** (5000-draw mock bootstrap 68% CI `[1.000, 1.000]`, 90% CI `[1.000, 1.024]`; 400-draw joint mock+cov bootstrap median `1.000`, 68% CI `[1.000, 1.016]`, 90% CI `[1.000, 1.026]`; threshold range `1.000–1.031` over $\tau\in[0.15, 0.50]$; `gb3`: `0.16` `58.8` vs. `0.20_0.16` `57.5`, `1.024×`).
    - **Shared $f_{\rm NL}=0$ equilateral (`128` boxes, `1000` cov):** matched `0.18` ($\sigma=746.6$, $+0.147\pm 0.020\sigma$) vs. asymmetric `0.20_0.18` ($\sigma=744.7$, $+0.102\pm 0.020\sigma$) $\rightarrow$ gain **`1.003×`** (mock bootstrap 68% & 90% CI `[1.003, 1.003]`; joint mock+cov bootstrap median `1.002`, 68% CI `[1.000, 1.006]`, 90% CI `[1.000, 1.009]`; unconstrained threshold range `1.003–1.003` over $\tau\in[0.15, 0.50]$; `gb3`: `1.003×`).
    - **Distinct local PNG ($f_{\rm NL}^{\rm loc}=+50$, `64` boxes):** matched `0.18` ($\sigma=54.7$, $+0.174\pm 0.034\sigma$, nonlinear recovery $\hat f_{\rm NL}=+59.0 = 117.9\%$) vs. `0.18_0.18` $\rightarrow$ gain **`1.000×`** (68% bootstrap `[1.000, 1.000]`; `gb3`: `1.000×`). Negative-$f_{\rm NL}$ check ($-50$, `16` boxes): **`1.000×`** (`49.5`, $+0.197\sigma$, nonlinear recovery $81.2\%$).
    - **Distinct equilateral PNG ($f_{\rm NL}^{\rm eq}=+500$, `64` boxes):** matched `0.18` ($\sigma=705.0$, $+0.216\pm 0.032\sigma$) vs. `0.20_0.18` ($\sigma=704.2$, $+0.175\pm 0.032\sigma$, nonlinear recovery $\hat f_{\rm NL}=+630.6 = 126.1\%$) $\rightarrow$ gain **`1.001×`** (68% bootstrap `[1.001, 1.001]`; `gb3`: `1.001×`). Negative-$f_{\rm NL}$ check ($-500$, `16` boxes): **`1.000×`** (`651.8`, $+0.151\sigma$, nonlinear recovery $78.4\%$).
- **Template invariance, matched Poisson covariance, and extended-$k$ check beyond $k_B=0.18\,h/\mathrm{Mpc}$ (`bstoch_diagnostics.json`, `ablations_*.json`):**
  - Replacing $P_g^{\rm det}$ with $P_g^{\rm tot}$ gives identical flat-prior fits to machine precision (`1.000×` / `1.003×`); using $b_{1E}^2 P_{\rm lin}$ gives `1.023×` (local, $0.18$ at $+0.253\sigma$) / `1.002×` (equil); adding $\frac{1}{\bar{n}}\partial_\theta[P_g^{\rm det}(k_1)+P_g^{\rm det}(k_2)+P_g^{\rm det}(k_3)]$ to `D8` gives `1.000×` / `1.003×`.
  - Replacing the 2LPT Gaussian-noise covariance `C_gauss` with a matched 1000-box Poisson-sampled 2LPT covariance `C_poiss` keeps gains near unity: **`1.017×`** (local: `0.16` `65.0` vs. `0.18_0.16` `63.9`; `k=0.18` $\sigma$ rises `54.4 -> 61.2`, Godambe `65.3`) and **`1.005×`** (equilateral: `0.18` `684.8` vs. `0.20_0.18` `681.7`, Godambe `747.7`).
  - **Extended-$k$ check (`N_g=96^3, N_{\rm PM}=96^3, k_{\rm ic}=0.285, k_P \le 0.285, k_B \le 0.24$, `n_cov=600, n_mock=48`, $\Delta k_B=0.03$, $f_{\rm NL}=0$):** Pushing past the baseline `0.18` bispectrum ceiling still yields no large gain under flat $(A_{\rm shot,0}, B_{\rm shot})$ priors: on unclipped `gb3`, local reaches `0.24` (`54.0` vs. `0.27_0.24` `53.8`, **`1.003×`**) and equilateral genuinely breaks at `0.24` (`-0.32 sigma`) to cap at matched `0.21` (`664.2`) while $P$-only remains valid to `0.285`, yet `P(0.27)+B(0.21)` gives `662.5` (**`1.003×`**, monotone `1.000×`) because by $k_B \approx 0.18\text{--}0.21$, $P(k_P)$ has already nearly saturated its bias-degeneracy-breaking leverage. On `gb3_poiss`, unconstrained selection gives `1.000×` (local) and `1.004×` (equilateral).
- **Informative EFT priors on $(A_{\rm shot,0}, B_{\rm shot})$ and void-clipping vs. pure-Poisson component separation (Sec. 5.3 & 5.4):**
  - **Poisson-centered EFT priors** $A_{\rm shot,0}, B_{\rm shot} \sim \mathcal{N}(1, \sigma_c^2)$ (justified by EFT naturalness around the Poisson limit $A_{\rm shot,0}=B_{\rm shot}=1$; Philcox+2022 `2206.02800` and Ivanov+2022 `2110.10161` adopt $\sigma_c = 5$):
    - **Local (`f_NL=0` / `+50`):** Gains remain modest everywhere: `1.085× / 1.098×` at fixed exact Poisson ($\sigma_c=0$), `1.019–1.022×` ($\sigma_c\in[0.1,1]$) / `1.026–1.027×` ($\sigma_c\in[0.2,0.5]$, `1.153×` at `0.1`), and **`1.000×`** for $\sigma_c \ge 2$ (`f_NL=0`) and $\sigma_c \ge 1$ (`+50`).
    - **Equilateral (`f_NL=0` / `+500`):** Tight-to-moderate priors ($\sigma_c \le 2$ for $f_{\rm NL}=0$; $\sigma_c \le 5$ for $+500$) cap matched cuts at `k=0.08`, giving **`1.178–1.186×`** ($f_{\rm NL}=0$) and **`1.067–1.076×`** ($+500$); wide EFT priors ($\sigma_c \ge 5$ for $f_{\rm NL}=0$, flat for $+500$) jump to `0.18` (`1.000–1.003×`, with a non-monotone cliff `1.878×` at $\sigma_c=10$ on $+500$).
  - **Monotone-prefix selection & void-clipping diagnosis:** Local `gb3_poiss` is monotone-valid through `0.18` (`1.000×` both ways). Equilateral `gb3_poiss` exhibits a non-monotone bias peak at `k=0.10–0.16` (`+0.250` to `+0.368 sigma` for $f_{\rm NL}=0$; `+0.304` to `+0.460 sigma` for $+500$), so monotone-prefix selection stops at matched `0.08` (`1.436×` for $f_{\rm NL}=0$, `1.075×` for $+500$). Our 32-box component separation (`bstoch_diagnostics.json`) proves this intermediate-scale equilateral bump (and the $\sigma_c \le 2$ Poisson-centered gain) is **not** pure Poisson shot noise: pure Poisson sampling (`gb3_poiss - gb3_clip`) is absorbed to `-0.023 ± 0.051 sigma` (local) and `-0.118 ± 0.038 sigma` (equilateral) at `k=0.18` (`-0.014 ± 0.041` / `-0.046 ± 0.036` at `0.14`), whereas **`max(1 + delta_g, 0)` void-rectification clipping** (`12.77%` of cells have `1+delta_g < 0` on `64^3`) generates `+0.406 sigma` on `gb3_clip` and `+0.390 sigma` even on pure 2LPT + Gaussian noise (`2lpt_clip`) at $k=0.14$ equilateral. An independent nearly clip-free ELG-like control suite (`b1E=1.3`, `frac_neg=1.24%`, `lowclip_check.json`) confirms this directly: while omitting $B_{\rm stoch}$ still creates fake gains (`1.163×` local, `1.500×` equilateral), adding $(A_{\rm shot,0}, B_{\rm shot})$ eliminates the equilateral intermediate bump completely (`+0.008` to `+0.066 sigma` across `k=0.06–0.18`) and locks both unconstrained and monotone-prefix gains to **`1.000–1.018×`** (local) and **`1.017–1.035×`** (equilateral) across the entire Poisson-centered prior range $\sigma_c \in [0, \infty]$. On unclipped fiducial `gb3`, both unconstrained and monotone-prefix selection also reach `k=0.16–0.18` (`1.000–1.024×`). We therefore do **not** claim the equilateral clipping-driven bump as a genuine Poisson asymmetric scale-cut gain.
- **Why a flat $f_{\rm NL}$ prior remains essential at nonzero $f_{\rm NL}$:** Under zero-centered Andrews+2026 Gaussian $f_{\rm NL}$ priors ($\mathcal{N}(0,100^2)$ local, $\mathcal{N}(0,1000^2)$ equilateral), even the 8-parameter zero-mismatch exact model recovers only `41.2–76.1%` at $f_{\rm NL}^{\rm loc}=+50$ ($\Delta/\sigma=-0.240$ to $-0.374$) and `35.4–66.7%` at $f_{\rm NL}^{\rm eq}=+500$ ($\Delta/\sigma=-0.288$ to $-0.401$), failing $|\Delta/\sigma| \le 0.25$ on nearly every cut.
- **Number-density scaling & composite-operator proxy (`bonus_ablations.json`, `ablations_*.json`, 8-param flat):** Across $\bar{n} = 10^{-4}, 3\times 10^{-4}, 10^{-3}\,(h/\mathrm{Mpc})^3$, marginalizing $(A_{\rm shot,0}, B_{\rm shot})$ eliminates the steep $1/\bar{n}^2$ shot-noise bias seen in the 6-parameter model (at $\bar{n}=10^{-4}, k=0.18$: local `-4.63 -> +0.11 sigma`, equilateral `+4.29 -> -0.17 sigma`). Adding $\mathrm{OC}_2 = P_{\delta_R^2,\delta_R^2}$ to 8-param $P+B$ tightens equilateral $\sigma$ by $13.6\%$ (`0.14`: $945.9\to 817.4$, `gb3` $+0.18\sigma$) to $5.4\%$ (`0.18`: $746.6\to 706.0$, `gb3` $+0.41\sigma$), and $\mathrm{OC}_1$ remains algebraically redundant with $B$ at $k_B=k_{\rm OC}=0.14$ (correlation eigenvalue $-7.2\times 10^{-16}$).
- **Can a correlator-organized field-level likelihood recover discarded information?**
  1. **Analytically and in exact 3-mode tests (`verify_theory.py`):** YES. Factoring $\mathcal{L}_{\rm FLP} = \mathcal{L}_{\rm FLI}(k_F)\,\mathcal{L}_g(k_F<k\le k_P \mid \delta_S)$ using the globally positive-definite matrix-exponential covariance $C_{HH}(\delta_S)=W_2^{1/2}\exp[M(\delta_S)]W_2^{1/2}$ ($\mathrm{tr}\,M=0$) retains all $(L,H,H)$ triangles with $k_L \le k_S \le k_F$ while discarding $(H,H,H)$ triangles and $W_4^{HHHH}$. At moderate coupling ($b_2=0.4, c^2=0.35$), naive $O(M^2)$ quadratic expansion suffers a $45\sigma$ score bias ($b/s=-0.0819$), whereas `SM-FLP (expm PD)` cuts bias $27\times$ ($b/s=-0.0030$), stays $3.83\times$ tighter than `hyb-FLP` ($\sigma_G=2.84$ vs $10.88$; exact FLI $2.65$), and remains unbiased under skewed high-$k$ noise ($\mathrm{skew}=1.5$).
  2. **In 3D cosmology (`N_g=48^3`, $f_{\rm NL}=0$ shared mocks):** We identify 100% Edgeworth negativity (`20/20` boxes at $k_S=0.06\text{--}0.10$, Ritz spectrum `[-1.47, +2.99]` to `[-1.51, +3.40]`) and nonzero $O(M^2)$ 2LPT score mean requiring Godambe score calibration. At `(k_F,k_S)=(0.06,0.04)` local (`k_P=0.14`), `SM_expm` cuts raw self-bias $14\times$ ($\mu_{\rm SM}=-0.099$ vs $\mu_{\rm OM}=+1.409$) and modulation variance $3.1\times$, while marginalized `P+wSM` (`65.8` flat / `55.5` Gauss) remains statistically indistinguishable from `P_full` (`67.2` flat / `55.8` Gauss) — so **no 3D marginalized precision recovery over `P_full` is claimed**.
- **Exact 3D HMC & Laplace log-det pitfall (`N_g=32^3, k_F=0.095`, $f_{\rm NL}=0$):** Using a 4th-order symmetric Yoshida integrator with IR-bulk-flow preconditioning (`acc=1.00`, `rho1=0.39`, `ESS=28.6`, 2 boxes), local `MAP+Wiener-det` (`+0.2447`, $>10\times \sqrt{F_{\rm lin}}=0.0233$) retains large nonlinear Hessian bias vs. converged 3D HMC (`+0.0362\pm 0.0393`; equilateral $+0.0290$ vs $+0.0042\pm 0.0011$).

---

## 2. Literature Audit and Novelty Check

All 7 sources listed in the problem entry plus newer 2022–2026 EFTofLSS bispectrum and PNG papers were read locally from `arxiv.org/html/` or `/abs/`. No paper up to December 2026 compares field-level vs $P+B$ inference at bias-validated asymmetric scale cuts for **both** local and equilateral $f_{\rm NL}$, nor tests correlator-organized multi-cutoff field-level likelihoods on mismatched PNG mocks.

| arXiv ID (version, date) | Authors & Title | Locator read | Relevance / gap |
|---|---|---|---|
| `2603.22415v2` (02 Apr 2026) | E. Chen, D. Green, V. S. H. Lee — *Primordial Non-Gaussianity and the Field-Level Cramér-Rao Bound* | Sec. 3, Sec. 5 | Field-level CR bound; BOSS/DESI/MegaMapper forecasts at fixed $k_{\max}^P=0.22, k_{\max}^B=0.11$; no valid-scale-cut FLI vs $P+B$ ratio. |
| `2405.02252v2` (15 Jul 2026) | Beyond-2pt Collaboration — *A Parameter-Masked Mock Data Challenge...* | Sec. V.2, V.3, VI.3 | Real-space HOD $\sigma_8$ (no $f_{\rm NL}$); EFT FBI ($k_{\max}=0.1$) vs $P+B$ ($k^P\le 0.3, k^B\le 0.15$). |
| `2410.18039v2` (09 Feb 2025) | J. M. Sullivan et al. — *Local Primordial Non-Gaussian Bias at the Field Level* | Sec. 3–4 | Field-level $b_\phi, b_{\delta\phi}$ at fixed phases; warns freeing $b_\phi$ degrades $f_{\rm NL}^{\rm loc}$ by $2\text{--}3\times$ (reproduced in Sec. 5.6). |
| `2509.09673v2` (24 Sep 2025) | K. Akitsu et al. — *Cosmology inference with perturbative forward modeling at the field level...* | Sec. III, VI, VII | Perturbative mocks for $\{A,\omega_{\rm cdm},H_0\}$, no $f_{\rm NL}$; `P(0.2)+B(0.08)` matches `FLI(0.12)`; Sec. VII shows Poisson noise biases Gaussian FLI. |
| `2603.20855v1` (21 Mar 2026) | A. Andrews et al. — *Field-Level Inference of Primordial Non-Gaussianity with the Quijote Simulation Suite* | Sec. 2.1–2.4, 4.2, Eqs. (7)–(8) | BORG on 30 Quijote-PNG local halo boxes ($1\,(h^{-1}\mathrm{Gpc})^3, z=0.5, N=32^3, k_{\max}\approx 0.1, \bar{n}=1.015\times 10^{-4}$); $\sigma(f_{\rm NL}^{\rm loc})=23$ vs Fisher $P+B$ $27\text{--}29$ ($\sim 1.3\times$). No equilateral, no asymmetric scale cuts, no FLP. |
| `2604.25385v2` (14 Sep 2026) | M. Pietroni & F. Schmidt — *On the Relation Between Field-Level Posteriors, Correlators, and their Likelihoods* | Sec. 2–4, Eqs. (22)–(24), (30)–(32), (41)–(49), (82)–(84) | Exact FLP expansion in connected $W_n$, Fisher decomposition, $P+B$ cross-cov Schur complement, separates $k_{\max}$ from $\Lambda$. Does not test per-correlator cutoffs or PNG mocks. |
| `2609.16719v1` (15 Sep 2026) | J. Stadler — *Cosmological information from field-level analysis in redshift space* | Sec. 2, Table 3, App. C | LEFTfield vs $P+B$ Fisher at *matched* $k_{\max}=0.14$ on synthetic LEFTfield mocks for $\alpha$ (no $f_{\rm NL}$, no mismatch). |
| `2206.02800v2` (13 Jun 2022) | O. H. E. Philcox, M. M. Ivanov, G. Cabass et al. — *Cosmology with the Redshift-Space Galaxy Bispectrum Monopole at One-Loop Order* | Sec. 2.2, 3.3, App. D | Standard EFT stochastic bispectrum terms $A_{\rm shot,0}/\bar{n}^2$ and $B_{\rm shot}[P(k_1)+P(k_2)+P(k_3)]/\bar{n}$ (Poisson limit $A_{\rm shot,0}=B_{\rm shot}=1$), with naturalness Gaussian priors $\sigma = 5$ (following Ivanov+2022 `2110.10161`). |
| `2201.07238` / `2204.01781` | G. Cabass, M. M. Ivanov, O. H. E. Philcox, M. Simonović, M. Zaldarriaga — *Constraints on Single-Field / Multi-Field Inflation from BOSS* | Sec. 2–3 | Joint $P+B$ PNG analyses with flat $f_{\rm NL}$ priors and EFT stochastic bispectrum nuisance terms. |
| `2110.10161` / `2206.08327` | M. M. Ivanov et al.; G. D'Amico et al. — *Redshift-space galaxy bispectrum in EFTofLSS* | Sec. 2–3 | Standard stochastic bispectrum parameterization and flat vs. naturalness prior conventions. |
| `2606.18227v1`, `2507.05378v1`, `2511.14677v1`, `2510.12715v1`, `2610.08908v1`, `2611.21718v1` | Nikolac+2026; Spezzati+2025; Sharma+2025; Cagliari+2025; Tucci & Philcox 2026; Adolff & Seljak 2026 | Sec. 2–4 | Motivate our $\mathrm{OC}_1/\mathrm{OC}_2$ tests and equilateral $b_\psi=1$ ablation. |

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

   **Subtlety discovered in 3D:** When $C_{\rm true}(H\mid S)$ differs from $\exp(M_{\rm tree})$ at $O(M^2)$ (which occurs in 3D 2LPT whenever $\|M\|_2 \gtrsim 1$), the raw score acquires a nonzero mean $\mu_{\rm SM}=E_{\rm model}[s_{\rm SM}]$ and must be used in score-calibrated Godambe M-estimation form:
   $$s^{\rm cal}(d)=s(d)-E_{\rm model}[s], \qquad H_{\rm true}=\left.\frac{\partial E_{\rm model}[s(d(\theta))]}{\partial\theta^T}\right|_{\theta_0}, \qquad \mathrm{Cov}(\hat\theta)=(H_{\rm true}+P^{-1})^{-1}(J+P^{-1})(H_{\rm true}+P^{-1})^{-T}.$$

   **Exact separable 3D FFT implementation:** Using $Z_2$ scalar/dipole/quadrupole factorization and Scoccimarro et al. (2012) separable equilateral weights, `SqueezedModulatedLikelihood.apply_M` applies $M$ in ~15 FFTs without forming a dense matrix. We compute $\exp(-tM)z$ simultaneously at symmetric Gauss–Legendre nodes via full-reorthogonalized Lanczos and evaluate $\partial_\theta[-\frac12 z^\dagger(e^{-M}-I)z]$ via the symmetric Duhamel integral.

### 3.2 Exact 3-Mode Verification (`verify_theory.py` -> `verify_theory_results.json`)

For a coupled 3-mode system $(L, H_1, H_2)$ with $N=300{,}000$ draws and exact Gauss–Hermite quadrature for `Exact FLI`:

| Regime | Analytic $F_{W_2}/F_{W_3}$ | `hyb` $\sigma_G$ ($b/s$) | `SM quad` $\sigma_G$ ($b/s$) | `SM expm PD` $\sigma_G$ ($b/s$) | `Exact FLI` $\sigma_G$ ($b/s$) | Edgeworth PDF$\le 0$ |
|---|---:|---:|---:|---:|---:|---:|
| Weak ($b_2=0.1, c^2=0.1$) | $4.81\times 10^{-5} / 8.85\times 10^{-3}$ | $124.08$ ($-0.0012$) | $10.39$ ($-0.0007$) | $10.66$ ($+0.0002$) | $10.64$ ($+0.0004$) | $0.0047\%$ |
| Moderate ($b_2=0.4, c^2=0.35$) | $0.0101 / 0.1254$ | $10.88$ ($-0.0003$) | $2.12$ (**$-0.0819$, 45$\sigma$**) | **$2.84$ ($-0.0030$)** | $2.65$ ($+0.0010$) | $0.149\%$ |
| Skewed $H$ noise ($\mathrm{skew}=1.5$, weak) | $4.81\times 10^{-5} / 8.85\times 10^{-3}$ | $194.96$ ($+0.0015$) | $10.38$ ($-0.0003$) | $10.66$ ($+0.0006$) | $10.61$ ($+0.0006$) | $0.0073\%$ |
| Skewed $H$ noise ($\mathrm{skew}=1.5$, mod.) | $0.0101 / 0.1254$ | $11.19$ ($+0.0017$) | $2.13$ (**$-0.0804$**) | **$2.87$ ($-0.0019$)** | $2.70$ ($+0.0030$) | $0.183\%$ |
| Pure $f_{\rm NL}=0, b_2=0, c^2=0.2$ | $0 / 0.04610$ | — ($H=2.7\times 10^{-5}, J=0$) | $4.66$ ($+0.0005$) | $4.66$ ($+0.0005$) | $4.67$ ($+0.0005$) | $0\%$ |

In the moderate-coupling regime, `SM-FLP (expm PD)` cuts score bias **$27\times$** relative to `SM quad` ($-0.00088\pm 0.00054$ vs $-0.02028\pm 0.00045$), recovers $3.83\times$ tighter $\sigma_G$ than `hyb`, and remains unbiased under skewed non-Gaussian high-$k$ noise.

---

## 4. 3D Simulation Pipeline, Stochastic Bispectrum Model, Mock Disclosure, and Convergence

- **Cosmology & ICs (`sim_fastpm.py`):** Eisenstein–Hu (1998) transfer function with BAO wiggles; Quijote fiducial $\Lambda$CDM ($\Omega_m=0.3175, \Omega_b=0.049, h=0.6711, n_s=0.9624, \sigma_8=0.834, A_\phi=1.3525\times 10^{-8}$, $D(0.5)=0.76823, f(0.5)=0.76290$). Initial conditions generated up to $k_{\rm ic}=0.195\,h/\mathrm{Mpc}$ (`N_g=64^3`), $0.285$ (`96^3` extended-$k$), $0.145$ (`48^3`), $0.095$ (`32^3`).
- **8-Parameter $P+B$ Forward & Stochastic Model (`run_pb_analysis.py`, `run_nonzero_fnl_pb.py`):**
  For a discrete Poisson tracer with number density $\bar{n}$, the observed bispectrum carries two leading stochastic shot-noise contributions:
  $$B_{\rm stoch}(k_1, k_2, k_3) = \frac{A_{\rm shot,0}}{\bar{n}^2} + \frac{B_{\rm shot}}{\bar{n}}\bigl[P_g^{\rm det}(k_1) + P_g^{\rm det}(k_2) + P_g^{\rm det}(k_3)\bigr],$$
  where $P_g^{\rm det}(k) = \max(\mu_P(k) - 1/\bar{n}, 0)$ is the deterministic galaxy power spectrum interpolated to the bispectrum shell centers $k_{B,c}$ (exact Poisson limit $A_{\rm shot,0} = B_{\rm shot} = 1$). The full $P+B$ parameter vector is therefore
  $$\theta = \bigl\{f_{\rm NL},\; b_{1L},\; b_{2L},\; b_{K^2,L},\; b_{\nabla^2\delta},\; \ln P_\epsilon,\; A_{\rm shot,0},\; B_{\rm shot}\bigr\},$$
  with flat primary priors on $\{f_{\rm NL}, b_{1L}, \ln P_\epsilon, A_{\rm shot,0}, B_{\rm shot}\}$ and Andrews+2026 Gaussian priors $b_{2L},b_{K^2,L}\sim\mathcal{N}(b_{\rm fid}, 3^2)$, $b_{\nabla^2\delta}\sim\mathcal{N}(0, 5^2)$. For $P$-only fits, $(A_{\rm shot,0}, B_{\rm shot})$ do not enter $P(k)$ and the 6 non-bispectrum parameters are fitted. For informative prior sweeps (Sec. 5.3), we evaluate both physically motivated Poisson-centered EFT priors $A_{\rm shot,0}, B_{\rm shot}\sim\mathcal{N}(1, \sigma_c^2)$ and zero-centered diagnostic priors $\mathcal{N}(0, \sigma_c^2)$ (bridging the 6-parameter no-$B_{\rm stoch}$ ablation at $\sigma_c\to 0$ to the flat 8-parameter baseline at $\sigma_c\to\infty$).
- **Explicit Mock-Data Disclosure ($f_{\rm NL}=0$ vs nonzero-$f_{\rm NL}$ suites):**
  1. **Shared Gaussian-IC ($f_{\rm NL}=0$) suites:** In `run_pb_analysis.py` (`N_g=64^3, N_{\rm PM}=96^3`, `n_mock=128`, `n_cov=1000`, `n_der=48`), `run_bstoch_diagnostics.py` (extended-$k$ `N_g=96^3`), `run_n48_matched_pb.py`, `run_n32_matched_pb.py`, `run_bonus_ablations.py`, `run_sm_quick_final.py`, and `run_hmc_map_vs_exact.py`, all bias-test mocks and covariance realizations have **Gaussian initial conditions ($f_{\rm NL}=0$)**, so local and equilateral analyses share **identical mock data and covariance realizations** and differ only in $\partial\mu/\partial f_{\rm NL}$.
  2. **Distinct nonzero-$f_{\rm NL}$ PNG suites (`run_nonzero_fnl_pb.py`):** Separate `FastPM(96^3, 10 steps)` suites (`n_mock=64`, `n_cov=640`, `n_der=32`, `n_poiss=16` each; plus `n_mock=16, n_cov=320` negative-$f_{\rm NL}$ sign checks) with genuine local PNG ($f_{\rm NL}^{\rm loc}=\pm 50$, including $b_\phi, b_{\phi\delta}$) and equilateral PNG ($f_{\rm NL}^{\rm eq}=\pm 500$, Scoccimarro+2012 kernel, $b_\psi=0$).
- **Dynamics, Tracers & Variance Reduction (`sim_fastpm.py`, `field_model.py`, `run_pb_analysis.py`):** $C^1$-smooth TSC `FastPM` ($N_p=N_m$, $z_{\rm in}=29\to z_{\rm out}=0.5$). Four mock types on paired white-noise seeds (control-variate variance reduction **$2125\times$** local and **$2497\times$** equilateral at `0.14_0.14` under 8-param): `null` (independent 2LPT + Gaussian noise), `grav` (`FastPM` + 2nd-order bias + paired Gaussian noise), `gb3` (`FastPM` + unmodeled cubic bias $b_{3L}=0.8, b_{\delta K^2,L}=-0.5$ + paired Gaussian noise), and `gb3_poiss` (`FastPM` + cubic bias + `n_poiss=16` discrete Poisson draws on $\lambda(\mathbf{x})=\bar{n}\Delta V\max(1+\delta_g(\mathbf{x}),0)$ minus `16` paired Gaussian control draws/box). As diagnosed in Sec. 5.4, the cubic-bias grid at $64^3$ has `12.77%` of cells with $1+\delta_g < 0$, so `max(1+\delta_g, 0)` introduces a deterministic void-rectification nonlinearity (`gb3_clip`) separate from pure Poisson shot noise.
- **Unit validations:**
  - `ForwardModel2LPT` vs `build_fastpm_tracer_k(use_fastpm=False)` at nonzero $f_{\rm NL}$: relative error $7.52\times 10^{-15}$ (local $+50$), $7.44\times 10^{-15}$ (equil $+500$).
  - `ForwardModel2LPT` exact analytical adjoint directional-derivative error: $9.56\times 10^{-8}$ (local), $6.90\times 10^{-7}$ (equilateral); bias-marginalization optimality $3.64\times 10^{-8}$.
  - 8-parameter linear injection recovery ($\delta f_{\rm NL}=+50$ local / $+500$ eq at `0.14_0.14`, `ablations_*.json`): flat-prior relative error **`6.31e-14`** (local) and **`4.62e-13`** (equilateral); exact invariance of flat-prior $\hat f_{\rm NL}$ to adding exact Poisson $B_{\rm shot} = 1/\bar{n}^2 + (P_1+P_2+P_3)/\bar{n}$: **`4.75e-11`** (local) and **`2.44e-09`** (equilateral).
  - `SqueezedModulatedLikelihood.apply_M`: Hermiticity `1.940e-16` (local), `1.993e-16` (equilateral); single-triangle exact ratio `1.000000000000000` / `1.000000000000002` (local), `1.000000000000047` (equilateral); Lanczos (`m=14`) vs GL4 Duhamel `f_NL` rel. err. `6.33e-9`.
- **Exact bin centers (`pb_arrays_local.npz`, `N_g=64^3, k_{\rm ic}=0.195`):**
  - `k_P_c` (16 bins): `[0.0089, 0.0170, 0.0259, 0.0366, 0.0495, 0.0647, 0.0817, 0.0979, 0.1127, 0.1278, 0.1429, 0.1578, 0.1727, 0.1876, 0.2024, 0.2173]` (label `0.20` = center `0.1876`, edge `0.195`).
  - `k_B_c` (9 shells, 115 triangles): `[0.0155, 0.0320, 0.0515, 0.0713, 0.0908, 0.1105, 0.1304, 0.1504, 0.1703]`.
  - `k_OC_c` (6 bins, $k_{\rm OC}=0.14$): `[0.0185, 0.0400, 0.0641, 0.0887, 0.1105, 0.1304]`.

### 4.1 `FastPM` Grid and Timestep Convergence (`fastpm_convergence.json`, 4 seeds, vs `PM128_s10`)

$k$-bin centers: `[0.0297, 0.0643, 0.0908, 0.1105, 0.1304, 0.1504, 0.1703, 0.1903]`. Tracked triangles: squeezed `(0.023, 0.122, 0.122)`, equil-mid `(0.083, 0.083, 0.083)`, equil-high `(0.162, 0.162, 0.162)`.

| Config (`s/box`) | $P/P_{128}$ (8 bins) | $r(k)$ vs `PM128` | $B/B_{128}$ (3 tris) |
|---|---|---|---|
| `PM64_s10` ($2.32$) | `0.9824, 0.9279, 0.8699, 0.8262, 0.7920, 0.7747, 0.7949, 0.8787` | `1.0000, 0.9997, 0.9987, 0.9957, 0.9893, 0.9755, 0.9508, 0.9246` | `0.8681, 0.8257, 0.6020` |
| **`PM96_s10` ($4.99$, prod.)** | `0.9968, 0.9859, 0.9721, 0.9583, 0.9444, 0.9307, 0.9202, 0.9218` | `1.0000, 1.0000, 0.9999, 0.9998, 0.9993, 0.9982, 0.9963, 0.9922` | `0.9598, 0.9585, 0.8665` |
| `PM96_s20` ($9.64$) | `0.9968, 0.9860, 0.9723, 0.9585, 0.9444, 0.9307, 0.9203, 0.9229` | `1.0000, 1.0000, 0.9999, 0.9997, 0.9993, 0.9982, 0.9962, 0.9921` | `0.9669, 0.9714, 0.8792` |

Timestep integration is converged to $10^{-4}$ (`PM96_s10` vs `PM96_s20`), while the finite $N_m=N_p$ force mesh leaves a $2.8\text{--}8.0\%$ softening deficit in $P(k)$ at $k=0.09\text{--}0.17$ relative to `PM128` ($r \ge 0.9963$ up to $k=0.17$).

### 4.2 Covariance Sample-Size (`n_cov`) and Triangle-Binning Convergence (8-Param Flat)

From `ablations_{local,equilateral}.json` (Hartlap-corrected $\sigma_{\rm flat}(f_{\rm NL})$ vs raw, up to `n_cov=1000`) and `bonus_ablations.json` ($\Delta k_B = 0.020$ vs $0.030$, 8-param flat):

| Shape & $(k_P, k_B)$ | `n_cov=240` (H / raw) | `360` | `480` | `640` | `800` | `1000` (prod.) |
|---|---:|---:|---:|---:|---:|---:|
| Local `(0.10, 0.10)` | `75.5 / 69.5` | `79.9 / 75.6` | `83.4 / 80.2` | `84.6 / 82.1` | `84.2 / 82.2` | `80.9 / 79.4` |
| Local `(0.14, 0.14)` | `63.1 / 52.6` | `66.0 / 58.9` | `67.3 / 62.0` | `67.9 / 63.9` | `67.6 / 64.5` | `66.3 / 63.9` |
| Local `(0.18, 0.18)` | `53.0 / 36.1` | `54.6 / 43.7` | `55.4 / 47.4` | `55.3 / 49.4` | `55.3 / 50.6` | `54.4 / 50.8` |
| Local `(0.20, 0.18)` | `49.8 / 33.6` | `53.0 / 42.3` | `53.1 / 45.4` | `53.6 / 47.8` | `53.5 / 49.0` | `52.8 / 49.3` |
| Equil `(0.10, 0.10)` | `1339.6 / 1256.7` | `1324.6 / 1269.5` | `1315.8 / 1275.1` | `1296.0 / 1266.2` | `1289.2 / 1265.4` | `1292.4 / 1273.5` |
| Equil `(0.14, 0.14)` | `917.1 / 774.5` | `929.0 / 837.1` | `960.4 / 890.5` | `940.3 / 889.4` | `941.2 / 900.7` | `945.9 / 913.6` |
| Equil `(0.18, 0.18)` | `721.4 / 496.0` | `741.9 / 599.4` | `721.3 / 620.2` | `712.6 / 639.4` | `733.0 / 673.6` | `746.6 / 698.6` |
| Equil `(0.20, 0.18)` | `714.3 / 491.4` | `738.5 / 596.7` | `719.9 / 618.7` | `712.4 / 638.9` | `730.3 / 671.0` | `744.7 / 696.7` |

Triangle-bin width convergence ($\sigma_{0.030}/\sigma_{0.020}$ at $k=0.10, 0.12, 0.14, 0.16, 0.18$, 8-param flat): local `1.045, 1.086, 1.047, 1.171, 1.082`; equilateral `1.212, 1.191, 1.025, 1.153, 0.990`.

---

## 5. Production $P(k_P)$ vs $P(k_P)+B(k_B)$ Scale-Cut Results (8-Param with $B_{\rm stoch}$)

### 5.1 Shared Gaussian-IC ($f_{\rm NL}=0$) Suite (`pb_results_{local,equilateral}.json`, `N_g=64^3, N_{\rm PM}=96^3`)

All mocks in this table have **true $f_{\rm NL}=0$** (`n_mock=128`, `n_cov=1000`, `n_poiss=16`); local and equilateral analyses share **identical mock fields and covariance realizations**. Primary columns use the **8-parameter model** with flat priors on $(f_{\rm NL}, A_{\rm shot,0}, B_{\rm shot})$; the last column shows the **6-parameter no-$B_{\rm stoch}$** ablation on `gb3_poiss` for direct comparison.

**Local model ($f_{\rm NL}^{\rm true}=0$, 8-param flat priors; label `0.20` = $k_P \le 0.1876$):**

| $k_{\max}$ | `null` $P+B$ | `grav` $P+B$ | `gb3` $P+B$ | `gb3` $P(0.20)+B$ | `gb3_poiss` $P$ | `gb3_poiss` $P+B$ (8p) | `gb3_poiss` $P(0.20)+B$ (8p) | `gb3_poiss` $P+B$ (6p no-$B_{\rm stoch}$) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `0.06` | `105.5 (-0.074±0.087)` | `105.5 (-0.011±0.000)` | `105.5 (-0.009±0.002)` | `79.0 (-0.135±0.002)` | `109.4 (+0.066±0.013)` | `105.5 (+0.080±0.014)` | `79.0 (+0.196±0.013)` | `101.6 (+0.061±0.014)` |
| `0.08` | `98.8 (-0.085±0.089)` | `98.8 (-0.010±0.000)` | `98.8 (-0.007±0.003)` | `75.9 (-0.178±0.003)` | `107.1 (+0.057±0.013)` | `98.8 (+0.081±0.015)` | `75.9 (+0.195±0.014)` | `89.1 (-0.123±0.016)` |
| `0.10` | `80.9 (-0.050±0.106)` | `80.9 (-0.031±0.001)` | `80.9 (-0.017±0.003)` | `72.1 (-0.174±0.004)` | `91.5 (+0.139±0.013)` | `80.9 (+0.107±0.016)` | `72.1 (+0.160±0.015)` | `74.4 (-0.304±0.016)` |
| `0.12` | `71.8 (-0.065±0.113)` | `71.8 (-0.045±0.002)` | `71.8 (-0.016±0.005)` | `68.0 (-0.163±0.005)` | `86.0 (+0.190±0.013)` | `71.8 (+0.054±0.018)` | `68.0 (+0.114±0.018)` | `66.9 (-0.628±0.019)` |
| `0.14` | `66.3 (-0.053±0.110)` | `66.3 (-0.064±0.002)` | `66.3 (-0.017±0.006)` | `63.8 (-0.147±0.006)` | `84.2 (+0.159±0.013)` | `66.3 (-0.008±0.020)` | `63.8 (+0.094±0.020)` | `59.9 (-1.293±0.022)` |
| `0.16` | `58.8 (-0.049±0.106)` | `58.8 (-0.112±0.004)` | **`58.8 (-0.122±0.008)`** | **`57.5 (-0.235±0.008)`** | `80.6 (+0.185±0.013)` | `58.8 (+0.105±0.022)` | `57.5 (+0.203±0.023)` | `54.7 (-1.919±0.024)` |
| `0.18` | `54.4 (-0.115±0.109)` | **`54.4 (-0.163±0.005)`** | `54.4 (-0.255±0.010)` | `52.8 (-0.383±0.011)` | `80.1 (+0.201±0.013)` | **`54.4 (+0.218±0.024)`** | `52.8 (+0.348±0.027)` | `51.3 (-3.103±0.028)` |

`P_only` at label `0.20`: `gb3` `80.1 (-0.121±0.002)`, `gb3_poiss` `80.1 (+0.202±0.013)`. Best valid $|\Delta/\sigma|\le 0.25$ 8-param cuts: `grav` `0.18` vs `0.18_0.18` (`54.4`, `1.000×`); `gb3` `0.16` (`58.8`) vs `0.20_0.16` (`57.5`, `1.024×`; both monotone); `gb3_poiss` `0.18` (`54.4`) vs `0.18_0.18` (`54.4`, **`1.000×`**, monotone `1.000×`, mock boot 90% CI `[1.000, 1.024]`, joint mock+cov 68% CI `[1.000, 1.016]`). At $|\Delta/\sigma|\le 0.50$: `gb3_poiss` `0.18` (`54.4`) vs `0.20_0.18` (`52.8`, `1.031×`).

**Equilateral model ($f_{\rm NL}^{\rm true}=0$, 8-param flat priors; label `0.20` = $k_P \le 0.1876$):**

| $k_{\max}$ | `null` $P+B$ | `grav` $P+B$ | `gb3` $P+B$ | `gb3` $P(0.20)+B$ | `gb3_poiss` $P$ | `gb3_poiss` $P+B$ (8p) | `gb3_poiss` $P(0.20)+B$ (8p) | `gb3_poiss` $P+B$ (6p no-$B_{\rm stoch}$) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `0.06` | `1845.2 (+0.219±0.084)` | `1845.2 (-0.005±0.000)` | `1845.2 (-0.013±0.002)` | `1518.1 (+0.056±0.003)` | `15546.9 (+0.026±0.013)` | `1845.2 (+0.077±0.015)` | `1518.1 (+0.026±0.015)` | `1768.6 (+0.040±0.015)` |
| `0.08` | `1482.3 (+0.194±0.083)` | `1482.3 (-0.013±0.001)` | `1482.3 (-0.023±0.003)` | `1210.4 (+0.154±0.003)` | `15073.3 (+0.034±0.012)` | `1482.3 (+0.158±0.015)` | `1210.4 (+0.092±0.015)` | `1309.3 (+0.003±0.017)` |
| `0.10` | `1292.4 (+0.172±0.091)` | `1292.4 (-0.013±0.001)` | `1292.4 (-0.036±0.003)` | `1101.8 (+0.182±0.004)` | `7996.9 (-0.146±0.014)` | `1292.4 (+0.250±0.017)` | `1101.8 (+0.198±0.015)` | `1001.9 (+0.076±0.018)` |
| `0.12` | `1104.5 (+0.194±0.090)` | `1104.5 (-0.001±0.001)` | `1104.5 (-0.032±0.004)` | `1032.6 (+0.129±0.004)` | `5583.6 (-0.224±0.017)` | `1104.5 (+0.278±0.019)` | `1032.6 (+0.219±0.017)` | `865.5 (+0.260±0.019)` |
| `0.14` | `945.9 (+0.133±0.091)` | `945.9 (+0.027±0.002)` | `945.9 (-0.036±0.004)` | `921.0 (+0.072±0.004)` | `4675.6 (-0.116±0.016)` | `945.9 (+0.368±0.020)` | `921.0 (+0.275±0.019)` | `803.1 (+0.757±0.019)` |
| `0.16` | `831.1 (+0.107±0.091)` | **`831.1 (+0.134±0.002)`** | `831.1 (+0.031±0.005)` | `817.6 (+0.108±0.005)` | `3595.4 (-0.148±0.015)` | `831.1 (+0.247±0.019)` | `817.6 (+0.161±0.019)` | `738.6 (+1.512±0.020)` |
| `0.18` | `746.6 (+0.169±0.091)` | `746.6 (+0.289±0.003)` | **`746.6 (+0.128±0.006)`** | **`744.7 (+0.171±0.006)`** | `3575.7 (-0.162±0.014)` | **`746.6 (+0.147±0.020)`** | **`744.7 (+0.102±0.020)`** | `656.2 (+3.346±0.024)` |

`P_only` at label `0.20`: `gb3` `3454.7 (+0.171±0.004)`, `gb3_poiss` `3454.7 (-0.190±0.015)`. Best valid $|\Delta/\sigma|\le 0.25$ 8-param cuts: `grav` `0.16` (`831.1`) vs `0.20_0.16` (`817.6`, `1.017×`); `gb3` `0.18` (`746.6`) vs `0.20_0.18` (`744.7`, `1.003×`, monotone `1.003×`); `gb3_poiss` unconstrained `0.18` (`746.6`) vs `0.20_0.18` (`744.7`, **`1.003×`**, mock boot 90% CI `[1.003, 1.003]`, joint mock+cov 68% CI `[1.000, 1.006]`). Note the non-monotone peak at `k=0.10–0.14` (`+0.250` to `+0.368`) on `gb3_poiss` (monotone-prefix stops at `0.08` vs `0.20_0.12`, `1.436×`), proven in Sec. 5.4 to be a `max(1+\delta_g, 0)` void-rectification clipping artifact rather than pure Poisson shot noise.

### 5.2 Distinct Nonzero-$f_{\rm NL}$ PNG Suites & Nonlinear Signal Recovery (`pb_nonzero*_results_*.json`)

Using the 8-parameter model with flat priors on $(f_{\rm NL}, A_{\rm shot,0}, B_{\rm shot})$ on our distinct `FastPM(96^3)` PNG suites (`n_mock=64, n_cov=640` for $+50/+500$; `n_mock=16, n_cov=320` for $-50/-500$):

**Nonzero-$f_{\rm NL}$ cut validation (8-param flat, $\theta_{\rm true}$):**

| $k_{\max}$ | Local $+50$ `gb3_poiss` eq | Local $+50$ `gb3_poiss` $P(0.20)+B$ | Local $+50$ `gb3` eq | Equil $+500$ `gb3_poiss` eq | Equil $+500$ `gb3_poiss` $P(0.20)+B$ | Equil $+500$ `gb3` eq |
|---:|---:|---:|---:|---:|---:|---:|
| `0.06` | `127.9 (+0.086±0.015)` | `91.9 (+0.225±0.019)` | `127.9 (+0.000±0.003)` | `1732.1 (+0.098±0.020)` | `1622.7 (+0.125±0.019)` | `1732.1 (-0.006±0.004)` |
| `0.08` | `112.8 (-0.025±0.016)` | `82.2 (+0.138±0.019)` | `112.8 (+0.011±0.004)` | `1329.8 (+0.196±0.025)` | `1237.5 (+0.217±0.023)` | `1329.8 (-0.030±0.004)` |
| `0.10` | `83.2 (+0.021±0.020)` | `76.3 (+0.064±0.021)` | `83.2 (+0.005±0.004)` | `1166.6 (+0.304±0.028)` | `1044.2 (+0.305±0.026)` | `1166.6 (-0.054±0.006)` |
| `0.12` | `71.2 (-0.053±0.027)` | `69.8 (-0.020±0.026)` | `71.2 (+0.026±0.007)` | `1046.0 (+0.342±0.028)` | `975.8 (+0.330±0.026)` | `1046.0 (-0.053±0.006)` |
| `0.14` | `65.5 (-0.073±0.028)` | `64.3 (+0.019±0.029)` | `65.5 (+0.043±0.010)` | `916.3 (+0.460±0.024)` | `893.4 (+0.410±0.024)` | `916.3 (-0.056±0.008)` |
| `0.16` | `60.1 (+0.036±0.032)` | `58.7 (+0.138±0.034)` | `60.1 (-0.030±0.013)` | `789.0 (+0.352±0.025)` | `787.9 (+0.306±0.025)` | `789.0 (-0.010±0.008)` |
| `0.18` | **`54.7 (+0.174±0.034)`** | `53.1 (+0.306±0.035)` | **`54.7 (-0.209±0.016)`** | **`705.0 (+0.216±0.032)`** | **`704.2 (+0.175±0.032)`** | **`705.0 (+0.071±0.010)`** |

Best valid $|\Delta/\sigma|\le 0.25$ 8-param cuts (unconstrained): Local $+50$ `gb3_poiss`: `0.18` vs `0.18_0.18` (`54.7`, **`1.000×`**, monotone `1.000×`, 68% boot `[1.000, 1.000]`; `gb3` `1.000×`); Equil $+500$ `gb3_poiss`: `0.18` (`705.0`) vs `0.20_0.18` (`704.2`, **`1.001×`**, 68% boot `[1.001, 1.001]`; monotone stops at `0.08` vs `0.20_0.08`, `1.075×`; `gb3` `1.001×` both ways). Negative-$f_{\rm NL}$ suites (`-50`, `-500`): Local `-50` `gb3_poiss` gives `0.18` (`49.5`, $+0.197\pm 0.082\sigma$) vs `0.18_0.18` (**`1.000×`**, monotone `1.000×`, 68% boot `[1.000, 1.030]`); Equil `-500` `gb3_poiss` gives `0.18` (`651.8`, $+0.151\pm 0.076\sigma$) vs `0.18_0.18` (**`1.000×`**, 68% boot `[1.000, 1.000]`, monotone `1.164×` from `0.10` vs `0.18_0.10`).

**Direct 8-parameter nonlinear profile-likelihood signal recovery from $f_{\rm NL}=0$ (flat vs Andrews+2026 Gaussian $f_{\rm NL}$ prior):**

| Suite & Cut | Flat: `exact` rec. ($b/\sigma$) | Flat: `gb3` rec. ($b/\sigma$) | Flat: `gb3_poiss` $\hat f_{\rm NL}$ (rec., $b/\sigma$) | Gauss $f_{\rm NL}$ prior: `exact` rec. ($b/\sigma$) | Gauss $f_{\rm NL}$ prior: `gb3_poiss` $\hat f_{\rm NL}$ (rec., $b/\sigma$) |
|---|---:|---:|---:|---:|---:|
| Local $+50$ (`0.08_0.08`) | `100.0% (0.000)` | `102.5% (+0.011)` | `+47.2 (94.4%, -0.025±0.016)` | **`41.2% (-0.374)`** | `+19.5 (39.0%, -0.389)` |
| Local $+50$ (`0.14_0.14`) | `100.0% (0.000)` | `105.6% (+0.043)` | `+45.4 (90.7%, -0.072±0.028)` | **`68.8% (-0.274)`** | `+31.4 (62.9%, -0.329)` |
| Local $+50$ (`0.18_0.18`) | `100.0% (0.000)` | `76.3% (-0.208)` | **`+59.0 (117.9%, +0.172±0.033)`** | **`76.1% (-0.240)`** | `+45.8 (91.7%, -0.087)` |
| Local $-50$ (`0.18_0.18`) | `100.0% (0.000)` | `121.5% (-0.210)` | **`-40.6 (81.2%, +0.197±0.081)`** | **`80.9% (+0.222)`** | `-33.2 (66.4%, +0.398)` |
| Equil $+500$ (`0.08_0.08`) | `100.0% (0.000)` | `92.0% (-0.030)` | `+759.8 (152.0%, +0.201±0.024)` | **`35.4% (-0.401)`** | `+268.7 (53.7%, -0.285)` |
| Equil $+500$ (`0.14_0.14`) | `100.0% (0.000)` | `89.9% (-0.056)` | `+917.3 (183.5%, +0.474±0.024)` | **`54.0% (-0.338)`** | `+501.2 (100.2%, +0.002)` |
| Equil $+500$ (`0.18_0.18`) | `100.0% (0.000)` | `109.7% (+0.070)` | **`+662.9 (132.6%, +0.225±0.033)`** | **`66.6% (-0.288)`** | `+431.7 (86.3%, -0.115)` |
| Equil $+500$ (`0.20_0.18`) | `100.0% (0.000)` | `114.5% (+0.104)` | **`+630.6 (126.1%, +0.181±0.032)`** | **`66.7% (-0.288)`** | `+412.1 (82.4%, -0.149)` |
| Equil $-500$ (`0.18_0.18`) | `100.0% (0.000)` | `82.0% (+0.140)` | **`-392.2 (78.4%, +0.158±0.081)`** | **`70.1% (+0.273)`** | `-267.5 (53.5%, +0.413)` |

*(Under the Andrews+2026 Gaussian $f_{\rm NL}$ prior, accidental cancellation between negative prior shrinkage and positive clipping/Poisson bias at $+50/+500$ flips to constructive addition at $-50/-500$, producing $+0.398\sigma$ local and $+0.413\sigma$ equilateral bias at `0.18_0.18`.)*

### 5.3 Informative Prior Dependence on $(A_{\rm shot,0}, B_{\rm shot})$, Threshold Sweep, and Bootstrap Uncertainties

In standard EFTofLSS bispectrum analyses (Ivanov et al. 2022, `arXiv:2110.10161`; Philcox, Ivanov, Cabass et al. 2022, `arXiv:2206.02800v2`, Sec. 3.3), stochastic amplitudes are normalized to $1$ in the Poisson limit and marginalized under either flat priors (our primary choice, consistent with flat $f_{\rm NL}, b_{1L}, \ln P_\epsilon$) or physically motivated naturalness Gaussian priors $A_{\rm shot,0}, B_{\rm shot} \sim \mathcal{N}(1, \sigma_c^2)$ with $\sigma_c \sim 1\text{--}5$. Below we report the exact dependence of the `gb3_poiss` cutoff gain at $\tau=0.25$ on $\sigma_c$ for **Poisson-centered EFT priors** $\mathcal{N}(1, \sigma_c^2)$ across all four primary suites, alongside **zero-centered diagnostic priors** $\mathcal{N}(0, \sigma_c^2)$ (not physically justified for Poisson mocks, shown solely to connect the old 6-parameter omitted-shot-noise limit $\sigma_c=0$ continuously to the flat 8-parameter baseline):

**Gain $\sigma_{\rm matched}/\sigma_{\rm asym}$ vs. $(A_{\rm shot,0}, B_{\rm shot})$ prior width $\sigma_c$ (`gb3_poiss`, $\tau=0.25$, `ablations_*.json`):**

| $\sigma_c$ | Local $f_{\rm NL}=0$ $\mathcal{N}(1,\sigma_c^2)$ | Local $+50$ $\mathcal{N}(1,\sigma_c^2)$ | Equil $f_{\rm NL}=0$ $\mathcal{N}(1,\sigma_c^2)$ (uncon / mono) | Equil $+500$ $\mathcal{N}(1,\sigma_c^2)$ (uncon / mono) | Local $f_{\rm NL}=0$ $\mathcal{N}(0,\sigma_c^2)$ (diag.) | Equil $f_{\rm NL}=0$ $\mathcal{N}(0,\sigma_c^2)$ (diag.) |
|---:|---:|---:|---:|---:|---:|---:|
| `fixed` ($0$) | `1.085 (0.16/0.20_0.18)` | `1.098 (0.14/0.20_0.16)` | `1.186 / 1.186 (0.08/0.18_0.08)` | `1.076 / 1.076 (0.08/0.16_0.08)` | `1.296 (0.08/0.20_0.10)` | `1.198 (0.10/0.20_0.12)` |
| `0.1` | `1.019 (0.18/0.20_0.18)` | `1.153 (0.14/0.20_0.18)` | `1.186 / 1.186 (0.08/0.18_0.08)` | `1.076 / 1.076 (0.08/0.16_0.08)` | `1.295 (0.08/0.20_0.10)` | `1.197 (0.10/0.20_0.12)` |
| `0.2` | `1.021 (0.18/0.20_0.18)` | `1.026 (0.18/0.20_0.18)` | `1.186 / 1.186 (0.08/0.18_0.08)` | `1.076 / 1.076 (0.08/0.16_0.08)` | `1.294 (0.08/0.20_0.10)` | `1.196 (0.10/0.20_0.12)` |
| `0.3` | `1.021 (0.18/0.20_0.18)` | `1.027 (0.18/0.20_0.18)` | `1.186 / 1.186 (0.08/0.18_0.08)` | `1.076 / 1.076 (0.08/0.16_0.08)` | `1.293 (0.08/0.20_0.10)` | `1.195 (0.10/0.20_0.12)` |
| `0.5` | `1.022 (0.18/0.20_0.18)` | `1.027 (0.18/0.20_0.18)` | `1.185 / 1.185 (0.08/0.18_0.08)` | `1.076 / 1.076 (0.08/0.16_0.08)` | `1.022 (0.18/0.20_0.18)` | `1.102 (0.10/0.20_0.10)` |
| `1.0` | `1.022 (0.18/0.20_0.18)` | `1.000 (0.18/0.18_0.18)` | `1.182 / 1.182 (0.08/0.18_0.08)` | `1.074 / 1.074 (0.08/0.16_0.08)` | `1.022 (0.18/0.20_0.18)` | `1.182 (0.08/0.18_0.08)` |
| `2.0` | `1.000 (0.18/0.18_0.18)` | `1.000 (0.18/0.18_0.18)` | `1.178 / 1.178 (0.08/0.20_0.08)` | `1.070 / 1.070 (0.08/0.16_0.08)` | `1.024 (0.18/0.20_0.18)` | `1.178 (0.08/0.20_0.08)` |
| `5.0` | `1.000 (0.18/0.18_0.18)` | `1.000 (0.18/0.18_0.18)` | `1.000 / 1.175 (0.18/0.20_0.18)` | `1.067 / 1.067 (0.08/0.20_0.08)` | `1.000 (0.18/0.18_0.18)` | `1.000 (0.18/0.20_0.18)` |
| `10.0` | `1.000 (0.18/0.18_0.18)` | `1.000 (0.18/0.18_0.18)` | `1.002 / 1.175 (0.18/0.20_0.18)` | `1.878* / 1.068 (0.08/0.20_0.18)` | `1.000 (0.18/0.18_0.18)` | `1.002 (0.18/0.20_0.18)` |
| **`flat`** | **`1.000 (0.18/0.18_0.18)`** | **`1.000 (0.18/0.18_0.18)`** | **`1.003 / 1.436 (0.18/0.20_0.18)`** | **`1.001 / 1.075 (0.18/0.20_0.18)`** | **`1.000 (0.18/0.18_0.18)`** | **`1.003 (0.18/0.20_0.18)`** |

*(For local, unconstrained and monotone-prefix selection agree identically across the entire Poisson-centered range $\sigma_c\in[0,\infty]$. \*At $\sigma_c=10$ on equilateral $+500$, unconstrained `0.18_0.18` sits just past `0.25` while `0.20_0.18` stays valid, producing a non-monotone cliff `1.878`; monotone-prefix stays smoothly at `1.067–1.076` across all $\sigma_c$. As shown in Sec. 5.4, the `k=0.10–0.16` equilateral bump that holds $\sigma_c \le 2$ / monotone-prefix at `k=0.08` is driven by `max(1+\delta_g,0)` void-rectification clipping rather than pure Poisson shot noise.)*

**Individual-term 2D $(A_{\rm shot,0}, B_{\rm shot})$ role separation (`ablations_*.json`, `bstoch_2d_grid`, `fig6` Panel A):**
Separating the two stochastic bispectrum terms into 7-parameter single-term ablations (zero-centered, omitting the other term) reveals a clean physical division of labor across all six suites:
- **Local PNG (`f_NL=0` / `+50` / `-50`):** Freeing $B_{\rm shot}[P_1+P_2+P_3]/\bar{n}$ alone (which dominates squeezed triangles) reduces $k=0.18$ bias from `-3.10 / -3.26 / -2.13 sigma` to **`+0.03 / +0.07 / +0.08 sigma`** (`ratio = 1.022× / 1.000× / 1.000×`), whereas freeing $A_{\rm shot,0}/\bar{n}^2$ alone leaves `+0.33 / +0.21 / +0.34 sigma` (`1.029× / 1.000× / 1.008×`). Under Poisson-centered priors, freeing *either* amplitude collapses the fixed-Poisson gain (`1.085× / 1.098×`) to `1.000–1.022×`.
- **Equilateral PNG (`f_NL=0` / `+500` / `-500`):** The roles reverse cleanly — freeing **$A_{\rm shot,0}/\bar{n}^2$ alone** collapses $k=0.18$ bias from `+3.35 / +4.10 / +4.32 sigma` to **`-0.20 / -0.12 / -0.14 sigma`** (`ratio = 1.000×` on all three), whereas freeing $B_{\rm shot}$ alone leaves `+0.57 / +0.68 / +0.47 sigma` at `0.18` and caps matched cuts at `0.08` (`1.175× / 1.069× / 1.185×`). Under unequal Poisson-centered priors, `(A=flat, B=1)` reaches `0.18` (`1.000×`, `bs=+0.20` on $f_{\rm NL}=0$), whereas `(A=1, B=flat)` remains capped at `0.08` (`1.175×`, `bs=+0.42`).

**Threshold dependence & bootstrap convergence of the primary 8-parameter flat-prior gain (`gb3_poiss`):**
- **Threshold sweep $\tau\in[0.15, 0.50]$ (`f_NL=0` / nonzero):**
  - Local `f_NL=0`: `1.000` (`0.15`), `1.009` (`0.20`), **`1.000`** (`0.22–0.33`), `1.031` (`0.40–0.50`, `0.18/0.20_0.18`); monotone `1.000` (`0.15–0.33`) to `1.031` (`0.40–0.50`). Local $+50$: `1.024` (`0.15`), `1.000` (`0.20–0.30`), `1.031` (`0.35–0.50`).
  - Equilateral `f_NL=0` unconstrained: **`1.003`** across the entire range $\tau\in[0.15, 0.50]$ (monotone: `1.524` at `0.15`, `1.436` at `0.25`, `1.483` at `0.30`, `1.003` for $\tau \ge 0.40$). Equilateral $+500$ unconstrained: `1.068` (`0.15`), `1.888` (`0.20`, non-monotone `0.08/0.20_0.18`), **`1.001`** (`0.22–0.50`); monotone `1.003–1.254` (`0.15–0.40`), `1.001` (`0.50`).
- **Sample-size convergence ($n_{\rm mock}=32, 64, 96, 128$, `gb3_poiss`, $\tau=0.25$) & joint `(mock+cov)` bootstrap:**
  - Local $f_{\rm NL}=0$: point ratio is locked at **`1.000`** for all $n_{\rm mock}=32, 64, 96, 128$ (mock bootstrap 68% CI `[1.000, 1.000]`, 90% CI `[1.000, 1.024]` at $n=128$; 400-draw joint mock+cov bootstrap median **`1.000`**, 68% CI `[1.000, 1.016]`, 90% CI `[1.000, 1.026]`).
  - Equilateral $f_{\rm NL}=0$: point ratio is locked at **`1.003`** for all $n_{\rm mock}=32, 64, 96, 128$ (mock bootstrap 90% CI `[1.003, 1.003]`; 400-draw joint mock+cov bootstrap median **`1.002`**, 68% CI `[1.000, 1.006]`, 90% CI `[1.000, 1.009]`).

### 5.4 Diagnostic Checks: Void-Clipping Separation, Matched Poisson Covariance, Template Robustness, and Extended-$k$ Beyond $0.18\,h/\mathrm{Mpc}$ (`bstoch_diagnostics.json`)

1. **Component separation — void-rectification clipping vs. pure Poisson shot noise (`N_g=64^3, N_{\rm PM}=96^3, n_{\rm mock}=32, n_{\rm poiss}=16`, 8-param flat, matched $k_{\max}$):**
   Because the polynomial cubic-bias field reaches $1+\delta_g < 0$ in `12.77%` of $64^3$ cells (`13.35%` for 2LPT), clipping $\lambda = \bar{n}\Delta V\max(1+\delta_g, 0)$ raises the mean intensity to `1.03185`, suppressing high-$k$ $P(k)$ by $5\text{--}14\%$ and adding a deterministic non-Poisson rectification bispectrum (`gb3_clip` and `2lpt_clip`, with Gaussian noise). Separating this from the pure Poisson increment `poiss_only = gb3_poiss - gb3_clip` reveals:

   | $k_{\max}$ | Local `gb3` | Local `gb3_clip` | Local `poiss_only` | Equil `gb3` | Equil `gb3_clip` | Equil `gb3_poiss` | Equil `poiss_only` | Equil `2lpt_clip` |
   |---:|---:|---:|---:|---:|---:|---:|---:|---:|
   | `0.08` | `-0.006` | `+0.095` | `+0.010±0.022` | `-0.022` | `+0.146` | `+0.157` | `+0.012±0.021` | `+0.171` |
   | `0.10` | `-0.019` | `+0.135` | `+0.006±0.023` | `-0.030` | `+0.247` | `+0.254` | `+0.007±0.028` | `+0.259` |
   | `0.12` | `-0.018` | `+0.083` | `+0.014±0.029` | `-0.014` | `+0.303` | `+0.270` | `-0.033±0.029` | `+0.297` |
   | `0.14` | `-0.017` | `+0.025` | `-0.014±0.041` | `-0.025` | **`+0.406`** | `+0.359` | `-0.046±0.036` | **`+0.390`** |
   | `0.16` | `-0.123` | `+0.138` | `-0.057±0.049` | `+0.038` | `+0.288` | `+0.217` | `-0.071±0.030` | `+0.227` |
   | `0.18` | `-0.256` | `+0.249` | **`-0.023±0.051`** | `+0.143` | `+0.209` | `+0.090` | **`-0.118±0.038`** | `+0.059` |

   Thus, the two standard stochastic bispectrum terms absorb pure Poisson shot noise completely on local (`|poiss_only| <= 0.057 sigma`) and to $\le 0.12\sigma$ on equilateral (slight residual from the $5\text{--}14\%$ clipped-$P$ shape difference), while the entire intermediate-scale equilateral bump (`+0.36–0.41 sigma` at `k=0.14`) is caused by `max(1+\delta_g,0)` void clipping (`2lpt_clip = +0.390`).

2. **Matched Poisson-sampled 2LPT covariance (`n_cov=1000`, `N_g=64^3`, 8-param flat):**
   Using a 1000-box Poisson-sampled 2LPT covariance `C_poiss` in place of the Gaussian-noise covariance `C_gauss` leaves the near-unity cutoff gains intact:
   - Local `gb3_poiss`: matched `0.16` (`65.0`, $+0.144\pm 0.020\sigma$) vs. asym `0.18_0.16` (`63.9`, $+0.208\sigma$), gain **`1.017×`** (at `k=0.18`, $\sigma(C_p)=61.2$ vs $\sigma(C_g)=54.4$, Godambe `65.3`, bias $+0.276\pm 0.023\sigma$).
   - Equilateral `gb3_poiss`: matched `0.18` (`684.8`, $+0.110\pm 0.025\sigma$) vs. asym `0.20_0.18` (`681.7`, $+0.049\sigma$), gain **`1.005×`** (Godambe at `k=0.18`: `747.7` vs $\sigma(C_g)=746.6$).

3. **Stochastic template robustness (`ablations_*.json`, `f_NL=0`, `gb3_poiss`, flat priors):**
   - `P_det` (`P_model - 1/nbar`): local `1.0000×` (`54.4`, $+0.218$), equilateral `1.0026×` (`746.6`, $+0.147$).
   - `P_tot` (`P_model`): identical to machine precision (`1.0000×` / `1.0026×`) because $3/\bar{n}^2$ is absorbed by $A_{\rm shot,0}$.
   - `b1E^2 P_lin`: local `1.0227×` (`0.16` `58.9` vs `0.20_0.16` `57.6`; `0.18` sits at `54.2`, $+0.253\sigma$), equilateral `1.0023×` (`744.3`, $+0.157$).
   - `P_det + dP_det/dtheta / nbar` (adding parameter derivative of the Poisson $P/\bar{n}$ term to `D8`): local `1.0000×` (`47.9`, $+0.193$), equilateral `1.0029×` (`744.5`, $+0.155$).

4. **Extended-$k$ scale-cut test beyond $k_B=0.18\,h/\mathrm{Mpc}$ (`N_g=96^3, N_{\rm PM}=96^3, k_{\rm ic}=0.285, k_P\le 0.285, k_B\le 0.24$, $\Delta k_B=0.03$, `n_der=24, n_cov=600, n_mock=48, n_poiss=8`, $f_{\rm NL}=0$, 8-param flat):**
   Because baseline matched cuts reached our old `k_B=0.18` ceiling, we explicitly pushed to $k_P \le 0.285, k_B \le 0.24\,h/\mathrm{Mpc}$:
   - **Unclipped `gb3` (no clipping artifact):**
     - Local: matched reaches `0.24` (`54.0`, $-0.04\sigma$) vs. `0.27_0.24` (`53.8`, $+0.08\sigma$) $\rightarrow$ **`1.003×`** (monotone `1.003×`; `P_only` valid to `0.285` at `86.1`, $-0.08\sigma$).
     - Equilateral: matched genuinely breaks at `0.24` (`577.0`, $-0.32\sigma$) and caps at `0.21` (`664.2`, $-0.18\sigma$), while `P_only` stays unbiased (`+0.05\sigma`) to `0.285`; yet pushing $P$ to `0.27` (`P(0.27)+B(0.21)`) gives `662.5` ($-0.07\sigma$) $\rightarrow$ **`1.003×`** (monotone `0.24_0.21` `664.0`, **`1.000×`**). Thus, once $(A_{\rm shot,0}, B_{\rm shot})$ let $B(k_B)$ reach $k_B \approx 0.18\text{--}0.21$, $P(k_P)$ has already nearly saturated its bias-degeneracy-breaking leverage and asymmetric cuts do not restore large gains even when $B$ eventually fails at higher $k$.
   - **`gb3_poiss` (`frac_neg = 0.2266` on the finer $96^3$ grid):** Unconstrained selection again yields `1.000×` local (`0.24` `54.0`, $+0.20\sigma$) and `1.004×` equilateral (`0.24` `577.0`, $+0.08\sigma$ vs `0.27_0.24` `574.6`, $-0.12\sigma$), while the stronger void-clipping biases `P_only` from `k=0.12` onward (`+0.28..+0.52\sigma` local, `-0.32..-0.66\sigma` equilateral).

5. **Nearly clip-free ELG-like (`b1E=1.3`) Poisson-sampled control check (`run_lowclip_check.py` -> `lowclip_check.json`, `N_g=64^3, N_{\rm PM}=96^3, n_{\rm cov}=600, n_{\rm mock}=48, n_{\rm poiss}=16`):**
   Setting $(b_{1L}, b_{2L}, b_{K^2,L}, b_{3L}, b_{\delta K^2,L}) = (0.3, 0.2, -0.15, 0.4, -0.25)$ lowers the void-clipping fraction $10\times$ from `12.77%` to `1.24%` (`mean_pos = 1.00195`). Omitting $B_{\rm stoch}$ (6-param) still yields large apparent Poisson gains (`1.163×` local `0.08` vs `0.20_0.08`, `1.500×` equilateral `0.08` vs `0.20_0.14`). Once $(A_{\rm shot,0}, B_{\rm shot})$ are added:
   - **Equilateral (`gb3_poiss`):** the intermediate-scale bias bump vanishes completely (`+0.008, +0.016, +0.021, +0.053, +0.066, +0.057, +0.046 sigma` across `k=0.06..0.18`, SE `±0.034–0.051`), and **both unconstrained and monotone-prefix selection** agree identically across the entire Poisson-centered EFT prior range $\mathcal{N}(1,\sigma_c^2)$: `1.034×` (`fixed`), `1.017×` (`0.1`), `1.020×` (`0.5`), `1.024×` (`1.0`), `1.030×` (`2.0`), `1.034×` (`5.0`), and **`1.035×`** (`flat`: `0.18` `783.6` vs `0.20_0.18` `756.9`).
   - **Local (`gb3_poiss`):** bias stays monotone (`+0.069` to `-0.229±0.074` at `0.16`, crossing to `-0.350±0.084` at `0.18`), and **both unconstrained and monotone-prefix selection** stay within `1.000–1.018×` across the entire $\mathcal{N}(1,\sigma_c^2)$ range (`1.018×` at `fixed`/`0.1`, `1.003×` at `0.5`/`1.0`, **`1.000×`** at `2.0`/`5.0`/`flat`, `0.16` `133.5`). This independently confirms that the fiducial `b1E=2.0` equilateral bump at `k=0.10–0.16` is a void-clipping artifact rather than a Poisson shot-noise effect.

6. **Non-Poisson discrete-tracer stochasticity test (`run_nonpoisson_test.py` -> `nonpoisson_test.json`, `fig6` Panels B–C):**
   To test physical generality beyond exact Poisson noise and justify flat/wide priors on $(A_{\rm shot,0}, B_{\rm shot})$, we generated four discrete-count tracers on the same 48 nearly clip-free `FastPM(96^3)` (`b1E=1.3`, `frac_neg=1.24%`, 10 draws/box) fields using the exact analytic derivative $\partial P/\partial \ln P_\epsilon = 1/\bar{n}$ ($\partial B/\partial\ln P_\epsilon=0$): (i) `poiss` ($P_\epsilon\bar{n}=1.00$), (ii) local super-Poisson compound-Poisson satellites `sat_local` ($\mu_{\rm sat}=0.5, R_{\rm 1h}=0$; $P_\epsilon\bar{n}\approx 1.83$, $A_{\rm shot,0}\approx 2.06, B_{\rm shot}\approx 1.83$), (iii) finite-radius 1-halo displaced satellites `sat_1halo` ($\mu_{\rm sat}=0.5, R_{\rm 1h}=3.5\,h^{-1}\mathrm{Mpc}$; scale-dependent $(P-P_{\rm det})\bar{n}$ dropping from `+1.68` at `k=0.05` to `+1.21` at `k=0.19`), and (iv) exact-mean zero-peak-clipping sub-Poisson Erlang-2 thinning `sub_erlang` ($N=\lfloor(\mathrm{Poisson}(2\lambda)+\mathrm{Bern}(1/2))/2\rfloor$, $\mathbb{E}[N|\lambda]=\lambda$, $P_\epsilon\bar{n}\approx 0.60, B_{\rm shot}\approx 0.51, A_{\rm shot,0}\approx 0.25$). Comparing the 6p (no-$B_{\rm stoch}$), 8p (tree-level $A_{\rm shot,0}, B_{\rm shot}$ flat), and **10p** (adding the standard 1-loop EFT $k^2$-stochastic counterterms $\alpha_1 (k/k_{\rm NL})^2/\bar{n}$ in $P$ and $A_{\rm shot,1}(k_1^2+k_2^2+k_3^2)/(k_{\rm NL}^2\bar{n}^2)$ in $B$, $k_{\rm NL}=0.2$, flat) models:

   | Tracer (Shape) | 6p (`b18`, ratio) | 8p flat (`eq`, $\sigma$, `b18`, ratio) | 10p $+k^2$-stoch (`eq`, $\sigma$, `b18`, ratio) | Poiss-ctr $\mathcal{N}(1,\sigma_c^2)$ `b18` at $\sigma_c=$ `fixed / 0.5 / 1 / 5` |
   |---|---:|---:|---:|---:|
   | `poiss` (Local) | `-3.88`, `2.013×` | `0.18`, `118.3`, `-0.24±0.08`, **`1.000×`** | `0.18`, `137.7`, `-0.11±0.08`, `1.001×` | `-0.51 / -0.30 / -0.27 / -0.24` |
   | `sat_local` (Local) | `-9.91`, `2.013×` | `0.14`, `158.6`, `-0.33±0.11`, **`1.000×`** | `0.18`, `137.7`, `-0.21±0.11`, `1.001×` | **`-6.53 / -1.18 / -0.81 / -0.37`** |
   | `sat_1halo` (Local) | `-6.09`, `1.983×` | `0.12`, `193.6`, **`-0.55±0.08`**, `1.015×` | **`0.18`, `137.7`, `-0.21±0.08`, `1.001×`** | `-2.71 / -0.79 / -0.68 / -0.56` |
   | `sub_erlang` (Local) | `-1.95`, `1.145×` | `0.18`, `118.3`, `-0.18±0.06`, **`1.000×`** | `0.18`, `137.7`, `-0.06±0.07`, `1.001×` | **`+1.42 / -0.08 / -0.14 / -0.17`** |
   | `poiss` (Equil) | `+3.59`, `2.035×` | `0.18`, `783.7`, `-0.00±0.06`, **`1.036×`** | `0.18`, `901.9`, `-0.10±0.06`, `1.005×` | `+0.28 / +0.06 / +0.04 / -0.00` |
   | `sat_local` (Equil) | `+9.38`, `1.627×` | `0.18`, `783.7`, `-0.02±0.07`, **`1.036×`** | `0.18`, `901.9`, `-0.15±0.08`, `1.005×` | **`+6.06 / +0.79 / +0.42 / +0.01`** |
   | `sat_1halo` (Equil) | `+6.17`, `1.016×` | `0.10`, `1370.6`, **`+0.75±0.06`**, `1.000×` | **`0.18`, `901.9`, `+0.21±0.07`, `1.000×`** | `+2.86 / +0.97 / +0.86 / +0.76` |
   | `sub_erlang` (Equil) | `+1.83`, `1.070×` | `0.18`, `783.7`, `+0.08±0.05`, **`1.036×`** | `0.18`, `901.9`, `-0.04±0.05`, `1.005×` | **`-1.49 / -0.01 / +0.05 / +0.08`** |

   Two clear lessons emerge: (a) **Tight Poisson-centered priors ($\sigma_c \le 1\text{--}2$) are unsafe for realistic non-Poisson tracers**, inducing $-6.53$ to $+6.06\sigma$ biases on super-Poisson satellites (`sat_local`) and $\pm 1.4\text{--}1.5\sigma$ opposite-sign biases on sub-Poisson counts (`sub_erlang`), directly motivating flat or wide naturalness priors ($\sigma_c \ge 5$); and (b) when finite-radius 1-halo stochasticity (`sat_1halo`) breaks the 8-parameter tree-level stochastic model early (`k=0.12` local, `0.10` equilateral), asymmetric cuts still yield near-unity gains (`1.015×` / `1.000×`) because $k^2$-stochasticity also contaminates $P(k)$, whereas adding the two standard 1-loop $k^2$-stochastic counterterms (`10p`) restores matched `k=0.18` validity and tightens valid errors by **$1.41\times$** local (`193.6 -> 137.7`) and **$1.52\times$** equilateral (`1370.6 -> 901.9`).

7. **Full nonlinear 8-parameter $\chi^2$ verification of the linearised bias approximation (`run_nonlinear_8p_check.py` -> `nonlinear_8p_check.json`):**
   Minimizing the exact nonlinear 8-parameter posterior (re-evaluating the full 3D 2LPT forward model averaged over 24 paired white-noise seeds plus exact nonlinear $B_{\rm stoch}(\theta)$ with $P_g^{\rm det}(k;\theta)$ and analytic profiling over $(P_\epsilon, A_{\rm shot,0}, B_{\rm shot})$) on the saved $f_{\rm NL}=0$ `gb3_poiss` data vectors confirms the linearised Fisher/GLS bias approximation to within $\le 0.057\sigma$ on every cut and preserves every cut decision unchanged:
   - Local `gb3_poiss`: `0.14_0.14` `-0.0081` (lin) vs **`-0.0084`** (NL); `0.18_0.18` `+0.2180` vs **`+0.1816`** (valid, $\hat A_{\rm shot,0}=+3.76, \hat B_{\rm shot}=+0.75$); `0.20_0.18` `+0.3479` vs **`+0.2912`** (still invalid $>0.25$, confirming `1.000×`).
   - Equilateral `gb3_poiss`: `0.14_0.14` `+0.3681` vs **`+0.3345`** (confirms void-clipping bump nonlinearly); `0.18_0.18` `+0.1467` vs **`+0.1815`** (valid, $\hat A_{\rm shot,0}=+3.46, \hat B_{\rm shot}=+0.82$); `0.20_0.18` `+0.1025` vs **`+0.1303`** (valid, confirming `1.003×`). Notably, the shift $\hat A_{\rm shot,0}\approx 3.5\text{--}3.8$ (driven by absorbing high-$k$ cubic-bias and void-clipping residuals alongside the exact Poisson $+1$) explains directly why tight Poisson priors ($\sigma_c \le 2$) cannot absorb the equilateral residual while $\sigma_c \ge 5$ or flat priors do.

8. **Strictly positive Eulerian power-law bias test at fiducial high bias $b_{1E}\approx 2.0$ (`run_posbias_check.py` -> `posbias_check.json`):**
   To eliminate the `12.77%` void-clipping artifact while keeping the **exact fiducial high bias $b_{1E}\approx 2.0$** and testing an independent all-orders bias prescription (PATCHY/BORG-style $\rho_g(\mathbf{x})\propto\max(1+\delta_m^{\rm PM}(\mathbf{x}),0)^{1.77}$, `frac(rho_m<0)=0.13%`, 32 `FastPM(96^3)` boxes, 16 Poisson draws/box) against our fiducial 1000-box Lagrangian EFT model:
   - Omitting $B_{\rm stoch}$ (6p) again yields fake Poisson gains (`1.291×` local, `b18=-4.12 sigma`; `1.186×` equilateral, `b18=+5.35 sigma`).
   - Under the 8-parameter flat model, the **pure Poisson increment** (`plaw_poiss - plaw_gauss`) at $b_{1E}\approx 2.0$ is **statistically zero across every scale $k=0.06\text{--}0.18$**: local `+0.001±0.024` to **`-0.054±0.056 sigma`**, equilateral `+0.009±0.024` to **`-0.028±0.042 sigma`** (removing even the tiny `-0.118 sigma` clipped-$P$ residual seen on `gb3_poiss`).
   - Although the independent all-orders Eulerian power-law bias breaks the 2nd-order Lagrangian model earlier (`k=0.12–0.16` local, `k=0.06` equilateral, identically on `gauss` and `poiss`), asymmetric-to-matched cutoff gains under 8-parameter flat priors remain near unity: **`1.009×`** local (`1.000×` on `gauss`) and **`1.000×`** equilateral (both unconstrained and monotone, `gauss` and `poiss`, and `1.000–1.046×` across all Poisson-centered priors $\sigma_c\in[0,\infty]$).

### 5.5 Covariance, Composite-Operator, and Prior/Marginalization Ablations (`ablations_{local,equilateral}.json`)

All columns below use the **primary 8-parameter model** (flat priors on $f_{\rm NL}, A_{\rm shot,0}, B_{\rm shot}$), except `PB6 (no B_st)` (6-param ablation) and `Gauss f_NL (R)` (Andrews+2026 Gaussian $f_{\rm NL}$ prior on the 8-param model):

| Shape $(k_P, k_B)$ | `P` | `PB8` (`gb3 / poiss b/s`) | `PB6 (no B_st)` (`poiss`) | `no_cross` | `gauss` | `PB8+OC` (`gb3`) | `PB8+OC2` (`gb3`) | `Gauss f_NL (R)` | `fix Peps` | `fix b2,K2` | `unmarg` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Local `(0.08,0.08)` | `107.1` | `98.8 (-0.01/+0.08)` | `89.1 (-0.12)` | `85.0` | `72.2` | `71.1 (+0.02)` | `89.5 (-0.23)` | `70.3 (R=0.51)` | `91.1` | `98.5` | `42.9` |
| Local `(0.10,0.10)` | `91.5` | `80.9 (-0.02/+0.11)` | `74.4 (-0.30)` | `67.7` | `50.8` | `64.5 (+0.28)` | `76.3 (-0.35)` | `62.9 (R=0.60)` | `77.8` | `80.0` | `34.6` |
| Local `(0.14,0.14)` | `84.2` | `66.3 (-0.02/-0.01)` | `59.9 (-1.29)` | `55.9` | `31.1` | `61.2 (-0.17)` | `64.8 (-0.38)` | `55.3 (R=0.69)` | `64.2` | `64.0` | `29.4` |
| Local `(0.18,0.18)` | `80.1` | `54.4 (-0.26/+0.22)` | `51.3 (-3.10)` | `47.8` | `20.8` | `53.1 (+0.22)` | `53.9 (-0.15)` | `47.8 (R=0.77)` | `54.4` | `54.1` | `24.4` |
| Local `(0.20,0.18)` | `80.1` | `52.8 (-0.38/+0.35)` | `50.4 (-2.81)` | `46.5` | `19.7` | `51.9 (+0.14)` | `52.6 (-0.27)` | `46.7 (R=0.78)` | `52.8` | `52.3` | `23.0` |
| Equil `(0.08,0.08)` | `15073.3` | `1482.3 (-0.02/+0.16)` | `1309.3 (+0.00)` | `1471.2` | `1446.8` | `1213.8 (+0.18)` | `1217.6 (+0.20)` | `829.0 (R=0.31)` | `1463.3` | `1022.7` | `363.4` |
| Equil `(0.10,0.10)` | `7996.9` | `1292.4 (-0.04/+0.25)` | `1001.9 (+0.08)` | `1263.8` | `1231.8` | `859.6 (+0.72)` | `945.2 (+0.23)` | `790.9 (R=0.37)` | `1135.4` | `749.8` | `270.1` |
| Equil `(0.14,0.14)` | `4675.6` | `945.9 (-0.04/+0.37)` | `803.1 (+0.76)` | `938.0` | `881.7` | `831.8 (+0.17)` | `817.4 (+0.18)` | `687.2 (R=0.53)` | `924.8` | `554.4` | `197.9` |
| Equil `(0.18,0.18)` | `3575.7` | `746.6 (+0.13/+0.15)` | `656.2 (+3.35)` | `761.7` | `689.5` | `619.1 (+1.34)` | `706.0 (+0.41)` | `598.2 (R=0.64)` | `740.9` | `450.0` | `155.1` |
| Equil `(0.20,0.18)` | `3454.7` | `744.7 (+0.17/+0.10)` | `656.0 (+3.39)` | `754.9` | `683.8` | `619.4 (+1.34)` | `706.4 (+0.41)` | `597.3 (R=0.64)` | `740.7` | `450.1` | `147.1` |

Key physics: (i) adding $(A_{\rm shot,0}, B_{\rm shot})$ inflates $\sigma(f_{\rm NL})$ at `0.18_0.18` by only `+6.0%` local (`51.3 -> 54.4`) and `+13.8%` equilateral (`656.2 -> 746.6`) while cutting `gb3_poiss` bias by $14\times$ local and $23\times$ equilateral; (ii) omitting $\Sigma_{PB}$ and non-Gaussian $PP/BB$ underestimates local $\sigma$ by $62\%$ at `0.18_0.18` (`20.8` vs `54.4`), whereas on equilateral `(0.18,0.18)` $\Sigma_{PB}$ tightens $\sigma$ (`761.7 -> 746.6`); (iii) marginalizing $b_{2L}, b_{K^2,L}$ dominates equilateral (`450.0 -> 746.6`, $1.66\times$); (iv) adding $\mathrm{OC}_2$ tightens 8-param equilateral $\sigma$ by $13.6\%$ at `0.14` (`945.9 -> 817.4`, `gb3` $+0.18\sigma$) and $5.4\%$ at `0.18` (`746.6 -> 706.0`, `gb3` $+0.41\sigma$), with exact algebraic redundancy of $\mathrm{OC}_1$ in $B$ at $k_B=k_{\rm OC}=0.14$ (min correlation eig $-7.24\times 10^{-16}$).

### 5.6 Number-Density, $b_\phi$-Prior, and $b_\psi$ Ablations (`bonus_ablations.json`, 8-Param Flat, `N_pm=64^3, dkB=0.03`)

- **Number density $\bar{n}$ (`gb3_poiss`, shared $f_{\rm NL}=0$ mocks, matched $P+B$, 8-param vs. [6-param no-$B_{\rm stoch}$]):**
  - Local `k=0.06/0.09/0.12/0.15/0.18`:
    - $\bar{n}=10^{-4}$: `128.8(-0.00)/111.1(-0.19)/92.1(-0.01)/83.8(-0.45)/74.3(+0.11)` [6p: `-0.04/-0.64/-1.55/-3.31/-4.63`].
    - $\bar{n}=3\times 10^{-4}$: `114.6(+0.04)/101.1(-0.06)/83.7(+0.16)/76.7(-0.25)/65.4(+0.63)` [6p: `+0.03/-0.13/-0.35/-1.21/-2.03`].
    - $\bar{n}=10^{-3}$: `109.6(+0.09)/98.1(+0.00)/80.9(+0.17)/74.5(-0.20)/61.7(+0.83)` [6p: `+0.09/+0.06/-0.02/-0.50/-0.99`].
  - Equilateral `k=0.06/0.09/0.12/0.15/0.18`:
    - $\bar{n}=10^{-4}$: `3094.2(-0.02)/1749.2(+0.26)/1467.7(+0.11)/1161.1(+0.38)/999.4(-0.17)` [6p: `+0.05/-0.13/-0.35/+1.03/+4.29`].
    - $\bar{n}=3\times 10^{-4}$: `2648.8(+0.16)/1566.2(+0.25)/1200.0(+0.17)/921.8(+0.30)/749.4(-0.39)` [6p: `+0.16/+0.27/+0.49/+1.35/+2.35`].
    - $\bar{n}=10^{-3}$: `2507.0(+0.07)/1514.4(+0.26)/1112.3(+0.15)/850.3(+0.35)/654.8(-0.35)` [6p: `+0.07/+0.43/+0.81/+1.30/+1.59`].
  *(Marginalizing $(A_{\rm shot,0}, B_{\rm shot})$ completely removes the steep $1/\bar{n}^2$ shot-noise bias across all densities; at $\bar{n}=10^{-4}, k=0.18$, bias drops from `-4.63 -> +0.11 sigma` local and `+4.29 -> -0.17 sigma` equilateral, leaving only a nearly $\bar{n}$-independent `PM64` + void-clipping residual.)*
- **$b_\phi$ prior @ $f_{\rm NL}^{\rm loc}=50$ ($b_\phi^{\rm fid}=2.286$, 8-param flat $f_{\rm NL}$ / prior `100`):**
  - `0.14_0.14`: `fixed_univ` `58.9/50.7`, $\sigma(b_\phi)=0.5$: `59.4/51.0`, $1.0$: `61.0/52.1`, $2.0$: `66.5/55.4`, `flat_bphi`: `142.6/81.9` (**$2.42\times$** flat-prior loss; cf. `2410.18039`).
  - `0.18_0.10`: `66.1/55.3` $\to$ `235.4/92.1` ($3.56\times$); `0.18_0.18`: `49.0/44.0` $\to$ `105.6/72.6` ($2.16\times$).
- **Equilateral $b_\psi=1.0$ (`2511.14677`, 8-param flat $f_{\rm NL}$):** `PB8` shifts `1315->1368` (`0.12`), `971->989` (`0.15`), `739->708` (`0.18`).

---

## 6. 3D Correlator-Organized `SM-FLP` and Exact HMC `FLI` Benchmarks (Shared $f_{\rm NL}=0$ Mocks)

*(All mocks in Sec. 6 were generated with Gaussian initial conditions, $f_{\rm NL}=0$, so local and equilateral runs share identical mock data and differ only in the model.)*

### 6.1 Apples-to-Apples `N_g=48^3` `P+B` Baseline (`n48_pb_matched_{local,equilateral}.json`, $N_{\rm PM}=96^3$, 8-Param Flat)

| Shape | `kF=0.06` (`PB8_eq` / `P(0.14)+B8`) | `0.08` | `0.10` | `0.12` | `0.14` |
|---|---|---|---|---|---|
| Local (`gb3`, `poiss`) | `103.2 (-0.010, -0.017)` / `79.4 (-0.117, -0.036)` | `93.2 (+0.012, -0.080)` / `75.4 (-0.133, -0.150)` | `74.3 (-0.019, -0.124)` / `72.0 (-0.095, -0.223)` | `65.2 (-0.052, -0.136)` / `65.2 (-0.073, -0.168)` | `56.5 (-0.314, -0.368)` |
| Equil (`gb3`, `poiss`) | `1944.5 (-0.012, +0.154)` / `1664.1 (+0.206, +0.358)` | `1433.7 (-0.056, +0.210)` / `1217.5 (+0.206, +0.511)` | `1215.9 (-0.072, +0.168)` / `1079.7 (+0.193, +0.552)` | `1035.8 (-0.038, +0.247)` / `998.5 (+0.110, +0.458)` | `885.2 (+0.145, +0.608)` |

*(Compare 6-param no-$B_{\rm stoch}$ `gb3_poiss` at `kF=0.12/0.14`: local `-1.198 / -3.365` drops to `-0.136 / -0.368`; equilateral `+0.109 / +1.030` becomes `+0.247 / +0.608`.)*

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

*(On local `(0.06,0.04)`, `SM_expm` cuts raw self-bias $14\times$ and `J_00` $3.1\times$, while marginalized `P+wSM` [`65.8` flat / `55.5` Gauss] is statistically indistinguishable from `P_full` [`67.2` flat / `55.8` Gauss]; on equilateral, `P+wOM`/`P+wSM` reduce flat-prior error relative to $P$-only [`2109.8–3302.5` vs `4625.4`] while remaining far weaker than full `P(0.14)+B8(k_B)` [`1079.7–1664.1`]. Thus no 3D recovery competitive with full $P+B$ is claimed.)*

### 6.4 Exact 3D HMC vs MAP+Wiener-det & `N_g=32^3` Matched `P+B` (`n32_pb_matched_*.json`, `hmc_map_vs_exact_n32.json`)

Apples-to-apples `N_g=32^3, N_{\rm PM}=64^3` `P` and `P+B` baselines ($f_{\rm NL}=0$ shared mocks, **8-param flat**):
- Local: `kF=0.06`: `P=114.5`, `P+B8(14)=111.6` (`grav=-0.039, gb3=-0.040, poiss=+0.075`); `0.08`: `P=110.2`, `P+B8(24)=104.1` (`-0.030, -0.029, +0.016`); `0.095`: `P=102.9`, `P+B8(38)=92.3` (`-0.243, -0.245, -0.020`; vs 6-param `poiss=-0.894`).
- Equilateral: `kF=0.06`: `P=43091.0`, `P+B8(14)=1890.6` (`-0.038, -0.039, +0.189`); `0.08`: `P=13287.2`, `P+B8(24)=1341.9` (`-0.156, -0.169, +0.025`); `0.095`: `P=8443.2`, `P+B8(38)=1060.2` (`-0.070, -0.093, -0.031`; vs 6-param `poiss=-0.801`).

Exact 3D Yoshida IR-preconditioned HMC check (`run_hmc_map_vs_exact.py` $\to$ `hmc_map_vs_exact_n32.json`, $N=32^3, k_F=0.095, L=1000, z=0.5, P_\epsilon=3333.3$, 2 boxes, $f_{\rm NL}=0$, `n_burn=45, n_prod=65, eps=0.20, n_leap=3`, `acc=1.00`):

| Shape | `d_wiener_logdet` | `MAP` | `MAP + Wiener det` | `burn_end` | `rho1 / ESS` | Exact 3D Yoshida HMC ($\pm$ box SE) |
|---|---:|---:|---:|---:|---:|---:|
| Local | `-1.4639` | `+1.7086` | `+0.2447` | `+0.0251` | `0.39 / 28.6` | **`+0.0362 ± 0.0393`** |
| Equilateral | `0.0000` | `+0.0290` | `+0.0290` | `+0.0109` | `0.59 / 16.7` | **`+0.0042 ± 0.0011`** |

---

## 7. Weakest Step and `still_open`

- **Weakest step:** Our mocks are 3D `FastPM` dark-matter particle-mesh fields ($N_{\rm PM}=96^3$, finite $N_m=N_p$ force mesh with $2.8\text{--}8.0\%$ $P(k)$ softening at $k=0.09\text{--}0.17$ vs `PM128`, $r\ge 0.9963$) weighted by Lagrangian cubic bias ($b_{3L}=0.8, b_{\delta K^2,L}=-0.5$) and discrete cell Poisson counts on $\max(1+\delta_g,0)$ — **not** full TreePM N-body halo/galaxy catalogs with halo exclusion, assembly bias, or redshift-space fingers-of-god. In addition, `max(1+\delta_g,0)` void-rectification clips `12.77%` of $64^3$ cells (`22.66%` at $96^3$), introducing a non-Poisson intermediate-scale equilateral bias (`+0.36–0.46 sigma` at $k=0.10\text{--}0.16$) that causes unconstrained vs. monotone-prefix cut selection to diverge on equilateral `gb3_poiss`. Finally, full 3D HMC FLI is restricted to `N_g=32^3` ($k_F \le 0.095$, `n_boxes=2`), and the 3D `SM-FLP` test uses `N_g=48^3` ($k_P=0.14$, `f_NL=0`) with small `n_cov` (`14`/`24`) where marginalized `P+wSM` is indistinguishable from `P_full`.
- **Still open:**
  1. Direct evaluation of the valid-scale-cut $\sigma(f_{\rm NL}^{\rm FLI})/\sigma(f_{\rm NL}^{P+B})$ ratio on public TreePM N-body halo catalogs (Quijote-PNG, AbacusPNG) in both real and redshift space, for both local and equilateral PNG (requires Globus access / multi-core GPU HMC/LEFTfield).
  2. Full 3D HMC-based `FLI(k_F)` + `SM-FLP(k_F, k_S, k_P)` joint posterior sampling at $k_P \ge 0.20\,h/\mathrm{Mpc}$ with $N_g \ge 64^3$ and explicit Poisson / sub-Poisson likelihood (incorporating non-Gaussian shot-noise terms cleanly at the field level).
  3. Perturbative 1-loop/resummed modeling of $M(\delta_S)$ inside `SM-FLP` so that $\mu_{\rm SM}=E[s_{\rm SM}]$ vanishes naturally without score calibration at $k_S \gtrsim 0.04\,h/\mathrm{Mpc}$.

---

## 8. Reproduction Commands (<= 2 CPU cores, `<3.5 GB` RAM)

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
python3 verify_theory.py                               # ~5 s   -> verify_theory_results.json
python3 run_convergence.py                             # ~2.5 m -> fastpm_convergence.json
python3 run_pb_analysis.py --ng 64 --npm 96 --k-ic 0.195 --n-der 48 --n-cov 1000 --n-mock 128 --n-poiss 16 --workers 2  # ~14 m (or --postprocess-only ~5 s)
python3 run_nonzero_fnl_pb.py --ng 64 --npm 96 --k-ic 0.195 --n-der 32 --n-cov 640 --n-mock 64 --n-poiss 16 --fnl-local 50 --fnl-equil 500 --workers 2  # ~16 m (or --postprocess-only ~35 s)
python3 run_nonzero_fnl_pb.py --ng 64 --npm 96 --k-ic 0.195 --n-der 16 --n-cov 320 --n-mock 16 --n-poiss 16 --fnl-local -50 --fnl-equil -500 --workers 2 --tag neg  # ~5 m (or --postprocess-only ~20 s)
python3 run_ablations.py                               # ~20 s  -> ablations_{local,equilateral}.json
python3 run_bstoch_diagnostics.py --workers 2          # ~20 m  -> bstoch_diagnostics.json
python3 run_lowclip_check.py --workers 2               # ~6 m   -> lowclip_check.json
python3 run_nonpoisson_test.py --workers 2             # ~7 m   -> nonpoisson_test.json
python3 run_nonlinear_8p_check.py --workers 2          # ~1.5 m -> nonlinear_8p_check.json
python3 run_posbias_check.py --workers 2               # ~3 m   -> posbias_check.json
python3 run_bonus_ablations.py                         # ~11 m  -> bonus_ablations.json
python3 run_n32_matched_pb.py                          # ~3 m   -> n32_pb_matched_{local,equilateral}.json
python3 run_n48_matched_pb.py                          # ~7.5 m -> n48_pb_matched_{local,equilateral}.json
python3 -u run_sm_quick_final.py                       # ~28 m  -> sm_pure_n48_{local,equilateral}.json
python3 -u run_hmc_map_vs_exact.py                     # ~2.5 m -> hmc_map_vs_exact_n32.json
python3 make_figures.py                                # ~5 s   -> figures/*.png
```

Dependencies pinned in `requirements.txt` (`numpy==2.2.6`, `scipy==1.15.3`, `numba==0.61.2`, `matplotlib==3.10.8`).
