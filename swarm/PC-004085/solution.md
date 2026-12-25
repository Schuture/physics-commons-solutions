# PC-004085: How Much of Early Visual Feature Selection Can Be Attributed to Stimulus-Only Predictive Compression?

**Verdict: `partial`** — We establish exact analytical separation and rare-event omission theorems, run a strict zero-shot cross-species test of purely stimulus-statistics predictive compression (linear and nonlinear, no pre-selected salient variable) against real marmoset and mouse retinal ganglion cells (RGCs) on disjoint naturalistic movies, audit the salamander future-activity dataset of Durian et al. (2026), and verify the rare-event theorem in controlled 2D+t $1/f^2$ dynamic movies with independent motion and looming targets. Full resolution of the question on live dynamic natural movies with independent moving objects/predators, overcomplete recurrent spiking predictive-information networks, and recorded downstream animal behavior remains open.

---

## 1. Question and Prior-Art Positioning

**Open question (PC-004085).** Given a short history $X_p = (I_{t-L+1}, \dots, I_t)$ of a natural visual time series and a future target $X_f = I_{t+\Delta t}$ (horizon $\Delta t$), the **Predictive Information Bottleneck (PIB)** compresses $X_p \to Z$ to maximize $I(Z; X_f)$ subject to $I(Z; X_p) \le C$ (Lagrangian $I(Z; X_f) - \beta^{-1} I(Z; X_p)$) *without pre-selecting the salient scene variable*. Tested against real sensory responses and downstream features on independent naturalistic scenes, how much of early visual feature selection comes from prediction alone?

**Closest prior work (status as of Dec 25, 2026):**
- **Tkačik & Bialek (2014/2016)** [`arXiv:1412.8752`, metadata/abstract verified] formulate $I_{\text{pred}}(T) = 2S(T)-S(2T)$ for sensory coding, without solving feature selection on natural movies.
- **Palmer, Marre, Berry & Bialek (2015)** [`PMC4460449`, summary verified] benchmark predictive information in salamander RGCs on a *pre-selected* 1D stochastic bar trajectory, and for natural movies measure retinal-to-retinal predictability $I(R_t; R_{t+\Delta t})$.
- **Chalk, Marre & Tkačik (2018)** [`PMC5776796`, web-summary only; NCBI E-utilities returned an 87-byte rate-limit error JSON] unify efficient, sparse, and predictive coding in an IB framework showing past vs. future objectives shift selectivity/sparsity.
- **Młynarski et al. (2021)** [*Neuron* 109, 1227–1241; opened `2021_fiser2_SUPP.pdf`] unify normative optimality priors and statistical inference (note: the URL in `problems.json` points to this paper's header/abstract).
- **Karamanlis et al. (2025)** [*Nature* 637, 394–401; GIN `doi:10.12751/g-node.ejk8kx`, raw HDF5 data opened & analyzed] provide paired mammalian (marmoset and mouse) MEA recordings of classified RGCs under gaze-shifted natural movies (`running` and repeated `frozen`) and binary white noise.
- **Bojanek, Lefebvre, Salisbury, Marre & Palmer (2025/2026)** [*Vision Res.* 247, 108872; abstract verified] infer IB prediction horizons in axolotl RGCs, but on a synthetic stochastic moving bar (salient variable pre-selected).
- **Durian, Bojanek, Marre & Palmer (2026)** [*PNAS Nexus* 5(7), pgag224; `PMC13329666`, full XML opened; `multmovie_data.mat` analyzed] compress *salamander RGC activity* $\vec{\sigma}_t \to M_t$ maximizing $I(M_t; \vec{\sigma}_{t+\Delta t})$ — explicitly noting future *activity*, not future *stimulus*, is the target.
- **Taylor, Zenke, King & Harper (2026)** [*Nat. Commun.*; `PMC13650136`, full XML opened] train an overcomplete ($N=400$ units on $20\times 20$ patches) recurrent LIF retinal model on natural movies to minimize *pixel MSE* at $T_{\text{off}}=128\text{ ms}$ with a metabolic L1 penalty, outperforming $T_{\text{off}}=0$ on cross-species RGC $\mathrm{CC}_{\mathrm{norm}}$ (peak $T_{\text{off}}=56\text{--}128\text{ ms}$), without testing low-rank mutual-information PIB vs. MSE-RRR vs. spatiotemporal past compression or rare-event limits.
- **Virgili & Marre (2025/2026)** [*Vision Res.*; `arXiv:2509.00939`, full PDF opened] identify behavioral relevance, rare critical events, non-uniqueness of high-dimensional optima, and species-specific gaze statistics as unresolved limits of stimulus-only normative theories.

**What this work adds.** (1) Exact analytical separation theorems distinguishing Gaussian-PIB (CCA), MSE-RRR, Past-PCA, and Past-IB, plus exact linear and skewness-tightened nonlinear omission bounds for rare behaviorally salient events. (2) A leak-free zero-shot benchmark on **two mammalian species** (marmoset primate and mouse rodent, $n=45$ held-out RGCs each) comparing 9 stimulus-only linear and nonlinear encoders on disjoint naturalistic movies, including white-noise STA subspace geometry, cell-type dissociation, causal mechanism ablations, target-definition ablations, convergence checks, and matched-locality behavioral probes. (3) Controlled 2D+t $1/f^2$ dynamic movies with independent moving objects and rare looming targets. (4) Direct cross-trial and activity-vs.-stimulus audits uniting Durian et al. (2026) with stimulus-only PIB.

---

## 2. Exact Analytical Results (`theory_bounds.py`, `theory_results.json`)

### Theorem 1 — Exact Gaussian PIB vs. Past-PCA vs. Past-IB vs. MSE-RRR
For jointly Gaussian $(X_p, X_f) \in \mathbb{R}^{d_p} \times \mathbb{R}^{d_f}$ with covariances $\Sigma_{pp}, \Sigma_{ff}, \Sigma_{pf}$, the global maximum of $I(Z; X_f) - \beta^{-1} I(Z; X_p)$ over all stochastic encoders $p(Z|X_p)$ (Chechik et al., 2005) is achieved by a linear-Gaussian channel projecting onto the left canonical vectors $W_{\text{PIB}} = U^\top \Sigma_{pp}^{-1/2}$ of $M = \Sigma_{pp}^{-1/2}\Sigma_{pf}\Sigma_{ff}^{-1/2} = U \operatorname{diag}(\rho_i) V^\top$, with per-mode SNR fraction
$$u_i^* = \begin{cases} \dfrac{\beta\rho_i^2 - 1}{\rho_i^2(\beta - 1)}, & \rho_i^2 > 1/\beta, \\ 0, & \rho_i^2 \le 1/\beta, \end{cases}$$
yielding $I(Z; X_p) = -\tfrac{1}{2}\sum_i \log_2(1-u_i^*)$ and $I(Z; X_f) = -\tfrac{1}{2}\sum_i \log_2(1-\rho_i^2 u_i^*)$.
- **Numerical check vs. unconstrained BFGS** ($d_p=6, d_f=5, \beta=4.0$, 4 active modes): exact Lagrangian $= 2.947404373315$ bits, BFGS $= 2.947404373321$ bits (`abs_diff = 6.65e-12` bits).
- **Mode-selection divergence on $1/f^2$ natural spatiotemporal fields.** With spatial power $S(k) \propto (k^2+k_0^2)^{-\alpha/2}$ ($\alpha=2, k_0=0.05$), white sensor noise $\sigma_n^2=10^{-3}$, horizon $\Delta t=0.1$, and stochastic advective-diffusive correlation $\tilde{C}(k,\Delta t)=\exp(-\frac{1}{2}k^2\sigma_v^2\Delta t^2 - (\gamma_0+Dk^2)\Delta t)$ ($\sigma_v=0.35, \gamma_0=0.5, D=0.3$, unclipped grid $k\in[0.0005,4.0]$):
  - **Past-PCA variance** $S(k)$: $k_{1/2} = 0.0495$ (strongly low-pass).
  - **MSE-RRR** (linear limit of pixel-MSE temporal prediction) $S(k)^2 \tilde{C}^2 / (S+\sigma_n^2)$: $k_{1/2} = 0.0495$ (relative score drops to $0.89\%$ at $k=0.5$ and $0.17\%$ at $k=1.0$).
  - **Gaussian-PIB (CCA)** $\rho^2(k) = \frac{S(k)}{S(k)+\sigma_n^2}\tilde{C}^2$: **$k_{1/2} = 1.3927$** (**28.1× wider** bandwidth than MSE-RRR at $(k_0=0.05, \sigma_n^2=10^{-3}, \Delta t=0.1)$; $\rho^2=0.809$ at $k=0.5$, $0.608$ at $k=1.0$). For coherent drift with $L\ge 2$ frames and acceleration noise $\sigma_a=15$, the ratio is **31.5×** ($k_{1/2}=1.5597$ vs. $0.0495$).
  - **IR-cutoff sensitivity** (holding $\sigma_n^2=10^{-3}, \Delta t=0.1$): $k_0 = 0.005 \to 35.22\times$ ($k_{1/2}=0.1585$ vs. $0.0045$); $k_0 = 0.05 \to 28.13\times$; $k_0 = 0.20 \to 14.47\times$ ($k_{1/2}=2.8729$ vs. $0.1985$). Thus the bandwidth ratio depends directly on the IR cutoff $k_0$.
  - **Past-IB SNR** $S(k)/(S(k)+\sigma_n^2)$: $k_{1/2} = 1.5817$ (1.14× wider than PIB — retains fast-dephasing non-predictive high-$k$ modes; at $k=2.0$, Past-IB $=0.384$ vs. PIB $=0.272$).
  - **Invariance / non-uniqueness:** Because $\rho_i$ is invariant under any invertible linear transformation of $X_f$, Gaussian-PIB cannot distinguish task-weighted combinations within near-degenerate $\rho_i \approx 1$ bands.

### Theorem 2 — Exact Rare-Event Omission Bounds for Stimulus-Only PIB
Let the environment be a mixture $P = (1-\epsilon)P_0 + \epsilon P_1$ where $P_1$ is a rare behaviorally critical event (e.g., predator) with probability $\epsilon \ll 1$ and arbitrarily high downstream utility $V$.
1. **Linear fixed-rank-$K$ Gaussian-PIB (orthogonal rare mode, variance $s_r^2$, predictability $\rho_r$, sensor noise $\sigma_n^2 > 0$).** The mixture covariance is block-diagonal with exact rare-mode canonical correlation
   $$\rho_{\mathrm{mix}}(\epsilon) = \frac{\epsilon \rho_r s_r^2}{\epsilon s_r^2 + \sigma_n^2} \xrightarrow{\epsilon\to 0} 0.$$
   Hence the rare mode is **provably excluded** from the top-$K$ bottleneck whenever $\rho_{\mathrm{mix}}(\epsilon) < \rho_K$, i.e.
   $$\epsilon < \epsilon^* = \frac{\sigma_n^2 \rho_K}{s_r^2 (\rho_r - \rho_K)}.$$
   For background $\rho_{\mathrm{bg}}=[0.85,0.72,0.58,0.42]$, $\sigma_n^2=0.05$, $s_r^2=1$, $K=3$ ($\rho_K=0.5524$), even a **99%-predictable** rare event ($\rho_r=0.99$) is dropped for **$\epsilon < \epsilon^* = 0.0631$**. Verified by exact matrix CCA sweep and $N=50{,}000$ Monte Carlo ($\epsilon=0.01$: top-$K$ rare loading $0.0544$, dropped; $\epsilon=0.20$: loading $1.9554$, selected). If instead the rare event introduces a **mean shift** $\mu_r$ (e.g., a large dark shadow, $\mu_r=3$), $\mathrm{Var}_{\mathrm{mix}}(X_p) = \epsilon(1-\epsilon)\mu_r^2 + \sigma_n^2$, shifting the threshold down to $\epsilon^*_{\mathrm{shift}} = 0.00706$ (survives ~9× lower rarity).
2. **Unrestricted nonlinear PIB (rare binary event $E\sim\mathrm{Bern}(\epsilon)$, future flip noise $r$).** Over *all* binary encoders $p(Z|E)$ (including asymmetric channels; Anantharam, Gohari, Kamath & Nair 2013; Polyanskiy & Wu 2017), the exact KL strong data processing coefficient is
   $$\eta_{\mathrm{KL}}(\mathrm{Bern}(\epsilon), \mathrm{BSC}(r)) = \sup_{q \in [0,1],\, q \ne \epsilon} \frac{D_{\mathrm{KL}}(q * r \,\|\, p_f)}{D_{\mathrm{KL}}(q \,\|\, \epsilon)} < (1-2r)^2,$$
   where $q * r = q(1-r)+(1-q)r$ and $p_f = \epsilon * r$. For $\epsilon=0.01, r=0.30$: the **true unrestricted supremum** is **$\eta_{\mathrm{KL}} = 0.072104$** (at $q^*=0.9901$), giving **$\beta_{\mathrm{drop}}^{\mathrm{unrestricted}} = 13.8688$** (asymmetric Z-channel limit $b=0, a\to 0$: $D_{\mathrm{KL}}(1-r\|p_f)/\log_2(1/\epsilon) = 0.071955 \to 13.8975$), strictly tighter than the input-independent BSC bound $(1-2r)^2 = 0.16$. Thus **any** unconstrained nonlinear PIB with $\beta < 13.8688$ drops $E$ completely regardless of behavioral utility $V$.
   - *Symmetric-BSC special case and asymmetric counterexample:* Restricting to **symmetric BSC encoders** $Z = E \oplus \mathrm{Bern}(\alpha)$ gives the strictly smaller ratio $[H_2(p_f)-H_2(r)]/H_2(\epsilon) = 0.059841$ (at $\alpha=0$; $\alpha\to 0.5$ Fisher limit $=0.007486$), i.e., $\beta_{\mathrm{drop}}^{\mathrm{sym\,BSC}} = 16.7109$. That tighter threshold does **not** hold for asymmetric channels: at $\beta = 15.0 < 16.7109$, the Z-channel ($P(Z=1|E=1)=0.05, P(Z=1|E=0)=0$) achieves $I(Z;E)=3.3401\times 10^{-3}$ bits, $I(Z;X_f)=2.3916\times 10^{-4}$ bits, ratio $= 0.071604$, and strictly positive Lagrangian $I(Z;X_f) - I(Z;E)/15 = +1.6492\times 10^{-5}$ bits $> 0$.

---

## 3. Zero-Shot Mammalian Retina Benchmark (`run_retina_pib.py`)

**Datasets & exact coordinate alignment.** From Karamanlis et al. (2025) GIN `doi:10.12751/g-node.ejk8kx`:
- **Marmoset** (`20220208_60MEA_marmoset_right_n1`): 85 Hz, 2.5 μm/px, 179 RGCs (`ON/OFF parasol`, `ON/OFF midget`), 308 disjoint `running` scenes (98,600 frames) for training, 22 disjoint `frozen` scenes × 30 trials (1,870 frames, median $\mathrm{CC}_{\max}=0.8932$ across eval $n=45$) for testing.
- **Mouse** (`20210115_252MEA_mouse_left_half_ventral`): 75 Hz, 7.5 μm/px, 121 RGCs (`Sustained/Transient ON/OFF alpha`), 300 disjoint `running` scenes (84,000 frames) for training, 25 disjoint `frozen` scenes × 32 trials (1,875 frames, median $\mathrm{CC}_{\max}=0.9150$ across eval $n=45$) for testing.
- **Exact white-noise STAs** reconstructed bit-for-bit using `gen_wn.c` (matching `recreateBinaryWhiteNoiseStimulus.cpp`, seed `-10000`) and verified against `fixationmovie` luminance (`y_scr = 600 - spaceVecY`, zero spatial offset `dx=0, dy=0`: marmoset cell 16 $r=+0.810$, cell 151 $r=+0.788$, cell 58 $r=+0.750$, cell 68 $r=+0.678$; mouse cell 24 $r=+0.645$, cell 84 $r=+0.589$, cell 61 $r=+0.561$).
- **Zero-leakage protocol.** All 9 compression encoders train strictly on random within-scene local patches from `running` ($G=6\times 6$ covering 240 μm marmoset / 360 μm mouse; $L=8$ frames = 94.1 ms / 106.7 ms; $d_p=288, d_f=36$; $N=40{,}000$; global training z-score only; main horizon $\Delta t=6$ frames = 70.6 ms / 80.0 ms). Zero neural data and zero salient labels touch encoder training. Evaluation uses 5-fold **scene-blocked** CV Ridge+ReLU (LN) readouts on `frozen`, normalized by exact Schoppe et al. (2016) $\mathrm{CC}_{\max}$. Nonlinear encoders share an identical MLP architecture (`288->128->64->K`, LayerNorm, GELU, 10 epochs); `NL-PIB` maximizes InfoNCE ($B=256$) minus $\beta^{-1}\mathrm{KL}(q(Z|X_p)\|\mathcal{N}(0,I))$.

### 3.1 Main Cross-Species Results ($K=8$, matched linear channel rate $26.633\text{ bits}$ at $\sigma_0=0.1$)

| Encoder ($K=8$, `running`-only) | Marmoset $\mathrm{CC}_{\mathrm{norm}}$ (LN, $n=45$) | Mouse $\mathrm{CC}_{\mathrm{norm}}$ (LN, $n=45$) | Marmoset STA Energy | Mouse STA Energy |
|---|---:|---:|---:|---:|
| `Oracle` full $X_p$ ($d_p=288$) | `0.6499 ± 0.0290` | `0.6395 ± 0.0259` | 1.0000 | 1.0000 |
| `Past-PCA` ($\Delta t=0$) | **`0.5693 ± 0.0331`** | **`0.5963 ± 0.0279`** | **`0.2077 ± 0.0104`** | **`0.3140 ± 0.0080`** |
| `NL-AE` ($\Delta t=0$, reconstruct $X_p$) | `0.4902 ± 0.0364` | **`0.5997 ± 0.0265`** *(edges Past-PCA)* | — | — |
| `Random` orthogonal ($K/d_p=0.0278$) | `0.4822 ± 0.0295` | `0.4956 ± 0.0285` | `0.0226 ± 0.0013` | `0.0229 ± 0.0012` |
| `NL-MSE` ($\Delta t=6$, Taylor-style) | `0.4285 ± 0.0355` | `0.4892 ± 0.0305` | — | — |
| `MSE-RRR` ($\Delta t=6$, linear) | `0.4195 ± 0.0366` | `0.4867 ± 0.0313` | `0.0229 ± 0.0017` | `0.0167 ± 0.0009` |
| `Gaussian-PIB` ($\Delta t=1$, 12–13 ms) | `0.4044 ± 0.0387` | `0.4634 ± 0.0315` | `0.0229 ± 0.0016` | `0.0161 ± 0.0009` |
| `Gaussian-PIB` ($\Delta t=6$, 71–80 ms) | **`0.4029 ± 0.0372`** | **`0.4819 ± 0.0312`** | **`0.0196 ± 0.0014`** | **`0.0168 ± 0.0009`** |
| `Gaussian-PIB` ($\Delta t=12$, 141–160 ms) | `0.3999 ± 0.0341` | `0.4918 ± 0.0305` | `0.0173 ± 0.0013` | `0.0150 ± 0.0009` |
| `NL-PIB` ($\beta=2$, InfoNCE+KL, *not rate-matched*†) | `0.3426 ± 0.0342` | `0.4490 ± 0.0289` | — | — |
| `NL-PIB` ($\beta=8$, InfoNCE+KL, *not rate-matched*†) | `0.2848 ± 0.0282` | `0.4246 ± 0.0234` | — | — |
| `Shuffled-PIB` (time-permuted control) | `0.0968 ± 0.0249` | `0.0401 ± 0.0081` | `0.0078 ± 0.0005` | `0.0081 ± 0.0004` |

†*`NL-PIB` caveat:* `NL-PIB` is an **un-rate-matched, under-converged InfoNCE baseline** (not the converged nonlinear-PIB optimum): batch size $B=256$ caps $I_{\mathrm{NCE}} \le \log_2 256 = 8$ bits, and achieved rates differ widely from the 26.633-bit linear rate — marmoset $K=8$ `nl_pib_b2`: $I_{\mathrm{NCE}}=0.987, I_{\mathrm{KL}}=1.648$ bits; `nl_pib_b8`: $3.834 / 10.456$ bits (lower $\mathrm{CC}_{\mathrm{norm}}$ than `b2`, reversed at $K=16$: `0.3631` vs. `0.3551`); mouse $K=8$ `nl_pib_b2` partially collapses to $I_{\mathrm{NCE}}=0.345, I_{\mathrm{KL}}=0.570$ bits (`b8`: `2.479 / 7.790` bits).

**Paired tests ($K=8$, across $n=45$ cells from 1 retina/session sharing the same 22 marmoset / 25 mouse `frozen` scenes — cells are not statistically independent):**
- `Gaussian-PIB` vs `Past-PCA`: marmoset `Δ = -0.1664 ± 0.0271` (5/45 positive, Wilcoxon `p = 1.59e-9`); mouse `Δ = -0.1143 ± 0.0081` (**0/45 positive**, Wilcoxon `p = 5.68e-14`).
- `Gaussian-PIB` vs `MSE-RRR`: marmoset `Δ = -0.0166 ± 0.0079` (`p = 0.0605`); mouse `Δ = -0.0048 ± 0.0020` (`p = 0.0079`). Consistent with Theorem 1, `Gaussian-PIB` picks higher spatial frequencies (`k_centroid = 0.464` vs. `0.380` marmoset at $\Delta t=6$), which yields *slightly weaker* alignment with RGC spatial integration.
- `Oracle` full $X_p$ vs `Gaussian-PIB`: marmoset `+0.2470 ± 0.0320` (`p = 7.79e-12`); mouse `+0.1576 ± 0.0138` (`p = 1.14e-13`).
- `Random` **beats** `Gaussian-PIB` in both species (`0.4822` vs `0.4029` marmoset; `0.4956` vs `0.4819` mouse; also at $K=32$ marmoset: `0.5847` vs `0.3637`), and `Shuffled-PIB` ties `Gaussian-PIB` on marmoset `OFF parasol` (`0.2212` vs `0.2207`), because boundary collapse discards lags $t-7\dots t-1$ while isotropic Ridge dilutes high-$k$ whitened modes at larger $K$.
- Same ranking persists **within-scene** (excluding image cuts): marmoset `Past-PCA 0.5528`, `Gaussian-PIB 0.3950`, `MSE-RRR 0.4144`; mouse `Past-PCA 0.5960`, `Gaussian-PIB 0.4934`, `MSE-RRR 0.4997`. Also persists at **$K=16$ and $K=32$** (mouse $K=16$ STA: `Past-PCA 0.4546` vs. `Gaussian-PIB 0.0356`; note mouse `NL-AE` `0.5997` slightly edges `Past-PCA` `0.5963` at $K=8$).

### 3.2 Strong Cell-Type Dissociation ($K=8$, Fig. 2C–D)
- **Marmoset:** Sustained `OFF midget` ($n=17$): `Past-PCA 0.7020`, `MSE-RRR 0.6501`, `Gaussian-PIB 0.6423` (near parity — reaches `0.7053` for PIB vs. `0.7028` for PCA at $\sigma_n=1.0$, lag=2). Transient **`OFF parasol`** ($n=12$): `Past-PCA 0.5635` vs. `Gaussian-PIB 0.2207` (`MSE-RRR 0.2370`); **`ON parasol`** ($n=3$): `Past-PCA 0.5592` vs. `Gaussian-PIB 0.2018` (`>60%` drop!).
- **Mouse:** `Sustained ONα` ($n=14$): `Past-PCA 0.7090` vs. `PIB 0.6114`; `Sustained OFFα` ($n=12$): `0.6876` vs. `0.5865`; **`Transient OFFα`** ($n=4$): `0.3087` vs. `0.1672` (at $L=12$: `Past-PCA 0.6356` vs. **`PIB 0.2171`**, nearly **3×** higher!).

---

## 4. Causal Mechanism, Ablations & Convergence

### 4.1 Why Stimulus-Only Prediction Fails: Markov Boundary Collapse (`marmoset_ablations.json`)
On held-out `running` validation patches at $\Delta t=6$, `Gaussian-PIB` and `MSE-RRR` genuinely beat `Past-PCA` at **predicting future frames** (marmoset: `I_xf = 5.634 / 5.754` vs. `4.164` bits; mouse: `2.567 / 2.579` vs. `2.155` bits). Yet they place **91–97%** of their filter energy on the single most recent boundary frame (`recency_idx`: marmoset `0.921` at $\Delta t=6$, `0.964` at $\Delta t=1$; mouse `0.963` at $\Delta t=1$), producing nearly monophasic spatial filters (`biphasic_idx = 0.04–0.15` at $\Delta t\le 8$, jumping to `0.669–0.751` only at long horizons $\Delta t=282\text{--}320\text{ ms}$). Direct single-frame controls confirm they match **1-frame spatial PCA**:
- `spatial_pca_lag0_only` ($K=8$): `0.4076 ± 0.0381`; `spatial_pca_lag3_only`: `0.4199 ± 0.0433` — statistically indistinguishable from full-window `Gaussian-PIB` (`0.4029 ± 0.0372`) and `MSE-RRR` (`0.4195 ± 0.0366`).
- **Causal lag alignment (`Z(t - lag) -> R(t)`):** Shifts lift all models slightly at `lag=2` (`23.5 ms`), leaving the full gap intact: `Past-PCA 0.6073`, `MSE-RRR 0.4466`, `Gaussian-PIB 0.4315` (`OFF parasol`: `0.5908` vs. `0.2337`).
- **Photoreceptor noise ($\sigma_n = 0 \to 2.0$):** Increasing input noise lowers PIB `k_centroid` (`0.445 → 0.282`) and `recency_idx` (`0.929 → 0.724`), boosting PIB white-noise STA energy **8.2×** (`0.0196 → 0.1607`, toward `Past-PCA 0.2077`), *yet* total $\mathrm{CC}_{\mathrm{norm}}$ plateaus (`0.403 → 0.428 → 0.421`) and `OFF parasol` *worsens* (`0.221 → 0.189`). Thus, low-frequency spatial RF resemblance in noisy predictive models arises largely from the noise prior, while noise suppresses transient temporal derivatives even further.
- **Regularization note:** On `running` validation split at $\Delta t=6$, increasing `reg_frac` from `1e-5` to `0.1` raised PIB `val_I_xf_bits` from `5.6323` to `5.7338` (converging to `MSE-RRR 5.7362`), showing modest finite-scene covariance overfitting across the 308 correlated images in unregularized CCA.

### 4.2 Convergence & Target-Definition Ablations (`*_convergence_controls.json`, Fig. 3B)
| Config | Marm. STA (PCA/PIB) | Marm. $\mathrm{CC}_n$ (PCA/RRR/PIB/Orc) | Marm. `OFF parasol` (PCA/PIB) | Mouse STA (PCA/PIB) | Mouse $\mathrm{CC}_n$ (PCA/RRR/PIB/Orc) |
|---|---:|---:|---:|---:|---:|
| `G=6, L=8, N=40k` | 0.224 / 0.024 | 0.615 / 0.479 / 0.464 / 0.683 | 0.589 / 0.217 | 0.348 / 0.015 | 0.618 / 0.523 / 0.517 / 0.653 |
| `G=6, L=8, N=80k` | 0.215 / 0.023 | 0.547 / 0.475 / 0.469 / 0.683 | 0.373 / 0.216 | 0.348 / 0.018 | 0.617 / 0.523 / 0.520 / 0.653 |
| `G=8, L=8, N=40k` | 0.285 / 0.015 | 0.464 / 0.478 / 0.449 / 0.674 | 0.121 / 0.206 | 0.342 / 0.007 | 0.618 / 0.521 / 0.515 / 0.647 |
| `G=6, L=12, N=40k` | 0.137 / 0.020 | 0.641 / 0.488 / 0.476 / 0.719 | 0.642 / 0.237 | 0.197 / 0.011 | 0.654 / 0.516 / 0.513 / 0.711 |

- **Crucial convergence finding:** `Gaussian-PIB` and `MSE-RRR` are rock-solid converged across spatial resolution ($G=6\to 8$ at fixed physical patch size), temporal window ($L=8\to 12$), and sample count ($N=40\text{k}\to 80\text{k}$) in both species. By contrast, in marmoset `Past-PCA` ($K=8$), near-degenerate eigenvalues around PC #6–#8 toggle a temporal-change mode in/out of the top-8 subspace — notably at `G=8, L=8`, marmoset `Past-PCA` (`0.4641`) drops slightly *below* `MSE-RRR` (`0.4782`)! `OFF parasol` $\mathrm{CC}_{\mathrm{norm}}$ tracks `Past-PCA`'s `dynamic_power_frac` strictly monotonically: `0.0017 -> 0.1212`, `0.0224 -> 0.3731`, `0.0766 -> 0.5892`, `0.1262 -> 0.6423` (while `OFF midget` stays flat at `0.735–0.751`). This directly isolates temporal-change energy ($\omega > 0$) as the missing ingredient for transient parasol cells!
- **Target-definition & scene-cut ablations:** Including image cuts in training (`ws=0`) or using a multi-frame future target `[t+2, t+6, t+12]` leaves `Gaussian-PIB` essentially unchanged (marmoset `0.454, 0.461`; mouse `0.516, 0.513`). Switching the target to **prediction error** (`X_{t+6} - mean(X_p)`) raises `biphasic_idx` to `0.488` (marmoset) / `0.35` (mouse) and lifts marmoset `OFF parasol` (`0.217 → 0.321`), *but* collapses `OFF midget` (`0.681 → 0.128`, overall `0.150` marmoset / `0.263` mouse). Predicting pure difference `X_{t+6} - X_t` collapses overall `CC_norm` to `0.014` (marmoset) / `-0.018` (mouse). **No single stimulus-prediction target simultaneously recovers both sustained and transient channels at $K=8$.**

### 4.3 Matched-Locality Behavioral/Scene Feature Probe (ON/OFF Rectified `[ReLU(Z), ReLU(-Z)]`, $K=8$)
In marmoset (Fig. 3C), `Gaussian-PIB` excels on *static* local structure (`local_lum R^2 = 0.997`, `local_contrast = 0.873`, `local_edge = 0.601`), outperforming `Past-PCA` (`0.909, 0.696, 0.472`) and even the real RGC population on local contrast/edge (`0.029, 0.001`). **Yet on every dynamic/behavioral variable**, `Gaussian-PIB` collapses to ~0 (`local_abs_dIdt = 0.0004`, `local_mean_dIdt = 0.0062`, `gaze_speed = 0.0003`, `saccade_or_cut = 0.0005`), whereas the **real marmoset RGC population** preserves `0.4346`, `0.2458`, `0.2702`, and `0.3684`. Switching the target to `X_{t+6}-X_t` partially unlocks `local_abs_dIdt` (`0.1345`), `gaze_speed` (`0.0526`), and `saccade_or_cut` (`0.0573`) while destroying `local_lum` (`0.0035`). In mouse, the same static-vs-dynamic split appears in muted form (`local_lum`: PIB `0.992` vs. RGC `0.452`; `local_mean_dIdt`: PIB `0.000` vs. RGC `0.058`; `saccade_or_cut`: PIB `0.001` vs. RGC `0.025`). *Three caveats:* (i) in `run_convergence_and_controls.py`, `oracle_Xp` was left unrectified (explaining its `0.0` linear $R^2$ on nonlinear `|dI/dt|`, `gaze_speed`, and `saccade_or_cut`); (ii) single-patch $K=8$ codes are compared against a full-screen, 3-lag `real_rgc_pop_lag`; and (iii) `Past-PCA` also scores `0.000` on those three dynamic variables in marmoset (because its top-8 PCs under $N=40\text{k}$ emphasize linear spatial/change modes over rectified energy).

### 4.4 Reconciliation with Taylor et al. (2026)
Why did Taylor et al. (2026) find $T_{\text{off}}=128\text{ ms}$ beat $T_{\text{off}}=0$ on the same mammalian species? Two structural differences: (i) their model is an **overcomplete** ($N=400$ spiking LIF units on $20\times 20$ pixels) recurrent network with a strong synaptic L1 penalty, not a low-rank compression bottleneck $K \ll d_p$; (ii) their $T_{\text{off}}=0$ baseline reconstructed a *single* present frame with photoreceptor noise ($\sigma=0.1$), whereas our `Past-PCA`/`NL-AE` compress the full spatiotemporal *history* $X_p$. Consistent with Taylor et al., our `horizon_sweep` does show biphasic filters emerging spontaneously at longer prediction horizons ($\Delta t \ge 160\text{ ms}$: `biphasic_idx` rises `0.04 → 0.67` marmoset, `0.07 → 0.75` mouse).

---

## 5. True-Dynamic 2D+t Natural-Texture & Rare Looming Benchmark (`run_dynamic_loom_test.py`)

To fill the ecological gap of gaze-shifted static images, we generated 2D+t $1/f^2$ natural textures ($8\times 8$, $L=6$, $\Delta t=3$, $\sigma_n=0.15$) with random luminance/contrast, stochastic global optic flow $(v_x, v_y)$, an independent moving distractor ($p_{\mathrm{obj}}=0.5$), and a rare expanding predator target ($\epsilon \in [0.002, 0.50]$), probed post-hoc via a nonlinear MLP(32) on frozen $K=8$ codes (Fig. 1C):
- **Zero-mean balanced expanding loom (orthogonal to DC):** At $\epsilon=0.002$, `Gaussian-PIB` loom AUROC collapses to **chance (`0.5136`)** (`MSE-RRR = 0.5408`, `NL-MSE = 0.5684`, `NL-PIB = 0.6027`), climbing to `0.9439` ($\epsilon=0.01$) and **`1.0000`** ($\epsilon\ge 0.05$; `NL-PIB`: `0.6027 → 0.7616 → 0.9998`). Meanwhile `Past-PCA` retains `0.9773` at $\epsilon=0.002$ because the balanced expanding ring (std `1.1` across all 6 past frames in only ~36 of 18,000 training clips) produces a large orthogonal variance spike into a background PC (probed by an $\epsilon=0.30$-balanced MLP; once $\epsilon\ge 0.15$ the loom crowds out `bg_vx`, dropping it from `0.235 → 0.000`).
- **Mean-shifted dark loom (large shadow, verifying Thm 2 $\mu_r$ rescue):** At $\epsilon=0.002$, `Gaussian-PIB` retains AUROC **`0.9961`** (`MSE-RRR = 0.9914`) — a `+0.4825` AUROC jump relative to the balanced loom. *Caveat:* the two looms are not matched in amplitude/spatial spectrum (`-3.0` filled disk vs. `1.1` zero-mean ring), and `NL-PIB` was not run on `dark_loom`.
- **Velocity & differential motion:** `Gaussian-PIB` and `MSE-RRR` yield `bg_vx R^2 = 0.000` across all $\epsilon$ (and `has_moving_obj` AUROC $\approx 0.50$ across all encoders including `oracle_full`, reflecting MLP(32) capacity on 384-D clutter).

---

## 6. Activity-PIB vs. Stimulus-PIB Audit (Fig. 4)

1. **Exact Durian et al. (2026) salamander dataset** (`analyze_salamander_activity.py`, `multmovie_data.mat`, 93 RGCs, 4 dynamic movies, exact analytic-gradient check `1.53e-10`):
   - **Cross-trial pairing** (trial $a$ at $t$ vs. trial $b\neq a$ at $t+\Delta t$) shows **`70.0–81.5%` raw (`70.9–83.3%` Miller-Madow [MM] corrected)** of $I(\vec{\sigma}_t; \vec{\sigma}_{t+\Delta t})$ is genuinely stimulus-driven (`N=4`: `74.7%` raw / `75.3%` MM at 17 ms, `81.5%` / `83.3%` at 100 ms; `N=6`: `70.0%` / `70.9%` at 17 ms, `77.8%` / `80.7%` at 100 ms), while **`18.5–30.0%` raw (`16.7–29.1%` MM)** is intrinsic non-stimulus persistence/noise correlation. (Because same-trial uses 1 shift vs. 5 shifts for cross-trial, MM finite-sample plug-in bias is slightly larger in same-trial: e.g., `N=6, 100 ms` `I_full` drops `0.02945 → 0.02754` bits same-trial vs `0.02290 → 0.02222` cross-trial.)
   - **Single-cell auto-MI** $\sum_i I(\sigma_t^i; \sigma_{t+\Delta t}^i)$ accounts for **`82.9%` raw (`83.8%` MM)** of `I_full` at (`N=4, 17 ms`) and **`75.8%` (`77.6%` MM)** at (`N=6, 17 ms`), falling to **`58.1%` (`60.0%` MM)** (`N=4, 100 ms`) and **`39.4%` (`42.0%` MM)** (`N=6, 100 ms`) as cross-cell predictive structure grows.
   - **Leave-one-movie-out PCG transfer** (strictly harder than Durian's pooled-including-test) is **`99.3% ± 0.3%`** (`N=4, 17 ms` same-trial), **`94.7% ± 1.2%`** (stim-only), **`93.3% ± 1.3%`** (`N=4, 100 ms` same-trial), **`87.1% ± 2.5%`** (stim-only), and **`97.7% / 90.7%`** for `N=6` stim-only — confirming Durian et al.'s generalization claim under exact optimization.
2. **Mammalian `Activity-PIB` vs. `Stimulus-PIB` on the *same* RGCs (`running` → `frozen`, $n=24, K=6, \Delta t=6$):**
   - **Marmoset:** subspace overlap $\langle\cos^2\theta\rangle = \mathbf{0.5521}$ (random `0.250`; principal cosines `[0.903, 0.872, 0.787, 0.778, 0.578, 0.421]`); held-out `Stim->Act` ratio $= \mathbf{1.0174}$, `Act->Stim` ratio $= \mathbf{0.9403}$.
   - **Mouse:** subspace overlap $\langle\cos^2\theta\rangle = \mathbf{0.6944}$ (random `0.250`; principal cosines `[0.983, 0.976, 0.953, 0.915, 0.705, 0.057]`); held-out `Stim->Act` ratio $= \mathbf{1.0078}$, `Act->Stim` ratio $= \mathbf{0.9246}$.
   - **Key insight:** Once the retina *already* encodes both sustained and transient channels, future-activity compression (`Durian et al. 2026`) is a **remarkably accurate surrogate** for downstream readout of stimulus-predictive RGC dimensions. The fundamental limitation lies upstream, in *discovering* transient and rare behaviorally relevant features solely from compressed raw-stimulus prediction.

---

## 7. Limitations and Weakest Step

1. **Static gaze-shifted mammalian movies:** Karamanlis et al. (2025)'s `fixationmovie` contains no independent moving objects, depth parallax, or real predators; dynamic objects/looming were tested in controlled 2D+t $1/f^2$ clutter rather than real RGC recordings.
2. **Low-rank compression regime vs. overcomplete spiking networks & un-rate-matched `NL-PIB`:** We evaluated $K\le 32$ vs. $d_p=288$ and an un-rate-matched, under-converged MLP InfoNCE-PIB baseline ($B=256$, capped at $\log_2 256=8$ bits; `I_kl` ranging `0.57–12.23` bits, non-monotonic between $\beta=2, 8$ across $K=8, 16$), not an overcomplete recurrent LIF network trained with mutual-information PIB + metabolic cost.
3. **Behavioral proxy, not animal behavior:** Scene/gaze features (`luminance`, `contrast`, `edge`, `|dI/dt|`, `gaze_speed`, `saccade_or_cut`) were computed post-hoc from movies and gaze logs, not measured behavioral decisions (escape/pursuit).
4. **Weakest empirical step:** In `run_dynamic_loom_test.py`, `has_moving_obj` stayed at chance (`0.50`) even for `oracle_full` due to limited MLP(32) capacity on 384-D raw pixels, and marmoset `Past-PCA` at $K=8$ exhibits eigenvalue-ordering sensitivity across $G/N$ (whereas `Gaussian-PIB` and `MSE-RRR` are stable, and mouse `Past-PCA` is stable at `0.617–0.654`).

---

## 8. Exact Reproduction

All code and compact verified JSON/PNG outputs live in `submission/PC-004085/`. Cached open raw data (not committed to git) live in `.tmp/PC-004085/data/`:
- `data/palmer/multmovie_data.mat` (`github.com/sepalmer/predictive-coarse-graining`, 24.8 MB)
- `data/gin/20220208_60MEA_marmoset_right_n1/` & `data/gin/20210115_252MEA_mouse_left_half_ventral/` (GIN `doi:10.12751/g-node.ejk8kx`, ~1.0 GB extracted)
- `gen_wn.c` (C port of `gollischlab/RecreateWhiteNoiseStimuliWithMatlab/recreateBinaryWhiteNoiseStimulus.cpp`)

**Full 1-core reproduction command (~24 min total; `theory_bounds.py` alone takes <1 s):**
```bash
bash submission/PC-004085/run_all.sh .tmp/PC-004085
```
Individual output files: `theory_results.json`, `salamander_activity_results.json`, `marmoset_G6_L8_results.json`, `mouse_G6_L8_results.json`, `marmoset_ablations.json`, `marmoset_convergence_controls.json`, `mouse_convergence_controls.json`, `dynamic_loom_results.json`, and `figures/fig{1,2,3,4}_*.png`.
