# PC-010838: Baseline-Relative Cross-Autocorrelation Decay Criterion for Criticality Under Subsampling and Colored Input

## 1. Summary of Results

We address the question posed by Tian et al. (*Network Neuroscience* 2022, PMC11117095) and tightened by Calvo et al. (*Phys. Rev. Lett.* 136, 068402, 2026; arXiv:2506.03640) and Sooter et al. (*PNAS* 123, e2526984123, 2026; PMC13732201): **how slow must cortical autocorrelation decay be to indicate near-critical dynamics, relative to an arbitrary noncritical baseline, under severe neuronal subsampling, without being fooled by uncoupled neurons driven by slowly varying (colored) input?**

Our solution combines three exact analytical results, an explicit multi-gate decision criterion (**BRC**: *Baseline-Relative Cross-Autocorrelation Decay Criterion*), full FPR/FNR and convergence benchmarks across tunable-coupling networks and adversarial colored-input controls, and empirical tests on four public cortical single-unit recordings (rat ACC sleep/wake from DANDI:000041 and mouse spontaneous Neuropixels recordings from DANDI:000017):

1. **Exact impossibility bounds (Theorems 1–2) and escape laws (Corollary 2a).**
   - **Theorem 1 (Univariate impossibility against private colored input):** For any coupled all-to-all linear OU network $\mathcal{O}(N,\gamma_0,g,\sigma)$ and any sampling fraction $f=n/N\in(0,1]$, an uncoupled population driven by private colored OU inputs with $\gamma_{\text{in}}=\gamma_0-g$ and $\sigma_p^2=f\sigma^2(\gamma_0^2-\gamma_{\text{in}}^2)$ has the *exact* same population-sum spectrum and Gaussian law ($\mathrm{KL}=0$). Thus **no** univariate autocorrelation test — fixed cutoffs, baseline-relative MR ratios, or univariate temporal-RG $d_2$ (Sooter et al. 2026) — can separate them (empirical 5-fold CV AUC $=0.412$ across $(C_{\text{pop}}(0,5,20),\hat m_{\text{pop}},d_2)$ vs. $1.000$ for BRC $Z_{\text{cross}}$).
   - **Theorem 2 (Multivariate equivalence in continuous-time symmetric networks):** In the continuous-time limit, the *full* $N$-neuron joint Gaussian law of a coupled homogeneous symmetric OU network $\dot x_i=-\gamma_0 x_i + \frac{g}{N}\sum_j x_j + \sigma\xi_i$ ($0<g<\gamma_0$) is **identical** ($\max|C_A-C_B|=9.3\times 10^{-16}$, joint $\mathrm{KL}=-1.4\times 10^{-14}$ nats for $n=5,T=20$) to $N$ *uncoupled* neurons driven by a single membrane-filtered common OU input $\dot\eta_{\text{com}}=-\gamma_{\text{in}}\eta_{\text{com}}+\sigma_c\zeta$ with $\gamma_{\text{in}}=\gamma_0-g$ and $\sigma_c^2=\frac{\sigma^2}{N}g(2\gamma_0-g)$.
   - **Corollary 2a (Discrete-time causal jump & directed asymmetry escapes):** When binned at the synaptic propagation delay $\Delta t$, causal branching satisfies exact identities $C_{ij}(0)=\frac{m^2\mu}{N(1-m^2)}$ and $C_{ij}(k)=C_{ii}(k)=\frac{m^k\mu}{N(1-m^2)}$ ($k\ge 1$), giving $Q_{\text{cross}}=C_{ij}(1)/C_{ij}(0)=1/m>1$ and $D_{\text{causal}}=C_{ij}(1)-C_{ij}(0)=\frac{m\mu}{N(1+m)}\to\frac{\mu}{2N}>0$ even as $m\to 1$. By Cauchy–Schwarz/Bochner positivity, *any* uncoupled population with identical filters driven by a stationary common latent input satisfies $Q_{\text{cross}}\le 1$ and $D_{\text{causal}}\le 0$. When $\Delta t$ is coarser than the synaptic delay, Theorem 2 closes the causal-jump escape for symmetric coupling, whereas **directed/non-reciprocal coupling** (e.g., sparse Erdős–Rényi branching) breaks time-reversal symmetry and is separated from simultaneous shared latent drive by a split-half cross-validated lag-asymmetry test $Z_{\text{asym}}$.

2. **Explicit baseline-relative criterion (BRC).** Decomposing the subsampled population autocovariance into auto (time-shifted) and cross parts, $\hat C_{A_S}(k)=n\hat c_{\text{auto}}(k)+n(n-1)\hat c_{\text{cross}}(k)$, BRC combines:
   - **Gate 1 ($Z_{\text{cross}}$):** matched-filter cross-covariance sum over lags $k=1,\dots,K$ standardized by the exact unit-heterogeneous **colored-noise Bartlett variance** computed from single-neuron ACFs (Politis–Romano flat-top taper; validated against exact theory and circular time-shift randomization for $\tau_{\text{in}}/T_{\text{tot}}\le 0.025$).
   - **Gate 2 ($R_\tau^{\text{cross}}$):** dimensionless baseline-relative slowing ratio $R_\tau^{\text{cross}}=\hat\tau_{\text{cross}}/\tau_0 = \ln m_0 / \ln \hat m_{\text{cross}} \ge \kappa$, with $\hat m_{\text{cross}}$ fit to $\hat c_{\text{cross}}(k)=A m^k$ ($k\ge 1$) via exact profile least squares (subsampling-invariant, free of lag-0 shot noise and private colored noise).
   - **Gate 3a ($Z_{\text{causal}}$):** one-sided block-jackknife test of $D_{\text{causal}}=\hat c_{\text{cross}}(1)-\hat c_{\text{cross}}(0)>0$ (at delay-resolved binning) against uncoupled shared colored input.
   - **Gate 3b ($Z_{\text{asym}}$, optional):** split-half cross-validated directed lag-asymmetry test $\hat{\mathcal{A}}_{\text{CV}}>0$ for coarse-binned directed networks against simultaneous shared latent drive.

3. **Benchmark performance.** Across a $9\times$ range of noncritical baselines ($\xi_0\in\{0.163,0.511,1.204\}\text{ bin}^{-1}$), a fixed cutoff drops to TPR $=0.07$ (93% FNR) at the fast baseline and FPR $=1.00$ at the slow baseline, while BRC achieves FPR $=0.00$, TPR $=1.00$, and private colored-input FPR $=0.00$ everywhere. Across $f\in[0.01,1.0]$ and $m\in[0.50,0.98]$ ($N=1000$, $m_0=0.70$, $\kappa=3$, $m^*=0.888$, $T=10^5$), BRC (Gates 1+2) yields FPR $=0.00$ for all $m\le 0.85$ and TPR $=1.00$ for all $m\ge 0.93$ (and $f\ge 0.05$ at $m=0.90$); adding Gate 3a keeps FPR $=0.00$ and TPR $=0.93\text{--}1.00$ for $f\ge 0.05$, becoming power-limited at $f=0.01\text{--}0.02$ (TPR $0.00\text{--}0.43$). On uncoupled private colored input ($\tau_{\text{in}}/\tau_0\in[0.5,64]$), univariate MR and $d_2$ hit FPR $=1.000$, whereas BRC (1+2+3a) stays at $0.000$. On uncoupled *shared* Cox colored input, univariate MR, $d_2$, and BRC (1+2) hit FPR $=1.000$, while BRC (1+2+3a) drops to **$0.000$** across all $\tau_{\text{in}}/\tau_0\le 64$. Crucially, we also quantify a **genuine residual confound**: when a *subcritically coupled* network ($m_0=0.70$) receives a slow *shared* external drive (`sub_plus_shared`), $D_{\text{causal}}>0$ still holds and BRC (1+2+3a) suffers FPR $=0.825\text{--}0.950$.

4. **Real cortical recordings (4 public DANDI sessions, 2 species).** Across mouse Neuropixels spontaneous recordings (Steinmetz et al. 2019: ORB, RSP, MOs, VISp, ACA, plus hippocampal/midbrain areas) and rat frontal ACC sleep/wake recordings (Watson et al. 2016: 2 sessions), **single neurons are intrinsically slower ($\tau_{\text{auto}}\approx 170\text{--}400$ ms, up to $3{,}222$ ms in SCm and $19{,}977$ ms in PAG) than collective cross-correlations ($\tau_{\text{cross}}\approx 50\text{--}153$ ms in sensory/motor/frontal cortex)**. Consequently, circularly time-shifting the real spike trains *increases* univariate $\hat\tau_{\text{pop}}$ in **9 of 13** tested recordings/areas (by $2\text{--}5\times$ in ORB $72.6\to 305.4$ ms, MOs $120.5\to 389.7$ ms, VISp $54.4\to 284.7$ ms, ACA $158.9\to 251.6$ ms, SCm $719.2\to 2{,}609.6$ ms, LS $83.0\to 369.0$ ms, and Watson 121712 $211.5\to 425.4$ ms; *not* in RSP $590.9\to 500.5$ ms, CA3 $31.7\to 29.2$ ms, SUB $103.4\to 102.6$ ms, or Watson 121912 $475.2\to 422.8$ ms) and leaves $d_2$ close to intact values (e.g., VISp $0.0449\to 0.0513$; Watson 121912 Awake $0.0587\to 0.0613$). Meanwhile, BRC $Z_{\text{cross}}$ (dynamic Bartlett window up to 10 s) collapses from $+4.7\text{--}+186.8$ (longest-bout 199-shift $Z_{\text{ts}}=+3.8\text{--}+122.5$) to near zero ($-1.5\text{--}+1.7$; single shift draw $+2.8$ on VISp checked over 49 shifts gives real $Z_{\text{ts}}=43.55$, $p=0.020$, $0/49$ shifts $>1.96\sigma$). Crucially, **block-demeaning exposes an ultra-slow within-bout drift pedestal in Watson Awake ACC**: raw $R_{\text{Awake/NREM}}^{\text{cross}}=6.12\times$ (`121912`, longest-bout $\mathrm{SE}=31{,}600$ ms!) and $1.23\times$ (`121712`, $\mathrm{SE}=25.5$ ms) at $\Delta t=10$ ms collapse to **`0.84×/0.94×` (`121912`) and `0.71×/0.75×` (`121712`)** under 10 s / 30 s block-demeaning while Non-REM remains stationary (`92.6–96.8` ms and `68.5–70.9` ms). Subsampling recorded mouse cortex from $100\%$ to $20\%$ leaves $\hat\tau_{\text{cross}}$ stable in large well-sampled areas (VISp $50.1\to 49.5$ ms, MOs $109.2\to 115.1$ ms, SUB $100.1\to 96.8$ ms) while $\hat\tau_{\text{pop}}$ drifts upward up to $2\times$ (VISp $54.4\to 100.8$ ms), though lower-count/drifting areas show large variance at $n=11\text{--}15$ (e.g., Richards MOs $302.2\pm 378.5\to 16.3$ ms, CA3 $437.7\pm 809.3\to 33.2$ ms, RSP $4{,}543\pm 8{,}145\to 704.6$ ms).

---

## 2. Relation to Prior Work

| Source | Status | What it settles | What remains open for PC-010838 |
| --- | --- | --- | --- |
| Tian et al., *Netw. Neurosci.* 6, 1148–1185 (2022), [PMC11117095](https://pmc.ncbi.nlm.nih.gov/articles/PMC11117095/) | Opened full text | Poses ambiguity of fixed autocorrelation cutoffs ($\chi,\xi<0.5$ in Eqs. 53–55) when baseline decay is high (e.g., $\xi>10$ dropping to $\simeq 1$); suggests group tests of subsampled $\chi,\xi$. | No concrete baseline-relative decision statistic, FPR/FNR vs $(f,m)$, or colored-input defense. |
| Harris, Gollo & Fulcher, *Phys. Rev. X* 14, 031021 (2024), [arXiv:2310.14791](https://arxiv.org/abs/2310.14791) | Opened full text | Shows unknown variable noise amplitude impairs standard indicators near a Hopf bifurcation; introduces Rescaled Auto-Density (RAD). | Does not address colored input in uncoupled neurons or subsampled branching FPR/FNR. |
| Calvo, Martorell, Roig & Muñoz, *Phys. Rev. Lett.* 136, 068402 (2026), [arXiv:2506.03640](https://arxiv.org/abs/2506.03640) | Opened full text (arXiv v1) | Proves correlated Wishart RMT distortion for uncoupled colored-OU units ($\rho(\lambda)\sim\lambda^{-3/2}$, inflated $g_1,g_2$, PRG exponents) under finite $N/T$; uses circular time-shift randomization on fMRI. | No baseline-relative autocorrelation-decay decision rule or FPR/FNR vs $(f,1-m,\tau_{\text{in}})$; does not separate shared colored drive. |
| Fontenele et al., *Commun. Phys.* 9 (2026), bioRxiv `2025.09.02.673722` | Search summary only (HTTP 429 on bioRxiv) | High-dimensional networks can segregate critical and noncritical modes into distinct subspaces hidden by 1D averaging. | Subspace isolation; not an autocorrelation-decay decision criterion with colored-input error rates. |
| Sooter, Fontenele, Barreiro, Ly, Hengen & Shew, *PNAS* 123(44), e2526984123 (2026), [PMC13732201](https://pmc.ncbi.nlm.nih.gov/articles/PMC13732201/) | Opened full text | Defines temporal RG + KL divergence rate $d_2$ for univariate AR($n$) models; benchmarks Hawkes/Langevin/bursty models; compares Wake vs NREM in mouse/rat V1 against rate-matched Poisson surrogates. | Purely univariate (fooled by private slow colored input, Theorem 1); no time-shift control, no shared-input guard, no FPR/FNR vs $(f,m,\tau_{\text{in}})$. |

(We also consulted Camargo et al., arXiv:2504.03203 [opened] on subsampling of fractal/DFA correlation functions, and search summaries for Wilting & Priesemann *Nat. Commun.* 2018 / Spitzner et al. *PLOS ONE* 2021 `mrestimator`.)

---

## 3. Mathematical Theory and Criterion Definition

### 3.1 Model Setup

We observe a random subset $S\subset\{1,\dots,N\}$ of $n=fN$ neurons ($f=n/N\in(0,1]$) over $T$ discrete bins of width $\Delta t$ ($T_{\text{tot}}=T\Delta t$), recording counts/rates $x_i(t)$, with mean-subtracted $\delta x_i(t)=x_i(t)-\bar x_i$ and population sum $A_S(t)=\sum_{i\in S}x_i(t)$.

- **Homogeneous Poisson branching network $\mathcal{B}(N,m,\mu)$:** $A_{t+1}\mid A_t\sim\mathrm{Poisson}(N(1-m)\mu + m A_t)$, spikes routed independently and uniformly across the $N$ neurons. Exact stationary covariances:
  $$\mathrm{Var}(A_t)=\frac{N\mu}{1-m^2},\quad C_{ij}(0)=\frac{m^2\mu}{N(1-m^2)}\ (i\neq j),\quad C_{ii}(0)=\mu+C_{ij}(0),$$
  $$C_{ii}(k)=C_{ij}(k)=\frac{m^k\mu}{N(1-m^2)}\quad (k\ge 1).$$
  The relaxation timescale is $\tau(m)=-\Delta t/\ln m$ (decay rate $\xi(m)=-\ln m/\Delta t$). Noncritical baseline $m_0$ defines $\tau_0=\tau(m_0)$, $\xi_0=\xi(m_0)$; for target slowing ratio $\kappa>1$, the decision boundary is $\tau^*=\kappa\tau_0$, i.e., $m^*=m_0^{1/\kappa}$.
- **Sparse directed Erdős–Rényi branching $\mathcal{B}_{\text{ER}}(N,K_{\text{deg}},m,\mu)$:** each neuron connects to $K_{\text{deg}}$ distinct random targets with weight $m/K_{\text{deg}}$ (asymmetric $W_{ij}\neq W_{ji}$, Perron spectral radius $m$).
- **Linear rate (multivariate OU) network $\mathcal{O}(N,\gamma_0,g,\sigma)$:** $\dot x_i=-\gamma_0 x_i+\frac{g}{N}\sum_{j=1}^N x_j+\sigma\xi_i(t)$, effective rate $\gamma_e=\gamma_0-g>0$.

### 3.2 Exact Indistinguishability Theorems and Escapes

**Theorem 1 (Univariate impossibility vs. private colored input).**
Let Model A be $\mathcal{O}(N,\gamma_0,g,\sigma)$ ($0<g<\gamma_0$), and let Model C be $N$ uncoupled neurons $\dot x_i=-\gamma_0 x_i+\eta_i(t)+\sigma\xi_i(t)$ driven by independent private OU inputs $\dot\eta_i=-\gamma_{\text{in}}\eta_i+\sigma_p\zeta_i(t)$. For any sampling fraction $f=n/N\in(0,1]$, the population-sum power spectral densities are
$$S_{A_S}^{(A)}(\omega)=n\frac{\sigma^2}{\gamma_0^2+\omega^2}\!\left[1+f\frac{\gamma_0^2-\gamma_e^2}{\gamma_e^2+\omega^2}\right],\qquad S_{A_S}^{(C)}(\omega)=n\frac{\sigma^2}{\gamma_0^2+\omega^2}\!\left[1+\frac{\sigma_p^2/\sigma^2}{\gamma_{\text{in}}^2+\omega^2}\right].$$
Choosing $\gamma_{\text{in}}=\gamma_e$ and $\sigma_p^2=f\sigma^2(\gamma_0^2-\gamma_e^2)>0$ yields $S_{A_S}^{(A)}(\omega)\equiv S_{A_S}^{(C)}(\omega)$ identically for all $\omega$, hence zero KL divergence between the univariate stationary Gaussian laws of $A_S(t)$. Consequently, *every* test based solely on the univariate population autocorrelation (including fixed cutoffs, baseline-relative $\hat\tau_{\text{pop}}/\tau_0$, Wilting–Priesemann MR ratio, and AR($p$) $d_2$) has Bayes error $1/2$ against worst-case private colored input. *(Verified in `results/theorem2_exact.json`: $\max|C_{\text{pop},A}-C_{\text{pop},C}|=9.2\times 10^{-14}$, univariate $\mathrm{KL}(A_{\text{pop}}\|C_{\text{pop}})=3.8\times 10^{-15}$ nats; in `results/theorems.json` across 40 trials each, univariate 5-fold CV AUC $=0.412$ with $d_2=0.01475\pm 0.00104$ vs. $0.01486\pm 0.00085$, $\hat m_{\text{pop}}=0.9682$ vs. $0.9680$, while BRC $Z_{\text{cross}}$ gives $+125.9\pm 9.3$ vs. $+0.03\pm 0.96$, AUC $=1.000$.)*

**Theorem 2 (Multivariate equivalence vs. filtered shared colored input in continuous time).**
Let Model A be $\mathcal{O}(N,\gamma_0,g,\sigma)$ ($0<g<\gamma_0$), and let Model B be $N$ *uncoupled* neurons $\dot x_i=-\gamma_0 x_i+\eta_{\text{com}}(t)+\sigma\xi_i(t)$ driven by a single shared OU input $\dot\eta_{\text{com}}=-\gamma_{\text{in}}\eta_{\text{com}}+\sigma_c\zeta(t)$. Decomposing Model A into $\bar x=\frac{1}{N}\sum_i x_i$ (rate $\gamma_e=\gamma_0-g$, noise $\sigma/\sqrt{N}$) and $x_i^\perp=x_i-\bar x$ (rate $\gamma_0$, orthogonal to $\bar x$) yields
$$S_{ij}^{(A)}(\omega)=\frac{\sigma^2(\gamma_0^2-\gamma_e^2)}{N(\gamma_0^2+\omega^2)(\gamma_e^2+\omega^2)},\qquad S_{ii}^{(A)}(\omega)=\frac{\sigma^2}{\gamma_0^2+\omega^2}+S_{ij}^{(A)}(\omega).$$
In Model B, Fourier transformation gives $S_{ij}^{(B)}(\omega)=\sigma_c^2/[(\gamma_0^2+\omega^2)(\gamma_{\text{in}}^2+\omega^2)]$ and $S_{ii}^{(B)}(\omega)=\sigma^2/(\gamma_0^2+\omega^2)+S_{ij}^{(B)}(\omega)$. Setting $\gamma_{\text{in}}=\gamma_e$ and $\sigma_c^2=\frac{\sigma^2}{N}g(2\gamma_0-g)>0$ makes the **entire $N$-neuron cross-spectral matrix identical** for all $N\ge 2$, all $f\in(0,1]$, all $T>0$, and all $\omega$. No passive observational test on Gaussian continuous-time recordings can separate symmetric homogeneous all-to-all coupling from a single filtered common OU input. *(Verified via exact Lyapunov + matrix exponential in `results/theorem2_exact.json`: $\max|C_A-C_B|=9.3\times 10^{-16}$ across all lags $0\text{--}49$, joint $\mathrm{KL}(A\|B)=-1.4\times 10^{-14}$ nats vs. $\mathrm{KL}(A\|C)=0.583$ nats for $n=5,T=20$. Note: the fine-step Euler–Maruyama simulation in `results/theorems.json` at $\Delta t_{\text{sub}}=0.025$ showed a tiny $6.2\times 10^{-4}$ one-step lag difference in $Q_{\text{cross}}$—$0.9977$ vs. $0.9971$—producing overfit/discretization AUC $=0.694$; the exact Lyapunov result confirms zero discrepancy in continuous time.)*

**Corollary 2a (Discrete-time causal jump escape).**
In $\mathcal{B}(N,m,\mu)$ resolved at the synaptic delay $\Delta t$,
$$Q_{\text{cross}}=\frac{C_{ij}(1)}{C_{ij}(0)}=\frac{1}{m}>1,\qquad D_{\text{causal}}=C_{ij}(1)-C_{ij}(0)=\frac{m\mu}{N(1+m)}\xrightarrow{m\to 1}\frac{\mu}{2N}>0.$$
In contrast, for *any* uncoupled population with **identical filters and delays** driven by a stationary scalar common latent input $\eta(t)$ (filtered or unfiltered, Gaussian or non-Gaussian, arbitrary $\tau_{\text{in}}$), $C_{ij}(k)=C_{L[\eta]}(k)$ is the autocovariance of a scalar stationary process, so by Cauchy–Schwarz $|C_{ij}(k)|\le C_{ij}(0)$ for all $k\ge 1$, enforcing $Q_{\text{cross}}\le 1$ and $D_{\text{causal}}\le 0$. *(Heterogeneous-delay caveat:* if two recorded subpopulations receive the same stationary AR(1) input $\rho^{|k|}$ with a relative delay of $\pm 1$ bin, their cross-group covariance satisfies $C_{AB}(0)=\rho$ and $C_{AB}(1)=\frac{1}{2}(1+\rho^2)$, giving $Q_{\text{cross}}=\frac{1+\rho^2}{2\rho}>1$ and $D_{\text{causal}}>0$—e.g., $1.817$ at $\rho=0.3$, $1.064$ at $\rho=0.7$, $1.0013$ at $\rho=0.95$—even without coupling; whereas a homogeneous 50/50 all-pairs average over delays $\{0,1\}$ still obeys $Q_{\text{cross}}\le 1$, e.g., $0.650,0.850,0.975$.) *(Verified in `results/theorems.json`: across $m\in\{0.70,0.85,0.92,0.96,0.98\}$, branching gives $Q_{\text{cross}}=1.359,1.182,1.085,1.041,1.024$ matching $1/m=1.429,1.176,1.087,1.042,1.020$, with $Z_{\text{causal}}=+5.75$ to $+11.02$, while matched shared Cox gives $Q_{\text{cross}}=0.664$ to $0.981$ matching $m$, with $Z_{\text{causal}}=-3.46$ to $-9.08$.)*

### 3.3 The BRC Decision Criterion

Let $\hat c_{\text{auto}}(k)=\frac{1}{n}\sum_{i=1}^n\hat C_{ii}(k)$ and $\hat c_{\text{cross}}(k)=\frac{1}{n(n-1)}\sum_{i\neq j}\hat C_{ij}(k)$ (unbiased demeaned autocovariances, computed exactly in one pass via sparse Numba CSR spike lists for spike counts or single FFT for dense rates; agreement verified to $<2\times 10^{-12}$ vs. reference FFT). Set baseline $\tau_0$, slowing ratio $\kappa>1$, $m^*=e^{-\Delta t/(\kappa\tau_0)}$, and adaptive lag window $K=\mathrm{clip}(\mathrm{round}(2.5\kappa\tau_0/\Delta t),10,\max(12,T/25))$.

1. **Gate 1 — Colored-noise-calibrated cross-reverberation ($Z_{\text{cross}}$):**
   With matched exponential weights $w_k=(m^*)^{k-1}$ ($k=1,\dots,K$), form $S_X=\sum_{k=1}^K w_k\hat c_{\text{cross}}(k)$. Under $\mathcal{H}_{\text{ind}}^{\text{priv}}$ (arbitrary private colored input of any $\tau_{\text{in}}$), $\mathbb{E}[S_X]=0$ and its exact unit-heterogeneous Bartlett asymptotic variance is
   $$\mathrm{Var}_0(S_X)=\frac{1}{n(n-1)T}\sum_{k,k'=1}^K w_k w_{k'}\big[R_{\text{off}}(|k'-k|)+R_{\text{off}}(k+k')\big],$$
   $$R_{\text{off}}(d)=\frac{n^2\sum_\ell\bar c(\ell)\bar c(\ell+d)-\sum_{i=1}^n\sum_\ell C_{ii}(\ell)C_{ii}(\ell+d)}{n(n-1)},$$
   estimated with a Politis–Romano trapezoidal flat-top taper on $[0,L]$ (data-driven $L$ where $|\hat\rho(\ell)|<2.5/\sqrt{T}$ for 5 consecutive lags). Require $Z_{\text{cross}}=S_X/\sqrt{\widehat{\mathrm{Var}}_0(S_X)}\ge z_{1-\alpha_1}$ ($\alpha_1=0.025$, or circular time-shift permutation $p\le\alpha_1$ when $\tau_{\text{in}}/T_{\text{tot}}>0.025$).
   - **Exact matched-filter SNR scaling in $\mathcal{B}(N,m,\mu)$:** under the white-noise null ($w_k=m^{k-1}$),
     $$\mathrm{SNR}_{\text{opt}}(K)=\frac{\sqrt{n(n-1)}}{N}\sqrt{T}\frac{\sqrt{\sum_{k=1}^K m^{2k}}}{1-m^2}\xrightarrow{K\gg\tau}\frac{f\sqrt{T}\,m}{(1-m^2)^{3/2}}\simeq\frac{f\sqrt{T}}{[2(1-m)]^{3/2}},$$
     predicting dependence on **sampling fraction $f=n/N$** (not raw count $n$) and $T_{\min}\propto (1-m)^3/f^2$.
2. **Gate 2 — Baseline-relative cross-decay ratio ($R_\tau^{\text{cross}}$):**
   Fit $\hat c_{\text{cross}}(k)=A m^k$ on $k=1,\dots,K$ ($A\ge 0$, $m\in[10^{-4},0.9998]$) by exact 1D profile least squares (no log-of-negative bias). Compute $\hat\tau_{\text{cross}}=-\Delta t/\ln\hat m_{\text{cross}}$ and dimensionless slowing ratio $R_\tau^{\text{cross}}=\hat\tau_{\text{cross}}/\tau_0$. Require $R_\tau^{\text{cross}}\ge\kappa$ (and report contiguous block-jackknife SE; optional SE-calibrated threshold mode is implemented in `brc_method.py`).
3. **Gate 3a — Causal-jump guard ($Z_{\text{causal}}$, delay-resolved $\Delta t$):**
   Let $D_{\text{causal}}=\hat c_{\text{cross}}(1)-\hat c_{\text{cross}}(0)$ with contiguous block-jackknife SE over $B\le 20$ blocks. Require $Z_{\text{causal}}=D_{\text{causal}}/\mathrm{SE}_B\ge t_{1-\alpha_3,B-1}$ ($\alpha_3=0.025$).
4. **Gate 3b — Split-half directed lag asymmetry ($Z_{\text{asym}}$, optional for coarse-binned directed networks):**
   Split the recording into two halves separated by a buffer gap; compute $D^{(h)}_{ij}(k)=\hat C^{(h)}_{ij}(k)-\hat C^{(h)}_{ji}(k)$ and $\hat{\mathcal{A}}_{\text{CV}}=\frac{1}{\binom{n}{2}}\sum_{i<j}\sum_{k\in\{1,2,3\}}D^{(1)}_{ij}(k)D^{(2)}_{ij}(k)$, standardized by leave-one-neuron-out jackknife SE. Under any time-reversible process (private or simultaneous shared colored input, symmetric coupling), $\mathbb{E}[\hat{\mathcal{A}}_{\text{CV}}]=0$; under directed recurrence, $\mathbb{E}[\hat{\mathcal{A}}_{\text{CV}}]>0$.

### 3.4 Verification of Analytical Modules

![Theorems and calibration](figures/fig1_theorems.png)

- **AR($p$) temporal-RG $d_2$ implementation (`results/theorems.json`):** Verified against the exact analytical AR(1) value $d_2^{\text{AR(1)}}(\phi)=\frac{1}{2}\log_2\!\left(\frac{2}{1+\phi}\right)$ bits/bin: at $\phi=0.00,0.30,0.60,0.85,0.95,0.98$, computed `ar1` gives `0.50054, 0.31100, 0.16104, 0.05642, 0.01835, 0.00731` vs. exact `0.50000, 0.31074, 0.16096, 0.05624, 0.01826, 0.00725` (AR(6) yields `0.11147` at $\phi=0$ down to `0.00696` at $\phi=0.98$ due to the extra degrees of freedom in the $\sum\phi_j=1$ hyperplane).
- **Bartlett flat-top SE calibration (`results/theorems.json`, $T=4000,n=40,K=15$, 200 reps):** Across a $67\times$ growth in Monte Carlo SD (`0.00093` to `0.06236` as $\tau_{\text{in}}/T$ rises from $0$ to $0.05$), the exact Bartlett SD tracks MC SD tightly (`0.00092` to `0.06532`). Empirical flat-top FPR at nominal $\alpha=0.05$ stays calibrated for $\tau_{\text{in}}/T\le 0.025$ (`0.035, 0.080, 0.030, 0.065, 0.060, 0.060`), inflating to `0.125` at $\tau_{\text{in}}/T=0.050$ (exact Bartlett: `0.090`; circular time-shift, 50 reps: `0.080`), defining the finite-$T$ validity regime $T_{\text{tot}}\gtrsim 40\,\tau_{\text{in}}$ (mirroring Calvo et al. 2026).
- **Directed lag asymmetry (`results/theorems.json`, $N=500,K_{\text{deg}}=10,n=80,m=0.94,T=80{,}000$):** Sparse directed ER branching gives $Z_{\text{asym}}=+5.57$ (fraction $0.114$) at $B=1$ and still **$+3.07$** after $B=4$ coarse-graining (when $Q_{\text{cross}}$ falls to $0.877<1$), while symmetric branching ($-0.66/+0.53$), shared Cox ($+0.75/+0.01$), and private Cox ($-0.03/-0.06$) remain consistent with zero.

---

## 4. Benchmark FPR/FNR and Convergence Tables

> *Reproducibility note:* `results/benchmarks.json` was generated with `hash(label)%997` and `hash(kind)%991` for two seed offsets in Exp 1 and Exp 3 (Monte Carlo SE $\pm 0.03\text{--}0.08$ over $30\text{--}40$ reps). `run_benchmarks.py` has been updated to deterministic dictionary offsets for future reruns; rerunning reproduces all rates within binomial sampling noise.

### 4.1 Experiment 1: Arbitrary Baseline Invariance (`results/benchmarks.json`)

Parameters: $N=1000$, $n=100$ ($f=0.10$), $\mu=0.05$, $T=80{,}000$, $\kappa=3$, 30 reps/condition. Fixed cutoff $\xi_{\text{fix}}=0.25\text{ bin}^{-1}$ (tuned to the middle baseline).

| Config ($m_0,\xi_0,m^*$) | Condition (true $R$) | Fixed cut | Univ. MR | $d_2$ (AR8)* | BRC (1+2) | BRC (1+2+3a) | Mean $\hat R_\times$ |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| `fast_base` ($0.30, 1.204, 0.669$) | `baseline_m0` (1.00) | 0.00 | 0.00 | 1.00* | **0.00** | **0.00** | 1.09 |
| `fast_base` | `sub_0.7x` (2.10) | 0.00 | 0.00 | 1.00* | **0.00** | **0.00** | 2.13 |
| `fast_base` | `near_1.5x` (4.50) | **0.07** | 1.00 | 1.00 | **1.00** | **1.00** | 4.51 |
| `fast_base` | `priv_col_1.5x` (4.50) | 0.03 | **1.00** | **1.00** | **0.00** | **0.00** | — |
| `mid_base` ($0.60, 0.511, 0.843$) | `baseline_m0` (1.00) | 0.00 | 0.00 | 0.00 | **0.00** | **0.00** | 1.02 |
| `mid_base` | `sub_0.7x` (2.10) | **0.73** | 0.00 | 0.00 | **0.00** | **0.00** | 2.10 |
| `mid_base` | `near_1.5x` (4.50) | 1.00 | 1.00 | 1.00 | **1.00** | **1.00** | 4.51 |
| `mid_base` | `priv_col_1.5x` (4.50) | **1.00** | **1.00** | **1.00** | **0.00** | **0.00** | — |
| `slow_base` ($0.85, 0.163, 0.947$) | `baseline_m0` (1.00) | **1.00** | 0.00 | 0.00 | **0.00** | **0.00** | 0.99 |
| `slow_base` | `sub_0.7x` (2.10) | **1.00** | 0.00 | 0.00 | **0.00** | **0.00** | 2.08 |
| `slow_base` | `near_1.5x` (4.50) | 1.00 | 1.00 | 1.00 | **1.00** | **1.00** | 4.46 |
| `slow_base` | `priv_col_1.5x` (4.50) | **1.00** | **1.00** | **1.00** | 0.03 | **0.00** | — |

*\*Threshold caveat for $d_2$:* `d2_thr` used the analytical AR(1) formula $0.5\log_2(2/(1+m^*))=0.1303$ bits/bin while fitting AR(8), which yields $d_2=0.0825$ even at $m_0=0.30$ (and $0.0638$ at $m=0.765$), explaining the `1.00` rate on `fast_base` baseline. Even with a properly AR(8)-calibrated threshold, Theorem 1 guarantees FPR $=1.00$ on `priv_col_1.5x` (as directly verified on `mid_base` and `slow_base`).

![Baseline invariance and f-m heatmaps](figures/fig2_benchmarks.png)

### 4.2 Experiment 2: Subsampling Fraction $f$ vs. Branching Ratio $m$

Parameters: $\mathcal{B}(N=1000,m,\mu=0.05,T=100{,}000)$, baseline $m_0=0.70$ ($\tau_0=2.804$ bins), $\kappa=3$ ($\tau^*=8.411$, $m^*=0.888$, $K=22$), 30 reps/cell.

**Positive call rate — BRC (Gates 1+2+3a, causal guard):**

| $f \setminus m$ | 0.50 | 0.70 | 0.80 | 0.85 | 0.90 | 0.93 | 0.95 | 0.97 | 0.98 |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0.01 ($n=10$) | 0.00 | 0.00 | 0.00 | 0.00 | 0.10 | 0.27 | 0.00 | 0.13 | 0.20 |
| 0.02 ($n=20$) | 0.00 | 0.00 | 0.00 | 0.00 | 0.27 | 0.33 | 0.43 | 0.33 | 0.27 |
| 0.05 ($n=50$) | 0.00 | 0.00 | 0.00 | 0.00 | 1.00 | 0.97 | 1.00 | 0.97 | 0.93 |
| 0.10 ($n=100$) | 0.00 | 0.00 | 0.00 | 0.00 | 1.00 | 1.00 | 1.00 | 1.00 | 1.00 |
| 0.25 ($n=250$) | 0.00 | 0.00 | 0.00 | 0.00 | 1.00 | 1.00 | 1.00 | 1.00 | 1.00 |
| 0.50 ($n=500$) | 0.00 | 0.00 | 0.00 | 0.00 | 1.00 | 1.00 | 1.00 | 1.00 | 1.00 |
| 1.00 ($n=1000$) | 0.00 | 0.00 | 0.00 | 0.00 | 1.00 | 1.00 | 1.00 | 1.00 | 1.00 |

- **BRC (Gates 1+2, without Gate 3a):** FPR $=0.00$ across *all* $m\le 0.85$ and *all* $f$; TPR $=1.00$ across *all* $m\ge 0.93$ and *all* $f\ge 0.01$ (at $m=0.90$: $0.80$ for $f=0.01$, $0.97$ for $f=0.02$, $1.00$ for $f\ge 0.05$). Hence the high FNR at $f=0.01\text{--}0.02$ with Gate 3a comes purely from the power limit of $D_{\text{causal}}=\frac{m\mu}{N(1+m)}$, which does not diverge as $m\to 1$.
- **Subsampling invariance at $m=0.95$ (true $\tau=19.50$ bins):** $\hat\tau_{\text{cross}}=19.61, 19.21, 19.65, 19.60, 19.53, 19.64, 19.54$ bins for $f=0.01,0.02,0.05,0.10,0.25,0.50,1.00$ (bias $<1.5\%$ over a $100\times$ range of $f$).
- **Exact SNR check at $m=0.95$:** empirical $\bar Z_{\text{cross}}$ vs. white-noise theoretical $\mathrm{SNR}_{\text{th}}$ gives `73.5/84.1`, `152.9/172.9`, `389.6/438.9`, `791.5/882.3`, `1983.9/2212.3`, `3996.7/4429.1`, `7958.7/8862.6` (consistently $0.87\text{--}0.90\times$ across two decades of $f$, reflecting conservative inflation of the empirical Bartlett SE by the reverberant single-neuron tail under $H_1$).

### 4.3 Experiment 3: Adversarial Colored-Input Controls

Parameters: $N=1000$, $n=50$ ($f=0.05$), $\mu=0.05$, $T=100{,}000$, $m_0=0.70$, $\kappa=3$, $d_{2,\text{thr}}=0.0416$ bits/bin, 40 reps/cell.

| Control | $\tau_{\text{in}}/\tau_0$ | Univ. MR | $d_2$ | BRC (1+2) | BRC (1+2+3a) | Mean $Q_\times$ |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| `priv_cox` (weak, $\sigma_\lambda=0.4\mu$) | 0.5 / 4 / 16 / 64 | 0.150 / 0.625 / **1.000** / **1.000** | 0.000 (all)* | 0.000 / 0.050 / 0.000 / 0.000 | **0.000** (all) | noisy |
| `priv_selfbranch` (burst-matched) | 0.5 / 2 / 4 / 16 / 64 | 0.000 / 0.000 / **1.000** / **1.000** / **1.000** | 0.000 / **1.000** / **1.000** / **1.000** / **1.000** | 0.025 / 0.025 / 0.000 / 0.050 / 0.100† | **0.000** (all) | 0.157–0.999 |
| `shared_cox` (uncoupled common OU) | 0.5 / 4 / 8 / 32 / 64 | 0.075 / **1.000** / **1.000** / **1.000** / **1.000** | 0.000 / 0.000 / **1.000** / **1.000** / **1.000** | 0.050 / **1.000** / **1.000** / **1.000** / **1.000** | **0.000** (all) | 0.516–0.991 |
| `sub_plus_shared` ($m_0=0.70$ + slow OU) | 0.5 / 4 / 8 / 32 / 64 | 0.000 / **1.000** / **1.000** / **1.000** / **1.000** | 0.000 / 0.000 / **1.000** / **1.000** / **1.000** | 0.000 / **1.000** / **1.000** / **1.000** / **1.000** | 0.000 / **0.825** / **0.850** / **0.900** / **0.950** | 1.074–1.095 |

*\*In `priv_cox`, $\sigma_\lambda^2/\mu=0.008$ is weak relative to Poisson lag-0 shot noise, keeping $d_2\ge 0.0798>0.0416$ while `uni_mr` (which fits $k\ge 1$) still hits FPR $=1.000$. Also note the same AR(1)-vs-AR(8) threshold caveat from §4.1 applies to `d2_thr = 0.0416` (the analytical AR(1) value at $m^*=0.888$, whereas AR(8) fits yield lower $d_2$ at fixed $\phi$; for `priv_selfbranch`, `mean_d2` falls from `0.0694` at $0.5\times$ to `0.0027` at $64\times$, so even a properly AR(8)-calibrated threshold yields FPR $=1.000$ at large $\tau_{\text{in}}/\tau_0$). †An independent 40-rep seed check on `priv_selfbranch` at $64\times$ gave mean $Z_{\text{cross}}=-0.16$, SD $=0.90$, FPR($z>1.96$) $=0.050$ (vs. $0.100$ in `benchmarks.json`, binomial fluctuation).*

- **Sparse directed ER branching vs. shared Cox** ($N=500, K_{\text{deg}}=15, n=50, T=100{,}000$, 20 reps): At $m=0.92,0.95$, ER gives BRC (1+2+3a) $=1.00,1.00$, BRC (1+2+3b, asym) $=1.00,1.00$ ($\bar Z_{\text{asym}}=+4.94,+5.09$), whereas shared Cox gives BRC (1+2) $=1.00,1.00$, BRC (1+2+3a) $=0.00,0.00$, and BRC (1+2+3b, asym) $=0.00,0.00$ ($\bar Z_{\text{asym}}=+0.07,+0.16$).
- **Key residual confound (`sub_plus_shared`):** When a *coupled* subcritical network ($m_0=0.70$) receives a slow *shared* external drive, both $D_{\text{causal}}>0$ and a slow cross-ACF tail appear, yielding FPR $=0.825\text{--}0.950$ even for BRC (1+2+3a). Moreover, checking the single-mode identity $Q_{\text{cross}}\cdot\hat m_{\text{cross}}=1$ gave `0.9991` on one `sub0.70+shared19.5` realization (vs. `0.9887` for branching $m=0.95$ and `0.8725` for shared Cox), so this product alone does not eliminate `sub_plus_shared`.

![Colored-input controls and convergence](figures/fig3_colored_and_conv.png)

### 4.4 Experiment 4: Convergence, Finite-Size Scaling, and Bin-Width Tables

- **Recording-length convergence ($N=1000,f=0.05,m=0.95$, true $\tau=19.50$; $m=0.70$ FPR $=0.00$ everywhere):**

| $T$ (bins) | BRC (1+2) | BRC (1+2+3a) | $\hat\tau_{\text{cross}}\pm\text{SD}$ | $\bar Z_{\text{cross}}$ | $\bar Z_{\text{causal}}$ |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 25,000 | 1.00 | 0.57 | $19.35\pm 1.41$ | 195.52 | +2.40 |
| 50,000 | 1.00 | 0.70 | $19.77\pm 1.12$ | 280.01 | +2.92 |
| 100,000 | 1.00 | 0.97 | $19.17\pm 0.76$ | 389.75 | +4.18 |
| 200,000 | 1.00 | 1.00 | $19.39\pm 0.48$ | 528.96 | +6.18 |
| 400,000 | 1.00 | 1.00 | $19.55\pm 0.42$ | 738.58 | +9.13 |

- **Network-size convergence ($T=100{,}000,m=0.95$; $m=0.70$ FPR $=0.00$ everywhere):**
  - *Fixed sampling fraction $f=0.05$:* $(N,n)=(250,13),(500,25),(1000,50),(2000,100)$ $\implies$ BRC (1+2+3a) $=0.87,0.97,0.97,1.00$; $\bar Z_{\text{cross}}=243.4,314.9,393.3,418.5$; $\hat\tau_{\text{cross}}=19.66\pm 0.82,19.60\pm 0.69,19.57\pm 0.57,19.55\pm 0.62$.
  - *Fixed neuron count $n=50$ ($f$ drops $0.200\to 0.025$):* BRC (1+2+3a) collapses $1.00,1.00,0.97,0.47$; $\bar Z_{\text{cross}}$ drops linearly with $f$: $958.5,632.2,393.3,207.5$; $\bar Z_{\text{causal}}$ drops $16.16,8.12,4.09,2.13$. This confirms directly that **sampling fraction $f=n/N$**, not raw recorded count $n$, controls sensitivity in mean-field branching networks.
- **Bin coarse-graining $B$ ($N=1000,f=0.10,m=0.95,T_{\text{raw}}=200{,}000$, 20 reps):**
  - $B=1$: branching $Q_\times=1.053$ ($Z_{\text{cau}}=+13.83$, pass $=1.00$) vs. shared Cox $Q_\times=0.950$ ($Z_{\text{cau}}=-11.58$, pass $=0.00$).
  - $B=2,4,10$: branching $Q_\times=0.976,0.894,0.727$ ($Z_{\text{cau}}=-7.67,-40.03,-56.82$, pass $=0.00$), confirming Corollary 2a strictly requires $\Delta t\approx d_{\text{syn}}$; $\hat\tau_{\text{cross}}$ remains unbiased at $19.49,19.49,19.52,19.66$ bins throughout.

---

## 5. Application to Public Cortical Recordings

We extracted compact spike-time `.npz` files (`5.2 MB` total, in `submission/PC-010838/data/`) from four CC-BY DANDI Archive NWB sessions:
- **DANDI:000041** (Watson et al., *Neuron* 2016): rat frontal ACC single units with scored Awake, Non-REM, and REM bouts (`BWRat17_121912`, 35 units; `BWRat17_121712`, 50 units).
- **DANDI:000017** (Steinmetz et al., *Nature* 2019): mouse Neuropixels spontaneous awake recordings (`phy_annotations >= 2`), `Richards_2017-10-31` (710.5 s: ORB 153, RSP 80/77 active, MOs 69/68 active + subcortical MRN, PAG, SCm, SCs) and `Cori_2016-12-14` (87.1 s: VISp 178/173 active, MOs 114/113 active, ACA 108 + CA3, DG, SUB, LS).

*(Note: Figshare 32012181 from PMC13732201 and Zenodo 4307883 returned HTTP 403, so we used open DANDI:000041 and DANDI:000017 directly.)*

### 5.1 Rat Frontal ACC Sleep/Wake Comparison (Baseline = Non-REM, `results/cortical.json`)

Bartlett $Z_{\text{cross}}$ uses a dynamic ACF truncation window $L_{\text{acf}}=\min(T_{\min}/3,\max(K+20,10\text{ s}/\Delta t))$ so slow single-unit tails are not truncated. Because non-Gaussian bursting/kurtosis can still make analytical Bartlett $Z_{\text{cross}}$ exceed permutation null scaling, we report the 199-shift longest-bout $Z_{\text{ts}}$ alongside it.

| Session / $\Delta t$ | State (dur) | $\hat\tau_{\text{cross}}$ (ms) | $\mathrm{SE}_{\text{long}}$ (ms) | $\hat\tau_{\text{pop}}$ (ms) | $\hat\tau_{\text{auto}}$ (ms) | $Z_{\text{cross}}$ / $Z_{\text{ts}}$ | $Q_\times$ | $Z_{\text{asym}}$ | $d_2$ (AR8) | $R_{\text{Aw/NR}}^\times$ |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `121912`, 5 ms | Awake (2496 s) | 559.1 | — | 436.7 | 398.0 | +14.8 / — | 0.780 | — | 0.0657 | **5.99** |
| `121912`, 5 ms | Non-REM (3636 s) | 93.4 | — | 123.6 | 183.4 | +59.9 / — | 0.973 | — | 0.0558 | — |
| `121912`, 10 ms | Awake (2496 s) | 590.9 | **31,600** | 422.4 | 373.3 | +14.2 / +3.8 | 0.769 | +0.31 | 0.0596 | **6.12*** |
| `121912`, 10 ms | Non-REM (3636 s) | 96.5 | 23.5 | 121.4 | 171.5 | +57.8 / +19.3 | 0.881 | +1.15 | 0.0510 | — |
| `121912`, 10 ms | REM (194 s) | 255.9 | 1,148 | 382.4 | 460.1 | +3.5 / +2.5 | 1.049 | -0.53 | 0.0548 | — |
| `121912`, 40 ms | Awake (2496 s) | 777.9 | **98,407** | 437.5 | 356.7 | +13.1 / +3.6 | 0.787 | +1.05 | 0.0533 | **7.19*** |
| `121912`, 40 ms | Non-REM (3636 s) | 108.2 | 31.8 | 140.7 | 199.4 | +49.0 / +16.4 | 0.617 | +0.84 | 0.0597 | — |
| `121712`, 5 ms | Awake (4436 s) | 83.4 | — | 199.6 | 389.1 | +54.1 / — | 1.478† | — | 0.0588 | **1.20** |
| `121712`, 5 ms | Non-REM (1440 s) | 69.7 | — | 73.4 | 94.4 | +104.4 / — | 1.258† | — | 0.0506 | — |
| `121712`, 10 ms | Awake (4436 s) | 87.7 | 25.5 | 196.8 | 352.5 | +50.2 / +15.6 | 1.123† | +1.02 | 0.0574 | **1.23*** |
| `121712`, 10 ms | Non-REM (1440 s) | 71.6 | 8.6 | 73.8 | 86.8 | +99.5 / +49.2 | 0.987 | +1.13 | 0.0470 | — |
| `121712`, 40 ms | Awake (4436 s) | 189.4 | 90.1 | 261.7 | 355.0 | +41.9 / +12.9 | 0.684 | +1.01 | 0.0565 | **2.48*** |
| `121712`, 40 ms | Non-REM (1440 s) | 76.3 | 9.3 | 78.5 | 92.8 | +80.8 / +41.7 | 0.617 | +1.35 | 0.0707 | — |

**\*Drift-pedestal sensitivity (block-demeaning at $\Delta t=10$ ms, `cortical.json` `block_demean_10ms`):** The raw Awake slowing ratios are **confounded by ultra-slow within-bout drift pedestals** (on `121912 Awake`, $c_{\text{cross}}[0,1,2,5,10,20]/c_1=[1.301,1.000,1.109,0.678,0.483,0.347]$ and the longest-bout jackknife SE reaches $31.6$ s; on `121712 Awake`, $c_{\text{cross}}[0,1,2,5,10,20]/c_1=[0.890,1.000,0.841,0.502,0.189,0.095]$). Demeaning inside non-overlapping 10 s / 30 s / 60 s blocks collapses Awake while leaving Non-REM invariant:

| Session | State | Raw $\hat\tau_\times$ | 10 s demean ($c_{60}/c_1$) | 30 s demean ($c_{60}/c_1$) | 60 s demean ($c_{60}/c_1$) | $R_{\text{Aw/NR}}^\times$ (10 / 30 / 60 s) |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| `121912` | Awake | 590.9 ms | **77.4 ms** (0.161) | **90.7 ms** (0.275) | 221.3 ms (0.412) | **0.84 / 0.94 / 2.30** |
| `121912` | Non-REM | 96.5 ms | 92.6 ms (0.006) | 96.8 ms (0.009) | 96.1 ms (0.008) | — |
| `121712` | Awake | 87.7 ms | **48.5 ms** (0.033) | **52.4 ms** (0.056) | 54.8 ms (0.064) | **0.71 / 0.75 / 0.77** |
| `121712` | Non-REM | 71.6 ms | 68.5 ms (-0.042) | 69.7 ms (-0.040) | 70.9 ms (-0.042) | — |

Thus, after removing slow within-bout behavioral/vigilance drift pedestals (10–30 s), **Awake $\hat\tau_{\text{cross}}$ is actually *shorter* than or comparable to Non-REM** in both rat ACC sessions (`0.71–0.94×`), illustrating that baseline-relative slowing claims in freely behaving cortex require explicit detrending/stationarity checks alongside auto/cross decomposition.

*†Spike-sorting & heterogeneous-delay caveats:* `Q_cross > 1` on same-shank/tetrode pairs at short lags (e.g., `121712` `1.478/1.123`) can arise either from zero-lag spike-overlap shadowing or from heterogeneous $\pm 1$-bin delays between distinct units (Corollary 2a caveat); separating same- vs. cross-shank pairs was not performed because shank IDs were omitted from the compact `.npz` extract. Note also that in `121912` at $\Delta t=40$ ms (matching Sooter et al. 2026), $d_2$ is lower in Awake (`0.0533`) than Non-REM (`0.0597`), whereas at $\Delta t=10$ ms $d_2$ reverses (`0.0596` vs. `0.0510`).

### 5.2 Mouse Spontaneous Cortex, Time-Shift Adversarial Controls, and Subsampling Invariance

![Real cortical recordings](figures/fig4_cortical.png)

- **Key empirical finding — real single neurons are slower than collective modes ($\Delta t=10$ ms; dynamic $L_{\text{acf}}\le 10$ s, 199-shift $Z_{\text{ts}}$):**
  - `Richards ORB` ($n=153, 710$ s): real ($\hat\tau_\times=65.7$ ms, 10/30/60 s demean `52.6/62.9/67.2` ms, $\hat\tau_{\text{pop}}=72.6$ ms, $\hat\tau_{\text{auto}}=301.9$ ms, $d_2=0.0475$, $Z_{\text{cross}}=+186.8$, $Z_{\text{ts}}=+122.5$, $Z_{\text{asym}}=+2.65$) vs. circular time-shift (**$\hat\tau_{\text{pop}}=305.4$ ms**, $d_2=0.0722$, $Z_{\text{cross}}=-1.4$).
  - `Cori MOs` ($n=113, 87$ s): real ($109.2$ ms, demean `97.3/94.3/97.3` ms, $\hat\tau_{\text{pop}}=120.5$ ms, $\hat\tau_{\text{auto}}=261.0$ ms, $d_2=0.0388$, $Z_{\text{cross}}=+56.3$, $Z_{\text{ts}}=+47.0$) vs. shift (**$\hat\tau_{\text{pop}}=389.7$ ms**, $d_2=0.0610$, $Z_{\text{cross}}=-1.5$).
  - `Cori VISp` ($n=173, 87$ s): real ($50.1$ ms, demean `41.8/31.9/31.7` ms, $\hat\tau_{\text{pop}}=54.4$ ms, $\hat\tau_{\text{auto}}=218.7$ ms, $d_2=0.0449$, $Z_{\text{cross}}=+53.4$, $Z_{\text{ts}}=+46.1$) vs. shift (**$\hat\tau_{\text{pop}}=284.7$ ms**, $d_2=0.0513$, single-shift $Z_{\text{cross}}=+2.8$; 49-shift check gives real $Z_{\text{ts}}=43.55$, $p=0.020$, $0/49$ shifts $>1.96\sigma$).
  - `Cori ACA` ($n=108, 87$ s): real ($153.1$ ms, demean `117.6/135.5/137.8` ms, $\hat\tau_{\text{pop}}=158.9$ ms, $\hat\tau_{\text{auto}}=234.7$ ms, $d_2=0.0291$, $Z_{\text{cross}}=+86.4$, $Z_{\text{ts}}=+63.4$, $Z_{\text{asym}}=+2.26$) vs. shift (**$\hat\tau_{\text{pop}}=251.6$ ms**, $d_2=0.0549$, $Z_{\text{cross}}=-0.2$).
  - `Richards RSP` ($n=77, 710$ s): real ($704.6$ ms, demean `364.8/459.8/450.6` ms, $\hat\tau_{\text{pop}}=590.9$ ms, $\hat\tau_{\text{auto}}=422.5$ ms, $d_2=0.0492$, $Z_{\text{cross}}=+36.6$, $Z_{\text{ts}}=+25.6$; at $\Delta t=4$ ms $Q_\times=1.357$) vs. shift ($500.5$ ms, $d_2=0.0662$, $Z_{\text{cross}}=+0.9$).
  - `Richards SCm` ($n=53, 710$ s): real ($497.9$ ms, demean `314.8/377.3/413.4` ms, $\hat\tau_{\text{auto}}=3{,}222$ ms, $Z_{\text{cross}}=+28.4$ vs. `+43.0` under the earlier truncated 800 ms cap, $Z_{\text{ts}}=+19.7$) vs. shift ($\hat\tau_{\text{pop}}=719.2\to 2{,}609.6$ ms, $Z_{\text{cross}}=+1.0$); `MRN` ($n=25$): raw $2{,}616.9$ ms collapses to `194.8/479.3/618.8` ms under block-demeaning ($Z_{\text{cross}}=+6.4$, $Z_{\text{ts}}=+4.6$).
  - `Watson 121912` longest Awake bout: real ($\hat\tau_{\text{pop}}=475.2$ ms, $d_2=0.0587$, $Z_{\text{cross}}=+4.7$) vs. shift ($422.8$ ms, $d_2=0.0613$, $Z_{\text{cross}}=+1.1$).
  - `Watson 121712` longest Awake bout: real ($211.5$ ms, $d_2=0.0536$, $Z_{\text{cross}}=+35.4$) vs. shift (**$425.4$ ms**, $d_2=0.0646$, $Z_{\text{cross}}=-0.3$).
  - **Takeaway:** On real mouse/rat cortex, destroying all inter-neuronal coupling by time-shifting *lengthens* univariate $\hat\tau_{\text{pop}}$ in **9 of 13** tested recordings/areas (exceptions: `RSP` $590.9\to 500.5$ ms, `CA3` $31.7\to 29.2$ ms, `SUB` $103.4\to 102.6$ ms, and `Watson 121912` $475.2\to 422.8$ ms) and leaves $d_2$ relatively close to intact values (unlike the rate-matched Poisson surrogates used in Sooter et al. 2026), directly validating BRC's auto/cross separation. Notice also that dynamic $L_{\text{acf}}\le 10$ s corrected Bartlett inflation on ultra-slow subcortical units (e.g., `SCm` $+43.0\to +28.4$, `MRN` $+15.3\to +6.4$), and non-Gaussian spike kurtosis keeps $Z_{\text{ts}}<Z_{\text{cross}}$ (`ORB` $+122.5$ vs. $+186.8$, `Watson 121712 Awake` $+15.6$ vs. $+50.2$). Significant directed lag asymmetry ($Z_{\text{asym}}>2.2$) is detected in ORB ($+2.65$), ACA ($+2.26$), SUB ($+2.35$), and LS ($+2.37$).
- **Empirical subsampling invariance (all 11 areas, 10 random draws/fraction, $\Delta t=10$ ms):**
  - *Well-sampled / stationary areas:* `Cori VISp` ($n=35\to 173$): $\hat\tau_{\text{cross}}=49.5\pm 17.7, 52.3\pm 10.5, 52.8\pm 11.0, 50.7\pm 5.0, 50.1$ ms (vs. $\hat\tau_{\text{pop}}: 100.8\to 54.4$ ms); `Cori MOs` ($n=23\to 113$): $115.1\pm 36.1\to 109.2$ ms ($\hat\tau_{\text{pop}}: 172.2\to 120.5$ ms); `Cori SUB` ($n=15\to 76$): $96.8\pm 33.9\to 100.1$ ms; `Cori ACA` ($n=22\to 108$): $214.4\pm 135.3\to 153.1$ ms; `Richards ORB` ($n=31\to 153$): $48.7\pm 26.4, 82.5\pm 32.1, 67.6\pm 16.0, 67.7\pm 10.4, 65.7$ ms; `Richards SCs` ($n=15\to 74$): $322.7\pm 293.3\to 299.9$ ms.
  - *High-variance / noisy areas at small $n$:* `Richards MOs` ($n=14\to 68$): $302.2\pm 378.5\to 16.3$ ms; `Richards RSP` ($n=15\to 77$): $4{,}543\pm 8{,}145\to 704.6$ ms; `Richards SCm` ($n=11\to 53$): $2{,}306\pm 6{,}219\to 497.9$ ms; `Cori CA3` ($n=13\to 65$): $437.7\pm 809.3\to 33.2$ ms; `Cori LS` ($n=27\to 137$): $186.3\pm 225.3\to 76.3$ ms. *(Note: $\hat\tau_{\text{cross}}$ stabilizes cleanly once $n\gtrsim 40$ and drift is small, while $f_{\text{sub}}=0.2$ yields large upward tail variance when $Z_{\text{cross}}$ is weak or drift is present.)*

---

## 6. Scope, Limitations, and Weakest Step

1. **Subcritically coupled + slow shared external drive (`sub_plus_shared`):** Gate 3a eliminates *uncoupled* shared colored input ($\mathrm{FPR}=0.000$), and Gate 3b eliminates simultaneous shared drive for directed networks, but a *genuinely coupled subcritical* network driven by a slow *shared* exogenous input still passes Gates 1–3a with FPR $=0.825\text{--}0.950$. Separating intrinsic slow recurrence from exogenous slow shared drive inside an already-coupled circuit remains open without multi-region input recording or perturbation.
2. **Continuous-time symmetric homogeneous limit (Theorem 2):** In the continuous-time limit ($\Delta t\gg d_{\text{syn}}$), homogeneous symmetric OU coupling is provably indistinguishable from a single membrane-filtered shared OU input.
3. **Finite-$T$ Bartlett calibration:** Accurate for $\tau_{\text{in}}/T_{\text{tot}}\le 0.025$; above this, empirical flat-top SE slightly undercovers (FPR $=0.125$ at $0.050$) and circular time-shift permutation should replace it.
4. **Empirical cortical caveats:** The real recordings lack an independently tuned coupling parameter; only two sessions (same rat) have sleep/wake baseline states, and raw Awake slowing ($R_{\text{Awake/NREM}}^\times=6.12\times$ in `121912` vs. $1.23\times$ in `121712` at $\Delta t=10$ ms; `121912` longest-bout $\mathrm{SE}=31.6$ s) is confounded by ultra-slow within-bout drift pedestals (collapsing to `0.84–0.94×` and `0.71–0.75×` under 10–30 s block-demeaning while Non-REM remains stationary); non-Gaussian spike kurtosis keeps `Z_ts < Z_cross`; same-shank spike-overlap shadowing and heterogeneous $\pm 1$-bin conduction delays were not separated when evaluating `Q_cross > 1` at $\Delta t\le 10$ ms; and `steinmetz_cori` spontaneous duration is short ($87.1$ s).
5. **Model scope:** Benchmarks test mean-field and sparse directed ER Poisson branching and linear OU networks; nonlinear E/I LIF networks, multi-timescale/power-law critical modes, and non-stationary firing-rate drifts are not yet benchmarked.

---

## 7. Reproduction

All code and extracted cortical spike `.npz` files (`5.2 MB`) are in `submission/PC-010838/`:

```bash
# Fast verification (exact Thm 2 + Thm 1/Cor 2a/asym/Bartlett + all 4 cortical recordings + figures, ~5 min, 1 CPU core):
bash submission/PC-010838/run_all.sh --fast

# Full pipeline including Exp 1-4 Monte Carlo benchmark suite (~61 min, 1 CPU core):
bash submission/PC-010838/run_all.sh
```

Individual files: [brc_method.py](file://brc_method.py), [sim_models.py](file://sim_models.py), [verify_theorem2_exact.py](file://verify_theorem2_exact.py), [verify_theorems.py](file://verify_theorems.py), [run_benchmarks.py](file://run_benchmarks.py), [analyze_cortical.py](file://analyze_cortical.py), [make_figures.py](file://make_figures.py), [run_all.sh](file://run_all.sh).
Results JSONs: `results/theorem2_exact.json`, `results/theorems.json`, `results/benchmarks.json`, `results/cortical.json`.
Figures: `figures/fig1_theorems.png`, `figures/fig2_benchmarks.png`, `figures/fig3_colored_and_conv.png`, `figures/fig4_cortical.png`.
