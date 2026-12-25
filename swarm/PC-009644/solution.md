# Which Signatures of Neural Criticality Transfer from Spikes to Field Recordings?

## 1. Executive Summary & Transfer Matrix

Using exact analytical theory on the 2D periodic torus coupled with two independent spatial spiking models — a 2D spatial branching network (lattice and quenched random-gas topologies up to $L=60\text{ mm}$, $N=360{,}000$) and a 2D spatial E/I leaky integrate-and-fire (LIF) network ($N=10{,}000$, comparing spike-, unsigned synaptic-current-, and signed net-current LFP proxies) — we establish a quantitative **transfer hierarchy** for neural criticality signatures between sparsely subsampled spikes ($f = N_s/N$) and volume-conducted, filtered, and optionally thresholded local field potentials (LFPs).

| Criticality signature | Sparse spikes ($N_s=64$, $f=0.0016$) | Cont. LFP: disjoint tile (unfilt.) | Cont. LFP: $1/r$ overlap (unfilt.) | Cont. LFP: $1/r$ + causal syn. ($\tau_s=20\text{ ms}$) | Cont. LFP: $1/r$ + bandpass ($4\text{–}40\text{ Hz}$) | Thresholded LFP: $1/r$, bp $0.1\text{–}200\text{ Hz}$, $3\sigma$ | **Transfer verdict** |
|---|---|---|---|---|---|---|---|
| **MR branching ratio** $\hat{m}_{\mathrm{MR}}$ ($2\text{–}60\text{ ms}$) | Downward biased ($-0.01\text{ to }-0.11$; diverges down as $L$ grows at fixed $N_s$) | Moderately downward biased ($-0.01\text{ to }-0.03$) | **Transfers cleanly** ($\|\text{bias}\|\le 0.005$; max $0.0041$; $L$-invariant) | **Strictly upward biased** ($\ge\max(m, e^{-\delta t/\tau_s})$; $m=0\to 0.905$) | **Breaks** (flattens $m=0\to 0.713$, $m=0.99\to 0.866$) | **Breaks** (drops to $0.59\text{–}0.86$ at $m=0.85\text{–}0.995$) | **Conditional YES** (cont. unfiltered/broadband only; **Theorem 2**) |
| **Paired neg-lag spike–LFP** $\hat{m}_{s,V}(-k)$ | — | — | **Exact** ($0.000\to 0.987$) | **Exact pole cancellation** for Markovian $C_s$ ($0.000\to 0.987$ at $\tau_s=40\text{ ms}$; breaks for delayed/inhibitory LIF!) | **Exact pole cancellation** for causal filter + Markovian $C_s$ ($0.000\to 0.974$; DC-zero SNR drops as $m\to 1$) | N/A | **Conditional YES** (Markovian single-pole $C_s$ + causal filter; **Theorem 2B**) |
| **DFA exponent** ($128\text{ ms–}4.1\text{ s}$) | Attenuated toward $0.5$ ($0.52\text{–}1.01$ vs $0.58\text{–}1.24$) | Moderate attenuation ($0.56\text{–}1.00$) | **Transfers cleanly** ($0.51\text{–}1.19$ vs $0.51\text{–}1.24$) | Upward biased at small $m$ ($0.64$ at $m=0$), converges at $m\ge 0.98$ | **Destroyed** ($\alpha_{\mathrm{DFA}}=0.03\text{–}0.09$, anti-persistent) | **Crushed to $\approx 0.5\text{–}0.62$** (destroys true LRTC) | **YES for cont. unfilt./broadband; NO after bandpass or thresholding** |
| **Normalized DC susceptibility** $\chi(m)/\chi(m_0)$ | Gain ratio exact in linear regime (high noise; 44.5% abs. amp. MAPE) | Exact (unfilt.; lower SNR) | **Exact** (MAPE $6.7\%$ vs obs.) | **Exact** ($\int h_{\mathrm{syn}}dt = 1$; transient delayed) | **Breaks** (sign flips, $-1.48\text{ to }-37.1$) | N/A (binary event count drops as $m\to 1$) | **YES iff $\int h(t)\,dt \ne 0$ and $\tau_{\mathrm{hp}} \gg \tau_{\mathrm{net}}$** |
| **Variance ratio** $\mathrm{Var}(m)/\mathrm{Var}(m_0)$ | **Flattened** ($1.00\text{–}1.17$ vs $0.19\text{–}19.05$) | Attenuated ($0.35\text{–}4.54$) | **Transfers** ($0.20\text{–}14.32$ vs $0.19\text{–}19.05$) | Distorted ($0.02\text{–}28.2$; boosts high $m$) | **Breaks** (peaks $1.79$ at $m=0.99$, drops at $0.995$) | **Inverts** ($1.10\to 0.19$, drops $6\times$ as $m\to 1$) | **Continuous unfilt. only; Fano factor inflated by $\sum g_i^2/\sum g_i$** |
| **Avalanche size exponent** $\alpha$ ($4\text{ ms}$) | Decreases monotonically ($3.67\to 1.94$) | Rises monotonically ($0.10\to 1.56$) | — | — | — | **Pinned at $1.51\text{–}1.61$** across $m\in[0.85,0.995]$ ($z_{\exp}=+3.7\text{ to }+8.7$) | **NO** (false-positive scale invariance; depends on $\lambda,\Delta_E,\Theta,\Delta t$) |
| **Crackling relation / DCC** $\|\gamma_{\mathrm{pred}}-\gamma_{\mathrm{fit}}\|$ | $0.21\to 0.52$ (breaks at $4\text{ ms}$ bin) | — | — | — | — | **Severely broken** ($0.75\to 1.02$, worsens as $m\to 1$) | **NO** (fails in both modalities under $4\text{ ms}$ binning / $3\sigma$ thr.) |
| **Shape collapse error** $\mathcal{E}_{\mathrm{col}}$ | Poor ($0.16\text{–}0.28$) | Low ($0.02\text{–}0.04$) | — | — | — | **False low** ($0.03\text{–}0.08$ at all subcritical $m\ge 0.85$) | **NO** (thresholding + overlap create good collapse subcritically) |
| **Zero-lag pair corr.** $\bar{c}_{kl}$ | $\approx 0$ (no overlap) | Pure network ($0$ at $m=0$) | **Inflated** ($0.545$ at $m=0$; $0.893$ at $m=0.99$) | Further inflated | Further inflated | Drives $166\times$ joint $3\sigma$ tail excess at $m=0$ | **NO** (confounded by spatial overlap; **Theorem 1**) |

**Core non-obvious discovery (the overlap reversal):** In a 2D locally connected network, **spatial volume-conduction overlap has opposite effects on continuous vs thresholded criticality inference**: for *unfiltered continuous LFP*, $1/r$ overlap acts as a spatial low-pass filter that suppresses high-$|\mathbf{q}|$ diffusive modes and *reduces* the downward MR bias ($|\hat{m}_{\mathrm{MR}}-m|\le 0.0041$, invariant across $L=10\text{–}60\text{ mm}$), whereas for *thresholded LFP avalanches*, the same overlap pins $\alpha \approx 1.51\text{–}1.61$ with low collapse error ($\le 0.08$ for $m\in[0.85,0.99]$; $0.15$ at $m=0.995$) and $z_{\exp}\ge +3.7$ across strongly subcritical states ($m\in[0.85,0.995]$) while destroying crackling-noise consistency ($\mathrm{DCC}=0.75\text{–}1.02$) and inverting the variance trend.

**Core constructive remedy (Theorem 2B):** Single-modality continuous LFP cannot separate network recurrence $m$ from causal synaptic filtering $a=e^{-\delta t/\tau_s}$ because of an exact $(m,a)\leftrightarrow(a,m)$ permutation symmetry in its autocorrelation. In Markovian single-pole networks ($C_s(\mathbf{q},-k)=C_s(\mathbf{q},0)m_{\mathbf{q}}^{k}$, zero conduction delay, no oscillatory/inhibitory negative lobes), pairing LFP with even 64 sparsely sampled spikes and fitting the **negative-lag cross-covariance** $C_{s,V}(-k)$ (where LFP precedes spikes) cancels *any* causal linear filter pole — both slow synaptic low-pass ($\tau_s=40\text{ ms}$) and sharp causal bandpass ($4\text{–}40\text{ Hz}$, subject to $H(m^{-1})\neq 0$ SNR loss near DC) — identically, recovering $m$ to within $0.000\text{–}0.023$ across $m\in[0,0.99]$. We also explicitly demonstrate where this hypothesis breaks: in our delayed E/I LIF network (`bal_g4.0`, delay $1\text{ ms}$, inhibitory negative ACF lobe at $24\text{ ms}$), $C_{s,V}(-k)$ turns negative under $\tau_s=40\text{ ms}$ filtering and fails to recover $m$.

---

## 2. Prior Work & Gap Addressed

Only works whose full text/XML or arXiv/PubMed metadata we directly opened are cited in detail:

- **Pinheiro Neto, Spitzner & Priesemann (2022)**, *PLOS Comput. Biol.* 18:e1010678 (`PMC9733887`, `arXiv:1910.09984v3`; opened full XML). Introduced the 2D spatial branching network ($N=160{,}000$, $K=1000$, $\sigma=300\,\mu\text{m}$, $\delta t=2\text{ ms}$, $8\times 8$ array, $1/d_{ik}$ LFP, $0.1\text{–}200\text{ Hz}$ bandpass, $3\sigma$ peak-excursion threshold) and demonstrated that spatial overlap produces spurious power-law avalanche *size* distributions $P(S)$ in subcritical states while sparse spikes avoid overlap bias. It did **not** analyze the MR branching ratio on LFP (analyzing only avalanche-based $\hat{m}_{\mathrm{av}}$, while citing their MR estimator), autocorrelation decay, DFA, susceptibility/variance, crackling-noise relation, shape collapse, causal synaptic filtering, analytical bias bounds, or held-out perturbation prediction.
- **Srinivasan, Ribeiro, Kells & Plenz (2024)**, *Sci. Rep.* 14:19329 (`PMC11335857`; opened full XML). Showed that temporal coarse-graining and coincident-firing thresholds rescue quadratic avalanche scaling ($\chi=2$) under fractional subsampling in an all-to-all E/I branching model and awake mouse 2-photon data, explicitly leaving out the volume-conducted/filtered field transformation.
- **Hengen & Shew (2025)**, *Neuron* 113:2582 (`PMC12374783`; opened full XML). Synthesized 140 datasets (2003–2024) arguing that historical spike-vs-LFP avalanche disagreements arose from analytical thresholding/coarse-graining choices; does not derive spike-to-LFP bias bounds across multi-signature estimators or perturbation responses.
- **Stefens et al. (2026)**, *bioRxiv* 2026.10.12.757995 (`PMC13742520`; opened full XML). Decomposed overlapping 2-photon calcium avalanches via convolutional NMF (**`seqNMF`**, with `Suite2p` extraction) in awake mouse visual cortex; does not treat extracellular LFP volume conduction or filtering transfer.
- **Tao, Wang & Huang (2025)**, *Phys. Rev. E* 111:044129 (PMID `40411108`; opened PubMed abstract only). Analyzed time-series thresholding definitions (above threshold vs above zero) in the Kinouchi–Copelli branching model.
- **O'Byrne & Jerbi (2026)**, `arXiv:2612.31634v1` (`edgeofpy`; opened arXiv abstract only). Open-source toolbox comparing criticality metrics (avalanches/DCC, edge of chaos, synchrony, covariance stability) and explicitly warning of upward finite-sample DCC bias and fit-range dependence (relevant to our lower-$n$ near-critical point $m=0.995$, $n=1{,}019$), without deriving spike-to-LFP spatial-overlap/filter transfer bounds.
- Additional problem-entry context checked via web search summaries only (not opened in full): Girardi-Schappo (*J. Phys. Complex.* 2:031003, 2021), Munn et al. (*Nat. Commun.* 14:6846, 2023), Solovyeva et al. (*bioRxiv* 2026.10.11.758173v1), Dehghani et al. (*Front. Physiol.* 3:302, 2012), Hahn et al. (*J. Neurophysiol.* 104:3312, 2010), Porcaro & Corbetta (*Bioengineering* 13:1401, 2026).

---

## 3. Exact Model & Analytical Theory

### 3.1 Models and Observation Operators

1. **2D spatial branching network** ([sim_branching.cpp](file://sim_branching.cpp)):
   $N = L_g^2$ binary neurons ($s_i(t)\in\{0,1\}$) on an $L\times L$ periodic torus ($d_N=0.1\text{ mm}$, density $\rho=100/\text{mm}^2$; primary $L_g=200$, $L=20\text{ mm}$, $N=40{,}000$; convergence up to $L_g=600$, $L=60\text{ mm}$, $N=360{,}000$). Each active neuron spawns $\mathrm{Poisson}(m)$ offspring with rounded 2D Gaussian displacements ($\sigma=0.3\text{ mm}$) and spiral coalescence compensation (activating the nearest quiescent site if occupied), plus external drive $h_0 = \bar{s}(1-m)$ fixing stationary rate $r=1\text{ Hz}$ ($\bar{s}=r\delta t=0.002$ at $\delta t=2\text{ ms}$; low-rate control at $r=0.1\text{ Hz}$). Measured parent-to-child $\hat{m}_{\mathrm{true}}$ matches $m$ to $\le 2\times 10^{-4}$ in every run. A **quenched random-gas replica** (`mode=quenched_rg`, $N=40{,}000$, $K=1000$, distance-sorted Gaussian neighbors, $d_0=10\,\mu\text{m}$ dead zone) replicates Pinheiro Neto et al. (2022) topology verbatim.

2. **2D spatial E/I LIF network** ([sim_lif2d.cpp](file://sim_lif2d.cpp)):
   $N=10{,}000$ ($100\times 100$ torus, $L=10\text{ mm}$, 80% E / 20% I) current-based LIF neurons ($\tau_m=20\text{ ms}$, $\tau_{\mathrm{ref}}=2\text{ ms}$, delay $1\text{ ms}$, $V_{\mathrm{th}}=20\text{ mV}$, exponential AMPA $\tau_E=5\text{ ms}$ and GABA $\tau_I=10\text{ ms}$, $K_{\mathrm{out}}=100$, $\sigma_E=0.4\text{ mm}$, $\sigma_I=0.25\text{ mm}$, $\delta t=0.5\text{ ms}$, convergence check at $0.25\text{ ms}$). Generates three biophysical LFP proxies simultaneously: volume-conducted spikes (`spike_lfp`), unsigned synaptic current $|I_E|+|I_I|$ (`abs_curr`), and signed net synaptic current $I_E-|I_I|$ (`net_curr`).

3. **Virtual electrode array & LFP operator**:
   An $8\times 8$ array ($N_E=64$, default spacing $\Delta_E=0.5\text{ mm}$, dead zone $d_0=0.01\text{ mm}$, centered on torus) produces:
   - *Subsampled spikes*: closest unique neuron per electrode (`raster64_grid`) and nested random subsets $N_s\in\{64,160,640,2560,16000\}$.
   - *Continuous LFP*: $V_k(t) = (h * \sum_{i=1}^N K_\lambda(\|\mathbf{x}_k - \mathbf{r}_i\|)\, s_i)(t)$ with 11 spatial kernels: disjoint Voronoi tiles (`no_overlap`), screened $e^{-r/\lambda}/\sqrt{r^2+d_0^2}$ ($\lambda\in\{0.05,0.2,0.5,1.0,2.0,4.0\}\text{ mm}$), unscreened $1/\sqrt{r^2+d_0^2}$ (`unscreened_1r`), and Gaussians ($\lambda\in\{0.25,0.5,1.0\}\text{ mm}$). Temporal filters $h$: unfiltered (`none`), causal exponential synaptic $h_{\mathrm{syn}}(t)=(1-a)a^{t/\delta t}$ ($a=e^{-\delta t/\tau_s}$, $\tau_s\in\{5,10,20,40\}\text{ ms}$), 2nd-order Butterworth bandpass (`bp_0.1_200`, `bp_1_100`, `bp_4_40`, `bp_30_100`; zero-phase `sosfiltfilt` and causal `sosfilt`), and combined `synbp_10_0.1_200`.
   - *Thresholded LFP events*: per-channel z-scoring followed by positive-excursion peak detection (`peak_exc`, matching Pinheiro Neto et al. 2022 Sec. 4.7) or upward threshold crossing (`thr_cross`) at $\Theta\in\{1.5,2,3,4\}\sigma$, binned at $\Delta t\in\{2,4,8,16\}\text{ ms}$ (and mean-ISI adaptive binning).

### 3.2 Exact Analytical Theorems (implemented in [theory.py](file://theory.py))

**Theorem 1 (Overlap variance, Fano, and tail-coincidence decomposition).**
For array-summed unfiltered LFP $\bar{V}(t)=\sum_i g_i s_i(t)$ with $g_i=\sum_{k=1}^{N_E} K_\lambda(\|\mathbf{x}_k-\mathbf{r}_i\|)$:
1. *DC susceptibility*: $\chi_{\bar{V}} = \partial\mathbb{E}[\bar{V}]/\partial h = \bar{g}/(1-m)$ (exact for unfiltered and any unit-integral causal low-pass filter; collapses to $0$ asymptotically under DC-blocking bandpass filtering).
2. *Poisson ($m=0$) variance & Fano factor*: $\mathrm{Var}(\bar{V})/\mathbb{E}[\bar{V}] = (1-\bar{s})\,\sum_i g_i^2/\sum_i g_i$ (simulation check: `18.27` vs theory `18.24` for $1/r$ at $m=0$; `1.00` for `no_overlap`).
3. *Spurious cross-electrode correlation ($m=0$)*: $C_{kl}^{\mathrm{overlap}} = (\sum_i G_{ki}G_{li})/\sqrt{(\sum_i G_{ki}^2)(\sum_j G_{lj}^2)}$, which in the CLT Gaussian regime amplifies joint $3\sigma$ threshold exceedances by $\Phi_2(-\Theta,-\Theta;\rho_{kl})/[1-\Phi(\Theta)]^2$ (`166.2×` for $1/r$ nearest neighbors, `184.5×` for Gaussian $\lambda=0.5\text{ mm}$, `1.0×` for `no_overlap`).
4. *Subsampled spike Fano attenuation*: $\mathrm{FF}_{\mathrm{sub}} = 1 - \bar{s} + f(\mathrm{FF}_{\mathrm{pop}} - 1 + \bar{s})$, which explains why `sub_64` ($f=0.0016$) gives `FF = 1.00–1.15` even as `pop_A` jumps from `1.00` to `102.47`.

**Theorem 2 (Unified 2D spatiotemporal + filter-pole autocovariance & bias bounds).**
In the sparse-firing linear-noise approximation on the periodic $L_g\times L_g$ torus, let $m_{\mathbf{q}} = m\,\mathrm{Re}\,\hat{w}(\mathbf{q})$ be the mode branching factor ($\hat{w}(\mathbf{0})=1$, $|m_{\mathbf{q}}|\le m$) and $\sigma_\eta^2 = \bar{s}(1-\bar{s}) / \langle (1-m_{\mathbf{q}}^2)^{-1}\rangle_{\mathbf{q}}$. Convolving with a causal exponential filter of pole $a=e^{-\delta t/\tau_s}$ yields the exact closed-form autocovariance ($k\ge 0$):
$$C_{\bar{V}}(k) = \frac{1}{N}\sum_{\mathbf{q}} |\hat{g}(\mathbf{q})|^2\,\frac{\sigma_\eta^2}{1-m_{\mathbf{q}}^2}\,\frac{(1-a)(1+am_{\mathbf{q}})}{(1+a)(1-am_{\mathbf{q}})}\,\frac{a(1-m_{\mathbf{q}}^2)\,a^k - m_{\mathbf{q}}(1-a^2)\,m_{\mathbf{q}}^k}{(a-m_{\mathbf{q}})(1+am_{\mathbf{q}})}.$$
For uniformly subsampled spikes ($f=N_s/N$), $|\hat{g}(\mathbf{q})|^2/N \to f[f N\delta_{\mathbf{q},\mathbf{0}} + (1-f)]$. Three exact consequences follow immediately:
1. **2D diffusive downward bias (unfiltered):** Sparse spikes and small-$\lambda$ LFPs weight high-$|\mathbf{q}|$ modes whose autocorrelation decays as $m^k/k$ in 2D, pulling $\hat{m}_{\mathrm{MR}}(k)$ strictly **below** $m$. At fixed electrode count $N_s$, $f=N_s/N \propto L^{-2}$ drives $\hat{m}_{\mathrm{MR}}\to$ lower values as $L$ grows. Spatial overlap ($\lambda\to\infty$) acts as a low-pass filter on $|\hat{g}(\mathbf{q})|^2$, suppressing high-$|\mathbf{q}|$ modes and **eliminating** this downward bias.
2. **Causal low-pass upward bias bound & permutation degeneracy:** For a single mode with $m,a\in(0,1)$, the two terms in the numerator have opposite signs, so the instantaneous decay ratio satisfies $m_{\mathrm{eff}}(k) = r_Y(k+1)/r_Y(k) > \max(m,a)$ for every finite $k\ge 0$, converging monotonically from above to $\max(m,a)$ as $k\to\infty$ (with removable limit $r_Y(k)=a^k[1+k(1-a^2)/(1+a^2)]$ at $m=a$; at $m=0$, $r_Y(k)=a^k$ identically so $m_{\mathrm{eff}}(k)=a$, while $m<0$ breaks monotonicity). Moreover, $r_Y(k;m,a) \equiv r_Y(k;a,m)$, so single-modality filtered LFP autocorrelation cannot distinguish the network pole from the synaptic pole.
3. **Bandpass distortion:** By Wiener–Khinchin, $C_{V_{\mathrm{bp}}}(k) = \mathcal{F}^{-1}[|H_{\mathrm{bp}}(\omega)|^{p} S_V(\omega)]$ ($p=4$ zero-phase, $p=2$ causal). AC-coupling removes $\omega\approx 0$, producing negative ACF lobes, collapsing DFA to $<0.1$, and compressing $\hat{m}_{\mathrm{MR}}$ into a flat curve independent of $m$.

**Theorem 2B (Causal negative-lag spike–LFP pole cancellation — Markovian single-pole hypothesis).**
Suppose the underlying unfiltered spike–field mode cross-covariance has strictly single-pole geometric decay $\hat{C}_{s,V}(\mathbf{q},-k-j) = \hat{C}_{s,V}(\mathbf{q},0)\,m_{\mathbf{q}}^{k+j}$ for all $k,j\ge 0$ (zero conduction delay, no oscillatory or inhibitory negative-feedback lobes). Then for *any* stable causal linear temporal filter $V_{\mathrm{filt}}(t) = \sum_{j=0}^{\infty} h_j V(t-j)$ (low-pass, high-pass, or bandpass) and any negative lag $-k\le 0$ (where LFP precedes spikes):
$$\hat{C}_{s,V_{\mathrm{filt}}}(\mathbf{q}, -k) = \sum_{j=0}^{\infty} h_j\,\hat{C}_{s,V}(\mathbf{q}, -k-j) = \hat{C}_{s,V}(\mathbf{q}, 0)\, H\!\left(m_{\mathbf{q}}^{-1}\right)\, m_{\mathbf{q}}^{k} \qquad \forall\, k\ge 0,$$
provided $H(m^{-1})\neq 0$. Every causal filter pole collapses into a lag-independent scalar gain $H(m_{\mathbf{q}}^{-1})$, breaking the $(m,a)\leftrightarrow(a,m)$ degeneracy and recovering the pure network pole $m$ even when $\tau_s\gg\tau_{\mathrm{net}}$ or under narrow causal bandpass filtering. **Key caveats verified in Part F:** (i) *Zero-phase* filtering (`sosfiltfilt`) introduces anti-causal taps $h_j\neq 0$ ($j<0$) and violates cancellation; (ii) *Non-Markovian* dynamics (conduction delays or inhibitory negative-feedback lobes, as in `sim_lif2d`) violate the geometric hypothesis and break cancellation; (iii) under *causal bandpass* filtering, $H(m^{-1})\to 0$ as $m\to 1$ (`bp_causal_4_40`: $0.406$ at $0.85 \to 0.242$ at $0.95 \to 0.0251$ at $0.99 \to 0.0071$ at $0.995$), strongly attenuating the $\mathbf{q}=\mathbf{0}$ mode SNR near criticality relative to $\mathbf{q}\neq\mathbf{0}$ modes.

**Global theory-vs-simulation accuracy (Part A, all 17 runs $\times$ 11 kernels, zero free parameters, with steady-state filter initialization `lfilter_zi`):**
- Unfiltered ($n=187$): $\mathrm{MAE}(\hat{m}_{\mathrm{MR}}) = \mathbf{0.00184}$, $\max = 0.00915$
- Causal synaptic ($n=440$): $\mathrm{MAE}(\hat{m}_{\mathrm{MR}}) = \mathbf{0.00158}$, $\max = 0.01004$
- Bandpass ($n=440$): $\mathrm{MAE}(\hat{m}_{\mathrm{MR}}) = \mathbf{0.00233}$, $\max = 0.02550$
- Combined `synbp_10_0.1_200` ($n=187$): $\mathrm{MAE}(\hat{m}_{\mathrm{MR}}) = \mathbf{0.00481}$, $\max = 0.06216$ (and `A_m0.000_s11` `syn_40` variance `401.97` vs theory `410.59`, `unscreened_1r` `synbp10` `var/th_var = 0.93–1.05` across all $m$; across all 187 entries including `no_overlap`, `var/th_var = 0.812–1.176`, mean `1.011`; the single `0.062` max on `A_m0.000_s11` `no_overlap` reflects finite-length $0.1\text{ Hz}$ `sosfiltfilt` end-transient variance on a $300\text{ s}$ Poisson trace with mean `2.0`, confirmed symmetrically centered on `var/syn_10 = 1.00` in independent Poisson checks. Part B `synbp_10_0.1_200` was likewise cleanly rerun: `MAE=0.0111–0.0139`, `quenched` `m=0/0.95/0.99`: `0.8529/0.9601/0.9883`).

---

## 4. Quantitative Results

### 4.1 Continuous MR Branching Ratio & DFA (Part A, $L=20\text{ mm}$, $N=40{,}000$, $T=300\text{ s}$)

![Figure 1: Overlap reversal, MR transfer across modalities, and filter-pole upward bias](figures/fig1_overlap_reversal_and_mr.png)

Means $\pm$ SE across 3 seeds ($m=0,0.95,0.99$) or 2 seeds ($m=0.85,0.90,0.98,0.995$). White-noise guard sets $\hat{m}_{\mathrm{MR}}=0$ when lag 1–5 autocorrelation amplitude falls below $3/\sqrt{T}=0.00775$.

| True $m$ | `pop_A` ($f=1$) | `sub_64` ($0.0016$) | LFP tile (none) | LFP $1/r$ (none) | LFP $1/r$ (`syn_20`) | LFP $1/r$ (`bp_4_40`) | ThrLFP $1/r$ ($3\sigma$) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.000 | 0.0000 | 0.0000 | 0.0000 | 0.0000 | **0.9047** $\pm$ 0.0012 | **0.7132** $\pm$ 0.0008 | 0.0039 $\pm$ 0.0001 |
| 0.850 | 0.8509 $\pm$ 0.0018 | 0.7369 $\pm$ 0.0230 | 0.8239 $\pm$ 0.0056 | **0.8465** $\pm$ 0.0010 | 0.9344 $\pm$ 0.0006 | 0.8027 $\pm$ 0.0004 | 0.5882 $\pm$ 0.0042 |
| 0.900 | 0.8985 $\pm$ 0.0004 | 0.8261 $\pm$ 0.0159 | 0.8819 $\pm$ 0.0019 | **0.8959** $\pm$ 0.0011 | 0.9474 $\pm$ 0.0000 | 0.8264 $\pm$ 0.0019 | 0.6723 $\pm$ 0.0006 |
| 0.950 | 0.9499 $\pm$ 0.0005 | 0.9113 $\pm$ 0.0065 | 0.9338 $\pm$ 0.0028 | **0.9466** $\pm$ 0.0011 | 0.9673 $\pm$ 0.0005 | 0.8496 $\pm$ 0.0011 | 0.7549 $\pm$ 0.0112 |
| 0.980 | 0.9796 $\pm$ 0.0006 | 0.9640 $\pm$ 0.0010 | 0.9641 $\pm$ 0.0004 | **0.9775** $\pm$ 0.0005 | 0.9846 $\pm$ 0.0003 | 0.8632 $\pm$ 0.0008 | 0.8187 $\pm$ 0.0107 |
| 0.990 | 0.9898 $\pm$ 0.0003 | 0.9801 $\pm$ 0.0009 | 0.9779 $\pm$ 0.0012 | **0.9887** $\pm$ 0.0003 | 0.9920 $\pm$ 0.0002 | 0.8659 $\pm$ 0.0013 | 0.8417 $\pm$ 0.0071 |
| 0.995 | 0.9951 $\pm$ 0.0003 | 0.9912 $\pm$ 0.0003 | 0.9838 $\pm$ 0.0001 | **0.9938** $\pm$ 0.0004 | 0.9955 $\pm$ 0.0003 | 0.8682 $\pm$ 0.0003 | 0.8592 $\pm$ 0.0154 |

Notice the **exact overlap progression** at $m=0.95$: `no_overlap` `0.9338` $\to$ `screened_0.20` `0.9339` $\to$ `0.50` `0.9353` $\to$ `1.00` `0.9374` $\to$ `2.00` `0.9401` $\to$ `unscreened_1r` `0.9466` (matching Theorem 2 to $\le 0.0012$ at every point). And delayed lags (`k=15..80`) rescue sparse `sub_64` at $m\ge 0.95$ (`0.9555`, `0.9755`, `0.9882`, `0.9945`) and reduce `syn_20` upward bias when $\tau_s < \tau_{\mathrm{net}}$ (`0.9542` at $m=0.95$; `0.9897` at $m=0.99$).

**DFA long window ($128\text{ ms–}4.1\text{ s}$):** `LFP 1/r none` tracks `pop_A` within $0.001\text{–}0.046$ across all $m$ (`0.507, 0.581, 0.613, 0.718, 0.911, 1.087, 1.191` vs `0.509, 0.583, 0.614, 0.733, 0.936, 1.100, 1.237`), whereas `raster64` is attenuated (`0.502–0.975`), `bp_4_40` collapses to `0.034–0.094`, and thresholded $3\sigma$ LFP is crushed to `0.517–0.618`.

### 4.2 Avalanche Exponents, Crackling Relation, Shape Collapse & Sensitivity

![Figure 2: Avalanche size exponent, crackling noise DCC violation, and DFA transfer](figures/fig2_avalanches_crackling_dfa.png)

Truncated discrete power-law MLE on $S\in[2,x_{\max}]$ and $D\in[2,25]$ ($\Delta t=4\text{ ms}$, `bp_0.1_200`, `peak_exc`, $3\sigma$):
- **Spikes (`raster64_grid`)**: $\alpha$ drops monotonically from `3.669` ($m=0$, $z_{\exp}=-7.9$) $\to$ `2.693` ($0.85$) $\to$ `2.525` ($0.90$) $\to$ `2.345` ($0.95$, $z_{\exp}=+4.0$) $\to$ `2.121` ($0.98$) $\to$ `2.014` ($0.99$) $\to$ `1.936` ($0.995$, $z_{\exp}=+9.9$).
- **Thresholded $1/r$ LFP**: Rejects Poisson ($m=0$: $\alpha=1.364$, $z_{\exp}=-21.6$, $\mathcal{E}_{\mathrm{col}}=0.454$), then **pins $\alpha$ flat at `1.508–1.614`** with strong rejection of exponential ($z_{\exp}=+3.7\text{ to }+8.7$) and low shape-collapse error ($\mathcal{E}_{\mathrm{col}}=0.030\text{–}0.152$) across every subcritical state $m\in[0.85,0.995]$. However, truncated **lognormal still outperforms power law** at every $m\le 0.99$ (`LLR_LN = -930` at $m=0$, `-53` at $0.90$, `-33` at $0.95$, `-4.8` at $0.99$), and the **crackling-noise relation fails severely**: $\mathrm{DCC}=0.749$ ($0.85$) $\to 0.796$ ($0.90$) $\to 0.901$ ($0.95$) $\to 0.956$ ($0.98$) $\to 1.024$ ($0.99$) $\to 0.917$ ($0.995$).
- **Thresholded disjoint-tile LFP (`no_overlap`)**: At $m=0$, produces degenerate distributions ($\alpha=0.104$ clipped at lower bound, $z_{\exp}=-1.7$, $n=1{,}715$). For $m\ge 0.85$, local 16-neuron coarse-graining yields $\alpha$ rising smoothly from `0.976` to `1.564` (never falsely pinned at $1.5$ across low $m$), though $\mathrm{DCC}$ remains `0.69–1.39`.
- **Sensitivity at $m=0.95$ (`A_m0.950_s41`, `unscreened_1r`)**:
  - *Filter*: `none` $\alpha=1.634$, `syn_10` $1.490$, `syn_20` $1.431$, `synbp_10_0.1_200` $1.503$ (`KS=0.029`, `z_exp=+5.5`, `DCC=1.099`, `col=0.066`, `n=1,719`), `bp_1_100` $1.588$, `bp_4_40` $1.460$, `bp_30_100` $1.547$ (with $\mathrm{DCC}=0.78\text{–}1.32$). Notably, even pure **Poisson ($m=0$) + `syn_20` + $1/r$ + $3\sigma$** beats exponential ($z_{\exp}=+3.4$, $\mathrm{KS}=0.029$, $\mathcal{E}_{\mathrm{col}}=0.038$; $\alpha=2.262$, lognormal still favored by `LLR_LN=-20.0`).
  - *Threshold & detection rule*: $\Theta=1.5\to 2\to 3\to 4\sigma$ shifts $\alpha$ from `1.361 → 1.455 → 1.627 → 1.773`; switching `peak_exc` $\to$ `thr_cross` at $3\sigma$ drops $\alpha$ `1.627 → 1.468`, $\tau$ `2.378 → 1.973`, raising $\mathrm{DCC}$ `0.903 → 1.068`.
  - *Bin width*: $\Delta t=2\to 4\to 8\to 16\text{ ms}$ shifts $1/r$ LFP $\alpha$ from `1.827 → 1.627 → 1.407 → 1.175`, and `raster64` spike $\alpha$ from `2.853 → 2.312 → 1.891 → 1.602` (temporal coalescence mimics $\alpha\approx 1.6$ even on subcritical spikes at $\Delta t=16\text{ ms}$).
  - *Electrode spacing* ($\Delta_E=0.2\to 0.5\to 1.0\to 2.0\text{ mm}$ at $m=0.95$): continuous `1r` MR improves monotonically (`0.9461 → 0.9477 → 0.9488 → 0.9496`), while thresholded `1r` $\alpha$ swings from **`1.214 → 1.583 → 1.899 → 2.197`**.

### 4.3 Held-Out Perturbation Response Test (Part A $\to$ Part E, 800 trials)

![Figure 3: Held-out global step response, relaxation time prediction, and susceptibility transfer](figures/fig3_perturbation_and_susceptibility.png)

In Part E1, an independent RNG ensemble (800 trials; 600 at $m=0.995$) received a held-out global step $\Delta h = 10^{-3}(1-m)$ (raising rate by 50% in the $>99.7\%$ linear regime) and a localized Gaussian pulse ($w=0.2\text{ mm}$). Predicting held-out responses *solely* from Part A spontaneous $\hat{m}_{\mathrm{MR}}$ across $m\in[0.85,0.995]$:

| Spontaneous estimator | $\hat{\tau}_{\mathrm{rel}}$ MAPE vs true $-\delta t/\ln m$ | $\hat{\tau}_{\mathrm{rel}}$ MAPE vs obs. E1 | Step amp. $1/(1-\hat{m})$ MAPE | Gain ratio $\chi/\chi(0.90)$ MAPE vs obs. |
|---|---:|---:|---:|---:|
| `pop_A` ($f=1$) | **1.2%** | 12.4% | **1.2%** | **3.7%** |
| **`LFP 1/r` (unfilt.)** | **9.4%** | **14.2%** | **9.2%** | **6.7%** |
| `LFP 1/r` (`bp_0.1_200`) | 15.7% | 18.7% | 15.5% | 13.3% |
| `LFP 1/r` (`synbp_10_0.1_200`) | 23.8% | 31.8% | 22.7% | 22.9% |
| `LFP tile` (unfilt.) | 37.7% | 39.0% | 37.1% | 26.3% |
| `raster64` (grid spikes) | 37.8% | 39.1% | 37.2% | 25.8% |
| `sub_64` (random spikes) | 45.8% | 48.1% | 44.5% | 4.7%* |
| `LFP 1/r` (`syn_20`) | 59.3% | 60.4% | 56.4% | 25.0% |
| `LFP 1/r` (`bp_4_40`) | 69.2% | 69.2% | 67.9% | 54.9% |
| `ThrLFP 1/r` ($3\sigma$) | 84.2% | 84.3% | 82.0% | 47.4% |

*\*`sub_64` ratio partially cancels its multiplicative downward bias on $1-\hat{m}$, while failing on absolute $\tau_{\mathrm{rel}}$ (45.8%) and step amplitude (44.5%).*

Directly measured held-out susceptibility ratios $\chi(m)/\chi(0.90)$ confirm Theorem 1 across a $30\times$ dynamic range: theory (finite-$T_{\mathrm{on}}$) `[0.67, 1.00, 2.00, 4.99, 9.96, 19.40]`; `pop_A` `[0.67, 1.00, 2.03, 4.73, 11.16, 19.64]`; `LFP 1/r none` `[0.66, 1.00, 2.11, 4.51, 11.02, 19.02]`; `LFP 1/r syn_20` `[0.66, 1.00, 2.11, 4.50, 11.05, 18.96]`; `bp_causal_0.1_200` decays to `[0.70, 1.00, 1.88, 3.30, 5.86, 11.37]`; `bp_causal_4_40` flips sign (`[-1.48, 1.00, 1.74, 5.69, -4.37, -37.11]`). Localized pulse RMS spatial spread (mm) for $m=0.95,0.98,0.99,0.995$: measured `[2.24, 2.87, 4.09, 5.16]` vs exact diffusion theory $\sqrt{2w^2 + 2\sigma^2 m/(1-m)} =$ `[1.87, 2.98, 4.23, 5.99]`. (At $m=0.85,0.90$, torus-wide excess activity was below single-baseline subtraction noise, clipping to `0.00`.)

### 4.4 Theorem 2B: Causal Negative-Lag Pole Cancellation (Part E2 & B5)

![Figure 5: Theorem 2B causal negative-lag spike-LFP cross-covariance pole cancellation](figures/fig5_theorem2b_xcorr.png)

In Part B5, swapping the pole pair $\{m, a\}=\{0.90, 0.81873\}$ produces nearly indistinguishable single-modality LFP autocorrelations (`MR30 = 0.9226` vs `0.9272`; lag-1..15 ACF matches within `0.0005–0.015`). In Part E2 ($T=250{,}000$ steps = $500\text{ s}$), negative-lag cross-correlation $C_{s,V}(-k)$ (LFP precedes spikes) cancels *both* $\tau_s=40\text{ ms}$ low-pass and causal $4\text{–}40\text{ Hz}$ bandpass identically:

| True $m$ | Auto `syn_40` | Auto `bp_causal_4_40` | Neg-lag `pop_A × syn_40` | Neg-lag `raster64 × syn_40` | Neg-lag `pop_A × bp_c_4_40` | Neg-lag `raster64 × bp_c_4_40` |
|---:|---:|---:|---:|---:|---:|---:|
| 0.00 | **0.9512** | **0.6532** | **0.0000** | **0.0000** | **0.0000** | **0.0000** |
| 0.85 | 0.9628 | 0.7992 | **0.8620** | **0.8361** | **0.8464** | **0.8445** |
| 0.90 | 0.9686 | 0.8213 | **0.9025** | **0.8915** | **0.9026** | **0.8766** |
| 0.95 | 0.9790 | 0.8624 | **0.9492** | **0.9377** | **0.9497** | **0.9385** |
| 0.99 | 0.9950 | 0.8885 | **0.9917** | **0.9867** | **0.9825** | **0.9737** |

Zero-phase `bp_0.1_200` (`sosfiltfilt`) leaks anti-causally at $m=0$ (`raster64`: `xc(-1)=0.0336` vs `xc(0)=0.1346`; `pop_A`: `xc(-1)=0.1744` vs `xc(0)=0.7159`, ~24–25% leakage; `sub_640`: `xc(-1)=0.0245` vs `xc(0)=0.0908`), confirming that causality is essential.

**Explicit breaking case & DC-zero SNR test (Part F, [test_thm2b_limits.py](file://test_thm2b_limits.py)):** On `sim_lif2d` `bal_g4.0` ($60\text{ s}$, conduction delay $1\text{ ms}$, inhibitory negative ACF lobe starting at lag $12 = 24\text{ ms}$, `pop_A MR30 = 0.8286`), the Markovian single-pole hypothesis fails: `abs_1r + syn_40` negative-lag cross-correlation flips sign at lag $-1$ (`xc_neg[0..5] = [0.0825, -0.0025, -0.0778, -0.1448, -0.2031, -0.2524]`, giving `mr_neg = 0.0000`), and `spk_1r + syn_40` flips sign at lag $-5$ (`[0.3886, 0.2795, 0.1857, 0.0960, 0.0124, -0.0635]`, `mr_neg = 0.5532`). Under `bp_causal_4_40`, exact impulse-response evaluation yields $|H(m^{-1})| = 0.4061$ ($m=0.85$), $0.3784$ ($0.90$), $0.2423$ ($0.95$), $0.0780$ ($0.98$), $0.0251$ ($0.99$), and $0.0071$ ($0.995$), explaining the growing DC-zero SNR penalty near criticality (compare `bp_causal_0.1_200`: `0.9529, 0.9598, 0.9546, 0.9116, 0.8367, 0.7047`; `syn_40`: `0.2547, 0.3389, 0.5063, 0.7194, 0.8368, 0.9111`).

### 4.5 Convergence Tables, Limiting Cases & Cross-Model Verification

![Figure 4: System-size convergence, time-step convergence, and 2D E/I LIF cross-model check](figures/fig4_convergence_and_lif.png)

**System-size convergence ($L=10,20,40,60\text{ mm}$; $L=60\text{ mm}$, $N=360{,}000$ beyond PMC9733887's $L=40\text{ mm}$):**

| $m$ | $L$ (mm) | $N$ | `pop_A` MR | `sub_64` MR | `LFP 1/r` MR | `LFP tile` MR | ThrLFP $1/r$ $\alpha$ (DCC) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.95 | 10 | 10,000 | 0.9485 | 0.9332 | 0.9451 | 0.9292 | 1.618 (0.971) |
| 0.95 | 20 | 40,000 | 0.9495 | 0.9200 | 0.9458 | 0.9302 | 1.581 (0.885) |
| 0.95 | 40 | 160,000 | 0.9487 | 0.8772 | 0.9471 | 0.9364 | 1.548 (0.969) |
| 0.95 | **60** | **360,000** | 0.9479 | **0.7938** | **0.9450** | 0.9287 | 1.665 (0.989) |
| 0.99 | 10 | 10,000 | 0.9899 | 0.9880 | 0.9874 | 0.9744 | 1.577 (0.953) |
| 0.99 | 20 | 40,000 | 0.9905 | 0.9815 | 0.9890 | 0.9804 | 1.539 (1.023) |
| 0.99 | 40 | 160,000 | 0.9896 | 0.9657 | 0.9892 | 0.9797 | 1.556 (1.078) |
| 0.99 | **60** | **360,000** | 0.9888 | **0.9478** | **0.9858** | 0.9713 | 1.587 (1.295) |

Fixed-electrode sparse spike MR diverges downward as $L$ grows ($f=64/N\propto L^{-2}$), whereas `LFP 1/r` MR is strictly $L$-invariant.

**Simulation-length convergence ($T=25\text{k}\to 400\text{k}$ steps, $50\to 800\text{ s}$, $L=20\text{ mm}$):** At $m=0.95$, `1r` MR stabilizes at `0.9487, 0.9475, 0.9479, 0.9466, 0.9464`; `syn20` at `0.9688→0.9671`; `lfp_alpha` at `1.664→1.622` (`DCC 0.948→0.858`). At $m=0.99$, `1r` MR stabilizes at `0.9864, 0.9886, 0.9877, 0.9881, 0.9885`; `lfp_alpha` at `1.550→1.565` (`DCC 1.279→0.893`).

**Time-step convergence ($\tau_{\mathrm{net}}=40\text{ ms}$, $\tau_s=20\text{ ms}$ fixed, physical lag window $4\text{–}60\text{ ms}$):** At $\delta t=1,2,4\text{ ms}$, `pop_A` $\hat{\tau}=40.04, 39.11, 37.45\text{ ms}$; `LFP 1/r none` `37.35, 36.74, 35.86 ms`; `LFP 1/r syn20` `59.57, 58.43, 57.69 ms` (matching Theorem 2 `58.94, 60.26, 61.50 ms`).

**Limiting cases & controls (Part B):**
- *Full-span array* ($\Delta_E=2.5\text{ mm}$, $L=20\text{ mm}$): `no_overlap` MR jumps to `0.9492` ($m=0.95$) and `0.9898` ($m=0.99$), confirming aperture low-pass suppression even with zero overlap; thresholded `1r` $\alpha$ leaves $1.5$ (`2.265` at $0.95$, `2.520` at $0.99$).
- *Isolated avalanches* ($r=0.1\text{ Hz}$): raw `pop_A` $\alpha$ increases cleanly `0.984 → 1.177 → 1.436` ($m=0.90,0.95,0.99$; $\mathrm{KS}=0.026\to 0.009$, approaching MF $1.5$), while thresholded `1r` remains pinned at `1.413–1.496` with `DCC = 0.872–0.919` (and rejects Poisson $m=0$: $z_{\exp}=-8.7$).
- *Quenched random-gas replica* ($N=40{,}000, K=1000$): matches lattice torus quantitatively (`1r` MR: `0.0000, 0.9484, 0.9877`; `syn20` MR: `0.8998, 0.9679, 0.9913`; `s64` MR: `0.0000, 0.9238, 0.9820`; thr `1r` $\alpha$: `1.514, 1.637, 1.591`).

**Cross-model verification: 2D spatial E/I LIF network (Part D, $N=10{,}000$, $\tau_E=5\text{ ms}$, $\tau_I=10\text{ ms}$, $3.6\text{–}16.4\text{ Hz}$, $\mathrm{CV}_{\mathrm{ISI}}=0.75\text{–}0.86$):**
- `poisson_null` ($J_E=0$, $3.59\text{ Hz}$): `pop_A`, `sub_64`, and `spike_lfp 1/r none` give MR `0.0000`; `abs_curr` ($|I_E|+|I_I|$) and `net_curr` ($I_E-|I_I|$) give **`0.6854`** (matching AMPA pole $e^{-2/5}=0.6703$!); `spike_lfp bp_4_40` gives MR `0.7395` and $\mathrm{DFA}_{\mathrm{long}}=0.030$.
- Active recurrent regimes (`subcrit_g6.0`, `bal_g4.0`, `exc_g3.5`, `exc_g3.0`): `pop_A` MR `0.7545, 0.8288, 0.8646, 0.9144`; `spike_lfp 1/r none` tracks tightly (`0.7619, 0.8271, 0.8566, 0.9083`); unsigned `abs_curr 1/r` is upward biased (`0.7878, 0.8484, 0.8717, 0.9147`) and converges toward `pop_A` as timescale slows; **signed `net_curr 1/r` ($I_E-|I_I|$) is systematically downward biased** (`0.6597, 0.7732, 0.8271, 0.8962`) because E/I cancellation suppresses the slow co-fluctuating mode like a high-pass filter (also shortening perturbation $\tau_{\mathrm{rel}}$ from `6.1 ms` to `1.1 ms` at $g=4.0$).
- Thresholded $3\sigma$ LFP avalanches break crackling noise wherever DCC is estimable: across the 5 recurrent runs, **`spike_lfp 1/r` (3SD)** gives `DCC = 0.827–1.186` (all 5 valid); `abs_curr 1/r` (3SD) gives `1.104` and `1.035` (2/5 valid, `NaN` in 3/5); `net_curr 1/r` (3SD) gives `0.998, 1.193, 1.110` (3/5 valid, `NaN` in 2/5); and `no_overlap` spans `0.582–1.009`. `bp_4_40` collapses $\mathrm{DFA}_{\mathrm{long}}$ to `0.018–0.057`. Unfiltered `spike_lfp` and `abs_curr` preserve the true negative-feedback population $\mathrm{DFA}_{\mathrm{long}}$ (`0.342–0.440`, `0.135–0.165` at $16.4\text{ Hz}$).
- Note on Fig. 4C `sub_64` spikes: returns `0.000` at `subcrit_g6.0` (below $3/\sqrt{T}$ noise guard) and slightly *exceeds* `pop_A` at `exc_g3.5`, `exc_g3.0`, and `strong_g3.5` (`0.914, 0.932, 0.924`) because its noisy ACF rises from lag 1 to lag 5 (poor single-exponential fit, $R^2 = 0.427, 0.711, 0.366$).
- Time-step check `bal_g4.0` ($\delta t=0.5\to 0.25\text{ ms}$) preserves the full ordering (`net1r < r64 < spk1r ≈ pop < abs1r`: `0.7839 < 0.8199 < 0.8347 ≈ 0.8441 < 0.8549`; `spike_lfp 1/r` `DCC = 1.073` vs `1.111`).

---

## 5. Limitations & Open Scope

1. **No empirical in-vivo paired spike+LFP dataset analyzed here.** Quick Zenodo API queries returned only 0 MB stubs or a 26.9 GB multimodal bundle; empirical validation on multi-state paired Utah/Neuropixels spike+LFP recordings (especially testing Theorem 2B on real cortical causal perturbations) remains open.
2. **Volume-conduction geometry & supercritical regimes.** Both models use isotropic 2D monopole $1/r$-family kernels (not laminar layer-5 cortical dipoles with distance-dependent phase reversals) and stay in subcritical/near-critical branching regimes ($m\le 0.995$) or asynchronous-to-moderately-correlated E/I LIF regimes (not strong synchronous oscillations or seizure-like supercritical states).
3. **Finite-sample perturbation noise.** While Part E1 (800 trials) gave tight susceptibility ratios ($\chi/\chi_0$ MAPE `3.7%–6.7%`), single-exponential `tau_rel` fits on finite trials near $m=0.99$ still carry $\sim 12\%\text{–}40\%$ estimation variance (`284.5 ms` vs true `199 ms` on `pop_A` at $m=0.99$).

---

## 6. Files & Reproduction Command

All code, compact result JSONs/NPZs, and figures reside in `submission/PC-009644/`:
- [sim_branching.cpp](file://sim_branching.cpp), [sim_lif2d.cpp](file://sim_lif2d.cpp) — single-threaded C++17 simulators
- [theory.py](file://theory.py) — exact Theorems 1, 2, 2B, and bivariate-normal exceedance
- [analyze_transfer.py](file://analyze_transfer.py) — filtering, peak/crossing event extraction, truncated MLE/KS/LLR, DCC, collapse, MR, DFA, perturbation fits
- [run_experiments.py](file://run_experiments.py), [run_lif2d.py](file://run_lif2d.py), [run_partE_followup.py](file://run_partE_followup.py), [test_thm2b_limits.py](file://test_thm2b_limits.py)
- [make_figures.py](file://make_figures.py), [verify_claims.py](file://verify_claims.py)
- `results/` (`partA_msweep.json`, `partB_controls.json`, `partC_convergence.json`, `partD_lif2d.json`, `partE_followup.json`, `partF_thm2b_limits.json`, `traces_m*.npz`)
- `figures/` (`fig1`–`fig5`)

**Exact single-core reproduction command** (~55 min total end-to-end on 1 CPU core; `verify_claims.py` and `make_figures.py` run in ~3 s on saved `results/`):
```bash
bash submission/PC-009644/run_all.sh .tmp/PC-009644
```
