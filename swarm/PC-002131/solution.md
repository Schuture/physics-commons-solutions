# PC-002131: Threshold and Bin-Width Bias in Measured Neuronal Avalanche Exponents

## Summary & Direct Answer

We analyze the exact single-channel observation operator specified in PC-002131 applied to a stationary subcritical branching process with immigration ($m = 1 - \varepsilon \to 1^-$):
$$X_{t+1} = \sum_{j=1}^{X_t} \xi_{t,j} + I_{t+1} \;\xrightarrow{\;\text{filter } K\;}\; Y_t \;\xrightarrow{\;+\,\eta_t \sim \mathcal{N}(0,\sigma_\eta^2)\;}\; Z_t \;\xrightarrow{\;\arg\max \text{ of each run } Z_t > \theta\;}\; \{t_k^*\} \;\xrightarrow{\;\text{bins of width }\Delta t\;}\; (S_{\mathrm{obs}}, T_{\mathrm{obs}}),$$
where $S_{\mathrm{obs}}$ is the event count and $T_{\mathrm{obs}} = D\,\Delta t$ is the duration of a maximal run of $D$ consecutive nonempty bins (fixed sampling cadence $\delta t = 1$).

Our main findings combine three analytical results with single-core C++ simulations ($214$ parameter/control rows in [summary.csv](file://data/summary.csv), $14{,}181{,}162$ observed avalanches checked against exact bounds, $37$ full PMFs with discrete Clauset–Shalizi–Newman [CSN] MLE, KS, and Vuong log-likelihood ratio [LLR] tests against exponential, lognormal, stretched-exponential, and truncated power-law alternatives, $m$ up to $0.9998$, trajectory lengths up to $8\times 10^7$ steps, and exact continuous-time pumped branching cadence refinement):

1. **No robust $(3/2, 2)$ regime over the tested single-channel grid with $\Delta t = \langle\mathrm{IEI}\rangle_{\mathrm{obs}}$.** Over the tested discrete-time grid ($m$ up to $0.9998$, $\rho = \sigma_\eta/\sigma_Y$ up to $3.0$, $z$ up to $3.0$, $\tau_f$ up to $500$, bandpass $\tau_{\mathrm{hp}}=50\text{--}200$, $h=0.005\text{--}50$, plus continuous-time pumped branching at $r/s=0.02, z=1$), **0/143 unique core runs** (**0/164 total** including length/seed checks) satisfy a strict scaling test ($\hat{\tau}_{S\ge 3}\in[1.35,1.65]$, $\hat{\alpha}_{D\ge 2}\in[1.80,2.20]$, $\mathrm{KS}<0.03$, and crackling exponent $\hat{\gamma}_{2\text{--}30}\in[1.70,2.30]$). By an exact capacity theorem (Theorem 1), for any fixed $\Delta t/\delta t_s$ as $D\to\infty$, single-channel excursion-max extraction enforces $S_{\mathrm{obs}} \le \lfloor (T_{\mathrm{obs}}/\delta t_s + 1)/2 \rfloor$ and therefore $\gamma_{\mathrm{asym}} \le 1$ strictly, forbidding the critical branching triple $(\tau=3/2,\alpha=2,\gamma=2)$ asymptotically for any $(m, h, \theta, \Delta t, K, \sigma_\eta)$ (while allowing *transient* $\hat{\gamma}\in[1.4,2.1]$ on $D\le 30$ when $\Delta t/\delta t_s \gg 1$).
2. **Genuine $(3/2, 2, 2)$ recovery requires removing excursion-max collapse, thresholding, filtering, and noise** (and keeping $\kappa = 2h/\sigma_\xi^2 \ll 1$). Even at zero threshold, zero noise, and no filter, raw $X_t > 0$ excursions shift continuously with $\kappa$: $\tau_{\mathrm{ex}} = 3/2 - \kappa/2$, $\alpha_{\mathrm{ex}} = 2 - \kappa$, $\gamma_{\mathrm{ex}} = 2$ for $0 < \kappa < 1$, and $\alpha_{\mathrm{ex}} = \kappa$ for $\kappa > 1$ (with $\tau_{\mathrm{ex}} = (1+\kappa)/2$ for $1 < \kappa < 3$; Theorem 2, building on Pakes 1971 and Zubkov 1972).
3. **Closed-form $\langle\mathrm{IEI}\rangle_{\mathrm{obs}}$ and 4-regime phase diagram.** A zero-parameter unified Sheppard–Rice–Gamma–CIR up-crossing formula (asymptotically exact in the white-noise/Sheppard, OU, smooth-Rice, unfiltered-CIR, and discrete $\theta=0$ limits; Gamma-matched approximation for filtered finite $\kappa$) predicts $\langle\mathrm{IEI}\rangle_{\mathrm{obs}}$ across **110 runs** spanning $3.5$ orders of magnitude ($4$ to $13{,}106$ steps) with median ratio **$0.9972$** and IQR **$[0.9832, 1.0065]$** (range $[0.8333, 1.1615]$; Theorem 3). It separates four asymptotic regimes as $\varepsilon = 1-m \to 0$: (I) $m$-invariant separated-cascade collapse, (II) diffusive level-crossing splitting ($\langle\mathrm{IEI}\rangle_{\mathrm{obs}} \propto \varepsilon^{-1/2}$), (III) smooth filtered Rice crossings ($\langle\mathrm{IEI}\rangle_{\mathrm{obs}} \propto \sqrt{\tau_c\tau_f}$), and (IV) noise-chatter modulation ($\langle\mathrm{IEI}\rangle_{\mathrm{obs}}$ nearly independent of $m$, diverging bursts with $\tau_c$, $\tau_f$, and $1/\delta t_s$).
4. **Why naive pipelines falsely report $(3/2, 2)$:** Four distinct illusion/bias mechanisms occur at $\Delta t = \langle\mathrm{IEI}\rangle_{\mathrm{obs}}$:
   - **(a) Poisson-null $x_{\min}=1$ MLE bias:** On a homogeneous Poisson process binned at $\Delta t = \langle\mathrm{IEI}\rangle$, $\mathbb{E}[D]=e=2.7183$ and $\mathbb{E}[S]=e/(1-e^{-1})=4.3003$, yet untruncated discrete CSN MLE from $x_{\min}=1$ gives $\hat{\tau}[1+]=1.6172$ ($\mathrm{KS}=0.2323$) and $\hat{\alpha}[1+]=1.8340$ ($\mathrm{KS}=0.1775$). This alone places **84/143** core runs (96/164 total) inside $[1.35,1.65]\times[1.80,2.20]$—including pure white Gaussian noise (`wn_z2.0`: $\hat{\tau}[1+]=1.612, \hat{\alpha}[1+]=1.814, z_{\mathrm{exp}}=-63.2$).
   - **(b) Narrow fixed-window crossover at low/moderate $\rho, z=0$:** `pz_nf0.20_z0.0` ($m=0.999, h=0.1, \tau_f=5, \rho=0.2, z=0$) enters $[1.35,1.65]\times[1.80,2.20]$ on $[3,50]\times[2,30]$ ($\hat{\tau}_{\mathrm{win}}=1.441, \hat{\alpha}_{\mathrm{win}}=1.967$), yet fails $\mathrm{KS}$ ($\mathrm{KS}_{S\ge 3}=0.091$), loses strongly to lognormal ($z_{\mathrm{LN}}=-45.0/-42.9$) and stretched exponential ($z_{\mathrm{SE}}=-42.2$), and has $\hat{\gamma}_{2\text{--}30}=1.292$.
   - **(c) Bandpass + noise chatter-band pseudo-scaling:** At $z=0$, bandpass filtering ($\tau_f=5,\tau_{\mathrm{hp}}=50$) with $\rho=0.2$ produces a curved distribution beating *untruncated* exponential (`bp50_z0_nf02_m0.9990`: $S[3+]=1.71, z_{\mathrm{exp}}=+68.3$; $D[2+]=1.79, z_{\mathrm{exp}}=+75.8$), **but** lognormal and stretched exponential crush power law ($z_{\mathrm{LN}}=-81.1/-76.0, z_{\mathrm{SE}}=-97.0$), $\hat{\gamma}_{2\text{--}30}=1.113$, larger $\Delta t$ exposes a bimodal hump, and the same shape persists far from criticality at $m=0.99$ ($z_{\mathrm{exp}}=+18.1$).
   - **(d) Low-SNR Cox / noise-chatter pseudo-criticality ($\rho \approx 0.8\text{--}1.5, z \approx 2.0\text{--}2.5$):** Identified during blind-spot auditing, this mechanism requires *no* bandpass filter (persists for $\tau_f=0\text{--}50$ and $h=0.1\text{--}50$) and *strengthens* as $m\to 1$ (`cox_m0.990_h5_tf5_nf1.0_z2.0`: $z_{\mathrm{exp}}=-17.9$; `cox_m0.999_h5_tf5_nf1.0_z2.0`: $S[3+]=1.69, \mathrm{KS}=0.032, z_{\mathrm{exp}}=+50.6, D[2+]=2.02, \mathrm{KS}=0.039, \hat{\gamma}=1.585$; `cox_m0.999_h0.5_tf5_nf1.3_z2.0`: $S[3+]=1.74, \mathrm{KS}=0.027, D[2+]=2.10, \mathrm{KS}=0.020, \hat{\gamma}=1.604$; `cox_m0.999_h0.1_tf5_nf1.5_z2.5`: $S[3+]=1.60, \mathrm{KS}=0.051, D[2+]=2.21, \mathrm{KS}=0.036, \hat{\gamma}=1.907$, accounting for 4 of the 5 fixed-window hits!). Yet **every** case is decisively rejected in favor of lognormal on both $S$ and $D$ ($z_{\mathrm{LN}}=-15.1$ to $-26.4$ on $S[3+]$; $-9.4$ to $-18.4$ on $D[2+]$).

---

## 1. Exact Model & Relation to Prior Literature

### 1.1 Model Definition
For discrete time steps of cadence $\delta t = 1$,
$$X_{t+1} = \sum_{j=1}^{X_t} \xi_{t,j} + I_{t+1}, \qquad \mathbb{E}[\xi]=m\in(0,1), \quad \mathrm{Var}(\xi)=\sigma_\xi^2, \quad I_{t+1}\stackrel{\text{i.i.d.}}{\sim}\mathrm{Poisson}(h).$$
The canonical case uses $\xi \sim \mathrm{Poisson}(m)$ ($\sigma_\xi^2 = m$, exact one-draw transition $X_{t+1}\sim\mathrm{Poisson}(mX_t+h)$); universality is checked with binary offspring $\xi\in\{0,2\}$ ($\sigma_\xi^2 = m(2-m)$) and geometric offspring $\xi\sim\mathrm{Geom}_0(\text{mean }m)$ ($\sigma_\xi^2 = m(1+m)$). Exact stationary moments and autocorrelation are:
$$\mu_X = \frac{h}{1-m}, \qquad \sigma_X^2 = \frac{h(1-m+\sigma_\xi^2)}{(1-m)(1-m^2)}, \qquad \mathrm{Corr}(X_t, X_{t+k}) = m^k = e^{-k/\tau_c}, \quad \tau_c = \frac{1}{-\ln m} \sim \varepsilon^{-1}.$$
For a causal exponential filter $Y_t = (1-a)Y_{t-1} + a X_t$ with $a = 1 - e^{-1/\tau_f}$ ($r_f = 1-a$, DC gain $=1$), the exact stationary variance and lag-1 autocorrelation are:
$$\sigma_Y^2 = \sigma_X^2 \frac{a(1+r_f m)}{(2-a)(1-r_f m)}, \qquad R_Y(1) = r_f + \frac{a(2-a)m}{1+r_f m}.$$
Measurement noise is added as $Z_t = Y_t + \eta_t$, $\eta_t \stackrel{\text{i.i.d.}}{\sim}\mathcal{N}(0,\sigma_\eta^2)$ with $\rho = \sigma_\eta/\sigma_Y = \mathrm{SNR}^{-1/2}$, $\sigma_Z = \sqrt{\sigma_Y^2+\sigma_\eta^2}$, and cutoff $\theta = \mu_Y + z\,\sigma_Z$ (or fixed absolute $\theta$). Each maximal contiguous run $\{t_1,\dots,t_2\}$ with $Z_t > \theta$ emits exactly one event at $t^* = \arg\max_{t\in[t_1,t_2]} Z_t$ (earliest tie-break). Events are binned into $b=\lfloor (t^*+\phi)/\Delta t\rfloor$; maximal contiguous nonempty bin runs give $S_{\mathrm{obs}}$ (event count) and $T_{\mathrm{obs}} = D\,\Delta t$ ($D$ bins).

### 1.2 Distinction from Closest Prior Work
- **Muñoz (2018), Rev. Mod. Phys. 90, 031001 ([arXiv:1712.04499](https://arxiv.org/abs/1712.04499)):** Opened PDF; flags thresholding and time binning (noting mean-IEI binning empirically seems to recover $3/2$) as open caveats.
- **Villegas, di Santo, Burioni & Muñoz (2019), Phys. Rev. E ([arXiv:1902.10465v3](https://arxiv.org/abs/1902.10465)):** Opened PDF; analyzes an Ornstein–Uhlenbeck process and compares total excursion area above zero ($\Sigma = S_{\mathrm{area}} + \theta T$) versus area above threshold ($S_{\mathrm{area}}$). Large $\theta$ yields a transient $\tau \approx 3/2, \alpha=3/2, \gamma=1$ from the additive $\theta T$ rectangle before crossing over to RW scaling $\tau=4/3, \alpha=3/2, \gamma=3/2$. **Difference:** PC-002131 counts *discrete excursion maxima* binned in time, not continuous excursion area; Theorem 1 imposes a *hard linear capacity ceiling* on event counts.
- **Pinheiro Neto, Spitzner & Priesemann (2022), PLOS Comput. Biol. ([arXiv:1910.09984v3](https://arxiv.org/abs/1910.09984)):** Opened PDF (Sec. 2.7, 4.7, SI 5.4, SI 5.5 Fig. S6); uses excursion-maximum detection above $3\sigma$ after $0.1\text{--}200\text{ Hz}$ bandpass filtering on an $8\times 8$ virtual electrode grid over a 2D branching network, showing measurement overlap plus $\Delta t$ produces $\alpha \sim \Delta t^{-\beta}$. **Difference:** $N_E=64$ channels lift Theorem 1's bound to $N_E T_{\mathrm{obs}}/(2\delta t_s)$; here we isolate the single-population operator, contrast literal excursions above $\theta$ with their above-mean variant (Sec. 4.4), and establish Theorems 1–3 and the $m\to 1$ phase map.
- **Pausch (2022), [arXiv:2109.10292v1](https://arxiv.org/abs/2109.10292):** Opened preprint PDF; studies a continuous-time pumped branching process without filtering, noise, or excursion-max extraction, showing $\langle\mathrm{ISI}\rangle \neq 1/(sp_0)$ in general and proposing a bin-free moment-ratio map of raw spike ISIs. We cross-check our operator on that continuous-time process under cadence refinement $\delta t_s \in \{1, 0.5, 0.25, 0.125\}$ (Sec. 4.5).
- **Classical branching-with-immigration theory (metadata/abstracts verified):** Heathcote (1965, *J. Roy. Statist. Soc. B* 27, 138–143; 1966, *ibid.* 28, 213–217), Seneta (1968, *ibid.* 30, 176–179), Pakes (1971, *J. Austral. Math. Soc.* 12, 476–482), and Zubkov (1972, *Theory Probab. Appl.* 17, 174–183) establish stationary distributions and zero-state life-period duration tails ($P(T_{\mathrm{ex}}>n)\sim C n^{\kappa-1}$ for $\kappa<1$ and $P(T_{\mathrm{ex}}=n)\sim C n^{-\kappa}$ for $\kappa>1$). Theorem 2 builds directly on those classical life-period results to obtain the joint Laplace–renewal $(S_{\mathrm{ex}}, T_{\mathrm{ex}})$ exponents and compare them directly against the PC-002131 operator.
- **Additional checked prior work (abstracts opened):** Font-Clos et al. (2015, [arXiv:1410.6048](https://arxiv.org/abs/1410.6048), New J. Phys. 17, 043066) analyze threshold-induced spurious scaling in birth–death excursion areas; Tao, Wang & Huang (2025, Phys. Rev. E 111, 044129; PubMed `40411108`) compare area-above-threshold vs area-above-zero in the Kinouchi–Copelli model; O'Byrne & Jerbi (2026, [arXiv:2612.31634](https://arxiv.org/abs/2612.31634)) release `edgeofpy` and note DCC finite-sample bias and that mean-ISI binning on Neuropixels yields independent-spiking distributions.

---

## 2. Analytical Derivations

### Theorem 1 — Exact Single-Channel Capacity Bound
**Statement.** For any scalar discrete-time signal $\{Z_t\}$ sampled at cadence $\delta t_s$, every avalanche formed by binning excursion maxima (one event per maximal contiguous run $Z_t > \theta$) into $D$ consecutive nonempty bins of width $\Delta t$ ($T_{\mathrm{obs}} = D\Delta t$, $M = D\Delta t/\delta t_s$ samples) satisfies
$$D \;\le\; S_{\mathrm{obs}} \;\le\; \left\lfloor \frac{M + 1}{2} \right\rfloor = \left\lfloor \frac{T_{\mathrm{obs}}/\delta t_s + 1}{2} \right\rfloor.$$

**Proof.** Between any two consecutive distinct excursions above $\theta$, there must exist at least one sample $s$ with $Z_s \le \theta$. Since each excursion contributes at most one timestamp $t_k^*$, consecutive timestamps satisfy $t_{k+1}^* - t_k^* \ge 2\delta t_s$. For $S_{\mathrm{obs}}$ events falling inside a contiguous window of $M$ sample indices, $2\delta t_s\,(S_{\mathrm{obs}}-1) \le t_{S_{\mathrm{obs}}}^* - t_1^* \le (M-1)\delta t_s$, yielding $S_{\mathrm{obs}} \le (M+1)/2$. Lower bound $S_{\mathrm{obs}} \ge D$ holds because every bin is nonempty. $\square$

**Consequences.**
- For any **fixed $\Delta t/\delta t_s$ as $D\to\infty$**, $\gamma_{\mathrm{asym}} \le 1$ strictly, so the critical branching triple $(\tau=3/2,\alpha=2,\gamma=2)$ obeying $\gamma = (\alpha-1)/(\tau-1) = 2$ cannot hold asymptotically.
- When $\Delta t/\delta t_s \gg 1$, $\langle S_{\mathrm{obs}}\mid D\rangle / D \in [1, \Delta t/(2\delta t_s)]$, so **transient** $\hat{\gamma} \in [1.4, 2.1]$ on finite $D\le 30$ can occur when mean occupancy per nonempty bin increases with $D$ (as seen in the low-SNR Cox regime, Sec. 4.2, and Fig. 4 at $\rho=1, z\ge 1$).
- **Numerical check:** Across all **$14{,}181{,}162$** avalanches in exact/Spitzner/white-noise runs, there were **$0$ violations**. Maximum observed $S_{\mathrm{obs}}/(T_{\mathrm{obs}}/\delta t_s)$ was **$0.6000$** (attained at $M=5$: $\lfloor(5+1)/2\rfloor/5 = 3/5$, in `pz_nf1.00_z0.0`), and median $\hat{\gamma}_{2\text{--}30}$ across all exact runs was **$1.083$**.

### Theorem 2 — True Lineages vs Zero-Threshold Unfiltered Excursions (Building on Pakes 1971 & Zubkov 1972)
For Poisson($m$) offspring, a single immigrant's lineage has the exact Borel size PMF
$$\mathbb{P}(S_{\mathrm{true}}=s) = \frac{(ms)^{s-1} e^{-ms}}{s!} \sim \frac{1}{\sqrt{2\pi}\,m}\,s^{-3/2} e^{-s/S_c}, \qquad S_c = \frac{1}{m - 1 - \ln m} \sim \frac{2}{\varepsilon^2},$$
and survival probability $p_k = \mathbb{P}(T_{\mathrm{true}} \ge k)$ obeying $p_0=1$, $p_{k+1} = 1 - e^{-m p_k}$. At $m=1$, $1/p_k = k/2 + \frac{1}{6}\ln k + C + o(1)$, producing a slow discrete-time downward shift in finite-window duration fits (exact local slope is $1.591$ at $k=5$, $1.837$ at $k=20$, $1.955$ at $k=100$, $1.989$ at $k=500$).

For **zero-threshold, unfiltered** excursions of $X_t > 0$ (no peak collapse), state $X_t=0$ is a renewal event with exact stationary probability $\mathbb{P}(X_t=0) = \exp(-h\,\mathbb{E}[T_{\mathrm{true}}])$ (Poisson immigration). The Laplace-weighted renewal function satisfies
$$u_t(e^{-\lambda}) = \mathbb{E}\!\left[e^{-\lambda\sum_{j=1}^t X_j}\mathbf{1}_{X_t=0}\mid X_0=0\right] = \exp\!\left(-h\sum_{k=0}^{t-1}\left(1-\mathbb{E}\!\left[e^{-\lambda S_{\mathrm{lin}}}\mathbf{1}_{T_{\mathrm{lin}}\le k}\right]\right)\right).$$
For $\varepsilon \ll 1$ and general offspring variance $\sigma_\xi^2$, $p_k \sim \frac{2}{\sigma_\xi^2 k}$ and $1-\mathbb{E}[e^{-\lambda S_{\mathrm{lin}}}\mathbf{1}_{T_{\mathrm{lin}}\le k}] \approx \sqrt{2\lambda/\sigma_\xi^2}\,\coth(k\sqrt{\lambda\sigma_\xi^2/2})$ for $1 \ll k \ll \varepsilon^{-1}$, yielding
$$u_t(e^{-\lambda}) \sim A\left(\frac{\sqrt{\lambda\sigma_\xi^2/2}}{\sinh(t\sqrt{\lambda\sigma_\xi^2/2})}\right)^\kappa, \qquad \kappa = \frac{2h}{\sigma_\xi^2}.$$
Recovering the classical life-period duration tails (Zubkov 1972) and extending them to the joint size law via $1 - F(z,w) = 1/U(z,w)$ and Karamata's Tauberian theorem (matching $\mathrm{BESQ}^{2\kappa}$):
- For **$0 < \kappa < 1$** ($0 < h < \sigma_\xi^2/2$): $U(e^{-\lambda},1) \propto \lambda^{(\kappa-1)/2}$ and $U(z,1) \propto (1-z)^{\kappa-1}$, so
  $$\tau_{\mathrm{ex}}(\kappa) = \frac{3-\kappa}{2} = \frac{3}{2} - \frac{h}{\sigma_\xi^2}, \qquad \alpha_{\mathrm{ex}}(\kappa) = 2-\kappa = 2 - \frac{2h}{\sigma_\xi^2}, \qquad \gamma_{\mathrm{ex}} = \frac{\alpha_{\mathrm{ex}}-1}{\tau_{\mathrm{ex}}-1} = 2,$$
  truncated at $T_c \sim \varepsilon^{-1}$, $S_c \sim 2\sigma_\xi^2/\varepsilon^2$.
- For **$\kappa > 1$**: $U(1,1) < \infty$ at $m=1$ (state $0$ becomes transient), $u_t \to u_\infty \sim C\varepsilon^\kappa$, and finite-duration returns obey $\alpha_{\mathrm{ex}} = \kappa$ for **all $\kappa > 1$** before cutoff. Moreover, for **$1 < \kappa < 3$**, expanding $U(e^{-\lambda},1) - U(1,1) \propto -\lambda^{(\kappa-1)/2}\int_0^\infty v^{-\kappa}[1-(v/\sinh v)^\kappa]\,dv$ gives $\tau_{\mathrm{ex}}(\kappa) = (1+\kappa)/2$ (preserving $\gamma_{\mathrm{ex}} = (\kappa-1)/[(\kappa-1)/2] = 2$).

Thus even with zero threshold, zero noise, no filter, and $\Delta t = 1$, holding $h$ fixed as $m \to 1$ shifts $(\tau,\alpha)$ linearly away from $(3/2, 2)$; recovering $(3/2, 2)$ requires $\kappa \ll 1$ (and separated cascades require $\Lambda = h\,\mathbb{E}[T_{\mathrm{true}}] \sim \kappa\ln(1/\varepsilon) \ll 1$).

### Theorem 3 — Closed-Form $\langle\mathrm{IEI}\rangle_{\mathrm{obs}}$ Formulas and the Homogeneous Poisson Null
Because every excursion above $\theta$ yields one event, $r_{\mathrm{ev}} = 1/\langle\mathrm{IEI}\rangle_{\mathrm{obs}} = \mathbb{P}(Z_{t-1}\le \theta < Z_t)$. In the stationary Feller/CIR limit ($\varepsilon X_{s/\varepsilon} \to y(s)$ with $y \sim \mathrm{Gamma}(\kappa, \sigma_\xi^2/2)$, approaching OU as $\kappa\to\infty$):

1. **White-noise limit ($\mathrm{SNR}=0$, exact):** $r_{\mathrm{ev}} = \Phi(z)[1-\Phi(z)]$ ($\langle\mathrm{IEI}\rangle = 4.000, 7.492, 44.979, 741.80$ for $z=0,1,2,3$).
2. **Discrete zero-threshold Regime I ($\theta=0, \tau_f=0, \rho=0$, exact for Poisson offspring):** $r_{\mathrm{ev}} = \mathbb{P}(X_{t-1}=0)\,\mathbb{P}(I_t\ge 1) = e^{-h\mathbb{E}[T_{\mathrm{true}}]}(1-e^{-h})$. (At `r1_th0.0_m0.990/0.995/0.999`, simulated/exact ratios are `0.9991, 1.0013, 1.0011`.)
3. **Unfiltered, noise-free ($\tau_f=0,\rho=0$, Regime II; asymptotically exact as $\varepsilon\to 0$):** Local step std is $\sigma_1(\theta) = \sqrt{m\theta + h}$, giving
   $$r_{\mathrm{ev}} \simeq \frac{\sqrt{m\theta + h}}{\sqrt{2\pi}}\,f_{\Gamma(\kappa)}(\theta) \;\propto\; \varepsilon^{1/2} \;\implies\; \langle\mathrm{IEI}\rangle_{\mathrm{obs}} \propto \varepsilon^{-1/2} \ll \tau_c,$$
   reducing to $\langle\mathrm{IEI}\rangle_{\mathrm{obs}} = \frac{2\pi}{\sqrt{1-m^2}} e^{z^2/2}$ for $\kappa\gg 1$. (Discrete half-integer threshold rounding accounts for the only two ratios outside $[0.90,1.15]$: `r2_h0.05_z0.0_m0.90` at `1.1615` and `m0.95` at `0.8333`, where $\theta = \mu_X \in [0.5, 1.0]$ jumps across the integer $1$.)
4. **Smooth filtered, noise-free ($\tau_f > 0, \rho=0$, Regime III; exact Gaussian Rice as $\kappa\to\infty$, Gamma-matched approximation for finite $\kappa$):** With effective Gamma shape $\kappa_{\mathrm{eff}} = \mu_Y^2/\sigma_Y^2$ and $\sigma_{\dot{Y}} = \sigma_Y\sqrt{2(1-R_Y(1))}$,
   $$r_{\mathrm{ev}} \simeq \frac{\sigma_{\dot{Y}}\sqrt{\theta/\mu_Y}}{\sqrt{2\pi}}\,f_{\Gamma(\kappa_{\mathrm{eff}})}(\theta) \;\xrightarrow{\;\kappa\gg 1,\; \delta t\ll\tau_f\ll\tau_c\;}\; \frac{1}{2\pi\sqrt{\tau_c\tau_f}}\,e^{-z^2/2}.$$
   (For extreme filtering `tf500_nf0.0` at $\kappa=0.2$, the Gamma-matched approximation gives ratio `1.0946`.)
5. **Noise-dominated filtered ($\rho > 0$, $\rho \gg \sqrt{\delta t^2/(2\tau_c\tau_f)}$, Regime IV; asymptotically exact for fixed $\rho$ as $\tau_f/\delta t\to\infty$, Gamma-CIR approximation for finite $\kappa$):** Using stationary shape $\kappa = 2h/m$ (as in `analyze.py`; at `tf500_nf0.2`, ratio is `0.9814` with $\kappa$ vs `1.1936` with $\kappa_{\mathrm{eff}}$),
   $$r_{\mathrm{ev}} \simeq \mathbb{E}_{Y\sim\Gamma(\kappa,1)}\!\left[\Phi\!\left(\frac{\theta - Y}{\sigma_\eta}\right)\!\left(1-\Phi\!\left(\frac{\theta - Y}{\sigma_\eta}\right)\right)\right] \;\xrightarrow{\;\rho\ll 1,\;\kappa\gg 1\;}\; \frac{\rho}{\pi\sqrt{2}}\,e^{-z^2/2},$$
   which is **independent of $m$**.

**Exact Poisson Null at $\Delta t = \langle\mathrm{IEI}\rangle = 1/r_{\mathrm{ev}}$.** Empty-bin probability $q=e^{-1}$ yields $D\sim\mathrm{Geom}(q)$ ($\mathbb{E}[D]=e=2.7183$) and $\mathbb{E}[S]=e/(1-e^{-1})=4.3003$. Exact discrete CSN MLE (untruncated) gives:
$$\hat{\tau}_{\mathrm{Pois}}[1+] = 1.6172\ (\mathrm{KS}=0.2323), \quad \hat{\tau}_{\mathrm{Pois}}[3+] = 2.3349, \qquad \hat{\alpha}_{\mathrm{Pois}}[1+] = 1.8340\ (\mathrm{KS}=0.1775), \quad \hat{\alpha}_{\mathrm{Pois}}[2+] = 2.3880.$$

---

## 3. Verification of Exact Limiting Cases & Closed-Form Theory

![PMF comparison](figures/fig1_pmf_comparison.png)
*Figure 1: Log-binned size (a) and duration (b) distributions at $m=0.999$. Only raw spike-count binning without peak collapse, filtering, thresholding, or noise matches the true lineage $(S^{-3/2}, D^{-2})$ law across decades.*

![Exact theory validation](figures/fig2_exact_theory.png)
*Figure 2: (a) Theorem 2 zero-threshold unfiltered excursions at $m=0.9995$ (Poisson offspring, $5\times 10^7$ steps) vs $\tau=3/2-\kappa/2$, $\alpha=2-\kappa$ ($\kappa<1$) and $\alpha=\kappa$, $\tau=(1+\kappa)/2$ ($\kappa>1$). The small downward offset in $\hat{\alpha}$ matches the discrete-time Kolmogorov $\frac{1}{6}\ln k$ shift. (b) Zero-parameter parity plot of Theorem 3 $\langle\mathrm{IEI}\rangle_{\mathrm{obs}}$ across **110 runs** spanning 8 groups (median ratio $0.9972$, IQR $[0.9832, 1.0065]$).*

### 3.1 True Lineages, Zero-Threshold Excursions, and Raw Spike Binning
| Case | Offspring | $m$ | $h$ | $\kappa$ | $P_0$ sim (exact) | $\hat{\tau}_{\mathrm{win}}$ (th.) | $\hat{\alpha}_{\mathrm{win}}$ (th.) | $\hat{\gamma}$ | $S_{\mathrm{opt}}$ (KS) | $D_{\mathrm{opt}}$ (KS) |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| True lineage | Poisson | 0.999 | 0 | 0 | — | 1.499 (1.500) | 1.879 (2.000*) | 1.851 | 1.51 (0.008) | 1.99 (0.017) |
| True lineage | binary | 0.995 | 0 | 0 | — | 1.470 (1.500) | 1.838 (2.000*) | 1.765 | 1.55 (0.023) | 1.73 (0.025) |
| True lineage | geom | 0.995 | 0 | 0 | — | 1.509 (1.500) | 1.982 (2.000*) | 1.958 | 1.54 (0.007) | 2.00 (0.019) |
| Raw spikes ($\Delta t=1$) | Poisson | 0.999 | 0.005 | 0.010 | — | 1.496 (1.495) | 1.807 (1.990*) | 1.847 | 1.51 (0.009) | 1.98 (0.015) |
| Raw spikes ($\Delta t=2=\langle\mathrm{ISI}\rangle$) | Poisson | 0.990 | 0.005 | 0.010 | — | 1.496 (1.495) | 2.018 (1.990) | 1.931 | — | — |
| Zero-excursion | Poisson | 0.9995 | 0.005 | 0.010 | 0.9316 (0.9323) | 1.497 (1.495) | 1.927 (1.990*) | 1.886 | 1.50 (0.009) | 1.98 (0.013) |
| Zero-excursion | Poisson | 0.9995 | 0.050 | 0.100 | 0.4931 (0.4960) | 1.450 (1.450) | 1.827 (1.900*) | 1.928 | — | — |
| Zero-excursion | Poisson | 0.9995 | 0.100 | 0.200 | 0.2457 (0.2460) | 1.402 (1.400) | 1.726 (1.800*) | 1.910 | 1.42 (0.014) | 1.78 (0.019) |
| Zero-excursion | binary | 0.9995 | 0.100 | 0.200 | 0.2698 | 1.408 (1.400) | 1.703 (1.800*) | 1.858 | — | — |
| Zero-excursion | geom | 0.9995 | 0.100 | 0.100 | 0.4399 | 1.456 (1.450) | 1.883 (1.900*) | 1.980 | — | — |
| Zero-excursion | Poisson | 0.9995 | 0.200 | 0.400 | 0.0595 (0.0605) | 1.318 (1.300) | 1.554 (1.600*) | 1.883 | — | — |
| Zero-excursion | Poisson | 0.9995 | 0.350 | 0.700 | 0.0074 (0.0074) | 1.232 (1.150) | 1.374 (1.300*) | 1.827 | 1.30 (0.028) | 1.39 (0.028) |
| Zero-excursion | Poisson | 0.9995 | 0.500 | 1.001 | 0.00089 (0.00090) | 1.206 (n/a) | 1.308 (1.001) | 1.729 | — | — |
| Zero-excursion | Poisson | 0.9995 | 0.750 | 1.501 | 0.00003 (0.00003) | 1.317 (1.251) | 1.415 (1.501) | n/a | — | — |

*\*Discrete-time Kolmogorov shift lowers finite-window Poisson duration slopes relative to continuous-time asymptote $2.0$ (exact $m=1$ local slope is $1.84$ at $k=20$, $1.99$ at $k=500$). Note: the `S_ov` histogram overflow cap at $S=100{,}000$ drops $0.169\%$ (`true_lin_poisson_m0.9990`), $0.183\%$ (`raw_m0.9990_h0.0050_dt1`), and $0.227\%$ (`zex_poisson_m0.9995_h0.005`) of extreme tail counts during PMF loading, so `cutoff_tpl` $\approx 9.2\text{--}9.7\times 10^4$ in `analysis_results.json` reflects that histogram cap rather than the true Borel cutoff $S_c = 1.999\times 10^6$. On the saved PMFs, power law decisively beats exponential ($z_{\mathrm{exp}}=+113$ to $+256$), lognormal ($z_{\mathrm{LN}}=+14.0$ to $+36.7$, properly normalized with $-\frac{1}{2}\ln(2\pi)$), and stretched exponential ($z_{\mathrm{SE}}=+2.7$ to $+14.3$).*

---

## 4. Phase Diagram of the Exact PC-002131 Operator as $m \to 1$

![Scaling across regimes](figures/fig3_m_scaling_regimes.png)
*Figure 3: Scaling of $\langle\mathrm{IEI}\rangle_{\mathrm{obs}}$ (a) and $\langle S_{\mathrm{obs}}\rangle$ at $\Delta t=\langle\mathrm{IEI}\rangle_{\mathrm{obs}}$ (b) versus $(1-m)^{-1}$ across all four regimes. (The small dip in the pink bandpass curve between $m=0.999$ and $m=0.9995$ is integer bin rounding of $\langle\mathrm{IEI}\rangle_{\mathrm{obs}}$ from $\Delta t=8$ to $\Delta t=7$.)*

### 4.1 The Four Regimes
1. **Regime I — Separated-Cascade Collapse ($h\mathbb{E}[T_{\mathrm{true}}] \ll 1$, fixed $\theta$, $\tau_f=0, \rho=0$):**
   Each true cascade crossing $\theta$ emits a finite, $m$-invariant cluster of $O(\sqrt{\theta})$ excursion peaks (and **exactly 1** peak at $\theta=0$). At `h=0.005`, $m\in\{0.99,0.995,0.999\}$: $\theta=0$ gives $\langle\mathrm{IEI}\rangle=[208.6, 210.5, 213.8]$ (exact formula ratios `0.9991–1.0013`), $\langle S\rangle=[4.40, 4.30, 4.37]$, $\langle D\rangle=[2.83, 2.78, 2.81]$; $\theta=1.5$ gives $\langle\mathrm{IEI}\rangle=[355.6, 356.0, 356.7]$, $\langle S\rangle=[4.05, 4.01, 4.04]$, $\langle D\rangle=[2.12, 2.11, 2.13]$; $\theta=25.5$ approaches a finite constant ($[2160, 1640, 1342]$) as $\varepsilon\theta\to 0$. All reject power law vs exponential ($z_{\mathrm{exp}}=-18.0$ to $-35.9$, $\mathrm{KS}_{S\ge 3}=0.12\text{--}0.16$) with $\hat{\gamma}_{2\text{--}30}\in[0.93, 1.11]$.

2. **Regime II — Diffusive Level-Crossing Splitting ($\tau_f=0, \rho=0$, fixed $z$ so $\theta \propto \varepsilon^{-1}$):**
   Measured slopes $d\ln\langle\mathrm{IEI}\rangle_{\mathrm{obs}}/d\ln(1/\varepsilon)$ for $m\ge 0.99$ (up to $m=0.9998$ at $h=0.05$, $m=0.9995$ at $h=5.0$) are **`0.510, 0.510, 0.503`** ($h=0.05, z=0,1,2$) and **`0.498, 0.502, 0.497`** ($h=5.0, z=0,1,2$), confirming $\varepsilon^{-1/2}$ scaling. Intra-burst crossings yield bimodal IEIs ($\mathrm{CV}_{\mathrm{IEI}}$ grows to $6.54$ at $m=0.9998$). Binning at $\Delta t=\langle\mathrm{IEI}\rangle_{\mathrm{obs}}\propto\varepsilon^{-1/2}$ yields $\langle S_{\mathrm{obs}}\rangle$ slopes $0.155\text{--}0.360$ (bracketing the heuristic $1/4$), $\langle D\rangle\in[1.57, 2.53]$, $\hat{\gamma}_{2\text{--}30}\in[1.02, 1.20]$, and decisive rejection of power law ($\mathrm{KS}_{S\ge 3}=0.16\text{--}0.26$, $z_{\mathrm{exp}}=-26.5$ to $-39.5$ at $m=0.999$).

3. **Regime III — Smooth Filtered Rice Regime ($\tau_f \gg \delta t_s, \rho=0$):**
   Holding $\tau_f/\tau_c = 0.02$ fixed ($h=5.0, z=1.0, m=0.99\to 0.999$) gives $\langle\mathrm{IEI}\rangle_{\mathrm{obs}}=[157.1, 311.3, 1559.5]\propto\varepsilon^{-1}$ and an $m$-invariant non-power-law distribution ($\langle S\rangle=[4.99, 5.00, 5.04]$, $\langle D\rangle=[2.34, 2.33, 2.36]$, $\mathrm{KS}_{S\ge 3}=0.136$, $z_{\mathrm{exp}}=-16.5$). Sweeping $\tau_f=1\to 500$ at fixed $m=0.999, h=0.1, z=1$ increases $\langle\mathrm{IEI}\rangle$ ($624\to 13{,}106$) and drives the distribution monotonically to the Poisson null ($\mathrm{CV}_{\mathrm{IEI}}: 3.37\to 0.98$, $\langle S\rangle\to 4.15$, $\langle D\rangle\to 2.62$).

4. **Regime IV — Noise-Chatter Modulation ($\rho > 0$) and Low-SNR Cox Illusion:**
   Noise pins $\langle\mathrm{IEI}\rangle_{\mathrm{obs}}$ nearly independent of $m$ and $\tau_f$ (`tf1..500_nf0.2`: $\langle\mathrm{IEI}\rangle\in[119.9, 124.4]$) while chatter bursts during slow crossings widen $\mathrm{CV}_{\mathrm{IEI}}$ ($6.7\to 10.8$) and $\langle S\rangle$ ($20.2\to 40.5$, $\mathrm{KS}_{S\ge 3}=0.23\to 0.34$). Bandpass filtering at $z=0, \rho=0.2$ creates a chatter-band plateau (`bp50_z0_nf02_m0.9990`, Table 4.2) even at $m=0.99$. At **high noise ($\rho=0.8\text{--}1.5, z=2.0\text{--}2.5$)**, the `[10/10]` sweep confirms the 4th illusion mechanism (no bandpass needed; strengthens as $m\to 1$):
   - `cox_m0.990_h5_tf5_nf1.0_z2.0`: $S[3+]=1.78$ ($\mathrm{KS}=0.108, z_{\mathrm{exp}}=-17.9$), $D[2+]=2.43$ ($z_{\mathrm{exp}}=-42.8$).
   - `cox_m0.999_h5_tf5_nf1.0_z2.0`: $S[3+]=1.69$ ($\mathrm{KS}=0.032, z_{\mathrm{exp}}=+50.6, z_{\mathrm{LN}}=-20.2$), $D[2+]=2.02$ ($\mathrm{KS}=0.039, z_{\mathrm{LN}}=-18.4$), $\hat{\gamma}=1.585$; virtually identical for $\tau_f=0$ ($S[3+]=1.70, D[2+]=2.02, \hat{\gamma}=1.582$), $\tau_f=50$ ($1.68, 1.98, 1.614$), and $h=50$ ($1.72, 2.04, 1.555$).
   - `cox_m0.9995_h5_tf5_nf1.0_z2.0`: $S[3+]=1.74$ ($\mathrm{KS}=0.019$), $D[2+]=2.03$ ($\mathrm{KS}=0.016$), $\hat{\gamma}=1.542$ — closer to power law in KS, still curved!
   - `cox_m0.999_h0.5_tf5_nf1.3_z2.0`: $S[3+]=1.74$ ($\mathrm{KS}=0.027, z_{\mathrm{LN}}=-26.4$), $D[2+]=2.10$ ($\mathrm{KS}=0.020, z_{\mathrm{LN}}=-12.1$), $\hat{\gamma}=1.604$.
   - `cox_m0.999_h0.1_tf5_nf1.5_z2.5`: $S[3+]=1.60$ ($\mathrm{KS}=0.051, z_{\mathrm{LN}}=-15.1$), $D[2+]=2.21$ ($\mathrm{KS}=0.036, z_{\mathrm{LN}}=-9.4$), $\hat{\gamma}=1.907$ (transient $\hat{\gamma}>1$ from $\Delta t/\delta t_s = 125 \gg 1$!).
   - Raising $\rho$ further ($\rho=2.0\text{--}3.0, z=2.5$) reverts smoothly toward the white-noise Poisson null (`cox_m0.999_h0.1_tf5_nf3.0_z2.5`: $\langle S\rangle=4.72, \langle D\rangle=2.00, S[3+]=2.25, D[2+]=2.70$).

![Phase map](figures/fig4_phase_map_nf_z.png)
*Figure 4: Full $(\rho, z)$ phase map for the exact PC-002131 operator at $m=0.999, h=0.1, \tau_f=5, \Delta t=\langle\mathrm{IEI}\rangle_{\mathrm{obs}}$ (white cells in $\hat{\gamma}$ have $<3$ duration bins with $\ge 25$ avalanches).*

### 4.2 Rigorous Illusion & LLR Summary (All Values Generated from `summary.csv` / `analysis_results.json`)
All $z_{\mathrm{exp}}$ and $z_{\mathrm{LN}}$ values are computed at fixed $x_{\min}=3$ for $S$ (and $x_{\min}=2$ for $D$); $z_{\mathrm{SE}}$ and $\hat{\alpha}_{\mathrm{opt}}$ use optimal CSN $x_{\min}^{\mathrm{opt}}$ (shown in parentheses for $S$).

| Configuration ($\Delta t\approx\langle\mathrm{IEI}\rangle_{\mathrm{obs}}$ except raw/Villegas) | $\hat{\tau}[1+]$ | $\hat{\tau}[3+]$ (KS) | $z_{\mathrm{exp}}$ | $z_{\mathrm{LN}}$ | $z_{\mathrm{SE}}$ ($x_{\min}^{\mathrm{opt}}$) | $\hat{\alpha}_{\mathrm{opt}}$ (KS) | $D[2+]\, z_{\mathrm{LN}}$ | $\hat{\gamma}_{2\text{--}30}$ | Verdict |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `true_lin_poisson_m0.9990` | 1.495 | 1.51 (0.009) | +256.2 | +36.7 | +14.3 (2) | 1.99 (0.017) | −74.5 | 1.851 | True BP |
| `raw_m0.9990_h0.0050_dt1` | 1.490 | 1.51 (0.009) | +112.7 | +15.1 | +2.7 (3) | 1.98 (0.015) | −33.2 | 1.847 | True BP |
| `wn_z2.0` (white noise) | 1.612 | 2.32 (0.120) | −63.2 | −61.1 | −4.7 (15) | 6.03 (0.034) | −59.9 | 1.001 | Poisson null |
| `r1_th0.0_m0.999` | 1.613 | 2.32 (0.117) | −35.9 | −35.7 | −1.4 (18) | 5.11 (0.041) | −35.3 | 0.994 | Poisson null |
| `r1_th1.5_m0.999` | 1.642 | 2.38 (0.118) | −28.1 | −27.3 | −1.7 (15) | 5.94 (0.017) | −20.5 | 1.003 | Cluster-Poisson |
| `r2_h0.05_z1.0_m0.9990` | 1.412 | 1.73 (0.191) | −26.5 | −25.1 | −2.7 (23) | 4.63 (0.044) | −7.6 | 1.129 | Curved/exp |
| `r2_h5.00_z1.0_m0.9990` | 1.431 | 1.74 (0.187) | −39.5 | −37.6 | −4.7 (23) | 5.17 (0.043) | −19.1 | 1.087 | Curved/exp |
| `r3_h5_tf002tc_m0.999` | 1.575 | 2.16 (0.136) | −16.5 | −15.8 | −2.2 (13) | 4.37 (0.051) | −10.6 | 1.059 | Curved/exp |
| `pz_nf0.00_z1.0` | 1.531 | 2.07 (0.151) | −16.8 | −15.5 | −2.2 (13) | 4.68 (0.054) | −6.3 | 0.970 | Curved/exp |
| `pz_nf0.20_z0.0` | 1.738 | 1.77 (0.091) | +25.6 | −45.0 | −42.2 (1) | 2.00 (0.042) | −42.9 | 1.292 | LN/SE crossover |
| `pz_nf0.20_z1.0` | 1.355 | 1.51 (0.232) | −49.5 | −47.2 | −14.4 (25) | 4.66 (0.046) | −21.4 | 1.122 | Bimodal chatter |
| `pz_nf0.50_z1.0` | 1.663 | 1.53 (0.133) | −1.7 | −36.0 | +16.4 (1) | 1.98 (0.036) | −31.1 | 1.404 | LN chatter |
| `bp50_z0_nf02_m0.9990` | 1.589 | 1.71 (0.062) | +68.3 | −81.1 | −97.0 (1) | 1.72 (0.042) | −76.0 | 1.113 | BP LN/SE chatter |
| `cox_m0.999_h5_tf5_nf1.0_z2.0` | 1.673 | 1.69 (0.032) | +50.6 | −20.2 | −9.6 (1) | 1.93 (0.025) | −18.4 | 1.585 | Low-SNR Cox LN |
| `cox_m0.999_h0.1_tf5_nf1.5_z2.5` | 1.861 | 1.60 (0.051) | +30.5 | −15.1 | −10.2 (3) | 2.29 (0.013) | −9.4 | 1.907 | Low-SNR Cox LN |
| `cox_m0.999_h0.5_tf5_nf1.3_z2.0` | 1.798 | 1.74 (0.027) | +63.5 | −26.4 | +18.5 (1) | 2.08 (0.007) | −12.1 | 1.604 | Low-SNR Cox LN |
| `vil_h5_z1.0_area_above`† | 1.370 | 1.37 (0.099) | +57.2 | −39.8 | −30.8 (1) | 1.67 (0.088) | −95.9 | 1.629† | RW area ($4/3,3/2,3/2$) |
| `vil_h5_z1.0_area_zero`† | 1.165 | 1.22 (0.314) | −1.0 | −164.5 | −82.9 (17) | 1.67 (0.088) | −95.9 | 1.036† | Villegas $\theta T$ bias |

*†For `villegas_compare`, discrete area units are $0.5\sigma_Y$; `vil_h5_z1.0_area_above` gives `tau_3=1.45` at $x_{\min}=10$ in `summary.csv` and `1.37` at $x_{\min}=3$ in `analysis_results.json`, and `gam_2_30` fits $D\in[50,300]$. Full 37-PMF tables live in [analysis_results.json](file://data/analysis_results.json).*

### 4.3 Drive-Rate ($h$), Bin-Width ($\Delta t$), and Bin-Phase Sensitivity
- **Drive rate $h$** (`m=0.995, tau_f=5, z=1`): Increasing $h=0.005\to 5.0$ ($\kappa=0.01\to 10$) lowers $\langle\mathrm{IEI}\rangle_{\mathrm{obs}}$ ($2995\to 347$ at $\rho=0$; $1023\to 44.6$ at $\rho=0.2$) and raises $\mathrm{CV}_{\mathrm{IEI}}$ ($1.30\to 1.57$ at $\rho=0$; $2.36\to 3.93$ at $\rho=0.2$), raising $\langle S\rangle$ from $3.94\to 4.85$ ($\rho=0$) and $5.29\to 10.56$ ($\rho=0.2$).
- **Bin width $\Delta t$** (`r2_h0.05_z1.0_m0.9990`, $\Delta t/\langle\mathrm{IEI}\rangle=0.1\text{--}4.0$): $\langle S\rangle$ grows ($4.18\to 19.27$), $\hat{\tau}_{\mathrm{win}}$ drops ($2.03\to 0.77$), $\mathrm{KS}_{S\ge 3}$ worsens ($0.14\to 0.23$), $\hat{\gamma}_{2\text{--}30}\in[1.03,1.14]$. On `bp50_z0_nf02_m0.9990`, $\Delta t/\langle\mathrm{IEI}\rangle=0.5\to 4.0$ turns an exponential distribution ($\langle S\rangle=3.46$) into a bimodal hump ($\langle S\rangle=42.95, \hat{\gamma}=1.45$).
- **Bin phase** (`r2_h0.05_z1.0_m0.9990`, 4 shifts $\phi\in\{0,139,278,417\}$): invariant ($\langle S\rangle\in[10.85,10.94]$, $\hat{\tau}_{\mathrm{win}}\in[1.198,1.206]$, $\hat{\alpha}_{\mathrm{win}}\in[3.081,3.144]$).

### 4.4 Robustness: Filter Kernel, Offspring Law, and Spitzner Variant
- **Gaussian FIR vs exponential filter** (`m=0.999, h=0.1, tau_f=5, z=1`): At $\rho=0.2$, `gauss_tf5_nf0.2_z1` ($119.3, 20.62, \hat{\tau}_{\mathrm{win}}=0.672, \hat{\gamma}=1.153$) closely matches `tf5_nf0.2` ($120.4, 20.76, 0.666, 1.137$).
- **Offspring law** (`m=0.995, h=0.1, tau_f=5, nf=0.2, z=1`): Poisson ($120.6, 9.38, \hat{\tau}_{\mathrm{win}}=1.339$) and binary ($120.2, 9.50, 1.324$) agree closely; geometric ($\sigma_\xi^2\approx 2m$) shifts to $176.2, 8.44, 1.465$ with the same non-power-law shape ($\mathrm{KS}_{S\ge 3}=0.171$).
- **Spitzner (1910.09984) above-mean excursion variant:** Collapsing each above-mean excursion to at most one peak sends all $z\ge 1$ runs back to the Poisson null (`sp_z1.0..3.0_nf0.0`: $\langle S\rangle=4.47\text{--}4.49, \langle D\rangle=2.92\text{--}2.95, \hat{\tau}[1+]=1.60\text{--}1.61, \hat{\alpha}[1+]=1.78\text{--}1.79$).

### 4.5 Convergence, Multi-Seed Error Bars, and Continuous-Time Cadence Refinement
- **Trajectory length ($N=5\times 10^6\to 2\times 10^7\to 8\times 10^7$):**
  - `len_r2`: $\langle\mathrm{IEI}\rangle=[552.2, 563.0, 570.0]$, $\langle S\rangle=[11.18, 10.84, 10.98]$, $\hat{\tau}_{\mathrm{win}}=[1.192, 1.199, 1.198]$, $\hat{\alpha}_{\mathrm{win}}=[3.020, 3.118, 3.068]$.
  - `len_bp`: $\langle\mathrm{IEI}\rangle=[7.315, 7.328, 7.302]$, $\langle S\rangle=[8.835, 8.846, 8.876]$, $\hat{\tau}_{\mathrm{win}}=[1.422, 1.423, 1.421]$, $\hat{\alpha}_{\mathrm{win}}=[1.497, 1.499, 1.499]$, $\hat{\gamma}=[1.083, 1.083, 1.084]$.
- **5-seed SEs ($N=2.5\times 10^7$ each):** `se_r2`: $\langle\mathrm{IEI}\rangle=569.24\pm 3.49$, $\langle S\rangle=10.89\pm 0.04$, $\hat{\tau}_{\mathrm{win}}=1.206\pm 0.007$, $\hat{\gamma}=1.085\pm 0.006$; `se_bp`: $7.48\pm 0.04$, $9.30\pm 0.39$, $1.445\pm 0.010$, $1.096\pm 0.007$; `se_r4`: $121.33\pm 0.62$, $20.71\pm 0.20$, $0.678\pm 0.006$, $1.143\pm 0.003$.
- **Continuous-time pumped BP (`2109.10292`, $r/s=0.02, \gamma/s=0.1, \tau_f=2, z=1$) vs $\delta t_s = 1.0, 0.5, 0.25, 0.125$:** Noise-free ($\rho=0$): $\langle\mathrm{IEI}\rangle=[208.38, 200.12, 192.50, 188.19]$, $\langle S\rangle=[4.19, 4.15, 4.27, 4.26]$ (converges to finite Rice limit). Noisy ($\rho=0.2$): $\langle\mathrm{IEI}\rangle=[103.68, 58.42, 28.82, 15.05]$ scales linearly with $\delta t_s$ while $\langle S\rangle=[5.02, 6.61, 10.06, 14.32]$ diverges as $\delta t_s\to 0$ (Nyquist noise chatter).

---

## 5. Limitations & Open Extensions

- **Scope:** Strictly single-channel (population spike count), matching PC-002131. Multi-electrode arrays ($N_E\gg 1$) with spatial volume conduction lift Theorem 1's bound to $N_E T_{\mathrm{obs}}/(2\delta t_s)$ (`1910.09984`).
- **Analytic gap (weakest step):** No exact closed-form bivariate avalanche PMF $P(S_{\mathrm{obs}}, D)$ is derived for the filtered+noisy excursion-max point process (nor the exact asymptotic exponent of $\langle S_{\mathrm{obs}}\rangle(\varepsilon)$ in Regime II, where measured slopes span $0.155\text{--}0.360$ around the heuristic $1/4$).
- **Numerical ceiling:** Discrete-time runs reach $m=0.9998$ ($\tau_c=5000$, $N=6\times 10^7$); continuous-time cadence refinement tests $r/s=0.02, z=1$. Colored ($1/f^\beta$) noise and non-stationary drive are not tested.

---

## Reproduction

All code, compact CSV data (`data/summary.csv`, `data/analysis_results.json`, `data/pmf/*.csv`), and figures (`2.3 MB` total) live in `submission/PC-002131/`. Deterministic single-core reproduction (~7.9 min, 0 compiler warnings under `-Wall -Wextra`):

```bash
bash submission/PC-002131/run_all.sh
```

Key files: [sim_avalanche.cpp](file://sim_avalanche.cpp), [analyze.py](file://analyze.py), [run_all.sh](file://run_all.sh), [summary.csv](file://data/summary.csv), [analysis_results.json](file://data/analysis_results.json).
