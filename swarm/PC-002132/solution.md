# PC-002132: Conditions and Scaling Exponents for Power-Law Avalanches in Non-Critical Synchronous Irregular Networks

## Summary of Result

We analyze randomly connected excitatory/inhibitory leaky integrate-and-fire (LIF) networks in the Brunel (2000) synchronous irregular (SI) regime using exact Richardson (2007) Fokker-Planck linear stability analysis, a fast C++17 discrete-time simulator (`dt`-convergence verified down to `0.0125 ms`), exact discrete maximum-likelihood / Kolmogorov-Smirnov / Vuong log-likelihood-ratio (LLR) statistics, local logarithmic-slope bump detection, and finite-size scaling at fixed sampling fraction $f$ with bin width $\Delta t_{\text{bin}} = \langle \mathrm{ISI}_{\text{rec}} \rangle$ up to $N = 128{,}000$ ($64\times$ dynamic range).

**Main findings (current-based delta-synapse Brunel LIF model):**

1. **Parameter regime for power-law windows (non-critical, away from phase boundaries):** Across a 28-point parameter map ($N=5000, f=0.1$; 26 active runs), strict truncated power-law windows ($\ge 1.0$ decade, discrete $\mathrm{KS} \le 0.03$, and Vuong LLR $R > 2$ against both discrete exponential and discrete lognormal) appear in **11/26** runs for avalanche size $S$ and **5/26** for both $S$ and duration $T$. They occur **exclusively** in strongly bursty states with population Fano factor (1 ms bins) $\mathrm{Fano}_{1\mathrm{ms}} \gtrsim 50$, Golomb-Rinzel synchrony $\chi \gtrsim 0.41$, and silent-bin fraction $\mathrm{sil}_{1\mathrm{ms}} \gtrsim 0.03$ (canonical $\mathrm{SI}_{\text{slow}}$: $C_E=1000, J=0.1\text{ mV}, D=1.5\text{ ms}, g \in [4.2, 6.0], \eta=\nu_{\text{ext}}/\nu_{\text{thr}} \in [0.85, 1.00]$; strong-coupling $\mathrm{SI}_{\text{slow}}$: $C_E=400, J=0.4\text{ mV}, D=1.8\text{ ms}, g=5.0, \eta=0.80$; and $\mathrm{SI}_{\text{fast}}$: $g=6.0, \eta=4.0$). Crucially, **6/11** strict-$S$ windows conceal a negative local logarithmic slope ($-d\ln P/d\ln S < 0$) corresponding to a **coherent-burst peak** sitting immediately above the power-law flank. Asynchronous irregular (AI) states ($g=5, \eta=1.2, 1.5$), weak-contrast high-$g$ states ($g=8, 10, \eta=0.8\text{–}0.9$), large-$J$ ($J=0.8$), and Touboul & Destexhe's (2017) exact $N=1000$ point ($C_E=80, g=5, \eta=0.9, J=0.2, D=1.8$) yield **0.00 strict decades**.
2. **Thermodynamic-limit distinction (fixed-$C_E$ vs. fixed-$\varepsilon$) and cutoff scaling with $N$ (bins vs. physical time):**
   - **Fixed-$\varepsilon$ drift (Touboul & Destexhe 2017):** Holding $\varepsilon = 0.1$ ($C_E = 0.08N$) with $J=0.2\text{ mV}, D=1.8\text{ ms}, g=5.0, \eta=0.90$ drives the network **across the mean-field Hopf bifurcation** between $N=5000$ and $N=8000$ ($\max\mathrm{Re}\,L(\omega) = 0.641 \to 0.820 \to 0.938 \to 0.964 \to 1.007 \to 1.037 \to 1.051 \to 1.063$ for $N=1000 \to 20{,}000$; simulated $\chi = 0.135 \to 0.607$, strict $S$ window $0.00 \to 1.63\text{ d}$).
   - **Supercritical fixed-$C_E$ $\mathrm{SI}_{\text{slow}}$ (true non-critical limit cycle, $\chi \to \chi_\infty \approx 0.48\text{–}0.59$):** At $C_E=400, g=5.0, \eta=0.80, J=0.4\text{ mV}, D=1.8\text{ ms}$ ($\max\mathrm{Re}\,L = 1.037$, $f_{\text{osc}} = 22.4\text{–}24.0\text{ Hz}$, perturbation first-silence $= 8.56\text{ ms}$ in 8/8 trials), holding $f=0.02$ fixed across $N=2000 \to 128{,}000$ expands dimensionless cutoffs and windows (quantiles use $M=\min(n_{\text{av}}, 8000)$ for $N \le 64{,}000$—in `J=0.4`, $n_{\text{av}} = 1111\text{–}5313 < 8000$ so $M=n_{\text{av}}$—and $M=3000$ at $N=128{,}000$): $q_{99.9}(S): 36 \to 584$ spikes ($\propto N^{+0.68\pm 0.02}$, upper 3 sizes $N^{+0.75}$), $q_{99.9}(T): 8.0 \to 116.7$ **bins** ($\propto N^{+0.64\pm 0.02}$, upper 3 sizes $N^{+0.69}$), and the burst-trough dip $T_{\text{dip}}: 8.5 \to 18.4 \to 37.3 \to 73.0$ **bins** ($\propto N^1$). **Crucial unit distinction:** because $\Delta t_{\text{bin}} = (fN\bar r)^{-1}$ shrinks $64\times$ across $N=2000 \to 128{,}000$, the physical burst duration stays **bounded at $\sim 4\text{–}8\text{ ms}$**, not diverging ($T_{\text{dip}} = 3.87, 4.29, 4.30, 4.22\text{ ms}$; $T_{\text{peak}} = 7.96, 6.61, 5.38, 5.39\text{ ms}$ for $N=16\text{k}\text{–}128\text{k}$; at $N=128\text{k}$, $q_{99.9}(T) = 6.74\text{ ms}$ and $\max T = 134\text{ bins} = 7.74\text{ ms}$). Similarly, $S$ grows because $n_{\text{rec}}=fN$ neurons participate in the same $\sim 4\text{–}7\text{ ms}$ coherent burst. Note that the automated strict $S$ window at $N=128{,}000$ ($2.53\text{ d}$, $[2, 684]$, $\hat\tau=1.906, \mathrm{KS}=0.0287$) spans **past** the $S\approx 231$ bump (`min slope = -0.02`), whereas the bump-free flank is $S\in[2,230]$ ($2.06\text{ d}$) and $T\in[2,73]$ ($1.56\text{ d}$). Deep inside $\mathrm{SI}_{\text{slow}}$ far from Hopf ($g=6.0, \eta=0.75, J=0.4, D=1.8, \max\mathrm{Re}\,L=1.171$, first-silence $5.12\text{ ms}$ 8/8), $\chi$ stays locked ($0.665 \to 0.589$, $N=4000 \to 32{,}000$) and the strict $S$ window expands $0.00 \to 1.87\text{ d}$.
   - **Analytical asymptotic ceiling ($e^{\lambda_{\max}}$ prediction, not yet directly hit):** For any bounded normalized firing rate $\lambda(t) = r(t)/\bar r \le \lambda_{\max}$, our slow-rate Poisson analysis predicts that the dimensionless duration cutoff grows as $\min(K_N \tau_b, e^{\lambda_{\max}})$ where $K_N = fN\bar r$ bins/s. At $N=128{,}000, f=0.02$ ($K_N = 17{,}307\text{ s}^{-1}$), the burst-aligned peak has $\lambda_{\max} \approx 6.04$ ($e^{6.04} \approx 418$ bins), well above $\max T = 134$ bins, so this ceiling is **not yet reached** in our fixed-$f$ runs. In the $N=8000$ sampling-fraction sweep ($f=0.01 \to 0.50$, $K_N = 526 \to 27{,}360\text{ s}^{-1}$), $q_{99.9}(T)$ rises $12.3 \to 77.0 \to 76.2$ **bins** while **shrinking** in physical time ($23.46 \to 2.78\text{ ms}$); however, at $f=0.50$, $\max T$ still nearly doubles ($99 \to 184$ bins; $7.23 \to 6.73\text{ ms}$), $\max S$ jumps ($890 \to 1561$), $q_{99}(T)$ drops ($30.1 \to 25.1$ from intra-burst splitting with $M=1500$), and $\Delta t_{\text{bin}}/\Delta t_{\text{sim}}=2.92$, so $f=0.25 \to 0.50$ reflects intra-burst splitting rather than a clean proof of the $O(e^{\lambda_{\max}})$ ceiling.
   - **Finite-$C_E$ crossover trap:** At $C_E=400, g=4.5, \eta=0.80, J=0.2\text{ mV}, D=1.8\text{ ms}$ (diffusion MF $\max\mathrm{Re}\,L = 1.20$), finite-$J$ shot noise and vanishing shared input $\varepsilon=C_E/N_E$ cause $\chi$ to decay as $N^{-0.37\pm 0.03}$ ($0.500 \to 0.135$, $\chi\sqrt{N} \approx 22\text{–}35$), rate modulation $\mathrm{CV}_\lambda$ to collapse ($5.51 \to 0.66$), $S_{x_c}$ to collapse ($\infty \to 674 \to 98 \to 22$), $q_{99.9}(S)$ to turn over ($288 \to 115$ at $N=64{,}000$), and strict PL width to vanish ($1.74\text{ d} \to 0.00\text{ d}$). Stopping at $N=8000$ would have misclassified this as diverging scaling.
   - **$\mathrm{SI}_{\text{fast}}$ and AI controls:** Deep $\mathrm{SI}_{\text{fast}}$ ($g=6, \eta=4, 176\text{ Hz}, \chi = 0.611 \to 0.511$) produces a bimodal burst hump ($\tau \approx 0.91, \alpha \approx 0.52$ at $N=20{,}000$, peak migrating $\propto N$ in bins) and fails crackling ($\gamma=1.24$ vs. predicted $4.75$). AI ($g=5, \eta=1.5, \max\mathrm{Re}\,L=0.72$) has $\chi \propto N^{-0.55\pm 0.02}$ ($0.572 \to 0.182$), saturated $x_c(S) \approx 9\text{–}10$, and $0.00\text{ d}$ strict windows at every $N$.
3. **Crackling relation and exact slow-rate burst-flank theorem:**
   - In the star $\mathrm{SI}_{\text{slow}}$ regime ($g=5, \eta=0.8, J=0.4$), the burst-aligned waveform shows nearly **exponential rising and falling flanks** ($\lambda(t) \propto e^{\pm t/\tau_r}$, $\lambda \in [0.09, 6.04]$), yielding rate density $\rho_\lambda(\lambda) \propto \lambda^{-1}$.
   - We prove analytically that in the slow-rate limit ($\Delta t_{\text{bin}} \ll \tau_r$, reached automatically as $N \to \infty$ at fixed $f$), a **constant-rate** inhomogeneous Poisson mixture with $\rho_\lambda(\lambda) \sim A e^{-c\lambda} \lambda^{-\beta}$ yields $\alpha_{\text{eff}}(T) = (2+c) + \beta/\ln T$, $\tau_{\text{eff}}(S) = (2+c) - (1+c-\beta)/\ln S$, and $\gamma_{\text{eff}}(T) = 1 + 1/(\ln T - \psi(2+c))$, which **satisfies the crackling relation to $O((\ln\ln T)/(\ln T)^2)$ at finite $T$** even though $\gamma_\infty = 1$. For exponential flanks ($c=0, \beta=1$), this predicts $\tau = 2.00$, $\alpha_{\text{eff}} \approx 2.21\text{–}2.33$, and $\gamma_{\text{eff}} \approx 1.23\text{–}1.39$ over $T \in [20, 128]$.
   - At $N=64{,}000$ and $N=128{,}000$, Brunel LIF agrees closely with both a time-varying inhomogeneous-Poisson surrogate (TV) and the constant-rate slow-rate mixture (SR) drawn from empirical $\rho(\lambda)$ — while **distinguishing the exact fit supports** (because `min_cnt=20` restricts $\langle S|T \rangle$ to $T\in[2,12]$ at $N=64\text{k}\text{–}128\text{k}$):
     - $N=128{,}000$ bump-free flank fits: $S\in[2,230]$ ($\hat\tau=1.978, \mathrm{KS}=0.0133, R_{\text{LN}}=+3.30, p=0.0010$), $T\in[2,73]$ ($\hat\alpha=2.239, \mathrm{KS}=0.0091, R_{\text{LN}}=+2.00, p=0.0457$), giving $(\hat\alpha-1)/(\hat\tau-1) = \mathbf{1.267}$ (below the $\langle S|T\rangle$ CI $[1.305, 1.371]$ on $T\in[2,12]$).
     - $N=128{,}000$ `crk_full` ($\langle S|T\rangle$ on $T\in[2,12], n_T=10$): $\hat\gamma=1.342\;[1.305, 1.371]$ vs. `pred`$=1.342$ (from $\hat\alpha=2.218$ on $T[2,87]$ and $\hat\tau=1.908$ on $S[3,419]$, sweeping past the $S\approx 231$ bump); `crk_flank`: $\hat\gamma=1.342$ vs. `pred`$=1.345$ ($\hat\alpha=2.239$ on $T[2,73]$, $\hat\tau=1.921$ on $S[3,331]$); TV ($T\in[2,11]$): $\hat\gamma=1.309$ vs. `pred`$=1.321$; SR ($T\in[2,26]$): $\hat\gamma=1.323$ vs. `pred`$=1.325$.
     - $N=64{,}000$: `crk_full` ($\langle S|T\rangle$ on $T\in[2,12], n_T=11$) $\hat\gamma=1.352\;[1.325, 1.377]$ vs. `pred`$=1.359$ ($T[2,62], S[3,275]$); `crk_flank` $\hat\gamma=1.352$ vs. `pred`$=1.313$ ($T[2,37], S[3,137]$); TV ($T\in[2,13]$): $1.343/1.328$; SR ($T\in[2,32]$): $1.316/1.320$.
   - **Non-universality across $\mathrm{SI}_{\text{slow}}$:** Farther from Hopf ($g=6.0, \eta=0.75, J=0.4, \max\mathrm{Re}\,L=1.171$), the crackling relation **fails at every tested size** ($N=8000$: $\gamma=1.83$ vs. $0.98$; $N=16{,}000$: $1.66$ vs. $1.18$; $N=32{,}000$: $1.38$ vs. $1.05$; all `ok=False`). In the 28-point map, only **3/26** active runs pass the 95% block-bootstrap crackling test (and only `J=0.4` had strict $\ge 1\text{ d}$ windows).

---

## 1. Context and Prior Work (Opened Sources)

- **Muñoz (2018),** *Rev. Mod. Phys.* 90, 031001 (`arXiv:1712.04499`, opened HTML): highlights Touboul & Destexhe's (2017) claim that scale-free avalanches emerge in balanced SI networks away from criticality and states that "further work needs to be done to understand how and under which circumstances this is true, and what are the corresponding values of the exponents."
- **Touboul & Destexhe (2017),** *Phys. Rev. E* 95, 012413 (`arXiv:1503.08033v5`, opened HTML): simulates the Brunel model ($\varepsilon=0.1, D=1.8\text{ ms}, J=0.2\text{ mV}, \tau_{rp}=2\text{ ms}, \theta=20\text{ mV}, V_r=10\text{ mV}$, Fig. 1 at $N=1000, g=5, \nu_{\text{ext}}/\nu_{\text{thr}}=0.9$) and reports $\tau=1.42, \alpha=2.11, \gamma=1.50$ (violating $(\alpha-1)/(\tau-1)=2.64$), with subsampling tested only at fixed $N=1000$ ($n=125,250,500$) and relaxation time $\sim 2\text{ ms}$. It does not separate fixed-$C_E$ from fixed-$\varepsilon$ scaling or use fixed-$f$ mean-ISI binning with Vuong LLR tests across $N$.
- **Destexhe & Touboul (2021),** *eNeuro* 8(2), ENEURO.0551-20.2021 (`arXiv:2002.08813v3`, opened HTML): shows that truncated bulk fits (cutoffs as low as 15–25 duration bins, AIC vs. lognormal) on 200 Brunel SI and Ornstein-Uhlenbeck Poisson simulations can pass two-sample $t$-tests for the crackling relation despite violating it asymptotically.
- **Beggs (2022),** *Front. Comput. Neurosci.* 16:703865 (opened full HTML): finds a mutual-information peak approaching $g=2.952$ (95% CI $[2.637, 3.268]$), matching the time-constant peak $g=2.99$ at $N=8000$ ($D=1.8\text{ ms}$) under weak external drive, while noting Touboul & Destexhe's critiques "have not yet been fully met." Our study stays in the inhibition-dominated regime $g \ge 4.2$, well away from $g \approx 2.95\text{–}3.0$.
- **Chan, Kok & Ching (2025),** *PRX Life* 3, 013013 (`arXiv:2405.20658v2`, opened HTML): studies networks of adaptive neurons (not Brunel LIF) in a coherent-bursting state displaying power-law avalanches obeying crackling with $(\tau_T-1)/(\tau_S-1)\approx 1.3$, reproduced by an inhomogeneous Poisson process with oscillatory $R(t)$. They explicitly note that "existing analytical results derived in the slow rate regime [55] do not obey Eq. (4)" and leave open what features of $R(t)$ yield power-law $P(T)$, scaling $P(S|T)$, and $\approx 1.3$ crackling.
- **Web searches (2023–Dec 2026):** No later paper found completing the PC-002132 protocol for non-critical Brunel LIF SI networks.

---

## 2. Model, Phase-Boundary Verification, and Statistical Methods

### 2.1 Brunel (2000) LIF Network and Simulator (`brunel_sim.cpp`)

$N$ current-based delta-synapse LIF neurons ($N_E = 0.8N$, $N_I = 0.2N$):
$$\tau_m \frac{dv_i}{dt} = -v_i + \tau_m \sum_{j} J_{ij} \sum_k \delta(t - t_j^k - D) + \tau_m J \sum_{m} \delta(t - t_{i,m}^{\text{ext}}),$$
with $\tau_m = 20\text{ ms}$, $\tau_{rp} = 2.0\text{ ms}$, $\theta = 20\text{ mV}$, $V_r = 10\text{ mV}$. Each neuron receives $C_E$ distinct random excitatory and $C_I = \mathrm{round}(0.25 C_E)$ inhibitory presynaptic inputs (no autapses; fixed-$C_E$ mode for the true Brunel mean-field limit, or fixed-$\varepsilon=0.1$ mode for TD17 comparison). Excitatory weights are $+J$, inhibitory weights $-gJ$, and external Poisson drive has mean $\lambda_{\text{ext}} = \eta (\theta / (J \tau_m)) \Delta t$ spikes/step ($\eta = \nu_{\text{ext}}/\nu_{\text{thr}}$). Exact exponential leak $e^{-\Delta t/\tau_m}$, precomputed 64-bit Poisson CDF table (exact for $\lambda_{\text{ext}} \le 20$), ring-buffer delay ($D/\Delta t$ exact integer), uniform random recorded subset $n_{\text{rec}} = \mathrm{round}(fN)$, optional within-step uniform jitter (verified invariant).

Validation vs. Brunel (2000) analytical stationary rate $\nu_0$:
- $C_E=1000, g=5, \eta=2, J=0.1, D=1.5$: MF $37.95\text{ Hz}$ vs. sim $38.10\text{ Hz}$ ($N=12{,}500$; 0.4% match), spectral peak $120\text{–}146\text{ Hz}$ vs. MF $f_c = 129.7\text{ Hz}$.
- $C_E=1000, g=6, \eta=4, J=0.1, D=1.5$: MF $55.84\text{ Hz}$ vs. sim $62.7\text{ Hz}$ ($\mathrm{SI}_{\text{fast}}$ limit cycle).
- $C_E=1000, g=4.5, \eta=0.9, J=0.1, D=1.5$: MF $6.52\text{ Hz}$ vs. sim $5.53\text{ Hz}$ ($\mathrm{SI}_{\text{slow}}$).

### 2.2 Exact Richardson (2007) Hopf Stability (`exact_theory.py`)

We solve the stationary Fokker-Planck equation for $(\nu_0, p_0(v))$ and integrate the linearized threshold-integration ODEs for $R_\mu(\omega), R_{\sigma^2}(\omega)$ across $f \in [0.05, 400]\text{ Hz}$, evaluating the Nyquist loop gain $L(\omega) = [R_\mu \varepsilon_\mu + R_{\sigma^2}\varepsilon_{\sigma^2}] e^{-i\omega D}$ (validated against finite-difference DC gains $L_0^{\text{FD}} = L_0^{\text{FP}}$ to 3–4 digits across all checked points, e.g., $-1.544/-1.543$, $-3.084/-3.082$). The AI fixed point is Hopf-unstable ($\mathrm{SI}$) when $\max_{\mathrm{Im}\,L=0}\mathrm{Re}\,L(\omega) > 1$.

In **fixed-$\varepsilon=0.1$** scaling at TD17's point ($g=5, \eta=0.9, J=0.2, D=1.8$), the network crosses Hopf between $N=5000$ and $N=8000$:

| $N$ | $C_E$ | $\nu_0^{\text{MF}}$ (Hz) | $\max\mathrm{Re}\,L$ | $f_c$ (Hz) | Unstable? |
|----:|------:|------------------------:|---------------------:|-----------:|:---------:|
| 1000 | 80 | 8.44 | 0.641 | 26.9 | No (AI) |
| 2000 | 160 | 8.66 | 0.820 | 29.8 | No (AI) |
| 4000 | 320 | 8.22 | 0.938 | 32.6 | No (AI) |
| 5000 | 400 | 7.90 | 0.964 | 33.5 | No (AI) |
| 8000 | 640 | 7.01 | 1.007 | 35.0 | Yes (SI) |
| 12500 | 1000 | 5.99 | 1.037 | 36.2 | Yes (SI) |
| 16000 | 1280 | 5.40 | 1.051 | 36.8 | Yes (SI) |
| 20000 | 1600 | 4.87 | 1.063 | 37.2 | Yes (SI) |

### 2.3 Avalanche Extraction and Rigorous Statistics (`avalanche_stats.py`)

For recorded spike times, $\Delta t_{\text{bin}} = \langle \mathrm{ISI}_{\text{rec}} \rangle = (t_{\text{last}} - t_{\text{first}})/(n_{\text{spk}}-1)$. **All FSS runs verify $\Delta t_{\text{bin}} / \Delta t_{\text{sim}} \ge 4.34$** (minimum occurs at `SI_slow_canon_g45_e090` $N=32{,}000$, independently confirmed unchanged at $\Delta t_{\text{sim}} = 0.0125\text{ ms}$ where $\Delta t_{\text{bin}}/\Delta t_{\text{sim}} = 8.8$; `N=128{,}000` has $5.8$). Exceptions outside FSS occur in the scouting `phase_map` (9 high-rate/high-$f$ runs have $\Delta t_{\text{bin}}/\Delta t_{\text{sim}} = 1.28\text{–}3.61$, e.g., `SI_fast g=6, eta=4, f=0.05` has $1.28$) and in `frac_sens_J04` at $f=0.50$ ($2.92$). Avalanches are runs of nonempty bins ($S$ = spike count, $T$ = bin count; note that $T$ is dimensionless in units of the shrinking bin width $\Delta t_{\text{bin}} = (fN\bar r)^{-1}$, while physical duration is $T\Delta t_{\text{bin}}$). We use:
- Exact **discrete** MLE for pure PL, exponentially truncated PL (TPL, $p(x) \propto x^{-\alpha} e^{-x/x_c}$), discrete exponential, and discrete lognormal on $[x_{\min}, x_{\max}]$ (unit-tested on $n=50{,}000$ exact $\alpha=2.0$ samples: $\hat\alpha=1.9977, \mathrm{KS}=0.00211$).
- Exact discrete KS distance $\max_x |F_n(x) - F(x)|$.
- Vuong normalized LLR statistics $R_{\text{PL vs exp}}$, $R_{\text{PL vs LN}}$. A **strict PL window** on $[2, x_{\max}]$ requires $\mathrm{KS} \le 0.03$, $R_{\text{PL vs exp}} > 2$, and $R_{\text{PL vs LN}} > 2$.
- **Sample-size-controlled cutoffs:** $q_{99}, q_{99.9}$ averaged over 20 random subsamples of size $M = \min(n_{\text{av}}, 8000)$ in FSS ($M=3000$ at $N=128{,}000$; $M=\min(n_{\text{av}}, 1500)$ in `frac_sens_J04`), preventing trivial $\max S$ inflation when $n_{\text{av}}$ exceeds $M$.
- **Local logarithmic slope** $-d\ln P/d\ln x$ across log-spaced bins to detect coherent-burst bumps ($\min\text{slope} < 0$).
- **Crackling relation:** Weighted log-log regression of $\langle S|T \rangle \sim T^\gamma$ (using all duration bins with count $\ge 20$ in `run_deep_dive.py` or $\ge 15$ in `run_experiments.py`) compared against $(\hat\alpha-1)/(\hat\tau-1)$ using **contiguous block bootstrap** (40 blocks, 200–250 resamples) for 95% CIs of $\gamma - (\alpha-1)/(\tau-1)$.

---

## 3. Exact Analytical Theory: AI Control and Slow-Rate Burst-Flank Theorem (`burst_theory.py`)

### 3.1 Exact Homogeneous Poisson (AI) Limit

When $r(t) \equiv \bar r$ and $\Delta t_{\text{bin}} = (fN\bar r)^{-1}$, each bin is $\mathrm{Poisson}(1)$ independently, so $P(T) = e^{-1}(1-e^{-1})^{T-1}$ ($T_c = -1/\ln(1-e^{-1}) \approx 2.180$ bins, $\mathbb{E}[T]=e$) and $S$ has generating function $G_S(z) = \frac{e^z - 1}{(e-1)(e+1-e^z)}$, nearest pole $z^* = \ln(e+1) \approx 1.3133$, yielding exponential decay $S_c = 1/\ln\ln(e+1) \approx 3.670$ ($\mathbb{E}[S] = e^2/(e-1) \approx 4.300$). No power law exists.

### 3.2 Exact Slow-Rate Inhomogeneous Poisson Flank Theorem

In a fixed-$C_E$ Brunel SI network with fixed $f$, the dimensionless rate $\lambda(t) = r(t)/\bar r$ (with $\langle \lambda \rangle = 1$) is asymptotically $N$-independent while $\Delta t_{\text{bin}} = K_N^{-1} = (fN\bar r)^{-1} \propto N^{-1}$, so the network **automatically enters the slow-rate regime** $\Delta t_{\text{bin}} \ll \tau_r$ as $N \to \infty$. Assuming $\lambda$ varies slowly across an avalanche, an avalanche starting at rate $\lambda$ occurs at rate $p_0(1-p_0) = e^{-\lambda}(1-e^{-\lambda})$ and has $T \sim \mathrm{Geom}(e^{-\lambda})$ and $S = \sum_{k=1}^T \mathrm{ZTP}(\lambda)$. For $\lambda \gg 1$, substituting $y = Te^{-\lambda}$ in $P(T) \propto \int \rho_\lambda(\lambda) e^{-2\lambda} e^{-Te^{-\lambda}} d\lambda$ and $y = (S/\lambda)e^{-\lambda}$ in $P(S) \propto \int \rho_\lambda(\lambda) \lambda^{-1} e^{-2\lambda} e^{-(S/\lambda)e^{-\lambda}} d\lambda$ for any flank density $\rho_\lambda(\lambda) \sim A e^{-c\lambda}\lambda^{-\beta}$ on $[\lambda_{\min}, \lambda_{\max}]$ yields (for $1 \ll T \ll \min(K_N \tau_b, e^{\lambda_{\max}})$):

$$\alpha_{\text{eff}}(T) = (2+c) + \frac{\beta}{\ln T} + O\!\left((\ln T)^{-2}\right),$$
$$\tau_{\text{eff}}(S) = (2+c) - \frac{1+c-\beta}{\ln S} + O\!\left(\frac{\ln\ln S}{(\ln S)^2}\right),$$
$$\langle S|T \rangle = T\left[\ln T - \psi(2+c) + O\!\left((\ln T)^{-1}\right)\right] \implies \gamma_{\text{eff}}(T) = 1 + \frac{1}{\ln T - \psi(2+c)} + O\!\left((\ln T)^{-2}\right),$$

where $\psi$ is the digamma function ($\psi(2) = 1 - \gamma_E \approx 0.4228$, $\psi(3) \approx 0.9228$). At matched $S = \langle S|T \rangle$, the **finite-$T$ crackling relation holds automatically to $O((\ln\ln T)/(\ln T)^2)$** for *all* $c \ge 0, \beta \in \mathbb{R}$, despite $\gamma_\infty = 1$ asymptotically:
$$\frac{\alpha_{\text{eff}}(T) - 1}{\tau_{\text{eff}}(S(T)) - 1} = 1 + \frac{1}{\ln T} + O\!\left(\frac{\ln\ln T}{(\ln T)^2}\right) = \gamma_{\text{eff}}(T) + O\!\left(\frac{\ln\ln T}{(\ln T)^2}\right).$$

**Special case — exponential burst flank** ($\lambda(t) \propto e^{\pm t/\tau_r} \implies \rho_\lambda(\lambda) \propto \lambda^{-1}$, i.e., $c=0, \beta=1$): $\tau_{\text{eff}}(S) = 2.000$ (logarithmic factor cancels identically), $\alpha_{\text{eff}}(T) = 2 + 1/\ln T$, and $\gamma_{\text{eff}}(T) = 1 + 1/(\ln T - \psi(2))$. Numerically verified in `burst_theory.py`:
- `ExpFlank_1/lam`: $\alpha([64,256],[256,1024]) = [2.219, 2.301]$, $\tau = [1.953, 1.982]$, $\gamma = [1.214, 1.148]$, pred $= [1.279, 1.324]$ (analytic at $T=128$: $\alpha=2.206, \tau=2.000, \gamma=1.226$, pred $=1.206$).
- `Exp(1)` ($c=1,\beta=0$): $\alpha = [2.914, 2.994]$, $\tau = [2.438, 2.634]$, $\gamma = [1.219, 1.192]$, pred $= [1.331, 1.220]$ (analytic at $T=512$: $\alpha=3.000, \tau=2.747, \gamma=1.188$, pred $=1.145$).
- `Sin4_bounded`: $\alpha = [4.35, 15.13]$, $\gamma = [1.048, 1.011]$ (sharp $e^{\lambda_{\max}}$ cutoff, no power law).

If $\lambda(t)$ is bounded above by $\lambda_{\max}$, then $P(\text{empty bin}) \ge e^{-\lambda_{\max}} > 0$ at the burst peak, so the analytical slow-rate prediction is that the dimensionless duration cutoff grows as $\min(K_N \tau_b, e^{\lambda_{\max}})$ and eventually saturates once $K_N \tau_b \gg e^{\lambda_{\max}}$ (whereas while $e^{\lambda_{\max}} \gg K_N \tau_b$, a deep silent burst produces a coherent-burst bump at $T \propto K_N \tau_b \propto N$ bins, i.e., constant physical burst width $\tau_b$).

---

## 4. Parameter Map ($N=5000, f=0.1$; see `figures/fig1_phase_map.png`)

Representative subset of the 28 runs in `data/phase_map.json` (all with $\Delta t_{\text{bin}} = \langle \mathrm{ISI}_{\text{rec}} \rangle$; note high-rate/high-$f$ scouting rows marked $^\dagger$ have $\Delta t_{\text{bin}}/\Delta t_{\text{sim}} < 4.3$, superseded in FSS by smaller $f, \Delta t_{\text{sim}}$):

| Group | $C_E$ | $g$ | $\eta$ | $J$ | $D$ | $r$ (Hz) | $\mathrm{CV}_{\text{rec}}$ | $\chi$ | $\mathrm{Fano}_1$ | $\mathrm{sil}_1$ | $S$ win (ks/st, d) | $T$ win (ks/st, d) | $\gamma$ / pred | ok95 |
|:------|------:|----:|-------:|----:|----:|---------:|---------------------------:|-------:|--------------------:|-----------------:|:------------------:|:------------------:|:---------------:|:----:|
| canon | 1000 | 4.2 | 0.85 | 0.1 | 1.5 | 2.22 | 0.85 | 0.571 | 337.3 | 0.23 | 1.54 / 1.54 | 0.78 / 0.78 | 1.26 / 0.81 | F |
| canon | 1000 | 4.5 | 0.85 | 0.1 | 1.5 | 1.38 | 0.92 | 0.516 | 183.9 | 0.22 | 1.48 / 1.48 | 0.65 / 0.65 | 1.98 / 1.09 | F |
| canon$^\dagger$ | 1000 | 4.5 | 0.90 | 0.1 | 1.5 | 5.53 | 0.74 | 0.559 | 238.2 | 0.10 | 1.75 / 1.75 | 0.93 / 0.93 | 1.68 / 1.44 | F |
| canon | 1000 | 5.0 | 0.90 | 0.1 | 1.5 | 3.28 | 0.82 | 0.528 | 122.0 | 0.11 | 1.43 / 1.43 | 1.24 / 1.11 | 1.72 / 1.16 | F |
| canon$^\dagger$ | 1000 | 5.0 | 1.00 | 0.1 | 1.5 | 7.43 | 0.69 | 0.448 | 112.2 | 0.03 | 2.08 / 1.99 | 1.22 / 1.04 | 1.49 / 1.27 | F |
| canon$^\dagger$ | 1000 | 5.0 | 1.50 | 0.1 | 1.5 | 23.79 | 0.47 | 0.376 | 129.6 | 0.00 | 1.46 / **0.00** | 1.04 / **0.00** | 1.35 / 1.21 | F |
| canon$^\dagger$ | 1000 | 6.0 | 4.00 | 0.1 | 1.5 | 62.28 | 1.10 | 0.564 | 399.8 | 0.05 | 1.91 / 1.76 | 1.24 / 1.15 | 1.38 / 1.30 | F |
| canon$^\dagger$ | 1000 | 8.0 | 3.00 | 0.1 | 1.8 | 23.50 | 1.02 | 0.599 | 149.5 | 0.06 | 1.57 / 1.44 | 1.00 / 0.88 | 1.33 / 1.45 | F |
| c400 | 400 | 4.5 | 0.80 | 0.2 | 1.8 | 1.89 | 0.90 | 0.407 | 84.2 | 0.09 | 1.78 / 1.78 | 1.26 / 1.26 | 1.24 / 0.95 | F |
| c400 | 400 | 5.0 | 0.80 | 0.2 | 1.8 | 1.17 | 0.94 | 0.293 | 22.0 | 0.07 | 0.48 / **0.00** | 1.06 / **0.00** | 1.23 / 0.95 | F |
| c400 | 400 | 8.0 | 0.80 | 0.2 | 1.8 | 0.53 | 0.97 | 0.198 | 2.4 | 0.14 | 0.85 / **0.00** | 0.78 / **0.00** | 1.19 / 1.07 | F |
| varyJ | 400 | 5.0 | 0.80 | 0.4 | 1.8 | 6.67 | 0.92 | 0.564 | 167.3 | 0.10 | 1.72 / 1.72 | 1.02 / 1.02 | 1.59 / 1.53 | **T** |
| varyJ$^\dagger$ | 400 | 5.0 | 0.80 | 0.8 | 1.8 | 16.88 | 1.85 | 0.391 | 98.8 | 0.01 | 1.61 / **0.00** | 0.93 / **0.00** | 1.38 / 1.42 | T |
| varyD | 400 | 5.0 | 0.80 | 0.2 | 0.8 | 1.32 | 0.92 | 0.364 | 77.2 | 0.10 | 0.60 / **0.00** | 1.08 / **0.00** | 1.84 / 1.05 | F |
| varyD | 400 | 5.0 | 0.80 | 0.2 | 4.0 | 1.16 | 0.94 | 0.289 | 12.6 | 0.06 | 0.60 / **0.00** | 1.18 / **0.00** | 1.21 / 1.05 | F |
| td17 | 80 | 5.0 | 0.90 | 0.2 | 1.8 | 7.55 | 0.68 | 0.138 | 3.0 | 0.01 | 0.65 / **0.00** | 0.54 / **0.00** | 1.15 / 1.08 | F |

At $N=5000$, local-slope arrays confirm that `canon g=4.2, e=0.85` hits a negative slope $-0.75$ at $S\approx 91$ (and $-0.33$ at $T\approx 10$), while `varyJ J=0.4` dips to $-0.64$ at $S\approx 99$ and $-1.12$ at $T\approx 20$. Shorter delay ($D=0.8\text{ ms}$) boosts burstiness ($\mathrm{Fano}_1=77.2$ vs. $12.6$ at $D=4.0\text{ ms}$). Two runs (`c400 g=5, e=0.75` and `varyJ J=0.1`) had $r < 0.05\text{ Hz}$ and were skipped.

---

## 5. Finite-Size Scaling Across 8 Families (see `figures/fig2_fss_pdfs.png`, `fig3_fss_cutoffs_and_slopes.png`)

All FSS runs use fixed $f$, $\Delta t_{\text{bin}} = \langle \mathrm{ISI}_{\text{rec}} \rangle$, and $\Delta t_{\text{bin}}/\Delta t_{\text{sim}} \ge 4.34$. Quantiles use $M=\min(n_{\text{av}}, 8000)$ (for `SI_slow_c400_g5_e080_J04`, $n_{\text{av}} = 1111\text{–}5313$ across $N=2\text{k}\text{–}64\text{k}$ so $M=n_{\text{av}}$; $M=3000$ at $N=128\text{k}$). Duration $T$ below is reported in dimensionless **mean-ISI bins** (with physical ms given explicitly):

| Family | $N$ range | $\chi$ trend ($\chi \sim N^{\beta_\chi}$) | $q_{99.9}(S)$ scaling (spikes) | $q_{99.9}(T)$ scaling (bins) | Strict $S$ win (d) | Outcome |
|:-------|:----------|:------------------------------------------|:-------------------------------|:-----------------------------|:-------------------|:--------|
| `SI_slow_c400_g5_e080_J04` ($f=0.02$) | $2\text{k}\to 128\text{k}$ | $0.646\to 0.481$ ($N^{-0.07\pm 0.01}$) | $36\to 584$ ($N^{+0.68\pm 0.02}$, hi3 $+0.75$) | $8.0\to 116.7$ ($N^{+0.64\pm 0.02}$, hi3 $+0.69$; $6.74\text{ ms}$ at 128k) | $0.00\to 2.53^*$ | True SI$_{\text{slow}}$; flank PL grows, burst duration bounded ~4–8 ms |
| `deep_SI_g6_e075_J04` ($f=0.04$) | $4\text{k}\to 32\text{k}$ | $0.665\to 0.589$ (locked) | $63\to 234$ | $10.0\to 41.0$ | $0.00\to 1.87$ | True deep SI$_{\text{slow}}$ ($\max\mathrm{Re}\,L=1.171$); **fails crackling** |
| `SI_slow_canon_g45_e085` ($f=0.05$) | $2\text{k}\to 32\text{k}$ | $0.650\to 0.334$ ($N^{-0.25\pm 0.02}$) | $92\to 393$ ($N^{+0.53\pm 0.01}$) | $6.6\to 41.9$ ($N^{+0.66\pm 0.02}$) | $0.20\to 2.14\to 0.00$ | $\chi\sqrt{N}$ grows ($29\to 60$); fails crackling |
| `SI_slow_canon_g45_e090` ($f=0.05$) | $2\text{k}\to 32\text{k}$ | $0.712\to 0.377$ ($N^{-0.24\pm 0.02}$) | $90\to 378$ ($N^{+0.49\pm 0.04}$) | $11.5\to 63.7$ ($N^{+0.64\pm 0.03}$) | $0.00\to 2.21\to 0.00$ | $\chi\sqrt{N}$ grows ($32\to 67$); near-borderline crackling |
| `SI_slow_c400_g45_e080` ($f=0.05$) | $2\text{k}\to 64\text{k}$ | $0.500\to 0.135$ ($N^{-0.37\pm 0.03}$) | $80\to 288\to\mathbf{115}$ ($N^{+0.21\pm 0.16}$, hi3 $\mathbf{-0.51}$) | $9.4\to 58.8\to\mathbf{35.1}$ (hi3 $-0.07$) | $0.59\to 1.74\to\mathbf{0.00}$ | Finite-$C_E$ crossover trap; turns over at 64k |
| `TD17_fixed_eps_g5_e090` ($f=0.05$) | $1\text{k}\to 16\text{k}$ | $0.135\to 0.607$ ($N^{+0.55\pm 0.05}$) | $28\to 260$ ($N^{+0.81\pm 0.02}$) | $13.9\to 37.7$ ($N^{+0.36\pm 0.01}$) | $0.00\to 1.63$ | Crosses Hopf between 5k and 8k |
| `SI_fast_canon_g6_e40` ($f=0.005$) | $2.5\text{k}\to 20\text{k}$ | $0.611\to 0.511$ ($N^{-0.09\pm 0.01}$) | $12\to 47$ ($N^{+0.66\pm 0.04}$) | $7.0\to 18.0$ ($N^{+0.45\pm 0.09}$) | $0.00\to 1.00$ | Bimodal hump ($\tau\approx 0.91,\alpha\approx 0.52$); fails crackling |
| `AI_canon_g5_e15` ($f=0.01$) | $2.5\text{k}\to 20\text{k}$ | $0.572\to 0.182$ ($N^{-0.55\pm 0.02}$) | $22\to 42$ ($N^{+0.33\pm 0.03}$, $x_c:4\to 9$) | $7.5\to 18.0$ ($x_c:1.2\to 3.9$) | $0.00$ at all $N$ | Exact $N^{-1/2}$ AI; saturated $x_c$ |

\*Automated strict $S$ window at $N=128{,}000$ ($[2, 684]$, $\hat\tau=1.906, \mathrm{KS}=0.0287$) extends past the $S\approx 231$ dip (`min slope = -0.02`); the bump-free flank is $S\in[2, 230]$ ($2.06\text{ d}$).

### Mechanism Decomposition (`SI_slow_c400_g5_e080_J04`, `dt_pop = 0.1 ms`; see `figures/fig4_mechanism.png`)

Physical burst scales remain bounded while bin counts double with $N$:

| $N$ | $\Delta t_{\text{bin}}$ (ms) | $K_N$ ($\text{s}^{-1}$) | $S_{\text{dip}}/S_{\text{peak}}$ | $T_{\text{dip}}$ (bins / **ms**) | $T_{\text{peak}}$ (bins / **ms**) | $\max T$ (bins / **ms**) | $\lambda_{\max}^{\text{tmpl}}$ ($e^{\lambda_{\max}}$) |
|----:|-----------------------------:|------------------------:|:---------------------------------|:----------------------------------|:-----------------------------------|:--------------------------|:-----------------------------------------------------|
| 16000 | 0.4567 | 2190 | 17.9 / 23.4 | 8.5 / **3.87** | 17.4 / **7.96** | 32 / 14.61 | 7.32 (1509) |
| 32000 | 0.2329 | 4294 | 29.7 / 39.7 | 18.4 / **4.29** | 28.4 / **6.61** | 57 / 13.27 | 6.62 (752) |
| 64000 | 0.1152 | 8684 | 138.0 / 186.5 | 37.3 / **4.30** | 46.7 / **5.38** | 81 / 9.33 | 6.19 (488) |
| 128000 | 0.0578 | 17307 | ~231 (sl $-0.02$)$^\ddagger$ | 73.0 / **4.22** | 93.4 / **5.39** | 134 / 7.74 | 6.04 (418) |

(Here $K_N = 1/\Delta t_{\text{bin}}$; at $N=128{,}000$, $1/0.05778\text{ ms}=17{,}307\text{ s}^{-1}$, vs. population-mean $f N r_{\text{all}} = 17{,}365\text{ s}^{-1}$ due to finite recorded-subset rate variation.)

Explicit fit supports for the crackling test ($\langle S|T\rangle$ range vs. $\alpha_T/\tau_S$ ranges):

| $N$ | Model | $\langle S|T\rangle$ range ($n_T$) | $\hat\gamma$ [95% CI] | $\alpha_T$ range / val | $\tau_S$ range / val | `pred` $=(\hat\alpha-1)/(\hat\tau-1)$ | `ok95` |
|----:|:------|:-----------------------------------|:----------------------|:-----------------------|:---------------------|:--------------------------------------|:------:|
| 16000 | LIF full | $T[2,21]$ (14) | 1.520 [1.494, 1.558] | $T[2,25]$: 1.810 | $S[3,125]$: 1.499 | 1.625 | T |
| 16000 | LIF flank | $T[2,21]$ (14) | 1.366 (on $T\le 8$) | $T[2,8]$: 2.570 | $S[3,18]$: 2.147 | 1.369 | T |
| 16000 | TV / SR | $[2,20]$ / $[2,25]$ | 1.516 / 1.287 | 1.805 / 2.258 | 1.507 / 2.002 | 1.587 / 1.256 | — |
| 32000 | LIF full | $T[2,8]$ (7) | 1.340 [1.293, 1.385] | $T[2,40]$: 2.041 | $S[3,148]$: 1.848 | 1.228 | F |
| 32000 | TV / SR | $[2,9]$ / $[2,31]$ | 1.332 / 1.308 | 2.020 / 2.299 | 1.831 / 2.011 | 1.228 / 1.285 | — |
| 64000 | LIF full | $T[2,12]$ (11) | 1.352 [1.325, 1.377] | $T[2,62]$: 2.155 | $S[3,275]$: 1.850 | 1.359 | T |
| 64000 | LIF flank | $T[2,12]$ (11) | 1.352 [1.325, 1.377] | $T[2,37]$: 2.308 | $S[3,137]$: 1.996 | 1.313 | T |
| 64000 | TV / SR | $[2,13]$ / $[2,32]$ | 1.343 / 1.316 | 2.186 / 2.288 | 1.893 / 1.976 | 1.328 / 1.320 | — |
| 128000 | LIF full | $T[2,12]$ (10) | 1.342 [1.305, 1.371] | $T[2,87]$: 2.218 | $S[3,419]$: 1.908 | 1.342 | T |
| 128000 | LIF flank | $T[2,12]$ (10) | 1.342 [1.305, 1.371] | $T[2,73]$: 2.239 | $S[3,331]$: 1.921 | 1.345 | T |
| 128000 | TV / SR | $[2,11]$ / $[2,26]$ | 1.309 / 1.323 | 2.292 / 2.288 | 1.978 / 1.972 | 1.321 / 1.325 | — |

$^\ddagger$At $N=128{,}000$, `n_bins=18` shows local slope $-0.02$ at $S=230.7$ (`n_bins=20` missed zero by $<0.03$). Pure-flank discrete fits on the exact histogram yield $S\in[2,230]$ ($2.06\text{ d}, n=2738$): $\hat\tau=1.9781, \mathrm{KS}=0.0133, R_{\text{exp}}=+15.78, R_{\text{LN}}=+3.30$ ($p=0.0010$); $T\in[2,73]$ ($1.56\text{ d}, n=2142$): $\hat\alpha=2.2389, \mathrm{KS}=0.0091, R_{\text{exp}}=+11.64, R_{\text{LN}}=+2.00$ ($p=0.0457$). Their direct ratio is **$(2.2389-1)/(1.9781-1) = 1.2667$** (slightly below the $\langle S|T\rangle$ CI $[1.305, 1.371]$ fitted on $T\in[2,12]$, consistent with the logarithmic slope drift $\gamma_{\text{eff}}(T) = 1 + 1/(\ln T - \psi(2))$ between $T\approx 5$ and $T\approx 30$).

Conditional size distribution $P(S|T)$ at $N=64{,}000$ approximately collapses in the flank ($T=4, 8, 16$: $\mathrm{CV}=0.358, 0.390, 0.342$; normalized quantiles $q_{10}/q_{50}/q_{90} \approx 0.60 / 0.91\text{–}1.04 / 1.46\text{–}1.58$), then narrows sharply inside the burst core ($T=64$: $\mathrm{CV}=0.158, q_{10}/q_{50}/q_{90} = 0.81/0.98/1.20$). Flank shape collapse gives $\gamma_{\text{collapse}}=1.30$ (`min_err=0.0270`) at $N=64{,}000$ and $1.40$ (`min_err=0.0171`, $T=5\text{–}9$) at $N=128{,}000$.

---

## 6. Verification, Convergence, and Limitations (see `figures/fig5_checks.png`)

- **Time-step convergence** ($N=16{,}000, J=0.4, f=0.02$, $\Delta t = 0.1, 0.05, 0.025, 0.0125\text{ ms}$): $r = 6.520, 6.688, 6.695, 6.682\text{ Hz}$; $\mathrm{CV}=0.919, 0.932, 0.925, 0.929$; $q_{99.9}(S) = 123.6, 120.0, 124.4, 122.0$; $q_{99.9}(T) = 26.0, 27.4, 29.8, 26.5$; $\gamma = 1.484, 1.530, 1.488, 1.533$.
- **Canonical Fig. 8D $N=32{,}000$ $\Delta t$-refinement** ($\Delta t_{\text{bin}}/\Delta t = 4.34 \to 8.8$): $\Delta t=0.025$ vs. $0.0125\text{ ms}$ yields $S_w = 2.42/0.00\text{ d}$ vs. $2.39/0.00\text{ d}$, $T_w = 1.62/0.00\text{ d}$ vs. $1.63/0.00\text{ d}$, $\gamma = 1.324$ vs. $1.303$.
- **Sub-step jitter** (`jitter=0` vs `1` at $N=16{,}000, \Delta t=0.05$): $q_{99.9}(S) = 124.6$ vs. $120.0$, $q_{99.9}(T) = 28.0$ vs. $27.4$, $\gamma = 1.526$ vs. $1.530$.
- **5-seed error bars** ($N=16{,}000, J=0.4$): $r=6.683\pm 0.034\text{ Hz}$, $\mathrm{CV}=0.933\pm 0.004$, $\chi=0.499\pm 0.004$, $q_{99.9}(S)=123.9\pm 2.2$, $q_{99.9}(T)=28.2\pm 0.5$, $\gamma=1.528\pm 0.012$ vs. pred $=1.563\pm 0.022$ (**5/5** seeds `ok=True`; strict $S$ window passed $R>2$ in 3/5 seeds).
- **Sampling-fraction sensitivity** ($N=8000, J=0.4, f=0.01\to 0.50$, $M=\min(n_{\text{av}}, 1500)$):

| $f$ | $\Delta t_{\text{bin}}$ (ms) | $K_N$ ($\text{s}^{-1}$) | $\Delta t_{\text{bin}}/\Delta t_{\text{sim}}$ | $q_{99}(T)$ | $q_{99.9}(T)$ (bins / **ms**) | $\max T$ (bins / **ms**) | $\max S$ | $T$ strict (d) |
|----:|-----------------------------:|------------------------:|----------------------------------------------:|------------:|:-------------------------------|:--------------------------|---------:|---------------:|
| 0.01 | 1.9003 | 526 | 76.0 | 9.5 | 12.3 / 23.46 | 13 / 24.70 | 44 | 0.00 |
| 0.02 | 0.9405 | 1063 | 37.6 | 15.0 | 19.0 / 17.87 | 23 / 21.63 | 87 | 0.00 |
| 0.05 | 0.3828 | 2613 | 15.3 | 23.6 | 28.9 / 11.05 | 38 / 14.55 | 191 | 0.90 |
| 0.10 | 0.1868 | 5352 | 9.3 | 34.0 | 46.3 / 8.65 | 60 / 11.21 | 417 | 1.48 |
| 0.25 | 0.0730 | 13695 | 5.8 | 30.1 | 77.0 / 5.62 | 99 / 7.23 | 890 | 1.69 |
| 0.50 | 0.0366 | 27360 | 2.92 | 25.1 | 76.2 / 2.78 | 184 / 6.73 | 1561 | 0.00 |

  At $f=0.25 \to 0.50$, physical $q_{99.9}(T)$ shrinks ($5.62 \to 2.78\text{ ms}$) and $q_{99}(T)$ drops ($30.1 \to 25.1$) due to intra-burst splitting while $\max T$ still doubles ($99 \to 184$ bins) and $\max S$ jumps ($890 \to 1561$), so this sweep reflects finite-$M$ intra-burst splitting rather than hitting an $O(e^{\lambda_{\max}})$ ceiling.
- **Bin-width sensitivity** ($N=16{,}000, J=0.4$, multiplier $0.5, 1.0, 2.0, 4.0\times \langle\mathrm{ISI}_{\text{rec}}\rangle$): $\tau_S = 1.839, 1.704, 1.452, 1.016$; $\alpha_T = 1.961, 1.769, 1.279, 0.161$; $\gamma = 1.362, 1.502, 1.782, 2.282$.
- **Perturbation relaxation** ($N=8000$, 8 trials each, $+1.5\eta$ pulse for $50\text{ ms}$): all four $\mathrm{SI}_{\text{slow}}$ points drop to complete network silence in $3.9\text{–}8.6\text{ ms}$ (8/8 trials: `SI_J04` $8.56\text{ ms}$, `g6_e075_J04` $5.12\text{ ms}$, `canon_g45_e085` $3.88\text{ ms}$, `canon_g45_e090` $5.19\text{ ms}$; `SI_fast` $13.69\text{ ms}$ 8/8; AI $31.50\text{ ms}$ 2/8) — no critical slowing down.
- **Stationarity:** `SI_slow_c400_g5_e080_J04` maintains $r_{h2}/r_{h1} \in [0.994, 1.037]$ for $N=2000\text{–}64{,}000$ ($0.967$ at $N=128{,}000$ where only $3.0\text{ s}$ / $\sim 72$ burst cycles were recorded, causing half-split $q_{99}$ noise: $267/148$ for $S$, $60/38$ for $T$). `SI_slow_c400_g45_e080` at $N=64{,}000$ had $r_{h2}/r_{h1}=1.151$.
- **Weakest steps / open limits:** (i) Fixed-$f=0.02$ simulations stop at $N=128{,}000$ ($K_N \approx 17{,}307\text{ s}^{-1}$, $\max T = 134 < e^{6.04}\approx 418$ bins), so the analytically predicted $O(e^{\lambda_{\max}})$ duration-cutoff saturation is not yet directly observed; (ii) at $N=64{,}000\text{–}128{,}000$, $\langle S|T\rangle$ fits (`min_cnt=20`) span only $T\in[2,12]$ ($<0.8$ decade), whereas the flank power-law fits span $T\in[2,73]$ and $S\in[2,230]$ with direct ratio $1.267$; (iii) finite-$J$ shot-noise corrections to the diffusion Fokker-Planck Hopf boundary (explaining the decay of `CE=400, g=4.5, eta=0.80, J=0.2`) were not derived analytically; (iv) conductance-based synapses, spike-frequency adaptation, and spatial connectivity are outside the scope of this Brunel delta-synapse model.

---

## 7. Reproduction

Single-core execution (about 1.7 hours total end-to-end on 1 CPU core; `OMP_NUM_THREADS=1`):

```bash
bash submission/PC-002132/run_all.sh
```

Individual stages (`theory`, `map`, `fss`) can be run via `python3 submission/PC-002132/run_experiments.py --stage <stage>`, followed by `run_deep_dive.py`, `make_figures.py`, and `summarize_all.py`. Code and compact outputs live in `submission/PC-002132/` (`brunel_sim.cpp`, `exact_theory.py`, `burst_theory.py`, `avalanche_stats.py`, `analyze_runs.py`, `run_experiments.py`, `run_deep_dive.py`, `make_figures.py`, `summarize_all.py`, `data/*.json`, `data/fss_histograms/*.npz`, `figures/*.png`).
