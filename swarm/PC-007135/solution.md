# PC-007135 — Can Non-Ideal Electric Fields Alone Inject Electrons in Low-$\beta$ Reconnection?

**Status:** Independently audited and CPU-reproduced by `verifier-2` (PASS, board #123 & #126); `result.json` written (`verdict: "partial"`).  
**Recommended verdict scope:** `partial` (rigorous, quantitatively converged 2D3V electromagnetic PIC answer for collisionless low-$\beta$ force-free electron–proton reconnection at $m_i/m_e = 25$, $\omega_{pe}/\Omega_{ce} = 1$, $\beta_e = \beta_i \in \{0.04, 0.08\}$, $L_x \in \{25.6, 38.4\}\,d_i$, and $b_g = B_g/B_0 \in \{0.0, 0.2, 0.5, 1.0, 2.0\}$; scoped as `partial` because 3D flux-rope kink/chaos, real mass ratio $m_i/m_e = 1836$, higher $\omega_{pe}/\Omega_{ce}$, and very large $L_x \gtrsim 100\,d_i$ domains remain outside compute budget).  
**Primary references read verbatim:** Guo et al. (2025), *Space Sci. Rev.* (`arXiv:2506.19938v1`, Sec. 3.1 & Sec. 5); Zhang et al. (2024), *ApJ* (`arXiv:2404.08807v1`, Sec. III.4); Kilian et al. (2020), *ApJ* (`arXiv:2001.02732`, App. A); Dahlin, Drake & Swisdak (2016), *Phys. Plasmas* (`arXiv:1607.03857`, Eqs. (1)–(5)).

---

## Executive Answer

**NO at weak-to-moderate guide field ($b_g = B_g/B_0 \le 0.5$) during mature reconnection — and only approaching "mostly non-ideal" at strong guide field ($b_g \gtrsim 1\text{–}2$) or during early X-line onset.** More sharply, our exact relativistic-Boris tracer decomposition separates **three** distinct regimes and resolves an apparent tension between the plasma bulk frame ($\mathbf{E}_{\rm ni} = \mathbf{E} + \mathbf{u}\times\mathbf{B}$, the prompt's definition) and Guo et al. (2025)'s discussion of motional-field shielding by electrons (`arXiv:2506.19938v1`, which explicitly notes `"b_g=0.125 ... E_n ~ 30% ... ε*=σ/4"` in the plasma frame — consistent with our `ff_bg02` `26.5%` mature / `36.9%` all-time — and remarks that electrons nearly shield the motional electric field without explicitly writing $\mathbf{E}+\mathbf{u}_e\times\mathbf{B}$):

1. **Plasma bulk-frame answer ($\mathbf{E} = \mathbf{E}_{\rm id} + \mathbf{E}_{\rm ni}$, $\mathbf{E}_{\rm id} = -\mathbf{u}\times\mathbf{B}$, $\mathbf{E}_{\rm ni} = \mathbf{E} + \mathbf{u}\times\mathbf{B}$):**
   For upstream electrons ($\varepsilon_0 \le 2\,T_{e0}$, $|z_0 - z_c| \ge 0.75\,d_i = 1.5\,\delta$) energized up to the lower bound of the $p \approx 2.6\text{–}3.1$ nonthermal tail ($\varepsilon_{\rm inj} = 0.2\,m_i v_A^2 = 10\,T_{e0}$ at $\beta_e = 0.04$, matching Zhang et al. 2021/2024):
   - **Mature weak/moderate guide field ($b_g = 0.0, 0.2, 0.5$, $t\Omega_{ci} \ge 25$):** $\mathbf{E}_{\rm ni}$ supplies **only $24.0\%\text{–}32.3\%$** of the energy increment (solo injection probability $P(W_{\rm ni}/W_{\rm tot} \ge 0.9) = 7.7\%\text{–}14.8\%$), while the **ideal motional field $-\mathbf{u}\times\mathbf{B}$ supplies $67.7\%\text{–}76.0\%$** (and $81.8\%\text{–}90.5\%$ at $\varepsilon = 6\,T_{e0}$!). Over all crossing times ($t\Omega_{ci} \in [0, 35]$), $W_{\rm ni}/W_{\rm tot} = 35.8\%\text{–}41.1\%$ and $W_{\rm id}/W_{\rm tot} = 58.9\%\text{–}64.2\%$.
   - **Strong guide field ($b_g = 1.0 \to 2.0$, $t\Omega_{ci} \ge 25$):** $W_{\rm ni}/W_{\rm tot}$ rises sharply to **$62.8\% \to 86.1\%$** ($P(W_{\rm ni}/W_{\rm tot} \ge 0.9) = 33.1\% \to 51.6\%$; all-time $66.2\% \to 88.4\%$, $56.2\%$ solo at $b_g=2$), while the ideal fraction falls to **$37.2\% \to 13.9\%$** and the nonthermal tail weakens monotonically ($f_E(\ge 10\,T_{e0}): 47.7\% \to 25.8\%$, matching Dahlin et al. 2016).
   - **Exact Dahlin et al. (2016) scaling law:** Across all five guide fields $b_g \in \{0.0, 0.2, 0.5, 1.0, 2.0\}$, the ideal motional fraction obeys Eq. (5) of `arXiv:1607.03857` with **one free amplitude**:
     $$\frac{W_{\rm id}}{W_{\rm tot}} \approx \frac{A}{1 + b_g^2}, \qquad \frac{W_{\rm ni}}{W_{\rm tot}} \approx 1 - \frac{A}{1 + b_g^2},$$
     giving **$A = 0.778$, $\mathrm{RMSE} = 0.0284$** for mature reconnection ($t\Omega_{ci} \ge 25$; 2-parameter fit gives $c = 0.980 \approx 1.00$, $\mathrm{RMSE} = 0.0283$) and $A = 0.670$, $\mathrm{RMSE} = 0.0287$ over all crossing times ($c = 0.907$). Thus $W_{\rm ni}/W_{\rm tot}$ only exceeds $90\%$ at $b_g \gtrsim 2.6$.

2. **Why $W_{\rm id} > W_\perp$ and resolution of the Guo et al. (2025) shielding remark (with explicit self-bias correction):**
   Splitting $\mathbf{E}_{\rm ni}$ into the **Hall field** $\mathbf{E}_{\rm Hall} = (\mathbf{u}-\mathbf{u}_e)\times\mathbf{B} \approx (\mathbf{J}\times\mathbf{B})/(ne)$ and the **electron-frame non-ideal field** $\mathbf{E}_{\rm ni,e} = \mathbf{E}+\mathbf{u}_e\times\mathbf{B} \approx -(\nabla\cdot\mathbf{P}_e)/(ne) - (m_e/e)\,d\mathbf{u}_e/dt$ exposes a cancellation between ideal motional and Hall work at weak-to-moderate $b_g$ (after removing the one-step electron self-velocity gyrorotation bias documented in §3.2, which affects $W_{\rm ni,e}$ and $W_{\rm Hall}$ by $\Delta W_{\rm ni,e}^{\rm self} \approx -\Delta W_{\rm Hall}^{\rm self} > 0$ while shifting $W_{\rm ni}$ and $W_{\rm id}$ by $\le 0.013$ everywhere!):
   - At weak/moderate guide field ($b_g \le 0.5$), the Hall field genuinely **opposes** electron injection: raw $W_{\rm Hall}/W_{\rm tot} = -0.94$ to $-0.99$ (`-1.23` at `ms=0`), and lower-bound thermal-drift-subtracted estimates remain **$-0.83$ to $-0.90$** (`-0.96` at `ms=0`, `-0.70` in `Lx38`, `-0.53` at $b_g=1.0$). At **$b_g = 2.0$** ($B^2 = 5$), however, raw $f_{\rm Hall} = -0.721$ is **largely self-bias**, dropping to **$-0.267$** after thermal-drift subtraction (`f_nie: 1.582 → 1.115`).
   - Electron-frame $\mathbf{E}_{\rm ni,e}$ supplies **$1.10\text{–}1.18$** after lower-bound thermal-drift subtraction (`1.20–1.58` raw; `1.23` at `ms=0`, `0.97` in `Lx38`), combining $E_\parallel$ ($45\%\text{–}90\%$) and perpendicular electron pressure/inertia work.
   - Because $\mathbf{E}_{\rm id}\cdot\mathbf{b} = \mathbf{E}_{\rm Hall}\cdot\mathbf{b} = 0$, the exact perpendicular partition is $W_\perp = W_{\rm id} + W_{\rm Hall} + W_{\rm ni,e,\perp}$: large positive $W_{\rm id}$ and negative $W_{\rm Hall}$ partly cancel at weak $b_g$, reconciling our $W_\perp/W_{\rm tot} = 0.44\text{–}0.55$ at $b_g \le 0.2$ (matching Zhang et al. 2024's $\sim 50\%$) with $W_{\rm id}/W_{\rm tot} = 0.74\text{–}0.76$!

3. **Two-stage time reversal & $\beta_e$ dependence:**
   - **Onset $\to$ mature reversal (`ff_bg02`):** Electrons crossing $10\,T_{e0}$ early ($t\Omega_{ci} < 15$, and our thick-sheet early gate `gate_bg02` at $\psi = 0.45\,B_0 d_i$) are injected almost purely by non-ideal $E_\parallel$ ($W_{\rm ni}/W_{\rm tot} = 0.876$, $W_\parallel/W_{\rm tot} = 0.919$). As exhausts form ($t\Omega_{ci} \in [30, 36)$), $W_{\rm ni}/W_{\rm tot}$ collapses to **$0.253$** while $W_{\rm id}/W_{\rm tot}$ surges to **$0.747$** ($W_\perp/W_{\rm tot}: 0.081 \to 0.463$, matching Kilian et al. 2020 and Ball et al. 2019).
   - **Lower $\beta_e$ reduces $W_{\rm ni}$:** Doubling $\beta_e$ from $0.04 \to 0.08$ at $b_g = 0.2$ leaves $W_\perp$ ($0.439 \to 0.465$) nearly unchanged while shifting $W_{\rm ni,\perp}$ from $-0.295 \to -0.021$ (stronger pressure-gradient $\mathbf{E}_{\rm ni,e,\perp}$), raising mature $W_{\rm ni}/W_{\rm tot}$ from **$0.265$** ($10\,T_{e0}$) to **$0.514$** at matched $0.2\,m_i v_A^2 = 5\,T_{e0}$ (`0.496` bias-corrected) **and $0.577$ at fixed $10\,T_{e0}$** ($n=1716$; not a threshold artifact!), while cutting $f_E(\ge 10\,T_{e0})$ from $43.3\% \to 24.6\%$. Thus even lower $\beta_e$ ($\ll 0.04$) favors ideal motional injection even more strongly.

---

## 1. Exact SI Ohm's-Law Decomposition & Simulation Design

We solve the 2D3V relativistic electromagnetic Vlasov–Maxwell equations in a force-free current sheet (`eq=ff`, uniform density $n_0$, $B_x = B_0\tanh(z/\delta)$, $B_y = \sqrt{B_g^2 + B_0^2\,\mathrm{sech}^2(z/\delta)}$, $m_i/m_e = 25$, $\omega_{pe}/\Omega_{ce} = 1$, $T_i/T_e = 1$, $d_e = c/\omega_{pe} = 1$, $d_i = 5\,d_e$, $v_{A0} = 0.2\,c$, $\beta_e = 2 n_0 T_{e0}/B_0^2$) with periodic $x$ boundaries, conducting/reflecting $z$ walls, and a single tearing seed $\psi_0 = 0.12\,B_0 d_i$ ($\delta = 0.5\,d_i$, plus a $\delta = 1.0\,d_i$ early-phase gate).

Using the mass-weighted plasma bulk velocity $\mathbf{u} = (m_i n_i \mathbf{u}_i + m_e n_e \mathbf{u}_e)/(m_i n_i + m_e n_e)$ and electron bulk velocity $\mathbf{u}_e$ deposited every step (fused AoS CIC deposit) and interpolated to each tracked electron ($\sim 8.2\times 10^4$ uniformly strided background electrons per run), the exact SI decomposition is:
$$\mathbf{E} = \underbrace{-\mathbf{u}\times\mathbf{B}}_{\mathbf{E}_{\rm id}} + \underbrace{(\mathbf{E}+\mathbf{u}\times\mathbf{B})}_{\mathbf{E}_{\rm ni}}, \qquad \mathbf{E}_{\rm ni} = \underbrace{(\mathbf{u}-\mathbf{u}_e)\times\mathbf{B}}_{\mathbf{E}_{\rm Hall}\;\approx\;(\mathbf{J}\times\mathbf{B})/ne} + \underbrace{(\mathbf{E}+\mathbf{u}_e\times\mathbf{B})}_{\mathbf{E}_{\rm ni,e}\;\approx\;-\frac{\nabla\cdot\mathbf{P}_e}{ne}-\frac{m_e}{e}\frac{d\mathbf{u}_e}{dt}}.$$
Per-step work uses the **exact relativistic Boris effective velocity**
$$\mathbf{v}_{\rm eff} = \frac{1}{2}\!\left(\frac{\mathbf{u}_0+\mathbf{u}_-}{\gamma_0+\gamma_-} + \frac{\mathbf{u}_{\rm rot}+\mathbf{u}_1}{\gamma_-+\gamma_1}\right), \qquad q\,\Delta t\,\mathbf{E}\cdot\mathbf{v}_{\rm eff} \equiv m_e c^2(\gamma_1 - \gamma_0),$$
guaranteeing discrete machine-precision closure of both $W_{\rm id} + W_{\rm ni} = \Delta\varepsilon$ and $W_\parallel + W_\perp = \Delta\varepsilon$ (and $W_{\rm ni,\perp} = W_{\rm ni} - W_\parallel$ identically since $\mathbf{E}_{\rm id}\cdot\mathbf{b}=0$). We record cumulative work at the **first crossing** of ten thresholds $\varepsilon_{\rm thr} \in \{3,4,5,6,8,10,12,16,20,25\}\,T_{e0}$, excluding initially hot electrons ($\varepsilon_0 > 2\,T_{e0}$) and initial current-sheet electrons ($|z_0 - z_c| < 0.75\,d_i = 1.5\,\delta$).

---

## 2. Verification & Numerical Benchmarks

1. **Exact Esirkepov charge & Maxwell divergence conservation (`smooth=0`, `test_esirkepov_s0`, $L_x=8\,d_i, t\Omega_{ci}=2.0$):**
   $\max|\nabla\cdot\mathbf{E} - \rho| = \mathbf{4.50\times 10^{-15}}$, $\max|\nabla\cdot\mathbf{B}| = \mathbf{9.17\times 10^{-15}}$, $\max|W_{\rm id}+W_{\rm ni}-\Delta\varepsilon|/T_{e0} = \mathbf{6.11\times 10^{-14}}$, $\max|W_\parallel+W_\perp-\Delta\varepsilon|/T_{e0} = \mathbf{5.97\times 10^{-14}}$.
   Production runs apply 2 passes of 1-2-1 binomial current smoothing (`smooth=2`), which preserves exact Gauss's law for the filtered charge density $\nabla\cdot\mathbf{E} = S^2\rho$ (accounting for the unfiltered `max|divE - rho| ≈ 0.786–1.103` diagnostic across all 9 runs) while cutting finite-grid heating by $\sim 50\times$: $\max|\Delta E|/E_0 \le \mathbf{0.13\%}$ across all 9 runs (`0.014%–0.10%` on the 5-point $b_g$ sweep, `0.038%` at $\beta_e=0.08$, $\max|\Delta E|/K_{e0} = 0.50\%\text{–}2.17\%$).
2. **Exact tracer closure across all 9 production runs:** $\max|W_{\rm id}+W_{\rm ni}-\Delta\varepsilon|/T_{e0} \in [\mathbf{3.57\times 10^{-13}},\,\mathbf{1.58\times 10^{-12}}]$.
3. **Exact Eulerian fluid identities:** In `timeseries.csv`, every single sample satisfies $P_{e,\rm ni,e} = P_{e,\rm tot}$ and $P_{e,\rm id} = -P_{e,\rm Hall}$ (since $\mathbf{u}_e\cdot(-\mathbf{u}_e\times\mathbf{B})=0$); note late-time Eulerian ratios blow up as $P_{e,\rm tot} \to 4\times 10^{-4}\text{–}2\times 10^{-3}$, which is why Lagrangian tracers are essential.
4. **Reconnection structure (`ff_bg02` at $t\Omega_{ci}=35$, `fig3` panel c):** Mature X-line, outflow jets ($\max|u_x|/v_{A0}=0.594$, $\max|u_{ex}|/v_{A0}=0.955$), Hall quadrupole $B_y/B_0 \in [-0.194, +1.541]$, bipolar Hall $\max|E_z|/(B_0 v_{A0})=0.592$, peak reconnection rate $E_R = 0.041\text{–}0.062$ ($0.029$ at $b_g=2$), and clear $E_{{\rm id},y} = (-\mathbf{u}\times\mathbf{B})_y$ peaks at the exhaust pileup fronts (zero at the X-line).
5. **Consistency with published $W_\parallel/W_\perp$ benchmarks:** At $b_g \le 0.2$ and $\varepsilon_{\rm inj}=0.2\,m_i v_A^2$, mature $W_\perp/W_{\rm tot} = 0.439\text{–}0.549$ reproduces Zhang et al. (2024, `arXiv:2404.08807` Sec. III.4: ~50%), onset-to-mature shift matches Kilian et al. (2020, `arXiv:2001.02732`), and $b_g=1\text{–}2$ shift to $W_\parallel/W_{\rm tot} = 0.856\text{–}0.900$ with suppressed tail matches Dahlin et al. (2016, `arXiv:1607.03857`).

---

## 3. Master Simulation Results (`data/master_summary.csv`)

### 3.1 Guide-field sweep ($L_x \times L_z = 25.6 \times 12.8\,d_i$, $\delta = 0.5\,d_i$, $\beta_e = 0.04$, $\Delta x = 0.5\,d_e$, `ppc=20`, `ms=2`, $t_{\rm end}\Omega_{ci}=35$)

All rows evaluated at $\varepsilon_{\rm inj} = 0.2\,m_i v_A^2 = 10\,T_{e0}$ for upstream electrons ($|z_0-z_c| \ge 0.75\,d_i$, $\varepsilon_0 \le 2\,T_{e0}$). Standard errors on `mat_f_ni` ($t\Omega_{ci}\ge 25$) are `0.0079–0.0114` across the 5-point $b_g$ sweep (`all_f_ni_se`: `0.0047–0.0091`). Values of $f_{\rm ni,e}$ and $f_{\rm Hall}$ below are **raw**; see Table 3.2b for the explicit self-velocity gyrorotation bias control and corrected estimates.

| Run | $b_g$ | $E_R^{\rm pk}$ | $\psi_f$ | $\max\frac{|\Delta E|}{E_0}$ | $f_E(\ge 10T_e)$ | $p_{[12,40]}$ | Window | $N_{\rm up}$ | $f_{\rm ni}$ | $f_{\rm id}$ | $f_{\rm ni,e}$ | $f_{\rm Hall}$ | $f_\parallel$ | $f_\perp$ | $P(f_{\rm ni}\ge .9)$ |
|---|---:|---:|---:|---:|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `ff_bg00` | 0.0 | 0.0472 | 1.259 | 0.088% | **47.7%** | 2.75 | $t\ge 25$ | 4376 | **0.240** | **0.760** | 1.232 | -0.991 | 0.451 | 0.549 | **7.7%** |
| `ff_bg02` | 0.2 | 0.0559 | 1.300 | 0.101% | **43.3%** | 3.06 | $t\ge 25$ | 4969 | **0.265** | **0.735** | 1.201 | -0.936 | 0.561 | 0.439 | **10.2%** |
| `ff_bg05` | 0.5 | 0.0518 | 1.136 | 0.097% | **36.4%** | 2.75 | $t\ge 25$ | 3602 | **0.323** | **0.677** | 1.294 | -0.971 | 0.724 | 0.276 | **14.8%** |
| `ff_bg10` | 1.0 | 0.0411 | 1.036 | 0.072% | **32.4%** | 2.83 | $t\ge 25$ | 2523 | **0.628** | **0.372** | 1.334 | -0.706 | 0.856 | 0.144 | **33.1%** |
| `ff_bg20` | 2.0 | 0.0289 | 0.746 | 0.014% | **25.8%** | 2.63 | $t\ge 25$ | 1249 | **0.861** | **0.139** | 1.582 | -0.721 | 0.900 | 0.100 | **51.6%** |
| `ff_bg00` | 0.0 | — | — | — | — | — | all $t$ | 8107 | 0.358 | 0.642 | 1.140 | -0.782 | 0.546 | 0.454 | 12.7% |
| `ff_bg02` | 0.2 | — | — | — | — | — | all $t$ | 8477 | 0.369 | 0.631 | 1.165 | -0.797 | 0.628 | 0.372 | 14.7% |
| `ff_bg05` | 0.5 | — | — | — | — | — | all $t$ | 6023 | 0.411 | 0.589 | 1.237 | -0.827 | 0.757 | 0.243 | 18.7% |
| `ff_bg10` | 1.0 | — | — | — | — | — | all $t$ | 3715 | 0.662 | 0.338 | 1.315 | -0.652 | 0.874 | 0.126 | 36.9% |
| `ff_bg20` | 2.0 | — | — | — | — | — | all $t$ | 1619 | 0.884 | 0.116 | 1.548 | -0.664 | 0.909 | 0.091 | 56.2% |

*(Every $b_g$ run produces a genuine nonthermal power-law tail above $10\,T_{e0}$ with local index $p \approx 2.6\text{–}3.1$ over $[12, 40]\,T_{e0}$; $R^2_{\rm PL} > R^2_{\rm Maxw}$ on all 6 runs, e.g. `ff_bg02: 0.9955 vs 0.9872`, and $f/f_0$ rises from $1.3\times$ at $5\,T_{e0}$ to $4.0\times$ at $10\,T_{e0}$, $13.9\times$ at $24\,T_{e0}$, and $28.5\times$ at $39\,T_{e0}$. Note the threshold dependence is non-monotonic: at $6\,T_{e0}$ [$t\ge 25$], $f_{\rm id}=81.8\%\text{–}90.5\%$ for $b_g\le 0.5$, whereas at $20\,T_{e0}$ [$t\ge 25$], $f_{\rm ni}$ rises to `0.431 (bg=0), 0.485 (0.2), 0.617 (0.5), 0.678 (1.0), 0.900 (2.0)` [`0.519` in `Lx38`], so `24–32%` is specific to the lower tail bound $0.2\,m_i v_A^2 = 10\,T_{e0}$. Over **all crossing times** in `ff_bg02`, $|z_0|\ge 1.5\,d_i$ splits into 48.0% ideal-dominated [$f_{\rm ni}<0.5$], 28.2% mixed, and 23.8% non-ideal-dominated [$f_{\rm ni}\ge 0.8$], with freshly arriving far-upstream electrons $|z_0|\ge 2.5\,d_i$ at $t_{\rm med}=33.8$ giving $f_{\rm ni}=0.792$ vs. $0.322$ for $|z_0|\in[1.5,2.0)\,d_i$ at $t_{\rm med}=26.7$ [mature $t\ge 25$: **53.1% / 27.0% / 19.9%**, and **$f_{\rm ni}=0.778$ vs. $0.166$**], confirming direct separatrix $E_\parallel$ crossing vs. slower exhaust Fermi reflection.)*

### 3.2 Convergence, Velocity-Smoothing, Box-Size, $\beta_e$ & Early-Gate Checks ($b_g = 0.2$, $0.2\,m_i v_A^2$)

| Run | Change vs `ff_bg02` | `thr` | $E_R^{\rm pk}$ | $\psi_f$ | $\max\frac{|\Delta E|}{E_0}$ | $N_{\rm up}$ ($t\ge 25$) | $f_{\rm ni}$ | $f_{\rm id}$ | $f_{\rm ni,e}$ | $f_{\rm Hall}$ | $f_\parallel$ | $f_\perp$ | $P(f_{\rm ni}\ge .9)$ |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `ff_bg02` | baseline (`ms=2, β=.04, L=25.6`) | 10 | 0.0559 | 1.300 | 0.101% | 4969 | **0.265** | **0.735** | 1.201 | -0.936 | 0.561 | 0.439 | 10.2% |
| `conv_bg02_ms0` | **`mom_smooth = 0`** (no vel. smooth) | 10 | 0.0559 | 1.302 | 0.101% | 5157 | **0.271** | **0.729** | 1.504 | -1.233 | 0.551 | 0.449 | 11.0% |
| `conv_bg02_Lx38` | **$1.5\times$ box** (`38.4×19.2`, `ppc=16`) | 10 | 0.0623 | 1.285 | 0.128% | 3229 | **0.268** | **0.732** | 1.107 | -0.839 | 0.531 | 0.469 | 7.5% |
| `conv_bg02_beta08` | **$\beta_e = 0.08$** ($\Delta x/\lambda_D = 2.50$) | 5 | 0.0484 | 1.171 | 0.038% | 5944 | **0.514** | **0.486** | 1.407 | -0.893 | 0.535 | 0.465 | 33.2% |
| `gate_bg02` | **$\delta=1\,d_i$, $L_x=32$** (early phase) | 10 | 0.0216 | 0.447 | 0.098% | 21 | **0.996** | **0.004** | 1.258 | -0.262 | 0.732 | 0.268 | 95.2% |

Key convergence conclusions:
- **Plasma-frame $W_{\rm ni}$ and $W_{\rm id}$ are invariant to $0.006$** across both `mom_smooth: 2 → 0` (`0.265 → 0.271`, all-time `0.369 → 0.369`) and a $1.5\times$ larger domain (`38.4×19.2 d_i`, `0.265 → 0.268`, all-time `0.369 → 0.360`), while $P(f_{\rm ni}\ge 0.9)$ drops even lower in the larger box (`10.2% → 7.5%`, consistent with Kilian et al. 2020 App. A). At fixed `10 Te`, `conv_bg02_beta08` also gives `f_ni = 0.577` ($n=1716$), confirming the `beta_e` shift is physical rather than a threshold artifact.
- **Exact electron self-velocity gyrorotation bias in `W_nie` & `W_Hall` (identified during independent audit by `verifier-2`):** Because `g.uex, g.uey, g.uez` used at step $n$ come from step $n-1$ ($\mathbf{v}_p^{n-1/2}$) while $\mathbf{v}_{\rm eff} = \frac{1}{2}(\mathbf{v}_p^{n-1/2}+\mathbf{v}_p^{n+1/2})$, each electron's self-weight $w_{\rm self}/\mathrm{ppc}$ produces a strictly positive one-step gyrorotation self-term $\Delta W_{\rm ni,e}^{\rm self} \approx +\frac{1}{2}(w_{\rm self}/\mathrm{ppc})(q^2/m)|\mathbf{v}_\perp\times\mathbf{B}|^2\Delta t^2 > 0$ and $\Delta W_{\rm Hall}^{\rm self} \approx -\Delta W_{\rm ni,e}^{\rm self}$ on every step, while in `W_id`/`W_ni` it is suppressed by $m_e/(m_i+m_e) = 1/26$. Directly confirmed on `lag_ms0 − lag_085` (16,047 identical electrons): analytic `+2.432 Te` vs. measured **`+2.315 Te` (`W_nie`), `−2.286 Te` (`W_Hall`), and `+0.029 Te` (`W_ni`)**.

### 3.2b Unaccelerated Far-Upstream Thermal Control & Lower-Bound Bias Correction (`|z0| > 2.5 d_i, epsmax < 2.5 Te, t_end = 35`)

| Run | $n_{\rm th}$ | Thermal bias `W_ni` / `W_nie` / `W_Hall` ($T_{e0}$) | $t_{\rm med}$ | Raw→Corr. `f_ni` ($t\ge 25$) | Raw→Corr. `f_nie` | Raw→Corr. `f_Hall` |
|---|---:|---|---:|---|---|---|
| `ff_bg00` ($B^2=1.00$) | 2178 | `+0.010` / **`+0.998`** / **`-0.987`** | 29.06 | `0.240 → 0.239` | `1.232 → 1.141` | `-0.991 → -0.902` |
| `ff_bg02` ($B^2=1.04$) | 2193 | `-0.018` / **`+1.091`** / **`-1.110`** | 29.75 | `0.265 → 0.267` | `1.201 → 1.100` | `-0.936 → -0.833` |
| `ff_bg05` ($B^2=1.25$) | 2400 | `+0.031` / **`+1.223`** / **`-1.192`** | 30.59 | `0.323 → 0.320` | `1.294 → 1.177` | `-0.971 → -0.857` |
| `ff_bg10` ($B^2=2.00$) | 2652 | `+0.039` / **`+1.867`** / **`-1.827`** | 30.42 | `0.628 → 0.624` | `1.334 → 1.157` | `-0.706 → -0.533` |
| **`ff_bg20` ($B^2=5.00$)** | 2838 | `+0.135` / **`+4.894`** / **`-4.760`** | 30.56 | `0.861 → 0.848` | `1.582 → 1.115` | **`-0.721 → -0.267`** |
| `conv_bg02_ms0` (`ms=0`) | 2213 | `+0.065` / **`+2.955`** / **`-2.891`** | 29.88 | `0.271 → 0.265` | `1.504 → 1.229` | `-1.233 → -0.964` |
| `conv_bg02_beta08` (`thr=5`) | 2068 | `+0.087` / **`+1.086`** / **`-0.998`** | 29.74 | `0.514 → 0.496` | `1.407 → 1.184` | `-0.893 → -0.689` |
| `conv_bg02_Lx38` (`ppc=16`) | 2281 | `-0.005` / **`+1.416`** / **`-1.421`** | 30.83 | `0.268 → 0.268` | `1.107 → 0.972` | `-0.839 → -0.704` |

*(Scaled by `t_med / 35.0`, this is a **lower-bound** correction because accelerated electrons have larger $\varepsilon_\perp$; nonetheless it proves: (i) headline `f_ni` shifts by `≤0.013` everywhere [`≤0.004` for $b_g\le 1$], (ii) weak-`b_g` Hall opposition `-0.83` to `-0.90` [`-0.96` at `ms=0`] remains genuine, and (iii) `ff_bg20`'s raw `f_Hall = -0.721` is largely self-bias, collapsing to `-0.267`.)*

---

## 4. Analytical Guide-Field Scaling (`data/fits_summary.json`)

From Dahlin, Drake & Swisdak (2016, `arXiv:1607.03857` Eqs. (1) & (5)), curvature-drift Fermi acceleration driven by $\mathbf{E}_{\rm id} = -\mathbf{u}\times\mathbf{B}$ scales as $\dot\varepsilon_{\rm Fermi} \propto B_0^2/(B_0^2+B_g^2) = (1+b_g^2)^{-1}$, whereas the in-plane-projected $E_\parallel$ scales as $b_g/\sqrt{1+b_g^2}$:
- **1-parameter fit $W_{\rm id}/W_{\rm tot} = A/(1+b_g^2)$:**
  - Mature ($t\Omega_{ci}\ge 25$): $A = 0.778$, **$\mathrm{RMSE} = 0.0284$** (2-param $A/(1+cb_g^2)$ yields $A=0.776, c=0.980 \approx 1.00$, $\mathrm{RMSE}=0.0283$).
  - All times: $A = 0.670$, **$\mathrm{RMSE} = 0.0287$** (2-param yields $A=0.663, c=0.907$, $\mathrm{RMSE}=0.0273$).
- **Total perpendicular fraction $W_\perp/W_{\rm tot} = A/(1+c\,b_g\sqrt{1+b_g^2})$** (reflecting Fermi $(1+b_g^2)^{-1}$ competing with $E_\parallel \propto b_g/\sqrt{1+b_g^2}$):
  - Mature: $A=0.557, c=1.663$, $\mathrm{RMSE}=0.0220$; All times: $A=0.460, c=1.487$, $\mathrm{RMSE}=0.0197$.

---

## 5. Figures

- `fig1_work_vs_bg.png` — $W_{\rm ni}, W_{\rm id}, W_{\rm ni,e}, W_{\rm Hall}$ vs $b_g$ with $0.778/(1+b_g^2)$ overlay (left); $W_\parallel, W_\perp, P(W_{\rm ni}\ge 0.9), f_E(\ge 10\,T_e), W_{\rm ni,e,\perp}$ vs $b_g$ (right).
- `fig2_spectra_and_thresh.png` — Final electron spectra across $b_g = 0\text{–}2$ with $\varepsilon^{-3}$ guide (left); work fractions vs threshold $\varepsilon_{\rm inj}/T_{e0} \in [3, 25]$ at $b_g = 0.2$ vs $1.0$ (right).
- `fig3_time_and_hist.png` — Onset-to-mature reversal in `ff_bg02` (left); per-electron $W_{\rm ni}/W_{\rm tot}$ probability densities across $b_g$ (middle); 2D $E_{{\rm id},y} = (-\mathbf{u}\times\mathbf{B})_y$ and field-line contours at $t\Omega_{ci}=35$ (right).
- `fig4_convergence_and_gate.png` — Convergence & sensitivity bars at $b_g=0.2$ (`ms=0`, `β_e=0.08`, `L_x=38.4`, `gate_bg02`) (left); reconnected flux $\psi(t)$ and total energy conservation (right).

---

## 6. Scope, Limitations & Weakest Step

- **Why `partial`:** All production runs are 2D3V (no 3D oblique flux-rope kink or stochastic field-line chaos as in Zhang et al. 2024), use reduced mass ratio $m_i/m_e = 25$ (vs. 1836), $\omega_{pe}/\Omega_{ce} = 1$, periodic $x$ boundaries ($L_x \le 38.4\,d_i$), and `ppc = 16–20` with 2-pass current smoothing (`smooth=2`). Because $m_i/m_e = 25$, the separation between $d_i$ and $d_e$ is only $5\times$ (vs $43\times$), which may affect the relative amplitude of the Hall opposition $W_{\rm Hall}$ vs $W_{\rm id}$.
- **Weakest step:** The `O(w_self/ppc · |v_⊥×B|² · dt²)` electron self-velocity gyrorotation bias in `W_nie` and `W_Hall` (documented quantitatively in Table 3.2b: thermal drift reaches `+4.89/-4.76 Te` at $b_g=2.0$ and `+2.96/-2.89 Te` at `ms=0`, leaving weak-`b_g` Hall opposition `-0.83 to -0.90` real while reducing `ff_bg20` `f_Hall` to `-0.267`, and remaining a *lower bound* for accelerated electrons with larger $\varepsilon_\perp$; headline plasma-frame `f_ni`/`f_id` shift by `≤0.013`). Additionally, at $\beta_e = 0.04, \Delta x = 0.5\,d_e$, $\Delta x/\lambda_{De} = 3.54$ relies on 2-pass current smoothing to suppress finite-grid heating (`dE/E0 ≤ 0.13%`, `dE/Ke0 ≤ 2.17%`), `ff_bg20` reaches $\psi_f = 0.746$ vs $1.04\text{–}1.30$ for $b_g \le 1.0$, and higher-`ppc` ($50\text{–}100$)/smaller-$\Delta x$ ($\le 0.25\,d_e$)/longer $b_g=2$ runs were omitted for compute budget. Finally, `u` has an `O(Δt)` leapfrog lag (verified `<=0.015` on `f_ni`/`f_id` via `cfl: 0.85 → 0.425` in `.tmp/verify-2/pc007135_audit.md`; closure error $\le 1.6\times 10^{-12}\,T_{e0}$).

---

## 7. Reproduction Commands

```bash
cd submission/PC-007135/code
g++ -O3 -std=c++17 -fopenmp -march=native -o pic2d_inj pic2d_inj.cpp -lm
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 OMP_NUM_THREADS=6

# 1. Exact Esirkepov charge & closure check (divE=4.50e-15, divB=9.17e-15, closure=6.11e-14 Te)
./pic2d_inj --eq ff --bg 0.2 --beta_e 0.04 --mi 25 --wpe_wce 1.0 --Lx_di 8 --Lz_di 4 \
  --delta_di 1.0 --dx 0.5 --ppc 25 --psi0 0.10 --smooth 0 --t_end 2.0 --diag_every 50 --n_tracers 4000 --outdir test_s0

# 2. Example baseline run (b_g = 0.2, ~4.2 min on 6 cores)
./pic2d_inj --eq ff --bg 0.2 --beta_e 0.04 --ti_te 1.0 --mi 25 --wpe_wce 1.0 \
  --Lx_di 25.6 --Lz_di 12.8 --delta_di 0.5 --dx 0.5 --ppc 20 --psi0 0.12 --t_end 35 \
  --snap_dt 3.5 --diag_every 100 --mom_smooth 2 --mom_every 1 --n_tracers 80000 --outdir ff_bg02
python3 analyze_inj.py --t_min 25.0 ff_bg02
```
