# PC-007135 — Can Non-Ideal Electric Fields Alone Inject Electrons in Low-$\beta$ Reconnection?

**Verdict scope:** `partial` (2D3V electromagnetic PIC study of collisionless low-$\beta$ force-free electron–proton reconnection at $m_i/m_e = 25$, $\omega_{pe}/\Omega_{ce} = 1$, $\beta_e = \beta_i \in \{0.04, 0.08\}$, $L_x \in \{25.6, 38.4\}\,d_i$, and $b_g = B_g/B_0 \in \{0.0, 0.2, 0.5, 1.0, 2.0\}$; scoped as `partial` because 3D flux-rope kink/chaos, realistic mass ratio $m_i/m_e = 1836$, higher $\omega_{pe}/\Omega_{ce}$, open boundaries, and $L_x \gtrsim 100\,d_i$ domains remain open).  
**Primary references:** Guo et al. (2025), *Space Sci. Rev.* (`arXiv:2506.19938v1`, Sec. 3.1 & Sec. 5); Zhang et al. (2024), *ApJ* (`arXiv:2404.08807v1`, Sec. III.4); Kilian et al. (2020), *ApJ* (`arXiv:2001.02732`, App. A); Dahlin, Drake & Swisdak (2016), *Phys. Plasmas* (`arXiv:1607.03857`, Eqs. (1)–(5)).

---

## Executive Answer

**In this 2D reduced-mass low-$\beta$ setup, non-ideal electric fields $\mathbf{E}_{\rm ni} = \mathbf{E} + \mathbf{u}\times\mathbf{B}$ cannot alone inject upstream electrons into the nonthermal tail during mature reconnection at weak guide field ($b_g = B_g/B_0 \le 0.2$), and only approach supplying most or nearly all of the work at strong guide field ($b_g = 1\text{–}2$) or during early X-line onset.**

Because the final electron spectra exhibit a heated-exhaust shoulder ($p \approx 1.5\text{–}1.7$ over $[3, 12]\,T_{e0}$ at $b_g \le 0.2$) that transitions to the steeper $p \approx 2.8\text{–}3.2$ nonthermal power-law tail only above a spectral break $E_b \approx 13.6\text{–}16.5\,T_{e0}$ (rather than at the $0.2\,m_i v_A^2 = 10\,T_{e0}$ heuristic alone), we determine the lower bound of the power law directly from each run's spectrum (`code/spectral_fits.py`, §3) **and** report the complete work partition across the full plausible tail-onset range $\varepsilon_{\rm thr} \in [10, 20]\,T_{e0}$ (`data/threshold_scan.csv`, §4):

1. **Plasma bulk-frame answer ($\mathbf{E} = \mathbf{E}_{\rm id} + \mathbf{E}_{\rm ni}$, $\mathbf{E}_{\rm id} = -\mathbf{u}\times\mathbf{B}$, $\mathbf{E}_{\rm ni} = \mathbf{E} + \mathbf{u}\times\mathbf{B}$)** for upstream electrons ($|z_0 - z_c| \ge 0.75\,d_i$, $\varepsilon_0 \le 2\,T_{e0}$) during mature reconnection ($t\Omega_{ci} \ge 25$):
   - **Weak guide field ($b_g = 0.0, 0.2$):** The ideal motional field $-\mathbf{u}\times\mathbf{B}$ supplies the **majority** of the injection work across the **entire** plausible tail-onset range $[10, 20]\,T_{e0}$:
     - At $b_g = 0.0$: $f_{\rm ni} = 25.1\%$ ($10\,T_{e0}$) $\to$ **$35.6\%$ at the fitted spectral break $E_b = 13.8\,T_{e0}$** ($36.1\%$ at $14\,T_{e0}$, $39.7\%$ at $16\,T_{e0}$) $\to$ $44.4\%$ ($20\,T_{e0}$), so $f_{\rm id} = 74.9\% \to 64.4\% \to 55.6\%$.
     - At $b_g = 0.2$: $f_{\rm ni} = 26.9\%$ ($10\,T_{e0}$) $\to$ **$41.1\%$ at the fitted spectral break $E_b = 14.5\,T_{e0}$** ($39.8\%$ at $14\,T_{e0}$, $43.9\%$ at $16\,T_{e0}$) $\to$ $49.5\%$ ($20\,T_{e0}$), so $f_{\rm id} = 73.1\% \to 58.9\% \to 50.5\%$.
     - Across $[10, 20]\,T_{e0}$, the solo non-ideal injection fraction $P(W_{\rm ni}/W_{\rm tot} \ge 0.9)$ actually **decreases** with threshold: $8.2\% \to 6.7\% \to 5.6\%$ at $b_g = 0.0$ and $9.3\% \to 7.8\% \to 6.8\%$ at $b_g = 0.2$ (plateauing at $f_{\rm ni} \approx 50\%\text{–}51\%$ and $P(\ge 0.9) \approx 5\%$ at $25\text{–}30\,T_{e0}$).
   - **Moderate guide field ($b_g = 0.5$) — threshold-sensitive transition regime:** The final spectrum rolls over more gradually ($p \approx 1.9 \to 2.9$, without a sharp single break), and the dominant field **switches** across $[10, 20]\,T_{e0}$: $f_{\rm ni}$ rises from $33.9\%$ at $10\,T_{e0}$ through $48.0\%$ at $14\,T_{e0}$ ($49.0\%$ at the BPL OLS break $14.4\,T_{e0}$, $44.1\%$ at WLS $12.7\,T_{e0}$), **crosses $50\%$ at $\varepsilon_{\rm thr} \approx 14.8\,T_{e0}$** ($50.5\%$ at $15\,T_{e0}$, $53.6\%$ at $16\,T_{e0}$), and reaches $61.7\%$ at $20\,T_{e0}$. Thus the motional field does **not** supply most of the work at $b_g = 0.5$ across the upper half of $[10, 20]\,T_{e0}$ — though even at $20\,T_{e0}$, $f_{\rm id} = 38.3\%$ remains substantial and $P(W_{\rm ni}/W_{\rm tot} \ge 0.9) = 19.5\%$ ($15.2\%\text{–}19.5\%$ across $[10, 20]\,T_{e0}$).
   - **Strong guide field ($b_g = 1.0, 2.0$):** Non-ideal work supplies the **majority** across the **entire** plausible range $[10, 20]\,T_{e0}$ with weak threshold sensitivity:
     - At $b_g = 1.0$: $f_{\rm ni} = 63.0\%$ ($10\,T_{e0}$) $\to$ **$65.6\%$ at the fitted break $E_b = 16.5\,T_{e0}$** ($65.7\%$ at $14\text{–}16\,T_{e0}$) $\to$ $66.9\%$ ($20\,T_{e0}$), with $P(\ge 0.9) = 33.7\% \to 31.6\% \to 30.1\%$.
     - At $b_g = 2.0$: $f_{\rm ni} = 86.3\%$ ($10\,T_{e0}$) $\to$ $88.3\%\text{–}88.8\%$ ($14\text{–}16\,T_{e0}$) $\to$ $90.1\%$ ($20\,T_{e0}$), with $P(\ge 0.9) = 52.0\% \to 54.3\%$, while the nonthermal tail weakens monotonically ($f_E(\ge 14\,T_{e0}): 35.4\% \to 18.8\%$; $f_E(\ge 10\,T_{e0}): 47.7\% \to 25.8\%$, matching Dahlin et al. 2016).
   - **Dahlin et al. (2016) guide-field scaling across thresholds:** Across all five guide fields, the 1-parameter Fermi suppression law $f_{\rm id} \approx A(\varepsilon_{\rm thr}) / (1 + b_g^2)$ (`arXiv:1607.03857`, Eq. 5) fits even more tightly near the spectral break than at $10\,T_{e0}$: $A = 0.641$, $\mathrm{RMSE} = 0.0135$ at $14\,T_{e0}$ (vs. $A = 0.768$, $\mathrm{RMSE} = 0.0249$ at $10\,T_{e0}$; $A = 0.598$, $\mathrm{RMSE} = 0.0222$ at $16\,T_{e0}$; $A = 0.537$, $\mathrm{RMSE} = 0.0364$ at $20\,T_{e0}$).

2. **Physical mechanism of threshold sensitivity (Hall-layer saturation vs. constant $W_\parallel/W_{\rm tot}$):**
   Because $\mathbf{E}_{\rm id}\cdot\mathbf{b} = 0$, the exact identity $W_{\rm ni} = W_\parallel + W_{\rm ni,\perp}$ holds step-by-step, with $W_{\rm ni,\perp} = W_{\rm Hall} + W_{\rm ni,e,\perp}$. At $b_g \le 0.5$, the opposing Hall work $W_{\rm Hall}$ **saturates** in absolute energy near $-8.3$ to $-9.3\,T_{e0}$ for all $\varepsilon_{\rm thr} \in [10, 25]\,T_{e0}$ (so $W_{\rm ni,\perp}$ stays bounded near $-3.65\,T_{e0}$ at $b_g = 0.5$, and $-1.8$ to $-2.7\,T_{e0}$ at $b_g = 0.2$), whereas $W_\parallel / W_{\rm tot}$ remains nearly threshold-invariant ($\approx 0.45\text{–}0.47$ at $b_g = 0$, $0.56\text{–}0.59$ at $b_g = 0.2$, $0.73\text{–}0.80$ at $b_g = 0.5$). As $\Delta\varepsilon$ grows from $6\,T_{e0} \to 25\,T_{e0}$, the fixed negative Hall-layer offset $|W_{\rm ni,\perp}|/\Delta\varepsilon$ shrinks toward zero, pulling $f_{\rm ni} = f_\parallel + f_{\rm ni,\perp}$ upward toward $f_\parallel$ (causing $b_g = 0.5$ to cross $0.5$ near $15\,T_{e0}$ while $b_g = 0, 0.2$ stay $\le 0.50$ through $20\,T_{e0}$).

3. **Onset-to-mature reversal & $\beta_e$ dependence (verified at the fitted spectral breaks):**
   - **Onset $\to$ mature reversal (`ff_bg02`):** Holds across every threshold in $[10, 20]\,T_{e0}$. At $14\,T_{e0}$ (near $E_b$), early crossings ($t\Omega_{ci} < 15$) give $f_{\rm ni} = 0.886$, $f_\parallel = 0.930$, $P(\ge 0.9) = 59.3\%$, reversing to $f_{\rm ni} = 0.375$, $f_{\rm id} = 0.625$, $P(\ge 0.9) = 7.4\%$ at $t\Omega_{ci} \in [30, 36)$ (at $10\,T_{e0}$: $0.876 \to 0.269$; at $20\,T_{e0}$: $0.891 \to 0.488$, $P(\ge 0.9): 58.1\% \to 7.5\%$).
   - **Lower $\beta_e$ favors ideal motional work (both at matched $0.2\,m_i v_A^2$ and break-to-break):** Doubling $\beta_e$ from $0.04 \to 0.08$ at $b_g = 0.2$ shifts the spectral break down from $E_b = 14.5\,T_{e0} \to 10.3\,T_{e0}$ (OLS; $13.6 \to 9.5\,T_{e0}$ WLS) and raises mature $f_{\rm ni}$ from $26.9\%$ ($10\,T_{e0}$) to $51.1\%$ at matched $0.2\,m_i v_A^2 = 5\,T_{e0}$ (`0.492` bias-corrected) **and** from $41.1\%$ to **$60.6\%$** comparing each run at its own OLS spectral break ($39.8\% \to 60.1\%$ at $14$ vs $10\,T_{e0}$).

---

## 1. Exact SI Ohm's-Law Decomposition & Simulation Design

We solve the 2D3V relativistic electromagnetic Vlasov–Maxwell equations in a force-free current sheet (`eq=ff`, uniform density $n_0$, $B_x = B_0\tanh(z/\delta)$, $B_y = \sqrt{B_g^2 + B_0^2\,\mathrm{sech}^2(z/\delta)}$, $m_i/m_e = 25$, $\omega_{pe}/\Omega_{ce} = 1$, $T_i/T_e = 1$, $d_e = c/\omega_{pe} = 1$, $d_i = 5\,d_e$, $v_{A0} = 0.2\,c$, $\beta_e = 2 n_0 T_{e0}/B_0^2$) with periodic $x$ boundaries, conducting/reflecting $z$ walls, and a single tearing seed $\psi_0 = 0.12\,B_0 d_i$ ($\delta = 0.5\,d_i$, plus a $\delta = 1.0\,d_i$ early-phase gate `gate_bg02`).

Using the mass-weighted plasma bulk velocity $\mathbf{u} = (m_i n_i \mathbf{u}_i + m_e n_e \mathbf{u}_e)/(m_i n_i + m_e n_e)$ and electron bulk velocity $\mathbf{u}_e$ deposited every step and interpolated to each tracked electron ($\sim 8.2\times 10^4$ uniformly strided background electrons per run), the exact SI decomposition is:
$$\mathbf{E} = \underbrace{-\mathbf{u}\times\mathbf{B}}_{\mathbf{E}_{\rm id}} + \underbrace{(\mathbf{E}+\mathbf{u}\times\mathbf{B})}_{\mathbf{E}_{\rm ni}}, \qquad \mathbf{E}_{\rm ni} = \underbrace{(\mathbf{u}-\mathbf{u}_e)\times\mathbf{B}}_{\mathbf{E}_{\rm Hall}\;\approx\;(\mathbf{J}\times\mathbf{B})/ne} + \underbrace{(\mathbf{E}+\mathbf{u}_e\times\mathbf{B})}_{\mathbf{E}_{\rm ni,e}\;\approx\;-\frac{\nabla\cdot\mathbf{P}_e}{ne}-\frac{m_e}{e}\frac{d\mathbf{u}_e}{dt}}.$$
Per-step work uses the **exact relativistic Boris effective velocity**
$$\mathbf{v}_{\rm eff} = \frac{1}{2}\!\left(\frac{\mathbf{u}_0+\mathbf{u}_-}{\gamma_0+\gamma_-} + \frac{\mathbf{u}_{\rm rot}+\mathbf{u}_1}{\gamma_-+\gamma_1}\right), \qquad q\,\Delta t\,\mathbf{E}\cdot\mathbf{v}_{\rm eff} \equiv m_e c^2(\gamma_1 - \gamma_0),$$
guaranteeing discrete machine-precision closure of both $W_{\rm id} + W_{\rm ni} = \Delta\varepsilon$ and $W_\parallel + W_\perp = \Delta\varepsilon$ (and $W_{\rm ni,\perp} = W_{\rm ni} - W_\parallel$ identically since $\mathbf{E}_{\rm id}\cdot\mathbf{b}=0$). We record cumulative work at the **first crossing** of 14 thresholds $\varepsilon_{\rm thr} \in \{3,4,5,6,8,10,12,14,15,16,18,20,25,30\}\,T_{e0}$ (expanding the original 10 thresholds with passive bins at $14, 15, 18, 30\,T_{e0}$), excluding initially hot electrons ($\varepsilon_0 > 2\,T_{e0}$) and initial current-sheet electrons ($|z_0 - z_c| < 0.75\,d_i = 1.5\,\delta$).

To ensure complete internal consistency across all spectra, spectral fits, and 14-threshold tables, the five guide-field sweep runs (`ff_bg00`–`ff_bg20`) and `conv_bg02_beta08` were executed deterministically with `OMP_NUM_THREADS=1` (and `conv_bg02_ms0` with `OMP_NUM_THREADS=2`), also writing passive reconnection-layer spectra `*_spectra_layer.csv` for $|z-z_c| \le 2.5\,d_i$. Every single rerun matches the original multi-threaded $10\,T_{e0}$ (and $5\,T_{e0}$ for $\beta_e = 0.08$) work fractions to within $0.002\text{–}0.016$ ($\lesssim 1.5\sigma$ of the Monte Carlo standard error).

---

## 2. Verification & Numerical Benchmarks

1. **Exact Esirkepov charge & Maxwell divergence conservation (`smooth=0`, $L_x=8\,d_i, t\Omega_{ci}=2.0$):**
   $\max|\nabla\cdot\mathbf{E} - \rho| = \mathbf{4.50\times 10^{-15}}$, $\max|\nabla\cdot\mathbf{B}| = \mathbf{9.17\times 10^{-15}}$, $\max|W_{\rm id}+W_{\rm ni}-\Delta\varepsilon|/T_{e0} = \mathbf{6.11\times 10^{-14}}$, $\max|W_\parallel+W_\perp-\Delta\varepsilon|/T_{e0} = \mathbf{5.97\times 10^{-14}}$.
   Production runs apply 2 passes of 1-2-1 binomial current smoothing (`smooth=2`), preserving exact Gauss's law for the filtered charge density $\nabla\cdot\mathbf{E} = S^2\rho$ while keeping total energy drift $\max|\Delta E|/E_0 \le \mathbf{0.13\%}$ across all 9 runs (`0.014%–0.101%` on the 5-point $b_g$ sweep, `0.036%` at $\beta_e = 0.08$, $\max|\Delta E|/K_{e0} = 0.47\%\text{–}2.17\%$).
2. **Exact tracer closure across all 9 runs:** $\max|W_{\rm id}+W_{\rm ni}-\Delta\varepsilon|/T_{e0} \in [\mathbf{3.57\times 10^{-13}},\,\mathbf{2.26\times 10^{-12}}]$.
3. **Exact Eulerian fluid identities:** Every sample in `data/*_ts.csv` satisfies $P_{e,\rm ni,e} = P_{e,\rm tot}$ and $P_{e,\rm id} = -P_{e,\rm Hall}$ (since $\mathbf{u}_e\cdot(-\mathbf{u}_e\times\mathbf{B})=0$); late-time Eulerian ratios blow up as $P_{e,\rm tot} \to 4\times 10^{-4}\text{–}2\times 10^{-3}$, motivating Lagrangian tracer tracking.
4. **Consistency with published $W_\parallel/W_\perp$ benchmarks:** At $b_g \le 0.2$, mature $W_\perp/W_{\rm tot} = 0.43\text{–}0.55$ across $[10, 20]\,T_{e0}$ reproduces Zhang et al. (2024, `arXiv:2404.08807` Sec. III.4: ~50%), the onset-to-mature shift matches Kilian et al. (2020, `arXiv:2001.02732`), and the $b_g = 1\text{–}2$ shift to $W_\parallel/W_{\rm tot} = 0.86\text{–}0.94$ with suppressed nonthermal tail matches Dahlin et al. (2016, `arXiv:1607.03857`).

---

## 3. Spectral Fitting & Justification of the Injection Energy (`code/spectral_fits.py`, `data/spectral_fits.csv`)

A key finding of this revision is that the Zhang et al. (2021/2024) scaling $\varepsilon_{\rm inj} = 0.2\,m_i v_A^2 = 10\,T_{e0}$ (at $\beta_e = 0.04$) **underestimates** the lower energy bound of the $p \approx 2.8\text{–}3.2$ power-law tail in these 2D $m_i/m_e=25$ spectra. Over $[3, 12]\,T_{e0}$, the final spectra at $b_g = 0$ and $0.2$ exhibit a much flatter heated-exhaust shoulder ($p_{[3,12]} = 1.59$ and $1.57$), and reach $p \approx 2.8\text{–}3.2$ only above $\sim 13\text{–}16\,T_{e0}$ (Fig. 2a–b). Exhaust-layer spectra restricted to $|z - z_c| \le 2.5\,d_i$ (`data/*_spectra_layer.csv`) show an even flatter shoulder ($p_{[3,12]} = 1.10$ and $1.12$) breaking at $11.9$ and $13.4\,T_{e0}$ onto the identical steep tail ($p_{[16,40]} = 2.73$ and $3.14$), confirming that the flat $3\text{–}12\,T_{e0}$ shelf is the heated reconnection-exhaust thermal core rather than a cold-upstream mixing artifact.

### 3.1 Stated Fitting Procedure

To locate the lower bound of the steep power-law tail objectively for each run, `code/spectral_fits.py` applies three complementary diagnostics to the final spectrum $dN/d\varepsilon$ ($t\Omega_{ci} = 35$, where $\mathrm{hist}_i / (\varepsilon_i \Delta\ln\varepsilon)$ gives $dN/d\varepsilon$ and $N_i = \mathrm{hist}_i / w_{\rm loc}$ gives the exact macroparticle count per bin):
1. **Piecewise continuous broken power law (BPL)** on the suprathermal range $\varepsilon \in [4, 45]\,T_{e0}$ (above the cold $T_{e0}$ Maxwellian core and below the high-energy cutoff, requiring $\mathrm{hist}_i \ge 1.5$, i.e. $\ge 96\text{–}120$ macroparticles/bin):
   $$\frac{dN}{d\varepsilon} = A\begin{cases} (\varepsilon/E_b)^{-p_1}, & \varepsilon < E_b, \\ (\varepsilon/E_b)^{-p_2}, & \varepsilon \ge E_b, \end{cases}$$
   optimized globally over $E_b \in [6, 26]\,T_{e0}$ by both unweighted log-OLS and Poisson-weighted least squares (WLS, $\sigma_{\ln y_i} = N_i^{-1/2}$), with 500-draw Poisson bootstrap uncertainties on $E_b$ and sensitivity checks over $E_{\rm hi} \in \{30, 35, 40, 45, 50\}\,T_{e0}$ and $E_a \in \{3, 4, 5, 6\}\,T_{e0}$.
2. **Sharp-break test (`1PL+cut` vs. `BPL+cut`) & smoothly broken power law (`SBPL`)** over $[4, 100]\,T_{e0}$ ($\mathrm{hist}_i \ge 0.5$): comparing $A\,\varepsilon^{-p} e^{-\varepsilon/E_c}$ against a broken power law multiplied by $e^{-\varepsilon/E_c}$ using both WLS $\chi^2_\nu$ and exact Poisson-count deviance $\Delta\mathrm{BIC} = \mathrm{BIC}_{\rm 1PL+cut} - \mathrm{BIC}_{\rm BPL+cut}$ (plus a 5-parameter smoothly broken power law $A[(\varepsilon/E_b)^{s p_1} + (\varepsilon/E_b)^{s p_2}]^{-1/s}$ over $[4, 45]\,T_{e0}$) separates runs with a statistically decisive spectral knee from runs with a gradual exponential rollover.
3. **Non-parametric Clauset–Shalizi–Newman (2009) binned-CDF KS test & sliding-$E_{\rm lo}$ scan** over $[E_{\rm lo}, 45]\,T_{e0}$ (`data/spectral_fits.json`): computes the exact binned-MLE truncated power law $P(\varepsilon) \propto \varepsilon^{-\hat{p}}$ and identifies the lowest $E_{\rm lo}$ whose empirical-vs.-model CDF distance satisfies the $\alpha = 0.05$ threshold $D_{\rm KS} \le 1.36/\sqrt{N}$, completely independent of log-space least-squares weighting.

### 3.2 Spectral-Break Summary Across All Runs

| Run | $p_{[3,12]}$ | $p_{[16,40]}$ | BPL OLS $E_b$ ($T_{e0}$) | $p_1 \to p_2$ (OLS) | log-RMSE (BPL vs 1PL) | BPL WLS $E_b$ ($T_{e0}$) | $E_{\rm hi}\in[30,50]$ range (O / W) | `1PL+cut` $\to$ `BPL+cut` $\chi^2_\nu$ | Exhaust $|z|\le 2.5d_i$ $E_b$ |
|---|---:|---:|---:|---|---:|---:|---|---|---:|
| `ff_bg00` | 1.59 | 2.80 | **$13.8 \pm 0.3$** | $1.56 \to 2.76$ | `0.025` vs `0.210` | **$13.6 \pm 0.2$** | `13.7–14.3` / `13.5–13.7` | `16.48 → 2.18` ($E_b=13.5$) | 11.9 |
| `ff_bg02` | 1.57 | 3.22 | **$14.5 \pm 0.2$** | $1.62 \to 3.19$ | `0.036` vs `0.273` | **$13.6 \pm 0.3$** | `13.6–15.3` / `13.4–14.3` | `18.87 → 2.24` ($E_b=13.6$) | 13.4 |
| `ff_bg05` | 1.91 | 2.88 | $14.4 \pm 0.5^\dagger$ | $1.97 \to 2.89$ | `0.050` vs `0.168` | $12.7 \pm 0.4^\dagger$ | `12.1–15.3` / `12.0–13.4` | **`2.56 → 2.27`** (gradual) | 12.5 |
| `ff_bg10` | 2.18 | 2.91 | **$16.5 \pm 1.0$** | $2.22 \to 2.95$ | `0.030` vs `0.123` | **$14.7 \pm 0.8$** | `14.1–16.5` / `13.9–15.3` | `2.34 → 1.14` ($E_b=15.4$) | 12.5 |
| `ff_bg20` | 2.53 | 2.78 | no sharp break$^\ddagger$ | — | `0.048` vs `0.087` | no sharp break$^\ddagger$ | `7.5–26.0` / `7.3–26.0` | `10.81 → 1.62` ($E_c=19.7$) | 17.9 |
| `conv_bg02_ms0` | 1.56 | 3.20 | **$14.3 \pm 0.2$** | $1.61 \to 3.20$ | `0.036` vs `0.277` | **$13.5 \pm 0.1$** | `13.6–14.6` / `13.4–13.6` | `22.89 → 1.98` ($E_b=13.5$) | 12.8 |
| `conv_bg02_Lx38` | 2.14 | 3.09 | **$15.4 \pm 0.4$** | $2.15 \to 3.08$ | `0.033` vs `0.162` | **$14.8 \pm 0.4$** | `14.3–16.3` / `14.4–15.3` | `6.58 → 3.25` | — |
| `conv_bg02_beta08` | 2.11 | 3.39 | **$10.3 \pm 0.3$** | $2.15 \to 3.30$ | `0.048` vs `0.195` | **$9.5 \pm 0.3$** | `9.7–10.3` / `8.9–9.5` | `10.52 → 1.48` ($E_b=8.3$) | 10.1 |

- **$^\dagger$ `ff_bg05`:** Unlike `ff_bg00` and `ff_bg02` (where exact Poisson model selection overwhelmingly favors a sharp break, $\Delta\mathrm{BIC} = +615.7$ and $+660.2$, `conv_bg02_ms0` $+834.1$, `ff_bg10` $+45.1$, `conv_bg02_beta08` $+313.6$), `ff_bg05` yields only $\Delta\mathrm{BIC} = +7.9$ (`1PL+cut` $\chi^2_\nu = 2.56$ vs. `2.27` with a break, $E_c = 19.0\,T_{e0}$) and never passes the pure power-law $\alpha = 0.05$ KS threshold on $[E_{\rm lo}, 45]\,T_{e0}$, confirming a gradual rollover from $p \approx 1.9$ to $2.9$ rather than a sharp knee.
- **$^\ddagger$ `ff_bg20`:** The weak nonthermal excess emerges above the cold Maxwellian near $9\text{–}10\,T_{e0}$ (`BPL+cut` locates an upward-bending onset at $9.4\,T_{e0}$ with $E_c = 19.7\,T_{e0}$) and rolls off early without a sharp downward knee in the full-box spectrum below $25\,T_{e0}$.
- **Cross-method & mature-window consistency:** Both the smoothly broken power law (`SBPL`: $E_b = 14.1, 14.7, 16.7, 14.2, 15.5, 9.0\,T_{e0}$ for `ff_bg00`, `ff_bg02`, `ff_bg10`, `conv_bg02_ms0`, `conv_bg02_Lx38`, `conv_bg02_beta08`) and the non-parametric Clauset–Shalizi–Newman KS test (first passing $D_{\rm KS} \le 1.36/\sqrt{N}$ at $E_{\rm lo} = 15.0, 16.0, 12.2, 15.0, 14.0, 9.9\,T_{e0}$ with $\hat{p} = 2.76\text{–}3.19$) agree closely with the piecewise BPL breaks. Applying the identical suite to the exhaust-layer spectra ($|z - z_c| \le 2.5\,d_i$, free of the unreconnected cold upstream background) makes the knee even sharper at $b_g \le 0.2$ ($\Delta\mathrm{BIC} = +1336.2$ at $E_b = 11.9 \pm 0.3\,T_{e0}$ for `ff_bg00`, $+1020.7$ at $13.4 \pm 0.3\,T_{e0}$ for `ff_bg02`, KS passing at $14.0$ and $16.0\,T_{e0}$; `ff_bg05` still fails the pure-PL KS test). Moreover, checking $E_b(t)$ across the mature window $t\Omega_{ci} = 28.0, 31.5, 35.0$ confirms the break is already established when mature tracers cross ($t_{\rm med} \approx 29.2\text{–}30.8$): $12.9 \to 13.7 \to 13.8\,T_{e0}$ (`ff_bg00`) and $13.2 \to 14.5 \to 14.5\,T_{e0}$ (`ff_bg02`).
- **Plausible injection range:** Combining the literature scaling ($0.2\,m_i v_A^2 = 10\,T_{e0}$), the exhaust-layer breaks ($11.9\text{–}13.4\,T_{e0}$), the full-box BPL/SBPL/KS bounds ($13.6\text{–}16.7\,T_{e0}$), and the upper threshold ($20\,T_{e0}$) where $p \approx 3$ is unambiguously established gives a plausible tail-onset range of **$\varepsilon_{\rm inj} \in [10, 20]\,T_{e0}$** at $\beta_e = 0.04$ (and $[5, 10]\,T_{e0}$ at $\beta_e = 0.08$).

---

## 4. Master Simulation Results Across Thresholds (`data/threshold_scan.csv`, `data/master_summary.csv`)

### 4.1 Guide-Field Sweep as a Function of Threshold ($L_x \times L_z = 25.6 \times 12.8\,d_i$, $\delta = 0.5\,d_i$, $\beta_e = 0.04$, mature $t\Omega_{ci} \ge 25$)

Mature ($t\Omega_{ci} \ge 25$) plasma-frame non-ideal share $f_{\rm ni} = \langle W_{\rm ni}\rangle/\langle W_{\rm tot}\rangle$ (with solo probability $P(W_{\rm ni}/W_{\rm tot} \ge 0.9)$ in parentheses; $f_{\rm id} = 1 - f_{\rm ni}$ identically). Standard errors on $f_{\rm ni}$ are $0.0073\text{–}0.0144$ across $[10, 20]\,T_{e0}$ (exact SEs and all 14 thresholds in `data/threshold_scan.csv`).

| Run ($b_g$) | $6\,T_{e0}$ | $10\,T_{e0}$ | $12\,T_{e0}$ | **$E_b$ (OLS / WLS)** | **$14\,T_{e0}$** | $15\,T_{e0}$ | $16\,T_{e0}$ | $18\,T_{e0}$ | $20\,T_{e0}$ | $25\,T_{e0}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `ff_bg00` (0.0) | 0.190 (19.5%) | 0.251 (8.2%) | 0.308 (7.3%) | **0.356 / 0.351** (6.7%) | **0.361** (6.7%) | 0.380 (6.2%) | 0.397 (6.6%) | 0.422 (6.2%) | 0.444 (5.6%) | 0.509 (5.3%) |
| `ff_bg02` (0.2) | 0.098 (17.9%) | 0.269 (9.3%) | 0.345 (8.8%) | **0.411 / 0.388** (7.8%) | **0.398** (7.8%) | 0.423 (7.9%) | 0.439 (7.9%) | 0.471 (7.3%) | 0.495 (6.8%) | 0.513 (4.7%) |
| `ff_bg05` (0.5) | 0.136 (23.1%) | 0.339 (16.4%) | 0.421 (15.6%) | *0.490 / 0.441*$^\dagger$ (15.5%) | **0.480** (15.2%) | **0.505** (15.9%) | 0.536 (16.6%) | 0.583 (18.4%) | 0.617 (19.5%) | 0.663 (20.2%) |
| `ff_bg10` (1.0) | 0.484 (36.2%) | 0.630 (33.7%) | 0.644 (32.4%) | **0.656 / 0.657** (31.6%) | **0.657** (32.4%) | 0.657 (31.4%) | 0.657 (32.0%) | 0.655 (30.5%) | 0.669 (30.1%) | 0.694 (30.2%) |
| `ff_bg20` (2.0) | 0.794 (52.1%) | 0.863 (52.0%) | 0.886 (52.9%) | *(gradual)* | **0.883** (52.5%) | 0.886 (52.3%) | 0.888 (53.4%) | 0.891 (52.8%) | 0.901 (54.3%) | 0.900 (57.1%) |

*(Over **all crossing times** $t\Omega_{ci} \in [0, 35]$, including early X-line onset, $f_{\rm ni}$ is higher by $\sim 0.04\text{–}0.12$: at $10\,T_{e0}$, $[0.365, 0.370, 0.420, 0.664, 0.886]$; at $14\,T_{e0}$, $[0.475, 0.498, 0.560, 0.705, 0.898]$; at $20\,T_{e0}$, $[0.568, 0.601, 0.675, 0.742, 0.911]$ — reflecting the strong onset contribution shown in Fig. 3a. Per-electron **medians** `med_f_ni` in `data/threshold_scan.csv` follow the same three-regime separation across $[10, 20]\,T_{e0}$: strictly $<0.50$ at $b_g=0.0$ [$0.390\text{–}0.453$] and through $18\,T_{e0}$ at $b_g=0.2$ [$0.366\text{–}0.490$, $0.503$ at $20\,T_{e0}$], crossing $0.50$ at $b_g=0.5$ [$0.426 \to 0.543$ at $14\,T_{e0} \to 0.659$], and remaining high at $b_g=1.0$ [$0.749\text{–}0.766$] and $b_g=2.0$ [$0.917\text{–}0.922$].)*

### 4.2 Full Decomposition at $14\,T_{e0}$ (Near Fitted Break $E_b$) & $10\,T_{e0}$ Reference (`data/threshold_scan.csv`)

Values of $f_{\rm ni,e}$ and $f_{\rm Hall}$ below are **raw**; see Table 4.3b for the explicit self-velocity gyrorotation bias control.

| Run | $b_g$ | $E_R^{\rm pk}$ | $\psi_f$ | $\max\frac{|\Delta E|}{E_0}$ | $f_E(\ge 14T_e)$ | Thr | $N_{\rm up}$ ($t\ge 25$) | $f_{\rm ni}$ | $f_{\rm id}$ | $f_{\rm ni,e}$ | $f_{\rm Hall}$ | $f_\parallel$ | $f_\perp$ | $f_{\rm ni,\perp}$ | $P(f_{\rm ni}\ge .9)$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `ff_bg00` | 0.0 | 0.0472 | 1.194 | 0.087% | **35.4%** | $14\,T_e$ | 2811 | **0.361** | **0.639** | 1.046 | -0.685 | 0.451 | 0.549 | -0.090 | **6.7%** |
| `ff_bg02` | 0.2 | 0.0559 | 1.297 | 0.101% | **30.2%** | $14\,T_e$ | 2901 | **0.398** | **0.602** | 1.041 | -0.642 | 0.571 | 0.429 | -0.173 | **7.8%** |
| `ff_bg05` | 0.5 | 0.0518 | 1.139 | 0.097% | **25.7%** | $14\,T_e$ | 1889 | **0.480** | **0.520** | 1.153 | -0.674 | 0.761 | 0.239 | -0.281 | **15.2%** |
| `ff_bg10` | 1.0 | 0.0404 | 1.040 | 0.072% | **23.4%** | $14\,T_e$ | 1323 | **0.657** | **0.343** | 1.223 | -0.566 | 0.882 | 0.118 | -0.225 | **32.4%** |
| `ff_bg20` | 2.0 | 0.0289 | 0.746 | 0.014% | **18.8%** | $14\,T_e$ | 774 | **0.883** | **0.117** | 1.429 | -0.546 | 0.921 | 0.079 | -0.038 | **52.5%** |
| `ff_bg00` | 0.0 | — | — | — | 47.7% ($\ge 10$) | $10\,T_e$ | 4257 | 0.251 | 0.749 | 1.225 | -0.973 | 0.452 | 0.548 | -0.201 | 8.2% |
| `ff_bg02` | 0.2 | — | — | — | 43.4% ($\ge 10$) | $10\,T_e$ | 5052 | 0.269 | 0.731 | 1.188 | -0.920 | 0.561 | 0.439 | -0.292 | 9.3% |
| `ff_bg05` | 0.5 | — | — | — | 36.4% ($\ge 10$) | $10\,T_e$ | 3626 | 0.339 | 0.661 | 1.304 | -0.965 | 0.726 | 0.274 | -0.388 | 16.4% |
| `ff_bg10` | 1.0 | — | — | — | 32.5% ($\ge 10$) | $10\,T_e$ | 2510 | 0.630 | 0.370 | 1.329 | -0.699 | 0.858 | 0.142 | -0.228 | 33.7% |
| `ff_bg20` | 2.0 | — | — | — | 25.8% ($\ge 10$) | $10\,T_e$ | 1251 | 0.863 | 0.137 | 1.577 | -0.715 | 0.901 | 0.099 | -0.038 | 52.0% |

**Why $f_{\rm ni}$ rises with threshold while $f_\parallel$ is flat (Fig. 2d):** Inspecting absolute mean work $\langle W \rangle$ (in $T_{e0}$, stored in `data/threshold_scan.csv`) reveals that opposing Hall work saturates near a constant absolute energy across $\varepsilon_{\rm thr} \in [10, 25]\,T_{e0}$:
- `ff_bg00`: $\langle W_{\rm Hall}\rangle \in [-8.93, -9.35]\,T_{e0}$, $\langle W_{\rm ni,\perp}\rangle$ recovers from $-1.96\,T_{e0}$ ($8\,T_{e0}$) to $-0.44\,T_{e0}$ ($20\,T_{e0}$), while $f_\parallel \in [0.441, 0.467]$.
- `ff_bg02`: $\langle W_{\rm Hall}\rangle \in [-8.40, -8.96]\,T_{e0}$, $\langle W_{\rm ni,\perp}\rangle$ recovers from $-2.76\,T_{e0}$ ($8\,T_{e0}$) to $-1.76\,T_{e0}$ ($20\,T_{e0}$), while $f_\parallel \in [0.557, 0.587]$.
- `ff_bg05`: $\langle W_{\rm Hall}\rangle \in [-8.30, -8.89]\,T_{e0}$ and $\langle W_{\rm ni,\perp}\rangle = -3.65 \pm 0.12\,T_{e0}$ is **constant to $\pm 3\%$** from $10$ to $30\,T_{e0}$, while $f_\parallel \approx 0.73\text{–}0.80$. Hence $f_{\rm ni} = f_\parallel - 3.65\,T_{e0}/\Delta\varepsilon$ crosses $0.50$ right at $\Delta\varepsilon \approx 14\,T_{e0}$ ($\varepsilon_{\rm thr} \approx 14.8\,T_{e0}$).
- This also explains why $P(W_{\rm ni}/W_{\rm tot} \ge 0.9)$ **decreases** at $b_g \le 0.2$ even as the mean $f_{\rm ni}$ rises: in `data/hist_fni_mature.csv`, raising $\varepsilon_{\rm thr}$ from $10 \to 20\,T_{e0}$ collapses the Hall-opposed negative-$W_{\rm ni}$ tail ($P(W_{\rm ni} < 0): 19.0\% \to 7.4\%$ at $b_g = 0.0$, $22.5\% \to 4.5\%$ at $b_g = 0.2$) while narrowing the distribution ($\sigma: 0.41 \to 0.30$ and $0.42 \to 0.29$), concentrating high-energy electrons in the mixed regime ($\sim 40\text{–}50\%$ non-ideal, $\sim 50\text{–}60\%$ ideal motional) rather than solo non-ideal acceleration.

### 4.3 Convergence, Velocity-Smoothing, Box-Size, $\beta_e$ & Early-Gate Checks ($b_g = 0.2$)

| Run | Change vs `ff_bg02` | Thr ($T_{e0}$) | $E_R^{\rm pk}$ | $\psi_f$ | $\max\frac{|\Delta E|}{E_0}$ | $N_{\rm up}$ ($t\ge 25$) | $f_{\rm ni}$ | $f_{\rm id}$ | $f_{\rm ni,e}$ | $f_{\rm Hall}$ | $f_\parallel$ | $f_\perp$ | $P(f_{\rm ni}\ge .9)$ |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `ff_bg02` | baseline (`ms=2, β=.04, L=25.6`) | 10 | 0.0559 | 1.297 | 0.101% | 5052 | **0.269** | **0.731** | 1.188 | -0.920 | 0.561 | 0.439 | 9.3% |
| `ff_bg02` | baseline at break $E_b \approx 14$ | 14 | 0.0559 | 1.297 | 0.101% | 2901 | **0.398** | **0.602** | 1.041 | -0.642 | 0.571 | 0.429 | 7.8% |
| `conv_bg02_ms0` | **`mom_smooth = 0`** (no vel. smooth) | 10 | 0.0559 | 1.285 | 0.101% | 5179 | **0.280** | **0.720** | 1.517 | -1.238 | 0.558 | 0.442 | 11.4% |
| `conv_bg02_ms0` | **`mom_smooth = 0`** at break $E_b \approx 14$ | 14 | 0.0559 | 1.285 | 0.101% | 2931 | **0.403** | **0.597** | 1.285 | -0.882 | 0.562 | 0.438 | 8.9% |
| `conv_bg02_Lx38` | **$1.5\times$ box** (`38.4×19.2`, `ppc=16`) | 10 | 0.0623 | 1.285 | 0.128% | 3229 | **0.268** | **0.732** | 1.107 | -0.839 | 0.531 | 0.469 | 7.5% |
| `conv_bg02_beta08` | **$\beta_e = 0.08$** ($0.2\,m_i v_A^2$) | 5 | 0.0484 | 1.149 | 0.036% | 5766 | **0.511** | **0.489** | 1.398 | -0.887 | 0.528 | 0.472 | 33.3% |
| `conv_bg02_beta08` | **$\beta_e = 0.08$** at break $E_b \approx 10$ | 10 | 0.0484 | 1.149 | 0.036% | 1768 | **0.601** | **0.399** | 1.030 | -0.429 | 0.536 | 0.464 | 17.1% |
| `gate_bg02` | **$\delta=1\,d_i$, $L_x=32$** (early phase) | 10 | 0.0216 | 0.447 | 0.098% | 21 | **0.996** | **0.004** | 1.258 | -0.262 | 0.732 | 0.268 | 95.2% |

Key convergence conclusions:
- Plasma-frame $f_{\rm ni}$ and $f_{\rm id}$ are invariant to velocity smoothing across the full threshold scan: turning off smoothing (`mom_smooth: 2 → 0`) shifts raw $f_{\rm ni}$ by only $0.005$ at $14\,T_{e0}$ (`0.398 → 0.403`; thermal-bias-corrected `0.400 → 0.399`), $0.005$ at $16\,T_{e0}$ (`0.439 → 0.444`; corrected `0.441 → 0.441`), $0.008$ at $20\,T_{e0}$ (`0.495 → 0.503`), and $0.011$ at $10\,T_{e0}$ (`0.269 → 0.280`; corrected `0.270 → 0.274`). Across the $1.5\times$ larger domain (`38.4×19.2 d_i`), $f_{\rm ni}$ agrees within $0.001$ at $10\,T_{e0}$ (`0.269 → 0.268`, with $P(f_{\rm ni}\ge 0.9)$ dropping to `7.5%`, and `0.519` at `20 Te` in `Lx38` vs `0.495` in `ff_bg02`; its fitted break is `15.4 Te`, matching `ff_bg02`'s `14.5 Te`).
- At $\beta_e = 0.08$, $f_{\rm ni}$ stays above $0.51$ across the entire $[5, 20]\,T_{e0}$ range (`0.511` at $5\,T_{e0}$, `0.564` at $8\,T_{e0}$, `0.601` at $10\,T_{e0}$, `0.634` at $12\,T_{e0}$, `0.605` at $20\,T_{e0}$), confirming that the $\beta_e$ shift holds both at matched $0.2\,m_i v_A^2$ and break-to-break ($E_b = 14.5 \to 10.3\,T_{e0}$).

### 4.3b Unaccelerated Far-Upstream Thermal Control & Lower-Bound Bias Correction (`data/thermal_bias_control.csv`)

Because nodal `g.uex, g.uey, g.uez` used at step $n$ come from step $n-1$ ($\mathbf{v}_p^{n-1/2}$) while $\mathbf{v}_{\rm eff} = \frac{1}{2}(\mathbf{v}_p^{n-1/2}+\mathbf{v}_p^{n+1/2})$, each electron's self-weight $w_{\rm self}/\mathrm{ppc}$ adds a positive one-step gyrorotation self-term $\Delta W_{\rm ni,e}^{\rm self} \approx +\frac{1}{2}(w_{\rm self}/\mathrm{ppc})(q^2/m)|\mathbf{v}_\perp\times\mathbf{B}|^2\Delta t^2 > 0$ and $\Delta W_{\rm Hall}^{\rm self} \approx -\Delta W_{\rm ni,e}^{\rm self}$, while in plasma-frame $W_{\rm id}/W_{\rm ni}$ it is suppressed by $m_e/(m_i+m_e) = 1/26$. Measuring the drift on unaccelerated far-upstream thermal tracers ($|z_0| > 2.5\,d_i$, $\varepsilon_{\max} < 2.5\,T_{e0}$) and subtracting $(t_{\rm med}/t_{\rm end})\,\overline{W}_{\rm th}/\overline{\Delta\varepsilon}$ provides a **lower-bound** bias correction (evaluated here at $14\,T_{e0}$ for the $\beta_e=0.04$ sweep and $10\,T_{e0}$ for $\beta_e=0.08$; $10, 16, 20\,T_{e0}$ rows are also in `data/thermal_bias_control.csv`):

| Run | $n_{\rm th}$ | Thermal drift `W_ni` / `W_nie` / `W_Hall` ($T_{e0}$) | Thr | $t_{\rm med}$ | Raw $\to$ Corr. `f_ni` | Raw $\to$ Corr. `f_nie` | Raw $\to$ Corr. `f_Hall` |
|---|---:|---|---:|---:|---|---|---|
| `ff_bg00` ($B^2=1.00$) | 2191 | `+0.036` / `+1.054` / `-1.018` | $14\,T_e$ | 29.57 | `0.361 → 0.359` | `1.046 → 0.978` | `-0.685 → -0.619` |
| `ff_bg02` ($B^2=1.04$) | 2203 | `-0.018` / `+1.116` / `-1.134` | $14\,T_e$ | 30.30 | `0.398 → 0.400` | `1.041 → 0.967` | `-0.642 → -0.568` |
| `ff_bg05` ($B^2=1.25$) | 2419 | `+0.040` / `+1.270` / `-1.230` | $14\,T_e$ | 30.60 | `0.480 → 0.477` | `1.153 → 1.069` | `-0.674 → -0.592` |
| `ff_bg10` ($B^2=2.00$) | 2630 | `+0.047` / `+1.855` / `-1.809` | $14\,T_e$ | 30.05 | `0.657 → 0.654` | `1.223 → 1.102` | `-0.566 → -0.448` |
| **`ff_bg20` ($B^2=5.00$)** | 2851 | `+0.149` / **`+4.892`** / **`-4.743`** | $14\,T_e$ | 30.88 | `0.883 → 0.873` | `1.429 → 1.100` | **`-0.546 → -0.228`** |
| `conv_bg02_ms0` (`ms=0`) | 2139 | `+0.063` / **`+2.845`** / **`-2.782`** | $14\,T_e$ | 30.35 | `0.403 → 0.399` | `1.285 → 1.098` | `-0.882 → -0.699` |
| `conv_bg02_beta08` | 2091 | `+0.093` / `+0.973` / `-0.879` | $10\,T_e$ | 29.76 | `0.601 → 0.593` | `1.030 → 0.940` | `-0.429 → -0.347` |

Headline plasma-frame $f_{\rm ni}$ shifts by $\le 0.010$ at $14\,T_{e0}$ ($\le 0.003$ for $b_g \le 1.0$; $\le 0.014$ at $10\,T_{e0}$ and $0.019$ at $5\,T_{e0}$ for $\beta_e = 0.08$); weak-$b_g$ Hall opposition ($-0.57$ to $-0.62$ at $14\,T_{e0}$; $-0.81$ to $-0.88$ at $10\,T_{e0}$) remains genuine, reconciling $W_\perp/W_{\rm tot} \approx 0.43\text{–}0.55$ with $W_{\rm id}/W_{\rm tot} \approx 0.60\text{–}0.75$ via $W_\perp = W_{\rm id} + W_{\rm Hall} + W_{\rm ni,e,\perp}$, whereas at $b_g = 2.0$ raw $f_{\rm Hall}$ is largely self-bias (`-0.546 → -0.228` at $14\,T_{e0}$, `-0.715 → -0.262` at $10\,T_{e0}$).

---

## 5. Analytical Guide-Field Scaling Across Thresholds (`data/fits_summary.json`)

From Dahlin, Drake & Swisdak (2016, `arXiv:1607.03857` Eqs. 1 & 5), curvature-drift Fermi acceleration scales as $(1 + b_g^2)^{-1}$. Fitting $f_{\rm id} = A / (1 + b_g^2)$ (1 free parameter) and $f_\perp = A_\perp / (1 + c_\perp b_g \sqrt{1 + b_g^2})$ across all five guide fields ($t\Omega_{ci} \ge 25$):

| Threshold $\varepsilon_{\rm thr}$ | 1-param $f_{\rm id} = A/(1+b_g^2)$ | Parity $b_g^* = \sqrt{2A-1}$ | 90% $b_g^{(90)} = \sqrt{10A-1}$ | 2-param $A/(1+cb_g^2)$ | $f_\perp = A_\perp/(1+c_\perp b_g\sqrt{1+b_g^2})$ |
|---:|---|---:|---:|---|---|
| $10\,T_{e0}$ | $A = 0.768$, $\mathrm{RMSE} = 0.0249$ | $0.73 \pm 0.01$ | $2.59$ | $A = 0.767, c = 0.986$, $\mathrm{RMSE} = 0.0249$ | $A_\perp = 0.556, c_\perp = 1.674$, $\mathrm{RMSE} = 0.0226$ |
| $12\,T_{e0}$ | $A = 0.696$, $\mathrm{RMSE} = 0.0169$ | $0.63 \pm 0.01$ | $2.44$ | $A = 0.694, c = 0.978$, $\mathrm{RMSE} = 0.0168$ | $A_\perp = 0.569, c_\perp = 1.962$, $\mathrm{RMSE} = 0.0233$ |
| **$14\,T_{e0}$ (near $E_b$)** | **$A = 0.641$, $\mathrm{RMSE} = 0.0135$** | **$0.53 \pm 0.01$** | **$2.33$** | $A = 0.634, c = 0.914$, $\mathrm{RMSE} = 0.0113$ | $A_\perp = 0.561, c_\perp = 2.083$, $\mathrm{RMSE} = 0.0243$ |
| $15\,T_{e0}$ | $A = 0.619$, $\mathrm{RMSE} = 0.0178$ | $0.49 \pm 0.01$ | $2.28$ | $A = 0.610, c = 0.879$, $\mathrm{RMSE} = 0.0146$ | $A_\perp = 0.560, c_\perp = 2.158$, $\mathrm{RMSE} = 0.0245$ |
| $16\,T_{e0}$ | $A = 0.598$, $\mathrm{RMSE} = 0.0222$ | $0.44 \pm 0.01$ | $2.23$ | $A = 0.588, c = 0.860$, $\mathrm{RMSE} = 0.0191$ | $A_\perp = 0.559, c_\perp = 2.239$, $\mathrm{RMSE} = 0.0268$ |
| $20\,T_{e0}$ | $A = 0.537$, $\mathrm{RMSE} = 0.0364$ | $0.27 \pm 0.02$ | $2.09$ | $A = 0.528, c = 0.849$, $\mathrm{RMSE} = 0.0349$ | $A_\perp = 0.548, c_\perp = 2.514$, $\mathrm{RMSE} = 0.0305$ |

Near the fitted spectral break ($14\,T_{e0}$), the single-parameter $(1+b_g^2)^{-1}$ law achieves its tightest agreement ($\mathrm{RMSE} = 0.0135$; all-time $A = 0.535$, $\mathrm{RMSE} = 0.0152$), and its implied 50/50 parity guide field $b_g^*(\varepsilon_{\rm thr}) = \sqrt{2A(\varepsilon_{\rm thr})-1}$ shifts smoothly from $0.73$ ($10\,T_{e0}$) through $0.53\text{–}0.49$ ($14\text{–}15\,T_{e0}$) to $0.27$ ($20\,T_{e0}$), quantitatively capturing why $b_g \le 0.2$ stays ideal-dominated across $[10, 20]\,T_{e0}$ while $b_g = 0.5$ crosses parity right near $15\,T_{e0}$.

---

## 6. Figures

All four figures are generated directly from `data/` via `python3 code/make_figures_inj.py`:
- `fig1_work_vs_bg.png` — Mature $W_{\rm ni}, W_{\rm id}$ across $b_g = 0\text{–}2$ showing the full $[10, 20]\,T_{e0}$ range band, $14\,T_{e0}$ points, Dahlin+16 fit $0.641/(1+b_g^2)$, and raw $W_{\rm ni,e}, W_{\rm Hall}$ (left); $W_\parallel, W_\perp$, solo fraction $P(W_{\rm ni}/W_{\rm tot} \ge 0.9)$ across $[10, 20]\,T_{e0}$, and tail energy fractions $f_E(\ge 14, 10\,T_{e0})$ (right).
- `fig2_spectra_and_thresh.png` — (a) Final electron spectra with fitted broken power-law breaks $E_b$; (b) local 5-bin spectral slope $p_{\rm loc}(\varepsilon)$ showing the heated shoulder ($p \approx 1.5\text{–}1.7$) transitioning to the steep tail ($p \approx 3$); (c) mature $W_{\rm ni}/W_{\rm tot}$ vs. threshold $\varepsilon_{\rm thr} \in [3, 25]\,T_{e0}$ for all five guide fields with stars at $E_b$; (d) mechanism showing $W_\parallel/W_{\rm tot}$ flat while $W_{\rm ni,\perp}/W_{\rm tot} \to 0$ at $b_g = 0.2$ and $0.5$.
- `fig3_time_and_hist.png` — Onset-to-mature reversal in `ff_bg02` at $14\,T_{e0}$ and $10\,T_{e0}$ (left); per-electron $W_{\rm ni}/W_{\rm tot}$ densities at $14\,T_{e0}$ across $b_g$ (middle); 2D $E_{{\rm id},y} = (-\mathbf{u}\times\mathbf{B})_y$ and field-line contours at $t\Omega_{ci} = 35$ (right).
- `fig4_convergence_and_gate.png` — Convergence & sensitivity bars at $b_g = 0.2$ comparing both $0.2\,m_i v_A^2$ and fitted break $E_b$ (left); reconnected flux $\psi(t)$ and total energy conservation (right).

---

## 7. Scope, Limitations & Weakest Step

- **Why `partial`:** All production runs are 2D3V (no 3D oblique flux-rope kink or field-line chaos as in Zhang et al. 2024), use reduced mass ratio $m_i/m_e = 25$ (vs. 1836, so $d_i/d_e = 5$ vs. 43), $\omega_{pe}/\Omega_{ce} = 1$, periodic $x$ boundaries ($L_x \le 38.4\,d_i$), and `ppc = 16–20` with 2-pass current smoothing (`smooth=2`). Because the nonthermal tail spans only about a factor of $3$ in energy ($\sim 14\text{–}45\,T_{e0}$) before the finite-box/finite-time cutoff, a sharp break is clearly resolved at $b_g = 0, 0.2, 1.0$ (and $\beta_e = 0.08$), whereas $b_g = 0.5$ and $2.0$ exhibit more gradual rollovers.
- **Weakest steps:** (1) At $b_g = 0.5$, the combination of a gradual spectral rollover and threshold-dependent Hall-layer fraction causes $f_{\rm ni}$ to cross $0.50$ near $15\,T_{e0}$, leaving the majority contributor at $b_g = 0.5$ sensitive to the exact injection definition in this domain size. (2) The $O(w_{\rm self}/\mathrm{ppc}\cdot |\mathbf{v}_\perp\times\mathbf{B}|^2 \Delta t^2)$ electron self-velocity gyrorotation bias in $W_{\rm ni,e}$ and $W_{\rm Hall}$ (Table 4.3b; thermal-control subtraction is only a lower bound for accelerated electrons with larger $\varepsilon_\perp$, though plasma-frame $f_{\rm ni}/f_{\rm id}$ shift by $\le 0.014$ across the $\beta_e = 0.04$ sweep and $\le 0.019$ at $5\,T_{e0}$ for $\beta_e = 0.08$). (3) At $\beta_e = 0.04, \Delta x = 0.5\,d_e$, $\Delta x/\lambda_{De} = 3.54$ relies on 2-pass current smoothing (`dE/E0 <= 0.13%`), `ff_bg20` reaches $\psi_f = 0.746$ vs. $1.04\text{–}1.30$ for $b_g \le 1.0$, and `u` has an $O(\Delta t)$ leapfrog lag (previously verified $\le 0.015$ on $f_{\rm ni}/f_{\rm id}$ at half CFL).

---

## 8. Reproduction Commands

```bash
# 1. Reproduce all spectral fits and all 4 figures directly from data/ (~1 min)
python3 code/spectral_fits.py --data-dir data --n-boot 500
python3 code/make_figures_inj.py --data-dir data --out-dir .

# 2. Compile and rerun any PIC simulation deterministically (OMP_NUM_THREADS=1)
g++ -O3 -std=c++17 -fopenmp -march=native -o pic2d_inj code/pic2d_inj.cpp -lm
# Exact Esirkepov charge & closure check (divE=4.50e-15, divB=9.17e-15, closure=6.11e-14 Te)
OMP_NUM_THREADS=1 ./pic2d_inj --eq ff --bg 0.2 --beta_e 0.04 --mi 25 --wpe_wce 1.0 --Lx_di 8 --Lz_di 4 \
  --delta_di 1.0 --dx 0.5 --ppc 25 --psi0 0.10 --smooth 0 --t_end 2.0 --diag_every 50 --n_tracers 4000 --outdir test_s0

# Example production run (b_g = 0.2; repeat for bg in 0.0 0.2 0.5 1.0 2.0 and beta_e=0.08)
OMP_NUM_THREADS=1 ./pic2d_inj --eq ff --bg 0.2 --beta_e 0.04 --ti_te 1.0 --mi 25 --wpe_wce 1.0 \
  --Lx_di 25.6 --Lz_di 12.8 --delta_di 0.5 --dx 0.5 --ppc 20 --psi0 0.12 --t_end 35 \
  --snap_dt 3.5 --diag_every 100 --mom_smooth 2 --mom_every 1 --n_tracers 80000 --outdir runs/ff_bg02
python3 code/analyze_inj.py --t_min 25.0 runs/ff_bg02
python3 code/analyze_inj.py --build-data --runs-dir runs --data-dir data --orig-dir data
```
