# PC-002468: Surviving Small-Scale Structure, Cusp Survival, and Burst Cutoff on Backreacting Cosmic-String Loops

## 1. Summary of Findings

Using an exact, independently validated piecewise-linear Nambu–Goto gravitational backreaction solver (`brxn_opt.c` + `loop_analysis.py`, implementing the closed-form $uvcd$ diamond formulas of Wachter & Olum, arXiv:1609.01685, and Blanco-Pillado, Olum & Wachter, arXiv:1903.06079, with one algebraic typo in Eq. (A10) of 1903.06079 explicitly corrected and verified against direct Christoffel evaluation), we carry out a controlled scaling study of gravitational radiation reaction on cosmic-string loops with systematically varied physical kink counts $N_k \in [0, 512]$ per mover (up to $1{,}024$ physical kinks), plus an analytic and numerical audit of the cusp burst cutoff claimed in Gerblich, Battye & Shellard (arXiv:2608.31163).

**Main verified findings (all within the explicit parameter scope studied):**

1. **Small-scale kink/wiggle damping exponent and excess radiation (`exp2`, $N_k = 8$ to $512$ per mover):**
   - For sharp alternating kinks of fixed angle amplitude ($a_w = 0.15$, $\theta_k \approx 17.1^\circ$) superposed on the canonical Kibble–Turok loop $\mathrm{KT}(\alpha=0.1, \phi=\pi/2)$ (Family Ia, $k_w = N_k/2 = 4\ldots 256$):
     - Initial excess power grows nearly linearly with kink count: $\Gamma_{\rm ex} \equiv \Gamma - 68.016 = 0.352\,k_w^{1.100 \pm 0.025}$ on $k_w \in [16, 256]$, reaching $\Gamma = 220.63$ ($\Gamma_{\rm ex} = 152.62$) at $N_k = 512$ ($1{,}024$ total kinks).
     - The instantaneous amplitude damping rate $\gamma_s \equiv -d\ln a_w / ds$ (with $ds = (2/L) G\mu\,dt$) grows as $\gamma_s = 3.263\,k_w^{0.658 \pm 0.019}$ on $k_w \in [16, 256]$ (local log-log slopes $0.774, 0.660, 0.594, 0.636$ across successive doublings from $k_w=16$ to $256$).
     - The damping rate per evaporation fraction $\gamma_\chi \equiv \gamma_s / (\Gamma/2)$ *saturates* at $\gamma_\chi \approx 1.11$ for $k_w = 64, 128, 256$ ($1.018, 1.116, 1.112$) because $\Gamma_{\rm ex}$ grows linearly alongside $\gamma_s$.
   - When total angle-squared budget $\sum \theta^2$ is held fixed ($a_w = 1.2/\sqrt{N_k}$, Family Ib, $N_k = 16\ldots 256$):
     - $\Gamma_{\rm ex}$ **saturates** cleanly at $\Gamma_{\rm ex} \approx 17.0 \pm 0.2$ ($12.10, 15.18, 17.04, 17.21, 16.87$), while $\gamma_s = 3.184\,k_w^{0.660 \pm 0.045}$ (local slopes $0.813, 0.642, 0.531$), so $\gamma_\chi$ **grows** monotonically ($0.214 \to 1.758$).
   - **Mechanism check (smooth sinusoids, Family Ic and linear $a_w=0.01$ single-mover control):** Even for strictly kink-free sinusoidal wiggles on $A'$ alone with $a_w = 0.01$ (verified independent of $a_w$ over $a_w \in [0.003, 0.03]$ and converged to $0.2\%$ in subdivision at $k_w=32$), $\gamma_s = 4.395\,k_w^{0.629 \pm 0.035}$ on $k_w \in [16, 64]$ (local slopes $0.689, 0.568$). Comparing $A$-only, $B$-only, and both-mover perturbations shows that $94\%$ of the damping rate comes from the small-scale mode interacting with the **smooth long-wavelength opposite mover** ($30.86$ vs $32.79$ at $N_k=64$). Spatial localization (`exp5`) proves damping is a **bulk** effect, strongest *away* from the cusps (`far` region covering $56.2\%$ of loop length has local rate $45.28$ at $k_w=32$ vs $22.37$ near the cusps). Thus the observed exponent $0.57\text{--}0.66$ is strictly steeper than the isolated-kink rounding exponent $1/3$ of arXiv:1808.08254 Eq. (93) over $k_w \in [8, 256]$, though the gently decreasing local slopes in linear sinusoids ($0.875 \to 0.689 \to 0.568$) are also consistent with a possible logarithmic crossover (e.g. $k_w^{1/3}\ln k_w$, for which $\gamma_s/(k_w^{1/3}\ln k_w) = 3.245, 3.543, 3.627, 3.556$ at $k_w = 8, 16, 32, 64$).
   - **Discretization caveat (`Id`):** For *sharp* square-wave kinks, subdividing each plateau into $s_{\rm sub} = 1, 2, 4, 8$ collinear segments increases the instantaneous $\gamma_s$ logarithmically/weakly (e.g. $N_k=16$: $9.64 \to 13.64 \to 16.62 \to 18.64$) due to the integrable $(u_k - u)^{-1/3}$ and subleading $\ln(1/du)$ kink divergences of arXiv:1808.08254, whereas $\Gamma$ converges rapidly ($70.04 \to 70.58 \to 70.43 \to 70.43$) and the *full-evolution* $\Gamma(\chi=0.7)$ agrees to $0.8\%$ across $s_{\rm sub}=1, 2, 4$ ($52.58, 52.48, 52.12$).

2. **Survival of small-scale structure, $\Gamma(\chi)$, and early evaporation $\Delta\chi_{\rm early}$ (`exp3`, 24 full evolutions to $\chi = 0.1\text{--}0.7$):**
   - **Cuspy KT + fixed-angle kinks (`Ia`, $N_k = 0, 16, 32, 64, 128, 256$):** Despite initial $\Gamma_0$ climbing from $67.73$ to $102.77$ ($N_k=128$) and $141.50$ ($N_k=256$), all loops with $N_k \le 128$ converge onto virtually the same $\Gamma(\chi)$ trajectory by $\chi = 0.5$ ($\Gamma(0.5) = 54.39, 56.29, 56.04, 55.29, 54.35$; $\Gamma(0.7) = 51.94, 52.58, 52.26, 52.03$ for $N_k \le 64$). At $N_k=256$ ($512$ physical kinks, evolved to $\chi=0.108$), $\Gamma$ drops from $141.50$ to $104.02$ ($51.0\%$ of $\Gamma_{\rm ex}$ erased by $\chi=0.10$), median kink angle drops $17.12^\circ \to 14.94^\circ$ (ratio $0.873$, matching $e^{-\gamma_\chi \cdot 0.10} = 0.894$ within $2.4\%$), $\sum\theta^2$ drops $45.72 \to 35.01$ (ratio $0.766 \approx 0.873^2$), and kink-split chord crossings fall $218 \to 184 \to 132$. The early-emission shift $\Delta\chi_{\rm early} \equiv \chi_{\rm end} - (\Gamma_{\rm end}/50)\zeta_{\rm end}$ grows slowly from $0.0700$ ($N_k=0$) to $0.0845, 0.0997, 0.1122$ ($N_k=16, 32, 64$; $0.1072$ at $\chi=0.5$ for $N_k=128$), lowering the radiation-era GWB factor $\frac{3}{2}\int_0^1 \sqrt{\zeta(\chi)}\,d\chi$ (arXiv:2411.16590 Eq. 32) from $0.9203$ to $0.8777$ ($\sim 1.4\%$ per doubling of $N_k$).
   - **Cuspless random-walk loops (`RW`, $N_k = 16, 32, 64, 128$, up to $256$ physical kinks):** Mimicking the network loops of arXiv:2411.10366, initial $\Gamma_0$ rises from $49.6\text{--}51.9$ ($N_k=16$) to $62.7\text{--}75.9$ ($N_k=32$), $82.2\text{--}89.7$ ($N_k=64$), and $125.13$ ($N_k=128$), yet by $\chi = 0.5$ all collapse to $\Gamma(0.5) = 47.85\text{--}52.19$ and by $\chi = 0.7$ to $\Gamma(0.7) = 45.69\text{--}49.25$ (matching arXiv:2411.10366's Table II value $47.51$). The small-scale bump peak in $n P_n$ shifts down and vanishes completely by $\chi = 0.3$ even at $N_k = 128$ (`peak_n`: $384 \to 384 \to 192 \to 3$ at $\chi = 0, 0.1, 0.2, 0.3$), while the large-scale $n=3$ peak rises by $\sim 20\%$ (e.g. `RW_Nk64_s1`: $9.12 \to 11.89$). $\Delta\chi_{\rm early}$ rises from $0.003\text{--}0.013$ ($N_k=16$) to $0.111\text{--}0.150$ ($N_k=64$) and $0.141$ ($N_k=128$ at $\chi=0.5$), yielding GWB factors $0.901\text{--}0.923$ at $N_k=64$ (consistent with arXiv:2411.16590's $\approx 0.87$).
   - **Cuspless `2bkt` + Polchinski–Rocha power-law kinks (`PR`, $dN/d\theta \propto \theta^{-2.25}$, $\theta \in [0.05, 0.60]$, $N_k = 0\ldots 128$):** Because the steep power law concentrates kinks at small angles, adding up to $256$ total kinks changes $\Gamma_0$ by only $+4.1\%$ ($46.60 \to 48.51$), $\Gamma(0.5)$ by $<1.2\%$ ($48.86\ldots 49.43$), and the GWB factor by $<1.1\%$ ($1.0290 \to 1.0184\text{--}1.0251$).
   - **Large-kink survival & isolated kink rounding (`BKT_graded_N64`, `BKT_graded_N128`, `BKT_k16/32/64`):** On the graded mesh (`BKT_graded_N128`, agreeing with `BKT_graded_N64` to $0.18\%$ in $\Gamma(0.7)$ and $0.09\%$ in GWB factor), the $\pi/2$ kink rounds strongly **one-sidedly** (at $\chi=0.1$: $45.3^\circ$ rotation in the first segment below the kink vs $10.2^\circ$ above; energy $\sigma_1/L$ drops $6\times$ from $3.0\times 10^{-4}$ to $5.0\times 10^{-5}$), confirming arXiv:1808.08254. The $20^\circ$-rotation rounding width grows from $w_{20^\circ}/L = 2\times 10^{-4}$ ($\chi=0.1$) to $3.3\times 10^{-3}$ ($\chi=0.2$), and $w_{30^\circ}/L = 4.0\times 10^{-3}$ ($\chi=0.3$), consistent in order of magnitude with $(H\chi/\Gamma)^3$ ($H\approx 20\text{--}30$), before shrinking as energy near the kink tip depletes. Adding $N_k=16\ldots 64$ small-scale kinks (`BKT_k16/32/64`) preserves $\Gamma(0.7) = 45.27\text{--}45.46$ (vs $45.03$ unperturbed) and accelerates early tip rounding modestly ($\mathrm{rot}_1(0.3)$ rises from $35.8^\circ$ to $41.8^\circ$ at $N_k=16$).

3. **Cusp survival, self-intersections, and direct burst power:**
   - **Initially cuspless loops (`RW`, `PR`, `BKT`):** Consistent with arXiv:2411.10366 Table II ($0.077\%$ at $\chi=0.7$), the upper-bound cusp power contribution remains tiny for well-resolved cuspless loops: $0.07\%\text{--}0.14\%$ of $\Gamma$ for `RW_Nk64` at $\chi=0.7$, $0.39\%$ for `RW_Nk128` at $\chi=0.5$, $0.88\%$ for `PR_Nk128` at $\chi=0.5$, and $1.05\%\text{--}1.66\%$ for `BKT_graded_N128` at $\chi=0.5\text{--}0.7$.
   - **Initially cuspy loops with small-scale kinks (`KT_base_N64` vs `Ia_Nk64`):** While uniform-$\alpha$ chord-crossing counts temporarily split each cusp into $10$ crossings ($N_k=64$, $\chi=0.0\text{--}0.1$), backreaction erases the $8$ spurious kink crossings by $\chi=0.5$, restoring $n_c = 2$ (also seen on `Ia_Nk128` at $\chi=0.5$). **Crucial diagnostic check (`exp5`):** Measuring the *actual* peak radiated power $\max_{\hat{\mathbf{n}}}(dP_n/d\Omega)$ on a $1024$-direction Fibonacci sphere shows that at $\chi=0.0$, $N_k=64$ kinks reduce the $n=256$ burst peak by $45\%$ ($0.0404 \to 0.0222$), whereas secular backreaction reduces the unperturbed `KT_base` $n=256$ burst by $5.6\times$ ($0.0404 \to 0.0072$) by $\chi=0.7$; at $\chi=0.7$, `Ia_Nk64` converges back to within $\pm 20\%$ of `KT_base` across all tested modes $n = 1\ldots 256$ ($n=1$: $4.794$ vs $4.803$; $n=128$: $0.0147$ vs $0.0149$; $n=256$: $0.0062$ vs $0.0072$). (By contrast, the uniform-$\alpha$ estimator $Q_{\max}$ spuriously drops from $3.74$ to $1.42$ due to finite chord curvature.)
   - **Self-intersections:** Transient self-intersections turn on sharply at large fixed-angle kink density (`Ia`: $0$ for $N_k \le 64$, $6$ at $N_k=128$, $20$ at $N_k=256$ at $\chi=0$; during evolution of `Ia_Nk64`, intersection counts drop from $3$ at early $\chi$ to $0$ at mid-life as backreaction smooths the kinks). On `RW_Nk64`, $6\text{--}11$ of $45\text{--}53$ sampled slices show $1\text{--}2$ minor intersections; note that our code does *not* excise looplets when an intersection occurs, so results for loops with nonzero `n_isect` represent the un-fragmented backreaction trajectory rather than post-fragmentation child loops.

4. **Sharp audit of the cusp burst cutoff in arXiv:2608.31163 (`exp4`, `check_2608_rigorous.py`):**
   - Gerblich, Battye & Shellard (arXiv:2608.31163) evolve smooth kink-free loops in temporal-transverse gauge for one period, find that **locally cusps remain null** ($g_{\mu\nu}\dot{X}^\mu\dot{X}^\nu = 0$), plot a coordinate-speed shift $\Delta = |\mathbf{v}| - 1 \approx -5.7\,G\mu$ (their Fig. 4, `max_speeds_tension_comparison.png`), and plug the trajectory into the **flat-space** retarded kernel (their Eq. 11, using flat $\sigma(x,y) = \frac{1}{2}\eta_{\mu\nu}(x-y)^2$ and flat $r_1$), obtaining an exponential cutoff $f_c \sim 0.1\,(c/L)(G\mu)^{-3/2}$ that they claim eliminates LVK cusp bursts and suppresses LISA bursts for $G\mu \gtrsim 10^{-8}$.
   - **Quantitative reproduction from pure metric potential shift (zero self-force):**
     - Evaluating the static/retarded linearized metric contraction $-\frac{1}{2} h_{\mu\nu} V^\mu V^\nu / (G\mu)$ at the KT1 ($\alpha=0.5, \phi=0$) cusp yields **$-5.7528 \pm 0.002$** (converged at $M=128, 256, 512$ and $x_{\rm off} = 0.005, 0.002, 0.001\,L$: $-5.8349, -5.7694, -5.7528$), including the slight time asymmetry ($-6.114$ at $t/T=-0.02$, $-5.680$ at $t/T=+0.01$), matching Fig. 4 of 2608.31163 quantitatively.
     - Placing the **unperturbed** KT1 loop into a strictly **flat** Minkowski spacetime with a trivial constant coordinate-time rescaling $\tilde{t} = (1 + 5.7528\,G\mu)\,t$ (so $|\tilde{\mathbf{v}}| = 1/(1+5.7528\,G\mu)$, zero curvature, zero self-force) and applying the flat-cone GW integral yields an exact Drew–Rybak (arXiv:2512.12258 Eq. 42) Airy cutoff (matching analytic Airy to $\max|\Delta\ln r| = 0.0030\text{--}0.0151$ across $4$ decades of power, converged in $M=350\text{k}, 500\text{k}, 650\text{k}$):
       $$n_c = 0.02954\,(G\mu)^{-1.49763} \quad\text{(analytic asymptotic Drew–Rybak: } 0.02656\,(G\mu)^{-3/2}\text{)},$$
       giving $f_c = n_c (2c/L) = 0.059\,(c/L)(G\mu)^{-3/2}$ and matching the power-ratio cutoffs of Fig. 3 of 2608.31163 (e.g. $r(10^5) = 5.42\times 10^{-2}$ at $G\mu=10^{-4}$ vs $\sim 3.8\times 10^{-2}$; $9.77\times 10^{-5}$ at $G\mu=2\times 10^{-4}$ vs $\sim 10^{-4}$).
   - **Covariant eikonal proof:** If a cusp genuinely satisfies $g_{\mu\nu}\dot{X}^\mu\dot{X}^\nu = 0$ at $X_c$ (as 2608.31163 itself reports), then since $g_{\mu\nu}\dot{X}^\mu\dot{X}^\nu \le 0$ everywhere on a timelike worldsheet, $X_c$ is a local maximum of $g_{\mu\nu}\dot{X}^\mu\dot{X}^\nu$, so its covariant derivatives vanish: $g_{\mu\nu}\dot{X}^\mu D_\pm \dot{X}^\nu = 0$. In geometric optics ($\omega L \gg 1$), an outgoing GW ray emitted along $k^\mu \propto \dot{X}^\mu$ propagates on a null geodesic of $g_{\mu\nu}$ (not $\eta_{\mu\nu}$), and the eikonal phase satisfies both $k_\mu \dot{X}^\mu = 0$ and $k_\mu D_\pm \dot{X}^\mu = 0$ at $X_c$. Thus the constant offset $1 - |\dot{\mathbf{X}}| = \frac{1}{2} h_{\mu\nu}\dot{X}^\mu\dot{X}^\nu \approx 5.75\,G\mu$ cannot by itself generate an $f_c \propto (G\mu)^{-3/2}$ cutoff in the observed waveform; it is a flat-lightcone coordinate mismatch. (Caveat: this does *not* exclude a true cutoff from finite string width, kink rounding, secular backreaction, or non-uniform ray lensing/caustics; it only proves the $(G\mu)^{-3/2}$ cutoff reported in 2608.31163 is already quantitatively produced by a trivial flat-cone metric-potential mismatch.)
   - **Normalization note on 2608.31163 Fig. 1:** For $\mathrm{KT1}(\alpha=0.5, \phi=0)$, both our backreaction solver ($\Gamma = 75.46, 76.24, 76.57$ at $N=64, 128, 256$) and our independent Fourier spectrum sum ($\sum_{n=1}^{60} P_n = 59.23$ plus high-$n$ cusp tail $\approx 17.3$) give $\Gamma \approx 76.6$; over one period $T = L/2 = \pi$ (for $L=2\pi$), $-\Delta E / (G\mu^2) = \pi\Gamma = 240.6$, matching the plotted endpoint $-239$ of Fig. 1 of 2608.31163 to $0.6\%$, indicating a missing factor of $T = \pi$ in converting $-\Delta E/(G\mu^2)$ to $\Gamma$.

---

## 2. Method and Correction of Formula Typo

Our solver evolves the exact piecewise-linear worldsheet $X^\mu(u,v) = \frac{1}{2}(A^\mu(v)+B^\mu(u))$ represented by unconstrained 3-vectors $\Delta\mathbf{a}_i = \sigma_i^A \mathbf{A}'_i$ and $\Delta\mathbf{b}_j = \sigma_j^B \mathbf{B}'_j$, with $d\Delta\mathbf{a}_i / ds = \sigma_i^A \Delta\mathbf{A}'_i / (G\mu)$ ($ds = (2/L)G\mu\,dt$). Each diamond contribution is evaluated analytically in the source diamond's pseudo-orthonormal $uvcd$ basis ($\eta_{uv} = Z/4$, $\eta_{cc} = \eta_{dd} = 1$, $Z = A'\cdot B' < 0$) using an exact $O(N^3)$ active-set intersection-line tracker (`brxn_opt.c`, compiled with `gcc -O3 -march=native -ffast-math`).

**Correction verified against direct Christoffel evaluation (`verify_formulas.py`):** In arXiv:1903.06079 Appendix A, Eq. (A5) writes $-4Z\eta_{\alpha\beta}$ where Eq. (6) of arXiv:1609.01685 has $-Z\eta_{\alpha\beta}$ (giving $\sigma_{uv}=0$, $\sigma_{cc}=\sigma_{dd}=-Z/2$, so $\partial_\gamma h_{cc} = \partial_\gamma h_{dd} = -4G\mu F_\gamma$), and Eq. (A10) has $-2\bar{A}'^\lambda$ instead of $-\bar{A}'^\lambda$ in the $c,d$ components. Using the exact contraction $\Delta\bar{N}^\lambda = -\frac{1}{2}\Gamma^\lambda_{\alpha\beta}\bar{A}'^\alpha\bar{B}'^\beta$ gives:
$$\Delta\bar{N}^u = -\frac{4G\mu}{Z}(\bar{A}'\star\bar{B}')F_v,\qquad \Delta\bar{N}^v = -\frac{4G\mu}{Z}(\bar{A}'\star\bar{B}')F_u,$$
$$\Delta\bar{N}^{c,d} = G\mu\left[\bar{A}'^{c,d}(F\cdot\bar{B}') + \bar{B}'^{c,d}(F\cdot\bar{A}') - F_{c,d}(\bar{A}'\star\bar{B}')\right],$$
matching Eq. (A15) of 1903.06079 and verified directly against brute-force Christoffel contraction.

Time integration uses an adaptive Bogacki–Shampine RK23 scheme with exact rest-frame and loop-closure projection proportional to segment length (per arXiv:2411.10366 Sec. III).

---

## 3. Validation and Convergence Tables

### 3.1 Cross-Checks & Analytic Garfinkle–Vachaspati Benchmark (`exp1_validation.json`)
- `libbrxn_opt.so` (`-ffast-math`) vs IEEE-754 `O(N^3)` (`libbrxn_fast.so`): $\max|\Delta A', \Delta B'| = 8.67\times 10^{-12}$ on $\mathrm{KT}(0.1, \pi/2)$ at $N=32$.
- `libbrxn_opt.so` vs brute-force `O(N^4)`: $\max|\Delta A', \Delta B'| = 8.87\times 10^{-12}$.
- **Garfinkle–Vachaspati analytic formula** (1903.06079 Eq. 14): $\Gamma_{\rm ana}(\theta) = \frac{32}{\sin^2\theta}\left[(1+\cos\theta)\ln\frac{2}{1+\cos\theta} + (1-\cos\theta)\ln\frac{2}{1-\cos\theta}\right]$:

| $\theta$ | $\Gamma_{\rm ana}$ | $N=32$ | $N=64$ | $N=128$ | $N=256$ (rel. err.) |
|---|---|---|---|---|---|
| $\pi/2$ | 44.3614 | 43.6761 (−1.545%) | 44.0168 (−0.777%) | 44.1886 (−0.390%) | 44.2749 (−0.195%) |
| $\pi/3$ | 47.9859 | 47.3041 (−1.421%) | 47.6422 (−0.716%) | 47.8134 (−0.360%) | 47.8995 (−0.180%) |
| $\pi/4$ | 53.3114 | 52.6364 (−1.266%) | 52.9694 (−0.642%) | 53.1393 (−0.323%) | 53.2251 (−0.162%) |
| $\pi/5$ | 58.3632 | 57.6971 (−1.141%) | 58.0235 (−0.582%) | 58.1916 (−0.294%) | 58.2770 (−0.148%) |

(Pure $O(1/N)$ convergence across all four angles. Also `GV pi/2` Fourier power check: $\sum_{n=1}^{60} P_n = 42.898$.)

### 3.2 Canonical Kibble–Turok, Kink/Cusp Divergences, Regularization & Step-Size Convergence
- **$\mathrm{KT}(0.1, \pi/2)$ (published $\Gamma \approx 68$):** $N=32$: $67.2448$; $N=64$: $67.7284$; $N=128$: $67.9306$; $N=256$: $68.0161$ (closure residual $\le 9.5\times 10^{-12}$). Fourier check: $\sum_{n=1}^{60} P_n = 57.499$ (plus $n>60$ cusp tail).
- **$\mathrm{KT1}(0.5, 0)$ (2608.31163 loop):** $N=64$: $75.4629$; $N=128$: $76.2430$; $N=256$: $76.5669$. Fourier check: $\sum_{n=1}^{60} P_n = 59.225$ at $N=256$.
- **Kink $(u_k - u)^{-1/3}$ divergence** (`BrokenKT`, $N=256$, approach from below): fitted log-log slope **$-0.3342$** vs analytic **$-0.3333$** ($0.27\%$ error); asymmetry ratio $|\Delta\mathbf{B}'_{\rm below}| / |\Delta\mathbf{B}'_{\rm above}| = 2.41$ at the nearest segment ($138.65$ vs $57.43$).
- **Regularization floor $\epsilon_{\rm rel}$** (`BrokenKT`, $N=64$): $10^{-6}\!\to\!49.339382$, $10^{-8}\!\to\!49.355797$, $10^{-10}\!\to\!49.355799$, $10^{-12}\!\to\!49.355799$ (8-digit convergence; production runs use $10^{-10}$).
- **Fixed physical $N_k=16$ broken loop subdivision** (`N_seg = 16, 32, 64, 128`): $\Gamma = 169.52 \to 189.33 \to 202.71 \to 207.05$.
- **RK23 tolerance & max step-size convergence (`exp5`):**

| Loop | `ds_max` | RHS evals | $s(\chi=0.5)$ | $\Gamma(0.5)$ | Median angle (deg) |
|---|---|---|---|---|---|
| `Ia_Nk32` | $1.0\times 10^{-3}$ | 85 | 0.022015 | 55.9719 | 14.875 |
| `Ia_Nk32` | $5.0\times 10^{-4}$ | 142 | 0.022058 | 56.0762 | 14.800 |
| `Ia_Nk32` | $2.5\times 10^{-4}$ | 271 | 0.022048 | 56.0940 | 14.795 |
| `BKT_N64` | $1.0\times 10^{-3}$ | 100 | 0.028924 | 47.5846 | 4.376 |
| `BKT_N64` | $5.0\times 10^{-4}$ | 184 | 0.028915 | 47.6808 | 4.411 |
| `BKT_N64` | $2.5\times 10^{-4}$ | 355 | 0.028907 | 47.6178 | 4.403 |

- **Full-evolution subdivision convergence (`exp5`):**
  - `Ia_Nk16` ($s_{\rm sub}=1, 2, 4$; $N_{\rm seg}=16, 32, 64$): $\Gamma(0.7) = 52.58, 52.48, 52.12$; $n_c(0.7) = 2, 2, 2$.
  - `Ia_Nk32` ($s_{\rm sub}=1, 2$; $N_{\rm seg}=32, 64$): $\Gamma(0.7) = 52.26, 52.23$; $n_c(0.7) = 2, 2$.
- **Smooth sinusoid subdivision convergence (`exp2_Ic`, $k_w=32$, $a_w=0.15$):** $s_{\rm sub}=4$ ($N=256$): $\Gamma=77.811$, $\gamma_s=42.146$; $s_{\rm sub}=8$ ($N=512$): $\Gamma=78.126$, $\gamma_s=42.245$ ($0.23\%$ agreement).
- **Graded-mesh convergence (`BKT_graded`):** $N=64$: $\Gamma(0.5)=47.58, \Gamma(0.7)=45.15, \mathrm{GWB}=1.0183$; $N=128$: $\Gamma(0.5)=47.57, \Gamma(0.7)=45.23, \mathrm{GWB}=1.0192$.

---

## 4. Main Scaling and Evolution Tables

### 4.1 Instantaneous Damping Rate Scaling (`exp2`, $N_k = 8\ldots 512$ per mover)

| Family | $k_w = N_k/2$ | $N_{\rm seg}$ | $a_w$ | $\Gamma$ | $\Gamma_{\rm ex}$ | $\gamma_s$ | $\gamma_\chi$ | `isect` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Ia (sharp, fixed $a_w$) | 4 | 8 | 0.1500 | 64.357 | −3.659 | 2.929 | 0.091 | 0 |
| Ia | 8 | 16 | 0.1500 | 70.041 | +2.025 | 9.635 | 0.275 | 0 |
| Ia | 16 | 32 | 0.1500 | 75.017 | +7.000 | 19.363 | 0.516 | 0 |
| Ia | 32 | 64 | 0.1500 | 85.058 | +17.042 | 33.102 | 0.778 | 0 |
| Ia | 64 | 128 | 0.1500 | 102.775 | +34.759 | 52.291 | 1.018 | 6 |
| Ia | 128 | 256 | 0.1500 | 141.500 | +73.484 | 78.952 | 1.116 | 20 |
| Ia (**+1 step beyond**) | 256 | 512 | 0.1500 | 220.634 | +152.618 | 122.660 | 1.112 | n/c |
| Ib (fixed $\sum\theta^2$) | 8 | 16 | 0.3000 | 80.119 | +12.103 | 8.581 | 0.214 | 0 |
| Ib | 16 | 32 | 0.2121 | 83.199 | +15.183 | 18.847 | 0.453 | 0 |
| Ib | 32 | 64 | 0.1500 | 85.058 | +17.042 | 33.102 | 0.778 | 0 |
| Ib | 64 | 128 | 0.1061 | 85.226 | +17.209 | 51.643 | 1.212 | 2 |
| Ib | 128 | 256 | 0.0750 | 84.890 | +16.874 | 74.614 | 1.758 | 6 |
| `sin_Aonly_lin` (smooth) | 8 | 128 | 0.0100 | 67.939 | −0.077 | 13.495 | 0.199 | 0 |
| `sin_Aonly_lin` | 16 | 256 | 0.0100 | 68.036 | +0.020 | 24.752 | 0.364 | 0 |
| `sin_Aonly_lin` | 32 | 256 | 0.0100 | 68.053 | +0.037 | 39.907 | 0.586 | 0 |
| `sin_Aonly_lin` | 64 | 512 | 0.0100 | 68.121 | +0.105 | 59.156 | 0.868 | n/c |

*(Fits on $k_w \ge 16$: Ia $\gamma_s = 3.263\,k_w^{0.658\pm 0.019}$, $\Gamma_{\rm ex} = 0.352\,k_w^{1.100\pm 0.025}$; Ib $\gamma_s = 3.184\,k_w^{0.660\pm 0.045}$; `sin_Aonly_lin` $\gamma_s = 4.395\,k_w^{0.629\pm 0.035}$. Note `n/c` = intersection test skipped for $N=512$ runtime.)*

### 4.2 Full Evolutions Summary (`exp3`)

| Run | $N_{\rm seg}$ | $\Gamma(0)$ | $\Gamma(0.1)$ | $\Gamma(0.3)$ | $\Gamma(0.5)$ | $\Gamma(0.7)$ | $\theta_{\rm med}(0\!\to\!\text{end})^\circ$ | $c\%_{\rm end}$ | $\Delta\chi_{\rm early}$ | GWB factor |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `KT_base_N64` | 64 | 67.73 | 63.31 | 58.06 | 54.39 | 51.94 | $5.62\!\to\!5.28$ | 2.57 | 0.0700 | 0.9203 |
| `Ia_Nk16` | 16 | 70.04 | 66.01 | 60.25 | 56.29 | 52.58 | $28.17\!\to\!22.40$ | 1.46 | 0.0845 | 0.9036 |
| `Ia_Nk32` | 32 | 75.02 | 69.28 | 61.28 | 56.04 | 52.26 | $20.41\!\to\!12.72$ | 0.49 | 0.0997 | 0.8914 |
| `Ia_Nk64` | 64 | 85.06 | 73.28 | 62.33 | 55.29 | 52.03 | $17.96\!\to\!7.27$ | 0.50 | 0.1122 | 0.8777 |
| `Ia_Nk128` | 128 | 102.77 | 86.42 | 63.90 | 54.35 | — | $17.29\!\to\!6.67$ | 0.42 | 0.1072 | — |
| `Ia_Nk256` | 256 | 141.50 | 104.02 | — | — | — | $17.12\!\to\!14.94$ | 465.5* | 0.0154 | — |
| `RW_Nk16_s0` | 16 | 51.86 | 50.56 | 49.21 | 48.61 | 49.25 | $27.09\!\to\!19.02$ | 0.89 | 0.0031 | 1.0018 |
| `RW_Nk16_s1` | 16 | 49.55 | 48.86 | 48.72 | 48.80 | 47.89 | $28.09\!\to\!20.58$ | 52.11* | 0.0134 | 1.0121 |
| `RW_Nk32_s0` | 32 | 75.87 | 68.86 | 59.18 | 52.19 | 47.89 | $32.49\!\to\!13.92$ | 0.16 | 0.1235 | 0.9080 |
| `RW_Nk32_s1` | 32 | 62.67 | 57.73 | 51.23 | 49.18 | 47.36 | $29.52\!\to\!14.92$ | 0.20 | 0.0625 | 0.9687 |
| `RW_Nk64_s0` | 64 | 89.65 | 72.75 | 58.21 | 50.64 | 45.69 | $30.76\!\to\!9.32$ | 0.14 | 0.1495 | 0.9007 |
| `RW_Nk64_s1` | 64 | 82.16 | 68.50 | 54.77 | 48.92 | 46.67 | $27.79\!\to\!8.84$ | 0.07 | 0.1114 | 0.9229 |
| `RW_Nk128_s0` | 128 | 125.13 | 88.76 | 57.78 | 47.85 | — | $27.81\!\to\!10.46$ | 0.39 | 0.1407 | — |
| `PR_Nk0_s0` | 64 | 46.60 | 46.54 | 47.39 | 48.86 | 46.38 | $2.81\!\to\!3.55$ | 2.68 | 0.0174 | 1.0290 |
| `PR_Nk16_s0` | 64 | 47.31 | 47.06 | 47.71 | 49.10 | 46.28 | $2.82\!\to\!3.97$ | 2.13 | 0.0235 | 1.0251 |
| `PR_Nk32_s0` | 64 | 48.52 | 47.97 | 48.29 | 49.43 | 46.49 | $6.31\!\to\!4.45$ | 3.24 | 0.0277 | 1.0184 |
| `PR_Nk64_s0` | 64 | 47.86 | 47.43 | 47.77 | 48.99 | 46.74 | $5.12\!\to\!4.40$ | 1.48 | 0.0194 | 1.0225 |
| `PR_Nk128_s0` | 128 | 48.51 | 47.82 | 48.23 | 48.95 | — | $4.51\!\to\!2.38$ | 0.88 | −0.0077 | — |
| `BKT_N64` | 64 | 49.36 | 48.44 | 47.61 | 47.50 | 45.03 | $3.41\!\to\!5.24$ | 1.79 | 0.0376 | 1.0234 |
| `BKT_graded_N64` | 64 | 50.08 | 49.12 | 48.17 | 47.58 | 45.15 | $2.07\!\to\!2.76$ | 1.45 | 0.0417 | 1.0183 |
| `BKT_graded_N128` | 128 | 49.87 | 49.04 | 48.10 | 47.57 | 45.23 | $1.01\!\to\!1.49$ | 1.66 | 0.0397 | 1.0192 |
| `BKT_k16` | 64 | 52.76 | 51.10 | 49.53 | 47.87 | 45.42 | $4.73\!\to\!5.96$ | 5.20 | 0.0517 | 1.0048 |
| `BKT_k32` | 64 | 54.60 | 52.14 | 49.62 | 47.82 | 45.46 | $12.39\!\to\!6.27$ | 37.45* | 0.0566 | 0.9989 |
| `BKT_k64` | 64 | 57.07 | 53.39 | 50.10 | 48.22 | 45.27 | $17.38\!\to\!6.65$ | 21.95* | 0.0666 | 0.9915 |

*(`*` Coarse uniform-$\alpha$ chord-crossing upper-bound artifact in `compute_cusps_and_Q` when sharp kinks or few-segment chords intersect at small angles — e.g. `Ia_Nk256` at $\chi=0.1$ has 132 kink-split crossings, `RW_Nk16_s1` at $\chi=0.7$ has $c\%=52.1\%$, and `BKT_k32/k64` at $\chi=0.7$ have $c\%=37.5\%, 22.0\%$, even though their actual $\Gamma$ decreases smoothly to $45.3\text{--}47.9$. For `Ia_Nk64`, direct $\max_{\hat{\mathbf{n}}}(dP_n/d\Omega)$ in `exp5` eliminates this artifact and matches `KT_base_N64` within $\pm 20\%$ at $\chi=0.7$.)*

### 4.3 Audit Table for arXiv:2608.31163 (`exp4_audit_2608.json`, $M = 650{,}000$)
Unperturbed slope ($n \ge 10^3$): $-0.665136$ (exact: $-2/3 = -0.666667$). Metric shift $-\frac{1}{2}h_{\mu\nu}V^\mu V^\nu/(G\mu)$ at KT1 cusp: $-5.7528$ ($M=512$, $x_{\rm off}=0.001\,L$; cf. $-5.8349$ at $0.005\,L$, $-5.7694$ at $0.002\,L$; $M=256$ gives $-5.7514$ at $0.001\,L$).

| $G\mu$ | $\epsilon = 5.7528\,G\mu$ | $n_c^{\rm num}$ | $n_c^{\rm Airy}$ | $n_c(G\mu)^{3/2}$ | $\max|\Delta\ln r|$ | $r(n=10^5)$ |
|---:|---:|---:|---:|---:|---:|---:|
| $1\times 10^{-4}$ | $5.753\times 10^{-4}$ | 28,929 | 28,937 | 0.02893 | 0.0030 | $5.423\times 10^{-2}$ |
| $2\times 10^{-4}$ | $1.151\times 10^{-3}$ | 10,224 | 10,260 | 0.02892 | 0.0061 | $9.765\times 10^{-5}$ |
| $3\times 10^{-4}$ | $1.726\times 10^{-3}$ | 5,570 | 5,575 | 0.02894 | 0.0091 | $2.235\times 10^{-8}$ |
| $4\times 10^{-4}$ | $2.301\times 10^{-3}$ | 3,626 | 3,630 | 0.02901 | 0.0121 | $1.224\times 10^{-12}$ |
| $5\times 10^{-4}$ | $2.876\times 10^{-3}$ | 2,597 | 2,601 | 0.02904 | 0.0151 | $2.377\times 10^{-17}$ |

---

## 5. Limitations and What Remains Open

1. **Extrapolation gap to cosmological kink populations ($N_k \sim 10^7$):** Our direct numerical evolutions reach $N_k = 128$ per mover ($256$ physical kinks) to $\chi = 0.5$ and $N_k = 64$ to $\chi = 0.7$, with instantaneous scaling measurements to $N_k = 512$ ($1{,}024$ kinks). We do *not* simulate $N_k \sim 10^7$ or prove that the empirical local exponent $0.57\text{--}0.66$ stays constant rather than crossing over to $k_w^{1/3}\ln k_w$ or $k_w^{1/3}$ at $k_w \gg 10^3$.
2. **No looplet excision on self-intersections:** Unlike arXiv:2411.10366, our `evolve_loop` detects intersections along `Ia`, `RW`, `PR`, and `BKT` trajectories but does *not* split loops and discard looplets or measure recoil velocity distributions. Thus survival of cusps *through actual intercommutation/fragmentation events* remains open for future work.
3. **Synthetic loop families rather than network-simulation loops:** `KT_wiggle`, `RW`, `PR`, and `BKT` isolate kink-count dependence cleanly but do not reproduce the full correlation structure of horizon-scale radiation-era network loops (or matter-era loops).
4. **Physical high-frequency cutoff in 2608.31163:** Our audit proves that the flat-cone Eq. (11) produces a spurious $(G\mu)^{-3/2}$ cutoff quantitatively matching Figs. 3–4 of 2608.31163 for a pure constant coordinate-time rescaling; it does not perform a full curved-geodesic ray-tracing GW extraction to determine whether any smaller, genuinely physical cutoff remains from secular self-force or gravitational lensing along outgoing rays.

---

## 6. Opened References

- **arXiv:2411.10366** — J. M. Wachter, K. D. Olum, J. J. Blanco-Pillado, V. R. Gade, K. Sivakumar, *Numerical gravitational backreaction on cosmic string loops from simulation* (v2 Nov 2025; Phys. Rev. D 113, 043521, 2026).
- **arXiv:2411.16590** — J. M. Wachter, K. D. Olum, J. J. Blanco-Pillado, *More accurate gravitational wave backgrounds from cosmic strings* (updated Mar 2026).
- **arXiv:2608.31163** — L. Gerblich, R. A. Battye, E. P. S. Shellard, *Evolution of Cosmic String Loops under Gravitational Backreaction* (Aug/Sep 2026).
- **arXiv:2512.12258** — A. Drew, I. Rybak, *New Massless Spectra from Cosmic String Cusps* (Dec 2025; updated Oct 2026).
- **arXiv:2508.11596** — P. Auclair, *Breaking the Strings: the signatures of Cosmic String Loop Fragmentation* (Dec 2025).
- **arXiv:1903.06079** — J. J. Blanco-Pillado, K. D. Olum, J. M. Wachter, *Gravitational backreaction simulations of simple cosmic string loops* (Phys. Rev. D 100, 023535, 2019).
- **arXiv:1808.08254** — J. J. Blanco-Pillado, K. D. Olum, J. M. Wachter, *Gravitational back-reaction near cosmic string kinks and cusps* (Phys. Rev. D 98, 123507, 2018).
- **arXiv:1609.01685** — J. Wachter, K. D. Olum, *Gravitational back reaction on piecewise linear cosmic string loops* (Phys. Rev. D 95, 023519, 2017).
- **arXiv:2311.01300** — LISA Consortium Waveform Working Group, *Waveform Modelling for the Laser Interferometer Space Antenna* (Living Rev. Relativ. 28, 9, 2025; abstract and backreaction section excerpts).
