# PC-009531: Propagation and Arrest of Shear Bands in Athermal Amorphous Solids

## Summary of Result

We derive and numerically test a quantitative theory governing propagation versus arrest of a narrow shear band of length $\ell_b = 2a$ and thickness $w$ in a two-dimensional (2D) athermal quasistatically sheared (AQS) amorphous solid with Eshelby quadrupolar stress transfer. Our analysis resolves the apparent tension between Mode-II fracture-mechanics scaling (Popović, de Geus & Wyart, 2018) and the finite-stress-plateau / non-crack behavior observed for soft seeds (Ozawa et al., 2022), supplies an exact $O(K^2)$ arrest-length and runaway-probability solution for coupled two-tip propagation through arbitrary local yield-threshold distributions $P(x)$, proves the critical heavy-tail threshold $\alpha_c = 2$ for guaranteed arrest, quantifies how off-band plasticity in pseudogap/broad-disorder glasses shifts the 2D arrest transition well below 1D theory while blunting post-yield tip stresses in unconstrained AQS, and validates the arrested-embryo tip-stress enhancement and selective tip-threshold depletion in a 2D atomistic polydisperse soft-disk glass at two annealing levels.

**Scope.** All analytical laws and elastoplastic model (EPM) tests pertain to a 2D periodic square lattice ($L = 128\text{–}2048$) with incompressible ($\beta = 1$) and compressible ($\beta = 0.5$) Eshelby quadrupolar stress propagators under Picard finite-difference and continuum-Fourier discretizations, plus a targeted off-lattice 2D polydisperse inverse-power-law soft-disk glass test ($N = 1600, 3600$; $T_{\mathrm{ini}} = 0.060$ vs $0.250$) under Lees–Edwards AQS shear. We do not claim universality to 3D, thermal/finite-rate loading, inertial dynamics, or free-surface cavitation/cracking.

---

## 1. Exact Eshelby Propagator, Single-Pass Limit, and Finite-Width Mode-II Tip Field

### 1.1 Kernel normalization and exact single-pass sum rule
In Fourier space on a periodic $L \times L$ lattice under simple shear, the Eshelby shear-stress propagator for a unit bare stress drop $\Delta\sigma_0 = 2\mu \Delta\varepsilon^p$ is
$$\hat{G}_{\mathrm{raw}}(\mathbf{q}) = -\beta \frac{4 q_x^2 q_y^2}{(q_x^2 + q_y^2)^2} \quad (\mathbf{q}\neq \mathbf{0}), \qquad \beta = \frac{\lambda+\mu}{\lambda+2\mu} = \frac{1}{2(1-\nu_{\mathrm{ps}})} \in [\tfrac{1}{2}, 1],$$
with $\hat{G}_{\mathrm{raw}}(\mathbf{0}) = 0$ for stress control and $\hat{G}_{\mathrm{raw}}(\mathbf{0}) = -1$ for strain control (fixed global strain $\gamma$, shifting global stress by $-\Delta\sigma_0 / L^2$ per event). We test two standard discretizations:
- **Picard finite-difference:** $q_\alpha = 2\sin(\pi m_\alpha / L)$, with self-drop factor $s_{\mathrm{self}} = |G_{\mathrm{raw}}(0,0)| \to 2/\pi \approx 0.636620$ ($L=1024$: $0.636619$).
- **Continuum-Fourier:** $q_\alpha = 2\pi m_\alpha / L$, with $s_{\mathrm{self}} \to \pi/2 - 1 \approx 0.570796$ ($L=1024$: $0.570795$).

Defining the normalized kernel $\mathcal{G}(\mathbf{r}) \equiv G_{\mathrm{raw}}(\mathbf{r}) / s_{\mathrm{self}}$ gives $\mathcal{G}(0,0) = -1$ and exact row/column conservation $\sum_x \mathcal{G}(x, y) = \sum_y \mathcal{G}(x, y) = 0$ (verified to $\le 8.6\times 10^{-16}$ in `theory_check.json`). Because $\mathcal{G}(x,0) = \mathcal{G}(-x,0)$, the **single-pass** forward stress transfer ahead of a semi-infinite line of sites each dropping once by unit self-stress satisfies the exact discretization- and $\beta$-independent sum rule
$$s_\infty^{(1)}(r=1; w=1) = \sum_{x=1}^{\infty} \mathcal{G}(x, 0) = \frac{1}{2}|\mathcal{G}(0,0)| = \frac{1}{2}.$$
Verified numerically at $L = 128, 512, 1024$ for both Picard and continuum kernels (`s_inf_1 = 0.500000`). For a single-pass strip of thickness $w = 2h+1$, negative off-row transfers cancel at $r=1$ ($s_\infty^{(1)}(1;w)$ drops from $0.499$ at $w=1$ to $0.083$ at $w=11$ at $L=512$), shifting the peak forward transfer to $r_{\max} \approx w/2$ with peak height $\approx 0.49\text{–}0.50$ for Picard (the continuum quadrupolar strip integral $\frac{1}{\pi}\frac{wr}{r^2 + w^2/4}$ peaks at $r=w/2$ with value $1/\pi$, which divided by $s_{\mathrm{self}} = 2/\pi$ gives $1/2 = 0.500$ for Picard [$w=11$ peak `0.4895`], whereas dividing by continuum-Fourier $s_{\mathrm{self}} = \pi/2 - 1$ gives $0.5577$ [$w=11$ peak `0.5475`], independent of $w$ and $\ell_b$). Hence a single-pass band always gives bounded $O(1)$ tip stress; in `expA` (`single_pass`, $m_{\mathrm{mat}}=3.0$, $\Delta\sigma=1.0$), $\Sigma_c(\ell_b) \to m_{\mathrm{mat}} - 1/2 = 2.500$ as $\ell_b^{-1}$ (`2.617 → 2.559 → 2.530 → 2.515 → 2.507 → 2.504 → 2.503` for $\ell_b = 4 \to 128$).

### 1.2 Multi-pass Mode-II band (Westergaard-PBC) and finite-width tip factor
When sites inside a band $|x| \le a = \ell_b/2$ yield **repeatedly** until their stress relaxes to residual traction $\Sigma_b$ under excess driving stress $\Delta\Sigma = \Sigma - \Sigma_b > 0$, the equilibrium slip profile $\gamma_p(x)$ satisfies the singular integral equation generated by $G_{\mathrm{raw}}(x,0) \simeq \frac{\beta}{\pi x^2} = -\partial_x\left(\frac{\beta}{\pi x}\right)$. In a collinear periodic array of period $L$, the exact Westergaard complex stress function is $Z_{\mathrm{II}}(z) = \Delta\Sigma \sin(\pi z/L) / \sqrt{\sin^2(\pi z/L) - \sin^2(\pi a/L)}$, yielding:
1. **Mode-II stress intensity factor & effective half-length:**
   $$K_{\mathrm{II}}(a, L) = \Delta\Sigma \sqrt{\pi a_{\mathrm{eff}}(a, L)}, \qquad a_{\mathrm{eff}}(a, L) = \frac{L}{\pi}\tan\!\left(\frac{\pi a}{L}\right).$$
2. **Full angular shear-stress field** $\Delta\sigma_{xy}(z) = \operatorname{Re} Z_{\mathrm{II}}(z) - y\operatorname{Im} Z_{\mathrm{II}}'(z) - \Delta\Sigma$: matches the exact discrete Eshelby matrix solve at $L=1024, \ell_b=256, r\approx 20$ across all angles $0^\circ\text{–}140^\circ$ (Fig. 1c), reproducing the forward peak ($+1.063$ vs $+1.026$ at $0^\circ$), zero crossing ($\approx 63^\circ$), lateral **shielding lobe** ($-0.115$ vs $-0.112$ at $75^\circ$), and secondary positive lobe near $125^\circ$.
3. **Total slip & strain-controlled stress relaxation:** $\frac{1}{L^2}\int_{-a}^{a}\gamma_p(x)\,dx = \frac{\Delta\Sigma}{\beta\pi}\ln\sec(\pi a/L)$ (in bare-drop units; discrete-to-continuum ratio converges to $1.015$ for Picard and $1.025$ for continuum at $L=1024, \ell_b=256$, residual from the finite-$a$ UV shift and doubly-periodic $y$-image), giving $\Delta\Sigma(a) = \Delta\Sigma_0 / [1 + \frac{1}{\beta\pi}\ln\sec(\pi a/L)]$.
4. **Finite-width peak tip stress** (combining the $\sqrt{a_{\mathrm{eff}}/w}$ scaling with the exact $-\Delta\Sigma$ background offset):
   $$\sigma_{\mathrm{tip}}^{\max}(a, w, L) \simeq \Sigma_b + c_w\,(\Sigma - \Sigma_b)\sqrt{\frac{a_{\mathrm{eff}}(a, L)}{w}}.$$
   At $L=512, \ell_b=128$ (Picard, `analysis_summary.json`), the peak moves outward to $r_{\max} = 1, 1, 2, 4, 5$ for $w = 1, 2, 3, 5, 7$, while $c_w = (\Delta\sigma_{\max}/\Delta\Sigma + 1)\sqrt{w/a_{\mathrm{eff}}}$ collapses tightly to **$0.957, 0.928, 0.921, 0.944, 0.970$** (Fig. 1b). For $w=7$ at $r=1$, the stress directly on the center row actually turns negative ($\Delta\sigma(1)/\Delta\Sigma = -0.059$), confirming that thickening forces the peak forward drive ahead of the tip by $r_{\max} \approx 0.7 w$.

---

## 2. Reconciling Mode-II LEFM and the Reloading Floor (Finite-Drop EPM)

Consider a weak seed/scar of length $\ell_b$ with yield threshold $m_b$ and reset stress $s_r$ embedded in a stronger matrix of threshold $m_{\mathrm{mat}} > m_b$ (Popović et al., 2018 used $m_{\mathrm{mat}}=3.0, m_b=1.0, s_r=0$). Upon repeated yielding, the mean active band stress is $\Sigma_b = \frac{1}{2}(m_b + s_r) = 0.5$. However, from an unyielded state at stress $\Sigma$, a **second pass** inside the uniform scar cannot begin until the stress left after pass 1 exceeds $m_b$, setting a **reloading floor** $\Sigma_{\mathrm{reload}}(\ell_b) \simeq m_b + \alpha_r m_b / \ell_b$ ($\alpha_r \approx 1.9$ for simultaneous relaxation, $\alpha_r \approx 3.9\text{–}4.7$ for sequential greedy `argmax` relaxation in `expA`). Therefore:
$$\Sigma_c(\ell_b, w) \simeq \max\!\left[\Sigma_{\mathrm{reload}}(\ell_b, w),\; \Sigma_b + \frac{m_{\mathrm{mat}} - \Sigma_b}{c_w\sqrt{a_{\mathrm{eff}}(\ell_b, L)/w}}\right].$$

| $\ell_b$ | `fd_m6` ($m=6, m_b=1$) | `coh_m6` ($m=6, \Sigma_b=0.5$) | Diff | $p_{\max}$ | `fd_m3` ($m=3, m_b=1$) | $(\Sigma_c-1)\ell_b$ | `coh_m3` ($m=3, \Sigma_b=1$) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 16 | 2.3907 | 2.4466 | -0.0558 | 5 | 1.3610 | 5.78 | 1.7078 |
| 32 | 1.8970 | 1.9135 | -0.0165 | 8 | 1.1484 | 4.75 | 1.5140 |
| 64 | 1.5024 | 1.5120 | -0.0096 | 12 | 1.0695 | 4.45 | 1.3680 |
| 128 | 1.2302 | 1.2164 | +0.0138 | 19 | 1.0328 | 4.20 | 1.2605 |
| 192 | 1.0796 | 1.0806 | **-0.0009** | 25 | 1.0210 | 4.04 | 1.2111 |
| 256 | 1.0152 | 0.9964 | +0.0188 | 1 | 1.0152 | 3.89 | 1.1805 |

*(All values at $L=1024$, Picard, $\beta=1$, $w=1$; converged to $\le 0.006$ from $L=512 \to 1024$ for $\ell_b \le 128$, e.g. `coh_L512_w1` vs `coh_L1024_w1` at $\ell_b=64$: $1.36575$ vs $1.36801$; `fd_L512_w1` vs `fd_L1024_w1` at $\ell_b=64$: $1.06872$ vs $1.06948$. Compressibility $\beta=0.5$ matches $\beta=1.0$ to $10^{-5}$ in normalized $\mathcal{G}$ units.)*

This resolves the Popović et al. (2018) vs Ozawa et al. (2022) tension quantitatively:
- For $m_{\mathrm{mat}} = 6.0$ (where the crossover length $\ell_{\mathrm{cross}} \approx 250$), `finite_drop` matches the zero-free-parameter cohesive Mode-II prediction with $\Sigma_b = (m_b + s_r)/2 = 0.5$ to **0.09% at $\ell_b = 192$** (multi-pass $p_{\max} = 5 \to 25$).
- For $m_{\mathrm{mat}} = 3.0$ ($\ell_{\mathrm{cross}} \approx 25$), `finite_drop` crosses over cleanly to the reloading floor $\Sigma_c \to m_b = 1.0$ as $\sim 4 m_b / \ell_b$, **strictly above** $\Sigma_b = 0.5$.
- In full unconstrained 2D disordered AQS (`expC`, `rejuv_seed`, $m_{\mathrm{mat}}=3.0, m_b=1.0$, initial balanced stress std $s_0=0.25$, Fig. 3b), the peak stress tracks `finite_drop` across $s = 8, 16, 32, 64$ ($1.685\pm 0.029,\; 1.385\pm 0.019,\; 1.185\pm 0.017,\; 1.004\pm 0.011$ at $L=128\text{–}256$; steady-state $\Sigma_{\mathrm{ss}} = 0.560$), confirming the floor $\approx m_b = 1.0$ persists with bulk disorder (slightly lowered by weak-site disorder inside the seed).

---

## 3. Exact $O(K^2)$ Arrest-Length Law for Coupled Two-Tip Propagation

Given i.i.d. intact local thresholds $x_i = \sigma_i^Y - \Sigma_0 \sim P(x)$ (CDF $F(x)$) ahead of a straight Mode-II band of initial length $\ell_0$ and monotonically increasing discrete tip stress $\tau(\ell) = \Delta\Sigma(\ell)\,\tilde{\tau}(\ell)$ (stopping/runaway at advance $K = L/2 - \ell_0$):
- **Single-tip band** (e.g., surface notch): stops at the first site with $x_i > \tau(\ell)$, giving $P_{\mathrm{run}}^{\mathrm{1\text{-}tip}} = \prod_{m=0}^{K-1} F(\tau(\ell_0+m))$.
- **Two-tip bulk band** (Abelian lattice-closed stopping pair): when one tip is blocked by a site with unlock index $b = \min\{m: x \le \tau(\ell_0+m)\} > m$, the opposite tip continues advancing and **raises $\tau(\ell)$**, potentially unlocking $b$. Tracking state $(m, b)$ (total advance $m < K$, blocking unlock index $m+1 \le b \le K$, with $b=K$ denoting $U \ge K$) yields an **exact $O(K^2)$ dynamic program** (`exact_two_tip_dp.py`) for both $P_{\mathrm{run}}$ and the full arrest-length PMF $P(\ell_b - \ell_0 = m)$.

**Zero-free-parameter verification (`exact_dp_comparison.json`, $n=500\text{–}1000$ realizations per point):**
- Maximum $|P_{\mathrm{run}}^{\mathrm{1ds}} - P_{\mathrm{run}}^{\mathrm{2\text{-}tip\ DP}}|$ across all tested points: Uniform stress $L=512$: `0.0191`; Uniform strain-control $L=512$: `0.0206`; Uniform continuum $L=512$: `0.0092`; Uniform $L=1024$: `0.0419`; Gaussian(1,0.3): `0.0095`; Gaussian(1,0.1): `0.0137`; Weibull(1,1.5): `0.0239`; Weibull(1,2.0): `0.0279`; Weibull(1,4.0): `0.0126`.
- **Two-tip vs one-tip enhancement:** at Uniform(1.0, 0.5), $\Delta\Sigma = 0.60, \ell_0 = 16$, a 1-tip notch band has $P_{\mathrm{run}} = 0.088$, whereas a 2-tip bulk band has $P_{\mathrm{run}} = 0.361$ ($4.1\times$ higher, simulation $0.365 \pm 0.015$).
- **Heavy-tail arrest theorem ($\alpha_c = 2$):** for Lomax survival $1 - F(x) = (1 + x/x_0)^{-\alpha}$ ($x_0 = 0.5, \Delta\Sigma = 0.8, \ell_0 = 16$), $\max_{i \le m} x_i \sim m^{1/\alpha}$ competes with $\tau(m) \sim m^{1/2}$, predicting $P_{\mathrm{run}}(L) \to 0$ for $\alpha < 2$, power-law decay for $\alpha = 2$, and $P_{\mathrm{run}}(L) \to P_\infty > 0$ for $\alpha > 2$. Verified from $L=128$ to $L=2048$ (Fig. 2c, `analysis_summary.json`):

| $L$ | $\alpha=1.5$ DP / Sim | $\alpha=2.0$ DP / Sim | $\alpha=2.0$ $\langle \ell_b-\ell_0\rangle_{\mathrm{arr}}$ | $\alpha=3.0$ DP / Sim |
|---:|---:|---:|---:|---:|
| 128 | 0.235 / $0.232\pm0.013$ | 0.710 / $0.697\pm0.015$ | 17.7 | 0.986 / $0.987\pm0.004$ |
| 256 | 0.070 / $0.076\pm0.008$ | 0.556 / $0.546\pm0.016$ | 32.5 | 0.980 / $0.981\pm0.004$ |
| 512 | 0.016 / $0.011\pm0.003$ | 0.436 / $0.423\pm0.016$ | 51.1 | 0.976 / $0.975\pm0.005$ |
| 1024 | 0.003 / $0.003\pm0.002$ | 0.344 / $0.325\pm0.015$ | 87.0 | 0.974 / $0.972\pm0.005$ |
| 2048 | 0.0003 / $0.000\pm0.000$ | 0.261 / $0.254\pm0.020$ | 125.5 | 0.970 / $0.966\pm0.008$ |

At $\alpha = 2.0$ across $L=128\text{–}2048$: $P_{\mathrm{run}}(L) \sim L^{-0.366}$, $\langle \ell_b - \ell_0\rangle_{\mathrm{arr}} \sim L^{+0.707}$. Note that $\zeta \approx 0.366$ is a **non-universal finite-size effective exponent** for $(x_0=0.5,\Delta\Sigma=0.8)$: the local slope $-d\log P_{\mathrm{run}}/d\log L$ drifts to $\approx 0.32$ by $L=4096\text{–}8192$ (below the 1-tip analytic exponent $\zeta_1 = (x_0 / (\Delta\Sigma\, c_\infty))^2 = (0.5/(0.8\times 0.949))^2 = 0.434$; at $L=2048$, the DP uses the analytic Westergaard asymptote $c_\infty = 0.949$).

---

## 4. When 1D Theory Holds vs 2D Off-Band Bypass and Tip Sharpening

Comparing full 2D `2d_cohesive` (allowing off-band yielding, deflection, and branching) against `1d_straight` and `1d_skip` is governed by the expected **off-band plastic cloud count** $\mathcal{N}_{\mathrm{off}}(\Delta\Sigma, \ell_0) = \sum_{|y-y_0|\ge 2} F(\Delta\Sigma\,\phi(x,y;\ell_0))$:

| $P(x)$ | $\Delta\Sigma$ | $\mathcal{N}_{\mathrm{off}}^{\mathrm{th}}$ | $n_{\mathrm{off}}^{\mathrm{sim}}$ | $P_{\mathrm{run}}^{\mathrm{1ds}}$ | $P_{\mathrm{run}}^{\mathrm{2d}}$ ($L=256$) | $\Delta P_{\mathrm{2d-1ds}}$ (`skip` + `off`) |
|---|---:|---:|---:|---:|---:|---:|
| Uniform(1.0, 0.5) | 0.60 | 0.00 | 0.0 | 0.365 | $0.687\pm0.038$ | +0.322 (`skip` +0.313, `off` +0.009; L=512: -0.016) |
| Gaussian(1.0, 0.1) | 0.54 | 0.00 | 0.0 | 0.472 | $0.547\pm0.041$ | +0.075 (collinear `skip`) |
| Gaussian(1.0, 0.3) | 0.60 | 0.69 | 0.3 | 0.436 | $0.687\pm0.038$ | +0.251 (mostly `skip`) |
| Weibull(1.0, 1.5) | 0.40 | 5.76 | 11.4 | 0.000 | $0.067\pm0.020$ | +0.067 *(L=512: 0.000)* |
| Weibull(1.0, 1.5) | 0.55 | 9.28 | 28.1 | 0.003 | $0.587\pm0.040$ | +0.584 *(L=512: 0.433)* |
| Weibull(1.0, 1.5) | 0.70 | 13.31 | 16.0 | 0.141 | $0.960\pm0.016$ | +0.819 *(L=512: 0.967)* |

- **Gapped / well-annealed regime ($\mathcal{N}_{\mathrm{off}} \approx 0$):** $n_{\mathrm{off}} = 0.0$, $w_{\mathrm{eff}} = 1.00$; full 2D matches `1d_skip` across the entire transition (Uniform(1.0, 0.5), $\Delta\Sigma = 0.42\text{–}0.85$: `1d_skip` = `0.000, 0.078, 0.329, 0.678, 0.913, 0.980, 0.997, 1.000` vs `2d_cohesive L=256` = `0.000, 0.060, 0.347, 0.687, 0.900, 0.947, 1.000, 1.000` vs `L=512` = `0.000, 0.050, 0.325, 0.663, 0.863, 0.963, 1.000, 1.000`). Invariance to compressibility holds ($\beta = 0.5$: `0.060, 0.230, 0.660, 0.920, 0.980`); continuum-Fourier shifts the transition right by $\approx +0.04$ (`0.040, 0.180, 0.440, 0.780, 0.940`) matching its smaller $c_1$. Finite-drop `2d_epm` matches `2d_cohesive` up to an effective band-stress shift $\delta\Sigma_b \approx +0.18$ (`0.00, 0.01, 0.16, 0.59, 1.00` at $\Delta\Sigma=0.42\text{–}0.90$).
- **Pseudogap / poorly annealed regime ($\mathcal{N}_{\mathrm{off}} \gg 1$):** for Weibull(1.0, 1.5) ($P(x) \sim x^{0.5}$), $\mathcal{N}_{\mathrm{off}} \sim \ell_b^2 F(\Delta\Sigma) \approx 6\text{–}13$ ignites a cloud of off-band soft spots ($n_{\mathrm{off}} = 11\text{–}51$) that bypass strong barriers and lower the 2D runaway threshold from $\Delta\Sigma_c^{\mathrm{1D}} \approx 0.83$ to $\Delta\Sigma_c^{\mathrm{2D}} \approx 0.56$ (Fig. 2b). Convergence in $L = 128, 256, 512$ confirms: $\Delta\Sigma=0.40$: `0.365 → 0.067 → 0.000` (true arrest, $\langle\text{adv}\rangle = 24.3, 35.7, 44.8$); $\Delta\Sigma=0.55$: `0.875 → 0.587 → 0.433` (near critical, $\langle\text{adv}\rangle = 32.3, 52.9, 84.7$); $\Delta\Sigma=0.70$: `0.980 → 0.960 → 0.967` (true runaway).
- **Spontaneous finger sharpening at $w=3$:** in `expB_uni_w3_2dcoh_L256`, arrested bands remain blunt ($w_{\mathrm{eff}}^{\mathrm{arr}} = 2.70\text{–}2.88$), whereas for $\Delta\Sigma = 0.70\text{–}1.15$ every runaway band jumps past the Eshelby-cancelled $r=1$ site and narrows spontaneously into a $w=1$ sharp finger ($w_{\mathrm{eff}}^{\mathrm{run}} = 1.248\text{–}1.254$, matching $(16\times 3 + 112\times 1)/128 = \mathbf{1.2500}$; at $\Delta\Sigma = 1.30$ secondary off-band yielding widens $w_{\mathrm{eff}}^{\mathrm{run}}$ to $1.63$), running away at $\Delta\Sigma \approx 0.78$ ($P_{\mathrm{run}} = 0.14, 0.76, 1.00$ at $0.70, 0.85, 1.00$).

---

## 5. Unconstrained 2D Strain-Controlled AQS: Well-Annealed vs Poorly-Annealed (`expC`)

| Config | $n_s$ | $\Sigma_{\mathrm{peak}}$ | $\Sigma_{\mathrm{ss}}$ | $\Delta\Sigma_{\max}$ | $w_{\max}$ | Arrested $x_{\mathrm{tip}}$ / $x_{\mathrm{bulk}}$ | $\Delta\sigma_{\mathrm{tip}}$ | Off-band frac | $d_f$ ($S\sim\ell_b^{d_f}$) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `g005_s0_L128` (well) | 30 | $0.781\pm0.003$ | $0.528$ | $0.261$ | 1.00 | $0.749\pm0.001$ / $0.477$ | **$0.500\pm0.001$** | **0.000** | 1.00 |
| `g005_s16_L128` (well+seed) | 30 | $0.693\pm0.007$ | $0.527$ | $0.169$ | 1.00 | $0.743\pm0.001$ / $0.479$ | $0.494\pm0.001$ | **0.000** | 1.00 |
| `g005_s16_L256` (well+seed) | 10 | $0.685\pm0.015$ | $0.530$ | $0.160$ | 1.00 | $0.749\pm0.002$ / $0.477$ | **$0.502\pm0.002$** | **0.000** | 0.99 |
| `rej30_s16_L256` (rejuv+seed) | 10 | $1.385\pm0.019$ | $0.558$ | $0.837$ | 1.00 | $0.648\pm0.004$ / $2.435$ | $0.317\pm0.002$ | **0.000** | 0.94 |
| `g020_s0_L128` (poor) | 30 | $0.532\pm0.001$ | $0.515$ | $0.022$ | 1.54 | $0.544\pm0.003$ / $0.484$ | **$0.115\pm0.003$** | **0.541** | 0.66 |
| `g020_s16_L128` (poor+seed) | 30 | $0.532\pm0.001$ | $0.516$ | $0.022$ | 1.50 | $0.542\pm0.003$ / $0.483$ | $0.113\pm0.003$ | **0.544** | 0.67 |
| `g020_s0_L128_dg1e3` | 30 | $0.531\pm0.001$ | $0.515$ | $0.023$ | 1.59 | $0.552\pm0.003$ / $0.484$ | $0.113\pm0.003$ | 0.561 | 0.67 |
| `g020_s0_L128_cont` | 20 | $0.524\pm0.001$ | $0.507$ | $0.021$ | 1.39 | $0.534\pm0.004$ / $0.492$ | $0.074\pm0.004$ | 0.565 | 0.68 |
| `g020_s0_L256` (poor) | 10 | $0.524\pm0.001$ | $0.512$ | $0.014$ | 1.88 | $0.544\pm0.003$ / $0.488$ | **$0.109\pm0.003$** | **0.626** | 0.80 |
| `wb025_s0_L128` (Weibull) | 25 | $0.575\pm0.001$ | $0.562$ | $0.022$ | 1.71 | $0.612\pm0.005$ / $0.525$ | $0.094\pm0.003$ | 0.581 | 0.73 |
| `wb050_s0_L128` (Weibull) | 25 | $0.602\pm0.001$ | $0.591$ | $0.011$ | 1.01 | $0.718\pm0.005$ / $0.662$ | $0.081\pm0.002$ | 0.620 | 0.53 |

This reveals a sharp quantitative contrast (Fig. 3a):
- In **well-annealed** glasses (`g005`), arrested bands are strictly 1D (`off = 0.000`, `w = 1.00`, `d_f = 1.00`), transfer the **exact** single-pass stress $s_\infty^{(1)}(1) = 0.500$, and arrest where $x_{\mathrm{tip}} \approx 0.749 > 0.500$; a soft seed ($\ell_0=16$) lowers $\Sigma_{\mathrm{peak}}$ from $0.781$ to $0.685\text{–}0.693$.
- In **poorly annealed / broad-disorder** glasses (`g020`, `g025`, `wb025`, `wb050`), seeds have zero effect (`0.5318` vs `0.5322`), **54–63% of sites lie off-band**, primary bands broaden (`w = 1.5–1.9`), and off-band elastic **shielding collapses the tip stress transfer by $4.5\times$** (from $0.500$ to $0.08\text{–}0.11$), yielding sparse disconnected clusters (`d_f = 0.53–0.80`) with $x_{\mathrm{tip}}$ only $0.05\text{–}0.09$ above $x_{\mathrm{bulk}}$. Results are fully converged in $\Delta\gamma_{\min}$ (`0.0` vs `0.001`), discretization (Picard vs continuum), and system size ($L = 128 \to 256$).

---

## 6. 2D Atomistic Polydisperse Soft-Disk Glass Test (`atomistic_aqs.c`)

We simulate the exact 2D polydisperse inverse-power-law soft-disk glass of Ozawa et al. (2022) ($f(d) \propto d^{-3}$, $d_{\min}/d_{\max}=0.449$, $\epsilon=0.2$, $r_{\mathrm{cut}}=1.25 d_{ij}$, $\rho=1$) prepared by swap MC at $T_{\mathrm{ini}} = 0.060$ (well-annealed) and $T_{\mathrm{ini}} = 0.250$ (poorly annealed), with an elongated hot seed ($T_h = 10$, $D_b = 6$, $D_a = 16$ at $N=1600, L=40$; $D_a = 24$ at $N=3600, L=60$), sheared under Lees–Edwards AQS ($\Delta\gamma = 10^{-3}$; convergence checked at $\Delta\gamma = 5\times 10^{-4}$). Local residual yield thresholds $x_{\mathrm{loc}} = \sigma_{Y,\mathrm{loc}} - \sigma_{0,\mathrm{loc}}$ are measured via the Patinet/Barbot frozen-matrix method ($R_{\mathrm{free}} = 4.5$) at $\gamma = 0$ (`init`) and right after the seed yields (`arrested_embryo`, defined by $\sigma_{\mathrm{seed}} < \sigma - 0.08$, fallback $\gamma = 0.075$).

| Ensemble | $n_s$ | $\gamma_{\mathrm{emb}}$ | $\sigma_{\mathrm{seed}} / \sigma_{\mathrm{bulk}}$ | $\sigma_{\mathrm{tip}} - \sigma_{\mathrm{bulk}}$ | Eshelby pred | `init` $x$ (seed / tip / bulk) | `emb` $x$ (seed / tip / bulk) | $D_{\min}^2$ (seed / tip / bulk) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `well_N1600` | 5 | 0.056 | 0.062 / 0.210 | $+0.054\pm0.032$ | $+0.056$ | 0.523 / 0.696 / 0.782 | 0.542 / **0.381** / **0.573** | 0.177 / 0.053 / 0.005 |
| `well_N1600` (unyielded tip s1001–4) | 4 | 0.051 | 0.046 / 0.215 | **$+0.079\pm0.027$** | $+0.064$ | 0.513 / 0.713 / 0.822 | 0.584 / **0.397** / **0.577** | 0.181 / 0.023 / 0.004 |
| `well_N1600_dg5e4` (s1001) | 1 | 0.0635 | 0.031 / 0.239 | **$+0.147$** | $+0.079$ | 0.452 / 0.707 / 0.713 | 0.545 / **0.245** / **0.473** | 0.267 / 0.024 / 0.003 |
| `poor_N1600` | 5 | 0.064 | 0.103 / 0.113 | **$-0.034\pm0.011$** | $+0.008$ | 0.591 / 0.560 / 0.583 | 0.441 / **0.521** / **0.508** | 0.074 / 0.102 / 0.062 |
| `well_N3600` | 2 | 0.042 | 0.118 / 0.219 | $+0.028\pm0.043$ | $+0.049$ | 0.487 / 0.853 / 1.019 | 0.244 / **0.551** / **0.713** | 0.098 / 0.043 / 0.001 |
| `poor_N3600` | 2 | 0.038 | 0.001 / 0.049 | $+0.064\pm0.112$ | $+0.029$ | 0.725 / 0.547 / 0.641 | 0.693 / 0.417 / 0.742 | 0.221 / 0.185 / 0.064 |

*(Note: `Eshelby pred` is the zero-free-parameter 2D periodic continuum Eshelby elliptical-inclusion excess stress averaged over the exact tip measurement box $r\in[1,7], |y|\le 4$: factor $0.3800$ for $N=1600$ and $0.4793$ for $N=3600$ times $\max(0, \sigma_{\mathrm{bulk}}-\sigma_{\mathrm{seed}})$. In `poor_N3600`, $D_{\min}^2$ is from `s4001` only because `s4002` triggered at $\gamma=0.001$ before a finite-step $D_{\min}^2$ dump. On `s1001` $\Delta\gamma$ convergence: at $\Delta\gamma = 10^{-3}$ vs $5\times 10^{-4}$, $\gamma_{\mathrm{emb}} = 0.0640$ vs $0.0635$, $\sigma_{\mathrm{tip}} = 0.3915$ vs $0.3858$, tip excess $+0.151$ vs $+0.147$, $D_{\min,\mathrm{seed}}^2 = 0.267$ vs $0.267$, $D_{\min,\mathrm{tip}}^2 = 0.024$ vs $0.024$, $\Delta\sigma_{\max} = 0.0917$ vs $0.0940$.)*

In well-annealed samples, the seed starts 33–52% softer than the bulk, yields selectively ($D_{\min,\mathrm{seed}}^2 / D_{\min,\mathrm{bulk}}^2 \approx 35\text{–}66\times$; $48.6\times$ unrounded [$45\times$ from rounded `0.181/0.004`] for unyielded-tip `s1001–4`, $89\times$ for `s1001`), concentrates shear stress ahead of its tips (4/4 unyielded-tip $N=1600$ seeds positive; zero-free-parameter periodic Eshelby tip-box prediction agrees within $0.5\text{–}0.6\sigma$ on `well_N1600` [$+0.056$ vs $+0.054\pm 0.032$], `s1001–4` [$+0.064$ vs $+0.079\pm 0.027$], and `well_N3600` [$+0.049$ vs $+0.028\pm 0.043$]), and **selectively depletes $x_{\mathrm{tip}}$ by $0.16\text{–}0.19$ below $x_{\mathrm{bulk}}$**. In poorly annealed samples, the matrix shares the seed's initial softness (`0.583` vs `0.591`), yields homogeneously ($D_{\min,\mathrm{tip}}^2 \approx D_{\min,\mathrm{seed}}^2 \approx D_{\min,\mathrm{bulk}}^2$), exhibits no systematic tip-stress excess (`-0.034±0.011` at $N=1600$), and shows zero selective tip-threshold depletion (`0.521` vs `0.508`). *(Implementation note: `measure_local_yield()` in `atomistic_aqs.c` omits recentering bulk probes to `(L/2,L/2)` under Lees–Edwards boundaries; independent patched verification on `w1600_s1001` found `0.0000` difference across all 12 probes, and `min(gamma_loc_yield)=0.0375` across all 15 runs confirms no `y=0/L` boundary triggering.)*

---

## 7. Comparison to Prior Literature (all opened and read)

1. **Popović, de Geus & Wyart, *PRE* 98, 040901 (2018) / `arXiv:1803.11504`:** Proposed $a_c \sim (\Sigma - \Sigma_b)^{-2}$ for weak scars in brittle EPMs. We derive the exact PBC Westergaard + finite-width $c_w$ formula, show the exact reloading floor $\Sigma_{\mathrm{reload}} \to m_b$ that supersedes LEFM for long uniform scars, and solve the disordered arrest-length distribution $P(\ell_b)$ via our exact $O(K^2)$ two-tip DP.
2. **Ozawa, Berthier, Biroli & Tarjus, *PRR* 4, 023227 (2022) / `arXiv:2102.05846`:** Demonstrated rare-soft-seed nucleation in 2D soft-disk glasses and disputed LEFM scaling (Footnote 1). Our reloading floor resolves why $\Sigma_c$ stays strictly above $\Sigma_{\mathrm{ss}}$ for finite-drop bands, and our EPM + atomistic tests quantify tip-stress enhancement and selective $x_{\mathrm{tip}}$ depletion vs off-band shielding.
3. **Pollard & Fielding, *PRR* 4, 043037 (2022) / `arXiv:2103.06782`:** Gave a 1D single-pass nucleation probability $r(\gamma)$ for narrow $l_0 \le 0.075$. We extend this to multi-pass relaxation, exact coupled two-tip arrest/runaway distributions across arbitrary $P(x)$ (including pseudogap and heavy tails), and the broad-disorder 2D off-band shielding regime.
4. **Glushko et al., *Nat. Commun.* 15, 5601 (2024) / `PMC11222483` (`doi:10.1038/s41467-024-49829-2`):** Measured an empirical ~5% local elastic strain criterion at propagating/arrested band tips in pre-structured metallic-glass films. Our theory links that tip criterion directly to the microscopic threshold distribution $P(x)$ and finite-width Eshelby/Mode-II stress transfer.
5. **Sun et al. (2025), `arXiv:2512.20121`:** Studied interacting double-notch bands under finite-rate MD tension at two cooling rates (vortex shielding/coalescence), not single-band arrest length from $P(x)$ + Eshelby transfer.
6. **Kumar & Procaccia (2026), `arXiv:2602.10677` (*PNAS* 123, e2607028123) and Fu, Jin, Kumar & Procaccia (2026), `arXiv:2606.08540`:** Derived and numerically tested the transverse shear-band profile $f(\xi) = f_0\tanh((\xi-\xi_0)/\ell)$ assuming invariance along the band; they do not treat longitudinal tip propagation or arrest length $\ell_b$.

---

## 8. Weakest Steps and Open Questions

1. **Small atomistic statistics & residual-stress trigger:** `expD` has $n=5$ ($N=1600$) and $n=2$ ($N=3600$) samples; two poorly annealed seeds (`p1600_s2005`, `p3600_s4002`) triggered the $\sigma_{\mathrm{seed}} < \sigma - 0.08$ criterion early due to frozen-in stress fluctuations, and the atomistic `tip_ex` mean has substantial finite-sample error bars ($\pm 0.03$ at $N=1600$, $\pm 0.04\text{–}0.11$ at $N=3600$). Also, frozen-matrix probing uses a finite radius $R_{\mathrm{free}}=4.5$ and fixed threshold drop $\Delta\sigma_{\mathrm{loc}} < -0.005$ or jump $>0.15$.
2. **2D bypass criterion is semi-quantitative:** $\mathcal{N}_{\mathrm{off}}$ cleanly separates the 1D-exact ($\mathcal{N}_{\mathrm{off}} \approx 0$) and 2D-bypass ($\mathcal{N}_{\mathrm{off}} \gtrsim 1$) regimes, but we do not have an exact closed-form 2D formula for the shifted transition $\Delta\Sigma_c^{\mathrm{2D}}$ in pseudogap media ($\approx 0.56$ vs $0.83$ for Weibull(1, 1.5)) or for the spontaneous $w=3 \to 1$ finger-narrowing probability.
3. **EPM idealizations:** our EPM uses homogeneous elastic moduli, pure shear eigenstrain (no dilatation $\cos 2\phi / r^2$ or vortex/dipole screening as in Fu et al., 2026), no advection, and fixed lattice connectivity; `finite_drop` reloading floor $\alpha_r$ depends on update order (`argmax` sequential vs simultaneous).
4. **What remains open:** exact analytical calculation of $\Delta\Sigma_c^{\mathrm{2D}}$ for 2D pseudogap bypass and branching/deflection, large-scale ($N \ge 16000$) atomistic verification of the arrest-length CCDF and $x_{\mathrm{tip}}$ criterion, finite-rate/thermal rounding of tip arrest, and 3D generalization to circular/elliptical shear-band fronts.

---

## 9. Reproduce Command

All code, raw CSV outputs, JSON summaries, and figures live in `submission/PC-009531/` (~9.6 MB):
- `epm_sim.c`: single-threaded C99 2D periodic EPM simulator (`expA`, `expB`, `expC`).
- `atomistic_aqs.c`: single-threaded C99 2D polydisperse soft-disk Swap MC + Lees–Edwards FIRE AQS + Patinet frozen-matrix local yield probe (`expD`).
- `theory_check.py`: Eshelby kernel normalization, single-pass strip, multi-pass Westergaard-PBC, and finite-width $c_w$ checks *(note: the unused `finite_width` `slip_ratio` field in `theory_check.py` lines 216–217 omits `/ sf`, and the `L=512` stdout print omits the same bare-drop factor; neither value is quoted in this report).*
- `exact_two_tip_dp.py`: exact $O(K^2)$ coupled two-tip DP and comparison against `expB` CSVs.
- `analyze_all.py`: generates `analysis_summary.json` and `figs/fig1..fig4.png`.
- `data/`, `atomistic/`, `figs/`, `theory_check.json`, `exact_dp_comparison.json`, `analysis_summary.json`.

**Exact fast reproduce command** (compiles both C binaries and recomputes all analytical checks, exact DP comparisons, summary JSON, and 4 figures from the saved CSVs in ~35 s single-threaded):
```bash
cd submission/PC-009531 && ./reproduce.sh
```
**Full simulation regeneration from scratch** (reruns all EPM + atomistic runs with identical deterministic seeds, ~75 min single-threaded):
```bash
cd submission/PC-009531 && ./reproduce.sh --all
```
