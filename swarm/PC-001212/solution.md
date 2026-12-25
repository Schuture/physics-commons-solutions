# Broadband Diffractive Solar Sail: Certified Upper Bounds and Uncoated All-Dielectric Self-Collimating TIR Prism-Grating Design

## Executive Summary

We attack PC-001212 from both complementary directions requested by the problem statement—(i) **rigorous passive upper bounds** on broadband transverse radiation-pressure efficiency $\bar{\eta}_x = \sin\Theta$ for thin periodic films, and (ii) **full-wave 2D TE+TM RCWA design** of a sun-facing, unpolarized, broadband ($0.3\text{--}3.0\,\mu\text{m}$) all-dielectric film:

1. **Rigorous Bounds (Theorems 1–3).**
   - **Theorem 1 (Zero-thickness electric metasheet):** Any passive, nonmagnetic periodic electric sheet ($h/\lambda \to 0$, arbitrary lossy/lossless permittivity, arbitrary anisotropy, any period $\Lambda$, any polarization) obeys $|\eta_x(\lambda)| \le 1/2$ ($\Theta \le 30.0^\circ$).
   - **Theorem 2 (Exact period-cutoff solar-spectrum bound):** Regardless of material, refractive index, or thickness, any passive $\Lambda$-periodic film obeys $|\bar{\eta}_x| \le \int w(\lambda)\,\frac{\lfloor\Lambda/\lambda\rfloor\lambda}{\Lambda}\,d\lambda$. Under a 5800 K blackbody over $0.3\text{--}3.0\,\mu\text{m}$, Srivastava et al.'s (2023) period $\Lambda = 1.5\,\mu\text{m}$ is fundamentally capped at $|\bar{\eta}_x| \le 0.70279$ ($\Theta \le 44.65^\circ$; $0.66510$ normalized to full $[0,\infty)$ assuming zero out-of-band force, $0.69548$ including $[0.05,\infty)$ tail), making it mathematically impossible to exceed the ideal tilted flat-mirror benchmark ($|\bar{\eta}_x| = 4/(3\sqrt{3}) = 0.76980$, $\Theta = 50.336^\circ$). Even at $\Lambda = 2.0\,\mu\text{m}$, the in-band ceiling is $0.78253$ ($51.49^\circ$).
   - **Theorem 3 (Certified passive QCQP dual bounds with evanescent modes):** Using the Kuang–Miller / Molesky–Chao–Rodriguez volume-integral conservation framework in the Fourier $\times$ $z$-slice Galerkin basis (both TE and dyadic TM with depolarization term $-\delta(z-z')$), we compute PSD-certified upper bounds for lossless isotropic dielectrics $\epsilon(x,z) \in [1, n_{\max}^2]$. Crucially, we **include evanescent orders** ($M_{\text{ev}} = 10\text{--}12$ plus far-evanescent verification at $M_{\text{prop}}+20, M_{\text{prop}}+35$), proving that single-frequency bounds collapse sharply to the order-cutoff ceiling $\max_m|\sin\theta_m|$ precisely at the slab guided-mode thresholds $h_{\text{GM}}^{\text{TE}_0} = 0.0625\,\mu\text{m}$ and $h_{\text{GM}}^{\text{TM}_0} = 0.1636\,\mu\text{m}$ (for $\Lambda = 2.0\,\mu\text{m}, n_{\max} = 2.0, \lambda = 0.8\,\mu\text{m}$). On a 20-point discrete `geomspace` approximation over $[0.305, 2.97]\,\mu\text{m}$ (5800 K; note $\approx 0.008\text{--}0.010$ quadrature bias vs. exact piecewise `quad` and small $N_z=6$ downward shift, detailed in §3), certified unpolarized bounds rule out beating $50.34^\circ$ with wide margin for, e.g., $\Lambda = 2.0\,\mu\text{m}, n_{\max} \le 2.00, h \le 0.30\,\mu\text{m}$ ($\Theta \le 46.8^\circ$) and $\Lambda = 3.0\,\mu\text{m}, n_{\max} \le 1.50, h \le 0.30\,\mu\text{m}$ ($\Theta \le 45.0^\circ$). All 80 adversarial random TE/TM dielectric RCWA checks pass with zero violations.

2. **Constructive Full-Wave Design (Smooth-Side Self-Collimating TIR Prism-Grating).**
   - Inverting the standard rough-side geometry to an **uncoated, metal-free, smooth-side right-triangle prism array** at ultra-low effective index $n \approx 1.18\text{--}1.22$ and apex angle $\alpha$ just above the critical angle $\theta_c = \arcsin(1/n)$ unlocks a **self-collimating multi-tooth TIR cascade**: sunlight enters the flat front face with $<0.9\%$ normal Fresnel reflection, undergoes lossless 100% TIR on the sloped back face, exits the vertical wall near $+57^\circ$, and rays exiting higher on the wall enter subsequent teeth and step monotonically toward grazing ($+57^\circ \to +69^\circ \to +78^\circ \to +86^\circ$).
   - **Asymptotic Fresnel ray-optics limits** (multi-bounce TE+TM, zero AR, zero metal, lost power $\le 0.0021$): $|\bar{\eta}_x| = 0.8503$ ($\Theta = 58.25^\circ$) at $n = 1.18, \alpha = 58.04^\circ$, and $|\bar{\eta}_x| = 0.83189$ ($\Theta = 56.293^\circ$) at $n = 1.20, \alpha = 58.5^\circ$—surpassing even an **ideal zero-Fresnel-loss** rough-side $n = 3.5$ right prism ($0.7650$).
   - **Full-wave 2D TE+TM RCWA** using real dispersive **nanoporous $\text{SiO}_2$** (Malitson 1965 fused-silica Sellmeier + Lorentz–Lorenz fill fraction $f = 0.469$, $\rho_{\text{eff}} = 1.032\,\text{g/cm}^3$, $n(\lambda) = 1.2118 \to 1.1846$ over $0.30\text{--}3.00\,\mu\text{m}$), $\alpha = 58.5^\circ$, $\Lambda = 30.0\,\mu\text{m}$ ($H = 48.96\,\mu\text{m}$), with sub-Bragg UV staircase refinement ($dz_{\text{UV}} = 0.0941\,\mu\text{m} < \lambda_{\min}/(2n_{\max})$), achieves over $0.305\text{--}2.804\,\mu\text{m}$ (5800 K BB, in-band fraction $0.93909$, unpolarized, energy-conservation residual $\max|A| = 7.9\times 10^{-14}$):
     - **$|\bar{\eta}_x| = 0.78193$ ($\Theta = 51.438^\circ$)** ($\text{TE}: -0.76081$, $\text{TM}: -0.80306$, $\bar{\eta}_z = 0.51224$, $\bar{R} = 1.26\%$, $\bar{T} = 98.74\%$).
     - Exceeds the ideal tilted flat mirror ($0.76980, 50.336^\circ$) by **$+0.01213$ ($+1.10^\circ$)**, a 90%-efficient aluminized CP1 mirror ($0.6928, 43.85^\circ$) by **$+12.9\%$** in transverse force per unit area, and the strongest prior published full-wave design (`arXiv:2610.28942`, Oct 2026, $0.512$ for RCP+LCP over $0.47\text{--}1.67\,\mu\text{m}$) by **$+52.7\%$ ($+20.6^\circ$)**.
   - **Honest verdict (`partial`):** We do not fabricate or measure a physical film; the in-band $\Theta = 51.44^\circ$ exceeds $50.34^\circ$ by $+1.10^\circ$ (not yet "approaching $90^\circ$"; full $[0,\infty)$ zero-outside normalization yields $0.73431$ / $47.25^\circ$); and the required thickness ($H = 48.96\,\mu\text{m}$, mean thickness $\bar{h} = 24.48\,\mu\text{m}$) gives $\sigma = 25.26\,\text{g/m}^2$ ($\text{FOM} = 0.0477$) for nanoporous $\text{SiO}_2$—heavier than a $3\,\mu\text{m}$ aluminized CP1 mirror ($\sigma = 4.62\,\text{g/m}^2$, $\text{FOM} = 0.2309$). Matching the mirror's FOM with this geometry requires an ultralight effective skeleton density $\rho_{\text{eff}} \le 0.213\,\text{g/cm}^3$ at $\Lambda = 30\,\mu\text{m}$ ($0.285\,\text{g/cm}^3$ at $\Lambda = 22\,\mu\text{m}$).

![Bounds and Period Scaling](fig1_bounds_and_scaling.png)

![Spectral Response and Angular Tolerance](fig2_spectrum_and_angular.png)

---

## 1. Problem Formulation and Exact Momentum-Transfer Benchmark

Consider a flat, sun-facing ($z$-normal, $\theta_{\text{inc}} = 0$) 1D-periodic film of period $\Lambda$ along $x$, illuminated by an unpolarized plane wave of vacuum wavelength $\lambda$ ($k_0 = 2\pi/\lambda$) propagating along $+\hat{z}$. For propagating reflected ($R_m^{\text{pol}}$) and transmitted ($T_m^{\text{pol}}$) diffraction orders satisfying $\sin\theta_m = m\lambda/\Lambda$ ($|m\lambda/\Lambda| \le 1$), conservation of photon momentum yields the normalized radiation-pressure efficiency vector $\vec{\eta} = \vec{F}/(I_0 A/c)$ (matching Swartzlander 2022, `arXiv:2206.10052`, and Srivastava et al. 2023, `arXiv:2306.14093`, Eq. (2)):
$$\eta_x^{\text{pol}}(\lambda) = -\sum_{m:\,|m\lambda/\Lambda|\le 1} \bigl(R_m^{\text{pol}}(\lambda) + T_m^{\text{pol}}(\lambda)\bigr)\,\frac{m\lambda}{\Lambda},$$
$$\eta_z^{\text{pol}}(\lambda) = \sum_{m:\,|m\lambda/\Lambda|\le 1}\Bigl[R_m^{\text{pol}}(1 + \cos\theta_m) + T_m^{\text{pol}}(1 - \cos\theta_m)\Bigr] + A^{\text{pol}}(\lambda),$$
with unpolarized average $\eta_x(\lambda) = \tfrac{1}{2}[\eta_x^{\text{TE}}(\lambda) + \eta_x^{\text{TM}}(\lambda)]$ and $\cos\theta_m = \sqrt{1 - (m\lambda/\Lambda)^2}$. Under a normalized blackbody spectrum $w_T(\lambda) = B_\lambda(\lambda, T) / \int_{\lambda_{\min}}^{\lambda_{\max}} B_\lambda(\lambda', T)\,d\lambda'$, the equivalent scattering angle is $\Theta = \arcsin(|\bar{\eta}_x|)$ where $\bar{\eta}_x = \int w_T(\lambda)\eta_x(\lambda)\,d\lambda$.

**Benchmark verification (ideal tilted flat mirror):** Following Swartzlander (2022, `arXiv:2206.10052`), an ideal specular reflector tilted at incidence angle $\theta_i$ gives $\vec{\eta} = 2\cos^2\theta_i(\cos\theta_i\hat{z} - \sin\theta_i\hat{x})$. Maximizing $|\eta_x|$ yields $\sin\theta_i^* = 1/\sqrt{3}$ ($\theta_i^* = 35.26439^\circ$),
$$|\eta_x^*| = \frac{4}{3\sqrt{3}} = 0.76980036, \qquad \Theta^* = \arcsin\!\left(\frac{4}{3\sqrt{3}}\right) = 50.33597^\circ.$$
For a $3\,\mu\text{m}$ aluminized CP1 polyimide sail ($\rho = 1.54\,\text{g/cm}^3$, $\sigma = 4.62\,\text{g/m}^2$, $90\%$ of ideal efficiency per Srivastava et al. 2023 Sec. 4): $|\bar{\eta}_x| = 0.69282$ ($\Theta = 43.854^\circ$) and $\text{FOM} = (\sigma^*/\sigma)\sin\Theta = (1.54/4.62)(0.69282) = 0.23094$, where $\sigma^* = 1.54\,\text{g/m}^2$ matches the critical lightness-number loading $2 I_{\text{sun}}/(c g_\odot) = 1.531\,\text{g/m}^2$ at 1 AU ($I_{\text{sun}} = 1361\,\text{W/m}^2$).

The fraction of Planck blackbody power falling in $[0.3, 3.0]\,\mu\text{m}$ is $0.94638$ ($T = 5800\,\text{K}$), $0.94686$ ($5778\,\text{K}$), and $0.94703$ ($5770.2\,\text{K}$). Because `make_noncommensurate_grid` nudges the upper endpoint $2.96\,\mu\text{m}$ off the $3.0\,\mu\text{m}$ Wood anomaly to $3.0/1.07 = 2.8037\,\mu\text{m}$, the RCWA grid spans $[0.305, 2.8037]\,\mu\text{m}$, which captures fraction $0.93909$ of the 5800 K blackbody (vs. $0.94245$ for $[0.305, 2.96]\,\mu\text{m}$).

---

## 2. Prior-Art Comparison

| Work | Structure / Materials | Band ($\mu$m) | Pol. / Method | Reported $|\bar{\eta}_x|$ | $\Theta$ (deg) | Access |
|---|---|---:|---|---:|---:|---|
| Swartzlander (2022) `arXiv:2206.10052` | Ideal rough-side prism ($n=3.5, \alpha=20^\circ$) | Full BB | Scalar/ideal (no Fresnel or shadow) | $>0.77$ ($\Lambda>4.8\,\mu$m) | $>50.3^\circ$ | Full TeX opened |
| Swakshar et al. (2022) *Opt. Express* **30**, 45279 | Rough-side prism ($n=3.5, \Lambda=2\,\mu$m) | Broadband | Full-wave | Below mirror (front refl. dominates) | — | Search summary |
| Srivastava et al. (2023) `arXiv:2306.14093` | Prism / 2-pillar ($\Lambda=1.5\,\mu$m, incl. $\text{Si}_3\text{N}_4$) | 0.333–1.50 (83%) | Unpol. FDTD (MST + modal) | $0.209$ in-band ($0.174$ full BB) | $12.1^\circ$ ($10.0^\circ$) | Full TeX opened |
| Crum et al. (2025) *Photonics* **12**(10), 972 | Hybrid refl./transm. grating ($n=1.5$) | 0.5–3.0 | FDTD + geo. optics | $\le 0.48$ | $\le 28.7^\circ$ | Search abstract (Akamai blocked curl) |
| Sasanapuri et al. (2026) `arXiv:2610.28942` | 3-layer chiral LC Bragg stack ($n_o=1.7, n_e=1.2, 5.5\,\mu$m) | 0.47–1.67 (69.6%) | RCWA ($M=2$, seq. incoherent) | $0.256$ (RCP); $0.512$ (2-stack) | $30.8^\circ$ (2-stack) | Full TeX opened |
| **This work (`pSiO2_LL_L30`)** | **Uncoated smooth-side TIR prism ($\Lambda=30\,\mu$m, pSiO$_2$)** | **0.305–2.804 (93.9%)** | **Unpol. 2D TE+TM RCWA** | **$0.7819$ ($0.7343$ full BB)** | **$51.44^\circ$ ($47.25^\circ$)** | Full-wave, $|A|\le 7.9\times 10^{-14}$ |

*Note on `arXiv:2610.28942`*: the authors report $\bar{\eta}_x^{(\text{RCP})}=25.6\%$ and $\bar{\eta}_z^{(\text{RCP})}=99.9\%$ in text, while writing $F_z = 0.023\,\text{N}$ (and $F_x = 0.012\,\text{N}$) on $A = 100\,\text{m}^2$. For $I_{\text{sun}} = 1367\,\text{W/m}^2$, $I_{\text{sun}} A/c = 4.560\times 10^{-4}\,\text{N}$, so the printed $F_z = 0.023\,\text{N}$ is $\sim 100\times$ too large for a single polarization (evidently missing a $10^{-2}$ factor relative to $0.00023\,\text{N}$); moreover, the ratio $0.023/0.0456 = 0.504$ (vs. $0.999$ stated in text) reflects a factor-of-2 discrepancy between full-$I_{\text{sun}}$ and per-polarization ($I_{\text{sun}}/2$) normalization. Their stack assumes sequential incoherent layer chaining with $M=2$ and omits inter-layer Fresnel/multiple-reflection coupling.

---

## 3. Rigorous Upper Bounds

### Theorem 1 (Zero-Thickness Electric Metasheet Bound)
*For any passive, linear, time-invariant, nonmagnetic periodic electric metasheet of vanishing thickness ($h/\lambda \to 0$) in vacuum—with arbitrary complex, lossy, or anisotropic surface conductivity tensor $\boldsymbol{\sigma}_s(x)$, any period $\Lambda$, and any normal-incidence polarization—the transverse radiation-pressure efficiency satisfies $|\eta_x(\lambda)| \le \tfrac{1}{2}$ ($\Theta \le 30.0^\circ$).*

**Proof.** Continuity of tangential electric field across $z = 0$ forces the scattered amplitudes in every Bloch order $m$ to be symmetric between reflection and transmission: $\mathbf{t}_m = \delta_{m0}\mathbf{e}_0 + \mathbf{r}_m$ (with $|\mathbf{e}_0| = 1$). Power balance over all propagating orders ($c_m = \cos\theta_m > 0$) gives
$$\sum_{m} c_m \bigl(\|\mathbf{r}_m\|^2 + \|\delta_{m0}\mathbf{e}_0 + \mathbf{r}_m\|^2\bigr) \le 1.$$
Expanding $m = 0$ ($c_0 = 1$) gives $1 + 2\operatorname{Re}(\mathbf{e}_0^\dagger\mathbf{r}_0) + 2\|\mathbf{r}_0\|^2$, so
$$\sum_{m\ne 0} (R_m + T_m) = 2\sum_{m\ne 0} c_m\|\mathbf{r}_m\|^2 \le -2\operatorname{Re}(\mathbf{e}_0^\dagger\mathbf{r}_0) - 2\|\mathbf{r}_0\|^2 = \tfrac{1}{2} - 2\bigl\|\mathbf{r}_0 + \tfrac{1}{2}\mathbf{e}_0\bigr\|^2 \le \tfrac{1}{2},$$
attained uniquely at $\mathbf{r}_0 = -\tfrac{1}{2}\mathbf{e}_0$. Since $|\sin\theta_m| \le 1$ for every propagating order, $|\eta_x(\lambda)| \le \sum_{m\ne 0}(R_m + T_m)|\sin\theta_m| \le \tfrac{1}{2}$. $\square$

### Theorem 2 (Exact Period-Cutoff Solar-Spectrum Bound)
*For any passive $\Lambda$-periodic film (arbitrary thickness, refractive index, metal/dielectric composition, or anisotropy) at normal incidence, $\eta_x(\lambda) = 0$ for all $\lambda > \Lambda$, and $|\eta_x(\lambda)| \le \frac{\lfloor\Lambda/\lambda\rfloor\lambda}{\Lambda}$ for all $\lambda \le \Lambda$.*

Computed in `bounds_qcqp.py` via piecewise Gauss–Kronrod quadrature (`scipy.integrate.quad`) split at every order cutoff $\lambda_k = \Lambda/k$:

| Period $\Lambda$ ($\mu$m) | $|\bar{\eta}_x|$ bound (5800 K, 0.3–3.0 $\mu$m) | $\Theta_{\max}$ (deg) | Full BB (0.3–3.0 only) | Full BB (incl. $[0.05,\infty)$) | 5778 K in-band |
|---:|---:|---:|---:|---:|---:|
| 1.0 | 0.55031 | 33.39 | 0.52081 | 0.54892 | 0.54895 |
| 1.5 | **0.70279** | **44.65** | **0.66510** | **0.69548** | 0.70191 |
| 2.0 | 0.78253 | 51.49 | 0.74057 | 0.77092 | 0.78190 |
| 2.5 | 0.83020 | 56.12 | 0.78569 | 0.81654 | 0.82974 |
| 3.0 | 0.86191 | 59.53 | 0.81569 | 0.84705 | 0.86156 |
| 4.0 | 0.89182 | 63.10 | 0.84400 | 0.88524 | 0.89151 |
| 5.0 | 0.91371 | 66.02 | 0.86472 | 0.90818 | 0.91347 |
| 8.0 | 0.94619 | 71.12 | 0.89546 | 0.94261 | 0.94604 |
| 10.0 | 0.95697 | 73.13 | 0.90566 | 0.95409 | 0.95685 |
| 16.0 | 0.97314 | 76.69 | 0.92097 | 0.97131 | 0.97307 |
| 22.0 | 0.98048 | 78.66 | 0.92791 | 0.97913 | 0.98043 |
| 32.0 | 0.98659 | 80.61 | 0.93369 | 0.98566 | 0.98655 |

This immediately explains why $\Lambda = 1.5\,\mu\text{m}$ optimizations (Srivastava et al. 2023) can never exceed $\Theta = 44.65^\circ$ over $0.3\text{--}3.0\,\mu\text{m}$, and why $\Lambda \ge 2.0\,\mu\text{m}$ (in-band) or $\ge 2.5\,\mu\text{m}$ (full BB) is strictly necessary to surpass the $50.34^\circ$ flat mirror.

### Theorem 3 (Certified Passive QCQP Dual Bounds with Fixed $h, n_{\max}, \Lambda$)
Following Kuang & Miller (2020, *Phys. Rev. Lett.* **125**, 263607, `arXiv:2008.13325`) and Molesky, Chao, & Rodriguez (2020, *Phys. Rev. Research* **2**, 043398), consider any lossless isotropic dielectric $\epsilon(x,z) = 1 + \chi(x,z) \in [1, n_{\max}^2]$ ($\chi_{\max} = n_{\max}^2 - 1$) inside $[0,\Lambda)\times[0,h]$. Expanding $\mathbf{P} = \chi\mathbf{E}$ in Bloch harmonics $e^{imKx}$ ($K = 2\pi/\Lambda$) and $N_z$ orthonormal pulse basis functions along $z$ yields a block-diagonal volume-integral operator $G_0 = \bigoplus_m G_m$ (for TE: scalar $g_m(t) = \frac{i}{2q_m}e^{iq_m|t|}$ with $t=k_0 z$; for TM: 2D dyadic $\mathbb{G}_m = \begin{pmatrix}q_m^2 g_m & i\tilde{k}_x\partial_t g_m\\ i\tilde{k}_x\partial_t g_m & \tilde{k}_x^2 g_m - \delta(t)\end{pmatrix}$). Pointwise passivity/losslessness $\chi_{\max}^{-1}|\mathbf{P}|^2 \le \operatorname{Re}(\mathbf{P}^*\!\cdot\mathbf{E})$ and $\operatorname{Im}(\mathbf{P}^*\!\cdot\mathbf{E}) = 0$, integrated over $x$ at each $z$-slice $j$, gives $2N_z$ Lagrange multipliers $(\alpha_j \ge 0, \beta_j \in \mathbb{R})$ and the convex SDP dual
$$\max \eta_x \le \min_{\alpha\ge 0,\,\beta\in\mathbb{R}}\; \mathbf{b}_0^\dagger \mathbf{A}_0^{-1}\mathbf{b}_0 \quad \text{s.t.}\quad \mathbf{A}_0 \succ 0,\;\; \mathbf{A}_m \succeq 0\;\; (\forall m \le -1),$$
where $\mathbf{A}_m = -\mathbf{Q}_{x,m} + \chi_{\max}^{-1}D_\alpha - \operatorname{Sym}[(D_\alpha - iD_\beta)G_m]$, $\mathbf{Q}_{x,m} = -\tilde{k}_x\operatorname{Asym}(G_m)$, and $\mathbf{b}_0 = \tfrac{1}{2}(D_\alpha - iD_\beta)\mathbf{e}_{\text{inc}}$. Exact grazing Wood anomalies ($|\tilde{k}_x| = 1$) form a measure-zero set in $\lambda$ and are skipped. Note the **critical evanescent-mode condition**: omitting evanescent orders $|m| > M_{\text{prop}}$ yields an invalid *under*-bound whenever a guided mode exists! We therefore include evanescent orders up to $M_{\text{prop}} + M_{\text{ev}}$ ($M_{\text{ev}} = 10\text{--}12$), verify far-evanescent asymptotics at $-(M_{\text{prop}}+20)$ and $-(M_{\text{prop}}+35)$, and certify every bound via explicit `eigvalsh` PSD evaluation (falling back to the exact order-cutoff bound $\max_m|\sin\theta_m|$ whenever uncertified or larger). As $|m|\to\infty$, $g_m(t-t') = \frac{1}{2\kappa_m}e^{-\kappa_m|t-t'|} \to \kappa_m^{-2}\delta(t-t')$ (with $\kappa_m \approx |\tilde{k}_x|$). Thus $G_m^{\text{TE}} \to 0$, and in TM's $(x,z)$ ordering, $G_{xx} = q_m^2 g_m = (1-\tilde{k}_x^2)g_m \to -\delta(t-t')$ and $G_{zz} = \tilde{k}_x^2 g_m - \delta(t-t') \to 0$, so $G_m^{\text{TM}} \to \operatorname{diag}(-I, 0)$ (confirmed numerically in `build_tm_blocks` at $m=-2000, \tilde{k}_x=800$: $\operatorname{diag}(G_{xx})=-0.9958$, $\operatorname{diag}(G_{zz})=-0.0042$). Hence $\mathbf{A}_m \to \chi_{\max}^{-1}D_\alpha$ (TE) and $\mathbf{A}_m \to \operatorname{diag}((\chi_{\max}^{-1}+1)D_\alpha, \chi_{\max}^{-1}D_\alpha)$ (TM), both strictly $\succeq 0$ for $\alpha \ge 0$.

**Guided-mode threshold verification ($\Lambda = 2.0\,\mu\text{m}, n_{\max} = 2.0, \lambda = 0.8\,\mu\text{m}, \max|\sin\theta_m| = 0.800$):** Exact lowest-order even slab waveguide dispersion at the first evanescent order $m^* = -3$ ($n_{\text{eff}} = 1.2$) yields $h_{\text{GM}}^{\text{TE}_0} = 0.0625\,\mu\text{m}$ and $h_{\text{GM}}^{\text{TM}_0} = 0.1636\,\mu\text{m}$. Our certified QCQP dual tracks both thresholds cleanly:

| $h$ ($\mu$m) | Certified TE | Certified TM | Unpol. avg | Regime |
|---:|---:|---:|---:|---|
| 0.010 | 0.0090 | 0.0033 | 0.0061 | Both sub-GM |
| 0.040 | 0.0996 | 0.0450 | 0.0723 | Both sub-GM |
| 0.055 | **0.1471** | 0.0752 | 0.1111 | Below TE$_0$ ($0.0625\,\mu$m) |
| 0.070 | **0.8000** | 0.1065 | 0.4533 | Above TE$_0$, below TM$_0$ |
| 0.150 | 0.8000 | **0.2830** | 0.5415 | Below TM$_0$ ($0.1636\,\mu$m) |
| 0.180 | 0.8000 | **0.8000** | 0.8000 | Both above GM |

**$N_z$ convergence of Theorem 3** ($\Lambda=2.0\,\mu\text{m}, n_{\max}=2.0, \lambda=0.8\,\mu\text{m}$):
- $h=0.05\,\mu\text{m}$, TE: $N_z=4\!: 0.131948$, $6\!: 0.132045$, $8\!: 0.132079$, $12\!: 0.132103$, $16\!: 0.132112$.
- $h=0.15\,\mu\text{m}$, TM: $N_z=4\!: 0.274398$, $6\!: 0.280009$, $8\!: 0.282023$, $12\!: 0.283478$, $16\!: 0.283991$.

**20-point discrete broadband unpolarized upper-bound estimates** (5800 K BB, `geomspace(0.305, 2.97, 20)` with `np.gradient` trapezoidal weights, $N_z = 6, M_{\text{ev}} = 10$; *caveats below*):

| $\Lambda$ ($\mu$m) | $n_{\max}$ | $h=0.03\,\mu$m | $h=0.05\,\mu$m | $h=0.08\,\mu$m | $h=0.12\,\mu$m | $h=0.20\,\mu$m | $h=0.30\,\mu$m |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 2.0 | 1.20 | 0.0045 ($0.3^\circ$) | 0.0113 ($0.7^\circ$) | 0.0400 ($2.3^\circ$) | 0.1014 ($5.8^\circ$) | 0.1667 ($9.6^\circ$) | 0.3176 ($18.5^\circ$) |
| 2.0 | 1.50 | 0.0406 ($2.3^\circ$) | 0.1089 ($6.3^\circ$) | 0.2588 ($15.0^\circ$) | 0.3378 ($19.7^\circ$) | 0.5481 ($33.2^\circ$) | 0.6356 ($39.5^\circ$) |
| 2.0 | 2.00 | 0.2212 ($12.8^\circ$) | 0.3116 ($18.2^\circ$) | 0.4762 ($28.4^\circ$) | 0.5993 ($36.8^\circ$) | 0.6817 ($43.0^\circ$) | 0.7293 ($46.8^\circ$) |
| 2.0 | 2.40 | 0.2946 ($17.1^\circ$) | 0.4194 ($24.8^\circ$) | 0.5913 ($36.3^\circ$) | 0.6556 ($41.0^\circ$) | 0.7342 ($47.2^\circ$) | 0.7568 ($49.2^\circ$)$^\dagger$ |
| 3.0 | 1.20 | 0.0045 ($0.3^\circ$) | 0.0228 ($1.3^\circ$) | 0.0918 ($5.3^\circ$) | 0.2191 ($12.7^\circ$) | 0.3067 ($17.9^\circ$) | 0.4063 ($24.0^\circ$) |
| 3.0 | 1.50 | 0.1029 ($5.9^\circ$) | 0.2384 ($13.8^\circ$) | 0.3530 ($20.7^\circ$) | 0.4647 ($27.7^\circ$) | 0.6610 ($41.4^\circ$) | 0.7075 ($45.0^\circ$) |
| 3.0 | 2.00 | 0.2466 ($14.3^\circ$) | 0.4011 ($23.7^\circ$) | 0.5701 ($34.8^\circ$) | 0.6711 ($42.2^\circ$) | 0.7609 ($49.5^\circ$)$^\dagger$ | 0.8077 ($53.9^\circ$) |
| 3.0 | 2.40 | 0.3499 ($20.5^\circ$) | 0.5129 ($30.9^\circ$) | 0.6595 ($41.3^\circ$) | 0.7352 ($47.3^\circ$) | 0.7995 ($53.1^\circ$) | 0.8288 ($56.0^\circ$) |

*Quadrature, discretization, and solver-fallback caveats:* (i) Applying `dw = np.gradient(lams_b)` on a 20-point `geomspace(0.305, 2.97, 20)` grid without cutoff splitting biases the Planck weights (`[0.3, 0.5]` $\mu$m gets $0.2681$ vs. exact $0.2303$; `[0.8, 1.2]` $\mu$m gets $0.1968$ vs. exact $0.2332$), underestimating the exact Theorem 2 ceiling by $-0.01014$ at $\Lambda=2.0\,\mu$m ($0.77238$ vs. $0.78253$) and $-0.00845$ at $\Lambda=3.0\,\mu$m ($0.85345$ vs. $0.86191$). (ii) $N_z = 6$ converges slightly from below (e.g., TM $h=0.15$: $0.2744 \to 0.2840$ over $N_z = 4 \to 16$; independent check at $(2.0, 2.4, 0.30)$ shifts $+0.00031$ at $N_z=10, M_{\text{ev}}=20$). (iii) Accordingly, the two borderline cells marked $^\dagger$—$(\Lambda=2.0, n\le 2.40, h\le 0.30)$ ($\approx 50.1^\circ$ after bias) and $(\Lambda=3.0, n\le 2.00, h\le 0.20)$ ($\approx 50.3^\circ$ after bias)—should **not** be read as strictly excluding $50.34^\circ$; cells with wide margin such as $(\Lambda=3.0, n\le 1.50, h\le 0.30)$ ($45.0^\circ$) and $(\Lambda=2.0, n\le 2.00, h\le 0.30)$ ($46.8^\circ$) remain decisively below $50.34^\circ$. (iv) At $(\Lambda=2.0, n=2.40, h=0.30)$, `cutoff_uncert` fallback triggered on 6 TE / 1 TM wavelength points, safely reverting to the exact order-cutoff bound $\max_m|\sin\theta_m|$.

*Consistency check:* Across 40 random asymmetric 3-segment lossless dielectric gratings (80 TE/TM cases, $\Lambda \in \{1.5, 2.0, 2.5\}\,\mu\text{m}$, $\lambda \in [0.5, 1.8]\,\mu\text{m}$, $n_{\max} \in \{1.5, 2.0, 2.4\}$, $h \in \{0.02, 0.04, 0.08, 0.15\}\,\mu\text{m}$), `bounds_qcqp.py` recorded **0 violations** against full-wave RCWA. Note: this single-frequency bound applies to lossless dielectrics; it does not constrain metallic films, and at thicker $h$ ($>0.3\,\mu\text{m}$) multi-frequency / broadband sum-rule constraints would be needed to tighten beyond Theorem 2.

---

## 4. Physical Mechanism & Multi-Bounce Ray-Optics Ceiling

Prior transmission-sail designs illuminated **rough-side** right prisms (`arXiv:2206.10052`, `arXiv:2306.14093`), which suffer severe front-surface Fresnel reflections opposing the transverse thrust and steep-facet shadowing. Exact multi-bounce TE+TM Fresnel ray tracing (`ray_optics.py`, lost power $\le 0.0021$) reveals why rough-side right prisms fail even with ideal zero-reflection coatings, whereas **uncoated smooth-side right prisms** with ultra-low refractive index $n \approx 1.14\text{--}1.25$ break the $50.34^\circ$ barrier:

- **Mechanism (self-collimating TIR cascade):** In a smooth-side right prism with vertices $(0,0), (\Lambda,0), (\Lambda, H)$ ($H = \Lambda\tan\alpha$, sunlight along $+\hat{z}$):
  1. Normal entry through the flat face incurs only $R_0 = ((n-1)/(n+1))^2 = 0.83\%$ ($n=1.20$) or $0.68\%$ ($n=1.18$).
  2. When $\alpha > \theta_c = \arcsin(1/n)$ ($56.44^\circ$ at $n=1.20$, $57.94^\circ$ at $n=1.18$), the ray undergoes **100% lossless TIR** on the sloped face (no metal, no absorption) and travels at angle $2\alpha$ from $+\hat{z}$ ($117^\circ$ at $\alpha = 58.5^\circ$).
  3. It hits the vertical wall at incidence angle $2\alpha - 90^\circ = 27^\circ$ ($<\theta_c$) and refracts into vacuum at angle $\theta_1 = \arccos(-n\cos 2\alpha) = 56.99^\circ$ from $+\hat{z}$ (only $\sim 1\%$ Fresnel loss).
  4. Rays exiting near the upper portion of the vertical wall intercept the next tooth's sloped face from air, refract toward the steeper slope normal, exit its vertical wall at $\approx 69^\circ$, and continue cascading monotonically toward grazing ($\approx 57^\circ \to 69^\circ \to 78^\circ \to 86^\circ$). For $n=1.20, \alpha=58.5^\circ$, exact ray tracing yields $|\bar{\eta}_x| = 0.83189$ ($\Theta = 56.293^\circ$, TE $-0.80466$, TM $-0.85911$, $\bar{\eta}_z = 0.56391$, lost $1.24\times 10^{-3}$), with power weights $56.8\%$ at $+57^\circ$, $23.5\%$ at $+69^\circ$, $10.6\%$ at $+78^\circ$, and $3.2\%$ at $+86^\circ$.

| Geometry (unpolarized Fresnel ray optics) | $n=1.14$ | $n=1.18$ | $n=1.20$ | $n=1.25$ | $n=1.29$ | $n=1.38$ | $n=1.50$ | $n=2.00$ | $n=2.40$ | $n=3.50$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **Smooth-side right prism, uncoated** | **0.7910** ($52.3^\circ$) | **0.8503** ($58.3^\circ$) | **0.8320** ($56.3^\circ$) | **0.7843** ($51.7^\circ$) | 0.6947 ($44.0^\circ$) | 0.5968 ($36.6^\circ$) | 0.4208 ($24.9^\circ$) | — | — | — |
| Rough-side right prism, uncoated | — | — | — | — | — | — | 0.2266 | 0.2908 | 0.2942 | 0.1890 |
| Rough-side right prism, ideal AR (all faces) | — | — | — | — | — | — | 0.2427 | 0.3905 | 0.5063 | 0.7650 |

*(Note: Exploratory checks of immersed back-mirrored sawtooth gratings with graded-index AR and metallic proxy $\epsilon_m = -100+i$ gave only $0.38\text{--}0.48$ in full-wave RCWA due to sharp-corner TM SPP absorption $A \approx 17\%$; AR-coated $n=2.0$ smooth-side $\text{Si}_3\text{N}_4$ prisms at $\alpha \approx 29^\circ$ gave $0.22\text{--}0.39$ due to grazing exit Fresnel reflections on the uncoated bottom face.)*

---

## 5. Full-Wave 2D TE+TM RCWA Design and Verification

### 5.1 Material Model
We model **nanoporous fused silica ($\text{pSiO}_2$)** using Malitson's (1965, *J. Opt. Soc. Am.* **55**, 1205) Sellmeier equation (valid $0.21\text{--}3.71\,\mu\text{m}$),
$$n_{\text{SiO}_2}^2(\lambda) - 1 = \frac{0.6961663\lambda^2}{\lambda^2 - 0.0684043^2} + \frac{0.4079426\lambda^2}{\lambda^2 - 0.1162414^2} + \frac{0.8974794\lambda^2}{\lambda^2 - 9.896161^2},$$
combined with the **Lorentz–Lorenz** effective medium relation $(n^2-1)/(n^2+2) = f\,(n_{\text{SiO}_2}^2-1)/(n_{\text{SiO}_2}^2+2)$ at solid fill fraction $f = 0.469$ (porosity $53.1\%$, $\rho_{\text{eff}} = 0.469 \times 2.20 = 1.032\,\text{g/cm}^3$; pores $d_{\text{pore}} \le 5\text{--}10\,\text{nm}$ required so Rayleigh scattering over the $\sim 60\,\mu\text{m}$ optical path stays $\le 0.4\text{--}2.8\%$ at $0.35\,\mu\text{m}$ and $\le 0.1\text{--}0.7\%$ at $0.50\,\mu\text{m}$, vs. $21\text{--}54\%$ at $0.35\,\mu\text{m}$ if $d_{\text{pore}} = 20\text{--}30\,\text{nm}$). Across the full decade $0.30\text{--}3.00\,\mu\text{m}$, $n_{\text{pSiO}_2}$ varies by only $0.027$: $1.2118$ ($0.30\,\mu\text{m}$), $1.2018$ ($0.50\,\mu\text{m}$), $1.1982$ ($0.80\,\mu\text{m}$), $1.1948$ ($1.50\,\mu\text{m}$), $1.1846$ ($3.00\,\mu\text{m}$). We cross-check sensitivity against **Bruggeman** mixing ($f = 0.453$, $\rho_{\text{eff}} = 1.00\,\text{g/cm}^3$) and **nanoporous $\text{Si}_3\text{N}_4$** via Luke et al. (2015, *Opt. Lett.* **40**, 4823; Eq. quoted verbatim in `arXiv:2306.14093`, $f = 0.252$, $\rho_{\text{eff}} = 0.80\,\text{g/cm}^3$).

### 5.2 RCWA Solver Validation (`rcwa_solver.py`)
Our standalone Redheffer S-matrix solver implements Li's inverse factorization rule for TM and Cholesky-reduced Hermitian `eigh` for lossless layers (general `eig` fallback for lossy media). Built-in tests pass to machine precision: (1) oblique single-interface Fresnel TE/TM ($n=1.5, \theta_i=37^\circ$): error $<10^{-13}$; (2) lossy metallic slab Airy formula ($\epsilon=-15+0.5i, d=0.05\,\mu\text{m}$): error $<10^{-13}$; (3) oblique dielectric slab Airy formula ($\epsilon=2.4^2, d=0.7\,\mu\text{m}, \theta_i=42^\circ$): error $<10^{-13}$; (4) asymmetric 3-segment grating: fast Hermitian vs. general eigensolver agree to $<10^{-12}$, mirror flip $x\to 1-x$ reverses $\eta_x$ and preserves $\eta_z$ to $<10^{-12}$, and lossless $|A| = |1-R-T| < 10^{-13}$.

### 5.3 Period Scaling and Champion Performance ($0.305\text{--}2.804\,\mu\text{m}$)
All prism designs are **uncoated, metal-free, smooth-side right triangles** ($H = \Lambda\tan\alpha$, discretized into uniform horizontal slices; no substrate added—a thin carrier membrane would add mass and minor Fresnel loss).

- **Period scaling** ($n=1.20, \alpha=58.5^\circ$, 10 non-commensurate wavelengths $0.31\text{--}2.85\,\mu\text{m}$):
  $\Lambda = 1.5\,\mu\text{m}\!: 0.2903$ ($16.9^\circ$); $2.0\!: 0.3580$ ($21.0^\circ$); $3.0\!: 0.4824$ ($28.8^\circ$); $4.0\!: 0.5524$ ($33.5^\circ$); $6.0\!: 0.6488$ ($40.5^\circ$); $8.0\!: 0.6665$ ($41.8^\circ$); $12.0\!: 0.7204$ ($46.1^\circ$); $16.0\!: 0.7573$ ($49.2^\circ$); $22.0\!: 0.7796$ ($51.2^\circ$); $30.0\!: 0.7871$ ($51.9^\circ$).
- **Subwavelength 3-level blazed baselines** (for contrast): $\text{Si}_3\text{N}_4$ ($h=0.5\text{--}1.0\,\mu\text{m}, \Lambda=2\text{--}3\,\mu\text{m}$) gives only $|\bar{\eta}_x|=0.035\text{--}0.042$ ($2.0^\circ\text{--}2.4^\circ$); $\text{SiO}_2$ ($h=2.0\,\mu\text{m}, \Lambda=3.0\,\mu\text{m}$) gives $0.0549$ ($3.1^\circ$).
- **Direct diffraction-order confirmation of the TIR cascade** (`pSiO2_LL_L22`, $\lambda=0.563\,\mu\text{m}$, $N_{\text{lay}}=260, M=48$): the dominant RCWA transmitted orders reproduce the multi-bounce ray-optics histogram directly: $m=+33$ ($+57.62^\circ$, $T=52.19\%$), $m=+36,+37$ ($+67.11^\circ,+71.24^\circ$, sum $T=25.51\%$), $m=+38$ ($+76.52^\circ$, $T=4.64\%$), $m=+39$ ($+86.42^\circ$, $T=1.24\%$), and specular normal reflection $m=0$ ($R=0.82\%$ vs. analytic $0.826\%$).

**Broadband champion summary** ($0.305\text{--}2.804\,\mu\text{m}$, 5800 K BB, in-band fraction $0.93909$, log-trapezoidal quadrature):

| Design | $\Lambda$ ($\mu$m) | $\alpha$ (deg) | $H$ ($\mu$m) | $N_\lambda$ | $|\bar{\eta}_x|$ (5800 K) | $\Theta$ (deg) | TE / TM | $\bar{R}$ / $\bar{T}$ | $\max|A|$ | Full BB (zero out.) | 5778 K / 5770.2 K |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `pSiO2_LL_L30` (**sub-Bragg UV**) | **30.0** | **58.5** | **48.96** | **12** | **0.78193** | **51.438** | **$-0.7608 / -0.8031$** | **1.26% / 98.74%** | $7.9\times 10^{-14}$ | 0.73431 ($47.25^\circ$) | 0.78182 / 0.78178 |
| `pSiO2_LL_L30` (base $N=320$) | 30.0 | 58.5 | 48.96 | 12 | 0.77653 | 50.944 | $-0.7553 / -0.7977$ | 1.95% / 98.05% | $4.1\times 10^{-14}$ | 0.72924 ($46.82^\circ$) | 0.77648 / 0.77647 |
| `pSiO2_LL_L30_highM` ($M\le 118$) | 30.0 | 58.5 | 48.96 | 12 | 0.77768 | 51.049 | $-0.7579 / -0.7975$ | — | $8.3\times 10^{-14}$ | — | — |
| `pSiO2_LL_L22` (**sub-Bragg UV**) | 22.0 | 58.5 | 35.90 | 16 | 0.76630 | 50.023 | $-0.7528 / -0.7798$ | 1.19% / 98.81% | $2.3\times 10^{-14}$ | 0.71963 ($46.02^\circ$) | 0.76613 / 0.76607 |
| `pSiO2_LL_L22` (base $N=260$) | 22.0 | 58.5 | 35.90 | 16 | 0.76300 | 49.729 | $-0.7491 / -0.7769$ | 1.49% / 98.51% | $2.1\times 10^{-14}$ | 0.71653 ($45.77^\circ$) | 0.76287 / 0.76283 |
| `pSiO2_Brug_L22` (Bruggeman) | 22.0 | 58.5 | 35.90 | 12 | 0.75758 | 49.252 | $-0.7423 / -0.7728$ | 2.00% / 98.00% | $4.3\times 10^{-14}$ | 0.71144 ($45.35^\circ$) | 0.75753 / 0.75752 |
| `pSi3N4_LL_L22` (Luke 2015) | 22.0 | 58.5 | 35.90 | 12 | 0.75602 | 49.115 | $-0.7378 / -0.7742$ | 2.21% / 97.79% | $3.1\times 10^{-14}$ | 0.70997 ($45.23^\circ$) | 0.75594 / 0.75591 |
| `n120_L22` (const. $n=1.20$) | 22.0 | 58.5 | 35.90 | 12 | 0.76043 | 49.502 | $-0.7439 / -0.7769$ | 2.11% / 97.89% | $4.5\times 10^{-14}$ | 0.71411 ($45.57^\circ$) | 0.76038 / 0.76036 |
| `pSiO2_n118_L30` ($f=0.425$) | 30.0 | 58.2 | 48.38 | 10 | 0.72495 | 46.465 | $-0.7214 / -0.7285$ | 0.97% / 99.03% | $2.5\times 10^{-14}$ | 0.67881 ($42.75^\circ$) | 0.72461 / 0.72450 |

*(Notice why `pSiO2_n118_L30` trails `n=1.20` at $\Lambda=30\,\mu\text{m}$ despite its higher ray-optics limit $0.8503$ vs. $0.8319$: $\alpha=58.2^\circ$ sits only $0.26^\circ$ above $\theta_c = 57.94^\circ$, so diffractive angular spread leaks energy via frustrated TIR at finite $\Lambda/\lambda$; `n=1.20` at $\alpha=58.5^\circ$ maintains a $2.06^\circ$ margin above $\theta_c = 56.44^\circ$.)*

**Sub-Bragg UV staircase refinement (`fix_uv_bragg.py`):** In base runs ($dz = 0.138\,\mu\text{m}$ for $L=22$, $0.153\,\mu\text{m}$ for $L=30$), the artificial first-order staircase Bragg condition $\lambda = 2n\,dz$ ($0.333\,\mu\text{m}$ and $0.370\,\mu\text{m}$) caused spurious back-reflection spikes ($R = 5.5\text{--}9.6\%$) in the UV. Refining the UV points ($\lambda \le 0.47\,\mu\text{m}$) to sub-Bragg spacing $dz < \lambda_{\min}/(2n_{\max}) = 0.126\,\mu\text{m}$ ($N_{\text{lay}}=385, dz=0.0932\,\mu\text{m}$ for $L=22$; $N_{\text{lay}}=520, dz=0.0941\,\mu\text{m}$ for $L=30$) eliminates the artifact completely: for `pSiO2_LL_L30`, $R(0.3686\,\mu\text{m})$ drops $0.0958 \to 0.0209$ ($|\eta_x|: 0.73854 \to 0.79911$), $R(0.3050\,\mu\text{m})$ drops $0.0707 \to 0.0337$ ($|\eta_x|: 0.74492 \to 0.77510$), while $0.4591\,\mu\text{m}$ is invariant ($R: 0.0099 \to 0.0099$, $|\eta_x|: 0.81201 \to 0.81052$), raising the broadband average from $0.77653$ ($50.944^\circ$) to **$0.78193$ ($51.438^\circ$)** and reducing $\bar{R}$ from $1.95\%$ to $1.26\%$.

### 5.4 Three-Axis Convergence and Solar Angular Tolerance

1. **Fourier order $M$ (`pSiO2_LL_L22`, $N_{\text{lay}}=260$; `pSiO2_LL_L30` checks):**
   - $L=22\,\mu\text{m}$, $\lambda = 0.373\,\mu\text{m}$ ($M_0=59$): $M_0+0\!: -0.80039$, $+4\!: -0.77538$, $+8\!: -0.79806$, $+14\!: -0.80170$, $+22\!: -0.80551$.
   - $L=22\,\mu\text{m}$, $\lambda = 0.563\,\mu\text{m}$ ($M_0=40$): $M_0+0\!: -0.79972$, $+4\!: -0.79895$, $+8\!: -0.80889$, $+14\!: -0.80782$, $+22\!: -0.80895$ ($\Delta = 0.0011$).
   - $L=22\,\mu\text{m}$, $\lambda = 0.883\,\mu\text{m}$ ($M_0=25$, close to $m=25$ grazing): $M_0+0\!: -0.77619$, $+4\!: -0.73943$, $+8\!: -0.75702$, $+14\!: -0.75256$, $+22\!: -0.74518$ ($\Delta = 0.0074$ from $+14$ to $+22$).
   - $L=22\,\mu\text{m}$, $\lambda = 1.491\,\mu\text{m}$ ($M_0=15$): $+4\!: -0.75477$, $+8\!: -0.75413$, $+14\!: -0.75431$, $+22\!: -0.75436$ ($\Delta = 5\times 10^{-5}$).
   - $L=22\,\mu\text{m}$, $\lambda = 2.411\,\mu\text{m}$ ($M_0=10$): $+8\!: -0.67648$, $+14\!: -0.67686$, $+22\!: -0.67697$ ($\Delta = 1\times 10^{-4}$).
   - $L=30\,\mu\text{m}$ (`data/design_summary.json["convergence_L30_check"]`, $N_{\text{lay}}=320$): at $\lambda = 0.563\,\mu\text{m}$, $M=60 \to 70$ shifts $-0.79586 \to -0.80868$ ($\Delta = +0.0128$); at $\lambda = 0.883\,\mu\text{m}$, $M=40 \to 50$ shifts $-0.76124 \to -0.73635$ ($\Delta = -0.0249$).
   - **Important per-wavelength truncation note for `pSiO2_LL_L30`:** All 6 shortest wavelengths ($0.3050\text{--}0.8487\,\mu\text{m}$) in the base/UV-refined run had $M < M_{\text{in}} = \lceil nL/\lambda\rceil$ (e.g., $105 < 120$ at $0.3050\,\mu\text{m}$, $88 < 99$ at $0.3686\,\mu\text{m}$, $59 < 64$ at $0.5669\,\mu\text{m}$), causing individual wavelength swings up to $\pm 0.035$ when raised above $M_{\text{in}}$ (per independent `verifier-2` audit: $0.3050\,\mu\text{m}$ moves $0.77510 \to 0.81003$, $R: 0.0337 \to 0.0148$; $0.5669\,\mu\text{m}$ moves $0.80300 \to 0.79273$ at $M=110$; $1.5926\,\mu\text{m}$ moves $0.72311 \to 0.69070$ at $M=50$). These signed swings largely cancel in the spectrum average: `verifier-2`'s uniform $N_{\text{lay}}=520, M=\lceil nL/\lambda\rceil + 12$ recomputation yields $|\bar{\eta}_x| = 0.78204$ ($\Theta = 51.448^\circ, \bar{R}=1.21\%$), within $0.00011$ of our $0.78193$ ($51.438^\circ$), and a shifted 16-point grid yields $0.78419$ ($51.646^\circ$).
   - Note also `highM_audit.json` (`pSiO2_LL_L30_highM`: $0.77768$ vs. base $0.77653$, $\Delta = +0.00115$) ran at $N_{\text{lay}} = 320$ (so it retained the artificial $0.3686\,\mu\text{m}$ Bragg spike $R=0.0875$) and had $M_{\text{cap}} = 118 < 120$ at $\lambda = 0.3050\,\mu\text{m}$.
2. **Staircase discretization $N_{\text{lay}}$ (`pSiO2_LL_L22`):**
   - $\lambda = 0.373\,\mu\text{m}$: $N=260\!: -0.79806 \to 380\!: -0.79526$ ($\Delta = 0.0028$).
   - $\lambda = 0.563\,\mu\text{m}$: $N=200\!: -0.80920 \to 260\!: -0.80889 \to 380\!: -0.80861$ ($\Delta = 2.8\times 10^{-4}$).
   - $\lambda = 0.883\,\mu\text{m}$: $N=260\!: -0.75702 \to 380\!: -0.75685$ ($\Delta = 1.7\times 10^{-4}$).
   - $\lambda = 1.491\,\mu\text{m}$: $N=260\!: -0.75413 \to 380\!: -0.75423$ ($\Delta = 9.6\times 10^{-5}$).
   - $L=30\,\mu\text{m}$, $\lambda=0.563\,\mu\text{m}$ ($M=60$): $N=320\!: -0.79586 \to 440\!: -0.79496$ ($\Delta = 9\times 10^{-4}$); $\lambda=0.883\,\mu\text{m}$ ($M=40$): $N=320\!: -0.76124 \to 440\!: -0.76077$ ($\Delta = 4.7\times 10^{-4}$).
3. **Wavelength quadrature $N_\lambda$ (`pSiO2_LL_L22`, $N_{\text{lay}}=200$):**
   $N_\lambda = 8\!: 0.75505$ ($49.029^\circ$); $12\!: 0.75180$ ($48.747^\circ$); $16\!: 0.75585$ ($49.100^\circ$); $24\!: 0.75575$ ($49.091^\circ$); $32\!: 0.75522$ ($49.044^\circ$)—converged to $\pm 0.0005$ ($\pm 0.05^\circ$).
4. **Solar-disk incidence tolerance (`pSiO2_LL_L22`, 10 $\lambda$):** Across the full $\pm 0.265^\circ$ solar disk at 1 AU, $|\bar{\eta}_x|$ varies smoothly between $0.7633$ ($+0.265^\circ$) and $0.7691$ ($0^\circ$), peaking slightly at $\theta_{\text{inc}} = -0.5^\circ$ ($0.7736, 50.68^\circ$), and remains above $0.7174$ ($45.84^\circ$) out to $\pm 2.0^\circ$.

---

## 6. Areal Density, Figure of Merit, and Open Gaps

Using the triangular unit-cell mean thickness $\bar{h} = H/2 = \tfrac{1}{2}\Lambda\tan 58.5^\circ$ and Swartzlander's $\text{FOM} = (\sigma^*/\sigma)\sin\Theta$ ($\sigma^* = 1.54\,\text{g/m}^2$):

| Film | $\Lambda$ ($\mu$m) | $\bar{h}$ ($\mu$m) | $\rho_{\text{eff}}$ ($\text{g/cm}^3$) | $\sigma$ ($\text{g/m}^2$) | $\sin\Theta$ | FOM |
|---|---:|---:|---:|---:|---:|---:|
| `pSiO2_LL_L30` (sub-Bragg UV) | 30.0 | 24.48 | 1.032 | 25.26 | **0.7819** | 0.0477 |
| `pSiO2_LL_L22` (sub-Bragg UV) | 22.0 | 17.95 | 1.032 | 18.52 | 0.7663 | 0.0637 |
| `pSi3N4_LL_L22` (Luke 2015) | 22.0 | 17.95 | 0.799 | 14.34 | 0.7560 | 0.0812 |
| Porous CP1 est. ($n_s=1.57, f=0.390$) | 30.0 | 24.48 | 0.601 | 14.71 | 0.7819* | 0.0819 |
| 3 $\mu$m Al/CP1 mirror ref. (90%) | — | 3.00 | 1.540 | 4.62 | 0.6928 | **0.2309** |

*(\*Assumes dispersion comparable to $n \approx 1.20$; CP1 Sellmeier data across $0.3\text{--}3.0\,\mu\text{m}$ were not independently tabulated.)*

**Remaining gaps (why `verdict = "partial"`):**
1. **No fabrication or measurement:** All results are theoretical and numerical (2D TE+TM RCWA and multi-bounce ray tracing).
2. **Areal density / FOM:** Because the self-collimating TIR prism needs $\Lambda \gtrsim 22\text{--}30\,\mu\text{m}$ and $\alpha \approx 58.5^\circ$ ($H \approx 36\text{--}49\,\mu\text{m}$), nanoporous $\text{SiO}_2$ ($\rho_{\text{eff}} = 1.03\,\text{g/cm}^3$) gives $\text{FOM} = 0.048\text{--}0.064$, below a $3\,\mu\text{m}$ aluminized CP1 mirror ($\text{FOM} = 0.231$). Matching the mirror's FOM requires $\rho_{\text{eff}} \le 0.213\,\text{g/cm}^3$ at $\Lambda = 30\,\mu\text{m}$ ($0.285\,\text{g/cm}^3$ at $\Lambda = 22\,\mu\text{m}$) without sacrificing structural rigidity or pore subwavelength homogeneity.
3. **Distance to $90^\circ$ and material idealizations:** Uncoated right prisms peak at $\Theta = 58.25^\circ$ ($n=1.18$) in ray optics and reach $51.44^\circ$ in-band ($47.25^\circ$ full-BB zero-outside) at $\Lambda = 30\,\mu\text{m}$ in full-wave RCWA. Approaching $90^\circ$ remains open. Effects excluded from simulation include Rayleigh/Mie pore scattering (requiring $d_{\text{pore}} \le 5\text{--}10\,\text{nm}$ so turbidity loss over $L_{\text{opt}} \sim 60\,\mu\text{m}$ stays $\le 0.4\text{--}2.8\%$ at $0.35\,\mu\text{m}$ and $\le 0.1\text{--}0.7\%$ at $0.50\,\mu\text{m}$, rather than $21\text{--}54\%$ at $0.35\,\mu\text{m}$ for $d_{\text{pore}}=20\text{--}30\,\text{nm}$), weak OH absorption near $2.7\,\mu\text{m}$ in sol-gel silica, UV cut-off of polymer/$\text{Si}_3\text{N}_4$ skeletons, edge rounding of the $58.5^\circ$ apex/vertical wall, any supporting base substrate, 3D pore anisotropy, and thermal/mechanical deformation in space.

---

## 7. Reproduction Commands

From `submission/PC-001212/` (with `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1`):

```bash
python3 rcwa_solver.py          # analytic Fresnel, Airy, Hermitian==general, mirror symmetry checks
python3 ray_optics.py           # -> data/ray_optics_summary.json (~25 s)
python3 bounds_qcqp.py          # -> data/bounds_summary.json (Thm. 2, Thm. 3, 80 adversarial RCWA checks)
python3 design_and_converge.py  # -> data/design_summary.json (scaling, spectra, 3-axis convergence, FOM)
python3 fix_uv_bragg.py         # -> data/uv_subbragg_fix.json (sub-Bragg UV refinement, dz < 0.095 um)
python3 make_figures.py         # -> fig1_bounds_and_scaling.png, fig2_spectrum_and_angular.png
```

## 8. References

1. G. A. Swartzlander, Jr., "Theory of radiation pressure on a diffractive solar sail," *J. Opt. Soc. Am. B* **39**(9), 2556–2563 (2022), `doi:10.1364/JOSAB.468588`, [`arXiv:2206.10052`](https://arxiv.org/abs/2206.10052) (full TeX opened).
2. A. S. Swakshar, S. M. Kim, and G. A. Swartzlander, Jr., "Broadband radiation pressure on a small period diffractive film," *Opt. Express* **30**(25), 45279–45287 (2022) (search summary only).
3. G. Volpe et al., "Roadmap for optical tweezers," *J. Phys. Photonics* **5**, 022501 (2023), `doi:10.1088/2515-7647/acb57b` (search summary only).
4. P. R. Srivastava, R. M. Crum, and G. A. Swartzlander, Jr., "Broadband Diffractive Solar Sail," [`arXiv:2306.14093`](https://arxiv.org/abs/2306.14093) (2023) (full TeX opened).
5. R. M. Crum, P. R. Srivastava, Q. X. Wang, T. R. M. Sales, and G. A. Swartzlander, Jr., "Hybrid Reflection/Transmission Diffraction Grating Solar Sail," *Photonics* **12**(10), 972 (2025), `doi:10.3390/photonics12100972` (MDPI returned Access Denied to `curl`; search-result abstract only).
6. S. K. Sasanapuri, X. Shan, and G. A. Swartzlander, Jr., "Optimized Bragg Grating Liquid Crystal Solar Sail," [`arXiv:2610.28942`](https://arxiv.org/abs/2610.28942) (Oct 2026) (full TeX opened).
7. Z. Kuang and O. D. Miller, "Computational Bounds to Light–Matter Interactions via Local Conservation Laws," *Phys. Rev. Lett.* **125**, 263607 (2020), [`arXiv:2008.13325`](https://arxiv.org/abs/2008.13325) (method citation).
8. S. Molesky, P. Chao, and A. W. Rodriguez, "Hierarchical mean-field operator bounds on electromagnetic scattering," *Phys. Rev. Research* **2**, 043398 (2020), `doi:10.1103/PhysRevResearch.2.043398` (method citation).
9. I. H. Malitson, "Interspecimen Comparison of the Refractive Index of Fused Silica," *J. Opt. Soc. Am.* **55**(10), 1205–1209 (1965) (Sellmeier coefficients verified via refractiveindex.info snippet).
10. K. Luke, Y. Okawachi, M. R. E. Lamont, A. L. Gaeta, and M. Lipson, "Broadband mid-infrared frequency comb generation in a $\text{Si}_3\text{N}_4$ microresonator," *Opt. Lett.* **40**(21), 4823–4826 (2015) (Sellmeier quoted verbatim in `arXiv:2306.14093`).
11. M. J. Dodge, "Refractive properties of magnesium fluoride," *Appl. Opt.* **23**(12), 1980–1984 (1984) (coefficients verified via refractiveindex.info snippet; used in material survey).
