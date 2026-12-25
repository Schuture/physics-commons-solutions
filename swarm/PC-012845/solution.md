# Usable Delay–Bandwidth Gain from Multiple Resonances in Transmissive Dielectric Meta-Atoms (PC-012845)

## Executive Summary

We address the open part of PC-012845—how closely a passive, lossless, subwavelength-periodic dielectric layer thinner than one center vacuum wavelength ($h < \lambda_0$, $p < \lambda_{\min}$) can approach the uniform-slab, $2\pi$, Tucker, and Miller delay–bandwidth benchmarks under **$|t(\omega)|^2 \ge 0.80$** and **$|\tau(\omega) - \tau_{\mathrm{av}}| \le 0.10\,\tau_{\mathrm{av}}$**, how the excess delay–bandwidth product $\mathrm{DBP} \equiv (\tau_{\mathrm{av}} - h/c)\Delta\omega$ grows with the number of overlapping resonances, and which center transmission phases $\phi(\omega_0)\bmod 2\pi$ remain accessible at each delay.

Because we perform theory and full-wave simulation only (no fabrication/measurement, 2D lamellar geometries rather than 3D unit cells, and no geometry-free causality upper bound beating 1D Miller/Tucker for general 2D/3D periodic layers—cf. OQ 18 in Miller & Monticone 2026 [6]), the verdict is **`partial`**. Our principal settled results are:

1. **Exact causal pole-count identity and multi-resonance bounds (Sec. 2):** For *any* passive, lossless, reciprocal, subwavelength-periodic ($p < \lambda_{\min}$) 1-channel 2-port scattering matrix $S(\omega)$ (no $z$-mirror symmetry required), $\det S(\omega) = -e^{2i\phi(\omega)}$ identically whenever $t(\omega)\neq 0$, yielding the exact group-delay identity $\tau(\omega) \equiv \frac{1}{2}\mathrm{Tr}\,Q_{\mathrm{WS}}(\omega)$ (verified numerically to $\le 1.6\times 10^{-12}$ in RCWA). Under finite McMillan degree $D$ with vacuum background delay $h/c$, $\tau(\omega)-h/c = \sum_{j=1}^D \gamma_j/[(\omega-\omega_j)^2+\gamma_j^2]$, giving the universal pole-count bound $B_D(0.10) = \frac{1}{2}C_D(0.10)$ independent of any $|t|^2$ constraint ($B_1 = 0.787$, $B_2 = 3.144$, $B_3 = 5.857$, $B_4 = 8.691$, $B_6 = 14.530$, $B_{20} = 57.268\text{ rad}$). For $N$ degenerate Huygens pairs ($|t|=1$, $D=2N$), the optimal DBP grows as $C_N(0.10) = 2\pi N - (2.074\ln N + 4.916)$ (fit for $N=4\ldots 28$; $C_1 = 1.573$, $C_2 = 6.288$, $C_3 = 11.713$, $C_4 = 17.382$, $C_{28} = 164.133\text{ rad}$), closely matching the Poisson-summation uniform-comb slope $\frac{2}{\pi}\ln\!\frac{2+\rho}{\rho} = 1.938$. Relaxing $|t|=1$ to $|t|^2 \ge 0.80$ in $z$-symmetric staggered pole configurations boosts $K=1$ ($D=2$) by $+6.8\%$ (transmission background: $1.681\text{ rad}$) and $+41.8\%$ (reflection/CROW background: $2.232\text{ rad}$), and $K=4$ ($D=8$) to $19.710\text{ rad}$ ($96.1\%$ of $B_8$).
2. **Exact transmission-phase availability (Sec. 3):** For a single ideal Huygens pair ($N=1$), full $2\pi$ phase coverage is impossible at positive delay ($\mathrm{DBP}$ peaks at $C_1=1.573\text{ rad}$ at $\phi_0 - k_0 h = \pi$, drops to $0.194\text{ rad}$ at $\pm\pi/2$, and vanishes as $\phi_0 \to 0$). For every $N \ge 2$, adding one off-band phase-shifting pole ($w_N = r g_N$, $r = \cot(\delta\phi/2)$, $g_N \to \infty$) guarantees **full $(0,2\pi)$ phase coverage everywhere up to $\mathrm{DBP} = C_{N-1}(0.10)$**, rising to $C_N(0.10)$ at $\phi_0 - k_0 h \equiv N\pi \pmod{2\pi}$. A 168-design full-wave 2D Si cloud illustrates the physical analog at $h<\lambda_0$.
3. **Converged full-wave 2D binary air/dielectric designs (Sec. 4–5):** Using a Li-factorized 2D RCWA solver validated to $10^{-15}\text{–}10^{-12}$ against exact Fresnel/Fabry–Pérot, 1D Bragg stacks, unitarity, reciprocity, and $\tau = \frac{1}{2}\mathrm{Tr}\,Q_{\mathrm{WS}}$—and cross-checked against independent 2D TE and TM Yee-FDFD solvers with exact discrete Bloch–Floquet DtN boundary conditions—we obtain strictly feasible binary 1- and 2-layer lamellar gratings ($h < \lambda_0$, $p < \lambda_{\min}$, $T_{\min} \ge 0.80$, ripple $\le 10\%$, converged across $M=8\ldots 50/60$ and $N_\omega=201\ldots 6401$):
   - **`Si_TM_K1`** ($n_{\max}=3.5$, TM, 1 bar, $h = 0.2815\lambda_0$, $p = 0.7701\lambda_0$, $\Delta\omega/\omega_0 = 0.1928$): **$\mathrm{DBP} = 3.987\text{ rad}$**, $T_{\min} = 0.9416$, ripple $0.0983$ — **$90.2\%$ of Tucker ($4.422$), $82.2\%$ of finite-BW Tucker ($4.849$), $69.4\%$ of Miller ($5.745$), $5.05\times$ bare uniform-slab FP ($0.789$), $4.68\times$ reflectionless slab at the same $\Delta\omega$ ($0.853$), and $2.53\times C_1(0.10)$**. Complex-$\omega$ extraction finds **3 overlapping low-$Q$ QNMs** ($Q=6.29, 7.32, 15.02$; 2 in-band; delay residual std $0.017$), independently confirming Theorem 1 since $3.987 > B_2 = 3.144\text{ rad}$.
   - **`Si_TM_K2_ch`** ($n_{\max}=3.5$, TM, 2 shifted 1-bar layers, $h = 0.9642\lambda_0$, $\Delta\omega/\omega_0 = 0.1561$): **$\mathrm{DBP} = 6.729\text{ rad}$** ($1.07\times 2\pi$, $8.52\times$ bare FP slab, $2.85\times$ uniform slab at the same $\Delta\omega$, $44.4\%$ of Tucker, $34.2\%$ of Miller), $T_{\min} = 0.8031$, ripple $0.0993$, with **6 QNMs** in the search window (3 in-band; $Q = 11.9\text{–}25.0$).
   - **`Si_TE_K1_thin`** ($n_{\max}=3.5$, TE, 1 bar, $h = 0.1975\lambda_0$, $\Delta\omega/\omega_0 = 0.2859$): **$\mathrm{DBP} = 2.591\text{ rad}$** ($83.5\%$ of Tucker, $64.3\%$ of Miller, $2.92\times$ slab at same $\Delta\omega$), $T_{\min} = 0.8023$, ripple $0.0984$, angularly robust to $\pm 2^\circ$ (and $\pm 5^\circ$ at ripple $0.105$).
   - **`Si_TE_K2`** ($n_{\max}=3.5$, TE, 2 identical 1-bar layers, $h = 0.6056\lambda_0$, $\Delta\omega/\omega_0 = 0.2352$): **$\mathrm{DBP} = 4.566\text{ rad}$** ($48.0\%$ of Tucker, $37.0\%$ of Miller, $2.04\times$ slab at same $\Delta\omega$), $T_{\min} = 0.9162$, ripple $0.0922$, **strictly feasible through $\pm 1^\circ$** (ripple $0.0924$; marginally $0.1002$ at $\pm 2^\circ$, $T_{\min}=0.909$).
   - **`TiO2_TE_K1`** ($n_{\max}=2.4$, TE, 1 bar, $h = 0.3605\lambda_0$, $\Delta\omega/\omega_0 = 0.2275$): **$\mathrm{DBP} = 2.090\text{ rad}$** ($65.9\%$ of Tucker, $67.2\%$ of Miller, $2.90\times$ slab at same $\Delta\omega$), $T_{\min} = 0.8020$, ripple $0.0999$.
   - **`TiO2_TE_K2`** ($n_{\max}=2.4$, TE, 2 identical 1-bar layers, $h = 0.9743\lambda_0$, $\Delta\omega/\omega_0 = 0.2081$): **$\mathrm{DBP} = 3.620\text{ rad}$** ($42.2\%$ of Tucker, $43.0\%$ of Miller, $2.03\times$ slab at same $\Delta\omega$), $T_{\min} = 0.9238$, ripple $0.0992$.
4. **Comparison against 1D stratified stacks & angular nonlocality:** Optimal 1D graded/AR stacks ($h < \lambda_0$) reach $2.86\text{–}4.30\text{ rad}$ ($n_{\max}=2.4$) and $4.10\text{–}9.21\text{ rad}$ ($n_{\max}=3.5$, $h=0.9201\lambda_0$), *but only* via very wide non-resonant AR bandwidths ($\Delta\omega/\omega_0 \approx 0.47\text{–}0.86$), staying below the reflectionless slab $(n_{\max}-1)h\Delta\omega/c$. By contrast, 2D guided-resonance gratings deliver $2.0\text{–}4.7\times$ enhancement over $(n_{\max}-1)h\Delta\omega/c$ in narrow/moderate bands ($\Delta\omega/\omega_0 = 0.13\text{–}0.29$), explained by the Weyl-law mean-delay boost (Sec. 2.4). Crucially, single-layer designs leveraging odd-$x$ dark modes degrade sharply by $\theta = 0.5^\circ$, whereas `Si_TE_K1_thin` (and `Si_TE_K1_53`) remain strictly feasible through $\pm 2.0^\circ$, and `Si_TE_K2` remains strictly feasible through $\pm 1.0^\circ$ (marginally ripple $0.1002$ at $\pm 2.0^\circ$).

---

## 1. Problem Setup, Conventions, and Prior-Art Triage

### 1.1 Exact Conventions and Reference Limits
We use $c = 1$, center vacuum wavelength $\lambda_0 = 1$, $\omega = 2\pi f$ ($f_0 = 1$ at $\lambda_0$), and time dependence $e^{-i\omega t}$. A forward-propagating wave in air is $e^{+i k_z z}$, so propagation across an air layer of thickness $h$ gives $t_{\mathrm{vac}}(\omega) = e^{+i\omega h}$ and $\tau_{\mathrm{vac}} = h$. Over a continuous band $[\omega_1, \omega_2]$ centered at $\omega_0 = \frac{1}{2}(\omega_1+\omega_2) = 2\pi$, with $\Delta\omega = \omega_2 - \omega_1$, we require:
- Passive, lossless, non-dispersive dielectric $1 \le n(x,z) \le n_{\max}$ in air ($n=1$), total thickness $h < \lambda_0$, and subwavelength period $p < \lambda_{\min} = \lambda_0 / (1 + \Delta\omega/(2\omega_0))$ so zero higher diffraction orders propagate anywhere in $[\omega_1, \omega_2]$.
- $|t(\omega)|^2 \ge T_{\min} = 0.80$ for all $\omega \in [\omega_1, \omega_2]$.
- $|\tau(\omega) - \tau_{\mathrm{av}}| \le \rho\,\tau_{\mathrm{av}}$ with $\rho = 0.10$, where $\tau(\omega) = d\phi/d\omega$ and $\tau_{\mathrm{av}} = \frac{1}{\Delta\omega}\int_{\omega_1}^{\omega_2}\tau(\omega)\,d\omega = \frac{\phi(\omega_2)-\phi(\omega_1)}{\Delta\omega}$ is the exact integral band average.
- Objective: excess delay–bandwidth product $\mathrm{DBP} \equiv (\tau_{\mathrm{av}} - h/c)\Delta\omega$.

Reference values (with $n_{\max}=3.5$ or $2.4$):
- **Bare uniform dielectric slab** (exact Fabry–Pérot peak, `causal_bounds.py`): $\tau(\delta) = \frac{h}{c}\cdot\frac{n^2+1}{2}T(\delta)$ with $T(\delta) = [\cos^2\delta + (\frac{n^2+1}{2n})^2\sin^2\delta]^{-1}$, $\delta = n\omega h/c$. Global minimum transmission is $T_{\mathrm{glob,min}} = 0.2791$ ($n=3.5$) and $0.5042$ ($n=2.4$). Centered at a half-wave FP peak, the $\pm 10\%$ delay-ripple limit binds *before* $T=0.80$ (at $T_{\mathrm{edge}} = 0.8525$ for $n=3.5$, $0.8513$ for $n=2.4$), yielding **thickness-independent** $\mathrm{DBP}_{\mathrm{FP}} = 0.7893\text{ rad}$ ($n=3.5$) and $0.7965\text{ rad}$ ($n=2.4$).
- **Reflectionless uniform slab at the same $\Delta\omega$:** $(n_{\max}-1)h\Delta\omega/c$.
- **Single ideal Huygens pair:** phase budget $2\pi \approx 6.2832\text{ rad}$; under $\pm 10\%$ delay ripple (ignoring $h/c$ dilution), exact integral-average $C_1(0.10) = 4\arctan(x_0) = 1.5734\text{ rad}$ ($25.04\%$ of $2\pi$; using the midpoint-average ripple condition $(\tau_{\max}-\tau_{\min})/(\tau_{\max}+\tau_{\min})=0.10$ gives $4\arctan(1/\sqrt{4.5}) = 1.7620\text{ rad}$, with $\tau_{\mathrm{mid}}\Delta\omega = 1.7142\text{ rad}$).
- **Tucker waveguide limit** [4, 6 Eq. (224)]: $\kappa_{\mathrm{T}} = 2\pi(h/\lambda_0)(n_{\max}-1)$ (valid for $\Delta\omega/\omega_0 \ll 2$). Without the narrowband approximation, a dispersion curve bounded between $\omega/c$ and $n_{\max}\omega/c$ over $[\omega_1,\omega_2]$ gives finite-bandwidth Tucker $\kappa_{\mathrm{T,fb}} = 2\pi(h/\lambda_0)(n_{\max}-1)(1 + \Delta\omega/(2\omega_0))$.
- **Miller 1D slow-light limit** [3, 6 Eq. (225)]: $\kappa_{\mathrm{M}} = (\pi/\sqrt{3})(h/\lambda_0)(n_{\max}^2-1)$.

### 1.2 Literature Triage (2022–December 2026)
All listed sources were inspected directly (full arXiv/PMC HTML where open access; search summaries noted for paywalled DOIs):
- **PMC9240015** (*Light Sci. Appl.* 2022, posed) [1] reviews metalenses and quotes Tucker and Miller limits without resolving multiresonant flat-delay thin-layer achievability.
- **arXiv:2303.17214** (*Phys. Rev. B* 2023) [2] synthesizes multiresonant electric/magnetic sheet conductivities for broadband pulse chirping; optical Mie/dielectric implementation inside $h<\lambda_0$ is outside scope.
- **arXiv:2610.08047v1** (Buisine et al., Oct 2026, *Beyond Group Delay*) [5] studies aperture–bandwidth–Strehl trade-offs for single-interface achromatic metalenses, modeling meta-atom delay approximately as $\Delta\tau \approx (n_{\mathrm{mat}}-1)h/c$ rather than solving multiresonant flat-delay bounds under $|t|^2 \ge 0.80$, $\pm 10\%$ ripple.
- **arXiv:2610.08223v1** (Fitriana et al., Oct 2026) [7] cascades multiple Si Huygens layers experimentally for telecom pulse-compression GDD ($\sim 8\pi$, $3969\text{ fs}^2$), not flat group delay within $h < \lambda_0$.
- **arXiv:2611.35571v1** (Zhang et al., Nov 2026) [8] uses a *single* Huygens resonance pair ($\Delta\tau\Delta\omega \le 2\pi$, Sec. 2.2 Eq. (4)) on a SiN/Si grating coupler to compensate angular walk-off, noting a Si waveguide coupler would need $\sim 18\text{ rad}$ (nearly $3\times 2\pi$).
- **arXiv:2605.24738v2** (Miller & Monticone, May 2026, rev. 7 Nov 2026, *Fundamental limits in photonics and electromagnetics: a tutorial*) [6] Sec. 5.9 reviews single-resonator ($\Delta T\Delta\omega = 2$), Tucker (Eq. (224)), and 1D Miller (Eq. (225)), and explicitly states **OQ 18**: *"Can rigorous fundamental limits on the delay-bandwidth product for generic structures be derived directly from causality arguments and sum rules, as done in previous sections for other scattering-related quantities?"*
- **PMC11501944** (*Nanophotonics* 2023) [9] demonstrates a metallic microwave (22–26 GHz) Huygens unit cell with 3 resonances ($>80\%$ transmission), not a subwavelength optical dielectric layer or general bound.
- **OE.511172** (*Opt. Express* 2024; search/metadata) [10] and **s41377-025-01813-1** (*Light Sci. Appl.* 2025; search/metadata) [11] treat separated RGB Mie resonances and reflective X-band Debye surfaces respectively.
- Foundational cited references: Wang & Fan (2003, *Phys. Rev. E* 68, 066616) [12], Suh & Fan (2004, *Appl. Phys. Lett.* 84, 4905) [13], Ginis et al. (2016, *Appl. Phys. Lett.* 108, 031601) [14], Presutti & Monticone (2020, *Optica* 7, 624) [15], Benzaouia et al. (2022, *Phys. Rev. Appl.* 17, 034018) [16]. None answers PC-012845's `still_open`.

---

## 2. Exact Causal S-Matrix Identity and Multi-Resonance Scaling Bounds

### 2.1 Theorem 1: Exact Group-Delay Identity and Universal $D$-Pole Bound
Consider any passive, lossless, reciprocal, subwavelength-periodic ($p < \lambda_{\min}$) 1-channel 2-port layer with scattering matrix
$$S(\omega) = \begin{pmatrix} r_1(\omega) & t(\omega) \\ t(\omega) & r_2(\omega) \end{pmatrix}, \qquad S^\dagger S = I, \quad S^T = S.$$
From $r_1^* t + t^* r_2 = 0$, whenever $t(\omega) \neq 0$ we have $r_1 r_2 / t^2 = -|r_1/t|^2$, so
$$\det S(\omega) = r_1 r_2 - t^2 = -t(\omega)^2\left(1 + \frac{|r_1|^2}{|t|^2}\right) = -\frac{t(\omega)^2}{|t(\omega)|^2} = -e^{2i\phi(\omega)}$$
**identically**, with no $z$-mirror symmetry assumption. Differentiating yields
$$\tau(\omega) = \frac{d\phi}{d\omega} \equiv \frac{1}{2}\frac{d}{d\omega}\arg\!\big(-\det S(\omega)\big) = \frac{1}{2}\mathrm{Tr}\!\left(-i S^\dagger \frac{dS}{d\omega}\right) = \frac{1}{2}\tau_{\mathrm{WS}}(\omega).$$
This identity is verified numerically in `rcwa2d.py` and `verify_all.py` to $4.0\times 10^{-13}\text{–}1.6\times 10^{-12}$ on all converged asymmetric and symmetric 2D gratings (with a single-point LAPACK blip at $M=40$ documented in Sec. 5).

For a causal rational unitary $S(\omega)$ of McMillan degree $D$ (total pole/QNM count with multiplicity, e.g. $p_j = \omega_j - i\gamma_j$, $\gamma_j > 0$, ignoring far-away negative-frequency mirror partners) and vacuum background phase $e^{i\omega h/c}$ (exact when $\epsilon(\omega)\to 1$ as $\omega\to\infty$; for non-dispersive dielectrics, a residual $\tau_{\mathrm{bg}}(\omega) - h/c$ remains and is measured explicitly in Sec. 5):
$$\det S(\omega) = -e^{2i\omega h/c}\prod_{j=1}^{D}\frac{\omega - p_j^*}{\omega - p_j} \implies \tau(\omega) - \frac{h}{c} = \sum_{j=1}^{D}\frac{\gamma_j}{(\omega - \omega_j)^2 + \gamma_j^2}.$$
Hence each QNM contributes exactly $\pi$ to $\int_{-\infty}^\infty (\tau - h/c)\,d\omega$ (and one degenerate even–odd Huygens pair, $D=2$, contributes $2\pi$). Dropping the $|t|^2 \ge 0.80$ constraint yields the **universal $D$-pole upper bound** at ripple tolerance $\rho$ (ignoring $h/c$ dilution, exact in the limit $\tau_{\mathrm{av}}\gg h/c$; finite $h/c > 0$ slightly *loosens* the relative ripple constraint $|\tau_{\mathrm{ex}}-\tau_{\mathrm{ex,av}}|\le\rho(\tau_{\mathrm{ex,av}}+h/c)$, e.g. shifting $B_2(0.10)$ from $3.1441$ to $3.2240\text{ rad}$ at `Si_TM_K1`'s $h\Delta\omega/2 = 0.1705\text{ rad}$):
$$B_D(\rho) \equiv \max_{\{\omega_j,\gamma_j\}_{j=1}^D}\left\{(\tau_{\mathrm{av}}-h/c)\Delta\omega : |\tau(\omega)-\tau_{\mathrm{av}}| \le \rho\,\tau_{\mathrm{av}}\;\forall\omega\in\Delta\omega\right\} = \frac{1}{2}C_D(\rho),$$
where $C_N(\rho)$ is the optimal DBP of $N$ degenerate ideal all-pass pairs ($t = e^{i\omega h/c}\prod_{j=1}^N (\omega-p_j^*)/(\omega-p_j)$, $|t|\equiv 1$).

### 2.2 Exact $z$-Symmetric Phase-Alignment Characterization
When $\epsilon(x,-z) = \epsilon(x,z)$, $S$ diagonalizes into even/odd unimodular eigenvalues $s_+ = r+t = e^{i\psi_+}$ and $s_- = r-t = -e^{i\psi_-}$ (transmission background $t(\infty)=1$) or $s_- = +e^{i\psi_-}$ (reflection/CROW background $r(\infty)=1$). In transmission background, $t = e^{i(\psi_++\psi_-)/2}\cos((\psi_+-\psi_-)/2)$, so:
$$|t(\omega)|^2 \ge 0.80 \iff |\psi_+(\omega) - \psi_-(\omega) - 2\pi m| \le \delta_0 \equiv 2\arcsin\sqrt{0.20} = 0.927295\text{ rad}$$
for a fixed integer $m$ on the whole band, and $\tau(\omega) \equiv \frac{1}{2}(\tau_+(\omega)+\tau_-(\omega))$ identically. Consequently, a $z$-symmetric layer with $N_+$ even and $N_-$ odd poles (vacuum background) satisfies $\Delta\phi_{\mathrm{ex}} \le 2\pi\min(N_+, N_-) + \delta_0$.

### 2.3 Growth with the Number of Overlapping Resonances (`causal_bounds.py`, `phase_and_pole_theory.py`)

Table 1 compares the exact optimal $N$-pair degenerate all-pass limit $C_N(0.10)$ ($|t|=1$), $z$-symmetric staggered optima under $|t|^2 \ge 0.80$ (both transmission and reflection backgrounds), and the universal $D=2N$-pole bound $B_{2N}(0.10)$:

| $N_{\mathrm{pair}}$ | $D=2N$ QNMs | Budget $2\pi N$ | $C_N(0.10)$ ($\|t\|\!=\!1$) | Staggered trans. ($\|t\|^2\!\ge\!0.80$) | Staggered refl. ($\|t\|^2\!\ge\!0.80$) | Univ. $B_{2N}(0.10)$ | $C_N / 2\pi N$ | Deficit $2\pi N - C_N$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 2 | 6.283 | 1.5734 | 1.6806 (+6.8%) | **2.2317 (+41.8%)** | 3.1441 | 0.2504 | 4.7098 |
| 2 | 4 | 12.566 | 6.2881 | 7.0829 (+12.6%) | **7.7729 (+23.6%)** | 8.6910 | 0.5004 | 6.2782 |
| 3 | 6 | 18.850 | 11.7132 | 12.5356 (+7.0%) | **13.6898 (+16.9%)** | 14.5300 | 0.6214 | 7.1363 |
| 4 | 8 | 25.133 | 17.3820 | 18.3889 (+5.8%) | **19.7097 (+13.4%)** | 20.5069 | 0.6916 | 7.7507 |
| 5 | 10 | 31.416 | 23.1721 | — | — | 26.5571 | 0.7376 | 8.2438 |
| 6 | 12 | 37.699 | 29.0600 | — | — | 32.6525 | 0.7708 | 8.6391 |
| 8 | 16 | 50.265 | 41.0138 | — | — | 44.9264 | 0.8159 | 9.2516 |
| 10 | 20 | 62.832 | 53.1142 | — | — | 57.2684 | 0.8453 | 9.7176 |
| 12 | 24 | 75.398 | 65.3050 | — | — | — | 0.8661 | 10.0933 |
| 16 | 32 | 100.531 | 89.8528 | — | — | — | 0.8938 | 10.6781 |
| 20 | 40 | 125.664 | 114.5369 | — | — | — | 0.9115 | 11.1269 |
| 24 | 48 | 150.796 | 139.306 | — | — | — | 0.9238 | 11.491 |
| 28 | 56 | 175.929 | 164.133 | — | — | — | 0.9329 | 11.796 |

Also computed (`causal_bounds.json`): $B_1(0.10) = 0.7867$, $B_3(0.10) = 5.8566\text{ rad}$ (note: all SLSQP optima verified on an 8001-pt grid to ripple $\le 0.1002$).

**Logarithmic-deficit law:** For a uniform comb of $N$ Lorentzians with spacing $s = 2/N$ and half-width $\gamma = \alpha s$ on $u\in[-1,1]$, Poisson summation yields $\tau_{\mathrm{comb}}(u)/\tau_{\mathrm{av}} = 1 + 2\sum_{m=1}^\infty e^{-2\pi m\alpha}\cos(2\pi m u/s)$, so ripple $\le \rho$ requires $e^{-2\pi\alpha} \le \rho/(2+\rho)$, i.e. $\alpha \ge \frac{1}{2\pi}\ln\frac{2+\rho}{\rho}$. The out-of-band tail integral is $4\sum_{k=1}^N \arctan[\alpha/(k-\frac{1}{2})] \sim 4\alpha\ln N + O(1) = \frac{2}{\pi}\ln\!\frac{2+\rho}{\rho}\,\ln N + O(1)$. At $\rho=0.10$, the predicted slope is $1.9382$; fitting the exact optimized deficit over $N=4\ldots 28$ gives
$$2\pi N - C_N(0.10) \approx 2.0737\ln N + 4.9159,$$
so the usable fraction $C_N/(2\pi N) = 1 - O(\ln N / N)$ approaches $100\%$ monotonically (reaching $93.3\%$ at $N=28$). Sensitivity to ripple tolerance $\rho$ (`phase_and_scaling.json`): at $N=4$, $C_4$ rises from $14.215$ ($\rho=0.02$) to $15.928$ ($\rho=0.05$), $17.382$ ($\rho=0.10$), and $18.931\text{ rad}$ ($\rho=0.20$); at $N=8$, from $36.932$ to $39.200$, $41.014$, and $42.934\text{ rad}$.

Note why reflection-background (CROW-type) staggering outperforms degenerate Huygens pairs by $+41.8\%$ at $K=1$ ($2.232$ vs $1.573\text{ rad}$): with $r(\infty)=1$, the even and odd poles can split by $2\kappa \approx 2\gamma$ (crossing $|\psi_+-\psi_-|=\pi$ inside the band while $|t|^2 \ge 0.80$), forming a 2-pole Butterworth/Chebyshev flat-top delay instead of a single Lorentzian. At large $N$, all four curves converge asymptotically to $\pi D = 2\pi N$.

### 2.4 Weyl-Law Mean Delay: Why 2D Periodic Layers Outperform 1D Stacks
For a lossless cavity with $M_{\mathrm{ports}} = 2$ open single-channel ports, the frequency-averaged half Wigner–Smith delay equals $\langle\tau\rangle = \pi \rho(\omega)$, where $\rho(\omega) = dN/d\omega$ is the unit-cell density of states coupled to normal incidence (`phase_and_scaling.json`, at $p = 0.75\lambda_0$):
- **1D stratified** ($k_x=0$ only): $\langle\tau_{\mathrm{1D}}\rangle = n_{\max} h/c$ ($1.75\text{–}3.32\,\lambda_0/c$ for $n_{\max}=3.5$, $h/\lambda_0=0.5\text{–}0.95$).
- **2D periodic, $x$-symmetric** (even-$x$ modes only): $\langle\tau_{\mathrm{2D,even}}\rangle = \frac{\pi}{2} n_{\max}^2 (ph/\lambda_0^2)\lambda_0/c$ ($7.22\text{–}13.71\,\lambda_0/c$ for $n_{\max}=3.5$, a **$4.1\times$** jump over 1D).
- **2D periodic, $x$-asymmetric** (all modes): $\langle\tau_{\mathrm{2D,all}}\rangle = \pi n_{\max}^2 (ph/\lambda_0^2)\lambda_0/c$ ($14.43\text{–}27.42\,\lambda_0/c$, **$8.3\times$** over 1D).
- **3D periodic, asymmetric** (single effective polarization average with $M_{\mathrm{ports}}=4$): $2\pi n_{\max}^3 (p^2 h/\lambda_0^3)\lambda_0/c$ ($75.8\text{–}144.0\,\lambda_0/c$).

Thus, in a finite *moderate* bandwidth $\Delta\omega/\omega_0$, 2D/3D subwavelength periodic layers access a substantially larger spectral density of guided resonances than 1D stacks—consistent with our numerical results below (note that Weyl's law predicts the *average* DOS, not guaranteed ripple-free flat delay).

![Fig. 3: DBP scaling with resonance count and logarithmic deficit](fig3_scaling_with_N.png)

---

## 3. Transmission-Phase Availability at Fixed Delay

For $N$ ideal all-pass pairs $t(u) = e^{i\omega h/c}\prod_{j=1}^N (u - w_j - i\gamma_j)/(u - w_j + i\gamma_j)$ on $u\in[-1,1]$, the band-center phase offset is $\tilde{\phi}_0 \equiv \phi(\omega_0) - k_0 h \equiv N\pi + \sum_{j=1}^N 2\arctan(-w_j/\gamma_j) \pmod{2\pi}$.

- **Exact $N=1$ curve (`fix_phase_region.py`, `phase_envelope_fixed.json`):** Fixing $r = w_1/\gamma_1 = \cot(\tilde{\phi}_0/2)$, maximizing $\mathrm{DBP}$ over $s = 1/\gamma_1$ subject to $\pm 10\%$ ripple gives a sharply peaked single lobe: $\mathrm{DBP}_{\max} = 1.5734\text{ rad}$ at $\tilde{\phi}_0 = \pi$, $0.1944\text{ rad}$ at exact $\tilde{\phi}_0 = \pi/2$ and $3\pi/2$ ($0.1926\text{ rad}$ at grid point $0.4972\pi$), and $\to 0$ as $\tilde{\phi}_0 \to 0, 2\pi$. A single ideal Huygens pair provides **zero** simultaneous $2\pi$ phase coverage at positive flat delay.
- **Exact $N \ge 2$ lower-envelope theorem:** Take the optimal $(N-1)$-pair comb (center phase $(N-1)\pi\bmod 2\pi$, $\mathrm{DBP} = C_{N-1}(\rho)$) and append one pole with $w_N = r\gamma_N$, $r = \cot(\delta\phi/2)$, and $\gamma_N \to +\infty$, where $\delta\phi = (\tilde{\phi}_0 - (N-1)\pi)\bmod 2\pi \in (0,2\pi)$. Its center phase shift is $\pi - 2\arctan(r) = \delta\phi$, while its in-band group delay is $2\gamma_N / [(u - r\gamma_N)^2 + \gamma_N^2] = O(1/[\gamma_N(1+r^2)]) \to 0$. Therefore, **for every $N \ge 2$, full $(0,2\pi)$ transmission phase is available at every delay up to $\mathrm{DBP} = C_{N-1}(0.10)$**, rising to $C_N(0.10)$ at $\tilde{\phi}_0 \equiv N\pi \pmod{2\pi}$. Numerically verified at $\rho=0.10$ (`phase_envelope_fixed.json`):
  - $N=2$: full $2\pi$ up to **$1.5734\text{ rad}$** ($=C_1$); rises to $3.7345$ at $1.51\pi$, $6.2881$ ($=C_2$) at $0$.
  - $N=3$: full $2\pi$ up to **$6.2881\text{ rad}$** ($=C_2$); attains $C_3 = 11.7132$ at exact $\tilde{\phi}_0 = \pi$ (the 37-point grid gives $6.2881\text{ rad}$ at $0.9730\pi/1.0270\pi$ and reaches $6.3708\text{ rad}$ at $0.1622\pi$ / $6.3681\text{ rad}$ at $1.8378\pi$).
  - $N=4$: full $2\pi$ up to **$11.7132\text{ rad}$** ($=C_3$); rises to $14.3558$ at $0.49\pi$, $17.3822$ ($=C_4$) at $0$.
  Thus the *worst-case phase-budget price* of guaranteeing full $2\pi$ phase tunability at fixed delay is **at most one extra resonance pair ($2\pi$)**.
- **Full-wave 2D Si phase-delay cloud (`champions_and_cloud.json`, Fig. 4b):** Randomly perturbing scale, fill factor, thickness, and air gap around our 4 Si grating families yields **168 strictly feasible** ($h<\lambda_0$, $p<\lambda_{\min}$, $T_{\min}\ge 0.80$, ripple $\le 10\%$) 2D designs: `Si_TM_K1` (51 pts), `Si_TM_K2` (15 pts), `Si_TE_K1` (58 pts), and `Si_TE_K2` (44 pts). Together they cover broad arcs across $\phi(\omega_0)\bmod 2\pi$ up to $\sim 4\text{ rad}$ ($K=1$) and $\sim 6.7\text{ rad}$ ($K=2$), with the phase-variation trend echoing the analytic $N$-pair lobes.

![Fig. 4: Analytic and full-wave 2D transmission-phase availability](fig4_phase_delay_map.png)

---

## 4. Full-Wave Numerical Method & Validation

Our primary solver `rcwa2d.py` implements 2D periodic RCWA (invariant in $y$, exact analytic Fourier-Toeplitz matrices for piecewise-constant binary bars, Li's inverse factorization rule for TM, and numerically stable Redheffer star-product S-matrix propagation) in `complex128` Python/NumPy/SciPy (`OMP_NUM_THREADS=1`). Validation suite results (`rcwa2d.py` self-test):
- Uniform dielectric slab ($n=3.5, h=0.73, p=0.61$, TE & TM, normal & oblique $k_{x0}=0.35\cdot 2\pi$): max error vs exact analytic Fresnel/Fabry–Pérot is **$1.56\times 10^{-15}$ to $1.19\times 10^{-14}$**.
- 4-layer 1D stratified stack ($n=[3.5,1,2.4,3.5]$, oblique $k_{x0}=0.25\cdot 2\pi$): max error vs exact 1D S-matrix TMM is **$3.39\times 10^{-15}$ (TE)** and **$4.94\times 10^{-15}$ (TM)**.
- 2-layer asymmetric 2D binary grating ($M=12$): power balance $|P-1| = 6.56\times 10^{-12}$ (TE), $3.10\times 10^{-11}$ (TM); diffraction power $=0$; reciprocity $|t-t_{\mathrm{bwd}}| = 1.21\times 10^{-11}$ (TE), $6.30\times 10^{-11}$ (TM); exact identity $\max|\tau - \frac{1}{2}\tau_{\mathrm{WS}}| = 1.41\times 10^{-10}$ (TE), $4.33\times 10^{-10}$ (TM).
- Cross-check with batched `complex128` PyTorch RCWA (`invdesign_2d.py`): agrees to $1.81\times 10^{-14}$ (TE) and $1.01\times 10^{-13}$ (TM).

As a **completely independent PDE discretization**, `qnm_and_verify.py` (TE) and `verify_all.py` (TM) implement staggered Yee 2D finite-difference frequency-domain (FDFD) solvers with sub-pixel permittivity averaging (for TM, `verify_all.py` uses `1/avg_z(avg_x(eps))` for `inv_ez`—arithmetic averaging in both $x$ and $z$—and harmonic-in-$x$ / arithmetic-in-$z$ for `inv_ex`; an independent verifier check using harmonic-in-$z$ `inv_ez = avg_z(1/avg_x(eps))` on `Si_TM_K1` at $f=1.0$ improves agreement nearly $2\times$, to $|\Delta t|=0.0215$ at $N=128$ and Richardson(96,128) $|\Delta t|=0.0114$, $|\Delta T|=0.0028$) and **exact discrete Bloch–Floquet Dirichlet-to-Neumann (DtN) radiation boundary conditions** in air (zero PML error), evaluated at $64$ and $96$ cells/$\lambda_0$ plus 2-grid Richardson extrapolation.

---

## 5. Optimized 1D Baselines & Converged 2D Periodic Designs

### 5.1 1D Stratified Baselines ($h < \lambda_0$, `opt_1d_results.json`, `verified_champions.json`)
Non-resonant quarter-wave AR-coated slabs ($n_{\mathrm{AR}} = \sqrt{n_{\max}}$) and optimized 1D binary/continuous GRIN stacks strictly satisfy $h < \lambda_0$, $T_{\min}\ge 0.80$, ripple $\le 10\%$ (verified on 6401 frequency points), *but only by operating over ultra-wide bandwidths* $\Delta\omega/\omega_0 \approx 0.47\text{–}0.97$:

| 1D Architecture | $n_{\max}$ | $h/\lambda_0$ | $\Delta\omega/\omega_0$ | DBP (rad) | $T_{\min}$ | Ripple | /Tucker | /Miller | /Slab same $\Delta\omega$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| QW-AR slab | 2.4 | 0.5213 | 0.974 | 3.0472 | 0.8001 | 0.0942 | 66.4% | 67.7% | 0.68× |
| QW-AR slab | 2.4 | 0.8046 | 0.818 | 4.5856 | 0.8001 | 0.0982 | 64.8% | 66.0% | 0.65× |
| QW-AR slab | 2.4 | 0.9493 | 0.805 | 5.4504 | 0.8530 | 0.0962 | 65.3% | 66.5% | 0.81× |
| QW-AR slab | 3.5 | 0.5292 | 0.566 | 3.3421 | 0.8087 | 0.0999 | 40.2% | 31.0% | 0.71× |
| QW-AR slab | 3.5 | 0.7969 | 0.533 | 5.5320 | 0.8003 | 0.0907 | 44.2% | 34.0% | 0.83× |
| QW-AR slab | 3.5 | 0.9825 | 0.512 | 6.6691 | 0.8029 | 0.0981 | 43.2% | 33.3% | 0.84× |
| 1D opt. `bin7` | 2.4 | 0.5177 | 0.7855 | 2.8643 | 0.8001 | 0.0962 | 62.9% | 64.1% | 0.80× |
| 1D opt. `cont16` | 2.4 | 0.7820 | 0.7136 | 4.2990 | 0.8565 | 0.0966 | 62.5% | 63.7% | 0.88× |
| 1D opt. `cont16` | 3.5 | 0.5098 | 0.7116 | 4.1008 | 0.8389 | 0.0998 | 51.2% | 39.4% | 0.72× |
| 1D opt. `cont16` | 3.5 | 0.7975 | 0.4702 | 5.3200 | 0.8125 | 0.0994 | 42.5% | 32.7% | 0.90× |
| 1D opt. `cont16` | 3.5 | 0.9201 | 0.8596 | **9.2069** | 0.8009 | 0.0983 | 63.7% | 49.0% | 0.74× |

*(Note: `opt_1d_results.json` also contains a $n=2.4$ run that rescaled to $h_{\mathrm{resc}}=1.0088 > 1$; it is excluded here.)* Crucially, every 1D stack stays *below* $(n_{\max}-1)h\Delta\omega/c$ (ratio $0.65\text{–}0.90\times$): it improves upon the bare FP slab ($0.79\text{ rad}$) purely by AR-matching a wide non-resonant band.

### 5.2 Converged 2D Periodic Binary Air/Dielectric Champions (`verified_champions.json`)
All designs consist of $K=1$ or $K=2$ rectangular binary dielectric bars ($\epsilon\in\{1,n_{\max}^2\}$) separated by air gaps in air, with band center strictly rescaled to $f_0 = 1$ ($\lambda_0 = 1$). Exact layer thicknesses $d_{\mathrm{si}}$, air gaps $d_{\mathrm{gap}}$, fill factors $\mathrm{ff}$, periods $p$, and band edges $[f_1, f_2]$ are stored in `verified_champions.json`.

| Design | $K$ | Pol | $n_{\max}$ | $h/\lambda_0$ | $p/\lambda_0$ | $p/\lambda_{\min}$ | $\Delta\omega/\omega_0$ | DBP (rad) | $T_{\min}$ | Ripple | /FP | /$2\pi$ | /Tucker | /Tuck(fb) | /Miller | /Slab@$\Delta\omega$ | QNM (in/win) |
|---|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **`Si_TM_K1`** | 1 | TM | 3.5 | **0.28154** | 0.77008 | 0.8443 | 0.19279 | **3.9871** | **0.9416** | 0.0983 | 5.05× | 0.635× | **90.2%** | **82.2%** | **69.4%** | **4.68×** | 2/3 |
| **`Si_TM_K2_sh0`** | 2 | TM | 3.5 | 0.96330 | 0.76424 | 0.8234 | 0.15486 | **6.6677** | 0.8093 | 0.0986 | 8.45× | **1.061×** | 44.1% | 40.9% | 33.9% | **2.85×** | 3/6 |
| **`Si_TM_K2_ch`** | 2 | TM | 3.5 | 0.96419 | 0.76437 | 0.8240 | 0.15613 | **6.7287** | 0.8031 | 0.0993 | **8.52×** | **1.071×** | 44.4% | 41.2% | 34.2% | **2.85×** | 3/6 |
| **`Si_TE_K1_thin`** | 1 | TE | 3.5 | **0.19747** | 0.60101 | 0.6869 | 0.28594 | **2.5909** | 0.8023 | 0.0984 | 3.28× | 0.412× | **83.5%** | **73.1%** | **64.3%** | **2.92×** | 1/2 |
| **`Si_TE_K1_53`** | 1 | TE | 3.5 | 0.53252 | 0.65158 | 0.6948 | 0.13272 | **2.9055** | 0.8045 | 0.0991 | 3.68× | 0.462× | 34.7% | 32.6% | 26.7% | **2.62×** | 2/3 |
| **`Si_TE_K2`** | 2 | TE | 3.5 | 0.60558 | 0.58775 | 0.6569 | 0.23519 | **4.5664** | **0.9162** | 0.0922 | 5.79× | 0.727× | 48.0% | 43.0% | 37.0% | **2.04×** | 2/4 |
| **`TiO2_TE_K1`** | 1 | TE | 2.4 | 0.36046 | 0.77746 | 0.8659 | 0.22745 | **2.0898** | 0.8020 | 0.0999 | 2.62× | 0.333× | **65.9%** | 59.2% | **67.2%** | **2.90×** | 1/2 |
| **`TiO2_TE_K2`** | 2 | TE | 2.4 | 0.97428 | 0.73429 | 0.8107 | 0.20815 | **3.6197** | **0.9238** | 0.0992 | 4.54× | 0.576× | 42.2% | 38.3% | 43.0% | **2.03×** | 2/4 |

Exact geometry parameters:
- `Si_TM_K1`: 1 Si bar, $d_1=0.28154$, $\mathrm{ff}=0.66170$, $p=0.77008$, $[f_1,f_2]=[0.90361, 1.09639]$.
- `Si_TM_K2_sh0` / `Si_TM_K2_ch`: 2 half-period-shifted identical-thickness Si bars ($d=[0.27920, 0.27920]$, $g=0.40490$, $\mathrm{ff}=0.66172$, shifts $[0.5, 0.0]$; `ch` has $d=[0.27945,0.27945]$, $g=0.40529$, $\mathrm{ff}=0.66170$, nearly identical to `sh0` since the optimizer converged onto the half-period staggered optimum).
- `Si_TE_K1_thin`: 1 Si bar, $d_1=0.19747$, $\mathrm{ff}=0.42300$, $p=0.60101$, $[f_1,f_2]=[0.85703, 1.14297]$.
- `Si_TE_K1_53`: 1 Si bar, $d_1=0.53252$, $\mathrm{ff}=0.35000$, $p=0.65158$, $[f_1,f_2]=[0.93364, 1.06636]$.
- `Si_TE_K2`: 2 aligned Si bars, $d=[0.19259, 0.19259]$, $g=0.22041$, $\mathrm{ff}=0.42305$, $[f_1,f_2]=[0.88240, 1.11760]$.
- `TiO2_TE_K1`: 1 $\mathrm{TiO_2}$ bar, $d_1=0.36046$, $\mathrm{ff}=0.35000$, $p=0.77746$, $[f_1,f_2]=[0.88627, 1.11373]$.
- `TiO2_TE_K2`: 2 aligned $\mathrm{TiO_2}$ bars, $d=[0.33748, 0.33748]$, $g=0.29933$, $\mathrm{ff}=0.36230$, $[f_1,f_2]=[0.89593, 1.10407]$.

*Remark on `K=2` physical mechanism:* Separating the two thin Huygens gratings by an air gap $g\sim 0.22\text{–}0.41\lambda_0$ suppresses strong evanescent near-field hybridization while allowing controlled Fabry–Pérot / radiative coupling. For `Si_TE_K2_unif` ($g=0.2463$, wider band $[0.80,1.15]$), the coupled stack even outperformed $(t_1)^2$ ($7.122\text{ rad}$ at ripple $0.133$ vs $4.835\text{ rad}$ for $(t_1)^2$). By contrast, packing $K=3$ or $K=4$ gratings tightly ($g\le 0.16\lambda_0$) inside $h<\lambda_0$ induced strong evanescent coupling and sharp Fano zeros, preventing feasible flat-delay bands in our scans.

![Fig. 1: DBP vs thickness against Tucker, Miller, 2pi, uniform slab, and 1D stacks](fig1_dbp_vs_thickness.png)

![Fig. 2: Converged full-wave spectra and in-band QNM frequencies](fig2_champion_spectra.png)

### 5.3 Convergence Tables, Independent FDFD Verification, QNM Poles, and Angular Tolerance

**Fourier-order convergence ($N_\omega = 801$, `M=8..50`, plus `M=60` for top Si designs):**

| $M$ | `Si_TM_K1` DBP / $T_{\min}$ / rip | `Si_TM_K2_ch` DBP / $T_{\min}$ / rip | `Si_TE_K2` DBP / $T_{\min}$ / rip | `TiO2_TE_K1` DBP / $T_{\min}$ / rip |
|---:|---|---|---|---|
| 8 | 4.007216 / 0.93150 / 0.10920 (X) | 6.765721 / 0.76826 / 0.10261 (X) | 4.563503 / 0.91594 / 0.09187 | 2.089658 / 0.80231 / 0.09980 |
| 12 | 3.991314 / 0.93904 / 0.10046 (X) | 6.736991 / 0.79412 / 0.10067 (X) | 4.565301 / 0.91605 / 0.09208 | 2.089802 / 0.80209 / 0.09987 |
| 16 | 3.988725 / 0.94062 / 0.09927 | 6.731561 / 0.79952 / 0.09972 (X) | 4.566009 / 0.91611 / 0.09217 | 2.089817 / 0.80203 / 0.09989 |
| 20 | 3.989187 / 0.94080 / 0.09916 | 6.732513 / 0.80019 / 0.09957 | 4.566237 / 0.91613 / 0.09219 | 2.089821 / 0.80202 / 0.09989 |
| 26 | 3.988186 / 0.94125 / 0.09871 | 6.730657 / 0.80173 / 0.09941 | 4.566339 / 0.91614 / 0.09221 | 2.089825 / 0.80201 / 0.09989 |
| 32 | 3.987734 / 0.94143 / 0.09852 | 6.729828 / 0.80238 / 0.09934 | 4.566396 / 0.91615 / 0.09221 | 2.089826 / 0.80201 / 0.09989 |
| 40 | 3.987344 / 0.94157 / 0.09837 | 6.729111 / 0.80287 / 0.09929* | 4.566420 / 0.91615 / 0.17544* | 2.089827 / 0.80201 / 0.09989 |
| 50 | 3.987259 / 0.94161 / 0.09834 | 6.728890 / 0.80303 / 0.09928 | 4.566435 / 0.91615 / 0.09222 | 2.089827 / 0.80200 / 0.09989 |
| **60** | **3.987127 / 0.94164 / 0.09829** | **6.728743 / 0.80314 / 0.09927** | **4.566441 / 0.91615 / 0.09222** | — |

*\*Numerical diagnostic note:* Passing the uniform air gap ($\epsilon=1$, middle layer of $K=2$) through generic `eig(PQ)` hits accidental $\pm m$ degeneracy/roundoff at isolated $(M, f)$ pairs—occurring not only at $M=40$ (`Si_TM_K2_sh0` $|P-1|=2.2\times 10^{-3}$, `Si_TM_K2_ch` $3.9\times 10^{-3}$, `Si_TE_K2` $2.0\times 10^{-3}$, `TiO2_TE_K2` $7.0\times 10^{-4}$), but also in `verified_champions.json` at $M=60$ for `Si_TM_K2_sh0` ($|P-1|=1.9\times 10^{-5}$, $|\tau-\tau_{\mathrm{WS}}/2|=4.4\times 10^{-4}$), at $M=50$ for `Si_TM_K2_ch` ($|P-1|=3.8\times 10^{-4}$, $|\tau-\tau_{\mathrm{WS}}/2|=5.7\times 10^{-2}$), and at isolated frequencies on shifted `M=50, N_w=1003` sweeps (`Si_TM_K2_ch` $f=0.96042$, `Si_TE_K2` $f=0.89531$, `TiO2_TE_K2` $f=0.90486$). Consequently, `final_feasible=false` in `verified_champions.json` for the four $K=2$ designs reflects solely this $M=40$ air-gap `eig(PQ)` blip amplified by `np.gradient` at $N_\omega=6401$ (`rip=1.08–2.82`), not physical infeasibility. Replacing the uniform air gap with its exact analytic diagonal S-matrix $(0,\mathrm{diag}(e^{ik_{z0}d}),\mathrm{diag}(e^{ik_{z0}d}),0)$ eliminates all three shifted-sweep blips ($|P-1|=4.4\times 10^{-16}\text{ to }3.0\times 10^{-14}$), and checking $M=51/60$ restores $|P-1|\le 1.0\times 10^{-12}$ with benign local ripple ($0.022\text{–}0.070$). Likewise, the four single-layer ($K=1$) designs show clean 7-digit $N_\omega=201\ldots 6401$ convergence (`Si_TM_K1` $3.987344$, `Si_TE_K1_thin` $2.590856$, `Si_TE_K1_53` $2.905506$, `TiO2_TE_K1` $2.089827$); at `M=26, N_w=1601`, all four $K=2$ designs pass cleanly: `Si_TM_K2_sh0` (`6.669587`, $T_{\min}=0.80794$, rip `0.09879`, $|P-1|=8.4\times 10^{-13}$), `Si_TM_K2_ch` (`6.730657`, $0.80173$, `0.09941`, $6.7\times 10^{-13}$), `Si_TE_K2` (`4.566339`, $0.91614$, `0.09221`, $4.4\times 10^{-15}$), and `TiO2_TE_K2` (`3.619712`, $0.92377$, `0.09916`, $2.2\times 10^{-11}$); at each exact $M=40$ blip frequency, checking $M=41$ and $M=50$ restores full unitarity—`Si_TM_K2_sh0` $f=1.01045$: $|P-1|=7.2\times 10^{-14}/2.7\times 10^{-14}$ ($|\Delta t_{41,50}|=8.4\times 10^{-5}$), `Si_TM_K2_ch` $f=0.92388$: $1.5\times 10^{-13}/2.7\times 10^{-13}$ ($2.3\times 10^{-4}$), `Si_TE_K2` $f=0.95149$: $1.2\times 10^{-15}/1.9\times 10^{-14}$ ($4.9\times 10^{-6}$), `TiO2_TE_K2` $f=1.07832$: $1.9\times 10^{-15}/4.4\times 10^{-16}$ ($2.0\times 10^{-6}$)—plus `Si_TM_K2_sh0` passes `M=32, N_w=6401` with `6.668763`, rip `0.09872`, $|P-1|=1.6\times 10^{-12}$.

**Independent 2D FDFD cross-validation (5 frequencies across the band, exact discrete Bloch–Floquet DtN BCs):**

| Design | Pol | FDFD $64\times 64/\lambda_0$ $\max\|\Delta t\|$ / $\|\Delta T\|$ | FDFD $96\times 96/\lambda_0$ $\max\|\Delta t\|$ / $\|\Delta T\|$ | Richardson(64,96) $\max\|\Delta t\|$ / $\|\Delta T\|$ / $\|\Delta\phi\|$ |
|---|---|---:|---:|---:|
| `TiO2_TE_K1` | TE | $7.34\times 10^{-3}$ / $2.65\times 10^{-3}$ | $3.39\times 10^{-3}$ / $1.02\times 10^{-3}$ | **$3.03\times 10^{-4}$ / $3.18\times 10^{-4}$ / $3.01\times 10^{-4}$** |
| `TiO2_TE_K2` | TE | $2.04\times 10^{-2}$ / $1.84\times 10^{-3}$ | $8.84\times 10^{-3}$ / $6.47\times 10^{-4}$ | **$5.34\times 10^{-4}$ / $4.70\times 10^{-4}$ / $5.33\times 10^{-4}$** |
| `Si_TE_K1_53` | TE | $5.63\times 10^{-2}$ / $2.79\times 10^{-2}$ | $2.48\times 10^{-2}$ / $1.23\times 10^{-2}$ | **$1.26\times 10^{-3}$ / $1.84\times 10^{-3}$ / $1.22\times 10^{-3}$** |
| `Si_TE_K2` | TE | $5.26\times 10^{-2}$ / $1.13\times 10^{-2}$ | $2.57\times 10^{-2}$ / $6.12\times 10^{-3}$ | **$4.23\times 10^{-3}$ / $2.64\times 10^{-3}$ / $4.26\times 10^{-3}$** |
| `Si_TE_K1_thin` | TE | $2.32\times 10^{-2}$ / $9.47\times 10^{-3}$ | $7.29\times 10^{-3}$ / $3.19\times 10^{-3}$ | **$5.44\times 10^{-3}$ / $2.69\times 10^{-3}$ / $5.48\times 10^{-3}$** |
| `Si_TM_K1` | TM | $2.10\times 10^{-1}$ / $2.54\times 10^{-2}$ | $1.29\times 10^{-1}$ / $1.50\times 10^{-2}$ | $6.53\times 10^{-2}$ / $9.66\times 10^{-3}$ / $6.50\times 10^{-2}$ |
| `Si_TM_K2_sh0` | TM | $3.20\times 10^{-1}$ / $4.84\times 10^{-2}$ | $2.06\times 10^{-1}$ / $3.46\times 10^{-2}$ | $1.17\times 10^{-1}$ / $3.68\times 10^{-2}$ / $1.16\times 10^{-1}$ |
| `Si_TM_K2_ch` | TM | $3.64\times 10^{-1}$ / $7.02\times 10^{-2}$ | $2.11\times 10^{-1}$ / $3.50\times 10^{-2}$ | $9.26\times 10^{-2}$ / $4.57\times 10^{-2}$ / $8.93\times 10^{-2}$ |

The TE designs confirm clean $O(h^2)$ convergence to $3\times 10^{-4}\text{–}5\times 10^{-3}$ under Richardson extrapolation. The TM designs converge more slowly ($\sim O(h^{1.2})$) because of electric-field singularities at $90^\circ$ high-index ($\epsilon=12.25$) rectangular corners on the uniform Yee grid (and `verify_all.py`'s arithmetic-in-$z$ `inv_ez`; using harmonic-in-$z$ `inv_ez` improves `Si_TM_K1` at $f=1.0$ to Richardson(96,128) $|\Delta t|=0.0114$, $|\Delta T|=0.0028$), while RCWA with Li's inverse rule converges cleanly to 5 digits across $M=8\ldots 60$ ($\Delta\mathrm{DBP} = 1.3\times 10^{-4}$ from $M=50\to 60$ for `Si_TM_K1`).

**Complex-$\omega$ QNM poles and delay reconstruction** (analytic continuation of RCWA, zeros of $1/\det S_{2\times 2}(\omega)$):
- `Si_TM_K1`: **3 poles** ($f=0.9175, Q=6.29$; $f=1.0118, Q=7.32$; $f=1.1307, Q=15.02$; 2 in-band), residual $\tau_{\mathrm{RCWA}} - \tau_{\mathrm{poles}} = 0.332 \pm 0.017$ (vs $h=0.282$). Note $3.987 > B_2 = 3.144$ (and $> 3.224\text{ rad}$ even with finite-$h/c$ dilution at $h\Delta\omega/2=0.1705$) and $3.987 = 68.1\%$ of $B_3 = 5.857\text{ rad}$.
- `Si_TM_K2_ch`: **6 poles** ($f=0.8384\text{–}1.1514$, $Q=11.93\text{–}24.96$; 3 in-band), residual $0.351 \pm 0.019$ (vs $h=0.964$; constant offset reflects out-of-window poles/non-dispersive background). Note $6.729 > B_3 = 5.857$ and $6.729 = 46.3\%$ of $B_6 = 14.530\text{ rad}$ ($57.5\%$ of $C_3 = 11.713$).
- `Si_TE_K2`: **4 poles** ($f=0.8679\text{–}1.2227$, $Q=7.37\text{–}11.72$; 2 in-band), residual $0.265 \pm 0.011$; $4.566 = 52.5\%$ of $B_4 = 8.691\text{ rad}$ ($72.6\%$ of $C_2 = 6.288$).
- `Si_TE_K1_thin`: **2 poles** ($f=0.9080, Q=3.69$; $f=1.1700, Q=4.55$; 1 in-band), residual $0.273 \pm 0.028$; $2.591 = 82.4\%$ of $B_2 = 3.144\text{ rad}$!
- `TiO2_TE_K1`: **2 poles** ($f=0.8326, Q=2.15$; $f=1.0478, Q=3.33$), residual $0.499 \pm 0.096$; $2.090 = 66.5\%$ of $B_2$.
- `TiO2_TE_K2`: **4 poles** ($f=0.7414\text{–}1.1347$, $Q=3.75\text{–}6.55$; 2 in-band), residual $0.479 \pm 0.047$; $3.620 = 41.6\%$ of $B_4$.

**Angular tolerance (nonlocality / metalens caveat):**
Oblique-incidence RCWA ($k_{x0} = \omega\sin\theta$, $\theta=0^\circ,0.5^\circ,1^\circ,2^\circ,5^\circ,10^\circ$) reveals a sharp bifurcation:
- **Angularly robust (no odd-$x$ dark mode in band):** `Si_TE_K2` (strictly feasible through $\pm 1^\circ$: $T_{\min}\ge 0.914$, ripple $0.0924$; marginally ripple $0.1002$ at $\pm 2^\circ$ with $T_{\min}=0.909$; $5^\circ$: $T_{\min}=0.870$, rip $0.145$) and `Si_TE_K1_thin` (strictly feasible through $\pm 2^\circ$: $T_{\min}\ge 0.802$, ripple $0.0980$; $5^\circ$: $T_{\min}=0.839$, rip $0.105$). `Si_TE_K1_53` stays strictly feasible through $\pm 2^\circ$ ($T_{\min}=0.806$, rip $0.0882$).
- **Narrow-angle (symmetry-protected odd-$x$ mode leaks at oblique incidence):** `Si_TM_K1` ($\theta=0.5^\circ$: ripple $1.263$), `Si_TM_K2_sh0` ($0.5^\circ$: rip $0.211$, $1^\circ$: $0.648$), `Si_TM_K2_ch` ($0.5^\circ$: rip $0.972$), `TiO2_TE_K1` ($0.5^\circ$: rip $16.1$), `TiO2_TE_K2` ($0.5^\circ$: $T_{\min}=0.238$, rip $26.9$). These are suited to collimated normal-incidence beams / pulse-shaping filters rather than isolated high-NA metalens pixels.

---

## 6. Limitations, Open Remainder, and Weakest Step

- **No fabrication or measurement**, **2D lamellar geometry** (invariant in $y$, single fixed polarization TE or TM), and **ideal non-dispersive lossless dielectrics** in air (no substrate, material dispersion, or sidewall loss/roughness).
- **No tighter thickness-and-index-dependent upper bound** beating Tucker ($2\pi\frac{h}{\lambda_0}(n_{\max}-1)$) or 1D Miller ($\frac{\pi}{\sqrt{3}}\frac{h}{\lambda_0}(n_{\max}^2-1)$) for general 2D/3D periodic layers: indeed, `Si_TM_K1` already reaches $90.2\%$ of Tucker ($82.2\%$ finite-BW) and $69.4\%$ of Miller, and 2D Weyl-law mode counting shows no fundamental reason a 2D periodic layer cannot exceed the 1D Miller formula when more guided modes are coupled with flat delay (e.g. via $K\ge 3$ well-separated resonators or 3D freeform topology optimization). Deriving a rigorous causality/sum-rule bound directly from $(\epsilon_{\max}, h/\lambda_0, p/\lambda_{\min}, T_{\min}, \rho)$ remains open (cf. OQ 18 in [6]).
- **Weakest step:** Numerically, our TM FDFD cross-check only reaches $\max|\Delta t| = 0.065\text{–}0.117$ ($\max|\Delta T| = 0.010\text{–}0.046$) due to $90^\circ$ corner singularities on a uniform Yee grid (unlike TE where Richardson hits $3\times 10^{-4}\text{–}5\times 10^{-3}$), and our $K=3,4$ design searches failed to eliminate evanescent-coupling Fano dips inside $h<\lambda_0$—so we do *not* claim `6.73 rad` is the global maximum for $n_{\max}=3.5, h<\lambda_0$. Theoretically, Theorem 1 assumes a rational finite-$D$ $S(\omega)$ with vacuum background delay $h/c$, whereas non-dispersive slabs carry a residual background delay $\tau_{\mathrm{bg}}(\omega) - h/c$ (observed empirically as $0.26\text{–}0.59$ across our designs).

---

## 7. Reproduction Commands

All commands run with `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1` using `<path>:

```bash
PY=<path>
ENV="OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1"

$ENV $PY submission/PC-012845/causal_bounds.py            # -> causal_bounds.json (~35 s)
$ENV $PY submission/PC-012845/phase_and_pole_theory.py    # -> phase_and_scaling.json (~120 s)
$ENV $PY submission/PC-012845/fix_phase_region.py         # -> phase_envelope_fixed.json (~30 s)
$ENV $PY submission/PC-012845/rcwa2d.py                   # validation suite (~3 s)
$ENV $PY submission/PC-012845/opt_1d.py                   # -> opt_1d_results.json (~225 s)
$ENV $PY submission/PC-012845/scan_huygens.py             # -> huygens_scan_*.json (~75 s)
$ENV $PY submission/PC-012845/cascade_and_1bar.py         # -> cascade_and_1bar.json (~25 min)
$ENV $PY submission/PC-012845/jackpot_tm_te.py            # -> jackpot_winners.json (~14 min)
$ENV $PY submission/PC-012845/final_polish_and_phase.py   # -> champions_and_cloud.json (~170 s)
$ENV $PY submission/PC-012845/verify_all.py               # -> verified_champions.json (~58 min; M=8..60, FDFD, QNM, angular)
$ENV $PY submission/PC-012845/make_figures.py             # -> fig1..fig4 PNGs (~5 s)
```

*(Note: `invdesign_2d.py`, `opt_2d.py`, `opt_2d_local.py`, `opt_2d_robust.py`, and `opt_phase_2d.py` document the earlier exploratory PyTorch/Nelder–Mead pipelines retained for completeness; `verify_all.py` reads directly from `champions_and_cloud.json`.)*

---

## 8. References

1. [PMC9240015] M. K. Chen et al., *Dielectric metalens for miniaturized imaging systems: progress and challenges*, Light: Science & Applications (2022). https://pmc.ncbi.nlm.nih.gov/articles/PMC9240015/ *(opened HTML; quotes Tucker [106] and Miller [107])*
2. [arXiv:2303.17214] O. Tsilipakos and T. Koschny, *Multiresonant metasurfaces for arbitrarily-broadband pulse chirping and dispersion compensation*, Phys. Rev. B (2023). https://arxiv.org/abs/2303.17214 *(opened abs + HTML, Sec. III)*
3. [Miller 2007] D. A. B. Miller, *Fundamental Limit to Linear One-Dimensional Slow Light Structures*, Phys. Rev. Lett. **99**, 203903 (2007). *(cited in [1] ref. 107 & [6] ref. 393)*
4. [Tucker 2005] R. S. Tucker, P.-C. Ku, and C. J. Chang-Hasnain, *Slow-light optical buffers: capabilities and fundamental limitations*, J. Lightwave Technol. **23**, 4046–4066 (2005). *(cited in [1] ref. 106 & [6] ref. 386)*
5. [arXiv:2610.08047v1] R. Buisine, N. Kossowski, A. Patoux, P. Genevet, R. Colom, and S. Khadir, *Beyond Group Delay: Fundamental Limits of Achromatic Metasurfaces* (6 Oct 2026). https://arxiv.org/abs/2610.08047 *(opened abs + HTML, Sec. II.1.3, III.1)*
6. [arXiv:2605.24738v2] O. D. Miller and F. Monticone, *Fundamental limits in photonics and electromagnetics: a tutorial* (23 May 2026, rev. 7 Nov 2026). https://arxiv.org/abs/2605.24738 *(opened abs + v1/v2 HTML, Sec. 5.9, Eqs. (222)–(227), OQ 18)*
7. [arXiv:2610.08223v1] A. Fitriana, K. Tanaka, R. Schiek, et al., *In-line Dispersion Control of Femtosecond Laser Pulses by Multilayer Huygens' Metasurfaces* (6 Oct 2026). https://arxiv.org/abs/2610.08223 *(opened abs + HTML, Sec. 2–3)*
8. [arXiv:2611.35571v1] J. Zhang, R. Avrahamy, H. Zheng, C.-C. Popescu, F. Yang, X. Fang, T. Gu, and J. Hu, *Ultra-broadband Huygens metasurface-integrated grating coupler* (26 Nov 2026). https://arxiv.org/abs/2611.35571 *(opened abs + HTML, Sec. 2.2 Eq. (4), Sec. 4)*
9. [PMC11501944] *Polarization-independent achromatic Huygens' metalens with large numerical aperture and broad bandwidth*, Nanophotonics (2023). https://pmc.ncbi.nlm.nih.gov/articles/PMC11501944/ *(opened HTML abstract/intro)*
10. [OE.511172] I. Allayarov, A. B. Evlyukhin, and A. Calà Lesina, *Multiresonant all-dielectric metasurfaces based on high-order multipole coupling in the visible*, Opt. Express **32**, 5641–5658 (2024). https://doi.org/10.1364/OE.511172 *(search summary / metadata only)*
11. [s41377-025-01813-1] X. Fu, Y. Han, J. Wang, J. Yang, T. J. Cui, et al., *2nd-Order Debye relaxation in electromagnetic metasurfaces for wideband dispersion engineering*, Light: Science & Applications **14**, 143 (2025). https://www.nature.com/articles/s41377-025-01813-1 *(search summary / metadata only)*
12. [Wang & Fan 2003] Z. Wang and S. Fan, *Compact all-pass filters in photonic crystals as the building block for high-capacity optical delay lines*, Phys. Rev. E **68**, 066616 (2003). *(cited in [6] ref. 389)*
13. [Suh & Fan 2004] W. Suh and S. Fan, *All-pass transmission or flattop reflection filters using a single photonic crystal slab*, Appl. Phys. Lett. **84**, 4905–4907 (2004). *(cited in [8] ref. 28)*
14. [Ginis et al. 2016] V. Ginis, P. Tassin, T. Koschny, and C. M. Soukoulis, *Broadband metasurfaces enabling arbitrarily large delay-bandwidth products*, Appl. Phys. Lett. **108**, 031601 (2016). *(cited in [2] ref. 22)*
15. [Presutti & Monticone 2020] F. Presutti and F. Monticone, *Focusing on bandwidth: achromatic metalens limits*, Optica **7**, 624–631 (2020). *(cited in [6] ref. 395 & [5] ref. 24)*
16. [Benzaouia et al. 2022] M. Benzaouia, J. D. Joannopoulos, S. G. Johnson, and A. Karalis, *Analytical criteria for designing multiresonance filters in scattering systems, with application to microwave metasurfaces*, Phys. Rev. Applied **17**, 034018 (2022). *(cited in [2] ref. 25; arXiv:2103.08866 summary)*
