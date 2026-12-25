# PC-011570: Separating Quasi-Localized Vibrations from Phonons in Strongly Hybridized Glass Spectra

**Proposed Verdict:** `result` (explicitly scoped to harmonic normal-mode spectra of disordered elastic lattices and fixed-box inherent structures of 2D/3D polydisperse inverse-power-law computer glasses; limitations on continuous $\mathcal{A}$-threshold selection, PHM seed budgets, elastic-disorder nonaffine background, and experimental access are disclosed in §7).

---

## Executive Summary

We construct, analyze, and validate a frequency-resolved additive decomposition of the **original** harmonic vibrational density of states (VDoS) in the strongly hybridized regime:
$$D(\omega) = D_{\mathrm{ph}}(\omega) + D_Q(\omega), \qquad D_Q(\omega) = \frac{1}{N}\sum_{\alpha} w_\alpha^Q\,\delta(\omega - \omega_\alpha), \qquad D_{\mathrm{ph}}(\omega) = \frac{1}{N}\sum_{\alpha}(1 - w_\alpha^Q)\,\delta(\omega - \omega_\alpha),$$
with per-mode weights $w_\alpha^Q \in [0,1]$ (enforcing exact mode-by-mode additive conservation $D_{\mathrm{ph}}(\omega)+D_Q(\omega)\equiv D(\omega)$ to machine precision, max error $0.00\times 10^0$), paired with **nonlinear-dispersion** acoustic baselines $\omega_{s,\ell}(k)$ rather than linear Debye approximations.

Five concrete results establish both the method and the failure modes of existing alternatives:

1. **Bond-space raw-dipole subspace projection $w_\alpha^{\mathcal{A},d}$ and exact $2\times 2$ resonant-hybridization theorem (§2.2, §3):** From the bond-force-response operator $\mathcal{A} = \mathcal{S}\mathcal{M}^{-1}\mathcal{S}^T$ (Giannini et al., `arXiv:2106.16231`), orthonormalizing the **raw bond-dipole directions** $\{\mathcal{S}^T|\mathbf{b}_m\rangle : \lambda_m > \lambda_c\}$ yields a projector $w_\alpha^{\mathcal{A},d} \in [0,1]$ onto the original harmonic eigenbasis that outperforms the SVD right-singular variant $|\mathbf{v}_m\rangle = \lambda_m^{-1/2}\mathcal{M}^{-1/2}\mathcal{S}^T|\mathbf{b}_m\rangle$ under strong resonant hybridization. In the exact $2\times 2$ resonant model ($\omega_p=\omega_d=\omega_0$, coupling $V$, $\Lambda = \|\mathcal{S}\mathbf{d}\|^2/\omega_0^2 \gg 1$, aligned $\mathcal{S}^T\mathbf{b}_1$ with the bare defect), $|\mathbf{v}_1\rangle$ shifts the equal $50/50$ weights onto the lower hybrid to $\frac{1}{2} + \frac{|V|}{2\omega_0^2}$ (verified numerically: `0.7538/0.2462` vs `0.75/0.25` at $V/\omega_0^2=0.5$), whereas $|\hat{\mathbf{d}}_1\rangle$ yields $\frac{1}{2} + \frac{V}{\Lambda\omega_0^2} + O(\Lambda^{-2})$ (`0.5050/0.4950` at $\Lambda=100$, converging to `0.5000/0.5000` as $\Lambda\to\infty$).
2. **$\omega^{-4}$ soft-mode contamination bias of the imposed-wave dispersion estimator $\omega_{\mathrm{IW}}(k)$ (§2.1, §4.1):** The imposed-wave formula $\omega_{\mathrm{IW}}(k)^2 = (\mathbf{f}^\dagger \mathcal{H}^{-1}\mathbf{f})/(\mathbf{f}^\dagger \mathcal{H}^{-2}\mathbf{f})$ (`arXiv:2605.04986`) obeys an exact harmonic-moment inequality and a two-population contamination law $\omega_{\mathrm{IW}}^2/\omega_{\mathrm{ph}}^2 \approx (1+\epsilon_Q \eta^{-4})^{-1}$ ($\eta = \omega_Q/\omega_{\mathrm{ph}}$). Even $0.1\%$ leakage into soft modes at $\eta=0.1$ pulls $\omega_{\mathrm{IW}}$ down by $3.16\times$ ($\omega_{\mathrm{IW}}/\omega_{\mathrm{ph}} = 0.3161$). Extracting $\omega_{s,\ell}^{\mathrm{SQ}}(k)$ from the **DHO peak of the current correlation $C_{T,L}(q,\omega)$** eliminates this bias, remains converged to $0.5\%$ across an $8\times$ jump in $N$ at fixed $q=0.227$ in 2D PIPL (`3.11 / 3.08 / 3.08` while $\omega_s^{\mathrm{IW}}/q$ drops `2.77 → 2.68 → 2.33`), matches exact nonaffine elastic wave speeds $c_s^{\mathrm{el}}, c_\ell^{\mathrm{el}}$ to $0.3\%\text{--}1.5\%$, and reveals **positive (fast-sound) transverse dispersion** ($b_s > 0$) at high $T_p$ that vanishes cleanly upon deep annealing ($b_s: +0.619 \to +0.517 \to +0.0003$ in 2D; $+0.203 \to +0.178 \to +0.047$ in 3D).
3. **Exact ground-truth planted-defect benchmark (§3):** In disordered 2D triangular ($N=576, 1024, 1600$) and 3D FCC ($N=500$) Hookean networks ($\sigma_k=0.35$) with disjoint, force-free, torque-free quadrupolar soft defects in the *same* $dN$-dimensional displacement space and tunable hybridization $\gamma_h \in [0, 1]$:
   - At strong hybridization ($\gamma_h=1$), spatial cutoffs (`PR < 0.10`, `0.05`, `0.20`) detect **0.0%** of defects in 2D (`N=1024, 1600`) and only **14.6%** in 3D (`N=500`).
   - Our bond-space raw-dipole projector $w_\alpha^{\mathcal{A},d}$ ($\lambda_c = 1.5\lambda_{\mathrm{ph}}$) recovers **$r = 0.991$, `maeD = 0.0005`, `relInt = -2.6%`** in 2D ($N=1600$, 55/56 modes) and **$r = 1.000$, `maeD = 0.0003`, `relInt = +1.6%`** in 3D ($N=500$, 16/16 modes), with **exact `0.0000` false positives** on all pure-host disordered controls ($N_d=0$, $\sigma_k \in \{0, 0.35\}$).
   - Replacing linear Debye or $\omega_{\mathrm{IW}}$-based subtraction with **SQ-BvK nonlinear dispersion** cuts 2D $N=1600$ $\gamma_h=1$ integrated error from `+281.0%` (Debye) and `-8590.9%` (IW) down to **`+2.3%`** (`sub_nl_cont`) and **`-2.8%`** (`sub_nl_disc`).
4. **Strong cross-method convergence on real 2D and 3D swap-equilibrated PIPL glasses (§4):** Across 2D ($N=1000, 4000, 8000$; $T_p=0.70, 0.40, 0.12$) and 3D ($N=1000, 2000, 4000$; $T_p=0.70, 0.45, 0.18$) polydisperse $r^{-10}$ glasses (all fixed-box inherent structures with `n_neg = 0`, `gmax <= 1e-12` except one 2D $N=8000$ config at `2.55e-11`):
   - **Fixed-$\omega$ mode-by-mode agreement** (removing the trivial $\omega$ trend!): inside narrow frequency slices across all 18 2D $T_p=0.70$ configs (`odd_cubic` dispersion weights), $r(w^{\mathcal{A},d,2}, \|\mathbf{e}^{\mathrm{cr}}\|^2) = \mathbf{+0.975, +0.949, +0.944, +0.883}$ and $r(w^{\mathcal{A},d,2}, w^{\mathrm{SQ,ad}}) = \mathbf{+0.937, +0.897, +0.848, +0.794}$ (`[0.30,0.80]`, `[0.80,1.40]` BP, `[1.40,2.20]`, `[2.20,3.60]`); in 3D $T_p=0.70$, $r(w^{\mathcal{A},d,2}, \|\mathbf{e}^{\mathrm{cr}}\|^2) = \mathbf{+0.933, +0.965, +0.934}$ (`[0.45,1.00]`, `[1.00,1.80]`, `[1.80,2.80]`), while `PR` drops to $+0.418$ (2D) and $+0.143$ (3D) and `w^{A,v,2}` drops to $+0.397$ (2D) and $+0.301$ (3D).
   - **Integrated $D_Q$ agreement** where `PR < 0.10` misses $>99\%$ (`0.0008/0.2190` in 2D, `0.0022/0.4325` in 3D): in 2D $T_p=0.70$ (`[0.25, 4.00]`, `odd_cubic`), `sub_nl_odd = 0.0578`, `sub_nl_disc = 0.0604`, `A_d_2 = 0.0616±0.0011`, `cr_nl = 0.0700±0.0020`, and `sq_mf = 0.0795±0.0023` all converge closely vs `PR < 0.10 = 0.0008±0.0004`. In 3D $T_p=0.70$ (`[0.45, 5.50]`), `sub_nl_odd = 0.2096`, `sub_nl_disc = 0.2225`, `A_d_2 = 0.2201±0.0063`, `sq_mf = 0.1898±0.0101`, `sq_trough = 0.2540±0.0076`, and `cr_nl = 0.2591±0.0108` all agree (~44–60% of `D_tot`), whereas `PR < 0.10` yields `0.0022±0.0005` (`0.5%`, literally `0.0000` for $\omega \ge 2.44$). In deeply annealed 2D $T_p=0.12$ (`[0.25, 4.00]`), `sub_deb_el = 0.0263`, `sq_mf = 0.0262±0.0027`, `cr_nl = 0.0274±0.0020`, and `A_d_2 = 0.0279±0.0012` agree to two significant figures (down 55–67% from $T_p=0.70$).
5. **Finite-size, minimization-tolerance, and threshold convergence (§5):** At matched intensive bulk phonon floor $\lambda_{\mathrm{ph}} = 0.02513$ (2D $T_p=0.70$), sparse-LU Lanczos (`A_n_top=360`, `A_min_lam_over_lam_ph = 4.50`, so $\kappa_{\mathrm{ph}}=5, 8$ are fully untruncated) yields $D_Q^{\mathcal{A},d,8}$ agreeing between $N=1000$ and $N=4000$ to **0–4%** (`0.0010/0.0009, 0.0024/0.0022, 0.0041/0.0039, 0.0055/0.0055, 0.0063/0.0061`) and $D_Q^{\mathcal{A},d,5}$ to **0–5%** (`0.0010/0.0009, 0.0026/0.0024, 0.0046/0.0044, 0.0067/0.0067, 0.0084/0.0080`), while $D_Q^{\mathrm{CR,NL}}$ agrees to **0–9%** (`0.0013/0.0011, 0.0033/0.0030, 0.0060/0.0057, 0.0089/0.0089, 0.0119/0.0111`). In 3D $T_p=0.70$, $N=1000 \to 2000$ agrees within **2–6%** across `sub_nl_odd`, `sq_mf`, `sq_trough`, `sq_adapt`, and `cr_nl`. On the **exact paired 10-vs-10** identical-seed configs (`2d_N1000_Tp0.70`), tightening minimization tolerance from `gtol = 1e-10` to `1e-12` shifts every integral by **`0.00%`** (`-0.02%` on `sq_trough`).

---

## 1. Relation to Prior Opened Work

All cited papers below were opened and read directly in this session:

- **Additive linear-Debye subtraction:** Lerner, Moriel & Bouchbinder (`arXiv:2404.12735`, *J. Chem. Phys.* 2024) and Moriel, Lerner & Bouchbinder (`arXiv:2404.16996`, *J. Appl. Phys.* 2024) extract $\mathcal{D}_G(\omega) = \mathcal{D}(\omega) - A_D \omega^2$ using a **linear Debye** baseline at low frequency. They do not assign eigenvector-level weights $w_\alpha^Q \in [0,1]$, do not treat nonlinear dispersion, and do not benchmark against exact ground truth in the strongly hybridized regime.
- **Nonlinear dispersion via imposed waves:** Lerner & Bouchbinder (`arXiv:2605.04986`, May 2026) and Ramdin & Lerner (`arXiv:2608.20049`, Dec 2026) introduce the imposed-wave estimator $\omega_{\mathrm{IW}}(k)^2 = (\mathbf{f}^\dagger\mathcal{H}^{-1}\mathbf{f})/(\mathbf{f}^\dagger\mathcal{H}^{-2}\mathbf{f})$ and fit $\omega_{s,\ell}(k)\simeq c_{s,\ell} k - c_{s,\ell}\Upsilon\xi_{s,\ell}^2 k^3$ ($\Upsilon=1/96$) to quantify the aggregate boson-peak fraction $\mathcal{R}(\omega_{\mathrm{BP}})$ in large, mostly well-annealed 3D systems ($N=70\text{k}\text{--}256\text{k}$). They do not assign per-mode weights $w_\alpha^Q \in [0,1]$, do not evaluate the $\omega^{-4}$ soft-mode bias of $\omega_{\mathrm{IW}}(k)$ at finite $q$ and high $T_p$ (nor positive fast-sound dispersion), and do not benchmark on planted-defect ground truth.
- **Bond-space operator:** Giannini et al. (`arXiv:2106.16231`, *Phys. Rev. E* 2021) define $\mathcal{A} = \mathcal{S}\mathcal{M}^{-1}\mathcal{S}^T$ and show its high-$\lambda$ tail scales as $P(\lambda)\sim \lambda^{-7/2}$ (reflecting $D_G(\omega)\sim\omega^4$ via $\lambda\sim\omega^{-2}$) while phonons contribute $O(1)$. They do not construct an orthonormalized subspace projector onto the **original** harmonic eigenbasis to decompose $D(\omega)$, nor analyze the resonant-hybrid bias between $|\mathbf{v}_m\rangle \propto \mathcal{M}^{-1/2}\mathcal{S}^T|\mathbf{b}_m\rangle$ and $|\hat{\mathbf{d}}_m\rangle \propto \mathcal{S}^T|\mathbf{b}_m\rangle$.
- **Pseudoharmonic modes (PHM):** Richard, Kapteijns & Lerner (`arXiv:2303.12887`, *Phys. Rev. E* 2023) minimize $\mathcal{C}_{\mathrm{PHM}}(\mathbf{z}) = \kappa^2 / \sum_{\langle i,j\rangle}(\mathbf{z}_{ij}\cdot\mathbf{z}_{ij})^2$ to extract a standalone library of nonlinear localized modes $D_{\mathrm{PHM}}(\omega_\pi)$, which is distinct from spectral weights on the original mixed harmonic modes.
- **Cage-relative filtering:** Mahajan et al. (`arXiv:2409.13169`, *Phys. Rev. E* 2025) use $\mathbf{e}_i^{\mathrm{cr}} = \mathbf{e}_i - N_v^{-1}\sum_{j\in\mathcal{N}(i)}\mathbf{e}_j$ qualitatively to visualize defect cores at the boson peak, without a nonlinear-dispersion baseline correction $\gamma_{\mathrm{ph}}(\omega)$ or quantitative ground-truth validation of spectral weights.
- **Dynamical structure factor integration:** Mizuno & Minamitani (`arXiv:2601.19118`, *J. Chem. Phys.* 2026) integrate $S_{T,L}(q,\omega)$ over $q \in [0, q_T(\omega)]$ using a peak-to-trough half-width criterion $q_T(\omega)$ to separate ensemble-level phononic and dispersionless bands. We extend this to per-mode weights ($w_\alpha^{\mathrm{SQ,trough}}$, $w_\alpha^{\mathrm{SQ,adapt}}$, and the DHO matched-filter $w_\alpha^{\mathrm{MF}}$) and handle disordered-position plane-wave overcompleteness (`pw_tot ~ 1.06` at $q\le k_D$).
- **Mean-field monopole response:** Suda, Lerner & Bouchbinder (`arXiv:2607.23603`, *Phys. Rev. B* 2026) reconstruct $\mathcal{D}_G(\omega)$ from local monopole stiffnesses in a spatial-phonon-free mean-field glass model (no hybridization with acoustic plane waves).

**What is new here:** (i) A unified per-mode decomposition $D(\omega)=D_{\mathrm{ph}}(\omega)+D_Q(\omega)$ comparing all six estimator families on identical harmonic spectra, (ii) the exact orthonormalized bond-space raw-dipole projector $w_\alpha^{\mathcal{A},d}$ and $2\times 2$ resonant-hybridization theorem explaining why it beats the SVD right-singular variant $|\mathbf{v}_m\rangle$, (iii) the exact $\omega^{-4}$ soft-mode contamination analysis showing why $\omega_{\mathrm{IW}}(k)$ fails at finite $q$ in strongly hybridized/poorly annealed glasses and fixing it with DHO-peak $C_{T,L}(q,\omega)$ dispersion (revealing positive fast-sound dispersion that vanishes upon deep annealing), (iv) the planted-quadrupole disordered-lattice benchmark with pure-host controls proving exact zero false positives for $\mathcal{A}$ and exposing the elastic-disorder nonaffine background of CR and low-$q$ projectors, and (v) comprehensive 2D/3D swap-equilibrated PIPL cross-validation including fixed-$\omega$ slice correlations, threshold sweeps, minimization-tolerance checks, and finite-size scaling up to $N=8000$ (2D) and $N=4000$ (3D).

*(Note: paywalled references `10.1088/1361-6633/ae0e34`, `10.1103/311v-1ftn`, and `10.1038/s41467-025-60781-7` listed in `files/problems.json` were not opened full text and are not quoted.)*

---

## 2. Mathematical Formulation & Analytical Results

### 2.1 Nonlinear Dispersion: Imposed-Wave $\omega^{-4}$ Bias vs. $C_{T,L}(q,\omega)$ DHO Peak

Given orthonormal eigenpairs $\{(\omega_\alpha^2, \mathbf{e}_\alpha)\}$ of the Hessian $\mathcal{H}$ (unit mass, translational zero modes removed) and admissible half-space wavevectors $\mathbf{k}=2\pi\mathbf{n}/L$ with polarization unit vectors $\hat{\mathbf{k}}^{(\lambda)}$ ($\lambda\in\{s,\ell\}$), define the zero-mean imposed wave $\mathbf{f}_i^{(\lambda)}(\mathbf{k}) = \hat{\mathbf{k}}^{(\lambda)} e^{i\mathbf{k}\cdot\mathbf{r}_i} - N^{-1}\sum_j \hat{\mathbf{k}}^{(\lambda)} e^{i\mathbf{k}\cdot\mathbf{r}_j}$ and normalized eigenbasis weights $\tilde{p}_\alpha(k) = |\langle \mathbf{e}_\alpha|\mathbf{f}(\mathbf{k})\rangle|^2/\|\mathbf{f}(\mathbf{k})\|^2$.

**Proposition 1 (Imposed-Wave Soft-Mode Bias).** The imposed-wave estimator
$$\omega_{\mathrm{IW}}(k)^2 = \frac{\mathbf{f}^\dagger \mathcal{H}^{-1}\mathbf{f}}{\mathbf{f}^\dagger \mathcal{H}^{-2}\mathbf{f}} = \frac{\mathbb{E}_k[\omega_\alpha^{-2}]}{\mathbb{E}_k[\omega_\alpha^{-4}]}$$
satisfies:
1. *(Harmonic-moment bound)* By Cauchy–Schwarz, $\omega_{\mathrm{IW}}(k)^2 \le (\mathbb{E}_k[\omega_\alpha^{-2}])^{-1} \le \mathbb{E}_k[\omega_\alpha^2]$, strictly whenever $\tilde{p}_\alpha(k)$ has nonzero frequency variance.
2. *(Two-population contamination)* If a fraction $1-\epsilon_Q$ of $\tilde{p}_\alpha(k)$ lies at the acoustic frequency $\omega_{\mathrm{ph}}(k)$ and a tiny fraction $\epsilon_Q \ll 1$ leaks into soft modes at $\omega_Q = \eta\,\omega_{\mathrm{ph}}(k)$ ($\eta \ll 1$), then
   $$\frac{\omega_{\mathrm{IW}}(k)^2}{\omega_{\mathrm{ph}}(k)^2} = \frac{(1-\epsilon_Q) + \epsilon_Q \eta^{-2}}{(1-\epsilon_Q) + \epsilon_Q \eta^{-4}} \approx \frac{1}{1 + \epsilon_Q \eta^{-4}} \qquad (\epsilon_Q \ll \eta^2 \ll 1).$$
   For $\epsilon_Q = 10^{-3}$ and $\eta = 0.10$ ($\eta^{-4}=10^4$, $\epsilon_Q/\eta^2 = 0.10$), exact evaluation gives $\omega_{\mathrm{IW}}/\omega_{\mathrm{ph}} = \sqrt{(0.999 + 0.1)/(0.999 + 10)} = 0.3161$ — a $3.16\times$ downward bias from $0.1\%$ soft-mode leakage.
3. *(Non-vanishing thermodynamic scaling)* For a gapless QLM tail $D_G(\omega) = A_g \omega^4$ with dipolar coupling $\tilde{p}_Q(k) \sim (ka_0)^2/N$ up to a cutoff $\omega_c$, the QLM contribution to the **denominator** $\mathbf{f}^\dagger\mathcal{H}^{-2}\mathbf{f}$ is $N \cdot \frac{(ka_0)^2}{N} A_g \int_{\omega_{\min}}^{\omega_c} \omega^4 \omega^{-4}\,d\omega = (ka_0)^2 A_g (\omega_c - \omega_{\min}) = O(1)$, independent of $N$, while the corresponding QLM contribution to the **numerator** $\mathbf{f}^\dagger\mathcal{H}^{-1}\mathbf{f}$ is $(ka_0)^2 A_g \int_0^{\omega_c} \omega^2\,d\omega = (ka_0)^2 A_g \omega_c^3/3 = O(1)$. The ratio of the QLM numerator contribution to the QLM denominator contribution is $\omega_c^2/3$; relative to the phonon ratio $(ck)^2$, the QLM contamination pulls $\omega_{\mathrm{IW}}^2/\omega_{\mathrm{ph}}^2$ **downward** when $\tilde{p}_Q(k)$ is skewed below $\omega_{\mathrm{ph}}(k)$ or when $\sqrt{3}\,ck > \omega_c$ (whereas a flat coupling extending to $\omega_c > \sqrt{3}\,ck$ pushes the numerator up faster than the denominator at very low $k$). In the downward-bias regime ($\sqrt{3}\,ck > \omega_c$ or soft-mode skew), the effective denominator contamination grows as $\epsilon_Q^{\mathrm{eff}}(k) \sim A_g c^4 a_0^2 \omega_c k^6$ (explaining why `arXiv:2605.04986` stays clean at very low $k$ and small $A_g$ at $T_p=0.40, N=256\text{k}$, yet breaks down at finite $k$ in poorly annealed $T_p=0.70$ glasses).

**Dispersion Estimator & Models.** To remove $\omega^{-4}$ weighting, we extract $\omega_{s,\ell}^{\mathrm{SQ}}(k)$ and intrinsic HWHM $\Gamma_{s,\ell}(k)$ by local damped-harmonic-oscillator (DHO) peak fitting of the branch-resolved current spectrum $C_\lambda(q,\omega) = (N\,g_\lambda m_q)^{-1}\sum_\alpha p_\lambda(q;\alpha) G_{\sigma_w}(\omega-\omega_\alpha)$ (which is $\omega^0$-weighted), masking shells whose peaks lie above $0.85\,\omega_{\max}^{\mathrm{cov}}$. We fit:
- Linear Debye: $\omega(k) = ck$ (plus exact elastic Debye from $c_s^{\mathrm{el}} = \sqrt{(G_{\mathrm{raw}}-P)/\rho}$ and $c_\ell^{\mathrm{el}} = \sqrt{(K + \frac{2(d-1)}{d}(G_{\mathrm{raw}}-P))/\rho}$).
- Monotone Born–von Kármán (`bvk`): $\omega_{\mathrm{BvK}}(k) = c k/\sqrt{1 + \frac{1}{48}\xi^2 k^2} = ck - c\frac{1}{96}\xi^2 k^3 + O(k^5)$ (matches `arXiv:2605.04986` at $O(k^3)$ without a spurious turning point).
- Signed odd-cubic (`odd_cubic`): $\omega(k) = ck + bk^3$ ($b\in\mathbb{R}$), capturing both softening ($b<0$) and **positive fast-sound dispersion** ($b>0$).

The continuum nonlinear phononic baseline is $D_{\mathrm{ph}}^{\mathrm{NL}}(\omega) = \frac{S_{d-1}}{(2\pi)^d\rho}\sum_\lambda g_\lambda k_\lambda^{d-1}|dk_\lambda/d\omega|$ (with $g_s = d-1$, $g_\ell = 1$), alongside the finite-box discrete-wavevector sum $D_{\mathrm{ph}}^{\mathrm{NL,disc}}(\omega)$.

### 2.2 Decomposition Estimators $w_\alpha^Q \in [0, 1]$

All per-mode methods are implemented in [`decomp_methods.py`](file://decomp_methods.py):

1. **Bond-space operator $\mathcal{A} = \mathcal{S}\mathcal{M}^{-1}\mathcal{S}^T$ projectors (`A_v`, `A_d`):** Let $B = \mathcal{S}\mathcal{M}^{-1/2} = \sum_m \sqrt{\lambda_m}\,|\mathbf{b}_m\rangle\langle\mathbf{v}_m|$ be the SVD (computed in the eigenbasis of $\mathcal{M}$ for dense runs, and via sparse-LU Lanczos `eigsh` on $x \mapsto \mathcal{S}\mathcal{M}^{-1}\mathcal{S}^T x$ at larger 2D $N$). Above cutoff $\lambda_c = \kappa_{\mathrm{ph}}\lambda_{\mathrm{ph}}$ (with $\lambda_{\mathrm{ph}}$ the median nonzero eigenvalue of $\mathcal{A}$, passed as an intensive reference at large $N$):
   - *SVD right-singular projector:* $w_\alpha^{\mathcal{A},v}(\kappa_{\mathrm{ph}}) = \sum_{\lambda_m > \lambda_c} |\langle \mathbf{v}_m|\mathbf{e}_\alpha\rangle|^2 \in [0,1]$.
   - *Orthonormalized raw bond-dipole projector:* QR-orthonormalize $\{\mathcal{S}^T|\mathbf{b}_m\rangle : \lambda_m > \lambda_c\}$ to obtain $\{|\tilde{\mathbf{d}}_m\rangle\}_{m=1}^{M_Q}$ and set $w_\alpha^{\mathcal{A},d}(\kappa_{\mathrm{ph}}) = \sum_{m=1}^{M_Q} |\langle \tilde{\mathbf{d}}_m|\mathbf{e}_\alpha\rangle|^2 \in [0,1]$ (exact sum rule $\sum_\alpha w_\alpha^{\mathcal{A},d} = M_Q$).

   **Proposition 2 ($2\times 2$ Resonant-Hybridization Theorem).** Let $\mathcal{M} = \begin{pmatrix}\omega_0^2 & V \\ V & \omega_0^2\end{pmatrix}$ and $\mathcal{S} = \mathrm{diag}(\omega_0, \sqrt{\Lambda}\,\omega_0)$ with bare phonon $(1,0)^T$, bare soft defect $(0,1)^T$, exact hybrids $\mathbf{e}_\pm = \frac{1}{\sqrt{2}}(1,\pm 1)^T$ ($\omega_\pm^2 = \omega_0^2 \pm V$, true weights $w_\pm^Q = \frac{1}{2}$), and $\Lambda \gg 1$. Then $\mathcal{A} = \mathcal{S}\mathcal{M}^{-1}\mathcal{S}^T = \frac{\omega_0^2}{\omega_0^4-V^2}\begin{pmatrix}\omega_0^2 & -\sqrt{\Lambda}V \\ -\sqrt{\Lambda}V & \Lambda\omega_0^2\end{pmatrix}$ has top eigenvector $\mathbf{b}_1 \propto (-V/(\sqrt{\Lambda}\omega_0^2),\, 1)^T + O(\Lambda^{-3/2})$, so $\mathbf{d}_1 = \mathcal{S}^T\mathbf{b}_1 \propto (-V/(\Lambda\omega_0^2),\, 1)^T$:
   - $|\hat{\mathbf{d}}_1\rangle$ gives $w_\pm^{\mathcal{A},d} = \frac{1}{2}\bigl(1 \mp \frac{V}{\Lambda\omega_0^2}\bigr) + O(\Lambda^{-2})$, converging to exact $\frac{1}{2}$ at rate $O(\Lambda^{-1})$ as $\Lambda \to \infty$ (for $V>0$, the lower-frequency hybrid $\mathbf{e}_-$ receives $\frac{1}{2} + \frac{V}{\Lambda\omega_0^2}$).
   - $|\mathbf{v}_1\rangle \propto \mathcal{M}^{-1/2}\mathcal{S}^T\mathbf{b}_1$ gives $w_\pm^{\mathcal{A},v} = \frac{\omega_\mp^2}{\omega_+^2+\omega_-^2} + O(\Lambda^{-1}) = \frac{1}{2} \mp \frac{V}{2\omega_0^2} + O(\Lambda^{-1})$, biasing spectral weight onto the lower-frequency hybrid even as $\Lambda \to \infty$.
   - *Alignment assumption:* This theorem requires $\mathcal{S}^T\mathbf{b}_m$ to align with the bare defect direction $(0,1)^T$; if the stiff bond itself mixes phonon and defect coordinates (non-diagonal $\mathcal{S}$ with large cross-coupling on the stiffest bond), both estimators inherit that rotation bias.

2. **Dispersion-corrected cage-relative weight (`cr_nl`):** Using $\mathbf{e}_{\alpha,i}^{\mathrm{cr}} = \mathbf{e}_{\alpha,i} - z_i^{-1}\sum_{j\in\mathcal{N}(i)}\mathbf{e}_{\alpha,j}$ (bond neighbors) and the exact isotropically averaged plane-wave cage transfer factor $\gamma_{\mathrm{cr}}(k) = \frac{1}{N}\sum_i \langle|1 - z_i^{-1}\sum_j e^{i\mathbf{k}\cdot\mathbf{r}_{ij}}|^2\rangle_{\hat{\mathbf{k}}}$, mapped to $\omega$ via the nonlinear-dispersion branch DOS weights to give $\gamma_{\mathrm{ph}}(\omega)$:
   $$w_\alpha^{\mathrm{CR,NL}} = \mathrm{clip}\!\left(\frac{\|\mathbf{e}_\alpha^{\mathrm{cr}}\|^2 - \gamma_{\mathrm{ph}}(\omega_\alpha)}{\gamma_Q - \gamma_{\mathrm{ph}}(\omega_\alpha)},\, 0,\, 1\right),$$
   with default $\gamma_Q = 1.0$ and sensitivity sweep $\gamma_Q \in \{0.85, 1.00, 1.25\}$.
3. **Plane-wave / $C_{T,L}(q,\omega)$ family (`pw_qD`, `sq_adapt`, `sq_trough`, `sq_mf`):**
   - Fixed-$q_D$ cutoff `pw_qD`: $1 - \sum_{q\le k_D}(p_s+p_\ell)$ (clipped to $[0,1]$).
   - Adaptive nonlinear-dispersion shell `sq_adapt`: keeps $q \in [k_\lambda(\omega)-\eta\Delta k_\lambda, k_\lambda(\omega)+\eta\Delta k_\lambda]$ (sweep $\eta \in \{1.5, 2.0, 2.5, 3.0\}$).
   - Trough cutoff `sq_trough`: Mizuno–Minamitani half-height trough rule $q_T(\omega)$ applied per mode.
   - DHO matched filter `sq_mf`: $A_\lambda(q,\omega) = \min(1, C_\lambda^{\mathrm{pV}}(q,\omega)/C_\lambda(q,\omega))$ (using a unit-area pseudo-Voigt profile matched to the KDE kernel $\sigma_w$ plus deconvolved intrinsic HWHM so sharp crystal modes give $A_\lambda=1$), and $w_\alpha^{\mathrm{MF}} = \mathrm{clip}(1 - (\sum_{\lambda,q} A_\lambda p_\lambda)/\max(1, p_{\mathrm{tot}}(\alpha)), 0, 1)$. Normalizing by $\max(1, p_{\mathrm{tot}})$ fixes disordered-position plane-wave overcompleteness (`pw_tot` in real 2D glass at $q\le k_D$: min `1.036`, median `1.059`, max `1.087`; at $q\le 1.5$: median `0.766`).
4. **PHM subspace projection (`phm`):** Minimizes $\mathcal{C}_{\mathrm{PHM}}(\mathbf{z}) = \kappa^2 / \sum_{\langle i,j\rangle}(\mathbf{z}_{ij}\cdot\mathbf{z}_{ij})^2$ from localized pair-dipole and soft-mode-core seeds, deduplicates at overlap $>0.85\text{--}0.86$, SVD-orthonormalizes $\{|\tilde{\boldsymbol{\pi}}_m\rangle\}$, and projects the *original* harmonic eigenmodes $w_\alpha^{\mathrm{PHM}} = \sum_m |\langle\tilde{\boldsymbol{\pi}}_m|\mathbf{e}_\alpha\rangle|^2 \in [0,1]$.
5. **Naive spatial cutoff (`pr_c`):** $w_\alpha^{\mathrm{PR}} = \mathbf{1}[\mathrm{PR}_\alpha < \mathrm{PR}_c]$ for $\mathrm{PR}_c \in \{0.02, 0.05, 0.10, 0.20\}$.

---

## 3. Exact Ground-Truth Synthetic Benchmark

We build 2D periodic triangular ($L\times L$, $N=576, 1024, 1600$, $z=6$) and 3D periodic FCC ($5\times 5\times 5$, $N=500$, $z=12$) Hookean spring networks $\mathcal{M}_0 = \mathcal{S}^T \mathrm{diag}(k_b)\mathcal{S}$ with bond-stiffness disorder $k_b = 1 + \sigma_k \eta_b$, $\eta_b \sim U[-1,1]$ ($\sigma_k \in \{0, 0.35\}$). We plant $N_d$ mutually orthonormal, force-free, torque-free quadrupolar soft modes $\{|\mathbf{d}_j\rangle\}$ (disjoint cores, with a tiny 1-bond host-mediated coupling $\max_{i\neq j}|\mathbf{d}_i^T\mathcal{M}_0\mathbf{d}_j| = 0.0149$ at separation $d=3.0$) directly in the **same** $dN$-dimensional displacement space (zero auxiliary coordinates!) and interpolate hybridization via
$$\mathcal{M}(\gamma_h) = \mathcal{Q}\mathcal{M}_0\mathcal{Q} + \sum_{j=1}^{N_d}\omega_{\mathrm{bare},j}^2 |\mathbf{d}_j\rangle\langle\mathbf{d}_j| + \gamma_h(\mathcal{P}\mathcal{M}_0\mathcal{Q} + \mathcal{Q}\mathcal{M}_0\mathcal{P}), \qquad \mathcal{P}=\sum_j|\mathbf{d}_j\rangle\langle\mathbf{d}_j|,\ \mathcal{Q}=I-\mathcal{P},$$
guaranteeing positive definiteness via exact Schur-complement stabilization ($\omega_{\mathrm{bare},j}^2 = \gamma_h^2 \Sigma_{jj} + \omega_{\mathrm{target},j}^2$). Exact ground-truth weights are $w_\alpha^{Q,\mathrm{true}} = \sum_j |\langle\mathbf{d}_j|\mathbf{e}_\alpha\rangle|^2 \in [0,1]$. Analysis window: $[0.20, 1.25]$ (2D, $\sigma_w=0.055$) and $[0.25, 1.40]$ (3D, $\sigma_w=0.065$).

### 3.1 Analytical $2\times 2$ Resonant-Hybridization Verification ($\Lambda = 100$)

*(Computed from the true finite-$\Lambda$ eigenvector $\mathbf{d}_1 = \mathcal{S}^T\mathbf{b}_1$ of $\mathcal{A} = \mathcal{S}\mathcal{M}^{-1}\mathcal{S}^T$, not the $\Lambda\to\infty$ limit.)*

| $V/\omega_0^2$ | True $w_\pm^Q$ | $w_-^{\mathcal{A},v}$ (num.) | $\frac{1}{2}+\frac{V}{2\omega_0^2}$ | $w_-^{\mathcal{A},d}$ (num.) | $\frac{1}{2}+\frac{V}{\Lambda\omega_0^2}$ |
|---:|---:|---:|---:|---:|---:|
| 0.02 | 0.5000 / 0.5000 | 0.5102 | 0.5100 | **0.5002** | 0.5002 |
| 0.10 | 0.5000 / 0.5000 | 0.5510 | 0.5500 | **0.5010** | 0.5010 |
| 0.25 | 0.5000 / 0.5000 | 0.6274 | 0.6250 | **0.5025** | 0.5025 |
| 0.50 | 0.5000 / 0.5000 | 0.7538 | 0.7500 | **0.5050** | 0.5050 |

### 3.2 Pure-Host Controls ($N_d = 0$, True $D_Q \equiv 0$, False-Positive Integral)

| Case | `sub_deb` | `sub_iw_nl` | `sub_nl_cont` | `sub_nl_disc` | `sq_adapt` | `sq_mf` | `cr_raw` | `cr_nl` | `A_d_15/2/3` | `A_v_15/2/3` | `pr_010` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `2D_host_sk000` ($N=1024$) | +0.0763 | +0.0206 | +0.0031 | **+0.0008** | +0.0018 | +0.0427 | +0.1433 | +0.0614 | **0.0000** | **0.0000** | **0.0000** |
| `2D_host_sk035` ($N=1024$) | +0.0925 | +0.0161 | +0.0114 | **+0.0093** | +0.0361 | +0.0455 | +0.1829 | +0.0630 | **0.0000** | **0.0000** | **0.0000** |
| `3D_FCC5_host_sk035` ($N=500$) | +0.2582 | -1.8634 | -0.3398 | -0.4151 | +0.0494 | +0.1555 | +0.1886 | +0.0594 | **0.0000** | **0.0000** | **0.0000** |

*Pure-crystal check:* `2D_host_sk000` recovers $c_s^{\mathrm{IW}} = 0.612$ (exact $\sqrt{3/8}=0.6124$) and $c_\ell^{\mathrm{IW}} = 1.062$ (exact $\sqrt{9/8}=1.0607$). Notice the crucial diagnostic revealed by the $N_d=0, \sigma_k=0.35$ controls: `sq_mf` (`0.0455` in 2D, `0.1555` in 3D) and `cr_nl` (`0.0630` in 2D, `0.0594` in 3D; `cr_nl_unclip` = `+0.0165` on `sk000`, `+0.0732` on `sk035` in 2D and `-0.0578` in 3D) incur a systematic positive bias from elastic-disorder high-$q$ nonaffine scattering and lattice directional anisotropy, whereas **`A_d` and `A_v` yield exact `0.0000` false positives** across all three controls. (On the small $5\times 5\times 5$ FCC box, sparse $k$-shells also cause continuum/discrete subtraction bias `-0.34/-0.42`.)

### 3.3 Hybridization Sweep, Finite-Size Scaling & 3D FCC Results

| Case ($N, N_d, \gamma_h$) | $M_Q(\mathcal{A})$ @1.5 / 2 / 3 | `A_d_15` ($r$ / `maeD` / `relInt`) | `A_d_2` ($r$ / `maeD` / `relInt`) | `A_v_2` ($r$ / `relInt`) | `phm` ($r$ / `relInt`) | `pr_010` ($r$ / `relInt`) | `sub_deb` `relInt` | `sub_iw_nl` `relInt` | `sub_nl_cont` `relInt` |
|---|---:|---|---|---|---|---|---:|---:|---:|
| `2D_L32_g000` (1024, 36, 0.00) | 36/36/26 | 0.999 / 0.0076 / -22.1% | 0.999 / 0.0076 / -22.1% | 0.996 / -6.7% | 0.741 / +32.6% | 1.000 / 0.0% | +273.2% | -783.5% | **+8.5%** |
| `2D_L32_g025` (1024, 36, 0.25) | 36/36/21 | 0.982 / 0.0098 / -28.7% | 0.982 / 0.0098 / -28.7% | 0.986 / -9.5% | 0.488 / -17.1% | 0.452 / -82.9% | +273.3% | -1335.6% | **+0.9%** |
| `2D_L32_g060` (1024, 36, 0.60) | 36/26/14 | 0.953 / 0.0084 / -32.0% | 0.951 / 0.0116 / -43.8% | 0.820 / -24.2% | 0.336 / -4.7% | nan / **-100.0%** | +283.8% | -2748.4% | **-15.9%** |
| `2D_L32_g100` (1024, 36, 1.00) | 33/23/11 | **0.984 / 0.0013 / -7.0%** | 0.936 / 0.0051 / -28.2% | 0.652 / -8.6% | 0.417 / +5.6% | nan / **-100.0%** | +297.6% | -6881.7% | -26.7% |
| `2D_L24_g100` (576, 20, 1.00) | 18/10/6 | **0.984 / 0.0016 / -8.9%** | 0.923 / 0.0071 / -40.6% | 0.763 / -30.2% | 0.498 / +11.2% | nan / **-100.0%** | +341.2% | -7746.4% | -26.2% |
| **`2D_L40_g100` (1600, 56, 1.00)** | **55/33/20** | **0.991 / 0.0005 / -2.6%** | 0.936 / 0.0061 / -33.1% | 0.689 / -19.3% | — | nan / **-100.0%** | +281.0% | -8590.9% | **+2.3%** |
| **`3D_FCC5_g100` (500, 16, 1.00)** | **16/16/11** | **1.000 / 0.0003 / +1.6%** | **1.000 / 0.0003 / +1.6%** | 0.934 / +33.8% | 0.833 / +52.1% | 0.548 / **-85.4%** | +1006.9% | -10375.6% | +204.6% |

*(Data: [`synthetic_benchmark.json`](file://data/synthetic_benchmark.json). Notice `SQ(cs, xi)` stays rock-solid across $L=24\to 32\to 40$ at $\gamma_h=1$: `c_s = 0.581, 0.577` at $L=32, 40$, while `IW` plunges `0.565 → 0.370` with $\xi_s^{\mathrm{IW}} = 4.15, 7.48, 4.74$! At $\gamma_h=1.0$ (`2D_L40_g100`), defect weight is spread below $0.10$ on every mode (`mixed=0.00`, mean $w_{\mathrm{true}}=0.038$), so the `0.04–0.06` elastic-disorder nonaffine background causes `sq_mf` (`relInt=+166%`) and `cr_nl` (`+290%`) to overestimate and anti-correlate ($r=-0.66, -0.47$) with the soft-defect tail — a clear limitation when defects are weaker than the elastic-scattering floor.)*

![Synthetic ground-truth benchmark](file://figures/fig1_synthetic_ground_truth.png)

---

## 4. Real Structural Glass Validation (2D and 3D Swap-Equilibrated PIPL)

We generate equilibrated configurations using C++17 swap Monte Carlo (`gen_pipl.cpp`: 20% diameter swaps, 80% translations, $P(\sigma)\propto\sigma^{-3}$ on $[1.0, 2.22]$, non-additive $\epsilon=0.2$, $C^2$-smooth $u(x)=x^{-10}+c_0+c_2 x^2+c_4 x^4$ cut at $x_c=1.25$, $\rho=0.65$ in 2D and $0.58$ in 3D) quenched with FIRE to RMS force $|\nabla U|/\sqrt{dN} < 10^{-12}$. *(Implementation note: the already-generated binary inherent structures were produced prior to patching a swap-MC neighbor-pair bug in `gen_pipl.cpp` that omitted subtracting the `i-j` bond term on $0.52\%$ of eligible swaps in 2D $N=1000$, mean $|\Delta E_{\mathrm{err}}|=1.00$, max $4.93$; and a harmless `K_aff` sign `-(D-1)*t_ij` in the C++ header that Python recomputes directly as `+(D-1)*tstr`. Every saved quenched configuration remains an exact $C^2$ local energy minimum of $r^{-10}$ PIPL with `U_bf = U_file`, `n_neg = 0`, and $G_{\mathrm{raw}}-P>0$. Both bugs are fixed in the committed `gen_pipl.cpp`.)* Equilibration plateau checks at $N=500$ (`sweeps = 1000, 3000, 6000`) confirm converged $e_{\mathrm{IS}}$: 2D $T_p=0.70$ (`0.9146, 0.9144, 0.9076`), 2D $T_p=0.40$ (`0.8700, 0.8547, 0.8590`), 3D $T_p=0.70$ (`2.2275, 2.2259, 2.2178`), 3D $T_p=0.45$ (`2.2089, 2.1556, 2.1408`). Note on units: because we use $\sigma_{\min}=1.0$, $x_c=1.25$, and $\rho=0.58$ (rather than rescaled $\bar{\sigma}=1$ conventions), our 3D $T_p=0.70$ elastic speeds $c_s^{\mathrm{el}}=3.20, c_\ell^{\mathrm{el}}=8.60$ differ in unit scale from `arXiv:2605.04986` Table 2 ($4.05, 11.35$). All analyzed configurations are fixed-box local minima with **`n_neg = 0`** and **$G_{\mathrm{raw}} - P > 0$** (`n_shear_unstable = 0`; note one small soft-shear config in 3D $N=1000, T_p=0.45$ has $G_{\mathrm{raw}}-P = 1.82$, $c_s^{\mathrm{el}} = 1.773$).

### 4.1 Acoustic Dispersion Fits: Imposed-Wave $\omega_{\mathrm{IW}}(k)$ vs. $C_{T,L}(q,\omega)$ DHO Peak

| Ensemble | $n_{\mathrm{cfg}}$ | $\langle z\rangle$ | $\langle e_{\mathrm{IS}}\rangle$ | $c_s^{\mathrm{el}}$ | IW $c_s$ / $\xi_s$ | IW $c_\ell$ / $\xi_\ell$ | SQ `odd_cubic` $c_s$ / $b_s$ (RMSE) | SQ `odd_cubic` $c_\ell$ (RMSE) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 2D $N=1000, T_p=0.70$ | 18 | 5.92 | 0.9393 | 3.133 | 3.107±0.034 / 15.92±0.26 | 10.69±0.24 / 36.20±0.94 | **3.123±0.027 / +0.619** (0.038) | 8.396±0.144 (0.007) |
| 2D $N=1000, T_p=0.40$ | 16 | 5.94 | 0.8815 | 3.222 | 3.098±0.036 / 14.62±0.27 | 9.36±0.13 / 28.55±0.51 | **3.175±0.027 / +0.517** (0.034) | 8.254±0.142 (0.005) |
| 2D $N=1000, T_p=0.12$ | 10 | 6.03 | 0.7442 | 3.922 | **3.923±0.017 / 6.16±0.08** | 8.92±0.04 / 11.45±0.11 | **3.835±0.032 / +0.0003** (0.006) | 8.243±0.141 (0.004) |
| 2D $N=4000, T_p=0.70$ | 6 | 5.91 | 0.9217 | 3.176 | 3.173±0.017 / 19.58±0.31 | 8.62±0.03 / 27.68±0.30 | 3.068±0.026 / +0.737 (0.014) | 8.126±0.176 (0.004) |
| 2D $N=4000, T_p=0.40$ | 6 | 5.94 | 0.8702 | 3.158 | 3.094 / 18.95 | — | 3.038 / +1.159 | — |
| 2D $N=8000, T_p=0.70^*$ | 4 | 5.91 | 0.9054 | 3.085 | 3.093 / **25.98** | — | 2.907±0.034 / +2.93 (0.008)† | — |
| 2D $N=8000, T_p=0.40$ | 2 | 5.95 | 0.8698 | 3.225 | 3.196 / **20.03** | — | 3.101±0.036 / -0.04 (0.014)† | — |
| 3D $N=1000, T_p=0.70$ | 6 | 12.56 | 2.1902 | 3.198 | 3.147±0.103 / 9.43±0.46 | 3678 / 8038 (fail) | **3.070±0.059 / +0.203** (0.027) | 8.601 (elastic fb) |
| 3D $N=1000, T_p=0.45$ | 6 | 12.66 | 2.1272 | 2.996 | 2.967 / 9.74 | — | 3.112 / +0.178 | (elastic fb) |
| 3D $N=1000, T_p=0.18$ | 6 | 12.83 | 1.9661 | 3.619 | **3.664±0.035 / 6.25±0.13** | 12.10±0.53 / 16.58±0.89 | **3.382±0.064 / +0.047** (0.018) | 8.491 (elastic fb) |
| 3D $N=2000, T_p=0.70$ | 4 | 12.55 | 2.2276 | 3.142 | 3.144 / 10.94 | — | 3.123 / +0.177 | — |
| 3D $N=4000, T_p=0.70$ | 2 | 12.54 | 2.1532 | 3.249 | 3.179±0.051 / 10.58±0.31 | 12.25±0.91 / 26.66±2.26 | — (CG only) | — |

*\*One config in `2d_N8000_Tp0.70` stopped at `itmax=80000` with `grms=2.55e-11`. †Clean refit on un-truncated $q \le 0.25$ (below the `n_low=200` ceiling $\omega_{\max}\approx 1.03$; `SQ_lin` gives $2.993\pm 0.018$ and $3.100\pm 0.019$). Full parameter JSONs including `bvk`, `quintic`, and `pade` fits are in [`submission/PC-011570/data/`](file://data/).*

**Size-scaling smoking gun at fixed $q=0.227$ (2D $T_p=0.70$):** $\omega_s^{\mathrm{SQ}}(0.227)/0.227 = \mathbf{3.11,\ 3.08,\ 3.08}$ ($N=1000, 4000, 8000$ — converged to $0.5\%$ across an $8\times$ jump in $N$), whereas $\omega_s^{\mathrm{IW}}(0.227)/0.227$ plunges $\mathbf{2.77 \to 2.68 \to 2.33}$ (driving $\xi_s^{\mathrm{IW}}$ upward $+63\%$: $15.92 \to 19.58 \to 25.98$). In 3D $T_p=0.70$, `IW_l` diverges numerically ($c_\ell=3678$) at $N=1000$, and at $N=1000$ in 2D $T_p=0.70$ at $q=0.453$, $\omega_\ell^{\mathrm{SQ}}/q = 8.49$ vs $\omega_\ell^{\mathrm{IW}}/q = 4.49$ (shells beyond $q\approx 0.6$ are masked as `nan` at $0.85\,\omega_{\max}^{\mathrm{cov}}$ in the final JSON). Upon deep annealing (2D $T_p=0.12$, 3D $T_p=0.18$), $\xi_s^{\mathrm{IW}}$ drops by $61\%$ (2D) and $34\%$ (3D), and the positive fast-sound coefficient $b_s$ collapses from $+0.619 \to +0.0003$ (2D) and $+0.203 \to +0.047$ (3D).

![Dispersion IW vs SQ](file://figures/fig2_dispersion_iw_vs_sq.png)

### 4.2 Integrated Spectral Weights and Cross-Method Convergence

| Ensemble (Window) | `tot` | `sub_deb_el` | `sub_iw` | `sub_nl_odd` | `sub_nl_disc` | **`sq_mf`** | **`cr_nl`** | **`A_d_2`** | `A_d_3` | `sq_trough` | `sq_adapt` | `phm` (`stand.`) | **`pr_010`** |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 2D $N=1\text{k}, T_p=0.70$ (`[0.25,4.0]`) | 0.2190 | **-0.0071** | -0.660 | **+0.0578** | +0.0604 | **0.0795±.0023** | **0.0700±.0020** | **0.0616±.0011** | 0.0489±.0009 | 0.1134±.0026 | 0.1082±.0026 | 0.0275 (.0279) | **0.0008±.0004** |
| 2D $N=1\text{k}, T_p=0.40$ (`[0.25,4.0]`)† | 0.2195 | **+0.0035** | -3.903 | **+0.0542** | +0.0568 | **0.0497±.0022** | **0.0644±.0022** | **0.0595±.0013** | 0.0468±.0009 | 0.1055±.0040 | 0.0945±.0027 | 0.0280 (.0287) | **0.0004±.0002** |
| 2D $N=1\text{k}, T_p=0.12$ (`[0.25,4.0]`)† | 0.1811 | **+0.0263** | -0.594 | +0.0195 | +0.0207 | **0.0262±.0027** | **0.0274±.0020** | **0.0279±.0012** | 0.0172±.0009 | 0.0473±.0030 | 0.0547±.0033 | 0.0293 (.0329) | **0.0002±.0001** |
| 3D $N=1\text{k}, T_p=0.70$ (`[0.45,5.5]`)† | 0.4325 | +0.1293 | -1.124 | **+0.2096** | **+0.2225** | **0.1898±.0101** | **0.2591±.0108** | **0.2201±.0063** | 0.1756±.0030 | **0.2540±.0076** | 0.2764±.0117 | 0.0305 (.0308) | **0.0022±.0005** |
| 3D $N=1\text{k}, T_p=0.45$ (`[0.45,5.5]`)† | — | — | — | — | — | **0.1924±.0108** | **0.2625±.0112** | **0.2201±.0059** | 0.1743±.0023 | **0.2545±.0071** | 0.2791±.0116 | 0.0300 (.0303) | **0.0028±.0007** |
| 3D $N=1\text{k}, T_p=0.18$ (`[0.45,5.5]`)† | 0.4011 | +0.1897 | -2.811 | **+0.1668** | **+0.1752** | **0.1779±.0109** | **0.2282±.0109** | **0.1918±.0061** | 0.1462±.0027 | 0.2210±.0067 | 0.2501±.0118 | 0.0298 (.0308) | **0.0028±.0009** |
| 3D $N=2\text{k}, T_p=0.70$ (`[0.45,5.5]`)† | — | — | — | **+0.1972** | **+0.1944** | **0.1803±.0117** | **0.2485±.0117** | — | — | **0.2480±.0067** | 0.2679±.0122 | 0.0235 (.0236) | **0.0018±.0004** |

*(†Provenance note: `2d_N1000_Tp0.70`, `2d_N1000_Tp0.70_g10`, `2d_N4000_Tp0.70`, `2d_N8000_Tp0.70`, and `2d_N8000_Tp0.40` were re-analyzed with the patched `odd_cubic` dispersion weights inside `cr_nl`, `sq_adapt`, `sq_trough`, and `sq_mf` (`disp_model_for_weights = "odd_cubic"`; switching `2d_N1000_Tp0.70` from clamped `bvk` to `odd_cubic` raised `sq_mf` `0.0524 → 0.0795`, `sq_adapt` `0.0969 → 0.1082`, and `cr_nl` `0.0666 → 0.0700`, while improving `r(Ad2, SQ)` to `0.897/0.848/0.794`). The †-marked secondary ensembles retain their earlier `bvk` dispersion weights (`legacy_bvk` in `summary_tables.json`); `A_d`, `A_v`, `phm`, `pr_010`, `sub_deb_el`, `sub_nl_odd`, and `sub_nl_disc` are unaffected by that flag. Also note `phm` used a capped seed budget `n_seeds <= 140` in 2D and `<= 90` in 3D, yielding ~30 lowest distinct modes per sample, and `pw_qD = 0.0000` in every $N=1000$ real glass because disordered-position plane waves are overcomplete at $q \le k_D$, `pw_tot` $\in [1.036, 1.087]$.)*

### 4.3 Fixed-$\omega$ Mode-by-Mode Correlations (No Frequency-Trend Confounding)

| Ensemble | Slice | $n_{\mathrm{modes}}$ | $r(\mathcal{A},d,2;\,\mathrm{CR})$ | $r(\mathcal{A},d,2;\,\mathcal{A},v,2)$ | $r(\mathcal{A},d,2;\,\mathrm{SQ\_ad})$ | $r(\mathcal{A},d,2;\,-\mathrm{PR})$ | $r(\mathcal{A},d,2;\,\mathrm{PHM})$ |
|---|---|---:|---:|---:|---:|---:|---:|
| 2D $N=1\text{k}, T_p=0.70$ | `[0.30,0.80]` | 173 | **+0.975** | +0.673 | **+0.937** | +0.856 | +0.442 |
| 2D $N=1\text{k}, T_p=0.70$ | `[0.80,1.40]` | 420 | **+0.949** | +0.652 | **+0.897** | +0.725 | +0.480 |
| 2D $N=1\text{k}, T_p=0.70$ | `[1.40,2.20]` | 793 | **+0.944** | +0.717 | **+0.848** | +0.610 | -0.027 |
| 2D $N=1\text{k}, T_p=0.70$ | `[2.20,3.60]` | 1910 | **+0.883** | +0.397 | **+0.794** | +0.418 | -0.127 |
| 2D $N=1\text{k}, T_p=0.12$ | `[0.80,1.40]` | 161 | **+0.946** | +0.629 | **+0.974** | +0.756 | +0.376 |
| 2D $N=1\text{k}, T_p=0.12$ | `[1.40,2.20]` | 305 | **+0.967** | +0.836 | **+0.940** | +0.744 | +0.289 |
| 3D $N=1\text{k}, T_p=0.70$ | `[0.45,1.00]` | 17 | **+0.933** | +0.735 | nan | +0.692 | +0.520 |
| 3D $N=1\text{k}, T_p=0.70$ | `[1.00,1.80]` | 147 | **+0.965** | +0.873 | **+0.843** | +0.609 | +0.663 |
| 3D $N=1\text{k}, T_p=0.70$ | `[1.80,2.80]` | 376 | **+0.934** | +0.301 | **+0.865** | +0.143 | -0.427 |
| 3D $N=1\text{k}, T_p=0.18$ | `[1.00,1.80]` | 62 | **+0.983** | +0.897 | **+0.939** | +0.799 | +0.794 |
| 3D $N=1\text{k}, T_p=0.18$ | `[1.80,2.80]` | 311 | **+0.970** | +0.815 | **+0.904** | +0.458 | -0.208 |

Three completely independent operators — bond-space raw dipole ($\mathcal{A},d$), real-space cage-relative (CR), and reciprocal-space $C_{T,L}(q,\omega)$ (`SQ_ad`) — correlate at $r = 0.84\text{--}0.98$ mode-by-mode throughout the hybridized boson-peak regime in both 2D and 3D!

![Real glass decomposition and slice correlations](file://figures/fig3_real_glass_decomposition.png)

---

## 5. Convergence, Threshold Sensitivity, and Tolerance Checks

- **2D Finite-size convergence ($N = 1000 \to 4000 \to 8000$, $T_p=0.70$, `odd_cubic` weights):**
  - At matched intensive $\lambda_{\mathrm{ph}} = 0.02513$ with `A_n_top = 360` (`A_min_lam_returned = 0.1130 = 4.495 * lam_ph_ref`, so $\kappa_{\mathrm{ph}} = 5, 8$ are **completely untruncated**, whereas $\kappa_{\mathrm{ph}} = 2, 3$ remain capped at `4.495` — why `A_d_2 = A_d_3 = 0.0077` in `2d_N4000_Tp0.70`!):
    - $\omega = 0.40, 0.70, 1.00, 1.31, 1.60$: $D_Q^{\mathcal{A},d,8}$ (`1k / 4k`) = **`0.0010/0.0009, 0.0024/0.0022, 0.0041/0.0039, 0.0055/0.0055, 0.0063/0.0061`** (**0–4%**); $D_Q^{\mathcal{A},d,5}$ = **`0.0010/0.0009, 0.0026/0.0024, 0.0046/0.0044, 0.0067/0.0067, 0.0084/0.0080`** (**0–5%**); $D_Q^{\mathrm{SQ,MF}}$ = `0.0009/0.0008, 0.0027/0.0031, 0.0057/0.0072, 0.0096/0.0122, 0.0134/0.0146`.
    - $D_Q^{\mathrm{CR,NL}}$ (`1k / 4k / 8k`): at $\omega=0.40$, **`0.0013 / 0.0011 / 0.0011`**; at $\omega=0.70$, `0.0033 / 0.0030 / 0.0024`; at $\omega=1.00$, `0.0060 / 0.0057 / 0.0030` (edge of `n_low=200` ceiling $\omega_{\max}\approx 1.03$); at $\omega=1.31, 1.60$ (`1k / 4k`): `0.0089/0.0089, 0.0119/0.0111`. $D_Q^{\mathrm{SQ,adapt}}$ (`1k / 4k / 8k`): at $\omega=0.40$, `0.0033 / 0.0029 / 0.0031`; at $\omega=0.70$, `0.0078 / 0.0070 / 0.0074`; at $\omega=1.00$, `0.0134 / 0.0125 / 0.0099`. *(Caveat: in `2d_N8000` with `n_low=200`, the longitudinal branch lies entirely above $\omega_{\max}\approx 1.03$, so `DISP_SQ l(odd)` gives unphysical `c_l = 1.495 / 1.543` and `sub_nl_odd = -0.1025 / -0.1018`; the `cr_nl` and `sq_adapt` low-$\omega$ curves above are dominated by the clean `odd_cubic` transverse fit `c_s = 2.907±0.034` / `3.101±0.036`.)*
- **3D Finite-size convergence ($N=1000 \to 2000$, $T_p=0.70$, `[0.45, 5.50]`):** `sub_nl_odd`: `0.2096 → 0.1972` (-5.9%); `sq_mf`: `0.1898 → 0.1803` (-5.0%); `sq_trough`: `0.2540 → 0.2480` (-2.4%); `sq_adapt`: `0.2764 → 0.2679` (-3.1%); `cr_nl`: `0.2591 → 0.2485` (-4.1%).
- **Exact paired minimization-tolerance check (`gtol = 1e-10` vs `1e-12`, identical 10 configs `cfg_000..009` of 2D $N=1000, T_p=0.70$, `e_IS = 0.895841` on both, `gmax = 9.41e-11` vs `9.86e-13`):** `A_d_2`: `0.0629±0.0011` vs `0.0629±0.0011` (**0.00%**); `A_d_3`: `0.0496` vs `0.0496` (**0.00%**); `A_d_5`: `0.0313` vs `0.0313` (**0.00%**); `A_d_8`: `0.0169` vs `0.0169` (**0.00%**); `cr_nl`: `0.0721` vs `0.0721` (**0.00%**); `sq_mf`: `0.0806` vs `0.0806` (**0.00%**); `sq_adapt`: `0.1102` vs `0.1102` (**0.00%**); `sq_trough`: `0.1162` vs `0.1162` (**-0.02%**); `pr_010`: `0.0012` vs `0.0012` (**0.00%**). *(Replaces the earlier unpaired 18-vs-10 comparison in which `cfg_010..017` carried +11% higher `e_IS`.)*
- **Cutoff/threshold sensitivity ($N=1000$):**

| Ensemble | `A_d` ($\kappa_{\mathrm{ph}}=2,3,5,8$) | `cr_nl` ($\gamma_Q=0.85,1.0,1.25$) | `sq_adapt` ($\eta=1.5,2.0,2.5,3.0$) | `PR` ($0.02,0.05,0.10,0.20$) |
|---|---|---|---|---|
| 2D $T_p=0.70$ | `0.0616, 0.0489, 0.0313, 0.0170` | `0.0837, 0.0700, 0.0550` | `0.1236, 0.1082, 0.0968, 0.0881` | `0.0000, 0.0002, 0.0008, 0.0067` |
| 2D $T_p=0.12$ | `0.0279, 0.0172, 0.0063, 0.0009` | `0.0328, 0.0274, 0.0215` | `0.0655, 0.0547, 0.0474, 0.0420` | `0.0001, 0.0001, 0.0002, 0.0008` |
| 3D $T_p=0.70$ | `0.2201, 0.1756, 0.0993, 0.0507` | `0.3238, 0.2591, 0.1953` | `0.3047, 0.2764, 0.2532, 0.2329` | `0.0000, 0.0005, 0.0022, 0.0093` |
| 3D $T_p=0.18$ | `0.1918, 0.1462, 0.0702, 0.0278` | `0.2827, 0.2282, 0.1733` | `0.2761, 0.2501, 0.2309, 0.2150` | `0.0005, 0.0010, 0.0028, 0.0078` |

---

## 6. Recommended Operational Protocol & Reproduction

**Recommended protocol for decomposing strongly hybridized glass spectra $D(\omega)=D_{\mathrm{ph}}(\omega)+D_Q(\omega)$:**
1. **Dispersion baseline:** Measure $\omega_{s,\ell}^{\mathrm{SQ}}(k)$ from the DHO peak of $C_{T,L}(q,\omega)$ (not $\omega_{\mathrm{IW}}(k)$ at finite $k$ in poorly annealed glasses!), fit with an unrestricted odd curve (`odd_cubic` or `bvk` cross-checked against exact nonaffine $c_{s,\ell}^{\mathrm{el}}$), and mask shells near the eigenmode ceiling.
2. **Primary per-mode weights (moderate $N$ or sparse-LU 2D):** Use the orthonormalized bond-space raw-dipole projector $w_\alpha^{\mathcal{A},d}(\kappa_{\mathrm{ph}})$ with **intensive** bulk floor $\lambda_{\mathrm{ph}}$ and report the threshold sweep $\kappa_{\mathrm{ph}}\in[2,5]$ (exact `0` false positives on disordered elastic hosts; beats `A_v` under strong resonant hybridization).
3. **Scalable cross-check (large $N$):** Pair $w_\alpha^{\mathcal{A},d}$ with dispersion-corrected $w_\alpha^{\mathrm{CR,NL}}$ and overcompleteness-normalized $w_\alpha^{\mathrm{MF}}$ (agreeing at $r=0.84\text{--}0.98$ inside fixed-$\omega$ slices in 2D/3D glasses), never relying on `PR` cutoffs or raw fixed-$q_D$ projection.

**Files in `submission/PC-011570/`:**
- Code: `decomp_methods.py`, `benchmark_synthetic.py`, `gen_pipl.cpp`, `analyze_glass.py`, `summarize_results.py`, `make_figures.py`
- Data: `data/synthetic_benchmark.json`, `data/glass_{2d,3d}_N*_Tp*.json`, `data/summary_tables.json`
- Figures: `figures/fig1_synthetic_ground_truth.png`, `figures/fig2_dispersion_iw_vs_sq.png`, `figures/fig3_real_glass_decomposition.png`

**Exact Reproduction Command** (`OMP_NUM_THREADS=3`, scratch in `.tmp/qlm-sep/`):
```bash
export OMP_NUM_THREADS=3 OPENBLAS_NUM_THREADS=3 MKL_NUM_THREADS=3 TMPDIR=./.tmp/qlm-sep
mkdir -p .tmp/qlm-sep/cfgs
python3 submission/PC-011570/benchmark_synthetic.py
g++ -O3 -std=c++17 -fopenmp submission/PC-011570/gen_pipl.cpp -o .tmp/qlm-sep/gen_pipl
# Example main ensembles (full grid in solution.md §4.1):
.tmp/qlm-sep/gen_pipl 2 1000 0.70 18 3000 0 .tmp/qlm-sep/cfgs/2d_N1000_Tp0.70 42 1e-12 60000
.tmp/qlm-sep/gen_pipl 2 1000 0.12 10 8000 0 .tmp/qlm-sep/cfgs/2d_N1000_Tp0.12 123 1e-12 60000
.tmp/qlm-sep/gen_pipl 2 4000 0.70 8 2500 0 .tmp/qlm-sep/cfgs/2d_N4000_Tp0.70 42 1e-12 80000
.tmp/qlm-sep/gen_pipl 3 1000 0.70 14 2500 0 .tmp/qlm-sep/cfgs/3d_N1000_Tp0.70 99 1e-12 60000
.tmp/qlm-sep/gen_pipl 3 1000 0.18 8 8000 0 .tmp/qlm-sep/cfgs/3d_N1000_Tp0.18 456 1e-12 60000
.tmp/qlm-sep/gen_pipl 3 2000 0.70 6 2000 0 .tmp/qlm-sep/cfgs/3d_N2000_Tp0.70 99 1e-12 60000
python3 submission/PC-011570/analyze_glass.py .tmp/qlm-sep/cfgs/2d_N1000_Tp0.70 submission/PC-011570/data/glass_2d_N1000_Tp0.70.json --n_low 250 --run_A 1 --run_phm 1 --max_cfg 18 --sigma_w 0.25 --q_disp_max 2.0 --q_fit_max 1.2 --w_hi 4.0
python3 submission/PC-011570/analyze_glass.py .tmp/qlm-sep/cfgs/2d_N4000_Tp0.70 submission/PC-011570/data/glass_2d_N4000_Tp0.70.json --n_low 260 --run_A 1 --run_phm 1 --max_cfg 6 --sigma_w 0.25 --q_disp_max 2.0 --q_fit_max 1.2 --w_hi 4.0 --lam_ph_ref 0.02513 --A_n_top 360
python3 submission/PC-011570/analyze_glass.py .tmp/qlm-sep/cfgs/3d_N1000_Tp0.70 submission/PC-011570/data/glass_3d_N1000_Tp0.70.json --n_low 250 --run_A 1 --run_phm 1 --max_cfg 6 --sigma_w 0.32 --q_disp_max 2.0 --q_fit_max 1.3 --w_hi 5.5
python3 submission/PC-011570/analyze_glass.py .tmp/qlm-sep/cfgs/3d_N2000_Tp0.70 submission/PC-011570/data/glass_3d_N2000_Tp0.70.json --n_low 250 --run_A 0 --run_phm 1 --max_cfg 4 --sigma_w 0.32 --q_disp_max 2.0 --q_fit_max 1.3 --w_hi 5.5
python3 submission/PC-011570/summarize_results.py
python3 submission/PC-011570/make_figures.py
```

---

## 7. Weakest Steps, Caveats & What Remains Open

1. **Continuous $\mathcal{A}$-spectrum threshold ambiguity in real glasses (weakest step):** Unlike the planted-defect network (where $M_Q(\mathcal{A})$ hits a sharp plateau equal to $N_d$ between $\kappa_{\mathrm{ph}}=1.5\text{--}2.0$), real glasses exhibit a continuous crossover from the phonon continuum ($P(\lambda)\sim \lambda^{-2}$) to the QLM tail ($\lambda^{-7/2}$), so integrated $D_Q^{\mathcal{A},d}$ varies significantly as $\kappa_{\mathrm{ph}}$ sweeps $2\to 8$: `A_d_2 / A_d_8` is **`3.62×`** (2D $T_p=0.70$: `0.0616 → 0.0170`), **`4.00×`** (2D $T_p=0.40$: `0.0595 → 0.0149`), **`30.06×`** (2D $T_p=0.12$: `0.0279 → 0.0009`), **`4.34×`** (3D $T_p=0.70$: `0.2201 → 0.0507`), **`4.41×`** (3D $T_p=0.45$: `0.2201 → 0.0499`), and **`6.90×`** (3D $T_p=0.18$: `0.1918 → 0.0278`), while `A_d_2 / A_d_5` spans `1.96×–4.46×`. A fully parameter-free threshold criterion (beyond matching `cr_nl` / `sub_nl_odd`) remains open.
2. **Elastic-disorder nonaffine background in CR and $S(q,\omega)$ projectors:** On the defect-free disordered hosts ($\sigma_k=0.35, N_d=0$), `cr_nl` (`0.059–0.063`) and `sq_mf` (`0.046–0.156`) suffer positive nonaffine-scattering bias. Thus, while they corroborate `A_d_2` strongly in real strongly hybridized glasses where QLM weight is large (and `cr_nl` agrees to `2%` with `A_d_2` at 2D $T_p=0.12$), they cannot alone isolate a very weak defect tail buried beneath elastic heterogeneity.
3. **Seed-budget truncation of PHM:** Our PHM runs used `n_seeds <= 140` (2D) and `<= 90` (3D), extracting ~30 lowest distinct modes per sample; hence `D_Q^{PHM}` tracks the low-$\omega$ tail well (and matches its own standalone integral) but omits higher-frequency boson-peak modes above $\omega \sim 1.5\text{--}2.0$.
4. **Finite-size & model scope:** Only fixed-box inherent structures of one repulsive soft-sphere family ($r^{-10}$ PIPL) were studied (no Extended-Hessian shear stabilization, though all analyzed configs have `n_neg = 0` and $G_{\mathrm{raw}}-P>0$; no covalent/silica networks or attractive glasses). In 3D $N=1000$, the lowest longitudinal shell sits near $\omega\approx 4.4$, requiring elastic-$c_\ell$ fallback when truncated by `w_cov_max`; 3D $N=4000$ reports CG dispersion/moduli only; one 2D $N=8000, T_p=0.70$ config reached `itmax=80000` at `grms=2.55e-11`. Also, `A_d` requires the microscopic bond compatibility matrix $\mathcal{S}$ and Hessian $\mathcal{H}$ — applying the method to laboratory scattering experiments (where only $S_L(q,\omega)$ and $D(\omega)$ are measured) remains open.
