# Numerical Assessment of the Bulava–Hansen Spectral Reconstruction Prescription for Exclusive $\pi\pi$ Scattering

## Executive Summary

We perform a controlled, reproducible numerical investigation of the Bulava–Hansen smeared spectral-function prescription (Phys. Rev. D **100**, 034521 (2019), arXiv:1903.11735) for extracting exclusive hadronic scattering amplitudes from discrete Euclidean correlation functions, testing **both** the ordered double limit $\lim_{\epsilon\to 0^+}\lim_{L\to\infty}$ and realistic correlated lattice-QCD spectral reconstruction via the Hansen–Lupo–Tantalo (HLT) Backus–Gilbert algorithm (arXiv:1903.06476) and Lupo–Tantalo Eigenspace Analysis (EA, arXiv:2605.14652v2).

We study two elastic two-pion channels calibrated to published QCD inputs (units $m_\pi = 1$):
1. **Resonant $I=1$ $P$-wave $\pi\pi$ ($J^P = 1^-$, rest-frame cubic irrep $T_{1u}^+$)** via an exact relativistic bare-$\rho + \pi\pi$ Hamiltonian EFT calibrated to CLS ensemble **D200** (Andersen et al., arXiv:1808.05007v2, Table 4: $m_\rho/m_\pi = 3.877$, $g_{\rho\pi\pi} = 6.16$, $\Gamma_\rho/m_\pi = 0.6134$, $\Gamma_\rho/(2m_\rho) = 0.0791$, $a m_\pi = 0.0649$, $L=64a \Rightarrow m_\pi L = 4.1515$), with secondary calibrations matching Bresciani–Bruno–Hansen (BBH, arXiv:2606.14349v2, Eq. 57: $m_\rho/m_\pi = 5.0$, $g_{\rho\pi\pi} = 6.0$) and physical $\rho(770)$ ($m_\rho/m_\pi = 5.540$, $g_{\rho\pi\pi} = 5.98$). We compute both the exclusive $0\to\pi\pi$ timelike pion form factor $F_\pi(s)$ (`1903.11735` Sec. IV.1, sign-changing spectral weights) and the exclusive $2\to 2$ connected scattering amplitude $\mathcal{M}_1(s)$ (`1903.11735` Sec. IV.2).
2. **Non-resonant repulsive $I=2$ $S$-wave $\pi\pi$ ($J^P = 0^+$, cubic irrep $A_{1g}^+$)** via an exact relativistic rank-1 separable Hamiltonian calibrated to $m_\pi a_0^{I=2} = -0.0444$.

**Main quantitative findings (verdict: `partial`):**
1. **Validation of the exact finite-volume model.** Continuum amplitudes satisfy elastic unitarity (optical theorem) to $\le 2.6\times 10^{-16}$ and Watson's theorem $\sin(\delta_1 - \arg F_\pi) = 0$ to machine precision. Finite-volume rest-frame levels converge exponentially to Lüscher's quantization condition (`rel_diff`: $1.00\times 10^{-2}$ at $m_\pi L = 4.1515$ down to $8.26\times 10^{-8}$ at $m_\pi L = 14$). Exact discrete spectral sums satisfy the closed-form Cauchy residue identities at $m_\pi L = 12$, $k_{\rm cut} = 54 m_\pi$ to $\le 9.6\times 10^{-12}$ ($\mathcal{M}_1$) and $\le 6.1\times 10^{-10}$ ($F_\pi$) for the pole-only correlator (`A1.cauchy_check`, `C1_cauchy_clean`) and to $\le 9.4\times 10^{-12}$ ($\mathcal{M}_1^{\rm YF}$) and $\le 2.2\times 10^{-11}$ ($F_\pi^{\rm YF}$) for the full Yang–Feldman correlator (`G1_yf_cauchy_check`).
2. **Universal finite-volume envelope in exclusive channels.** At fixed $\epsilon$, finite-volume errors decay exponentially as $L^{-1} e^{-m_{\rm env} L}$ with the BBH universal rate $m_{\rm env} = \tfrac{1}{2}\mathrm{Im}\sqrt{(E_{\rm cm}+i\epsilon)^2 - 4m_\pi^2}$ (`2606.14349v2` Eq. 64): at $E_{\rm cm}=3.877$, $\epsilon=0.5$ ($m_{\rm env}=0.2907$), fitted slopes are $0.2894$ ($\mathcal{M}_1$, $-0.4\%$) and $0.2896$ ($F_\pi$ at $k_{\rm cut}=66$, $-0.4\%$). Reversing the limit order ($\epsilon\to 0$ at fixed $L$) drives total peak error back to $86\%$–$99\%$ at $\epsilon=0.005$ across $m_\pi L \in \{4.1515, 8, 16\}$.
3. **Resonance-pole failure of polynomial $\epsilon\to 0$ extrapolation (`1903.11735` Eq. 89), pole-only `[0/1]` breakdown under the full Yang–Feldman $-1/E_n$ term, and operator-invariant `[2/1]` Padé remedy (noiseless).** On the $\rho(770)$ peak, the pole-only smearing bias scales as $\epsilon/(\epsilon + \Gamma_\rho/2)$ (measured: $0.142, 0.249, 0.500, 0.625, 0.769$ vs analytic $0.140, 0.246, 0.494, 0.620, 0.765$ for $\epsilon = 0.05, 0.1, 0.3, 0.5, 1.0$). Because the second-sheet $\rho$ pole sits at $\epsilon = -\Gamma_\rho/2$ ($-0.307 m_\pi$ for CLS D200, $-0.533 m_\pi$ for physical $\rho$), polynomial Taylor expansion over $[4/L, 1.0]$ fails even at $m_\pi L = 48$: residual peak errors are $21.9\%$ ($\mathcal{M}_1$ pole-only; $22.4\%$ full YF; $F_\pi: 22.6\%$) for CLS D200 and $11.9\%$ ($12.1\%$ full YF; $F_\pi: 12.5\%$) for physical $\rho$, with the lin–quad spread ($7.6\%$ / $5.7\%$) underestimating the true error by $2$–$5\times$. For the **pole-only** $2\to 2$ correlator ($\phi_n=(E_n^L-E_{\rm cm})^{-1}$), complex inverse-amplitude Padé `[0/1]` ($\mathcal{M}_1^{-1}$ linear in $\epsilon$) cuts noiseless CLS D200 error to $1.5\%$–$5.1\%$ on $[4/L, 1.0]$ ($L=8$–$48$) and $5.3\%$–$5.4\%$ on $[0.5, 1.5]$ ($L\ge 12$; $0.5\%$–$0.9\%$ with `[0/2]`), and physical $\rho$ to $0.5\%$–$5.0\%$ (`[0/1]`). **However, `[0/1]` does not survive the full Section 2.1 Yang–Feldman $-1/E_n^L$ term (or off-shell operator modifications):** because $\mathcal{M}_1^{L,\epsilon,\rm YF}$ acquires a multiplicative phase factor $(E_{\rm cm}/(E_{\rm cm}+i\epsilon))^2$ plus an $O(\epsilon^2)$ background from the $w=0$ double pole (§2.1, §3.4–3.5), `[0/1]` degrades to $73.8\%, 53.7\%, 47.7\%, 42.3\%, 37.9\%, 34.8\%$ on CLS D200 $[4/L, 1.0]$ at $m_\pi L=8, 12, 16, 24, 32, 48$ ($71.9\%$–$72.9\%$ on $[0.5, 1.5]$, $86.8\%$ on $[1.0, 2.5]$ — worse than polynomial Eq. 89), whereas $F_\pi$ `[1/1]` changes little ($26.9\%, 6.9\%, 5.1\%, 1.5\%, 0.5\%, 1.0\%$ vs pole-only $24.0\%, 7.0\%, 4.9\%, 1.3\%, 0.8\%, 1.0\%$). For full Yang–Feldman $\mathcal{M}_1^{\rm YF}$, `[1/1]` reaches $11.2\%$–$1.8\%$ on $[4/L, 1.0]$ ($L=8$–$48$) but still leaves $21\%$ bias on $[0.5, 1.5]$ and $49\%$ on $[1.0, 2.5]$ (and $112\%$–$114\%$ under a Gaussian off-shell pion interpolator at $L=16$–$24$); the 4-parameter single-pole-plus-linear-background Padé **`[2/1]`** $\frac{a_0+a_1\epsilon+a_2\epsilon^2}{1+b_1\epsilon}$ handles both $O(\epsilon/E_{\rm cm})$ and $O(\epsilon^2)$ off-shell terms uniformly across all five tested correlators (§3.5, Suite G), giving $0.5\%$–$1.7\%$ on 5-pt $[0.5, 1.5]$ ($L\ge 16$; $4.9\%$ at $L=12$), $2.8\%$–$2.9\%$ on $[1.0, 2.5]$ ($L\ge 12$), and $0.8\%$–$2.8\%$ on $[4/L, 1.0]$ ($L\ge 24$, though amplifying FV oscillations at $L=8$: $49.1\%$ vs `[1/1]` $11.2\%$), and $0.08\%$–$1.2\%$ on $[0.5, 1.5]$ for BBH-2026 and physical $\rho$ ($L\ge 16$).
4. **Slow $1/E$ tail of $K_{\rm Im}$ and improvement from $\alpha < 0$.** For the Bulava–Hansen Cauchy kernel $i/(E_{\rm cm}-E+i\epsilon) = K_{\rm Re} + i K_{\rm Im}$, $K_{\rm Im}(E)\sim -1/E$ converges far more slowly in HLT ($N=32, \tau_0=0.13, \alpha=0$: $\sqrt{A/A_0}=8.15\%$ vs $1.97\%$ for $K_{\rm Re}$ and $0.081\%$ for a Gaussian kernel of the same width). Changing the HLT norm weight from $\alpha=0$ to $\alpha=-0.5$ at $E_0=2m_\pi$ ($N=24, \tau_0=0.26$) reduces $\sqrt{A/A_0}$ for $K_{\rm Im}$ by $5.1\times$ ($0.119 \to 0.0234$) while slightly lowering $\|\bm{g}\|_2$ ($5.99\times 10^{19} \to 4.95\times 10^{19}$).
5. **Precision–resolution barrier, error separation, and matched $\rho$ vs $I=2$ comparison under correlated Parisi–Lepage noise (pole-only and full Yang–Feldman).** With $\sigma_C(\tau_k) = \eta_0 |C(\tau_1)| e^{-m_\pi(\tau_k-\tau_1)}$ and $\mathrm{Corr}_{ij} = 0.85^{|i-j|}$ ($N=24, \tau_0=0.26, m_\pi L=16, \alpha=-0.5$; confirmed at $m_\pi L=24$, 400 correlated MC draws + deterministic oracle):
   - **Matched fixed-$\epsilon$ comparison (relative to smeared $X^{L,\epsilon}$):** For the pole-only correlators, both channels exhibit comparable HLT reconstruction errors once $\epsilon/E_{\rm cm}$ is large enough. For $\le 20\%$ oracle error relative to $X^{L,\epsilon}$, $\rho$ requires $\epsilon/E_{\rm cm} \ge 0.39$ ($\eta_0=10^{-3}$), $0.26$ ($\eta_0=10^{-5}$), $0.19$ ($\eta_0=10^{-7}$), while $I=2$ requires $0.33$, $0.25$, $0.17$ — consistent with Hashimoto's inclusive estimate $\epsilon\gtrsim (0.2$–$0.4)E$ (arXiv:2609.02239v1). At fixed $\epsilon=1.0 m_\pi$, oracle RMS / 400-draw blinded SA median errors relative to $X^{L,\epsilon}$ are: at $\eta_0=10^{-5}$, $12.1\%$/$16.0\%$ ($F_\pi$), $19.2\%$/$23.3\%$ ($\mathcal{M}_1$ pole-only), and $3.8\%$/$5.7\%$ ($I=2$ $\mathcal{M}_0$); at $\eta_0=10^{-7}$, $4.7\%$/$6.6\%$ ($F_\pi$), $7.1\%$/$14.6\%$ ($\mathcal{M}_1$), and $1.5\%$/$1.9\%$ ($I=2$); at matched $\epsilon/E_{\rm cm}\approx 0.25$ ($\rho$ at $\epsilon=1.0$ vs $I=2$ at $\epsilon=0.75$) and $\eta_0=10^{-5}$, oracle errors are within $1.6$–$2.6\times$ ($12.1\%$/$19.2\%$ vs $7.4\%$). With the full Yang–Feldman $-1/E_n$ term (§4.5, Suite G), $F_\pi^{\rm YF}$ is nearly unchanged ($13.3\%/14.3\%$ at $\epsilon=1.0, \eta_0=10^{-5}$), whereas $\mathcal{M}_1^{\rm YF}$ at nominal $\eta_0$ rises to $59.9\%/72.3\%$ ($10^{-3}$), $30.5\%/33.8\%$ ($10^{-5}$), and $14.6\%/17.5\%$ ($10^{-7}$) primarily because $C_{22}^{\rm YF}(0)=-6.571$ vs $C_{22}^{\rm pole}(0)\approx 0$ inflates $|C_{22}^{\rm YF}(\tau_1)|/|C_{22}^{\rm pole}(\tau_1)|=10.3$ (at matched absolute pole-only noise `G6c`, fixed-$\epsilon=1.0$ oracle errors are $43.5\%, 20.7\%, 8.3\%$, within $1.08$–$1.17\times$ of pole-only).
   - **Matched linear $\epsilon\to 0$ extrapolation on $\epsilon\in\{0.5, 0.75, 1.0\}$ (relative to unsmeared $X^{\infty,0}$):** Extrapolating linearly over this window fails in **both** channels, for distinct quantified reasons. On the $\rho$ peak, a noiseless linear fit to exact smeared values *already* errs by $50.4\%$ ($F_\pi$) and $48.7\%$ ($\mathcal{M}_1$ pole-only; $49.9\%$ full YF), so total errors ($73.4\%$/$83.4\%$ oracle median and $78.1\%$/$88.2\%$ SA-WLS median at $\eta_0=10^{-5}$; $74.9\%$/$86.8\%$ oracle for full YF) combine that $\sim 49\%$–$51\%$ extrapolation bias with a $23.4\%$/$34.9\%$ oracle HLT-induced median shift ($28.6\%$/$39.7\%$ SA-WLS median). In $I=2$ $S$-wave, noiseless linear bias is only $0.25\%$, yet the same linear fit still errs by $43.4\%$ oracle / $45.7\%$ SA-WLS median at $\eta_0=10^{-5}$ ($55.9\%$/$77.3\%$ at $10^{-3}$; $21.1\%$/$26.7\%$ at $10^{-7}$) because the poorly resolved $\epsilon=0.5 m_\pi$ endpoint injects large HLT regularization bias ($23.2\%$ oracle at $10^{-5}$) that linear extrapolation amplifies.
   - **Separated noise-induced barrier on $\rho$ vs resolved-window extraction in $I=2$ (relative to unsmeared $X^{\infty,0}$):** The sharp channel difference arises because at well-resolved widths $\epsilon=1.0$–$1.5 m_\pi$, the finite-$\epsilon$ smearing bias is only $1.3\%$–$1.7\%$ in $I=2$ versus $76.9\%$–$86.1\%$ on the $\rho$ peak ($84.3\%$ for $\mathcal{M}_1^{\rm YF}$ at $\epsilon=1.0$). Consequently, $I=2$ achieves controlled unsmeared extraction directly at fixed $\epsilon=1.0 m_\pi$ ($2.7\%$ oracle RMS / $4.7\%$ SA median at $\eta_0=10^{-5}$; $1.8\%$/$1.6\%$ at $10^{-7}$) or fixed $\epsilon=1.5 m_\pi$ ($6.3\%$/$7.2\%$ at $10^{-3}$; $1.4\%$/$3.4\%$ at $10^{-5}$), and via linear $\epsilon\to 0$ extrapolation on the resolved window $\{1.0, 1.5, 2.0\}$ ($5.6\%$ oracle median / $8.8\%$ SA-WLS median at $\eta_0=10^{-5}$; $4.2\%$/$4.8\%$ at $10^{-7}$). On the $\rho$ peak, even after removing linear-extrapolation bias with Padé `[1/1]` ($F_\pi$, noiseless bias $2.1\%$ pole-only / $1.9\%$ full YF) and `[0/1]` (pole-only $\mathcal{M}_1$, $5.4\%$) on $\{0.5, 0.75, 1.0, 1.5\}$, finite-$N=24$ zero-noise basis error ($30.3\%$/$41.1\%$, dropping to $9.9\%$/$32.5\%$ at $N=32$) plus noise-forced HLT regularization bias drive oracle HLT-only median errors to $86.6\%$/$89.4\%$ ($\eta_0=10^{-3}$), $75.8\%$/$80.0\%$ ($10^{-5}$), and $67.6\%$/$69.3\%$ ($10^{-7}$). Retaining the full Yang–Feldman term and using the low-bias **`[2/1]`** Padé on 5-pt $\{0.5, 0.75, 1.0, 1.25, 1.5\}$ ($1.7\%$ noiseless bias) makes the barrier **strictly tighter** (§4.5): $\lambda=0$ basis error is $60.6\%$ ($N=24$) $\to$ $45.9\%$ ($N=32$), oracle HLT-only medians rise to $96.5\%$ ($10^{-3}$), $87.4\%$ ($10^{-5}$; $88.2\%$ at $N=32$, $84.9\%$ under oracle EA, $88.8\%$ at $m_\pi L=24$, $93.9\%$ on physical $\rho$; $78.9\%$ even under matched pole-only absolute noise `G6c`), and $74.9\%$ ($10^{-7}$), and small-noise unbiased intercept leverage jumps $\sim 9\times$ from $\kappa_{\rm eff}\approx 4.5$ (pole-only `[0/1]`) to $\kappa_{\rm eff}\approx 40.2$ on 5-pt $[0.5, 1.5]$ ($\approx 95.4$ on $[1.0, 3.0]$). Even using a model-specific 3-parameter Cauchy-structured fit `kin3b` (`G6a`/`G6c`, cutting unbiased leverage $5.2\times$ to $\kappa_{\rm eff}=7.7$), or restricting pole-only extraction to $K_{\rm Re}$ alone (`Im M_1 [0/1]`, $0.79\%$ noiseless bias, `G6d`), oracle HLT-only medians still reach $84.6\%$–$87.0\%$ (`kin3b`) and $79.7\%$ ($K_{\rm Re}$-only) at $\eta_0=10^{-5}$. Even in an idealized **zero-bias** test perturbing exact smeared $\rho$ values only with zero-mean noise matching the fixed-$\epsilon$ oracle HLT RMSE, weighted Padé yields median total errors of $63\%$–$146\%$ for pole-only `[1/1]`/`[0/1]` and $63.3\%$–$92.9\%$ for full Yang–Feldman `[2/1]`/`[1/1]` across $\eta_0=10^{-3}$–$10^{-5}$ ($41\%$–$83\%$ at $10^{-7}$), establishing that within this linear HLT/EA setup, $\eta_0=10^{-3}$–$10^{-5}$ cannot extract the CLS D200 or physical $\rho$ peak to $\le 10\%$ total error for either the pole-only or the full Yang–Feldman correlator.

**Honest scope.** These results are derived from an exact relativistic elastic two-pion Hamiltonian EFT calibrated to published CLS/PDG parameters with synthetic Parisi–Lepage correlated noise, **not** from raw 4D lattice-QCD Monte Carlo gauge configurations. Omitted effects include $4\pi$ inelastic thresholds, $t/u$-channel left-hand cuts, coupled channels ($K\bar{K}$), moving-frame irreps, lattice-spacing discretization artifacts beyond discrete time sampling, finite-$T$ thermal/open-boundary effects, and the disconnected-subtraction variance penalty in real 4-point functions (where `C22_raw/C22_conn ~ 1.5e4` already at $m_\pi L = 24$).

---

## 1. Context and Literature Check (2019–2026)

All papers cited below were opened and checked directly from cached arXiv HTML/abstracts:
- **Bulava & Hansen (2019)**, Phys. Rev. D **100**, 034521, arXiv:1903.11735v1: proposed the complex-pole smearing kernel $\hat\delta_\epsilon(E,\omega) = i/(E - \omega + i\epsilon)$ and ordered limits $\lim_{\epsilon\to 0^+}\lim_{L\to\infty}$ for $0\to 2$ (Eqs. 32, 37) and $2\to 2$ (Eqs. 46–49) exclusive amplitudes. Tested numerically only on $\mathrm{Im}\,\mathcal{M}_c$ in perturbative $\lambda\phi^4$ (Eq. 87) *without* solving the Euclidean inverse problem, proposing linear+quadratic polynomial extrapolation in $\epsilon$ over $[4/L, \epsilon_{\max}]$ (Eq. 89).
- **Hansen, Lupo & Tantalo (2019)**, Phys. Rev. D **99**, 094508, arXiv:1903.06476 (cited via `2603.04094` Ref. [27], `2606.14349v2` Ref. [11], and `2605.14652v2` Ref. [25]): HLT Backus–Gilbert linear kernel reconstruction.
- **Andersen, Bulava, Hörz & Morningstar (2018)**, arXiv:1808.05007v2: $N_f=2+1$ CLS lattice-QCD $I=1$ $P$-wave $\pi\pi$ scattering and timelike pion form factor (Table 1 ensemble parameters and Table 4 Breit–Wigner fits; D200: $a=0.064$ fm, $64^3\times 128$, $m_\pi=200$ MeV, $m_\rho/m_\pi = 3.877(34)$, $g_{\rho\pi\pi}=6.16(19)$). Associated Zenodo record `1341269` returned HTTP 403 anti-bot restriction and was not accessed or bypassed.
- **Bulava, Hansen, Hansen, Patella & Tantalo (2022)**, JHEP **07**, 034, arXiv:2111.12774v1: applied HLT to an *inclusive* current rate in the 2D $O(3)$ nonlinear $\sigma$-model.
- **Bulava (2024)**, arXiv:2402.00443v1: explicitly states that the exclusive spectral-density formalism (`1903.11735`) *"has not yet been applied."*
- **Patella & Tantalo (2025)**, JHEP **01**, 091, arXiv:2407.02069v1: axiomatic Haag–Ruelle approximation formulae in infinite volume; explicitly notes *"A detailed numerical investigation is needed to assess whether the proposed strategy can lead to the calculation of scattering amplitudes with phenomenologically satisfactory precision with presently available lattice QCD data."*
- **Morandi, Bruno, Bresciani, Lehner & Parrino (2026)**, arXiv:2603.04094v1: preliminary blinded exploratory analysis of $0\to\pi\pi$ ($F_\pi$) on a *single* RBC/UKQCD ensemble ($48^3\times 96$, $m_\pi L=3.863$), using GEVP + constrained multi-exponential fits rather than HLT/Backus–Gilbert (marked *"currently under investigation"*), without an $L\to\infty$ extrapolation, and without $2\to 2$ scattering.
- **Lupo & Tantalo (2026)**, Phys. Rev. D **114**, 074511, arXiv:2605.14652v2: introduces Eigenspace Analysis (EA) / truncated SVD regularization of the HLT matrix $A_N$ and compares with Stability Analysis (SA, Eq. 38) on synthetic correlators.
- **Hashimoto (2026)**, arXiv:2609.02239v1: reviews smeared spectral functions in lattice QCD, noting empirical resolution $\epsilon \gtrsim (0.2$–$0.4)E$ and that structures narrower than achievable $\epsilon$ require analytic-structure input (§3.4, §5).
- **Bresciani, Bruno & Hansen (2026)**, arXiv:2606.14349v2: derives leading finite-volume corrections to the smeared *inclusive* vector-vector spectral density with envelope mass $m_{\rm env} = \tfrac{1}{2}\mathrm{Im}\sqrt{(\omega^*+i\sigma)^2-4m_\pi^2}$ (Eq. 64) and Gounaris–Sakurai model $m_\rho/m_\pi = 5.0$, $g_{\rho\pi\pi} = 6.0$ (Eq. 57).
- **Bruno, Lehner, Parrino & Wang (2026)**, arXiv:2611.41322v1: subtracts low-lying vector states below 1 GeV before applying HLT to stabilize high-energy reconstruction.

INSPIRE-HEP citation queries (`1903.11735`: 103 citations; `2407.02069`: 36 citations) and arXiv API searches through Dec 2026 confirmed no published paper has completed a controlled numerical extraction of exclusive $\pi\pi$ scattering via the Bulava–Hansen ordered double limit with realistic correlated noise and HLT/EA reconstruction.

---

## 2. Exact Finite-Volume Formulation and Validation (`pipi_fv_model.py`)

### 2.1 $I=1$ $P$-wave $\pi\pi$ ($\rho$ resonance, $T_{1u}^+$)

Working in units $m_\pi = 1$ in a periodic cubic box $L^3$ at $\bm{P}=\bm{0}$, we group momentum modes into exact cubic shells $s = |\bm{n}|^2 \ge 1$ with multiplicity $r_3(s)$, momentum $k_s = 2\pi\sqrt{s}/L$, pion energy $\omega_s = \sqrt{1+k_s^2}$, free two-pion energy $E_s = 2\omega_s$, and half-space $T_{1u}^+$ ($z$-polarized) weight $W_s = \tfrac{r_3(s)}{6} k_s^2$. A bare $\rho_z$ state $|0_\rho\rangle$ of mass $M_0$ couples to normalized shell states $|s\rangle_L$ via
$$v_s = \frac{g_{\rm bare}\sqrt{W_s}\,u(k_s)}{\sqrt{2\omega_s^3 L^3}}, \qquad u(k) = e^{-k^2/(2\Lambda^2)},$$
reproducing the exact continuum self-energy imaginary part $-\mathrm{Im}\,\Sigma_\infty(E+i0^+) = \tfrac{g_{\rm bare}^2 p^3 u(p)^2}{12\pi E^2} = \tfrac{\Gamma_\rho(E)}{2} u(p)^2$ ($p=\sqrt{E^2/4-1}$). Exact eigenvalues $E_n^L$ satisfy $f_L(E_n^L) \equiv E_n^L - M_0 - \sum_s \tfrac{v_s^2}{E_n^L - E_s} = 0$ (strictly interlaced between consecutive $E_s$, solved to $10^{-14}$ via Brent's method) with bare-$\rho$ weight $c_{n,\rho}^2 = 1/f_L'(E_n^L)$.

The continuum $P$-wave amplitude is $\mathcal{M}_1(z) = \tfrac{-(4/3)g_{\rm bare}^2 p^2 u(p)^2 / E}{z - M_0 - \Sigma_\infty(z)}$, and the timelike pion form factor (with bare current coupling $F_0$ plus direct $\pi\pi$ current) is $F_\pi(z) = 1 + \tfrac{g_{\rm bare} u(p)}{\sqrt{E}} \tfrac{F_0 + G_\infty(z)}{z - M_0 - \Sigma_\infty(z)}$, where $\rho_G(E') = \tfrac{g_{\rm bare} p^3 u(p)}{12\pi^2 E'^{3/2}}$. Choosing $F_0 + \mathrm{Re}\,G_\infty(m_\rho) < 0$ matches $|F_\pi(m_\rho)| = |F_\pi^{\rm GS}(m_\rho)|$ and enforces exact Watson's theorem $\arg F_\pi(E+i0^+) = \delta_1(E)$ (modulo $\pi$ above the form-factor zero between $E = 5.5$ and $6.0$).

From the exact finite-volume Yang–Feldman equation for the pion field $\langle\bm{p}_2|\hat\varphi(-\bm{p}_1,0)|n\rangle_L \propto \left(\tfrac{1}{E_n^L - E_{\rm cm}} - \tfrac{1}{E_n^L}\right) \langle\bm{p}_2,-\bm{p}_2|H_{\rm int}|n\rangle_L$ at on-shell shell energy $E_{\rm cm} = E_{s_0}$, we distinguish two correlator definitions:
1. **Pole-only correlator (`yf_full=False`, positive-energy-projected endcap $\phi_n = (E_n^L - E_{\rm cm})^{-1}$):**
   $$\mathcal{M}_1^{L,\epsilon,\rm pole}(E_{\rm cm}) = i\epsilon^2 \left[\sum_n \frac{i\,w_{22,n}}{E_{\rm cm} - E_n^L + i\epsilon} - \frac{d_0}{\epsilon}\right] = \frac{\mathrm{pref}}{f_L(z)}, \qquad F_\pi^{L,\epsilon,\rm pole}(E_{\rm cm}) = \epsilon\sum_n \frac{i\,w_{02,n}}{E_{\rm cm} - E_n^L + i\epsilon} = 1 + A_0 \frac{F_0 + G_L(z)}{f_L(z)},$$
   where $z = E_{\rm cm}+i\epsilon$, $w_{22,n} = \mathrm{pref}\,c_{n,\rho}^2 \phi_n^2$, $d_0 = \mathrm{pref}/v_{s_0}^2$, and $w_{02,n} = A_0 c_{n,\rho}^2 (F_0 + G_L(E_n^L)) \phi_n$ (sign-changing!).
2. **Full Yang–Feldman correlator (`yf_full=True`, retaining the $-1/E_n^L$ term, $\phi_n = (E_n^L - E_{\rm cm})^{-1} - (E_n^L)^{-1} = \frac{E_{\rm cm}}{E_n^L(E_n^L - E_{\rm cm})}$):**
   Applying Cauchy's residue theorem (which now includes a simple pole at $w=0$ for $0\to 2$ and a double pole at $w=0$ for $2\to 2$, while the $w=E_{\rm cm}$ residue still cancels $-d_0/\epsilon$ identically) gives the exact closed forms (`pipi_fv_model.py`, `fv_closed_form(..., yf_full=True)`):
   $$\mathcal{M}_1^{L,\epsilon,\rm YF}(E_{\rm cm}) = \left(\frac{E_{\rm cm}}{z}\right)^2 \frac{\mathrm{pref}}{f_L(z)} + \epsilon^2 \left[\frac{H_0}{z^2} + \frac{H_0'}{z}\right], \qquad F_\pi^{L,\epsilon,\rm YF}(E_{\rm cm}) = 1 + \frac{E_{\rm cm}}{z} A_0 \frac{F_0 + G_L(z)}{f_L(z)} + \frac{i\epsilon}{z} A_0 \frac{F_0 + G_L(0)}{f_L(0)},$$
   where $f_L(0) = -M_0 + \sum_s v_s^2 / E_s$, $f_L'(0) = 1 + \sum_s v_s^2 / E_s^2$, $G_L(0) = -\sum_s g_s / E_s$, $H_0 = \mathrm{pref}/f_L(0)$, and $H_0' = H_0 (2/E_{\rm cm} - f_L'(0)/f_L(0))$. Both closed-form identities match the full discrete eigenstate sums to $10^{-10}$–$10^{-14}$ below (`A1`, `C1`, `G1`), enabling exact noiseless evaluations up to $m_\pi L = 64$. Both yield identical $\epsilon\to 0^+$ limits, but the $(E_{\rm cm}/z)^2$ phase rotation and $O(\epsilon^2)$ $w=0$ background in $\mathcal{M}_1^{L,\epsilon,\rm YF}$ qualitatively change both finite-$\epsilon$ Padé extrapolations (§3.4–3.5) and noisy HLT reconstruction (§4.5).

The corresponding Euclidean endcap correlators at $\tau_k = k\tau_0$ are $C_{02}(\tau_k) = \sum_n w_{02,n} e^{-E_n^L \tau_k}$ and $C_{22}^{\rm conn}(\tau_k) = \sum_n w_{22,n} e^{-E_n^L \tau_k} - d_0 e^{-E_{\rm cm}\tau_k}$. Note that applying the complex Cauchy kernel yields $\mathrm{Re}\,F_\pi \leftrightarrow K_{\rm Re}$, $\mathrm{Im}\,F_\pi \leftrightarrow K_{\rm Im}$, while the extra $i$ in `1903.11735` Eq. (46) swaps them for $2\to 2$: $\mathrm{Im}\,\mathcal{M}_1 \leftrightarrow K_{\rm Re}$, $\mathrm{Re}\,\mathcal{M}_1 \leftrightarrow -K_{\rm Im}$.

### 2.2 $I=2$ $S$-wave $\pi\pi$ ($A_{1g}^+$)

We model repulsive $I=2$ $S$-wave scattering via a rank-1 separable Hamiltonian with $v_s^2 = \tfrac{r_3(s) u(k_s)^2}{8\omega_s^2 L^3}$ ($s \ge 0$), $f_L(z) = 1 - g_2 \sum_s \tfrac{v_s^2}{z - E_s}$, and $g_2$ fixed by $p\cot\delta_0(2^+) = 1/a_0^{I=2}$ with $m_\pi a_0^{I=2} = -0.0444$ (yielding $g_2 = 4.754736$ at $\Lambda = 12$). At $E=3.0 m_\pi$, $\mathcal{M}_0^{I=2} = -4.5054 + 0.1507i$ ($\delta_0 = -1.92^\circ$).

### 2.3 Model Calibration, UV Convergence, Lüscher, and Cauchy Checks

**Table 1 — Calibrations (`Lambda = 12.0`, `data/double_limit_results.json` §A1):**

| Model | $m_\rho/m_\pi$ | $g_{\rho\pi\pi}$ | $M_0$ | $g_{\rm bare}$ | $Z_\rho$ | $F_0$ | $\Gamma_\rho/m_\pi$ | $\Gamma_\rho/(2m_\rho)$ | $|F_\pi(m_\rho)|$ | $\mathrm{Im}\,\mathcal{M}_1(m_\rho)$ | Optical err | Watson err (deg) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `CLS-D200` | 3.877 | 6.16 | 4.9978 | 6.2835 | 0.9797 | $+0.3361$ | 0.6134 | 0.0791 | 6.8666 | 117.351 | $1.2\times 10^{-16}$ | $5.7\times 10^{-14}$ |
| `BBH-2026` | 5.000 | 6.00 | 6.0461 | 6.0672 | 1.0143 | $+0.0249$ | 0.9190 | 0.0919 | 5.9409 | 109.688 | $1.3\times 10^{-16}$ | $0.0$ |
| `Phys-rho` | 5.540 | 5.98 | 6.5674 | 6.0437 | 1.0255 | $-0.1236$ | 1.0655 | 0.0962 | 5.6785 | 107.801 | $2.6\times 10^{-16}$ | $2.8\times 10^{-14}$ |

*($|F_\pi(m_\rho)|$ matches Gounaris–Sakurai $|F_\pi^{\rm GS}(m_\rho)|$ identically by calibration.)*

**Table 2 — UV cutoff convergence (`CLS-D200`, §A1):**

| $\Lambda/m_\pi$ | $M_0$ | $g_{\rm bare}$ | $Z_\rho$ | $\mathcal{M}_1(3.0)$ | $\mathcal{M}_1(4.3)$ | $|\mathcal{M}_1^{L=12}(k_c=4.5\Lambda) - \mathcal{M}_1^{L=12}(5.5\Lambda)|$ |
|---:|---:|---:|---:|---|---|---:|
| 8.0 | 4.6192 | 6.2617 | 1.0104 | $+23.2493 + 4.1343i$ | $-56.3473 + 49.7752i$ | $6.62\times 10^{-9}$ |
| 12.0 | 4.9978 | 6.2835 | 0.9797 | $+23.0088 + 4.0465i$ | $-56.3928 + 50.1514i$ | $9.56\times 10^{-9}$ |
| 16.0 | 5.3620 | 6.3174 | 0.9611 | $+22.9324 + 4.0188i$ | $-56.4069 + 50.2729i$ | $1.25\times 10^{-8}$ |
| 20.0 | 5.7189 | 6.3485 | 0.9480 | $+22.8999 + 4.0071i$ | $-56.4129 + 50.3253i$ | $1.55\times 10^{-8}$ |

Exact per-observable shifts from $\Lambda = 12 \to 20$: $\mathrm{Re}\,\mathcal{M}_1(3.0)$ shifts $-0.47\%$, $\mathrm{Im}\,\mathcal{M}_1(3.0)$ shifts $-0.97\%$, $\mathrm{Re}\,\mathcal{M}_1(4.3)$ shifts $+0.036\%$, $\mathrm{Im}\,\mathcal{M}_1(4.3)$ shifts $+0.35\%$; at fixed $\Lambda=12$, raising $k_{\rm cut}$ from $4.5\Lambda$ to $5.5\Lambda$ shifts $\mathcal{M}_1$ by $9.56\times 10^{-9}$.

**Table 3 — Lüscher $T_{1u}^+$ quantization condition (§A1) and Cauchy residue check (`A1.cauchy_check` & `C1_cauchy_clean`, $k_{\rm cut}=54$):**

| $m_\pi L$ | $E_0^L$ | $q^2$ | $|\cot\delta_1^{\rm model} - \cot\delta_1^{\rm Lüscher}|/|\cot\delta_1|$ | $N_{\rm shells}$ ($k_{\rm cut}=54$) | $\sum_n c_{n,\rho}^2$ | $|\mathcal{M}_1^{\rm sum} - \mathcal{M}_1^{\rm cf}|$ | $|F_\pi^{\rm sum} - F_\pi^{\rm cf}|$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 4.1515 | 3.430286 | 0.84769 | $1.000\times 10^{-2}$ | 1063 | 1.000000000000 | $1.44\times 10^{-13}$ | $8.55\times 10^{-13}$ |
| 6.0 | 2.865924 | 0.96057 | $6.062\times 10^{-4}$ | 2218 | 1.000000000000 | $1.17\times 10^{-11}$ | $1.48\times 10^{-11}$ |
| 8.0 | 2.535156 | 0.98363 | $5.651\times 10^{-5}$ | — | — | — | — |
| 10.0 | 2.359152 | 0.99143 | $6.250\times 10^{-6}$ | — | — | — | — |
| 12.0 | — | — | — | 8866 | 1.000000000006 | $9.57\times 10^{-12}$ | $6.11\times 10^{-10}$ |
| 14.0 | 2.191589 | 0.99675 | $8.256\times 10^{-8}$ | — | — | — | — |

For `I2-Swave` (pole-only positive-energy endcap), $|\mathcal{M}_0^{\rm sum} - \mathcal{M}_0^{\rm cf}| = 9.95\times 10^{-14}$ ($L=6$), $2.98\times 10^{-13}$ ($L=10$), and $2.50\times 10^{-11}$ ($L=24$), with Lüscher relative diff $8.09\times 10^{-5}$ ($L=6$) and $7.71\times 10^{-7}$ ($L=10$). For `CLS-D200` with `yf_full=True` (`G1_yf_cauchy_check`, $k_{\rm cut}=54$, $\epsilon=0.5$), $|\mathcal{M}_1^{\rm YF,sum}-\mathcal{M}_1^{\rm YF,cf}| = 1.25\times 10^{-13}$ ($L=4.1515$), $1.17\times 10^{-11}$ ($L=6$), and $9.37\times 10^{-12}$ ($L=12$), while $|F_\pi^{\rm YF,sum}-F_\pi^{\rm YF,cf}| = 4.22\times 10^{-14}$, $5.51\times 10^{-13}$, and $2.23\times 10^{-11}$.

---

## 3. Ordered Double Limit: $L\to\infty$ Then $\epsilon\to 0^+$ (Suites A, C, D, G)

### 3.1 Resonant $I=1$ $P$-wave vs Non-Resonant $I=2$ $S$-wave

**Table 4 — Pure finite-volume error $\delta_{\rm FV} = |X^{L,\epsilon} - X^{\infty,\epsilon}|/|X^{\infty,\epsilon}|$ and total error $\delta_{\rm tot} = |X^{L,\epsilon} - X^{\infty,0}|/|X^{\infty,0}|$ on the CLS D200 $\rho$ peak (pole-only baseline, $E_{\rm tgt}=3.877$, `A2`, $k_{\rm cut}=48$; $m_\pi L = 64$ runs one volume beyond $L=48$):**

| $\epsilon/m_\pi$ | $L=4.1515$ ($\mathcal{M}_1$ fv/tot) | $L=8$ ($\mathcal{M}_1$ fv/tot) | $L=16$ ($\mathcal{M}_1$ fv/tot) | $L=32$ ($\mathcal{M}_1$ fv/tot) | $L=64$ ($\mathcal{M}_1$ fv/tot) | $L=64$ ($F_\pi$ fv/tot) | Analytic $\frac{\epsilon}{\epsilon+\Gamma_\rho/2}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.05 | $8.43\times 10^{-1}$ / 0.866 | $2.27\times 10^{-1}$ / 0.310 | $2.01\times 10^{-1}$ / 0.314 | $5.30\times 10^{-2}$ / 0.106 | $1.24\times 10^{-2}$ / 0.135 | $1.23\times 10^{-2}$ / 0.139 | 0.140 |
| 0.10 | $6.61\times 10^{-1}$ / 0.748 | $2.21\times 10^{-1}$ / 0.229 | $9.01\times 10^{-2}$ / 0.316 | $3.69\times 10^{-3}$ / 0.246 | $1.30\times 10^{-3}$ / 0.248 | $1.21\times 10^{-3}$ / 0.256 | 0.246 |
| 0.20 | $3.62\times 10^{-1}$ / 0.613 | $1.41\times 10^{-1}$ / 0.357 | $2.57\times 10^{-2}$ / 0.413 | $1.11\times 10^{-3}$ / 0.398 | $2.08\times 10^{-5}$ / 0.399 | $1.84\times 10^{-4}$ / 0.412 | 0.395 |
| 0.30 | $1.90\times 10^{-1}$ / 0.586 | $7.14\times 10^{-2}$ / 0.482 | $7.98\times 10^{-3}$ / 0.502 | $1.84\times 10^{-4}$ / 0.499 | $3.79\times 10^{-7}$ / 0.500 | $1.94\times 10^{-4}$ / 0.515 | 0.494 |
| 0.50 | $6.00\times 10^{-2}$ / 0.637 | $1.96\times 10^{-2}$ / 0.622 | $8.80\times 10^{-4}$ / 0.625 | $3.91\times 10^{-6}$ / 0.624 | $1.70\times 10^{-8}$ / 0.625 | $1.92\times 10^{-4}$ / 0.644 | 0.620 |
| 1.00 | $1.25\times 10^{-2}$ / 0.768 | $1.19\times 10^{-3}$ / 0.770 | $5.78\times 10^{-6}$ / 0.769 | $1.08\times 10^{-8}$ / 0.769 | $1.06\times 10^{-8}$ / 0.769 | $1.84\times 10^{-4}$ / 0.792 | 0.765 |
| 2.00 | $1.96\times 10^{-3}$ / 0.870 | $2.02\times 10^{-5}$ / 0.871 | $3.92\times 10^{-9}$ / 0.869 | $5.98\times 10^{-9}$ / 0.869 | $5.97\times 10^{-9}$ / 0.869 | $1.55\times 10^{-4}$ / 0.894 | 0.867 |

*(For $F_\pi$ at $L\ge 32, k_{\rm cut}=48$, the $\sim 1.9\times 10^{-4}$ plateau is the UV cutoff difference from $u(48)=3.35\times 10^{-4}$ in the single-regulated loop $G_L$; raising $k_{\rm cut}$ to $66$ removes it — see Table 5.)*

By contrast, in **non-resonant $I=2$ $S$-wave** ($E_{\rm tgt}=3.0$, $m_\pi a_0^{I=2}=-0.0444$):
- At $\epsilon = 0.5$: $\delta_{\rm FV} = 6.90\times 10^{-3}$ ($L=4.15$), $1.25\times 10^{-3}$ ($L=8$), $6.11\times 10^{-5}$ ($L=16$), $1.42\times 10^{-7}$ ($L=32$), $2.72\times 10^{-9}$ ($L=64$), with asymptotic finite-$\epsilon$ bias only **$0.74\%$**.
- At $\epsilon = 1.0$ ($0.335 E_{\rm cm}$): $\delta_{\rm FV} = 1.25\times 10^{-4}$ already at $L=8$, and finite-$\epsilon$ bias is only **$1.29\%$** ($1.71\%$ at $\epsilon=1.5$, $2.04\%$ at $\epsilon=2.0$).

### 3.2 Wrong Limit Order ($\epsilon\to 0^+$ at Fixed $L$)

Fixing $L$ and shrinking $\epsilon$ below the finite-volume level spacing resolves individual Lüscher poles and destroys convergence (`A2.wrong_order`, $E_{\rm tgt}=3.877$, $\mathcal{M}_1$ / $F_\pi$ total rel. error):
- $L=4.1515$: $\epsilon=0.3 \to 0.59/0.56$ (minimum), $\epsilon=0.1 \to 0.75/0.74$, $\epsilon=0.02 \to 0.95/0.95$, $\epsilon=0.005 \to 0.99/0.99$.
- $L=8.0$: $\epsilon=0.1 \to 0.23/0.20$ (minimum), $\epsilon=0.05 \to 0.31/0.30$, $\epsilon=0.02 \to 0.63/0.63$, $\epsilon=0.005 \to 0.90/0.90$.
- $L=16.0$: $\epsilon=0.05 \to 0.31/0.32$, $\epsilon=0.02 \to 0.52/0.52$, $\epsilon=0.01 \to 0.72/0.72$, $\epsilon=0.005 \to 0.86/0.86$.

### 3.3 Universal BBH Envelope Decay Rate in Exclusive Channels (`C4`, `D3`)

**Table 5 — Exponential slope $m_{\rm fit}$ from linear fit to $-\ln(L\cdot \delta_{\rm FV})$ vs $L$:**

| $E_{\rm tgt}/m_\pi$ | $\epsilon/m_\pi$ | $m_{\rm env}^{\rm BBH}$ (`2606.14349v2` Eq. 64) | $m_{\rm fit}(\mathcal{M}_1)$ ($k_c=48$, $L\in[12,40]$) | $m_{\rm fit}(F_\pi)$ ($k_c=66$, $L\in[12,24]$) |
|---:|---:|---:|---:|---:|
| 3.877 | 0.5 | 0.2907 | 0.2894 ($-0.4\%$) | 0.2896 ($-0.4\%$) |
| 3.877 | 0.3 | 0.1748 | 0.1815 ($+3.8\%$) | — |
| 3.000 | 0.5 | 0.3294 | 0.3340 ($+1.4\%$) | 0.3600 ($+9.3\%$) |

The inclusive vector-vector spectral density (`A2.vv_bbh_check`, $E=3.0, \epsilon=0.5$) decays in parallel from $2.44\times 10^{-2}$ ($L=6$) to $5.58\times 10^{-4}$ ($L=16$, relative to $L=20$).

### 3.4 Fixed-$L$ $\epsilon\to 0^+$ Extrapolation: Polynomial Eq. (89) vs Padé Approximants — Pole-Only and Full Yang–Feldman (`A3`, `C2`, `D1`, `G2`)

**Table 6a — Pole-only correlator (`yf_full=False`): relative error $|X_{\rm extrap} - X_{\rm exact}|/|X_{\rm exact}|$ (noiseless):**

| Channel / $E_{\rm tgt}$ | $m_\pi L$ | Poly Eq. (89) $\mathcal{M}_1^{\rm pole}$ (`[4/L,1]`) | Poly sys est | Padé `[0/1]` $\mathcal{M}_1^{\rm pole}$ (`[4/L,1]`) | Padé `[0/1]` $\mathcal{M}_1^{\rm pole}$ (`[0.5,1.5]`) | Padé `[0/2]` $\mathcal{M}_1^{\rm pole}$ (`[0.5,1.5]`) | Poly Eq. (89) $F_\pi^{\rm pole}$ | Padé `[1/1]` $F_\pi^{\rm pole}$ (`[4/L,1]`) | Padé `[1/1]` $F_\pi^{\rm pole}$ (`[0.5,1.5]`) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `CLS-D200` peak (3.877) | 8 | 0.418 | 0.082 | 0.0513 | 0.0132 | 0.1430 | 0.401 | 0.2399 | 0.1618 |
| `CLS-D200` peak (3.877) | 12 | 0.376 | 0.071 | 0.0383 | 0.0538 | 0.0185 | 0.386 | 0.0697 | 0.0173 |
| `CLS-D200` peak (3.877) | 16 | 0.335 | 0.073 | 0.0235 | 0.0533 | 0.0050 | 0.346 | 0.0485 | 0.0223 |
| `CLS-D200` peak (3.877) | 24 | 0.285 | 0.075 | 0.0178 | 0.0544 | 0.0088 | 0.293 | 0.0131 | 0.0293 |
| `CLS-D200` peak (3.877) | 48 | 0.219 | 0.076 | 0.0146 | 0.0540 | 0.0088 | 0.226 | 0.0097 | 0.0293 |
| `BBH-2026` peak (5.000) | 16 | 0.219 | 0.070 | 0.0079 | 0.0228 | 0.0066 | 0.227 | 0.0263 | 0.0131 |
| `BBH-2026` peak (5.000) | 48 | 0.145 | 0.062 | 0.0082 | 0.0234 | 0.0024 | 0.151 | 0.0069 | 0.0096 |
| `Phys-rho` peak (5.540) | 8 | 0.272 | 0.069 | 0.0502 | 0.0441 | 0.0676 | 0.291 | 0.0986 | 0.0737 |
| `Phys-rho` peak (5.540) | 16 | 0.194 | 0.063 | 0.0209 | 0.0197 | 0.0064 | 0.204 | 0.0401 | 0.0112 |
| `Phys-rho` peak (5.540) | 24 | 0.151 | 0.064 | 0.0096 | 0.0176 | 0.0018 | 0.156 | 0.0303 | 0.0068 |
| `Phys-rho` peak (5.540) | 48 | 0.119 | 0.057 | 0.0053 | 0.0176 | 0.0015 | 0.125 | 0.0067 | 0.0065 |
| `CLS-D200` below (3.000) | 16 | 0.145 | 0.081 | 0.0092 | 0.0270 | 0.0062 | 0.116 | 0.0098 | 0.0124 |
| `CLS-D200` above (4.600) | 16 | 0.169 | — | 0.0102 | 0.0162 | 0.0020 | 0.239 | 0.0247 | 0.0079 |
| `I2-Swave` (3.000) | 16 | 0.0021 | 0.0007 | — | — | — | — | — | — |

On even wider HLT-accessible windows for the pole-only correlator (`D1`, CLS D200 peak, $L=16$): `[1.0, 2.5]` yields `M_lin = 69.9%` vs `[0/1]` Padé **$13.7\%$** ($+12.3+115.0i$ vs exact $-3.5+117.1i$), `[0/2]` Padé **$3.55\%$**, and `[1/1]` $F_\pi$ Padé **$14.7\%$**; `[1.5, 3.0]` yields `M_lin = 76.4%` vs `[0/1]` **$20.4\%$** and `[0/2]` **$6.56\%$**.

**Critical dependence on the Yang–Feldman $-1/E_n^L$ term (`G1`–`G2`, Table 6b).**
The `1.5%–5.1%` `[0/1]` accuracy in Table 6a holds **only for the pole-only $2\to 2$ correlator**, where $\mathcal{M}_1^{L,\epsilon,\rm pole} = \mathrm{pref}/f_L(E_{\rm cm}+i\epsilon)$ has zero background numerator and $1/\mathcal{M}_1^{\rm pole}(\epsilon)$ is nearly linear in $\epsilon$. When the full Section 2.1 Yang–Feldman expression $\phi_n = (E_n^L-E_{\rm cm})^{-1} - (E_n^L)^{-1}$ is retained (`yf_full=True`), the exact closed form (§2.1) acquires both the multiplicative phase factor $(E_{\rm cm}/(E_{\rm cm}+i\epsilon))^2$ and the additive $O(\epsilon^2)$ $w=0$ double-pole term. Consequently, $1/\mathcal{M}_1^{\rm YF}(\epsilon)$ picks up a large imaginary quadratic term $\propto (2i/E_{\rm cm})\epsilon^2$ (at $\epsilon=1.0$, $2/E_{\rm cm}\approx 0.52 > \Gamma_\rho/2 = 0.307$), causing **`[0/1]` Padé to fail completely** — performing worse than naive polynomial Eq. (89) across every volume and model (e.g., $73.8\%, 53.7\%, 47.7\%, 42.3\%, 37.9\%, 34.8\%$ on CLS D200 $[4/L, 1.0]$ at $m_\pi L=8, 12, 16, 24, 32, 48$, verified directly against `fv_spectral_weights(..., yf_full=True)` to $\le 1.2\times 10^{-8}$ in `G1`). By contrast, $F_\pi$ `[1/1]` already allows a linear numerator $a_0+a_1\epsilon$ (for the direct $+1$ term), so adding $-1/E_n^L$ changes $F_\pi$ `[1/1]` by at most a few tenths of a percentage point for $L\ge 12$.

To accommodate the $O(\epsilon/E_{\rm cm})$ and $O(\epsilon^2)$ off-shell terms in $\mathcal{M}_1^{\rm YF}$ without knowing the model-specific kinematic factor, any single-resonance correlator with smooth off-shell background admits the local rational form $\frac{r}{\epsilon-\epsilon_p} + c_0 + c_1\epsilon = \frac{a_0 + a_1\epsilon + a_2\epsilon^2}{1 + b_1\epsilon}$:
- **`[1/1]` Padé** (3 complex parameters) reduces CLS D200 `[4/L, 1.0]` errors to $11.2\%$–$1.8\%$ ($L=8$–$48$; nonlinear LS: $11.3\%$–$0.77\%$) and physical-$\rho$ `[4/L, 1.0]` to $11.3\%$–$0.26\%$, but still leaves $21\%$ bias on `[0.5, 1.5]` and $49\%$ on `[1.0, 2.5]` because it lacks the $\epsilon^2$ numerator term.
- **`[2/1]` Padé** (4 complex parameters, linearized and nonlinear LS agreeing within $\le 0.5$ pp for $L\ge 12$) eliminates both off-shell orders: on 5-pt `[0.5, 1.5]`, CLS D200 error falls to $4.9\%$ ($L=12$), **$1.7\%$** ($L=16$), and **$0.5\%$** ($L=24$–$48$), while `[1.0, 2.5]` (4-pt) and `[1.0, 3.0]` (5-pt) reach **$2.8\%$–$2.9\%$** and **$3.4\%$–$3.5\%$** (even outperforming pole-only `[0/1]` on wide windows!). On `[4/L, 1.0]`, `[2/1]` reaches $2.8\%/0.8\%/1.3\%$ at $L=24/32/48$, with the expected trade-off that its extra numerator degree amplifies finite-volume oscillations at small $L$ ($49.1\%$ at $L=8$, $11.9\%$ at $L=12$, $8.8\%$ at $L=16$, where `[1/1]` is more stable at $11.2\%, 14.1\%, 10.2\%$). By contrast, increasing the *denominator* degree (`G2`: `[0/2]` gives $219\%$–$242\%$ on `[0.5, 1.5]` and $96\%$ on `[1.0, 2.5]`; `[1/2]` leaves $6.4\%$–$9.6\%$ and $26.5\%$) performs much worse than `[2/1]`, confirming that the off-shell distortion is a smooth numerator/background polynomial over a single pole rather than a second denominator pole.

**Table 6b — Full Yang–Feldman correlator (`yf_full=True`): noiseless relative error $|X_{\rm extrap} - X_{\rm exact}|/|X_{\rm exact}|$ (`G2`):**

| Channel / $E_{\rm tgt}$ | $m_\pi L$ | Poly Eq. (89) $\mathcal{M}_1^{\rm YF}$ | `[0/1]` $\mathcal{M}_1^{\rm YF}$ (`[4/L,1]`) | `[1/1]` $\mathcal{M}_1^{\rm YF}$ (`[4/L,1]`, lin/NLS) | `[2/1]` $\mathcal{M}_1^{\rm YF}$ (`[4/L,1]`) | `[0/1]` $\mathcal{M}_1^{\rm YF}$ (`[0.5,1.5]`) | `[1/1]` $\mathcal{M}_1^{\rm YF}$ (`[0.5,1.5]`) | `[2/1]` $\mathcal{M}_1^{\rm YF}$ (`[0.5,1.5]`, 5-pt) | `[2/1]` $\mathcal{M}_1^{\rm YF}$ (`[1.0,2.5]`) | `[1/1]` $F_\pi^{\rm YF}$ (`[4/L,1]` / `[0.5,1.5]`) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `CLS-D200` peak (3.877) | 8 | 0.385 | **0.738** | 0.112 / 0.113 | 0.491 | 0.782 | 0.167 | 0.312 | 0.070 | 0.269 / 0.202 |
| `CLS-D200` peak (3.877) | 12 | 0.381 | **0.537** | 0.141 / 0.139 | 0.119 | 0.726 | 0.219 | **0.0487** | **0.0292** | 0.0692 / 0.0169 |
| `CLS-D200` peak (3.877) | 16 | 0.342 | **0.477** | 0.102 / 0.100 | 0.0884 | 0.719 | 0.211 | **0.0174** | **0.0284** | 0.0512 / 0.0201 |
| `CLS-D200` peak (3.877) | 24 | 0.290 | **0.423** | 0.0574 / 0.0510 | **0.0281** | 0.726 | 0.209 | **0.0051** | **0.0291** | 0.0148 / 0.0258 |
| `CLS-D200` peak (3.877) | 32 | 0.260 | **0.379** | 0.0356 / 0.0269 | **0.0079** | 0.719 | 0.209 | **0.0051** | **0.0285** | 0.0052 / 0.0259 |
| `CLS-D200` peak (3.877) | 48 | 0.224 | **0.348** | 0.0180 / 0.0077 | **0.0126** | 0.722 | 0.209 | **0.0053** | **0.0288** | 0.0102 / 0.0261 |
| `BBH-2026` peak (5.000) | 16 | 0.222 | 0.307 | 0.0271 / 0.0266 | 0.0459 | 0.580 | 0.105 | **0.0101** | **0.0103** | 0.0288 / 0.0144 |
| `BBH-2026` peak (5.000) | 24 | 0.189 | 0.246 | 0.0167 / 0.0152 | 0.0260 | 0.575 | 0.107 | **0.0008** | **0.0102** | 0.0150 / 0.0091 |
| `BBH-2026` peak (5.000) | 48 | 0.148 | 0.197 | 0.0128 / 0.0108 | **0.0099** | 0.580 | 0.108 | **0.0015** | **0.0104** | 0.0058 / 0.0088 |
| `Phys-rho` peak (5.540) | 16 | 0.199 | 0.231 | 0.0505 / 0.0519 | 0.0656 | 0.514 | 0.083 | **0.0124** | **0.0068** | 0.0383 / 0.0029 |
| `Phys-rho` peak (5.540) | 24 | 0.152 | 0.206 | 0.0175 / 0.0234 | 0.0548 | 0.513 | 0.081 | **0.0009** | **0.0070** | 0.0310 / 0.0064 |
| `Phys-rho` peak (5.540) | 48 | 0.121 | 0.157 | 0.0026 / 0.0011 | **0.0101** | 0.511 | 0.082 | **0.0010** | **0.0069** | 0.0067 / 0.0059 |
| `CLS-D200` below (3.000) | 24 | 0.072 | 0.181 | 0.0224 / 0.0217 | **0.0072** | 0.472 | 0.080 | **0.0038** | **0.0149** | 0.0017 / 0.0114 |
| `CLS-D200` above (4.600) | 24 | 0.171 | 0.173 | 0.0140 / 0.0116 | **0.0164** | 0.459 | 0.104 | **0.0013** | **0.0074** | 0.0115 / 0.0106 |

- **Model-specific 3-parameter Cauchy-structured ansatz (`kin3b`, `G6a`):** Exploiting the exact Section 2.1 structure $\mathcal{M}_1^{\rm YF}(\epsilon) = (E_{\rm cm}/(E_{\rm cm}+i\epsilon))^2\,\frac{a_0}{1+b_1\epsilon} + \frac{c_2\epsilon^2}{E_{\rm cm}+i\epsilon}$ (3 complex parameters) eliminates `[2/1]`'s small-$L$ finite-volume overshoot on `[4/L, 1.0]` ($15.0\%, 6.2\%, 4.3\%, 1.4\%, 0.88\%, 0.89\%$ at $m_\pi L=8, 12, 16, 24, 32, 48$), gives $2.0\%$–$2.1\%$ on 5-pt `[0.5, 1.5]` ($L\ge 16$; $10.9\%$–$11.2\%$ on `[1.0, 2.5]`), and cuts unbiased noise leverage $5.2\times$ (§4.5), though unlike `[2/1]` it assumes the specific Yang–Feldman kinematic factor.
- **Generality to relativistic LSZ negative-energy poles (`G6b`):** Replacing the equal-time $-1/E_n^L$ term by the relativistic Klein–Gordon LSZ negative-energy pole $\phi_n^{\rm LSZ} = (E_n^L - E_{\rm cm})^{-1} - (E_n^L + E_{\rm cm})^{-1} = 2E_{\rm cm}/((E_n^L)^2 - E_{\rm cm}^2)$ (exact Cauchy closed form verified against discrete sums to $\le 5.9\times 10^{-12}$) still breaks `[0/1]` ($53.0\%, 30.0\%, 25.7\%, 21.6\%, 16.9\%$ on CLS D200 `[4/L, 1.0]` at $L=8, 12, 16, 24, 48$; $53.5\%$–$69.4\%$ on 5-pt `[0.5, 1.5]`), while `[2/1]` again recovers the amplitude cleanly ($1.38\%, 0.26\%, 0.34\%$ on 5-pt `[0.5, 1.5]` at $L=16, 24, 48$; $2.78\%, 1.27\%$ on `[4/L, 1.0]` at $L=24, 48$).

*Caveat:* Padé `[0/1]`/`[1/1]`/`[2/1]` is **not** model-independent for arbitrary multi-channel amplitudes with overlapping poles or nearby branch cuts; it exploits isolated second-sheet pole meromorphicity (elastic $\rho$ resonance). Moreover, `[0/1]` relies specifically on the absence of off-shell background terms (pole-only correlator), whereas `[2/1]` trades two additional complex parameters — and much higher noise sensitivity (§4.5) — for robustness against off-shell backgrounds.

### 3.5 Operator Independence and Yang–Feldman Off-Shell Term: Fixed-$\epsilon$ and Extrapolations (`A4`, `G3`)

Comparing pole-only $\phi_n = (E_n^L - E_{\rm cm})^{-1}$ against (i) the full Yang–Feldman expression $\phi_n - (E_n^L)^{-1}$ (`yf_full`), (ii) modified Gaussian off-shell pion interpolators $\chi_B(E_n^L) = \exp\!\left[-\tfrac{1}{2}((E_n^L-E_{\rm cm})/\mu)^2\right]$ with $\mu = 2 m_\pi$ (`op_mu2`) and $\mu = 4 m_\pi$ (`op_mu4`) (cf. `2603.04094` Fig. 4), and (iii) their combination (`yf_op2`):
- **Fixed-$\epsilon$ convergence ($L=20$, `A4`):** As $\epsilon = 1.50 \to 0.50 \to 0.20 \to 0.10 \to 0.05$, $|\Delta\mathcal{M}_1^{\rm YF}|/|\mathcal{M}_1| = 0.154 \to 0.101 \to 0.062 \to 0.037 \to 0.020$ ($O(\epsilon/E_{\rm cm})$), and $|\Delta F_\pi^{\rm YF}|/|F_\pi| = 0.058 \to 0.046 \to 0.030 \to 0.018 \to 0.0097$. Operator difference (`op_mu2`): $|\Delta\mathcal{M}_1^{\rm op2}|/|\mathcal{M}_1| = 0.089 \to 0.023 \to 0.0059 \to 0.0018 \to 4.9\times 10^{-4}$ ($O(\epsilon^2/\mu^2)$); $|\Delta F_\pi^{\rm op2}|/|F_\pi| = 1.1\times 10^{-3} \to 2.5\times 10^{-3} \to 2.5\times 10^{-3} \to 1.8\times 10^{-3} \to 1.1\times 10^{-3}$.
- **Extrapolation comparison across all five correlators (`G3`, Table 6c):** Although all five correlators converge to the same exact $\epsilon\to 0^+$ limit, **`[0/1]` Padé fails not only on `yf_full` ($42.3\%$–$47.7\%$ on `[4/L, 1.0]`, $71.9\%$–$74.1\%$ on `[0.5, 1.5]`) but under every off-shell operator variation** (`op_mu2`: $21.7\%$–$26.3\%$ / $49.3\%$–$49.5\%$; `op_mu4`: $8.2\%$–$10.9\%$ / $27.3\%$–$27.5\%$; `yf_op2`: $29.0\%$–$33.6\%$ / $50.9\%$–$51.6\%$). Even `[1/1]` breaks down on `op_mu2` over `[0.5, 1.5]` ($112\%$–$114\%$) because the symmetric Gaussian form factor distorts $\mathcal{M}_1$ at $O(\epsilon^2)$ rather than $O(\epsilon)$. By contrast, **`[2/1]` Padé is operator-invariant across all five correlators**: on `[4/L, 1.0]` all five give identically $8.7\%$–$8.9\%$ at $L=16$, $6.3\%$–$6.4\%$ at $L=20$, and **$2.7\%$–$2.8\%$** at $L=24$ (pure FV residual); on 5-pt `[0.5, 1.5]` all five give **$0.9\%$–$1.7\%$** at $L=16$, **$0.2\%$–$0.9\%$** at $L=20$, and **$0.1\%$–$1.2\%$** at $L=24$. For $F_\pi$, `[1/1]` remains stable across all five correlators ($1.0\%$–$1.5\%$ at $L=24$ on `[4/L, 1.0]`, $2.6\%$–$4.7\%$ on `[0.5, 1.5]`), and `[2/1]` brings `[0.5, 1.5]` down to $0.3\%$–$1.2\%$.

**Table 6c — Operator-independence of $\epsilon\to 0^+$ extrapolations on the CLS D200 $\rho$ peak (`G3`, noiseless relative errors):**

| $m_\pi L$ & Window | Variant | $\mathcal{M}_1$ Poly Eq. (89) | $\mathcal{M}_1$ `[0/1]` | $\mathcal{M}_1$ `[1/1]` | $\mathcal{M}_1$ `[2/1]` | $F_\pi$ `[1/1]` | $F_\pi$ `[2/1]` |
|---|---|---:|---:|---:|---:|---:|---:|
| $L=20$, `[4/L, 1.0]` | `pole_only` | 0.311 | 0.0227 | 0.0374 | **0.0635** | 0.0353 | 0.0640 |
| $L=20$, `[4/L, 1.0]` | `yf_full` | 0.309 | **0.4675** | 0.0835 | **0.0640** | 0.0355 | 0.0644 |
| $L=20$, `[4/L, 1.0]` | `op_mu2` ($\mu=2$) | 0.317 | **0.2390** | 0.0803 | **0.0634** | 0.0305 | 0.0635 |
| $L=20$, `[4/L, 1.0]` | `op_mu4` ($\mu=4$) | 0.313 | **0.0965** | 0.0161 | **0.0635** | 0.0328 | 0.0638 |
| $L=20$, `[4/L, 1.0]` | `yf_op2` | 0.315 | **0.3155** | 0.0261 | **0.0637** | 0.0330 | 0.0641 |
| $L=20$, `[0.5, 1.5]` (5-pt) | `pole_only` | 0.477 | 0.0553 | 0.0064 | **0.0023** | 0.0280 | 0.0009 |
| $L=20$, `[0.5, 1.5]` (5-pt) | `yf_full` | 0.475 | **0.7410** | 0.2096 | **0.0077** | 0.0250 | 0.0066 |
| $L=20$, `[0.5, 1.5]` (5-pt) | `op_mu2` ($\mu=2$) | 0.487 | **0.4949** | **1.1441** | **0.0087** | 0.0452 | 0.0080 |
| $L=20$, `[0.5, 1.5]` (5-pt) | `op_mu4` ($\mu=4$) | 0.480 | **0.2747** | 0.2204 | **0.0023** | 0.0352 | 0.0026 |
| $L=20$, `[0.5, 1.5]` (5-pt) | `yf_op2` | 0.484 | **0.5161** | 0.1121 | **0.0084** | 0.0431 | 0.0098 |
| $L=24$, `[4/L, 1.0]` | all 5 variants (range) | 0.285–0.295 | 0.018–0.423 | 0.009–0.088 | **0.0270–0.0281** | 0.0095–0.0148 | 0.0272–0.0282 |
| $L=24$, `[0.5, 1.5]` (5-pt) | all 5 variants (range) | 0.476–0.493 | 0.054–0.726 | 0.007–1.129 | **0.0009–0.0116** | 0.0258–0.0474 | 0.0027–0.0115 |

---

## 4. HLT / Backus–Gilbert and Eigenspace Spectral Reconstruction (Suites B, C3, D2, E, F, G)

### 4.1 High-Precision Noiseless Convergence (`B1`, $L=12, E_{\rm cm}=3.86862, \epsilon=0.5$)

Moments $f_n = \int_{E_0}^\infty dE\, e^{-(n-\alpha)\tau_0 E} K(E)$ use the exact complex exponential integral $-i e^{-c(E_{\rm cm}+i\epsilon)} E_1(c(E_0-E_{\rm cm}-i\epsilon))$ (`mpmath.e1`, verified against `mpmath.quad` to $<10^{-25}$). Precision check at $N=32, \tau_0=0.26, \alpha=0$: `dps=100, 140, 180` all give identically $\sqrt{A/A_0} = 5.562400\times 10^{-3}$ ($K_{\rm Re}$) and $1.137689\times 10^{-1}$ ($K_{\rm Im}$).

**Table 7 — Noiseless $\sqrt{A[\bm{g}]/A[0]}$ for Cauchy Re, Cauchy Im, and Gaussian kernels ($\alpha=0, E_0=2.0$):**

| $\tau_0$ | $N$ | $t_{\max}$ | $\sqrt{A/A_0}$ ($K_{\rm Re}$) | $\sqrt{A/A_0}$ ($K_{\rm Im}$) | $\sqrt{A/A_0}$ (Gauss) | $dF$ (Re, Im) | $d\mathcal{M}$ (Re, Im) |
|---:|---:|---:|---:|---:|---:|---|---|
| 0.13 | 8 | 1.04 | $3.29\times 10^{-1}$ | $4.10\times 10^{-1}$ | $3.36\times 10^{-1}$ | (0.008, 0.636) | (0.053, 0.875) |
| 0.13 | 16 | 2.08 | $1.40\times 10^{-1}$ | $1.58\times 10^{-1}$ | $8.29\times 10^{-2}$ | (0.008, 0.265) | (0.049, 0.609) |
| 0.13 | 24 | 3.12 | $4.58\times 10^{-2}$ | $1.02\times 10^{-1}$ | $1.06\times 10^{-2}$ | (0.046, 0.153) | (0.268, 0.402) |
| 0.13 | 32 | 4.16 | $1.97\times 10^{-2}$ | $8.15\times 10^{-2}$ | $8.05\times 10^{-4}$ | float64 overflow$^*$ | float64 overflow$^*$ |
| 0.13 | 40 | 5.20 | $6.40\times 10^{-3}$ | $7.72\times 10^{-2}$ | $4.97\times 10^{-5}$ | float64 overflow$^*$ | float64 overflow$^*$ |
| 0.26 | 16 | 4.16 | $7.30\times 10^{-2}$ | $1.40\times 10^{-1}$ | $2.14\times 10^{-2}$ | (0.021, 0.137) | (0.076, 0.424) |
| 0.26 | 24 | 6.24 | $1.70\times 10^{-2}$ | $1.19\times 10^{-1}$ | $1.20\times 10^{-3}$ | (0.016, 0.038) | (0.066, 0.178) |
| 0.26 | 32 | 8.32 | $5.56\times 10^{-3}$ | $1.14\times 10^{-1}$ | $3.39\times 10^{-5}$ | float64 overflow$^*$ | float64 overflow$^*$ |
| 0.50 | 24 | 12.0 | $9.30\times 10^{-3}$ | $1.69\times 10^{-1}$ | $2.62\times 10^{-4}$ | (0.008, 0.024) | (0.004, 0.086) |
| 0.50 | 32 | 16.0 | $3.29\times 10^{-3}$ | $1.62\times 10^{-1}$ | $9.60\times 10^{-6}$ | float64 overflow$^*$ | float64 overflow$^*$ |

$^*$When $\|\bm{g}\|_2 \gtrsim 10^{16}$ (unregulated $\lambda=0$ at $N\ge 32$, and also `I=2` at $N\ge 24$), evaluating $\bm{g}^T\bm{C}$ with a `float64` correlator amplifies $10^{-16}$ rounding into $O(1$–$10^{10})$ errors; regulated noisy runs ($\lambda > 0$) keep $\|\bm{g}\|_2 \lesssim 10^6$ and are unaffected, and arbitrary-precision `mpmath` correlator evaluation (`E3`) evaluates $\lambda=0$ cleanly at $N=24$ and $N=32$.

**Effect of $\alpha < 0$ and low-lying state subtraction (`B1`, $N=24, \tau_0=0.26$):**
- $E_0=0.0, \alpha=0.0 \to -0.5 \to -1.0 \to -2.0$: $\sqrt{A/A_0}$ for $K_{\rm Im}$ drops $0.150 \to 0.0976 \to 0.0919 \to 0.0741$ ($\|\bm{g}\|=1.2\times 10^{15}\to 2.7\times 10^{16}$).
- $E_0=2.0, \alpha=0.0 \to -0.5 \to -1.0 \to -2.0$: $\sqrt{A/A_0}$ for $K_{\rm Im}$ drops **$0.119 \to 0.0234$ ($5.1\times$!) $\to 0.0201 \to 0.0168$**, with $\|\bm{g}\|_2 = 5.99\times 10^{19} \to 4.95\times 10^{19} \to 6.88\times 10^{19} \to 1.30\times 10^{20}$. Thus $\alpha = -0.5$ is a strictly superior baseline for the $1/E$ tail of $K_{\rm Im}$.
- Subtracting the lowest $K_{\rm sub}=0, 1, 2, 4$ finite-volume states (cf. `2611.41322v1`) cuts $\sqrt{A/A_0}$ for $K_{\rm Re}$ from $1.70\times 10^{-2} \to 8.87\times 10^{-3} \to 5.29\times 10^{-3} \to 2.01\times 10^{-3}$ (and drops `dF` to $2.43\times 10^{-3}$ at $K_{\rm sub}=1$), while leaving $\alpha=0$ $K_{\rm Im}$ stuck at $0.119$–$0.128$ (and raising $\|\bm{g}\|_2$ to $8.6\times 10^{21}$).

### 4.2 Correlated Noise Phase Diagram: Matched $\rho$ Peak vs $I=2$ $S$-Wave (Pole-Only Baseline, `B2`, `E2`, `E3`; Full Yang–Feldman in §4.5)

Parameters: $m_\pi L=16$ (with volume check at $m_\pi L=24$), $N=24$, $\tau_0=0.26$ ($t_{\max}=6.24/m_\pi \approx 6.15$ fm), $\alpha=-0.5$, $E_0=2.0$, Parisi–Lepage noise $\sigma_C(\tau_k)=\eta_0|C(\tau_1)|e^{-m_\pi(\tau_k-\tau_1)}$, $\mathrm{Corr}_{ij}=0.85^{|i-j|}$, 16-point $\log_{10}(\lambda/\lambda_{\rm ref})\in[0, -30]$ scan. To compare the resonant $\rho$ peak ($E_{\rm cm}=3.8863 m_\pi$ at $L=16$) and non-resonant $I=2$ $S$-wave ($E_{\rm cm}=2.9891 m_\pi$) on an identical footing, Table 8 reports the deterministic oracle-optimal HLT RMSE $\min_\lambda \sqrt{\mathrm{bias}^2+\sigma_{\rm stat}^2}$ **relative to the smeared finite-volume value $X^{L,\epsilon}$** for all three observables, alongside the finite-$\epsilon$ smearing bias $\delta_{\rm smear} = |X^{L,\epsilon}-X^{\infty,0}|/|X^{\infty,0}|$ that separates $X^{L,\epsilon}$ from the unsmeared infinite-volume amplitude $X^{\infty,0}$.

**Table 8 — Matched fixed-$\epsilon$ oracle HLT error relative to smeared $X^{L,\epsilon}$ (`B2`, `E2`, $m_\pi L=16$, $N=24, \tau_0=0.26, \alpha=-0.5$) and smearing bias $\delta_{\rm smear}$ relative to $X^{\infty,0}$:**

| $\epsilon/m_\pi$ | $\epsilon/E_{\rm cm}$ ($\rho$ / $I=2$) | $\delta_{\rm smear}$ ($F_\pi$ / $\mathcal{M}_1$ / $I=2$) | $\eta_0=10^{-3}$ ora vs $X^{L,\epsilon}$ ($F_\pi$ / $\mathcal{M}_1$ / $I=2$) | $\eta_0=10^{-5}$ ora vs $X^{L,\epsilon}$ ($F_\pi$ / $\mathcal{M}_1$ / $I=2$) | $\eta_0=10^{-7}$ ora vs $X^{L,\epsilon}$ ($F_\pi$ / $\mathcal{M}_1$ / $I=2$) |
|---:|---|---:|---:|---:|---:|
| 0.20 | 0.051 / 0.067 | 0.426 / 0.413 / 0.0038 | 0.821 / 0.934 / 0.771 | 0.698 / 0.879 / 0.657 | 0.605 / 0.829 / 0.553 |
| 0.30 | 0.077 / 0.100 | 0.519 / 0.502 / 0.0047 | 0.731 / 0.872 / 0.624 | 0.570 / 0.771 / 0.466 | 0.457 / 0.688 / 0.342 |
| 0.50 | 0.129 / 0.167 | 0.646 / 0.625 / 0.0074 | 0.563 / 0.735 / 0.415 | 0.366 / 0.553 / 0.233 | 0.247 / 0.421 / 0.120 |
| 0.75 | 0.193 / 0.251 | 0.738 / 0.714 / 0.0104 | 0.399 / 0.561 / 0.227 | 0.207 / 0.339 / 0.074 | 0.110 / 0.192 / 0.029 |
| 1.00 | 0.257 / 0.335 | 0.795 / 0.769 / 0.0129 | 0.284 / 0.386 / 0.111 | 0.120 / 0.190 / 0.037 | 0.047 / 0.073 / 0.015 |
| 1.50 | 0.386 / 0.502 | 0.861 / 0.833 / 0.0171 | 0.185 / 0.160 / 0.069 | 0.056 / 0.060 / 0.007 | 0.013 / 0.030 / 0.001 |
| 2.00 | 0.515 / 0.669 | 0.898 / 0.869 / 0.0204 | 0.090 / 0.074 / 0.079 | 0.026 / 0.059 / 0.023 | 0.013 / 0.059 / 0.022 |

Minimum $\epsilon/E_{\rm cm}$ for $\le 20\%$ / $\le 10\%$ oracle error relative to $X^{L,\epsilon}$ (`B2`, `E2`):
- $\eta_0=10^{-2}$: $0.51$/none ($F_\pi$, $\mathcal{M}_1$), $0.50$/none ($I=2$);
- $\eta_0=10^{-3}$: $0.39$/$0.51$ ($F_\pi$, $\mathcal{M}_1$), $0.33$/$0.50$ ($I=2$);
- $\eta_0=10^{-4}$: $0.26$/$0.39$ ($F_\pi$), $0.39$/$0.39$ ($\mathcal{M}_1$), $0.25$/$0.33$ ($I=2$);
- $\eta_0=10^{-5}$: $0.26$/$0.39$ ($F_\pi$, $\mathcal{M}_1$), $0.25$/$0.25$ ($I=2$);
- $\eta_0=10^{-6}$: $0.19$/$0.26$ ($F_\pi$), $0.26$/$0.39$ ($\mathcal{M}_1$), $0.17$/$0.25$ ($I=2$);
- $\eta_0=10^{-7}$: $0.19$/$0.26$ ($F_\pi$, $\mathcal{M}_1$), $0.17$/$0.25$ ($I=2$);
- $\eta_0=10^{-8}$: $0.13$/$0.19$ ($F_\pi$), $0.19$/$0.26$ ($\mathcal{M}_1$), $0.17$/$0.25$ ($I=2$).

Two immediate conclusions follow from Table 8:
1. **Measured relative to the smeared value $X^{L,\epsilon}$, both channels have similar HLT resolution limits** ($\epsilon/E_{\rm cm}\gtrsim 0.25$–$0.39$ at $\eta_0=10^{-3}$–$10^{-5}$ for $\le 20\%$ error, consistent with Hashimoto's inclusive rule $\epsilon\gtrsim (0.2$–$0.4)E$). At matched dimensionless width $\epsilon/E_{\rm cm}\approx 0.25$ ($\rho$ at $\epsilon=1.0$ vs $I=2$ at $\epsilon=0.75$), oracle errors at $\eta_0=10^{-5}$ are $12.0\%$ ($F_\pi$) and $19.0\%$ ($\mathcal{M}_1$) vs $7.4\%$ ($I=2$).
2. **Measured relative to the unsmeared amplitude $X^{\infty,0}$ at fixed $\epsilon$, the channels diverge sharply solely because of $\delta_{\rm smear}$**: at $\epsilon=1.0 m_\pi$, $\delta_{\rm smear}$ is only $1.29\%$ in $I=2$ versus $79.5\%$ ($F_\pi$) and $76.9\%$ ($\mathcal{M}_1$) on the $\rho$ peak. Table 9 confirms this across 400 correlated Monte Carlo draws (identical shared-correlator ensemble at $L=16$; $L=24$ matches within $\le 1$ percentage point).

**Table 9 — Matched 400-draw MC fixed-$\epsilon$ comparison ($m_\pi L=16$, `E3`): oracle RMS and blinded SA median [IQR], measured identically relative to smeared $X^{L,\epsilon}$ AND relative to unsmeared $X^{\infty,0}$:**

| Observable & $\epsilon$ | $\eta_0$ | $\lambda=0$ ($N=24$) vs $X^{L,\epsilon}$ | Oracle RMS vs $X^{L,\epsilon}$ | Blinded SA med [IQR] vs $X^{L,\epsilon}$ | Oracle RMS vs $X^{\infty,0}$ | Blinded SA med [IQR] vs $X^{\infty,0}$ |
|---|---:|---:|---:|---:|---:|---:|
| $\rho$ $F_\pi$, $\epsilon=1.0$ ($\epsilon/E=0.257$) | $10^{-3}$ | 0.0045 | 0.282 | 0.379 [0.332, 0.452] | 0.848 | 0.881 [0.833, 0.893] |
| $\rho$ $\mathcal{M}_1$, $\epsilon=1.0$ ($\epsilon/E=0.257$) | $10^{-3}$ | 0.0061 | 0.387 | 0.421 [0.364, 0.526] | 0.858 | 0.860 [0.843, 0.877] |
| $I=2$ $\mathcal{M}_0$, $\epsilon=0.75$ ($\epsilon/E=0.251$) | $10^{-3}$ | 0.0080 | 0.227 | 0.282 [0.253, 0.357] | 0.221 | 0.277 [0.246, 0.356] |
| $I=2$ $\mathcal{M}_0$, $\epsilon=1.0$ ($\epsilon/E=0.335$) | $10^{-3}$ | 0.0140 | 0.110 | 0.206 [0.176, 0.445] | 0.100 | 0.197 [0.165, 0.455] |
| $I=2$ $\mathcal{M}_0$, $\epsilon=1.5$ ($\epsilon/E=0.502$) | $10^{-3}$ | 0.0320 | 0.069 | 0.078 [0.063, 0.103] | 0.063 | 0.072 [0.058, 0.102] |
| $\rho$ $F_\pi$, $\epsilon=1.0$ ($\epsilon/E=0.257$) | $10^{-5}$ | 0.0045 | 0.121 | 0.160 [0.105, 0.172] | 0.815 | 0.832 [0.803, 0.835] |
| $\rho$ $\mathcal{M}_1$, $\epsilon=1.0$ ($\epsilon/E=0.257$) | $10^{-5}$ | 0.0061 | 0.192 | 0.233 [0.207, 2.019] | 0.813 | 0.817 [0.811, 0.915] |
| $I=2$ $\mathcal{M}_0$, $\epsilon=0.75$ ($\epsilon/E=0.251$) | $10^{-5}$ | 0.0080 | 0.074 | 0.164 [0.158, 0.179] | 0.066 | 0.156 [0.149, 0.179] |
| $I=2$ $\mathcal{M}_0$, $\epsilon=1.0$ ($\epsilon/E=0.335$) | $10^{-5}$ | 0.0140 | 0.038 | 0.057 [0.048, 0.177] | 0.027 | 0.047 [0.038, 0.175] |
| $I=2$ $\mathcal{M}_0$, $\epsilon=1.5$ ($\epsilon/E=0.502$) | $10^{-5}$ | 0.0320 | 0.007 | 0.040 [0.020, 0.086] | 0.014 | 0.034 [0.014, 0.087] |
| $\rho$ $F_\pi$, $\epsilon=1.0$ ($\epsilon/E=0.257$) | $10^{-7}$ | 0.0045 | 0.047 | 0.066 [0.061, 0.305] | 0.805 | 0.809 [0.803, 0.810] |
| $\rho$ $\mathcal{M}_1$, $\epsilon=1.0$ ($\epsilon/E=0.257$) | $10^{-7}$ | 0.0061 | 0.071 | 0.146 [0.113, 0.153] | 0.783 | 0.794 [0.777, 0.796] |
| $I=2$ $\mathcal{M}_0$, $\epsilon=1.0$ ($\epsilon/E=0.335$) | $10^{-7}$ | 0.0140 | 0.015 | 0.019 [0.017, 0.024] | 0.018 | 0.016 [0.009, 0.021] |
| $\rho$ $F_\pi$, $\epsilon=1.5$ ($\epsilon/E=0.386$) | $10^{-5}$ | 0.0092 | 0.056 | 0.064 [0.059, 0.152] | 0.867 | 0.870 [0.853, 0.871] |
| $\rho$ $\mathcal{M}_1$, $\epsilon=1.5$ ($\epsilon/E=0.386$) | $10^{-5}$ | 0.0371 | 0.057 | 0.067 [0.040, 0.391] | 0.838 | 0.838 [0.836, 0.842] |

*(Empirical 400-draw MC oracle RMS values in Table 9 match the analytic oracle values in Table 8 within $\le 0.002$. In the stored single-draw B3 dataset audited in `E1`, the $I=2$ point at $\epsilon=1.0, \eta_0=10^{-5}$ gave $4.7\%$ vs smeared / $3.9\%$ vs unsmeared — right at the lower quartile of the 400-draw SA distribution above — while several stored $\rho$ single-draw points at $\epsilon=1.0$ measured the same fixed-$\epsilon$ way vs smeared gave $5.7\%$ [$F_\pi$, $L=24$, $\eta_0=10^{-3}$], $6.3\%$–$6.5\%$ [$F_\pi$, $L=16, 24$, $\eta_0=10^{-7}$], and $4.9\%$ [$\mathcal{M}_1$, $L=24$, $\eta_0=10^{-7}$].)*

**Comparison with EA (`2605.14652v2`), MC validation, noise & stride sensitivity (`B2`, $\epsilon=0.5, \eta_0=10^{-5}, F_\pi^{\rm exact,L}=0.7181+2.5002i$):**
- **Eigenspace Analysis (EA) oracle:** $\mathrm{Re}\,F_\pi$ ($K_{\rm Re}$): $k=5$, $\mathrm{bias}=+0.0048$, $\sigma_{\rm stat}=0.00047$ ($0.7\%$ total error). $\mathrm{Im}\,F_\pi$ ($K_{\rm Im}$): $k=11$, $\mathrm{bias}=-0.850$, $\sigma_{\rm stat}=0.443$ ($38\%$ total error — dominated by the $1/E$ tail).
- **400-draw correlated MC validation at HLT SA ($\alpha=-0.5$):** $\mathrm{Re}\,F_\pi$: $\sigma_{\rm emp}=0.0048$ vs $\sigma_{\rm pred}=0.0050$, mean $0.7512$ (true $0.7181$), total SA err $0.0234$, **$1\sigma$ coverage $0.0175$**. $\mathrm{Im}\,F_\pi$: $\sigma_{\rm emp}=0.0314$ vs $\sigma_{\rm pred}=0.0309$, mean $1.3608$ (true $2.5002$), total SA err $0.2354$, **$1\sigma$ coverage $0.000$**. Exact covariance propagation is verified to $1.4\%$–$4.4\%$, while non-oracle SA severely underestimates the systematic bias under a false plateau.
- **Temporal correlation & noise model sensitivity:** `parisi_lepage` $\rho_{\rm corr}=0.00 / 0.70 / 0.85 / 0.95$ gives `F_ora = 0.3809 / 0.3779 / 0.3655 / 0.3466`; switching to `const_rel` ($\rho_{\rm corr}=0.85$) drops `F_ora` to **`0.1944`** (nearly $2\times$ better), quantifying the Parisi–Lepage exponential S/N penalty.
- **Lattice-spacing stride invariance (fixed noise floor anchored at $\tau=0.26$):** $(\tau_0, N, t_{\max}) = (0.13, 32, 4.16) \to 0.3968$; $(0.26, 16, 4.16) \to 0.3948$; $(0.26, 24, 6.24) \to 0.3655$; $(0.50, 12, 6.00) \to 0.3976$.

### 4.3 Error Separation in $\epsilon\to 0^+$ Closure Tests: Extrapolation Bias vs Finite-Basis & Noise-Driven HLT Errors (Pole-Only Baseline, `E1`, `E3`, `E4`, `B3`, `C3`, `D2`)

An end-to-end $\epsilon\to 0^+$ closure test combines four distinct error sources:
1. **Extrapolation model bias ($\Delta_{\rm extrap}$):** $|\mathcal{E}(X_{\rm exact}^{L,\cdot}) - X^{\infty,0}|/|X^{\infty,0}|$, evaluated on exact noiseless smeared finite-volume inputs ($\eta_0=0, N=\infty$; finite-$L$ error is $<0.1\%$ at $L\ge 16, \epsilon\ge 0.5$).
2. **Zero-noise finite-$N$ HLT basis truncation ($\Delta_{\rm basis}$):** $|\mathcal{E}(X_{\lambda=0, N=24}) - \mathcal{E}(X_{\rm exact}^{L,\cdot})|/|X^{\infty,0}|$, computed in exact 120-digit `mpmath` arithmetic at $\lambda=0$ (and checked at $N=32$, `dps=140/180`).
3. **Noise-forced HLT regularization bias + statistical scatter ($\Delta_{\rm HLT\text{-}only}$):** $|\mathcal{E}(X_{\rm HLT,noisy}(\eta_0)) - \mathcal{E}(X_{\rm exact}^{L,\cdot})|/|X^{\infty,0}|$, cleanly isolated from $\Delta_{\rm extrap}$ and further split into deterministic regularization bias on the mean correlator ($\Delta_{\rm reg} = |\mathcal{E}(X_{\rm HLT,mean}(\eta_0)) - \mathcal{E}(X_{\rm exact}^{L,\cdot})|/|X^{\infty,0}|$) and 400-draw statistical scatter ($\sigma_{\rm stat}$).
4. **Pure statistical noise without HLT bias:** perturbing exact smeared values $X_{\rm exact}^{L,\epsilon}$ solely with zero-mean noise (`pure_stat_only` using $\delta X_{\rm stat}$, and `E4` using isotropic zero-mean noise at the oracle fixed-$\epsilon$ RMSE budget or uniform $\sigma_{\rm rel}$).

**Audit of the original single-draw `B3` linear closure test (`E1`, $\epsilon\in\{0.5, 0.75, 1.0\}$):**
A linear fit to the exact noiseless smeared $\rho$-peak values on $\epsilon\in\{0.5, 0.75, 1.0\}$ **already errs by $50.3\%$ ($F_\pi$) and $48.5\%$–$49.0\%$ ($\mathcal{M}_1$)** under OLS ($45.3\%$–$56.7\%$ under the stored B3 WLS weights). Consequently, the original single-draw linear WLS total errors of $52.9\%$–$122.0\%$ (`B3`, $\eta_0=10^{-3}$–$10^{-7}$, $L=16, 24$) were heavily contaminated by linear-extrapolation model bias (roughly half to three-quarters of the total) and must **not** be read as a pure noise limit. On the same stored B3 data, extrapolating $I=2$ $S$-wave linearly over $\epsilon\in\{0.5, 0.75, 1.0\}$ gives $56.2\%$ (WLS) / $44.6\%$ (OLS) at $\eta_0=10^{-5}$ ($181.6\%$ WLS / $365.8\%$ OLS at $\eta_0=10^{-3}$) despite only $0.26\%$ noiseless linear bias.

Table 10 replaces those single-draw numbers with the full 400-draw correlated Monte Carlo and deterministic oracle decomposition across all three channels and extrapolation windows (`E3`, $m_\pi L = 16$; $m_\pi L = 24$ agrees within $\le 2$ percentage points across every row, and an independent-per-$\epsilon$ noise cross-check at $\eta_0=10^{-5}$ yields the same conclusions).

**Table 10 — Four-layer error separation for $\epsilon\to 0^+$ extrapolations ($m_\pi L = 16$, $N=24, \tau_0=0.26, \alpha=-0.5$, 400 correlated MC draws, `E3`):**

| Channel & extrapolator / window | $\eta_0$ | $\Delta_{\rm extrap}$ (noiseless) | $\Delta_{\rm basis}$ ($\lambda=0, N=24$) | Oracle $\Delta_{\rm reg}$ | Oracle $\sigma_{\rm stat}$ (med) | Oracle $\Delta_{\rm HLT\text{-}only}$ (med) | Oracle $\Delta_{\rm tot}$ (med) | Pure-stat only (med) | Blinded SA-WLS $\Delta_{\rm HLT\text{-}only}$ (med) | Blinded SA-WLS $\Delta_{\rm tot}$ med [IQR] |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| $\rho$ $F_\pi$, linear $\{0.5, 0.75, 1.0\}$ | $10^{-3}$ | **0.504** | 0.034 | 0.348 | 0.063 | 0.345 | 0.841 | 0.063 | 0.390 | 0.878 [0.850, 0.908] |
| $\rho$ $F_\pi$, linear $\{0.5, 0.75, 1.0\}$ | $10^{-5}$ | **0.504** | 0.034 | 0.238 | 0.041 | 0.234 | 0.734 | 0.041 | 0.286 | 0.781 [0.697, 0.792] |
| $\rho$ $F_\pi$, linear $\{0.5, 0.75, 1.0\}$ | $10^{-7}$ | **0.504** | 0.034 | 0.168 | 0.022 | 0.169 | 0.671 | 0.022 | 0.195 | 0.694 [0.662, 0.704] |
| $\rho$ $\mathcal{M}_1$, linear $\{0.5, 0.75, 1.0\}$ | $10^{-3}$ | **0.487** | 0.113 | 0.420 | 0.141 | 0.414 | 0.899 | 0.141 | 0.479 | 0.961 [0.938, 1.003] |
| $\rho$ $\mathcal{M}_1$, linear $\{0.5, 0.75, 1.0\}$ | $10^{-5}$ | **0.487** | 0.113 | 0.334 | 0.104 | 0.349 | 0.834 | 0.104 | 0.397 | 0.882 [0.867, 0.934] |
| $\rho$ $\mathcal{M}_1$, linear $\{0.5, 0.75, 1.0\}$ | $10^{-7}$ | **0.487** | 0.113 | 0.284 | 0.049 | 0.283 | 0.768 | 0.049 | 0.314 | 0.798 [0.719, 0.826] |
| $I=2$ $\mathcal{M}_0$, linear $\{0.5, 0.75, 1.0\}$ | $10^{-3}$ | **0.0025** | 0.035 | 0.557 | 0.331 | 0.559 | 0.559 | 0.331 | 0.774 | 0.773 [0.675, 0.884] |
| $I=2$ $\mathcal{M}_0$, linear $\{0.5, 0.75, 1.0\}$ | $10^{-5}$ | **0.0025** | 0.035 | 0.434 | 0.026 | 0.434 | 0.434 | 0.026 | 0.458 | 0.457 [0.379, 0.567] |
| $I=2$ $\mathcal{M}_0$, linear $\{0.5, 0.75, 1.0\}$ | $10^{-7}$ | **0.0025** | 0.035 | 0.210 | 0.069 | 0.211 | 0.211 | 0.069 | 0.269 | 0.267 [0.206, 0.311] |
| $I=2$ $\mathcal{M}_0$, linear $\{1.0, 1.5, 2.0\}$ | $10^{-3}$ | **0.0062** | 0.031 | 0.170 | 0.076 | 0.179 | 0.175 | 0.076 | 0.391 | 0.385 [0.308, 0.525] |
| $I=2$ $\mathcal{M}_0$, linear $\{1.0, 1.5, 2.0\}$ | $10^{-5}$ | **0.0062** | 0.031 | 0.060 | 0.011 | 0.061 | **0.056** | 0.011 | 0.092 | **0.088** [0.053, 0.165] |
| $I=2$ $\mathcal{M}_0$, linear $\{1.0, 1.5, 2.0\}$ | $10^{-7}$ | **0.0062** | 0.031 | 0.038 | 0.014 | 0.040 | **0.042** | 0.014 | 0.048 | **0.048** [0.035, 0.075] |
| $\rho$ $F_\pi$, Padé `[1/1]` $\{0.5, 0.75, 1.0, 1.5\}$ | $10^{-3}$ | **0.021** | 0.303$^\dagger$ | 0.861 | 0.043 | **0.866** | 0.855 | 0.402 | 0.916 | 0.907 [0.867, 0.923] |
| $\rho$ $F_\pi$, Padé `[1/1]` $\{0.5, 0.75, 1.0, 1.5\}$ | $10^{-5}$ | **0.021** | 0.303$^\dagger$ | 0.764 | 0.041 | **0.758** | 0.749 | 0.217 | 0.815 | 0.805 [0.753, 0.819] |
| $\rho$ $F_\pi$, Padé `[1/1]` $\{0.5, 0.75, 1.0, 1.5\}$ | $10^{-7}$ | **0.021** | 0.303$^\dagger$ | 0.676 | 0.031 | **0.676** | 0.667 | 0.073 | 0.723 | 0.714 [0.685, 0.760] |
| $\rho$ $\mathcal{M}_1$, Padé `[0/1]` $\{0.5, 0.75, 1.0, 1.5\}$ | $10^{-3}$ | **0.054** | 0.411$^\dagger$ | 0.894 | 0.070 | **0.894** | 0.894 | 0.500 | 0.907 | 0.908 [0.883, 0.953] |
| $\rho$ $\mathcal{M}_1$, Padé `[0/1]` $\{0.5, 0.75, 1.0, 1.5\}$ | $10^{-5}$ | **0.054** | 0.411$^\dagger$ | 0.786 | 0.094 | **0.800** | 0.800 | 0.529 | 0.848 | 0.851 [0.824, 0.914] |
| $\rho$ $\mathcal{M}_1$, Padé `[0/1]` $\{0.5, 0.75, 1.0, 1.5\}$ | $10^{-7}$ | **0.054** | 0.411$^\dagger$ | 0.698 | 0.065 | **0.693** | 0.693 | 0.299 | 0.726 | 0.733 [0.674, 0.798] |
| $\rho$ $F_\pi$, Padé `[1/1]` $\{1.0, 1.5, 2.0, 2.5\}$ | $10^{-3}$ | **0.147** | 0.059 | 0.943 | 0.096 | **0.971** | 0.913 | 0.896 | 0.938 | 0.879 [0.863, 0.910] |
| $\rho$ $F_\pi$, Padé `[1/1]` $\{1.0, 1.5, 2.0, 2.5\}$ | $10^{-5}$ | **0.147** | 0.059 | 0.747 | 0.094 | **0.809** | 0.760 | 0.782 | 0.785 | 0.735 [0.715, 0.835] |
| $\rho$ $F_\pi$, Padé `[1/1]` $\{1.0, 1.5, 2.0, 2.5\}$ | $10^{-7}$ | **0.147** | 0.059 | 0.621 | 0.061 | **0.625** | 0.561 | 0.368 | 0.624 | 0.598 [0.540, 0.793] |
| $\rho$ $\mathcal{M}_1$, Padé `[0/1]` $\{1.0, 1.5, 2.0, 2.5\}$ | $10^{-3}$ | **0.137** | 0.728$^*$ | 0.793 | 0.028 | **0.794** | 0.813 | 0.301 | 0.875 | 0.903 [0.834, 0.966] |
| $\rho$ $\mathcal{M}_1$, Padé `[0/1]` $\{1.0, 1.5, 2.0, 2.5\}$ | $10^{-5}$ | **0.137** | 0.728$^*$ | 0.585 | 0.043 | **0.592** | 0.634 | 0.200 | 0.820 | 0.864 [0.807, 1.071] |
| $\rho$ $\mathcal{M}_1$, Padé `[0/1]` $\{1.0, 1.5, 2.0, 2.5\}$ | $10^{-7}$ | **0.137** | 0.728$^*$ | 0.377 | 0.098 | **0.387** | 0.493 | 0.155 | 0.556 | 0.600 [0.424, 0.812] |

$^\dagger$Raising $N=24\to 32$ at $\lambda=0$ (`dps=140/180`) reduces $\Delta_{\rm basis}$ on $\{0.5, 0.75, 1.0, 1.5\}$ from $30.3\%\to 9.9\%$ ($F_\pi$) and $41.1\%\to 32.5\%$ ($\mathcal{M}_1$). $^*$For $\mathcal{M}_1$ on $\{1.0, 1.5, 2.0, 2.5\}$, $\mathrm{Re}\,\mathcal{M}_1$ uses $K_{\rm Im}$ scaled by $\epsilon^2$, where the $e^{-0.5\tau_0 E}$-weighted $\alpha=-0.5$ norm leaves a $3.7\%$–$16.1\%$ UV-tail error at $\epsilon=1.5$–$2.5$ even at $\lambda=0$.

**What Table 10 and the pure-noise leverage test (`E4`) establish cleanly:**
1. **Why linear extrapolation on $\{0.5, 0.75, 1.0\}$ fails in BOTH channels:** On the $\rho$ peak, $48.7\%$–$50.4\%$ is pure linear-extrapolation bias, while HLT adds $16.9\%$–$41.4\%$ oracle ($19.5\%$–$47.9\%$ SA-WLS) driven mainly by noise-forced regularization bias. In $I=2$, noiseless linear bias is negligible ($0.25\%$), yet the unresolved $\epsilon=0.5 m_\pi$ point carries $12.0\%$–$40.1\%$ oracle HLT regularization bias, which linear extrapolation amplifies to $21.1\%$–$55.9\%$ oracle ($26.7\%$–$77.3\%$ SA-WLS median; $45.7\%$ at $\eta_0=10^{-5}$).
2. **Resolved-window contrast between $I=2$ and $\rho$:** Moving $I=2$ to the HLT-resolved window $\{1.0, 1.5, 2.0\}$ eliminates the $\epsilon=0.5$ bias and yields **$5.6\%$ oracle ($8.8\%$ SA-WLS median)** at $\eta_0=10^{-5}$ and **$4.2\%$ ($4.8\%$)** at $\eta_0=10^{-7}$ (consistent with fixed $\epsilon=1.0$–$1.5 m_\pi$ in Table 9). On the $\rho$ peak, removing extrapolation bias via Padé `[1/1]`/`[0/1]` on $\{0.5, 0.75, 1.0, 1.5\}$ ($\Delta_{\rm extrap}=2.1\%$/$5.4\%$) still leaves $67.6\%$–$89.4\%$ oracle HLT-only error across $\eta_0=10^{-7}$–$10^{-3}$ (and even on $\{1.0, 1.5, 2.0, 2.5\}$, where $\Delta_{\rm basis}=5.9\%$ for $F_\pi$, oracle HLT-only error is $62.5\%$–$97.1\%$ across $\eta_0=10^{-7}$–$10^{-3}$ and $42.7\%$ at $\eta_0=10^{-8}$). Single-draw `C3`/`D2` noisy Padé runs ($65\%$–$119\%$ / $56\%$–$96\%$) sit inside these 400-draw distributions.
3. **Analytic and unbiased pure-noise leverage bound (`E4`):** For a Breit–Wigner inverse $1/\mathcal{M}_1(\epsilon) = (\epsilon + g)/(iA)$ ($g=\Gamma_\rho/2$) fitted at two endpoints $[\epsilon_1, \epsilon_2]$, relative endpoint errors multiply the extrapolated $\epsilon=0$ error by
   $$\kappa_1 = \frac{\epsilon_2(\epsilon_1 + g)}{g(\epsilon_2 - \epsilon_1)}, \qquad \kappa_{\rm rms} = \frac{\sqrt{\epsilon_2^2(\epsilon_1+g)^2 + \epsilon_1^2(\epsilon_2+g)^2}}{g(\epsilon_2-\epsilon_1)},$$
   giving $(\kappa_1, \kappa_{\rm rms}) = (3.95, 4.92)$ on $[0.5, 1.5]$, $(7.10, 9.36)$ on $[1.0, 2.5]$, and $(11.78, 15.97)$ on $[1.5, 3.0]$ for CLS D200 ($g=0.307$; for physical $\rho$, $g=0.533$: $(2.91, 3.48)$ and $(4.80, 6.12)$). Direct 2000-draw Monte Carlo perturbations of exact smeared $\rho$ values with **zero HLT bias** (`E4`) verify effective leverage $\approx 4.5$ (`[0.5, 1.5]`) and $\approx 8.0$ (`[1.0, 2.5]`) for $\mathcal{M}_1$ `[0/1]` (and $\approx 12.6$ / $\approx 37.6$ for 3-parameter $F_\pi$ `[1/1]`): reaching $\le 10\%$ total error on $\mathcal{M}_1(m_\rho)$ requires $\lesssim 1$–$2\%$ endpoint error on `[0.5, 1.5]` and $\lesssim 1\%$ on `[1.0, 2.5]`. Even when exact smeared $\rho$ values are perturbed **solely** with zero-mean unbiased noise matching the fixed-$\epsilon$ oracle HLT RMSE budget (removing all HLT regularization and finite-$N$ basis bias), weighted Padé yields median total errors of **$140.9\%$ ($\eta_0=10^{-3}$), $146.3\%$ ($10^{-5}$), $67.2\%$ ($10^{-7}$)** for $\mathcal{M}_1$ (`[0.5, 1.5]`; $112.1\%, 63.4\%, 40.8\%$ on `[1.0, 2.5]`) and **$84.1\%, 86.2\%, 83.0\%$** for $F_\pi$ (`[0.5, 1.5]`; $90.0\%, 87.9\%, 71.1\%$ on `[1.0, 2.5]`). Likewise, the `Pure-stat only` column of Table 10 (adding only the zero-mean oracle statistical fluctuations $\delta X_{\rm stat}$ to exact smeared values) already reaches $21.7\%$–$40.2\%$ ($F_\pi$) and $50.0\%$–$52.9\%$ ($\mathcal{M}_1$) on `[0.5, 1.5]` (and $78.2\%$–$89.6\%$ for $F_\pi$, $20.0\%$–$30.1\%$ for $\mathcal{M}_1$ on `[1.0, 2.5]`) at $\eta_0=10^{-5}$–$10^{-3}$. Thus the noise-isolated tests independently support the conclusion that linear HLT/EA alone at $\eta_0=10^{-3}$–$10^{-5}$ cannot extract the CLS D200 $\rho(770)$ peak amplitude to $\le 10\%$ total error.

### 4.4 Robustness Checks: Eigenspace Analysis, Basis/Grid/Weight Sensitivity, and Physical $\rho(770)$ (Pole-Only Baseline, `F1`, `F2`, `F3`)

To verify that the noise-isolated precision barrier and matched $\rho$ vs $I=2$ conclusions are not artifacts of Backus–Gilbert ridge regularization, the 16-point $\lambda$ grid, the $N=24$ basis, $\alpha=-0.5$, or the heavier-than-physical CLS D200 pion mass, Suite F (`run_robustness_checks.py` $\to$ `data/robustness_checks_results.json`, $m_\pi L=16$, 400 correlated MC draws) tests all three axes directly:

**Table 11 — Robustness of noise-isolated HLT/EA extraction (`F1`, `F2`, `F3`, $m_\pi L=16$, $\tau_0=0.26$, 400 MC draws):**

| Check / variant | $\eta_0$ | Fixed $\epsilon=1.0$ vs $X^{L,\epsilon}$ ($F_\pi$ / $\mathcal{M}_1$ / $I=2$) | Extrap. noiseless bias | Noise-isolated HLT/EA-only med ($F_\pi$ / $\mathcal{M}_1$ / $I=2$) |
|---|---:|---|---|---|
| `F1` Oracle EA (`2605.14652`, $N=24, \alpha=-0.5$) | $10^{-3}$ | 0.285 / 0.349 / 0.174 | Padé 0.021/0.054; $I=2$ lin `{0.5..1.0}` 0.0025, `{1.0..2.0}` 0.0062 | Padé 0.871 / 0.892; $I=2$ `{0.5..1.0}` 0.532, `{1.0..2.0}` 0.281 |
| `F1` Oracle EA (`2605.14652`, $N=24, \alpha=-0.5$) | $10^{-5}$ | 0.149 / 0.189 / 0.063 | same | Padé 0.782 / 0.838; $I=2$ `{0.5..1.0}` 0.335, `{1.0..2.0}` 0.112 |
| `F1` Oracle EA (`2605.14652`, $N=24, \alpha=-0.5$) | $10^{-7}$ | 0.055 / 0.105 / 0.020 | same | Padé 0.671 / 0.739; $I=2$ `{0.5..1.0}` 0.289, `{1.0..2.0}` 0.056 |
| `F2` Baseline HLT ($N=24, \alpha=-0.5$, 16-pt $\lambda$) | $10^{-5}$ / $10^{-7}$ | 0.121/0.189 ($10^{-5}$); 0.046/0.071 ($10^{-7}$) | Padé `[0.5,1.5]` 0.021 / 0.054 | 0.765 / 0.780 ($10^{-5}$); 0.677 / 0.695 ($10^{-7}$) |
| `F2` Fine $\lambda$ grid (61-pt, 0.5-decade spacing) | $10^{-5}$ / $10^{-7}$ | 0.113/0.167 ($10^{-5}$); 0.044/0.071 ($10^{-7}$) | same | 0.760 / 0.783 ($10^{-5}$); 0.666 / 0.695 ($10^{-7}$) |
| `F2` Larger basis $N=32$ ($t_{\max}=8.32$, `dps=110`) | $10^{-5}$ / $10^{-7}$ | 0.121/0.181 ($10^{-5}$); 0.048/0.072 ($10^{-7}$) | same | 0.761 / 0.781 ($10^{-5}$); 0.660 / 0.689 ($10^{-7}$) |
| `F2` Unweighted $\alpha=0.0$ ($N=24$, 16-pt $\lambda$) | $10^{-5}$ / $10^{-7}$ | 0.152/0.192 ($10^{-5}$); 0.060/0.080 ($10^{-7}$) | same | 0.772 / 0.787 ($10^{-5}$); 0.684 / 0.710 ($10^{-7}$) |
| `F2` Constant-relative noise (`const_rel`, $N=24$) | $10^{-5}$ / $10^{-7}$ | 0.043/0.070 ($10^{-5}$); 0.016/0.031 ($10^{-7}$) | same | 0.639 / 0.683 ($10^{-5}$); 0.547 / 0.582 ($10^{-7}$) |
| `F2` Finer stride ($\tau_0=0.13, N=32, t_{\max}=4.16$) | $10^{-5}$ / $10^{-7}$ | 0.127/0.183 ($10^{-5}$); 0.059/0.103 ($10^{-7}$) | same | 0.790 / 0.820 ($10^{-5}$); 0.711 / 0.747 ($10^{-7}$) |
| `F3` Physical $\rho(770)$ ($E_0=5.525, \Gamma/2=0.533$) | $10^{-3}$ | 0.481 / 0.675 ($\epsilon=1.5$: 0.310 / 0.442) | `[0.5,1.5]` 0.011/0.020; `[1.0,2.5]` 0.036/0.051 | `[0.5,1.5]` 0.937/0.963; `[1.0,2.5]` 0.878/0.918 |
| `F3` Physical $\rho(770)$ ($E_0=5.525, \Gamma/2=0.533$) | $10^{-5}$ | 0.280 / 0.491 ($\epsilon=1.5$: 0.121 / 0.245) | same | `[0.5,1.5]` 0.797/0.894; `[1.0,2.5]` 0.775/0.822 |
| `F3` Physical $\rho(770)$ ($E_0=5.525, \Gamma/2=0.533$) | $10^{-7}$ | 0.175 / 0.311 ($\epsilon=1.5$: 0.070 / 0.130) | same | `[0.5,1.5]` 0.742/0.837; `[1.0,2.5]` 0.664/0.666 |

Key takeaways from Suite F:
1. **Eigenspace Analysis (`F1`):** Oracle truncated-eigenspace reconstruction (`2605.14652`) reproduces the Backus–Gilbert HLT results closely across all three channels, both at fixed $\epsilon$ and after extrapolation ($78.2\%$/$83.8\%$ Padé error on $\rho$ at $\eta_0=10^{-5}$, and $33.5\%$ on $I=2$ `{0.5, 0.75, 1.0}` vs $10.7\%$ total / $5.2\%$ fixed-$\epsilon=1.0$ vs $X^{\infty,0}$).
2. **Noise-limited vs basis-, grid-, stride-, or noise-model-limited (`F2`):** Refining the $\lambda$ scan from 16 to 61 points changes oracle Padé errors by $\le 1.1$ percentage points. Crucially, although raising $N=24\to 32$ reduces the zero-noise $\lambda=0$ basis error on $F_\pi$ Padé `[1/1]` by $3.1\times$ ($30.3\%\to 9.9\%$), at finite Parisi–Lepage noise ($\eta_0=10^{-5}$ and $10^{-7}$) it changes the oracle Padé error by $< 2$ percentage points ($76.5\%\to 76.1\%$ and $67.7\%\to 66.0\%$), directly confirming that the barrier at $\eta_0=10^{-5}$–$10^{-7}$ is dominated by correlator noise rather than finite-$N=24$ truncation. Switching $\alpha=-0.5\to 0.0$ or halving the stride to $\tau_0=0.13, N=32$ slightly worsens errors; even removing the Parisi–Lepage exponential S/N decay entirely (`const_rel`) still leaves $63.9\%$/$68.3\%$ ($\eta_0=10^{-5}$) and $54.7\%$/$58.2\%$ ($10^{-7}$) oracle Padé error.
3. **Physical $\rho(770)$ calibration (`F3`):** At the physical pion mass ($m_\rho/m_\pi = 5.540$, $\Gamma_\rho/2 = 0.533\,m_\pi$), noiseless Padé bias falls to $1.1\%$ ($F_\pi$) and $2.0\%$ ($\mathcal{M}_1$) on `[0.5, 1.5]` ($3.6\%$ and $5.1\%$ on `[1.0, 2.5]`), yet the higher $E_{\rm cm}$ reduces $\epsilon/E_{\rm cm}$ at fixed $\epsilon$ and makes the noise-isolated barrier slightly tighter than on CLS D200: oracle HLT-only Padé medians remain $77.5\%$–$96.3\%$ at $\eta_0=10^{-5}$–$10^{-3}$ ($66.4\%$–$83.7\%$ at $10^{-7}$), and 2000-draw zero-bias endpoint noise matching the physical-$\rho$ fixed-$\epsilon$ oracle RMSE still yields $72.4\%$–$146.3\%$ median error at $\eta_0=10^{-3}$–$10^{-5}$ ($76.3\%$–$149.9\%$ on `[0.5, 1.5]`, $80.5\%$–$81.3\%$ on `[1.0, 2.5]` at $10^{-7}$).

### 4.5 Noisy HLT/EA Study, Mechanism Separation, and Constrained-Fit Checks for the Full Yang–Feldman Correlator (`G4`, `G5`, `G6`)

Because `[0/1]` Padé fails for $\mathcal{M}_1^{\rm YF}$ and the full Yang–Feldman correlator $C_{22}^{\rm YF}(\tau)$ alters the Euclidean spectral weights, Suite G (`run_yf_full_study.py` $\to$ `data/yf_full_study_results.json`) repeats the full 400-draw correlated Parisi–Lepage MC, exact `mpmath` $\lambda=0$ basis separation ($N=24$ and $N=32$), 2000-draw unbiased endpoint-noise leverage MC, oracle EA, $m_\pi L=24$ volume check, physical-mass $\rho(770)$ check, matched-absolute-noise separation, and constrained-fit diagnostics (`kin3b`, $K_{\rm Re}$-only, elastic unitarity) directly on `yf_full=True` using the verified low-bias `[2/1]` Padé for $\mathcal{M}_1^{\rm YF}$ (and `[1/1]` for $F_\pi^{\rm YF}$).

Retaining the $-1/E_n^L$ term **strictly tightens** the $\rho$-peak $\le 10\%$ precision barrier, and `G6c` separates the exact mechanisms cleanly:
1. **Fixed-$\epsilon$ HLT error: $10.3\times$ $\tau_1$-anchor effect vs intrinsic matched-noise error (`G4`, `G6c`):** At $\epsilon=1.0 m_\pi$ ($L=16$), $F_\pi^{\rm YF}$ oracle RMS / blinded SA median errors vs smeared $X^{L,\epsilon,\rm YF}$ remain close to pole-only ($29.9\%/34.2\%$ at $\eta_0=10^{-3}$, $13.3\%/14.3\%$ at $10^{-5}$, $5.6\%/5.8\%$ at $10^{-7}$). At nominal Parisi–Lepage $\eta_0$ anchored to $|C(\tau_1)|$, $\mathcal{M}_1^{\rm YF}$ jumps to **$59.9\%/72.3\%$** ($10^{-3}$), **$30.5\%/33.8\%$** ($10^{-5}$), and **$14.6\%/17.5\%$** ($10^{-7}$) — versus pole-only $38.7\%/42.1\%$, $19.2\%/23.3\%$, and $7.1\%/14.6\%$. Component decomposition (`G6c`) reveals the exact cause: in the pole-only correlator, the Cauchy sum rule enforces $C_{22}^{\rm pole}(0) = \sum_n w_{22,n} - d_0 = -1.2\times 10^{-11} \approx 0$, whereas retaining $-1/E_n^L$ gives a non-zero $w=0$ sum-rule residue $C_{22}^{\rm YF}(0) = -6.571$, making $|C_{22}^{\rm YF}(\tau_1)|/|C_{22}^{\rm pole}(\tau_1)| = \mathbf{10.27}$ at $\tau_1=0.26$. Consequently, nominal $\eta_0$ injects $10.3\times$ larger absolute noise into $C_{22}^{\rm YF}$, driving its $\epsilon=1.0$ error mainly through $K_{\rm Re}$ ($\mathrm{Im}\,\mathcal{M}_1^{\rm YF}$: $59.0\%, 30.6\%, 14.3\%$) while $K_{\rm Im}$ contributes $7.9\%, 2.1\%, 2.1\%$. Removing this $\tau_1$-anchor difference by applying the **exact same pole-only covariance matrix** $\mathrm{Cov}_{22}^{\rm pole}$ to $C_{22}^{\rm YF}$ (`G6c`, matched absolute noise) brings fixed-$\epsilon=1.0$ oracle error to **$43.5\%, 20.7\%, 8.3\%$** (only $1.08$–$1.17\times$ above pole-only, with $K_{\rm Im}$ at $2.1\%$ vs $0.2\%$), yet extrapolated `[2/1]` oracle HLT-only errors still reach **$83.8\%$ ($10^{-3}$), $78.9\%$ ($10^{-5}$), and $70.7\%$ ($10^{-7}$)**.
2. **$\sim 9\times$ higher unbiased intercept leverage for `[2/1]` Padé (`G5`) vs $5.2\times$ lower leverage for `kin3b` (`G6a`, `G6c`):** Removing both $O(\epsilon/E_{\rm cm})$ and $O(\epsilon^2)$ off-shell distortions without assuming the Yang–Feldman kinematic factor requires 4-parameter `[2/1]` Padé instead of 2-parameter `[0/1]`. In 2000-draw zero-bias endpoint-noise tests (`G5`, verified against nonlinear LS on 300 draws to within $\le 1.4$ pp), small-noise effective leverage ($\sigma_{\rm rel}=0.001$) climbs from $\kappa_{\rm eff}\approx 4.5$ (pole-only `[0/1]`) to **$\kappa_{\rm eff} = 40.2$** on 5-pt `[0.5, 1.5]` (median total error $4.4\%$ at $\sigma_{\rm rel}=0.1\%$, $20.4\%$ at $0.5\%$, $35.3\%$ at $1\%$), **$55.0$** on 4-pt `[0.5, 1.5]`, and **$95.4$** on 5-pt `[1.0, 3.0]`. Even with zero HLT bias, reaching $\le 10\%$ total error via `[2/1]` requires $\lesssim 0.25\%$ endpoint precision on `[0.5, 1.5]`, and unbiased noise matching the fixed-$\epsilon$ oracle HLT RMSE yields median total errors of **$64.3\%$ ($10^{-3}$), $63.3\%$ ($10^{-5}$), and $64.9\%$ ($10^{-7}$)** on 5-pt `[0.5, 1.5]` ($78.4\%, 77.2\%, 75.6\%$ on `[1.0, 3.0]`; $F_\pi^{\rm YF}$ `[1/1]`: $81.2\%, 84.1\%, 82.9\%$). Using the model-specific 3-parameter Cauchy-structured fit `kin3b` (`G6a`) cuts small-noise unbiased leverage $5.2\times$ to **$\kappa_{\rm eff}=7.7$** on 5-pt `[0.5, 1.5]` ($14.3$ on `[1.0, 2.5]`), yet under noisy HLT (`G6c`), regularization bias still drives `kin3b` oracle HLT-only errors to **$95.8\%, 87.0\%, 82.8\%$** at nominal $\eta_0$ and **$93.7\%, 84.6\%, 80.7\%$** at matched pole-only absolute noise.
3. **$K_{\rm Re}$-only and elastic-unitarity-constrained checks (`G6d`):** Even on the pole-only correlator, isolating the faster-converging $K_{\rm Re}$ component alone ($\mathrm{Im}\,\mathcal{M}_1$ `[0/1]` on 5-pt `[0.5, 1.5]`, noiseless bias only **$0.79\%$**) still gives oracle HLT-only medians of **$90.0\%$ ($10^{-3}$), $79.7\%$ ($10^{-5}$), and $70.8\%$ ($10^{-7}$)**, and enforcing exact elastic unitarity at $\epsilon=0$ (2 real parameters) gives **$90.4\%, 70.2\%, 57.2\%$** total median error — confirming that the $\rho$-peak $\le 10\%$ barrier at $\eta_0=10^{-3}$–$10^{-5}$ is fundamentally governed by HLT regularization bias on the smeared resonance peak itself.

**Table 12 — Full Yang–Feldman (`yf_full=True`) 4-layer error separation and robustness checks ($m_\pi L=16$, $N=24, \tau_0=0.26, \alpha=-0.5$, 400 correlated MC draws, `G4`–`G6`):**

| Observable, extrapolator & check | $\eta_0$ | $\Delta_{\rm extrap}$ (noiseless) | $\Delta_{\rm basis}$ ($\lambda=0, N=24$) | Oracle $\Delta_{\rm reg}$ | Oracle $\Delta_{\rm HLT\text{-}only}$ (med) | Oracle $\Delta_{\rm tot}$ (med) | Pure-stat only (med) | Blinded SA-WLS $\Delta_{\rm tot}$ med [IQR] |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| $\mathcal{M}_1^{\rm YF}$, `[2/1]` 5-pt $\{0.5..1.5\}$ | $10^{-3}$ | **0.017** | 0.606$^*$ | 0.963 | **0.965** | 0.980 | 0.466 | 0.977 [0.890, 1.064] |
| $\mathcal{M}_1^{\rm YF}$, `[2/1]` 5-pt $\{0.5..1.5\}$ | $10^{-5}$ | **0.017** | 0.606$^*$ | 0.890 | **0.874** | 0.888 | 0.498 | 0.927 [0.812, 1.058] |
| $\mathcal{M}_1^{\rm YF}$, `[2/1]` 5-pt $\{0.5..1.5\}$ | $10^{-7}$ | **0.017** | 0.606$^*$ | 0.747 | **0.749** | 0.762 | 0.397 | 0.745 [0.692, 0.849] |
| $\mathcal{M}_1^{\rm YF}$, `[2/1]` 5-pt $\{1.0..3.0\}$ | $10^{-5}$ / $10^{-7}$ | **0.034** | 0.431 | 0.843 / 0.773 | **0.842 / 0.773** | 0.821 / 0.752 | 0.581 / 0.314 | 0.834 / 0.769 |
| $\mathcal{M}_1^{\rm YF}$, `[1/1]` 4-pt $\{0.5..1.5\}$ | $10^{-5}$ / $10^{-7}$ | **0.204** | 0.386 | 0.700 / 0.641 | **0.704 / 0.634** | 0.903 / 0.834 | 0.254 / 0.165 | 0.943 / 0.863 |
| $F_\pi^{\rm YF}$, `[1/1]` 4-pt $\{0.5..1.5\}$ | $10^{-3}$ | **0.019** | 0.310$^*$ | 0.876 | **0.870** | 0.854 | 0.449 | 0.931 [0.900, 0.948] |
| $F_\pi^{\rm YF}$, `[1/1]` 4-pt $\{0.5..1.5\}$ | $10^{-5}$ | **0.019** | 0.310$^*$ | 0.777 | **0.782** | 0.765 | 0.280 | 0.822 [0.805, 0.837] |
| $F_\pi^{\rm YF}$, `[1/1]` 4-pt $\{0.5..1.5\}$ | $10^{-7}$ | **0.019** | 0.310$^*$ | 0.697 | **0.698** | 0.682 | 0.184 | 0.721 [0.696, 0.794] |
| `G5` $N=32$ HLT: $\mathcal{M}_1^{\rm YF}$ `[2/1]` / $F_\pi^{\rm YF}$ `[1/1]` | $10^{-5}$ / $10^{-7}$ | 0.017 / 0.019 | 0.459 / 0.102 | — | **0.882/0.768** ($10^{-5}$); **0.752/0.683** ($10^{-7}$) | 0.896 / 0.765 ($\mathcal{M}_1$) | — | — |
| `G5` Oracle EA: $\mathcal{M}_1^{\rm YF}$ `[2/1]` / $F_\pi^{\rm YF}$ `[1/1]` | $10^{-3}$ / $10^{-5}$ / $10^{-7}$ | 0.017 / 0.019 | — | — | **0.929/0.911**, **0.849/0.884**, **0.810/0.697** | — | — | — |
| `G5` $m_\pi L=24$: $\mathcal{M}_1^{\rm YF}$ `[2/1]` / $F_\pi^{\rm YF}$ `[1/1]` | $10^{-5}$ | **0.005 / 0.025** | — | 0.913 / 0.784 | **0.888 / 0.777** | 0.888 / 0.752 | 0.509 / 0.287 | 0.944 / 0.813 |
| `G5` Phys $\rho(770)$: $\mathcal{M}_1^{\rm YF}$ `[2/1]` / $F_\pi^{\rm YF}$ `[1/1]` | $10^{-3}$ / $10^{-5}$ / $10^{-7}$ | **0.012 / 0.003** | — | — | **0.942/0.981**, **0.939/0.815**, **0.969/0.747** | 0.944/0.979, 0.941/0.814, 0.971/0.745 | — | 0.964/0.902, 0.911/0.854, 1.084/0.756 |
| `G6c` Matched-abs-noise $\mathcal{M}_1^{\rm YF}$: `[2/1]` / `kin3b` | $10^{-3}$ / $10^{-5}$ / $10^{-7}$ | **0.017 / 0.021** | — | — | **0.838/0.937**, **0.789/0.846**, **0.707/0.807** | 0.851/0.947, 0.802/0.857, 0.721/0.819 | — | — |
| `G6d` Pole-only $K_{\rm Re}$-only `Im[0/1]` / `unitary_BW` | $10^{-3}$ / $10^{-5}$ / $10^{-7}$ | **0.008 / 0.299** | — | — | **0.900**, **0.797**, **0.708** (`Im[0/1]`) | 0.893/0.904, 0.789/0.702, 0.700/0.572 | — | — |

$^*$Raising $N=24\to 32$ at $\lambda=0$ (`dps=140`) reduces $\Delta_{\rm basis}$ from $60.6\%\to 45.9\%$ ($\mathcal{M}_1^{\rm YF}$ `[2/1]`) and $31.0\%\to 10.2\%$ ($F_\pi^{\rm YF}$ `[1/1]`), yet leaves finite-noise oracle HLT-only errors virtually unchanged ($87.4\%\to 88.2\%$ and $78.2\%\to 76.8\%$ at $\eta_0=10^{-5}$), confirming noise dominance across both correlator definitions.

---

## 5. Reproduction Command

All scripts run sequentially on **1 CPU core** (`~39 min` total, `< 0.5 GB RAM`) and regenerate all seven JSON datasets in `data/`:

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
python3 run_all.py
```

### File Inventory
- `pipi_fv_model.py`: Exact relativistic finite-volume $I=1$ $P$-wave (pole-only and full Yang–Feldman closed-form + discrete weights) and $I=2$ $S$-wave HEFT models + built-in unitarity/Watson/Lüscher/Cauchy self-tests.
- `hlt_solver.py`: Arbitrary-precision `mpmath` HLT Backus–Gilbert and Lupo–Tantalo EA solver for $K_{\rm Re}, K_{\rm Im}, K_{\rm Gauss}$ + quadrature self-test.
- `run_double_limit.py` $\to$ `data/double_limit_results.json` (321 KB, ~187 s): Suite A.
- `run_hlt_study.py` $\to$ `data/hlt_study_results.json` (172 KB, ~491 s): Suite B.
- `run_pade_extension.py` $\to$ `data/pade_extension_results.json` (39 KB, ~191 s): Suite C.
- `run_wide_eps_pade.py` $\to$ `data/wide_eps_pade_results.json` (18 KB, ~112 s): Suite D.
- `run_comparison_and_separation.py` $\to$ `data/comparison_and_separation_results.json` (390 KB, ~450 s): Suite E (matched $\rho$ vs $I=2$ phase diagram, 400-draw MC comparisons, 4-layer bias/noise separation, and unbiased Padé leverage MC for pole-only correlators).
- `run_robustness_checks.py` $\to$ `data/robustness_checks_results.json` (98 KB, ~447 s): Suite F (full oracle EA across $\rho$ and $I=2$, 61-point $\lambda$-grid / $N=32$ / $\alpha=0.0$ / `const_rel` / fine-stride $\tau_0=0.13$ sensitivity, and physical-mass $\rho(770)$ noise-isolated Padé test).
- `run_yf_full_study.py` $\to$ `data/yf_full_study_results.json` (608 KB, ~515 s): Suite G (exact `yf_full=True` Cauchy check, pole-only vs full Yang–Feldman noiseless Padé tables across `[0/1]`, `[1/1]`, `[2/1]`, Section 3.5 operator-independence extrapolation table, full Yang–Feldman 400-draw noisy HLT/EA separation, 2000-draw leverage MC, $N=32$, $L=24$, physical-$\rho$ checks, plus `G6` 3-parameter Cauchy `kin3b`, relativistic LSZ negative-energy pole, matched-absolute-noise separation, and $K_{\rm Re}$-only / elastic-unitarity checks).
- `run_all.py`: Master reproduction driver.

## 6. What Remains Open

1. Application to real 4D lattice-QCD Monte Carlo 3-point and 4-point endcap correlators (e.g., Zenodo `1341269` / RBC–UKQCD `48I` as begun in `2603.04094`), including full gauge-field resampling, $4\pi$ inelastic thresholds, $t/u$-channel left-hand cuts, lattice-spacing continuum extrapolation, and finite-$T$ boundary effects.
2. Quantifying the disconnected-subtraction variance penalty in 4-point $2\to 2$ correlators (`C22_raw/C22_conn ~ 1.5e4` at $m_\pi L = 24$ in our model) and testing non-linear/positivity-constrained spectral methods (causal bootstrap `2605.20509`, Nevanlinna–Pick `2510.12136`, Mellin transforms `2407.04141`) or unitarity-cut/GEVP hybrid reconstructions (`1903.11735` Eq. 28) on the same Bulava–Hansen benchmark.
3. Extending Padé/analytic-continuation $\epsilon\to 0^+$ extrapolations to overlapping resonances, near-threshold virtual/bound states, and coupled channels ($I=1$ $\pi\pi$–$K\bar{K}$ or $I=0$ $f_0(500)$).
