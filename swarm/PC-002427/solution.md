# PC-002427: Asymptotic Wall-Normal Scaling of High-Order Streamwise Velocity Moments in Turbulent Wall Flows

**Verdict:** `partial`

This study does **not** prove the $Re_\tau \to \infty$ asymptotic form of $M_q(Y) = \langle (u'/u_\tau)^{2q}\rangle^{1/q}$ for all integer $q \ge 1$ (no finite-$Re_\tau$ dataset can prove that limit; cf. Nagib, Monkewitz & Sreenivasan 2023). It establishes three concrete, rigorously checked results that directly discriminate the competing claims in the 2024–2026 literature across pipe, channel, and zero-pressure-gradient turbulent boundary layer (ZPG TBL) flows:

1. **Mathematical and DNS audit** of the Kármán–Howarth $1/4$-power derivation in Chen & Sreenivasan (2026, `arXiv:2611.20578v1`) and the linear-$q$-norm Gaussian (LQNG) moment formula in Chen & Sreenivasan (2025, `arXiv:2406.18711v2` / *PNAS* 122, e2502265122), documenting exact algebraic errors and quantitative discrepancies against $Re_\tau = 10{,}049\text{--}12{,}055$ DNS and $Re_\theta = 6{,}500$ TBL PDFs.
2. **Leading-order discriminability and trap theory**: the closed-form leading-order continuum Cramér–Rao lower bound $\sigma(\hat{\gamma}) = \sqrt{720}\,\sigma/(\sqrt{N}\,c_1 W^2)$ (verified by exact nonlinear Fisher matrix and 300-trial Monte Carlo) and the exact log+linear trap $\gamma_{\mathrm{eff}}(Y) = CY/(A+CY)$ showing how a logarithmic overlap plus linear outer defect mimics $\gamma \approx 0.24\text{--}0.25$ on $0.3 \le Y \le 0.7$.
3. **Cross-geometry, high-$Re_\tau$, high-order statistical discrimination** on seven public primary datasets spanning all three geometries, $q = 1$ up to $Re_\tau = 98{,}190$ (pipe), $19{,}680$ (TBL), and $10{,}049$ (channel), $q = 1, 2, 3$ at $Re_\tau = 10{,}049$ (channel DNS, with exact binomial conversion and Monte Carlo rounding-error audit), and $q = 1\text{--}5$ at $Re_\theta = 6{,}500$ ($Re_\tau \approx 1{,}989$, ZPG TBL DNS PDFs), including **planted-truth synthetic controls**, spatial-resolution ($l^+$) audits, and honest reporting of both within-profile shape preference and pooled cross-$Re_\tau$ discrepancies.

---

## 1. Datasets Used and Quality/Resolution Audits

All datasets are public, downloaded cleanly without authentication, and bundled locally in `data/` (~7.1 MB total):

| Dataset | Geometry | Type | $Re_\tau$ | Moments | Source / Notes |
|---|---|---|---|---|---|
| Pirozzoli (2024) pipe DNS (`stat_new`, `tke_2024`) | Pipe | DNS | 495.6, 1132.2 (+FY, L, LL), 1972.0, 3027.3, 6007.9, 12054.6 | $q=1$, $\langle v^2\rangle, \langle w^2\rangle, \langle -uv\rangle$, TKE budgets | `newton.dma.uniroma1.it/pipe/` (CC BY 4.0); JFM 989, A5 |
| Princeton Superpipe NSTAP (Hultmark et al. 2013) | Pipe | Exp | 1985–98190 (Cases 1–9) | $q=1$ | `smits.princeton.edu/superpipe-turbulence-data/` |
| Bernardini, Pirozzoli & Orlandi (2014) channel DNS | Channel | DNS | 183, 550, 999, 2021, 4107.4 | $q=1$, $\langle v^2\rangle, \langle w^2\rangle, \langle -uv\rangle$ | `newton.dma.uniroma1.it/channel/` (CC BY 4.0) |
| Lozano-Durán & Jiménez (2014) channel DNS | Channel | DNS | 180, 550, 934, 2000, 4179 | $q=1$ | `torroja.dmt.upm.es/channels/data/statistics/` |
| Hoyas, Oberlack et al. (2022) channel DNS | Channel | DNS | 10049.3 | **$q=1,2,3$** + $\langle v^2\rangle,\langle w^2\rangle,\langle -uv\rangle$ | TUdatalib (`10.48328/tudatalib-658`, `-670`); `H_U1_Moments.txt` (1051 pts) |
| Samie et al. (2018) Melbourne NSTAP TBL | ZPG TBL | Exp | 6123, 10100, 14680, 19680 | $q=1$ | Figshare `10.26188/5e91a3734dd9a` |
| Sillero, Jiménez & Moser (2013) ZPG TBL DNS + PDFs | ZPG TBL | DNS | $Re_\theta=4000,5000,6500$ ($Re_\tau \approx 1307,1572,1989$) | **$q=1\text{--}5$** (300-bin float64 PDFs) | `torroja.dmt.upm.es/turbdata/blayers/high_re/` |

**Key data-quality audits** (all in `code/explore_and_audit.py` and `code/deep_followup.py`):
- **Hoyas `H_U1_Moments.txt` vs `P10k.txt`:** `H_U1_Moments.txt` uses $u_\tau = 0.034637$, whereas `P10k.txt` uses $u_\tau = 0.034629$; their ratio $0.999769$ matches the measured $U^+$ ratio $0.999766$ across $Y \in [0.01, 0.70]$, explaining the $1.02\times 10^{-3}$ median relative offset between $c_2 = \langle U^{+2}\rangle - \langle U^+\rangle^2$ and `P10k` $u'^2$.
- **Hoyas $q=1,2,3$ binomial rounding error:** Raw moments $\langle U^{+k}\rangle$ ($k=1\text{--}6$) are printed to 9 significant digits (half-ULP $\le 5\times 10^{-9}$ relative). Exact 400-draw uniform Monte Carlo rounding propagation gives RMS relative error on $M_3 = c_6^{1/3}$ of $0.04\%$ at $Y=0.02$, $0.27\%$ at $Y=0.10$, $0.78\%$ at $Y=0.20$, $1.49\%$ at $Y=0.30$, **$3.16\%$ at $Y=0.40$**, **$5.25\%$ at $Y=0.50$**, and **$14.21\%$ at $Y=0.70$** (`results/hoyas10k_moments_mc.csv`). Accordingly, all $q=3$ fits mask $Y$ where relative MC error exceeds $2\%$ ($Y \gtrsim 0.33$). On the retained window $y^+ \ge 400, Y \le 0.30$, $\mathrm{RMS}(\sigma_{M_3,\mathrm{MC}}) = 0.0636$, comparable to the $M_6/M_7/M_8$ fit RMSEs ($0.033\text{--}0.041$).
- **Torroja TBL PDF tails:** For `pdf_u_6500.h5`, integral normalization is $1.000000$, bin edges span $z = [-8.03, +8.04]$ with zero density in the outer 5 bins, outer-5-bin contribution to $M_q$ is $0.00\%$ for all $q = 1\text{--}5$, and $M_1$ agrees with `Re_theta.6500.prof` $u'^2$ to $\le 1\%$.
- **Experimental spatial resolution ($l^+$):** Melbourne TBL NSTAP is fully resolved ($l^+ = 2.41\text{--}3.42$). Superpipe Cases 1–4 have $l^+ = 1.84\text{--}9.72$, Case 5 has $18.8$, Case 6 has $35.0$, **Case 7 ($60\,\mu\mathrm{m}$, $Re_\tau = 68{,}160$) has $l^+ = 63.2$**, **Case 8 ($30\,\mu\mathrm{m}$, $Re_\tau = 68{,}370$) has $l^+ = 31.7$**, and Case 9 ($30\,\mu\mathrm{m}$, $Re_\tau = 98{,}190$) has $l^+ = 45.5$. Direct Case 7 vs Case 8 comparison ($y^+ \ge 200, Y \le 0.70$) gives $\sigma_{\exp} = 0.0425$ ($0.87\%$ relative) and mean bias $-0.0525$ (Case 7 systematically lower due to spatial attenuation, e.g., $4.24$ vs $4.34$ at $Y=0.10$ and $3.29$ vs $3.41$ at $Y=0.20$). Pooled pipe fits therefore exclude Case 7.
- **DNS grid/box/code sensitivity (`results/dns_sensitivity.csv`):** Pirozzoli `Retau1140` vs `FY` (2× radial grid), `L` ($30R$), `LL` ($45R$) gives overlap RMSE $0.042\text{--}0.059$ ($|u_{\max}^2\text{ diff}| \le 0.081$). Torroja `Re4200` ($Re_\tau = 4179$, spectral) vs Pirozzoli `chann4000` ($Re_\tau = 4107$, 2nd-order FD) gives overlap RMSE $= 0.277$ ($\Delta u_{\max}^2 = +0.252$).

---

## 2. Exact Audit of `arXiv:2611.20578` (Chen & Sreenivasan 2026) and `arXiv:2406.18711` (2025)

### 2.1 Four technical flaws in the Kármán–Howarth derivation (`arXiv:2611.20578v1`)

1. **Peak-only Reynolds shear stress used throughout the overlap layer (Eq. 3.7):**
   From Eq. (3.2)–(3.3) with $dU^+/dy^+ = 1/(\kappa y^+)$, the leading-order log-law overlap deviation is
   $$\Delta\tau_R(Y, Re_\tau) \equiv 1 - \langle -uv\rangle^+ = \frac{1}{\kappa Y Re_\tau} + Y.$$
   Eq. (3.7) sets $\langle -uv\rangle_S^+ = -\kappa^{-1/2} Re_\tau^{-1/2}$, which is the global minimum attained **only** at the peak $y_p^+ = (Re_\tau/\kappa)^{1/2}$. At fixed small $Y$, $\Delta\tau_R / \Delta\tau_{R,\mathrm{CS}} = \sqrt{\kappa}\,Y Re_\tau^{1/2} + (\kappa Y^2 Re_\tau)^{-1/2} \to \infty$ as $Re_\tau \to \infty$. Direct DNS check ($\kappa = 0.39$, `results/audit_reynolds_stress.csv`, Fig. 2 left):

   | Dataset | $Y$ | $y^+$ | DNS $1-\langle -uv\rangle^+$ | MMB $(\kappa y^+)^{-1}+Y$ | CS Eq. (3.7) | DNS / CS | DNS / MMB |
   |---|---:|---:|---:|---:|---:|---:|---:|
   | `PiroPipe_12000` | 0.020 | 238.7 | 0.0310 | 0.0305 | 0.0146 | **2.1×** | 1.015 |
   | `PiroPipe_12000` | 0.100 | 1201.0 | 0.1014 | 0.1018 | 0.0146 | **7.0×** | 0.997 |
   | `PiroPipe_12000` | 0.300 | 3616.9 | 0.2976 | 0.3008 | 0.0146 | **20.4×** | 0.989 |
   | `PiroPipe_12000` | 0.500 | 6032.2 | 0.4964 | 0.5008 | 0.0146 | **34.0×** | 0.991 |
   | `HoyasChan_10k` | 0.020 | 200.2 | 0.0315 | 0.0327 | 0.0160 | **2.0×** | 0.962 |
   | `HoyasChan_10k` | 0.100 | 1004.4 | 0.1005 | 0.1025 | 0.0160 | **6.3×** | 0.981 |
   | `HoyasChan_10k` | 0.300 | 3012.9 | 0.2994 | 0.3007 | 0.0160 | **18.7×** | 0.996 |
   | `HoyasChan_10k` | 0.500 | 5025.7 | 0.4992 | 0.5006 | 0.0160 | **31.3×** | 0.997 |

2. **Replacing the peak-only gauge destroys the $1/4$ exponent (Eq. 4.19):**
   Solving Eq. (4.19) symbolically (SymPy) for general forcing exponent $g$ in $3A' - B' = g,\; 2A' - 2B' = g$ yields $A' = g/4,\; B' = -g/4$, so $u_S^2/u_\tau^2 \sim Re_\tau^{g/2}$ and $\ell_S/y \sim Re_\tau^{-g/4}$:
   - CS peak-only $g = -1/2$: $A' = -1/8 \implies u_S^2 \sim Re_\tau^{-1/4}$.
   - Actual overlap outer term $-Y$ ($g = +1$): $A' = +1/4 \implies u_S^2 \sim Re_\tau^{+1/2}$ (divergent).
   - Actual overlap viscous term $-(\kappa y^+)^{-1}$ ($g = -1$): $A' = -1/4 \implies u_S^2 \sim Re_\tau^{-1/2}$ (not $-1/4$).

3. **Singular-perturbation and notation inconsistencies (Eqs. 4.9, 4.16–4.17, 5.4):**
   In the overlap layer $y^+ \gg 1$, the viscous terms carry an explicit $1/y^+$ factor; balancing them against $O(1)$ production at the energy-containing scale $\ell_S = y Re_\tau^{1/8}$ requires absorbing $1/y^+$ into $\tilde{h}_1(r_S, y^+) = h_1(r_S, y^+)/y^+$, whose $y^+$-invariance would force $h_1 \propto y^+$, contradicting $H_1(y^+) = -4 c_2 y^{+1/4}$ in Eq. (5.4) (and similarly $\tilde{h}_0 = h_0/y^+$ contradicts constant $H_0 = 4 c_1$). Additionally, Eq. (4.16) writes $u_L$ in the pressure term while Eq. (4.17) writes $Re_\tau^{3A'-B'}$ (using $u_S^3$).

4. **Unjustified component collapse (Eq. 5.3) and missing $q \ge 2$:**
   At $r \to \infty$, $\langle |\delta\mathbf{u}|^2\rangle = 2(\langle u^2\rangle + \langle v^2\rangle + \langle w^2\rangle)$. Eq. (5.3) replaces this by $4\langle u^2\rangle$, i.e., sets $R_{\mathrm{comp}} \equiv (\langle u^2\rangle+\langle v^2\rangle+\langle w^2\rangle)/(2\langle u^2\rangle) = 1$. DNS (`results/audit_component_ratio.csv`) gives $R_{\mathrm{comp}} = 0.805\text{--}0.868$ across $0.02 \le Y \le 0.20$ in both `PiroPipe_12000` and `HoyasChan_10k` (13%–20% low, because $\langle v^2\rangle/\langle u^2\rangle = 0.21\text{--}0.31$ and $\langle w^2\rangle/\langle u^2\rangle = 0.39\text{--}0.42$, not $0$ and $1$). Separately, $\langle v^2\rangle^+$ shows $\gamma_{\mathrm{free}} = 1.14\text{--}1.81$ (not $1/4$ or $0$). No derivation is given for $q \ge 2$. (For completeness, `PiroPipe` TKE budgets confirm local $\theta = \varepsilon^+/P^+ \in [0.89, 1.05]$ at $Y = 0.10, 0.30$, `results/audit_tke_theta.csv`.)

### 2.2 Audit of the LQNG moment-order formula (`arXiv:2406.18711v2` Eq. 4.3)

- **Algebra error (missing-$\ln$ / operator mismatch on LHS):** With $\mathcal{E}(x) = e^x$, $\mathcal{Q}(\phi) = \langle\phi^q\rangle^{1/q}$, and $\kappa \sim \mathcal{N}(\mu, 2\sigma)$, Eq. (4.3) evaluates $\mathcal{E}^{-1}\circ\mathcal{Q}\circ\mathcal{E}(\kappa) = \ln\langle e^{q\kappa}\rangle^{1/q} = \mu + \sigma q$, which is **$\ln M_q$**, not $M_q$ (a missing-$\ln$/operator mismatch on the LHS rather than a realizability disproof of $\alpha_q = 5.5 + 5q$). A true lognormal $\phi = (u^+)^2 = e^\kappa$ yields exponential growth $M_q = e^{\mu+\sigma q}$, which fails sharply on `TorrojaTBL_6500` (RMSE $0.55\text{--}0.97$, `results/audit_lqng_tbl6500.csv`).
- **Realizability note:** The moment sequence $m_q = (5.5 + 5q)^q$ ($q = 0\text{--}5$) passes the $3\times 3$ Stieltjes Hankel positivity tests ($\det H_3 = 1.035\times 10^7 > 0$, $\det H_3^{(1)} = 9.779\times 10^{10} > 0$), so we do **not** claim non-realizability; its linear growth $M_q \propto q$ corresponds asymptotically to a Gaussian/exponential-in-$u'^2$ tail.
- **Empirical discrepancy on DNS high-order moments at finite $Re_\tau = 1{,}989\text{--}10{,}049$ (Fig. 2 right):** With $\alpha_q = 5.5 + 5q$, CS2025 predicts $M_q/M_1 = (5.5+5q)/10.5 = (1.000, 1.476, 1.952, 2.429, 2.905)$ and kurtosis $K = (15.5/10.5)^2 = \mathbf{2.179}$. Finite-$Re_\tau$ DNS exceeds $K = 2.179$ clearly (noting CS25 states $\alpha_q$ in the $y^*\to 0, Re_\tau\to\infty$ limit):
  - `HoyasChan_10k` ($Y = 0.02\text{--}0.20$): $M_2/M_1 = 1.625\text{--}1.658$, $M_3/M_1 = 2.196\text{--}2.319$, **$K = 2.640\text{--}2.749$**.
  - `TorrojaTBL_6500` ($Y = 0.05\text{--}0.30$): $M_2/M_1 = 1.644\text{--}1.664$, $M_3/M_1 = 2.240\text{--}2.298$, $M_4/M_1 = 2.800\text{--}2.912$, $M_5/M_1 = 3.332\text{--}3.512$, **$K = 2.702\text{--}2.768$** (weakly evolving across $Re_\theta = 4000, 5000, 6500$: $K(0.10) = 2.726, 2.728, 2.703$).
  - A **1-parameter generalized-Gaussian distribution** $P(|u'|) \propto \exp(-|u'/s|^\eta)$ with sub-Gaussian exponent **$\eta \approx 2.28\text{--}2.51$** fits `TorrojaTBL_6500` $M_1\text{--}M_5$ with RMSE $= 0.0014\text{--}0.0334$, beating free linear LQNG (RMSE $0.059\text{--}0.135$) by **$3\times\text{--}43\times$** and Gaussian ($\eta=2$, $K=3$) cleanly; it likewise reproduces `HoyasChan_10k` $q=1\text{--}3$ to $\le 0.004$ at $Y = 0.02\text{--}0.10$ ($\eta = 2.42\text{--}2.51$).
  - Note also that the *slope ratios* $A_q/A_1$ (`Hoyas10k` `M6`: $1.000, 1.526, 1.931$; `TorrojaTBL_6500`: $1.000, 1.592, 2.092, 2.516, 2.888$) are strongly sub-Gaussian (far below Gaussian $1.000, 1.732, 2.466, 3.201, 3.936$) and closer to linear-$q$ growth, even though `BD_alpha` for `Hoyas10k` ($10.36, 16.46, 21.64$) exceeds $5.5+5q$ by $+0.96$ ($q=2$) and $+1.14$ ($q=3$).

---

## 3. Closed-Form Leading-Order Discriminability Bound and the Log+Linear Trap

Parameterize the unified Box–Cox family
$$M_q(Y; \gamma) = a - b\,\frac{Y^\gamma - 1}{\gamma},$$
which continuously connects log ($\gamma = 0$: $a - b\ln Y$), Pirozzoli (2024) ($\gamma = 0.18$), bounded dissipation ($\gamma = 0.25$), and linear defect ($\gamma = 1$). Let $t = \ln(Y/Y_0) \in [-W/2, W/2]$ with log-width $W = \ln(Y_{\max}/Y_{\min})$.

1. **Closed-form leading-order continuum Cramér–Rao bound:** Expanding $M = c_0 - c_1 t - \frac{1}{2} c_1 \gamma t^2 + O(\gamma^2)$ and inverting the continuum Gram matrix of $\{1, -t, -t^2/2\}$ on $[-W/2, W/2]$ (SymPy) gives $\mathrm{diag}(G^{-1}) = (9/4,\; 12/W^2,\; \mathbf{720/W^4})$, hence for $N$ equispaced-in-$\ln Y$ points with white noise $\sigma$:
   $$\sigma(\hat{\gamma}) = \frac{\sqrt{720}\,\sigma}{\sqrt{N}\,c_1\,W^2} = \frac{12\sqrt{5}\,\sigma}{\sqrt{N}\,c_1\,W^2} \approx \frac{26.833\,\sigma}{\sqrt{N}\,c_1\,W^2}.$$
   Verified against exact finite-difference nonlinear Fisher matrix and 300-trial Monte Carlo (`results/discriminability_mc_check.csv`, $N=100, \sigma/c_1 = 0.016$): for $W = (1.0, 2.0, 3.0)$, asymptotic $(0.0429, 0.0107, 0.0048)$, exact Fisher $(0.0421, 0.0105, 0.0047)$, MC std $(0.0436, 0.0104, 0.0045)$.
   With $N_{\mathrm{eff}} = 20$ and $\sigma/c_1 = 0.02$ (optimistic relative to DNS $n_{\mathrm{eff}} = 8.4$, $\mathrm{ac}_1 = 0.997$, assuming zero systematic bias), $3\sigma$ separation on $[400/Re_\tau, 0.30]$ requires $W \ge 1.20$ ($Re_\tau \ge 4{,}430$) for $0$ vs $0.25$, $W \ge 1.41$ ($Re_\tau \ge 5{,}480$) for $0$ vs $0.18$, and **$W \ge 2.27$ ($0.98$ decades, $Re_\tau \ge 12{,}900$)** for $0.18$ vs $0.25$ (`results/discriminability_retau_min.csv`).

2. **Offset-free local effective exponent and the Log+Linear trap:**
   $$\gamma_{\mathrm{eff},q}(Y) \equiv \frac{d^2 M_q / d(\ln Y)^2}{dM_q / d\ln Y} = 1 + Y\,\frac{M_q''(Y)}{M_q'(Y)}.$$
   For any pure power law (incl. $\gamma = 0$), $\gamma_{\mathrm{eff}}(Y) \equiv \gamma$ identically. For a **log + linear outer defect** $M(Y) = B - A\ln Y - CY$,
   $$\gamma_{\mathrm{eff}}(Y) = \frac{CY}{A + CY}.$$
   For $C/A = 0.67$, $\gamma_{\mathrm{eff}}(0.3, 0.5, 0.7) = (0.167, 0.251, 0.319)$; fitting a pure power law on $[0.3, 0.7]$ yields **$\hat{\gamma} = 0.240$ (RMSE $= 0.00047$)**, mimicking $1/4$ almost exactly, while on $[0.05, 0.30]$ it falls to $\hat{\gamma} = 0.080$ and vanishes as $Y \to 0$ (`results/log_lin_trap.csv`).

---

## 4. Cross-Geometry Empirical Discrimination

### 4.1 Local effective exponent $\gamma_{\mathrm{eff}}(Y)$ and indicator functions (Fig. 1)

Computed via local cubic regression in $t = \ln Y$ (Gaussian kernel bandwidth $h = 0.22$ DNS, $0.35$ exp; converged across $h \in [0.12, 0.45]$ and degree-4 smoothing splines $s_{\mathrm{rel}} \in [10^{-7}, 10^{-4}]$ in `results/bandwidth_convergence.csv`, e.g., `HoyasChan_10k_q1` at $Y=0.20$: $0.278, 0.255, 0.244, 0.247, 0.260$):

- **Pipe DNS (`PiroPipe_12000`, $Re_\tau = 12{,}055$):** Drops from the buffer shoulder ($1.53$ at $Y=0.03$, $0.74$ at $0.05$, $0.35$ at $0.10$) to a local minimum **$0.15$ at $Y=0.20$**, rises to $0.48$ at $Y=0.40$, then turns negative ($-0.02$ at $0.60$, $-0.51$ at $0.70$). Although $\zeta_{\mathrm{BD}} = 4 Y^{3/4} d\langle u^2\rangle^+/dY$ stays within $-10.4 \pm 0.8$ over $0.10 \le Y \le 0.70$, $\gamma_{\mathrm{eff}}$ swings by $>0.9$ across that same range (showing `ζ_BD` is insensitive as a flatness test).
- **Channel DNS (`HoyasChan_10k`, $Re_\tau = 10{,}049$, $q=1,2,3$):** Same non-monotonic pattern: $q=1$ falls $1.02\,(0.05) \to 0.49\,(0.10) \to 0.25\,(0.20) \to 0.21\,(0.30) \to 0.45\,(0.60) \to 0.31\,(0.70)$. Moments $q=2$ ($0.92 \to 0.45 \to 0.24 \to 0.19 \to 0.71$) and clean $q=3$ ($0.82 \to 0.44 \to 0.23$ at $Y=0.20$) track $q=1$ closely inside $0.05 \le Y \le 0.30$.
- **Pipe Exp (`Superpipe_C9`, $Re_\tau = 98{,}190$):** Reaches $Y = 0.0044$ at $y^+ = 400$. Across $Y = 0.05\text{--}0.14$ ($y^+ = 5{,}100\text{--}13{,}700$), **$\gamma_{\mathrm{eff}} = 0.034\text{--}0.156$** and **$-\zeta_{\log} = 1.308\text{--}1.340$** (nearly flat right above Townsend–Perry $1.26$, while $\zeta_{\mathrm{BD}}$ drifts from $-11.23$ to $-8.62$!), before rising to $0.26$ at $Y=0.27$ and dropping below $0$ past $Y=0.50$.
- **ZPG TBL (`MelbTBL_20k`, $Re_\tau = 19{,}680$; `TorrojaTBL_6500`, $q=1\text{--}5$):** Clearly distinct from pipe/channel for $Y \ge 0.25$: $\gamma_{\mathrm{eff}}$ hits $0.093$ at $Y=0.108$ ($-\zeta_{\log} = 1.27\text{--}1.39$ over $Y=0.07\text{--}0.20$), then surges to **$0.88\text{--}1.12$** across $Y = 0.30\text{--}0.55$ (and $0.9\text{--}1.3$ in `TorrojaTBL_6500` $q=1\text{--}3$, rising to $1.6\text{--}2.4$ for $q=5$) due to free-stream outer intermittency.

### 4.2 Uncorrected 2-param fits vs. matched 3- and 4-param inner/outer-controlled fits (Fig. 3)

On uncorrected 2-parameter fits (`results/model_comparison_all_windows.csv`), `M1_BD025` beats `M0_log` across every DNS profile and `MelbTBL_20k` on `inner_400_0.30` and `outer_0.30_0.70` (reproducing Chen & Sreenivasan 2025 and Nagib et al. 2024). **However**, on `Superpipe C6–C9` ($Re_\tau = 38\text{k}\text{--}98\text{k}$), even uncorrected 2-param `M2_P018` ($\gamma = 0.18$) beats `M1_BD025` ($0.0713$ vs $0.0895$ at `C9`), and free-exponent $\hat{\gamma}$ in `inner_400_0.30` yields $0.17\,[0.10,0.24]$ (`C6`), $0.13\,[0.08,0.18]$ (`C7`), $0.13\,[0.06,0.20]$ (`C8`), $0.18\,[0.12,0.24]$ (`C9`) — all excluding both $0$ and $0.25$ at the $n_{\mathrm{eff}}$-adjusted $95\%$ level.

Critically, **adding a matched inner-viscous correction $-D/y^+$** (3 parameters each, $y^+ \ge 400, Y \le 0.30$, `results/fair_matched_models.csv` and `results/profile_gamma_ci_controlled.csv`) **reverses the within-profile ranking across all three geometries** *(best 3-parameter model bolded in table below; `M8` is 4-parameter)*:

| Dataset ($y^+\ge 400, Y\le 0.30$) | $n$ | `M6` ($\ln Y - D/y^+$) | `M9` ($Y^{0.18}-D/y^+$) | `M7` ($Y^{0.25}-D/y^+$) | $\hat{\gamma}_{+\mathrm{inv}y^+}$ [95% $n_{\mathrm{eff}}$ CI] | $\Delta\chi^2(0,\,0.18,\,0.25)$ | `M8` ($\ln Y - CY - D/y^+$) |
|---|---:|---:|---:|---:|---|---|---:|
| `PiroPipe_12000` | 326 | **0.0062** | 0.0068 | 0.0105 | **0.08 [0.03, 0.14]** | (7.7, 10.1, 30.1) | 0.0042 |
| `Hoyas10k_q1` | 329 | **0.0047** | 0.0051 | 0.0083 | **0.09 [0.05, 0.12]** | (17.0, 20.6, 62.3) | 0.0022 |
| `Hoyas10k_q2` | 329 | 0.0073 | **0.0069** | 0.0119 | **0.09 [0.07, 0.12]** | (43.2, 37.6, 122.0) | 0.0025 |
| `Hoyas10k_q3_clean` | 329 | 0.0408 | **0.0331** | 0.0370 | 0.159 (at MC floor 0.064) | — | 0.0330 |
| `Superpipe_C7_68k` | 23 | **0.0424** | 0.0614 | 0.0738 | **$-0.01$ [$-0.10$, 0.08]** | (0.1, 15.2, 28.1) | 0.0423 |
| `Superpipe_C8_68k` | 23 | **0.0452** | — | — | **$-0.05$ [$-0.19$, 0.09]** | (0.4, 9.5, 16.2) | — |
| `Superpipe_C9_98k` | 25 | **0.0496** | 0.0685 | 0.0844 | **$0.02$ [$-0.06$, 0.10]** | (0.3, 13.2, 27.2) | 0.0488 |
| `MelbTBL_20k` | 14 | **0.0223** | 0.0264 | 0.0308 | **$0.04$ [$-0.09$, 0.17]** | (0.3, 4.4, 9.7) | 0.0221 |

*(Note: for smooth deterministic DNS curves, $\mathrm{ac}_1 = 0.997$ reflects systematic misspecification, not i.i.d. noise, so $\Delta\chi^2$ with Bartlett $n_{\mathrm{eff}} \approx 8.4\text{--}19$ is a structural goodness-of-fit diagnostic, not a literal Gaussian $p$-value. For Superpipe and Melbourne NSTAP, $\mathrm{ac}_1 \in [-0.04, 0.34]$ and RMSE $\approx 0.042\text{--}0.050$ matches the Case 7/8 repeat noise floor $0.0425$. Note also `Superpipe_C7_68k` has $l^+ = 63.2$ and is excluded from pooled pipe fits for its $-0.0525$ spatial-attenuation bias vs. `C8` [$l^+ = 31.7$].)*

Three additional independent checks confirm this within-profile result:
- **Shifted-origin 3-param models** $a - b[(Y + y_0^+/Re_\tau)^\gamma - 1]/\gamma$ (`results/shifted_origin_comparison.csv`): $\gamma = 0$ (shifted log, $y_0^+ \approx 393\text{--}1039$) beats $\gamma = 0.25$ on **11 of 12** high-$Re_\tau$ cases (e.g., `Superpipe_C9`: $0.0546$ vs $0.0895$, `PiroPipe_12000`: $0.0069$ vs $0.0125$, `Hoyas10k_q1`: $0.0086$ vs $0.0120$, `Hoyas10k_q2`: $0.0108$ vs $0.0166$, `MelbTBL_20k`: $0.0228$ vs $0.0308$).
- **Wide window & 4-parameter (`+lin+invyp`) sensitivity** (`M_free_lin_invyp`, `results/profile_gamma_ci_controlled.csv`): on `y^+ >= 400, Y <= 0.30`, `PiroPipe_12000` shifts to $\hat{\gamma} = +0.50\,[0.17, 0.84]$ ($\Delta\chi^2(0, 0.18, 0.25) = (8.76, 3.58, 2.18)$), while `Superpipe_C8_68k` ($n=23$) collapses to $-0.69\,[-0.80, -0.46]$ ($\Delta\chi^2_0 = 33.92$, $\Delta\chi^2_{0.25} = 62.82$, reflecting severe $\gamma$/$-CY$ collinearity on short experimental windows). On wide windows ($y^+ \ge 200\text{--}400, Y \le 0.50\text{--}0.70$), `PiroPipe_12000_wide` shifts from $+0.25\,[0.21, 0.28]$ (`+invyp`) to $-0.13\,[-0.26, 0.00]$ (`+lin+invyp`); `Superpipe_C9_wide` gives $-0.10\,[-0.24, 0.04]$; `MelbTBL_20k_wide` shifts from $+0.13\,[0.07, 0.19]$ ($\Delta\chi^2_0 = 14.33$) to $-0.08\,[-0.35, 0.19]$; whereas `Hoyas10k_q1_wide` gives $+0.16\,[0.06, 0.27]$ ($\Delta\chi^2_0 = 8.38$, $0.18$: $0.10$, $0.25$: $2.43$) and `q2_wide` gives $+0.13\,[0.01, 0.26]$ — showing notable channel-vs-pipe/TBL sensitivity and collinearity once outer/linear terms enter.
- **High-$y^+$ pure overlap with no inner term** (`Superpipe C6–C9`, $y^+ \ge 3000, Y \le 0.20$, `results/superpipe_overlap_plateau.csv`): `M0_log` beats `M1_BD025` on C6 ($0.0163$ vs $0.0188$), C7 ($0.0283$ vs $0.0377$), C8 ($0.0340$ vs $0.0348$), and C9 ($0.0332$ vs $0.0540$), with $A_{\log} = 1.24\text{--}1.40$ and $\gamma_{\mathrm{free}} = 0.004\text{--}0.118$. (Two minor sub-window nuances present in the CSVs: on `Superpipe C8` at `3k_0.20`, `M2_P018` [$0.0317$] slightly edges `M0_log` [$0.0340$]; and on `Hoyas10k_q1_hiyp` [$y^+ \ge 1000, Y \le 0.30$], `M7_BD_invyp` [$0.00081$] beats `M6_log_invyp` [$0.00249$, $\hat{\gamma}_{+\mathrm{inv}y^+}=+0.279$], though `M8_log_lin_invyp` [$0.00073$] beats both.)
- **Spanwise $\langle w^2\rangle^+$ (`results/spanwise_wallnormal_fits.csv`):** On `inner_400_0.30`, `PiroPipe_12000` gives $\gamma_{\mathrm{free}} = 0.118$ (`M6`: $0.0024$ vs `M1_BD`: $0.0106$); `Hoyas10k` gives $\gamma_{\mathrm{free}} = 0.195$ (`M2_P018`: $0.0013$ vs `M1_BD`: $0.0037$, `M0_log`: $0.0132$).

### 4.3 Planted-truth synthetic controls (why `A_M6` drops from $2.60$ to $1.37$!)

Fitting `M6_log_invyp` and `M_free_invyp` across $Re_\tau = 2\text{k}\text{--}98\text{k}$ (`y+ >= 400, Y <= 0.30`) reveals a crucial diagnostic (`results/planted_truth_test.csv`):

| Planted truth / Actual data | $A_{\mathrm{M6}}(2\text{k}, 12\text{k}, 98\text{k})$ | $\hat{\gamma}_{+\mathrm{inv}y^+}(12\text{k}, 98\text{k})$ |
|---|---|---|
| `pure_BD025` ($10.3 - 9.6 Y^{1/4}$) | $(2.12,\; 1.73,\; 1.32)$ | $(0.250,\; 0.250)$ |
| `BD025_plus_invyp` | $(2.12,\; 1.73,\; 1.32)$ | $(0.250,\; 0.250)$ |
| `P018_plus_invyp` | $(2.02,\; 1.74,\; 1.43)$ | $(0.180,\; 0.180)$ |
| `log_plus_invyp` | $(1.35,\; 1.35,\; 1.35)$ | $(0.000,\; 0.000)$ |
| `log_lin_invyp` ($C=0.8, D=450$) | $(1.75,\; 1.54,\; 1.43)$ | $(0.119,\; 0.050)$ |
| **Actual data (`PiroPipe` / `Superpipe C9`)** | **$(2.60,\; 1.89,\; 1.37)$** | **$(0.084,\; 0.022)$** |

Across all 17 profiles, $\hat{\gamma}_{+\mathrm{inv}y^+}$ decays monotonically with $Re_\tau$: `PiroPipe` $+0.67\,(2\text{k}) \to +0.50\,(3\text{k}) \to +0.30\,(6\text{k}) \to +0.084\,(12\text{k})$; `Hoyas10k` $+0.086$; `MelbTBL` $+0.049\,(14\text{k}) \to +0.037\,(20\text{k})$; `Superpipe` $-0.075\,(10\text{k}), +0.007\,(20\text{k}), -0.007\,(38\text{k}), -0.012\,(68\text{k}), -0.047\,(68\text{k}), +0.022\,(98\text{k})$. Neither `BD025` nor `P018` (with or without $-D/y^+$) can produce this drift, nor can pure `log + invyp` explain $A_{\mathrm{M6}}$ decreasing from $2.60$ to $1.37$. A `log + lin + invyp` structure qualitatively reproduces **both** trends. (Note also that $D_{\mathrm{M6}}$ is *smaller* in Superpipe C7 [$l^+=63$: $D=349$] than in resolved C8 [$l^+=32$: $363$] or DNS [$572\text{--}621$], showing spatial filtering did not generate the $-D/y^+$ inner term.)

### 4.4 Crucial counter-evidence / unresolved pooled cross-$Re_\tau$ behavior

To be strictly transparent, **three observations keep the full asymptotic question open**:
1. **Cross-$Re_\tau$ offset & amplitude drift:** At matched $Y = 0.05\text{--}0.30$, `Superpipe C9` ($98\text{k}$) lies $0.48\text{--}0.65$ below `PiroPipe_12000` ($12\text{k}$), and even at matched $Re_\tau \approx 10.5\text{k}\text{--}12\text{k}$, `Superpipe C4` ($l^+ = 9.7$) lies $0.19\text{--}0.27$ below `PiroPipe_12000`. In naive pooled multi-$Re_\tau$ fits requiring strictly $Re_\tau$-independent $(a, b, D)$, `D` flips unphysically negative ($-175$ to $-197$ in Superpipe, $-175$ in unshifted Pipe) and `BD025` ties or slightly edges `log+lin+invyp` (`results/single_facility_pooled_fits.csv`). Even with a facility intercept shift $\Delta_{\mathrm{SP}} \approx -0.44$, `P018+lin+invyp` ($0.1250$), `BD025+lin+invyp` ($0.1256$), `BD025` ($0.1264$), and `log+lin+invyp` ($0.1273$) tie within $0.002$ (20× below $\sigma_{\exp} = 0.043$).
2. **Cross-$Re_\tau$ out-of-sample (OOS) prediction (`results/oos_fair_matched.csv`):** On `ChanDNS 1k–4k → 10k`, `M6_log_invyp` wins decisively ($0.0798$ vs `M1_BD025` $0.1823$ on `inner_400_0.30`; `M7_BD_invyp` wins on `wide_200_0.70`). On `Superpipe C5–C8 → C9` (`y^+ ≥ 2000, Y ≤ 0.16`), `M0_log` wins ($0.0761$ vs `M2_P018` $0.0962$, `M1_BD025` $0.1072$). On `PiroPipe 2k–6k → 12k` and `MelbTBL 6k–14k → 20k`, `M1_BD025` wins ($0.0810$ vs `M4_log_lin` $0.0901$ and `M0_log` $0.1338$ in Pipe; $0.0404$ vs `M0_log` $0.1338$ in TBL), reflecting the finite-$Re_\tau$ growth of $\langle u^2\rangle^+$ at fixed small $Y$ between $Re_\tau = 2\text{k}$ and $12\text{k}$.
3. **Inner-peak scaling (`results/inner_peaks.csv`):** Across `PiroPipe` ($496\text{--}12{,}055$), $Re_\tau^{-0.18}$ (RMSE $0.0325$) beats $Re_\tau^{-0.25}$ ($0.0453$) and $\ln Re_\tau$ ($0.0608$). Across `ChanDNS` ($183\text{--}10{,}049$), $\ln Re_\tau$ ($0.1134$) beats $Re_\tau^{-0.18}$ ($0.1905$) and $Re_\tau^{-0.25}$ ($0.2199$). Across `Melb+Torroja TBL` ($1307\text{--}19{,}680$), $\ln Re_\tau$ ($0.0459$) slightly beats $Re_\tau^{-0.18}$ ($0.0519$) and $Re_\tau^{-0.25}$ ($0.0574$).
4. **High-order ZPG TBL `q=3..5` caveat:** On `TorrojaTBL_6500` ($Re_\tau \approx 1989$), `inner_400_0.30` is only $Y \in [0.20, 0.30]$, where negative skewness ($-0.18$) and outer intermittency drive $\hat{\gamma} \to -0.28\text{ to }-0.80$; this is a finite-$Re_\tau$ outer-edge effect, not evidence of an asymptotic log law for $q=3\text{--}5$.

---

## 5. Geometry-by-Geometry Summary & What Remains Open

- **Pipe ($q=1$, DNS to $12\text{k}$, Superpipe to $98\text{k}$):** Within-profile evidence (especially `C6–C9` over 1.8 decades with matched $-D/y^+$ or at $y^+ \ge 3000$) favors **$\gamma \approx 0$ (logarithmic overlap, $A_1 \approx 1.24\text{--}1.40$)** plus inner crossover $-D/y^+$ ($D \approx 400\text{--}570$) and outer linear wake $-CY$, **over** $Y^{1/4}$; however, naive pooled $Re_\tau$-independent fitting is confounded by the $-0.44$ Superpipe–DNS offset and finite-$Re_\tau$ amplitude growth.
- **Channel ($q=1,2,3$ to $10\text{k}$):** On `inner_400_0.30` with matched $-D/y^+$, $q=1,2$ favor $\gamma \approx 0.09\,[0.05, 0.12]$ (rejecting $0.25$ structurally, while bracketing `log` within weak outer-wake bias); on `wide_200_0.70` with $-CY-D/y^+$, channel yields $\hat{\gamma} = 0.13\text{--}0.16$ (overlapping $0.01\text{--}0.27$). Thus channel $q=1,2$ strongly disfavors *uncorrected* $Y^{1/4}$ and favors $\gamma \in [0, 0.18]$, without yet separating $0$ from $0.18$ or $0.25$ on wide windows.
- **ZPG TBL ($q=1$ to $20\text{k}$, $q=1\text{--}5$ at $Re_\tau \approx 1989$):** Distinct outer behavior for $Y \ge 0.25$ ($\gamma_{\mathrm{eff}} \approx 0.9\text{--}1.1$ from free-stream intermittency); inside $Y \le 0.30$ with $-D/y^+$, `MelbTBL_20k` gives $\hat{\gamma} = 0.04\,[-0.09, 0.17]$, favoring log/near-log over $Y^{1/4}$.
- **Still open:** High-$Re_\tau$ ($Re_\tau \gtrsim 10^5$) fully resolved DNS/experiments resolving the $-0.44$ Superpipe–DNS offset, providing $q \ge 2$ moments in pipe & TBL and $q \ge 4$ in channel with double precision, and an exact Navier–Stokes derivation of the overlap scaling for all $q$ and all three geometries (separating the finite-$Re_\tau$ inner amplitude $g(Re_\tau)$ from the $Y \to 0$ exponent $\gamma_q$).

---

## 6. Reproducibility & Figures

Run `bash submission/PC-002427/reproduce.sh` (single CPU core, ~75 s total, reads only local `data/`). Outputs all CSV/JSON tables in `results/` and figures in `figures/`:
- `figures/fig1_gamma_eff_and_indicator.png`: $\gamma_{\mathrm{eff}}(Y)$ + log+lin trap and $-\zeta_{\log}(Y)$ across all 3 geometries.
- `figures/fig2_audits_cs26_cs25.png`: Audits of `arXiv:2611.20578` Eq. (3.7) and `arXiv:2406.18711` LQNG vs DNS $q=1\text{--}5$.
- `figures/fig3_superpipe_and_matched_residuals.png`: Superpipe C9 ($Re_\tau = 98{,}190$) fits and matched 3-param (`M6` vs `M7`) residuals across pipe/channel.

## 7. References (distinguishing opened vs metadata-only)

- **Opened (full PDF read):** Chen & Sreenivasan (2025), *PNAS* 122(17), e2502265122 (`arXiv:2406.18711v2`); Chen & Sreenivasan (2026), `arXiv:2611.20578v1`; Nagib, Vinuesa & Hoyas (2024), *Phys. Fluids* 36, 075145 (`arXiv:2405.14675v1`); Monkewitz (2023), `arXiv:2307.00612v3`; Pirozzoli (2024), *J. Fluid Mech.* 989, A5 (`arXiv:2407.14104v1`, partial read + full abstract).
- **Abstract read only:** Nagib, Monkewitz & Sreenivasan (2023), `arXiv:2312.01184`.
- **Metadata / search summary only (not full text):** Pirozzoli & Hwang (2026), *J. Fluid Mech.* 1039, A27 (`10.1017/jfm.2026.11812`); Arosemena, Vinuesa & Solsvik (2026), *Int. J. Heat Fluid Flow* 121, 110313 (`10.1016/j.ijheatfluidflow.2026.110313`); Nagib & Marusic (2025), *J. Fluid Mech.* 1016, A24 (`10.1017/jfm.2025.10434`); Duan, Chen & Sreenivasan (2026), *Phys. Rev. Res.* 8, L032016 (`arXiv:2506.22917`).
- **Foundational background (metadata/search-summary only, not full text opened here):** Meneveau & Marusic (2013), *J. Fluid Mech.* 719, R1 (generalized log law for high-order moments, cited in CS25 Eq. 4.1); Marusic, Monty, Hultmark & Smits (2013), *J. Fluid Mech.* 716, R3 (logarithmic region in wall turbulence); Chen & Sreenivasan (2021), *J. Fluid Mech.* 908, R3 (plus 2022/2023 bounded-dissipation papers cited inside CS25); Diwan & Morrison (2021), *J. Fluid Mech.* 913, R1 (plus 2019 intermediate three-layer scaling cited inside CS25); Hwang, Hutchins & Marusic (2022), *J. Fluid Mech.* 933, A8; Birnir et al. (2021, sub-Gaussian wall-turbulence closure cited in CS25 Eq. 4.1 discussion); Townsend (1976, *The Structure of Turbulent Shear Flow*, 2nd ed.); Perry, Henbest & Chong (1986, *J. Fluid Mech.* 165, 163–199).
- **Dataset citations:** Pirozzoli (2024) JFM 989 A5; Bernardini, Pirozzoli & Orlandi (2014) JFM 742, 171–191; Lozano-Durán & Jiménez (2014) Phys. Fluids 26, 011702; Hoyas, Oberlack et al. (2022) PRF 7, 014602 & PRL 128, 024502; Hultmark et al. (2013) JFM 728, 376–395; Samie et al. (2018) JFM 851, 391–415; Sillero, Jiménez & Moser (2013) Phys. Fluids 25, 105102.
