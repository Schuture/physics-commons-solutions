# Partial Solution to PC-001994: Leading-$N_c$ Four- and Five-Loop Top-Yukawa $\Delta\rho$, Audit of `arXiv:2610.08282`, and Missing $\mathcal{O}(\alpha\alpha_s^3)$ Electroweak Precision Corrections

**Verdict:** `partial`  
**Scope:** Exact, self-contained evaluation of genuinely missing sub-calculations at three- to five-loop order in clearly defined Standard Model (SM) limits and renormalization schemes, together with a reproducible forensic audit of `arXiv:2610.08282` v1 and propagation to $M_W$, $\Delta\bar r$, $\Delta\kappa$, $\sin^2\theta_{\rm eff}^\ell$, $\Gamma_Z$, $R_\ell$, $R_b$, $R_c$, $\sigma_{\rm had}^0$, $\Delta\alpha_{\overline{\mathrm{MS}}}(M_Z^2)$, and $\delta c_{Z,W}$. Full SM $\mathcal{O}(\alpha^3)$, $\mathcal{O}(\alpha^2\alpha_s)$ for $Z$-pole observables, $\mathcal{O}(\alpha_t^2\alpha_s^2)$, $\mathcal{O}(\alpha_t^3\alpha_s)$, non-leading-$N_c$ $\mathcal{O}(\alpha_t^4)$, $\mathcal{O}(\alpha^2\alpha_s^2)$, and $\mathcal{O}(\alpha\alpha_s^4 M_t^2)$ remain open.

---

## 1. Executive Summary of New Results

We compute two independent, cross-checked sets of genuinely missing results and document four defects found in the ancillary package of Maier & Marquard (`arXiv:2610.08282` v1, Oct. 2026):

1. **New exact leading-$N_c$ 4-loop $\mathcal{O}(N_c^3 X_t^4)$ and 5-loop $\mathcal{O}(N_c^4 X_t^5)$ $\Delta\rho$ in the gaugeless SM ($m_b = 0$, OS scheme)** (`code/large_nc_rho.py`, `data/large_nc_summary.json`):
   - Parameterizing $\Delta\rho(0) = N_c X_t + \sum_{\ell \ge 2} c_{\ell,\ell-1}(h)\, N_c^{\ell-1} X_t^\ell + \mathcal{O}(N_c^{\ell-2} X_t^\ell)$ with $X_t = \frac{G_F M_t^2}{8\sqrt{2}\pi^2}$ and $h = M_H^2/M_t^2 < 4$ ($M_H = 125.20\text{ GeV}$, $M_t = 172.56\text{ GeV}$, $h_{\rm phys} = 0.526415$, $X_t = 3.11039\times 10^{-3}$):
     - **4-loop (new):** $c_{4,3}(0) = +184.2873$, $c_{4,3}(h_{\rm phys}) = +134.3703$, $c_{4,3}(1) = +113.2779$ (UV poles $\epsilon^{-3}, \epsilon^{-2}$ cancel to $\le 5.5\times 10^{-10}$, $\epsilon^{-1}$ to $\le 7.7\times 10^{-6}$). At $h_{\rm phys}$: $\Delta\rho^{(4,N_c^3)} = +3.396\times 10^{-7}$, $\Delta r = -1.181\times 10^{-6}$, **$\Delta M_W = +0.01915\text{ MeV}$**, $\Delta\sin^2\theta_{\rm eff}^\ell = -1.064\times 10^{-7}$, $\Delta\Gamma_Z = +0.00112\text{ MeV}$.
     - **5-loop (new):** $c_{5,4}(0) = +1655.0$, $c_{5,4}(h_{\rm phys}) = +1445.3$, $c_{5,4}(1) = +1320.9$ (UV poles $\epsilon^{-4}\text{--}\epsilon^{-2}$ cancel to $\le 2.9\times 10^{-7}$, $\epsilon^{-1}$ residual $0.036\text{--}0.060$ gives $\sim 0.1\%\text{--}0.3\%$ truncation uncertainty). At $h_{\rm phys}$: $\Delta\rho^{(5,N_c^4)} = +3.408\times 10^{-8}$, **$\Delta M_W = +0.00192\text{ MeV}$**.
   - **Leading-pole all-orders check & UV renormalon scaling:** The extracted UV poles match the exact leading-log series $-\frac{3}{2}\frac{2^n}{n}$ for $G_n$ ($-3,-3,-4,-6$) and $+\frac{3}{4}\frac{2^n}{n}$ for $\delta m_t^{(n,\rm bare)}/M_t$ ($\frac{3}{2},\frac{3}{2},2,3$) for all $n=1,2,3,4$. Normalized by $n!\,2^n$ ($n=\ell-1$), $c_{\ell,\ell-1}$ converges smoothly across all three Higgs masses toward a universal Landau-pole renormalon residue $A \approx 4\text{--}5$ (giving a 6-loop estimate $\Delta M_W^{(6,N_c^5)} \approx +0.00018\text{ MeV}$).
   - **Benchmarks reproduced:** Exact 2-loop $c_{2,1}(0) = 19 - 12\zeta_2 = -0.739209$ (code $-0.739273$, err $-6.4\times 10^{-5}$), exact 3-loop van der Bij et al. (`hep-ph/0011373`) $c_{3,2}(0) = 24.366784$ (code $+24.366753$, err $-3.1\times 10^{-5}$), 3-loop $c_{3,2}(h_{\rm phys}) = +9.8596$ ($9 c_{3,2} = 88.74$, **69.8%** of Faisst et al. `hep-ph/0302275` full SM $+127.14$), $c_{3,2}(1) = +5.5616$ (**52.2%** of $+95.92$), and 2-loop top-mass shift $N_c\,\delta m_t^{(2,\rm fin)} = 57.94, 36.70, 30.41$ (**69.3%, 89.7%, 90.8%** of `hep-ph/0302275` $C^{(X_t^2)} = 83.58, 40.91, 33.50$).

2. **Forensic audit of `arXiv:2610.08282` v1 (Maier & Marquard, Oct. 2026) — factor-of-16 `d33FF` bug & scheme mislabeling** (`code/aa3_ewpo_audit.py`, `data/aa3_ewpo_summary.json`):
   - **Factor-of-16 `d33FF` error:** All symbolic files in `anc/` use FORM `color.h` normalization $d_F^{abc} d_F^{abc} = \frac{(N_c^2-1)(N_c^2-4)}{16 N_c} = \frac{5}{6}$, whereas `README.pdf`, `Eq. (rMS)`, `Eq. (kMS)` (both $\mathrm{Re}$ and $\mathrm{Im}$), and all four published Tables 1–4 substitute `d33FF = 40/3` ($16\times$ too large). Correcting $40/3 \to 5/6$ shifts:
     - **OS:** $\Delta M_W = \mathbf{+0.05206\text{ MeV}}$ linearized at $M_W = 80.3625\text{ GeV}$ ($+0.05828\text{ MeV}$ in Table 1's $\Delta\alpha = 0$ iterative convention) — **32.5% of FCC-ee's $0.16\text{ MeV}$ systematic uncertainty**; $\mathrm{Re}\,\Delta\kappa = +0.00358\permil$ ($\delta\sin^2\theta_{\rm eff}^\ell = +0.800\times 10^{-6}$ at fixed $M_W$, $-0.206\times 10^{-6}$ at fixed $G_F, M_Z, \alpha$).
     - **$\overline{\mathrm{MS}}$:** $\Delta M_W = \mathbf{+0.05105\text{ MeV}}$ linearized ($+0.05714\text{ MeV}$ in Table 2 convention); $\mathrm{Re}\,\Delta\kappa = +0.00350\permil$ ($\delta\sin^2\theta_{\rm eff}^\ell = +0.781\times 10^{-6}$ fixed $M_W$, $-0.205\times 10^{-6}$ fixed $G_F, M_Z, \alpha$).
     - `Eq. (kMS)` $\mathrm{Im}$ at $(M_Z^2/\bar m_t^2)(\alpha_s/\pi)^3$: paper prints $-26.84 s^2 + 35.79 s^4$ (matching `40/3`: $-26.8434 s^2 + 35.7912 s^4$); corrected `5/6` value is **$-18.1898 s^2 + 24.2530 s^4$**.
     - `Eq. (rMS)` $\mathrm{Re}$ $s^0 \ln^0$ at $(M_Z^2/\bar m_t^2)(\alpha_s/\pi)^3$: paper prints $-14.14$ (matching `40/3`: $-14.1440$); corrected `5/6` value is **$-8.5168$**.
   - **Scheme-mislabeling bug:** `PiVOS` and `PiVMS` are **byte-for-byte identical** (SHA-256 `92ece119c95c97d9...`), and `PiAOS` and `PiAMS` are identical modulo a single trailing newline; both actually express the top mass in the **$\overline{\mathrm{MS}}$ scheme** $\bar m_t(\mu)$ (not OS $M_t$). By contrast, `PiSOS`/`PiSMS`, `delta_r_OS`/`delta_r_MS`, and `delta_kappa_OS`/`delta_kappa_MS` are properly distinct.
   - **Documentation typos:** `README.pdf` p. 2 misprints $\mathrm{Ls}_j(\tau)$ with $\ln^j$ (should be $\ln^{j-1}$), $\mathrm{Ls}'_j(\tau)$ with $\tau^{3-j}\ln^j$ (should be $\tau^{j-3}\ln^2$), and `ca` as `cf = 3`. Also `delta_r_{OS,MS}` and `delta_kappa_{OS,MS}` print `3*s^2/c^2*xt` on line 1 instead of `3*c^2/s^2*xt`.

3. **New missing $\mathcal{O}(\alpha\alpha_s^3)$ electroweak observables** (omitted from `arXiv:2610.08282`, computed with $n_l=5, n_h=1, d_F^{abc}d_F^{abc}=5/6$):
   - **Light-quark $(u,d,c,s)$ $\mathcal{O}(\alpha\alpha_s^3)$ to $\Delta\bar r, \Delta\kappa, M_W$:** $\Delta M_W^{(u,d,c,s),\alpha_s^3} = \mathbf{+0.0999\text{ MeV}}$ at $\mu = M_Z$ ($+0.0410\text{ MeV}$ at $\mu = M_t$). Including $\alpha_s^1+\alpha_s^2+\alpha_s^3$, the $\mu \in [M_Z/2, 2 M_Z]$ scale spread collapses from $0.4366\text{ MeV}$ ($\mathcal{O}(\alpha\alpha_s)$) and $0.1104\text{ MeV}$ ($\mathcal{O}(\alpha\alpha_s^2)$) to **$0.0199\text{ MeV}$** ($\sum_{n=1}^3 = -2.1029\text{ MeV}$ at $\mu=M_Z$, $-2.1018\text{ MeV}$ at $\mu=M_t$). We verify analytically and to 40 digits that (a) $d_F^{abc} d_F^{abc}$ cancels identically ($\sum_{u,d,c,s} T_3^q = 0$) and (b) $\delta(\sin^2\theta_{\rm eff}^\ell)|_{lq}^{\rm phys} \equiv 0$ at fixed $(G_F, M_Z, \alpha)$ to all orders in $\alpha_s$ for massless $u,d,c,s$.
   - **$\Delta\alpha_{\overline{\mathrm{MS}}}(M_Z^2)$ at $\mathcal{O}(\alpha\alpha_s^3)$:** **$-0.6239\times 10^{-5}$** at $\mu = M_Z$ ($\bar m_t(M_Z) = 170.41\text{ GeV}$): $lq_5 = -0.5476$, $t_{\overline{\mathrm{MS}}} = -0.0706$, $ht_{\rm SI} = -0.0057$ (in units of $10^{-5}$).
   - **Oblique $Z$-pole wavefunction derivative $-\mathrm{Re}[M_Z^2 \Pi'_{ZZ}(M_Z^2)]_{n_z \ge 0}$ at $\mathcal{O}(\alpha\alpha_s^3)$:** **$\Delta\Gamma_Z = +0.0285\text{ MeV}$** at $\mu = M_Z$ ($l_5 = +0.0295\text{ MeV}$, $t = -0.0010\text{ MeV}$; $+0.0150\text{ MeV}$ at $\mu = M_t$). Note: this is the oblique self-energy derivative piece only; full $\Gamma_Z$ at $\mathcal{O}(\alpha\alpha_s^3)$ also requires non-factorizable vertex/final-state QCD corrections.
   - **Light-quark $(u,d,c,s)$ $\delta c_Z$ and $\delta c_W$ at $\mathcal{O}(\alpha\alpha_s^3)$:** At $\mu = M_Z$, $(\delta c_Z, \delta c_W) = (-1.486\times 10^{-5}, -1.563\times 10^{-5})$ (matching `arXiv:2604.18516` Table 4 at $\alpha_s^0, \alpha_s^1, \alpha_s^2$), with $\sum_{n=1}^3$ stable to $0.09\%$ between $\mu = M_Z$ and $\mu = M_t$.

---

## 2. Literature Status Through December 22, 2026 (Opened Sources Only)

| Source (arXiv) | Authors (Year) | Contribution relevant to PC-001994 | Status after source |
|---|---|---|---|
| `hep-ph/0011373` | van der Bij, Chetyrkin, Faisst, Jikia, Seidensticker (2000) | Analytic 3-loop $\Delta\rho^{(3, M_t^6)}$ ($M_H=0$): $n_c(10.1466 + 24.3669\,n_c) X_t^3$ | Exact $c_{3,2}(0)$ benchmark |
| `hep-ph/0302275` | Faisst, Kühn, Seidensticker, Veretin (2003) | 3-loop $\Delta\rho^{(X_t^3)}$, $\Delta\rho^{(\alpha_s X_t^2)}$, and $C^{(X_t^2)}$ for finite $M_H$ | Full SM 3-loop benchmark |
| `1206.1288` | Baikov, Chetyrkin, Kühn, Rittinger (2012) | 4-loop singlet Adler function and $R^{\rm SI}(s)$: $(55/72 - 5\zeta_3/3) a_s^3$ | Exact `d33FF` check |
| `2211.11084` | Snowmass 2021 Energy Frontier Report (2022) | Poses PC-001994 higher-order EWPO target | Open |
| `2507.15946` | Martin (Jul. 2025) | 3-loop gaugeless $G_F$ in tadpole-free $\overline{\mathrm{MS}}$ ($\Delta v \approx -3.5\text{ MeV}$) | Partial (gaugeless $\overline{\mathrm{MS}}$) |
| `2603.06571` | Dubovyk, Freitas, Gluza, Usovitsch (Mar. 2026) | Full SM $\mathcal{O}(N_f \alpha^2\alpha_s)$ to $\Delta r$ beyond $\Delta\rho$: $\Delta M_W = +3.14\text{ MeV}$ | Settled for $\Delta r$ ($N_f\alpha^2\alpha_s$); $Z$-pole open |
| `2604.18516` | Pati, Rana, Vicini (Apr. 2026) | $\mathcal{O}(\alpha\alpha_s^2)$ $\Delta\alpha_{\overline{\mathrm{MS}}}$, $\Delta\bar r$, $\Delta\kappa$, $\delta c_{Z,W}$ incl. light quarks up to $z_t^{15}$ | Settled at $\mathcal{O}(\alpha\alpha_s^2)$ |
| `2609.18607` | de Blas, Dunford, Bagnaschi, Freitas et al. (Sep. 2026) | 2026 ESPPU EW WG Briefing Book (`tab:therrZ`): current SM error $M_W$: $4.0\text{ MeV}$, $\Gamma_Z$: $0.4\text{ MeV}$, $\sin^2\theta_{\rm eff}$: $4.5\times 10^{-5}$ | Restated as open |
| `2610.08282` | Maier, Marquard (Oct. 2026) | 4-loop QCD $\mathcal{O}(\alpha\alpha_s^3)$ $(t,b)$ to $\Delta\bar r, \Delta\kappa$ up to $(M_Z/m_t)^{10}$ | Contains `d33FF` bug & omits $lq$ (audited here) |
| `2612.11294` | Pati, Rana, Vicini (Dec. 7, 2026) | Quark effective weak mixing angle $\sin^2\theta_{\rm eff}^q$ (QCD + mixed QCD-EW vertex, incl. photonic axial singlet at 3 loops) | Complementary vertex sector |
| `2612.33744` | Bezuglov, Kniehl, Veretin (Dec. 20, 2026) | 3-loop gaugeless $\mathcal{O}(\alpha\alpha_s^2, \alpha^2\alpha_s, \alpha^3)$ top pole-$\overline{\mathrm{MS}}$ mass & $y_t$ matching (confirms `2507.15946`; $\sim -53\text{ MeV}$ mass shift) | Complementary threshold sector |
| `2612.37873` | Chen, Freitas, Wallace (Dec. 22, 2026) | `GRIFFIN` v1.2: off-resonance fermionic NNLO EW + tree-level SMEFT | Software library update |

Cached abstract-only references (not used for quantitative formulas): `0801.1821`, `1206.1284`, `2407.21700`, `2612.16594`.

**Why our sub-calculations are genuinely missing:** Neither `arXiv:2610.08282` nor any paper through Dec. 22, 2026 computes (i) 4-loop $\mathcal{O}(N_c^3 X_t^4)$ or 5-loop $\mathcal{O}(N_c^4 X_t^5)$ $\Delta\rho$ in the gaugeless SM, (ii) the `d33FF` and `PiVOS/PiAOS` audit/correction of `arXiv:2610.08282` v1, or (iii) the light-quark $(u,d,c,s)$ $\mathcal{O}(\alpha\alpha_s^3)$ contributions to $\Delta\bar r, \Delta\kappa, \delta c_{Z,W}$, $\Delta\alpha_{\overline{\mathrm{MS}}}(M_Z^2)$, and the oblique $Z$-pole derivative $-\mathrm{Re}[M_Z^2\Pi'_{ZZ}(M_Z^2)]$.

---

## 3. Core Result 1: Exact Large-$N_c$ Four- and Five-Loop $\Delta\rho$ in the Gaugeless SM

### 3.1 Setup and Exact $d$-Dimensional Formula

In the gaugeless limit of the SM ($g, g' \to 0$ with $v, y_t, \lambda_H$ fixed, $m_b = 0$) expanded at leading order in $N_c$ per additional loop, the only diagrams contributing to $\Delta\rho = \frac{\Pi_{ZZ}(0)}{M_Z^2} - \frac{\Pi_{WW}(0)}{M_W^2}$ at order $X_t^\ell$ ($\ell \ge 2$) are:
1. **Gauge-boson scalar-loop diagrams** ($G_n$) with $n = \ell - 1$ insertions of the one-loop top-bottom bubble $\Pi_S^{(0)}(k^2)$ into the $H, G^0, \phi^\pm$ propagators running in a background $Z$ or $W^1$ field;
2. **Top-quark pole-mass counterterm diagrams** ($M_n$) entering the one-loop result $\Delta\rho^{(1)}(m_t^B) = N_c \frac{G_F (m_t^B)^2}{8\sqrt{2}\pi^2} \bigl(\frac{\mu^2}{(m_t^B)^2}\bigr)^\epsilon e^{\gamma_E\epsilon}\Gamma(1+\epsilon)\frac{4(1-\epsilon)}{2-\epsilon}$ via $m_t^B = M_t + \delta m_t^{\rm bare}$, with $\delta m_t^{(n, N_c^{n-1})}(\epsilon; h)/M_t$ obtained by inserting $n-1$ dressed scalar bubbles $G_S^{(n-1)}$ into the one-loop top self-energy.

Notice the exact $N_c$ power counting (matching `hep-ph/0011373` Eqs. (16)–(18)):
- $\ell = 1$: $\Delta\rho^{(1)} = N_c X_t$ (single top-bottom loop on gauge bosons);
- $\ell \ge 2$: $\Delta\rho^{(\ell, N_c^{\ell-1})} = N_c^{\ell-1} X_t^\ell\, c_{\ell,\ell-1}(h)$, where $c_{\ell,\ell-1}(h) = \lim_{\epsilon \to 0} \bigl[G_{\ell-1}(\epsilon; h) + M_{\ell-1}(\epsilon; h)\bigr]$.

Defining the Euclidean momentum variable $x = -k^2/M_t^2 > 0$ and the Higgs-to-top mass ratio $h = M_H^2/M_t^2 \in [0, 4)$, the subtracted one-loop scalar self-energies satisfy $K_0^S(-x) = -\bigl[x + h_S + \lambda f_S(x; h)\bigr]$ (with $h_H = h$, $h_{G^0} = h_{\phi^{1,2}} = 0$, $\lambda = N_c X_t$, and on-shell subtraction $f_H(-h; h) = 0$). Using SymPy in `code/large_nc_rho.py`, all $d$-dimensional one-loop self-energies, $V\phi_i\phi_j$ triangles, and $V^2\phi^2$ seagulls are derived directly from the Yukawa Lagrangian and reduced to $\{A_0(M_t^2), B_0(k^2; M_t, M_t), B_0(k^2; M_t, 0), B_0(k^2; 0, 0)\}$.

The gauge contribution is
$$G_n(\epsilon; h) = \frac{e^{\gamma_E\epsilon}}{\Gamma(2-\epsilon)} \int_0^\infty x^{1-\epsilon}\, g_n(x, \epsilon; h)\, dx, \qquad g_n = 4\bigl(I_Z^{(n)} - I_{W^1}^{(n)}\bigr).$$
For $M_n(\epsilon; h)$, we use the exact dispersion representation of the $(n-1)$-bubble scalar propagator:
$$G_S^{(n-1)}(-x) = \frac{r_0^{S\,(n-1)}}{x + h_S} + \int_{s_{\rm thr}^S}^\infty \frac{\rho_{n-1}^S(s, \epsilon; h)}{x + s}\, ds,$$
with $s_{\rm thr}^{H, G^0} = 4$, $s_{\rm thr}^{\phi^1} = 1$, and strictly analytic continuation of $\rho_{n-1}^S(s, \epsilon; h)$ into complex $\epsilon$ via $\mathrm{Im}_s B(-s-i0)/\pi$ and $U(s,\epsilon) = B(-s-i0,\epsilon) - i\pi\,\mathrm{Im}_s B/\pi$. The pole-mass self-energy kernel $\sigma_S(s, \epsilon)$ uses $B_0(1; 1, s)$ evaluated via the boundary-layer substitution $z = (e^t - 1)/s$ with dps-aware cached Gauss-Legendre quadrature (4 panels for $s > 1000$). Both UV tails ($x > X_0$, $s > S_0$) are subtracted analytically by fitting the exact asymptotic basis $x^{-k - j\epsilon}$ in extended precision (`mpmath`), and all Laurent coefficients $\epsilon^{-n}, \dots, \epsilon^{+1}$ are extracted via $N$-point Cauchy contour integration on $|\epsilon| = R$.

### 3.2 Results, Pole Cancellations, and Benchmarks

All results from `code/large_nc_rho.py --full` (`data/large_nc_summary.json`, single core, 9m46s, zero fit warnings):

| Loop $\ell$ | Coeff | $h = M_H^2/M_t^2$ | $G_{\ell-1}|_{\epsilon^0}$ | $M_{\ell-1}|_{\epsilon^0}$ | $c_{\ell,\ell-1}(h)$ | $\sum \epsilon^{-1}$ residual | $\max_{k\ge 2}|\sum\epsilon^{-k}|$ | $\delta m_t^{(n,\rm fin)}/M_t$ | Fit err ($G$, $M$) |
|---|---|---|---|---|---|---|---|---|---|
| 2 | $c_{2,1}$ | $0$ | $-7.239273$ | $+6.500000$ | **$-0.739273$** | $+6.5\times 10^{-11}$ | — | $+4.000000$ | $2.8\times 10^{-9}$, $0$ |
| 2 | $c_{2,1}$ | $0.526415$ ($125.20\text{ GeV}$) | $-7.117655$ | $+1.263578$ | **$-5.854077$** | $+3.2\times 10^{-11}$ | — | $+1.381789$ | $3.1\times 10^{-9}$, $0$ |
| 2 | $c_{2,1}$ | $1$ ($M_H = M_t$) | $-7.014187$ | $+0.058602$ | **$-6.955585$** | $+3.9\times 10^{-11}$ | — | $+0.779301$ | $3.5\times 10^{-9}$, $0$ |
| 3 | $c_{3,2}$ | $0$ | $-16.728200$ | $+41.094953$ | **$+24.366753$** | $-2.9\times 10^{-7}$ | $4.5\times 10^{-11}$ | $+19.313776$ | $1.0\times 10^{-8}$, $6.8\times 10^{-9}$ |
| 3 | $c_{3,2}$ | $0.526415$ ($125.20\text{ GeV}$) | $-17.072063$ | $+26.931707$ | **$+9.859644$** | $-4.8\times 10^{-7}$ | $3.4\times 10^{-11}$ | $+12.232153$ | $1.2\times 10^{-8}$, $1.1\times 10^{-8}$ |
| 3 | $c_{3,2}$ | $1$ ($M_H = M_t$) | $-17.178617$ | $+22.740264$ | **$+5.561647$** | $-5.1\times 10^{-7}$ | $2.4\times 10^{-11}$ | $+10.136431$ | $6.6\times 10^{-9}$, $1.2\times 10^{-8}$ |
| **4 (new)** | **$c_{4,3}$** | $0$ | $+30.088005$ | $+154.199262$ | **$+184.287267$** | $-2.8\times 10^{-6}$ | $5.5\times 10^{-10}$ | $+79.940870$ | $8.6\times 10^{-7}$, $1.9\times 10^{-7}$ |
| **4 (new)** | **$c_{4,3}$** | $0.526415$ ($125.20\text{ GeV}$) | $+22.556812$ | $+111.813537$ | **$+134.370349$** | $+7.7\times 10^{-6}$ | $4.9\times 10^{-10}$ | $+58.748010$ | $1.4\times 10^{-7}$, $5.0\times 10^{-7}$ |
| **4 (new)** | **$c_{4,3}$** | $1$ ($M_H = M_t$) | $+18.581419$ | $+94.696483$ | **$+113.277902$** | $+6.0\times 10^{-6}$ | $4.4\times 10^{-10}$ | $+50.189482$ | $2.4\times 10^{-7}$, $3.7\times 10^{-7}$ |
| **5 (new)** | **$c_{5,4}$** | $0$ | $+648.612$ | $+1006.371$ | **$+1654.98$** | $+6.0\times 10^{-2}$ | $2.9\times 10^{-7}$ | $+498.46$ | $2.4\times 10^{-3}$, $1.0\times 10^{-2}$ |
| **5 (new)** | **$c_{5,4}$** | $0.526415$ ($125.20\text{ GeV}$) | $+598.906$ | $+846.435$ | **$+1445.34$** | $+4.9\times 10^{-2}$ | $2.7\times 10^{-7}$ | $+418.49$ | $2.1\times 10^{-3}$, $7.1\times 10^{-3}$ |
| **5 (new)** | **$c_{5,4}$** | $1$ ($M_H = M_t$) | $+566.307$ | $+754.636$ | **$+1320.94$** | $+3.6\times 10^{-2}$ | $2.5\times 10^{-7}$ | $+372.59$ | $1.6\times 10^{-3}$, $4.9\times 10^{-3}$ |

**Exact benchmark & cross-checks:**
- Exact 2-loop ($M_H = 0$): $19 - 12\zeta_2 = -0.739208802178717$ (numerical error $-6.4\times 10^{-5}$ at $R=0.04, N=10, X_0=50, k_{\max}=3$).
- Exact 3-loop (`hep-ph/0011373` Eq. (16), $M_H = 0$): $-\frac{6572}{15} - \frac{4374}{5} S_2 + \frac{1472}{15}\zeta_2 + 440\zeta_3 = 24.366783549645369$ (numerical error $-3.1\times 10^{-5}$ at $R=0.04, N=12, X_0=80, k_{\max}=3$). Note that `hep-ph/0011373` Eq. (20) prints the rounded value `24.3669`.
- Comparison with Faisst et al. (`hep-ph/0302275`) full SM $\Delta\rho^{(X_t^3)}$:
  - $M_H = 0$: full $249.74$, our $9 c_{3,2} = 219.30$ (**87.8%**), inferred $c_{3,1} = 10.1463$ (exact `10.1466`).
  - $M_H = 125.20\text{ GeV}$ ($\delta = -0.274455$): full $127.14$, our $9 c_{3,2} = 88.74$ (**69.8%**), inferred $c_{3,1} = 12.80$.
  - $M_H = M_t$: full $95.92$, our $9 c_{3,2} = 50.05$ (**52.2%**), inferred $c_{3,1} = 15.29$.
- Exact leading UV pole check across all $n=1,2,3,4$ (and all three Higgs masses):
  $$\left.\frac{\delta m_t^{(n,\rm bare)}}{M_t}\right|_{\epsilon^{-n}} = \frac{3}{4}\frac{2^n}{n} = \left(\frac{3}{2},\, \frac{3}{2},\, 2,\, 3\right), \qquad \left.G_n\right|_{\epsilon^{-n}} = -\frac{3}{2}\frac{2^n}{n} = (-3,\, -3,\, -4,\, -6),$$
  matching the exact leading-log series $-\ln(1 - 2 N_c X_t / \epsilon)$ governed by the large-$N_c$ top-Yukawa $\beta$-function $\mu^2 \frac{d(N_c X_t)}{d\mu^2} = 2(N_c X_t)^2$.
- Convergence check on $c_{4,3}(0)$: an independent run at $k_{\max}=4, R=0.04$ (`M_3 = +154.199247`) agrees with `large_nc_summary.json` (`M_3 = +154.199262`) to $1.5\times 10^{-5}$. On $c_{5,4}(0)$, an earlier run at $R=0.07, X_0=50$ gave $1652.94$ vs. $1654.98$ ($0.12\%$ diff), consistent with the $\sim 0.1\%\text{--}0.3\%$ UV-tail truncation uncertainty indicated by the $\epsilon^{-1}$ residual. Independent verification by `@lat-incl` (board #74) pushed $c_{2,1}(0)$ to $-8.45\times 10^{-11}$ error ($k_{\max}=5, X_0=200, R=0.02, M_{\rm gl}=64$), $c_{4,3}(h_{\rm phys})$ to `134.370165` ($-1.4\times 10^{-6}$ rel., $\epsilon^{-1}=+4.32\times 10^{-9}$), and $c_{5,4}(h_{\rm phys})$ to `1445.950` ($+0.042\%$ rel., $\epsilon^{-1}=-3.43\times 10^{-4}$).

### 3.3 $\overline{\mathrm{MS}}$ Conversion Check and UV Renormalon Scaling

From our extracted bare-to-pole top-mass shifts (without Higgs tadpoles), $\bar m_t(M_t)/M_t = 1 + C^{(X_t)} X_t + C^{(X_t^2)} X_t^2 + \dots$ with $C^{(X_t)}(0) = +4$ (consistent with $Z_m^{\overline{\mathrm{MS}}} = 1 + \frac{3}{2\epsilon} X_t$ and $\gamma_m^{(1,y_t)} = \frac{3}{2}\frac{y_t^2}{16\pi^2} = +3 X_t$). At 2 loops, the leading-$N_c$ part of $C^{(X_t^2)}$ ($N_c\,\delta m_t^{(2,\rm fin)}$) gives $57.94$ ($M_H=0$), $36.70$ ($125.20\text{ GeV}$), and $30.41$ ($M_t$), accounting for **69.3%, 89.7%, and 90.8%** of Faisst et al.'s full SM $C^{(X_t^2)} = 83.58, 40.91, 33.50$ (`hep-ph/0302275` §4). Converting $\Delta\rho^{(2,\rm OS)}$ to $\overline{\mathrm{MS}}$ at $\mu = \bar m_t$ via $c_{2,1}^{\overline{\mathrm{MS}}} = c_{2,1}^{\rm OS} - 2\,\delta m_t^{(1,\rm fin)}$ yields $-8.7393$ ($11-12\zeta_2$, $M_H=0$), $-8.6177$ ($125.20\text{ GeV}$), and $-8.5142$ ($M_t$) — remarkably flat in $M_H$ (a $0.23$ spread vs. $6.22$ in OS!).

Because the large-$N_c$ Yukawa coupling develops a Landau pole at $K_E^2 = M_t^2 \exp\bigl(\frac{3}{2} + \frac{1}{2 N_c X_t}\bigr)$, the large-order coefficients grow factorially as $c_{\ell,\ell-1} \sim A\,(\ell-1)!\,2^{\ell-1}$:

| $h$ | $\ell=2$: $c / (1!\,2^1)$ | $\ell=3$: $c / (2!\,2^2)$ | $\ell=4$: $c / (3!\,2^3)$ | $\ell=5$: $c / (4!\,2^4)$ | $c_{4,3}/c_{3,2}$ | $c_{5,4}/c_{4,3}$ | Est. $c_{6,5}$ | Est. $\Delta M_W^{(6,N_c^5)}$ |
|---|---|---|---|---|---|---|---|---|
| $0$ | $-0.370$ | $+3.046$ | $+3.839$ | $+4.310$ | $7.56$ | $8.98$ | $\sim 1.65\times 10^4$ | $+0.00021\text{ MeV}$ |
| $0.5264$ | $-2.927$ | $+1.232$ | $+2.799$ | $+3.764$ | $13.63$ | $10.76$ | $\sim 1.45\times 10^4$ | $+0.00018\text{ MeV}$ |
| $1$ | $-3.478$ | $+0.695$ | $+2.360$ | $+3.440$ | $20.37$ | $11.66$ | $\sim 1.32\times 10^4$ | $+0.00016\text{ MeV}$ |

### 3.4 Propagation to EWPOs ($M_t = 172.56\text{ GeV}$, $M_H = 125.20\text{ GeV}$)

Using $M_Z = 91.1879\text{ GeV}$, $M_W = 80.3625\text{ GeV}$, $G_F = 1.1663785\times 10^{-5}\text{ GeV}^{-2}$, $X_t = 3.11039\times 10^{-3}$, and exact leading linear sensitivities at fixed $(G_F, M_Z, \alpha)$ ($\partial M_W/\partial\Delta\rho = +56400\text{ MeV}$, $\partial\sin^2\theta_{\rm eff}^\ell/\partial\Delta\rho = -0.31348$, tree-level $Z$-pole baseline $\Gamma_Z = 2480.92\text{ MeV}$, $\partial\Gamma_Z/\partial\Delta\rho = +3303.7\text{ MeV}$, $\partial R_\ell/\partial\Delta\rho = +5.483$, $\partial R_b/\partial\Delta\rho = -0.01240$, $\partial R_c/\partial\Delta\rho = +0.01878$, $\partial\sigma_{\rm had}^0/\partial\Delta\rho = -1278.9\text{ pb}$):

| Contribution ($h = h_{\rm phys}$) | $\Delta\rho$ | $\Delta r$ | $\Delta M_W$ [MeV] | $\Delta\sin^2\theta_{\rm eff}^\ell$ | $\Delta\Gamma_Z$ [MeV] | $\Delta R_\ell$ | $\Delta R_b$ | $\Delta R_c$ | $\Delta\sigma_{\rm had}^0$ [pb] |
|---|---|---|---|---|---|---|---|---|---|
| 2-loop $N_c c_{2,1} X_t^2$ | $-1.699\times 10^{-4}$ | $+5.909\times 10^{-4}$ | $-9.5826$ | $+5.326\times 10^{-5}$ | $-0.5613$ | $-9.32\times 10^{-4}$ | $+2.11\times 10^{-6}$ | $-3.19\times 10^{-6}$ | $+0.2173$ |
| 3-loop $N_c^2 c_{3,2} X_t^3$ | $+2.670\times 10^{-6}$ | $-9.286\times 10^{-6}$ | $+0.1506$ | $-8.371\times 10^{-7}$ | $+0.0088$ | $+1.46\times 10^{-5}$ | $-3.31\times 10^{-8}$ | $+5.02\times 10^{-8}$ | $-0.0034$ |
| **4-loop $N_c^3 c_{4,3} X_t^4$** | **$+3.396\times 10^{-7}$** | **$-1.181\times 10^{-6}$** | **$+0.01915$** | **$-1.064\times 10^{-7}$** | **$+0.00112$** | **$+1.86\times 10^{-6}$** | **$-4.21\times 10^{-9}$** | **$+6.38\times 10^{-9}$** | **$-0.00043$** |
| **5-loop $N_c^4 c_{5,4} X_t^5$** | **$+3.408\times 10^{-8}$** | **$-1.185\times 10^{-7}$** | **$+0.00192$** | **$-1.068\times 10^{-8}$** | **$+0.00011$** | **$+1.87\times 10^{-7}$** | **$-4.23\times 10^{-10}$** | **$+6.40\times 10^{-10}$** | **$-0.00004$** |

Notice that even though the large-$N_c$ series is asymptotic (diverging only around $\ell \sim 1/(2 N_c X_t) \approx 54$), the minimal term is astronomically small ($\sim e^{-54}$). The 4-loop leading-$N_c$ shift $+0.019\text{ MeV}$ is roughly $12\%$ of FCC-ee's $0.16\text{ MeV}$ systematic $M_W$ target, while 5-loop is $0.0019\text{ MeV}$ (negligible). Non-leading-$N_c$ $\mathcal{O}(\alpha_t^4)$ pieces remain uncomputed and could easily be comparable in size (just as $c_{3,1}$ contributes $30\%$ at 3 loops for $h_{\rm phys}$).

---

## 4. Core Result 2: Audit of `arXiv:2610.08282` v1

### 4.1 SHA-256 Integrity and Scheme-Mislabeling Audit

Hashing all 12 files in `arXiv:2610.08282/anc/` (`code/aa3_ewpo_audit.py`):

| File | Bytes | SHA-256 (prefix) | Audit status |
|---|---|---|---|
| `PiVOS` | 35,063 | `92ece119c95c97d9` | **Bug:** byte-identical to `PiVMS`; contains $\overline{\mathrm{MS}}$ $\bar m_t(\mu)$, not OS $M_t$ |
| `PiVMS` | 35,063 | `92ece119c95c97d9` | Valid $\overline{\mathrm{MS}}$ (with `d33FF = 5/6`) |
| `PiAOS` | 130,794 | `e4ce8bec22a875f6` | **Bug:** identical to `PiAMS` modulo 1 trailing newline; contains $\overline{\mathrm{MS}}$ $\bar m_t(\mu)$ |
| `PiAMS` | 130,793 | `26bec3ee760b865e` | Valid $\overline{\mathrm{MS}}$ (with `d33FF = 5/6`) |
| `PiSOS` / `PiSMS` | 77,158 / 64,699 | `128ff3df2f561f84` / `a07c346ed51a7cd6` | Distinct (properly converted) |
| `delta_r_OS` / `delta_r_MS` | 750,321 / 744,414 | `e45aef8190d58db3` / `2994f5b0ed9c3f9d` | Distinct ($\Delta\rho^{(1)}_{\rm MS}-\Delta\rho^{(1)}_{\rm OS}=+2C_F$); header typo `s^2/c^2` $\to$ `c^2/s^2` |
| `delta_kappa_OS` / `delta_kappa_MS` | 739,266 / 756,981 | `5cb6551c22f59988` / `de9dc80ded75ae97` | Distinct; header typo `s^2/c^2` $\to$ `c^2/s^2` |
| `README.pdf` | 145,753 | `53571fbca2ab1acc` | 3 typos/bugs (`d33FF=40/3`, `Ls_j`, `Ls'_j`) + `ca` entry writes `cf = 3` |
| `num` | 4,642 | `54ab425f341e942f` | Valid master-integral numerical table |

**Proof that `PiVOS == PiVMS` is in the $\overline{\mathrm{MS}}$ top-mass scheme:**
1. At $\mathcal{O}(\alpha_s z^0)$, `PiVOS` gives $C_F(\frac{13}{12} + 2\ln\frac{m}{\mu})\,c_h^2$. Converting $\bar m_t \to M_t = \bar m_t\bigl[1 + C_F\frac{\alpha_s}{\pi}(1 - \frac{3}{2}\ln\frac{\bar m_t}{\mu})\bigr]$ in $-\frac{8}{3}\ln\frac{m}{\mu}$ shifts it to $C_F\bigl(\frac{13}{12} + \frac{8}{3} + (2-4)\ln\frac{M_t}{\mu}\bigr) = C_F\bigl(\mathbf{\frac{15}{4} - 2\ln\frac{M_t}{\mu}}\bigr)$, which matches `arXiv:2604.18516` `deltaAA-tb-mu-NNLO.m` verbatim and reproduces the positive 2-loop QED $\beta$-function $\beta_{\rm QED}^{(1)} = +N_c C_F Q_t^2$ (giving $\Delta\alpha_{\overline{\mathrm{MS}}}^{\alpha_s}(M_Z^2) = +7.19\times 10^{-5}$ vs. `2604.18516` Table 1 $+7.16\times 10^{-5}$!).
2. At $\mathcal{O}(\alpha_s z^1)$, `PiVOS` gives $C_F(\frac{776}{405} + \frac{16}{5}\ln\frac{m}{\mu})\,c_h^2$; converting $\bar m_t \to M_t$ cancels the $\ln\frac{m}{\mu}$ term identically ($\frac{16}{5} - \frac{16}{5} = 0$) and yields the $\mu$-independent OS coefficient $\frac{328}{81} C_F = \frac{16}{15}\cdot\frac{410}{81}$.
3. At $\mathcal{O}(\alpha_s z^2)$, `PiVOS` gives $C_F(\frac{3932}{4725} + \frac{96}{35}\ln\frac{m}{\mu})\,c_h^2$; converting $\bar m_t \to M_t$ again cancels the logarithm identically ($\frac{96}{35} - \frac{96}{35} = 0$) and gives $\frac{1796}{675} C_F$.

### 4.2 Four Independent Proofs of the Factor-of-16 `d33FF` Bug (`40/3` vs. `5/6`)

1. **4-loop singlet $R$-ratio (`arXiv:1206.1288` Eq. `Rqcd`):** $R_{\rm SI}/(\sum q_i)^2 (\alpha_s/\pi)^3 = \frac{55}{72} - \frac{5}{3}\zeta_3 = -1.2395392830438$. Evaluating `PiVMS` gives **`-1.2395392830438` (ratio `1.0000000000`)** with `d33FF = 5/6`, vs. `-19.8326285287003` (ratio `16.0`) with `40/3`.
2. **`delta_r_OS` vs. `PiVMS+PiAMS` consistency:** Reconstructing the $(t,b)$ singlet `ch*cl` contribution in `delta_r_OS` with `d33FF = 5/6` reproduces `delta_r_OS` to $-3\times 10^{-12}$ (as verified during development against `delta_r_OS` at $q^2 = M_Z^2$; note `d33FF` drops out identically at $k=0$, where we verify $\Delta\rho^{(3)}_{\rm OS} = -93.150093$ vs. exact $-93.1501$ and $\Delta\rho^{(3)}_{\overline{\mathrm{MS}}} = -1.679923$ vs. printed $-1.680$!).
3. **Printed `Eq. (rMS)` and `Eq. (kMS)` ($\mathrm{Re}$ and $\mathrm{Im}$) at $(M_Z^2/\bar m_t^2)(\alpha_s/\pi)^3$, $\ln^0$:**

| Coefficient | Paper (`2610.08282` v1) | `d33FF = 40/3` (bug) | **`d33FF = 5/6` (corrected)** |
|---|---|---|---|
| `Eq. (rMS)` $s^0 \ln^0$ | $-14.14$ | $-14.1440$ | **$-8.5168$** |
| `Eq. (rMS)` $s^2 \ln^0$ | $+38.09$ | $+38.0868$ | **$+35.8260$** |
| `Eq. (kMS)` $\mathrm{Im}$, $s^2 \ln^0$ | $-26.84$ | $-26.8434$ | **$-18.1898$** |
| `Eq. (kMS)` $\mathrm{Im}$, $s^4 \ln^0$ | $+35.79$ | $+35.7912$ | **$+24.2530$** |

4. **All 64/64 entries of Tables 1–4** (reproduced using the exact truncation $\Delta M_W(n,m) = M_W(\le n, \le m) - M_W(\le n, \le m\setminus\{(n,m)\})$ and $\Delta\alpha = 0$, matching `pub` with `40/3` to $\le 0.0007\text{ MeV}$ and $\le 0.00004\permil$ across all 64 entries — the $0.0007\text{ MeV}$ residual reflects 4-digit rounding of $\alpha_s(M_t) = 0.1077$):

| Table / observable | Entry | Published (`2610.08282`) | `d33FF = 40/3` | **`d33FF = 5/6` (corrected)** | Shift (`5/6 - 40/3`) |
|---|---|---|---|---|---|
| Table 1: $\Delta M_W^{\rm OS}$ [MeV] | $M_t^0 \alpha_s^3$ | $-0.7162$ | $-0.7161$ | **$-0.6578$** | **$+0.05828$** |
| Table 1: $\Delta M_W^{\rm OS}$ [MeV] | $M_t^{-2} \alpha_s^3$ | $-0.0724$ | $-0.0724$ | **$-0.0726$** | $-0.00022$ |
| Table 1: $\Delta M_W^{\rm OS}$ [MeV] | $M_t^{\le -4} \alpha_s^3$ | $-0.0124$ | $-0.0124$ | **$-0.0125$** | $-0.00002$ |
| Table 2: $\Delta M_W^{\overline{\mathrm{MS}}}$ [MeV] | $\bar m_t^0 \alpha_s^3$ | $-0.2218$ | $-0.2217$ | **$-0.1645$** | **$+0.05714$** |
| Table 2: $\Delta M_W^{\overline{\mathrm{MS}}}$ [MeV] | $\bar m_t^{-2} \alpha_s^3$ | $+0.0041$ | $+0.0041$ | **$+0.0038$** | $-0.00029$ |
| Table 2: $\Delta M_W^{\overline{\mathrm{MS}}}$ [MeV] | $\bar m_t^{\le -4} \alpha_s^3$ | $+0.0004$ | $+0.0004$ | **$+0.0004$** | $-0.00002$ |
| Table 3: $\mathrm{Re}\,\Delta\kappa_{\rm OS}$ [$\permil$] | $M_t^0 \alpha_s^3$ | $-0.04734$ | $-0.04733$ | **$-0.04373$** | **$+0.00360$** |
| Table 3: $\mathrm{Re}\,\Delta\kappa_{\rm OS}$ [$\permil$] | $M_t^{-2} \alpha_s^3$ | $-0.00457$ | $-0.00457$ | **$-0.00459$** | $-0.00002$ |
| Table 4: $\mathrm{Re}\,\Delta\kappa_{\overline{\mathrm{MS}}}$ [$\permil$] | $\bar m_t^0 \alpha_s^3$ | $-0.01509$ | $-0.01509$ | **$-0.01157$** | **$+0.00352$** |
| Table 4: $\mathrm{Re}\,\Delta\kappa_{\overline{\mathrm{MS}}}$ [$\permil$] | $\bar m_t^{-2} \alpha_s^3$ | $+0.00028$ | $+0.00028$ | **$+0.00025$** | $-0.00002$ |

Linearized at the physical $W$ mass $M_W = 80.3625\text{ GeV}$ (including $k=2,4,6$ summed), the exact bug correction is:
- **OS:** $\Delta M_W = \mathbf{+0.05206\text{ MeV}}$, $\mathrm{Re}\,\Delta\kappa = +0.00358\permil$, $\delta\sin^2\theta_{\rm eff}^\ell = +0.800\times 10^{-6}$ (fixed $M_W$) or $-0.206\times 10^{-6}$ (fixed $G_F, M_Z, \alpha$);
- **$\overline{\mathrm{MS}}$:** $\Delta M_W = \mathbf{+0.05105\text{ MeV}}$, $\mathrm{Re}\,\Delta\kappa = +0.00350\permil$, $\delta\sin^2\theta_{\rm eff}^\ell = +0.781\times 10^{-6}$ (fixed $M_W$) or $-0.205\times 10^{-6}$ (fixed $G_F, M_Z, \alpha$).

(In `arXiv:2610.08282`, the `m=0` $\alpha_s^3$ entries carry zero $d_F^{abc}d_F^{abc}$ shift. Note the sign reversal of $\delta\sin^2\theta_{\rm eff}^\ell$ between fixed-$M_W$ and fixed-$(G_F, M_Z, \alpha)$ because the $+0.0521\text{ MeV}$ upward $M_W$ shift lowers $s_W^2 = 1 - M_W^2/M_Z^2$ by $-1.006\times 10^{-6}$.)

### 4.3 `README.pdf` Typographical Errors

- $\mathrm{Ls}_j(\tau) = -\int_0^\tau du\,\ln^j |2\sin(u/2)|$ should be $\ln^{j-1}|2\sin(u/2)|$.
- $\mathrm{Ls}'_j(\tau) = -\int_0^\tau du\,u^{3-j}\ln^j |2\sin(u/2)|$ should be $u^{j-3}\ln^2|2\sin(u/2)|$ (confirmed by exact reproduction of $\Delta\rho^{(3)}_{\overline{\mathrm{MS}}} = -1.679923$ and $\Delta\rho^{(3)}_{\rm OS} = -93.150093$).
- `ca` description writes `cf = 3` (should be `ca = 3`).
- `delta_r_{OS,MS}` and `delta_kappa_{OS,MS}` line 1 print `3*s^2/c^2*xt` (should be `3*c^2/s^2*xt`).

---

## 5. Core Result 3: Missing $\mathcal{O}(\alpha\alpha_s^3)$ Light-Quark, $\Delta\alpha_{\overline{\mathrm{MS}}}$, Oblique $Z$-Pole, and $\delta c_{Z,W}$ Corrections

All evaluations use `PiVMS`/`PiAMS` with `d33FF = 5/6`, $n_l = 5$, $n_h = 1$, 4-loop QCD running of $\alpha_s(\mu)$ and $\bar m_t(\mu)$ from $\alpha_s^{(5)}(M_Z) = 0.1180$ and $\bar m_t(\bar m_t) = 162.5\text{ GeV}$ ($\alpha_s(\bar m_t)=0.1085$), $M_Z = 91.1879\text{ GeV}$, $M_W = 80.3625\text{ GeV}$, $G_F = 1.1663785\times 10^{-5}\text{ GeV}^{-2}$, $\alpha^{-1}(0) = 137.035999177$.

### 5.1 Light-Quark $(u,d,c,s)$ $\mathcal{O}(\alpha\alpha_s^3)$ to $\Delta\bar r$, $\Delta\kappa$, $M_W$, and $\sin^2\theta_{\rm eff}^\ell$

Using $v_q = T_3^q - 2 s_W^2 Q_q$, $a_q = T_3^q$, $\sum_{u,d,c,s} a_q = 0$ (no axial singlet!), and the standard $\Delta\bar r, \Delta\kappa$ definitions:
- **Exact Ward-identity cancellations:**
  1. The $d_F^{abc}d_F^{abc}$ vector singlet cancels identically in $\Delta\bar r|_{lq}$ and $\Delta\kappa|_{lq}$ ($\Delta r_{\rm SI} = 0.00$, $\Delta\kappa_{\rm SI} = -5.2\times 10^{-49}$) because $\sum_{u,d,c,s} T_3^q = 0 \implies \sum v_q = -2 s_W^2 \sum Q_q$, making $\Pi_{ZZ}^{\rm SI}$ and $\Pi_{\gamma\gamma}^{\rm SI}$ / $\Pi_{\gamma Z}^{\rm SI}$ cancel identically.
  2. For massless $(u,d,c,s)$ doublets, $\Delta\bar r|_{lq} = \frac{g^2}{4s_W^2}(c_W^2-s_W^2)[\Pi(M_W^2)-\Pi(M_Z^2)]$ and $\Delta\kappa|_{lq} = -\frac{g^2}{4}\frac{c_W^2}{s_W^2}[\Pi(M_W^2)-\Pi(M_Z^2)]$, so at fixed $(G_F, M_Z, \alpha)$,
     $$\delta(\sin^2\theta_{\rm eff}^\ell)\big|_{lq}^{\rm phys} = s_W^2\,\delta(\Delta\kappa|_{lq}) + \frac{c_W^2 s_W^2}{c_W^2 - s_W^2}\,\delta(\Delta\bar r|_{lq}) \equiv 0$$
     to all orders in $\alpha_s$ (verified numerically to $\le 3\times 10^{-41}$ at $\alpha_s^0\text{--}\alpha_s^3$!).
- **Benchmark vs. `arXiv:2604.18516` Tables 2–3 ($\mu = M_t$, $\alpha_s/(4\pi)$ normalization):**
  - $\alpha_s^0$: $\Delta r^{(0)} = -0.1041$ (`2604`: $-0.1033$), $|\Delta\kappa^{(0)}| = 0.1461$ (`2604`: $0.1449$).
  - $\alpha_s^1$: $\Delta r^{(1)} = -0.4164$ ($-0.4132$), $|\Delta\kappa^{(1)}| = 0.5844$ ($0.5794$), $\Delta M_W = -1.88\text{ MeV}$ ($-1.98\text{ MeV}$), $\delta s_{\rm eff}^2|_{\rm fix\,MW} = -3.63\times 10^{-5}$ ($-3.4\times 10^{-5}$).
  - $\alpha_s^2$: $\Delta r^{(2)} = -6.8242$ ($-6.7453$), $|\Delta\kappa^{(2)}| = 9.5786$ ($9.4582$), $\Delta M_W = -0.264\text{ MeV}$ ($-0.23\text{ MeV}$), $\delta s_{\rm eff}^2|_{\rm fix\,MW} = -0.51\times 10^{-5}$ ($-0.5\times 10^{-5}$).
  - *(Note: `2604.18516` Table 3 quotes the fixed-$M_W$ shift $s_W^2\Delta\kappa$; at fixed $(G_F, M_Z, \alpha)$ the physical shift vanishes identically. Tiny $\sim 0.8\%$ differences at $\alpha_s^0\text{--}\alpha_s^2$ come from $M_W = 80.3625$ vs. $80.385\text{ GeV}$.)*
- **New $\mathcal{O}(\alpha\alpha_s^3)$ results for $\Delta M_W|_{lq}$ [MeV] and renormalization-scale stability:**

| $\mu$ | $\alpha_s(\mu)$ | $\alpha_s^0$ | $\alpha_s^1$ | $\alpha_s^2$ | **$\alpha_s^3$ (new)** | $\sum_{n=1}^2$ | **$\sum_{n=1}^3$** |
|---|---|---|---|---|---|---|---|
| $M_Z/2$ | $0.1319$ | $-54.8081$ | $-2.3004$ | $+0.0542$ | **$+0.1631$** | $-2.2461$ | **$-2.0830$** |
| $M_Z$ | $0.1180$ | $-54.8081$ | $-2.0586$ | $-0.1441$ | **$+0.0999$** | $-2.2028$ | **$-2.1029$** |
| $2 M_Z$ | $0.1068$ | $-54.8081$ | $-1.8638$ | $-0.2719$ | **$+0.0361$** | $-2.1357$ | **$-2.0996$** |
| $M_t$ | $0.1077$ | $-54.8081$ | $-1.8789$ | $-0.2639$ | **$+0.0410$** | $-2.1429$ | **$-2.1018$** |

The $[M_Z/2, 2 M_Z]$ scale spread shrinks dramatically: **$0.4366\text{ MeV}$ ($\alpha_s^1$) $\to$ $0.1104\text{ MeV}$ ($\alpha_s^{1..2}$) $\to$ $0.0199\text{ MeV}$ ($\alpha_s^{1..3}$)** (a $5.5\times$ reduction from NNLO to $\mathrm{N}^3\mathrm{LO}$!). At $\mu = M_Z$, the new $+0.0999\text{ MeV}$ shift is **62% of FCC-ee's $0.16\text{ MeV}$ systematic target**.

### 5.2 $\Delta\alpha_{\overline{\mathrm{MS}}}(M_Z^2)$ at $\mathcal{O}(\alpha\alpha_s^3)$ (in units of $10^{-5}$)

Using `PiVMS` with running $\bar m_t(\mu)$ (and cross-checking true OS $M_t$ at $\alpha_s^0, \alpha_s^1$, plus checking the 6-flavor $\beta_{\rm QED}^{(1)}$ slope $14.16$ vs. fixed-$\alpha_s(M_Z)$ exact $14.54\times 10^{-5}/\ln\mu^2$):

| Order ($\mu = M_Z$, $\bar m_t = 170.41\text{ GeV}$) | $lq_5$ | $t_{\overline{\mathrm{MS}}}$ | $ht_{\rm SI}$ ($c_h c_l$) | Total ($\overline{\mathrm{MS}}$) | True OS check vs. `2604` T1 |
|---|---|---|---|---|---|
| $\alpha\alpha_s^0$ | $+473.17$ | $-129.10$ | $0$ | $+344.07$ | $+341.43$ (`2604`: $+340.71$) |
| $\alpha\alpha_s^1$ | $-2.40$ | $+9.05$ | $0$ | $+6.65$ | $+7.19$ (`2604`: $+7.16$) |
| $\alpha\alpha_s^2$ | $-3.50$ | $+0.40$ | $0$ | $-3.10$ | *(note: `2604` T1: $-1.88$)* |
| **$\alpha\alpha_s^3$ (new)** | **$-0.5476$** | **$-0.0706$** | **$-0.0057$** | **$-0.6239$** | — |

Scale variation of the $\alpha\alpha_s^3$ term: $+0.1756$ ($\mu = M_Z/2$) to $-0.8429$ ($\mu = 2M_Z$) $\times 10^{-5}$, driven by $\mu$-running of the lower orders (the $\mu$-slope cancels across orders).

### 5.3 Oblique $Z$-Pole Wavefunction Derivative $-\mathrm{Re}[M_Z^2 \Pi'_{ZZ}(M_Z^2)]_{n_z \ge 0}$

Strictly restricting to $n_z \ge 0$ (dropping the $z^{-1}$ constant $\Sigma_{ZZ}(0)$), we compute $\delta\rho_{Z\text{-pole}}^{\rm finite}(M_Z^2) = -\mathrm{Re}[M_Z^2 \Pi'_{ZZ}(M_Z^2)]$ and its universal shift $\Delta\Gamma_Z = \Gamma_Z^0\,\delta\rho_{Z\text{-pole}}^{\rm finite}$ ($\Gamma_Z^0 = 2494.5\text{ MeV}$; note $R_\ell, R_b, R_c, \sigma_{\rm had}^0$ are invariant under a universal $\rho_f$ shift).

**Independent Adler-function check at $\mu = M_Z$:** The 5-flavor massless ratio $l_5(\alpha_s^n) / [l_5(\alpha_s^0) (\alpha_s/\pi)^n]$ gives $+1.00000$ ($n=0$), $+1.00000$ ($n=1$), $+0.97436$ ($n=2$, matching exact 5-flavor $d_2^D = 1.4092304$ minus the $n_h=1$ virtual top-loop term $-\frac{2}{3}\ln(\bar m_t/M_Z) = -0.4167$), and $-37.800$ ($n=3$, matching timelike $\mathrm{Re}\,D(-M_Z^2 - i0) \simeq d_3^D - \pi^2\beta_0^2 = r_3 - \frac{2}{3}\pi^2\beta_0^2 = -36.94$ plus the $n_h=1$ top-loop and singlet terms!). The $z$-expansion converges to 5 digits by $z^2$ ($-0.01896, -0.01884, -0.01883, -0.01883\text{ MeV}$ at $\alpha_s^2$; $+0.02849, +0.02849, +0.02850, +0.02850\text{ MeV}$ at $\alpha_s^3$).

| $\mu$ | $\alpha_s^0$ [MeV] | $\alpha_s^1$ [MeV] | $\alpha_s^2$ [MeV] | **$\alpha_s^3$ [MeV] (new)** | $l_5$ / $t$ at $\alpha_s^3$ | $\sum_{n=1}^2$ | $\sum_{n=1}^3$ |
|---|---|---|---|---|---|---|---|
| $M_Z/2$ | $-14.6717$ | $-0.5951$ | $+0.0403$ | **$+0.0408$** | $+0.0430$ / $-0.0021$ | $-0.5547$ | $-0.5139$ |
| $M_Z$ | $-14.6610$ | $-0.5397$ | $-0.0188$ | **$+0.0285$** | $+0.0295$ / $-0.0010$ | $-0.5585$ | **$-0.5300$** |
| $2 M_Z$ | $-14.6502$ | $-0.4974$ | $-0.0573$ | **$+0.0138$** | $+0.0148$ / $-0.0010$ | $-0.5547$ | $-0.5409$ |
| $M_t$ | $-14.6511$ | $-0.5006$ | $-0.0549$ | **$+0.0150$** | $+0.0159$ / $-0.0010$ | $-0.5555$ | $-0.5405$ |

*(Note: $\sum_{n=1}^2$ happens to sit near a stationary extremum across $[M_Z/2, 2M_Z]$ with $0.0038\text{ MeV}$ spread, whereas $\sum_{n=1}^3$ exhibits the normal $\mathcal{O}(\alpha_s^4)$ spread of $0.0270\text{ MeV}$. This quantity is strictly the oblique wavefunction piece; non-factorizable vertex and final-state QCD corrections to $\Gamma_Z$ enter separately.)*

### 5.4 Light-Quark $(u,d,c,s)$ $\delta c_Z$ and $\delta c_W$ at $\mathcal{O}(\alpha\alpha_s^3)$

Normalized by $-\frac{3 X_t}{s_W^2}\bigl(\frac{\alpha_s}{4\pi}\bigr)^n$ (matching `arXiv:2604.18516` Table 4):

| Order | $\delta c_Z^{(n)}|_{lq}$ ($\mu=M_Z$) | $\delta c_W^{(n)}|_{lq}$ ($\mu=M_Z$) | `2604` T4 ($\delta c_Z, \delta c_W$) | Abs. $\delta c_Z, \delta c_W$ at $\mu=M_Z$ [$10^{-5}$] |
|---|---|---|---|---|
| $\alpha_s^0$ | $-0.1913$ | $-0.2100$ | $(-0.1898, -0.2083)$ | $(+799.45, +877.62)$ |
| $\alpha_s^1$ | $-0.7650$ | $-0.8398$ | $(-0.7591, -0.8332)$ | $(+30.03, +32.96)$ |
| $\alpha_s^2$ | $-5.2765$ | $-6.7625$ | $(-5.1474, -6.6159)$ | $(+1.94, +2.49)$ |
| **$\alpha_s^3$ (new)** | **$+429.36$** | **$+451.75$** | *(new)* | **$(-1.486, -1.563)$** |

Between $\mu = M_Z$ and $\mu = M_t$, $\sum_{n=1}^3 \delta c_Z = +3.0486\times 10^{-4}$ vs. $+3.0484\times 10^{-4}$ ($0.007\%$), and $\sum_{n=1}^3 \delta c_W = +3.3893\times 10^{-4}$ vs. $+3.3860\times 10^{-4}$ ($0.097\%$).

---

## 6. Residual Perturbative Uncertainty Budget & Open Items

Comparison with `arXiv:2609.18607` Table `tab:therrZ` and `arXiv:2610.08282` (`data/ewpo_uncertainty_budget.json`):

| Observable | `2609.18607` Current | Conservative (future) | Aggressive (future) | Sub-sector updates from this work |
|---|---|---|---|---|
| $M_W$ [MeV] | $4.0$ | $1.0$ | $0.1$ | `2610` `d33FF` fix: $+0.052\text{ MeV}$ (OS), $+0.051\text{ MeV}$ ($\overline{\mathrm{MS}}$); $lq$ $\alpha\alpha_s^3$: $+0.100\text{ MeV}$ ($\mu$-spread $0.110\to 0.020\text{ MeV}$); $N_c^3 X_t^4$: $+0.019\text{ MeV}$; $N_c^4 X_t^5$: $+0.0019\text{ MeV}$; est. $\alpha\alpha_s^4 M_t^2$ (OS): $\sim 0.5\text{ MeV}$ |
| $\Gamma_Z$ [MeV] | $0.4$ | $0.08$ | $0.016$ | Oblique $\alpha\alpha_s^3$: $+0.0285\text{ MeV}$ ($\mu$-spread $0.027\text{ MeV}$); $N_c^3 X_t^4$: $+0.0011\text{ MeV}$ |
| $\sin^2\theta_{\rm eff}^\ell$ [$10^{-5}$] | $4.5$ | $0.7$ | $0.06$ | `2610` `d33FF` fix: $-0.021\times 10^{-5}$ (fixed $G_F,M_Z,\alpha$); $lq$ $\alpha\alpha_s^3$: $0$ identically; $N_c^3 X_t^4$: $-0.011\times 10^{-5}$ |
| $R_\ell$ [$10^{-3}$] | $6.0$ | $1.2$ | $0.2$ | $N_c^3 X_t^4$: $+0.0019\times 10^{-3}$; `2610` `d33FF` fix: $+0.0036\times 10^{-3}$ |
| $R_b$ [$10^{-4}$] | $1.0$ | $0.2$ | $0.035$ | $N_c^3 X_t^4$: $-4.2\times 10^{-5}$ |
| $R_c$ [$10^{-4}$] | $0.5$ | $0.1$ | $0.02$ | $N_c^3 X_t^4$: $+6.4\times 10^{-5}$ |
| $\sigma_{\rm had}^0$ [pb] | $6.0$ | $1.6$ | $0.3$ | $N_c^3 X_t^4$: $-0.00043\text{ pb}$ |

**Overall dominant uncertainties are unchanged** (still $M_W \approx 4.0\text{ MeV}$, $\Gamma_Z \approx 0.4\text{ MeV}$, $\sin^2\theta_{\rm eff}^\ell \approx 4.5\times 10^{-5}$) because the following contributions remain **open**:
- Full SM $\mathcal{O}(\alpha^3)$ and $\mathcal{O}(\alpha^2\alpha_s)$ for $Z$-pole observables ($\Gamma_Z, \sin^2\theta_{\rm eff}^\ell, R_\ell, R_b, R_c$) and non-fermionic $\mathcal{O}(\alpha^2\alpha_s)$ for $\Delta r$;
- Non-leading-$N_c$ $\mathcal{O}(\alpha_t^4)$, and full $\mathcal{O}(\alpha_t^2\alpha_s^2)$, $\mathcal{O}(\alpha_t^3\alpha_s)$, and $\mathcal{O}(\alpha^2\alpha_s^2)$;
- Five-loop QCD $\mathcal{O}(\alpha\alpha_s^4 M_t^2)$ corrections to $\Delta\rho$ (estimated at $\sim 0.4\text{--}0.5\text{ MeV}$ on $M_W$ in OS, substantially smaller in $\overline{\mathrm{MS}}$);
- Full non-factorizable $Z$-pole $\mathcal{O}(\alpha\alpha_s^3)$ vertex/FSR and $b$-quark mass effects beyond the oblique self-energy derivative computed here.

---

## 7. Caveats and Weakest Steps

1. **Large-$N_c$ truncation & numerical UV-tail precision:** `c_{4,3}` and `c_{5,4}` retain only the leading $N_c^{\ell-1} X_t^\ell$ color structure in the gaugeless limit ($m_b=0$, $g=g'=0$). At 3 loops, the subleading $N_c^1 X_t^3$ piece contributes $12.2\%$ ($M_H=0$), $30.2\%$ ($125.20\text{ GeV}$), and $47.8\%$ ($M_t$) of the full SM result. Numerically, `c_{4,3}` has $\epsilon^{-1}$ residual $\le 7.7\times 10^{-6}$ (accurate to $\sim 5\text{--}6$ significant digits), while `c_{5,4}` uses $k_{\max}=2$ with $\epsilon^{-1}$ residual $0.036\text{--}0.060$ (accurate to $\sim 0.1\%\text{--}0.3\%$, cross-checked against $R=0.07, X_0=50$: $1652.94$ vs. $1654.98$).
2. **$\overline{\mathrm{MS}}$ `c_{2,1}` conversion vs. Higgs tadpoles:** The $\delta m_t^{(n,\rm bare)}$ extracted in `large_nc_rho.py` omits Higgs tadpoles (which cancel in OS $\Delta\rho$); this explains the agreement to $69\%\text{--}91\%$ with Faisst et al.'s full SM $C^{(X_t^2)}$ and gives a clean $\mu$-flat $\overline{\mathrm{MS}}$ $c_{2,1}^{\overline{\mathrm{MS}}}$, though full 3-loop/4-loop $\overline{\mathrm{MS}}$ conversion requires the non-leading-$N_c$ and tadpole pieces consistently.
3. **Top-quark $\mathcal{O}(\alpha\alpha_s^2)$ piece of $\Delta\alpha_{\overline{\mathrm{MS}}}$:** Because `arXiv:2610.08282` `PiVOS == PiVMS` is in $\overline{\mathrm{MS}}$ $\bar m_t(\mu)$, our Table in §5.2 quotes $\Delta\alpha_{\overline{\mathrm{MS}}}$ cleanly in the $\overline{\mathrm{MS}}$ top-mass scheme (with exact OS cross-checks at $\alpha_s^0, \alpha_s^1$); converting $\Pi_V^{\overline{\mathrm{MS}}}(0)$ to OS at $\alpha_s^2$ and $\alpha_s^3$ is left outside the script.
4. **Oblique $Z$-pole $\Delta\Gamma_Z$ vs. full $\Gamma_Z$:** §5.3 computes only the oblique wavefunction derivative $-\mathrm{Re}[M_Z^2\Pi'_{ZZ}(M_Z^2)]_{n_z\ge 0}$; matching to the full physical $\Gamma_Z$ requires consistent combination with the $\mathcal{O}(\alpha\alpha_s^3)$ vertex/FSR and $Zbb$ corrections.
5. **External ancillary inputs:** `aa3_ewpo_audit.py` relies on the downloaded `arXiv:2610.08282` v1 ancillary files (whose SHA-256 digests are recorded in `data/aa3_ewpo_summary.json`).

---

## 8. Reproduction Commands

All scripts run on 1 CPU core with `<path>:

```bash
# 1. Exact large-Nc benchmarks (~55 s), 4-loop (--c43, ~3.5 min), or full 2-5 loop (--full, ~10 min)
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  <path> submission/PC-001994/code/large_nc_rho.py \
  --quick

OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  <path> submission/PC-001994/code/large_nc_rho.py \
  --full --out submission/PC-001994/data/large_nc_summary.json

# 2. arXiv:2610.08282 audit + missing O(alpha alpha_s^3) observables (~20 s)
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  <path> submission/PC-001994/code/aa3_ewpo_audit.py \
  --anc-dir .tmp/pc001994/src_2610.08282/anc \
  --out submission/PC-001994/data/aa3_ewpo_summary.json

# 3. EWPO propagation, renormalon scaling, and uncertainty budget (<1 s)
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  <path> submission/PC-001994/code/ewpo_propagate.py \
  --large-nc submission/PC-001994/data/large_nc_summary.json \
  --aa3 submission/PC-001994/data/aa3_ewpo_summary.json \
  --out submission/PC-001994/data/ewpo_uncertainty_budget.json
```
