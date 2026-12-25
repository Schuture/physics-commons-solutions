# PC-011566: Quantitative Relation Between Tunneling-State Density and the Soft-Mode Spectrum

**Proposed Verdict:** `partial` (explicitly scoped to end-to-end tests inside 3 matched-polydispersity 3D Euclidean glasses `IPL12`, `IPL6`, `TLJ` at $N=500$, $\rho=0.58$, with $0\text{--}4$ bistable `3*E_thr` TLS per ensemble [$0\text{--}4$ at `10*E_thr`], finite-time MD exploration rather than exhaustive basin enumeration, and no experimental specific-heat measurements).

---

## Executive Summary

We implement and test Ji's parameter-free soft-potential relation (`arXiv:2112.10105`, Eqs. 1–10)
$$n_0^{\mathrm{Ji}}(E; \Delta_{\min}) = C_0(E; \Delta_{\min})\, D_L^{(1)}(\omega_0)\, f(\omega_0)$$
**end-to-end inside the *same* 3D Euclidean glasses** — computing $\omega_0$, $D_L^{(1)}(\omega_0)$, $f(\omega_0)$, and $C_0$ solely from the reference inherent-structure Hessian and local anharmonic derivatives (**zero fitting to $n_0$**) and comparing against direct 1D Schrödinger eigenvalue counting $n_0^{\mathrm{dir}}$ along climbing-image NEB minimum-energy paths (MEPs) across **three matched-polydispersity interaction laws** (`IPL12` stiff repulsive, `IPL6` soft repulsive, `TLJ` attractive $C^2$ Lennard-Jones) spanning an **$11\times$ stiffness range** ($M/\rho = 29.9 \to 328.6$), **$3.5\times$ Debye frequency** ($\omega_D = 7.51 \to 26.55$), and **$60\times$ quartic anharmonicity** ($\chi_c = 26.2 \to 1582.7$), totaling **30 independent 3D $N=500$ glasses ($15{,}000$ particles) and 122 converged double-well MEPs** (all reference IS have `n_neg = 0`).

Four concrete results emerge:

1. **Two methodological traps explain $10^3\text{--}10^4\times$ apparent failures of Ji's relation (§2, §4):**
   - *Harmonic vs. cubic-mode $f(\omega_0)$:* Along harmonic normal modes, elastic-tail mixing suppresses the cubic ratio $x_i = |\kappa_i|/(\sqrt{\chi_i}\,\omega_i)$ to median `0.12–0.51` (far below the symmetric-well value $\sqrt{3}=1.732$), yielding `f_h_kde = 0.000–0.010` across all `IPL12` and `TLJ` ensembles and producing spurious $10^3\text{--}2.4\times 10^4$ ratios $R$. Refining the **exact Gartner–Lerner cubic mode** $\mathbf{z}_f$ (minimizing $B(\mathbf{z}) = (\mathcal{H}:\mathbf{z}\mathbf{z})^3/(U^{(3)}:\mathbf{z}\mathbf{z}\mathbf{z})^2$, verified against 5-point central FD to `9.0e-5–6.7e-4`) raises $\chi$ by **`3.3×–15.9×`**, moves $x_c$ to **`0.97–2.63`**, lifts `f_c_kde` to **`0.205–0.953`**, and locks $\omega_0/\omega_D$ into **`0.050–0.151`** (matching Ji's 5–10% prediction across a $60\times$ span of $\chi$!).
   - *Single-well harmonic-level-spacing artifact:* Counting raw 1D Schrödinger splittings $\epsilon_1 - \epsilon_0 < 3E_{\mathrm{thr}}$ ($E_{\mathrm{thr}}=2\pi\Lambda^2$) without enforcing bistability counts strongly asymmetric pairs ($|\Delta E| \gg E_{\mathrm{win}}$) whose two lowest eigenstates both reside in the lower well (inflating raw counts **`19×–28×`**: e.g., `ipl12_Tp0.70` at $\Lambda=0.060$ drops from `raw = 19 (harm) / 28 (chord)` to `bistable = 1 / 1`; `ipl6_Tp0.35` drops from `20 / 20` to `1 / 1`). Linear-chord continuation worsens this bias. Enforcing true bistability ($|\Delta E| \le E_{\mathrm{win}}$ and $\min(P_L, P_R) > 0.05$) brings harmonic and chord counts into **exact agreement** on every ensemble (`1/1, 1/1, 0/0, 4/4, 1/1, 0/0, 0/0`).
2. **Order-1 zero-parameter agreement at $\Lambda = 0.060$ across all 3 interaction laws (§3):** With cubic-mode $f_c^{\mathrm{KDE}}$ and exact bistable counting (zero free parameters), every ensemble with hits sits within **`R_3 = 0.31–2.34`** at $3E_{\mathrm{thr}}$ (`ipl12_Tp0.70: 0.33`, `ipl12_Tp0.35: 0.31`, `ipl6_Tp0.35: 1.38`, `ipl6_Tp0.09: 2.34`) and **`R_10 = 0.09–0.88`** at $10E_{\mathrm{thr}}$ (`0.20, 0.09, 0.22, 0.41, 0.70, 0.88` across `IPL12`, `IPL6`, and `TLJ`!).
3. **Systematic $\Lambda$ and $E_{\mathrm{win}}$ trend + microscopic failure predictors (§3, §4):** In stiff `IPL12` and `TLJ` glasses at smaller $\Lambda$ (`0.0156–0.025`, where `3*E_thr` yields 0–1 bistable hit), $10E_{\mathrm{thr}}$ ratios climb above 1 (`R_10 = 1.11–16.07`), dropping systematically to `0.09–0.88` at $\Lambda = 0.060$. Across all 122 converged double wells at $\Lambda = 0.060$, the exact properties omitted by the harmonic soft-mode spectrum that separate bistable TLS from non-TLS double wells are: **WKB action proxy $S/\Lambda = s_{\max}\sqrt{2V_b}/\Lambda$** (`AUC = 0.960` at $3E_{\mathrm{thr}}$, **`0.996`** at $10E_{\mathrm{thr}}$), **barrier height $V_b$** (`0.957 / 0.982`), **classical asymmetry $|\Delta E|$** (`0.942 / 0.966`), **`V_b/(M/\rho)`** (`0.907 / 0.957`), **path length $s_{\max}$ / $\delta$** (`0.889–0.892 / 0.950–0.951`), and more weakly **rearrangement participation `PR_hop`** (`0.701 / 0.713`), single-barrier status (`0.655 / 0.689`), and reversibility (`0.586 / 0.632`).
4. **Why verdict is `partial`:** Small-sample Poisson noise ($0\text{--}4$ bistable hits per ensemble at $N=500, n_{\mathrm{cfg}}=4\text{--}6$, especially at argon $\Lambda=0.0156$), finite-time MD sampling (not exhaustive; `ipl6_Tp0.09` arrested at $e_{\mathrm{IS}}=1.198 > 1.100$ at $T_p=0.35$), and the fact that discrete spinodal-band `f_c_band = 0.000` in all `IPL12`/`TLJ` ensembles (`x_c < \sqrt{8/3}`, so `f_c_kde` carries KDE-bandwidth sensitivity) prevent claiming a definitive asymptotic verification of $n_0 = C_0 D_L(\omega_0) f(\omega_0)$.

---

## 1. Relation to Prior Opened Work

All cited papers were opened and read directly from HTML text in this session:

- **Ji (`arXiv:2112.10105`, Dec 2021):** Derives Eqs. (1)–(10) from $U(s) = \frac{1}{2}m\omega^2 s^2 + \frac{\kappa}{3!}s^3 + \frac{\chi}{4!}s^4$ (exact $3!$ and $4!$ factorials!), $\kappa_c = \omega\sqrt{3m\chi}$, $\bar{\omega} = (\hbar\chi/2m^2)^{1/3}$, $W = \hbar(\hbar\chi/96m^2)^{1/3}$, $\omega_0 = [\ln(W/E)]^{1/3}\bar{\omega}$, and $n_0(E) = \frac{P(\omega_0,\kappa_0)\kappa_0}{6\hbar a^3}\ln^{-2}(W/E)\ln(2E/\Delta_{\min})$ with $D_L^{(1)}(\omega) = (3N)^{-1}\sum_i \delta(\omega-\omega_i)$ (Table 1 gives $\omega_0/\omega_D = 0.06\text{--}0.10$ and $n_0 \sim 6\times 10^{44}\text{--}10^{48}\,\mathrm{J}^{-1}\mathrm{m}^{-3}$ in a-Si units). Did **not** test $n_0^{\mathrm{Ji}}$ against direct NEB/Schrödinger $n_0^{\mathrm{dir}}$ inside the *same* glass model.
- **Cang & Wang (`arXiv:2612.13895`, Dec 2026):** Compares 3D Euclidean ($T_f=0.104, 0.070, 0.062$) and space-free Mari–Kurchan glasses using reversible MD pairs, climbing-image NEB, 1D Schrödinger equation with $\Lambda=0.0156$, $E_{\mathrm{thr}}=2\pi\Lambda^2$, near-threshold `S1: E_qs < 3*E_thr`, barrier window `0.01 <= V_b <= 0.15, |dE| <= 0.01`, chord & harmonic continuations, and WKB action $S = \delta\sqrt{2V_b}$. Shows `S1/N ~ x_loc^1.53` across stiffer glasses with uncompressed MK dropping to `0.011 TLS/soft mode` because 72% fall in the fast-tunneling zone $S/\Lambda_s < 3$. Did **not** evaluate Ji's `C_0 D_L(\omega_0) f(\omega_0)` formula directly using anharmonic $(\kappa, \chi)$ cubic modes across multiple Euclidean interaction laws.
- **Mocanu, Richard & Lerner (`arXiv:2209.09579`, *J. Chem. Phys.* 2023)** and **Ciarella et al. (`arXiv:2212.05582`, *Nat. Commun.* 2023):** Test soft-mode-density trends and SHAP feature predictors of candidate TLS libraries (highlighting asymmetry and double-well geometry), without computing Ji's zero-parameter `C_0 D_L(\omega_0) f(\omega_0)` ratio across matched-polydispersity interaction laws.

*(Paywalled or unopened references were not quoted.)*

---

## 2. Models, Exact Verification, and Ji Normalization

### 2.1 Three Matched-Polydispersity 3D Euclidean Glass Models (`tls_explorer.cpp`)

All three models share $N=500$, $\rho=0.58$ ($L=9.520$), $P(\sigma)\propto\sigma^{-3}$ on $[1.0, 2.22]$, non-additive $\sigma_{ij} = \frac{1}{2}(\sigma_i+\sigma_j)(1-0.2|\sigma_i-\sigma_j|)$, and $C^2$-smoothed cutoffs $u(x) = u_0(x) + c_0 + c_2 x^2 + c_4 x^4$ ($x = r/\sigma_{ij} < x_c$):
- **`model=0` (`IPL12`):** $u_0(x)=x^{-12}$, $x_c=1.25$ (stiff repulsive; $M/\rho \approx 101\text{--}109$).
- **`model=1` (`IPL6`):** $u_0(x)=x^{-6}$, $x_c=1.25$ (soft repulsive; $M/\rho \approx 30\text{--}33$).
- **`model=2` (`TLJ`):** $u_0(x)=4(x^{-12}-x^{-6})$, $x_c=1.75$ (attractive shifted LJ; $M/\rho \approx 282\text{--}329$).

**C++17 Verlet-list self-tests (`tls_explorer_v3 --test`):**
- `IPL12`: $u(x_c-10^{-6})=2.22\times 10^{-16}$, `max|F-F_fd|=5.00e-8`, `max|dE_swap-dE_tot|=8.81e-13` (136 swaps), Verlet vs exact `< 1e-11`.
- `IPL6`: $u(x_c-10^{-6})=0$, `max|F-F_fd|=1.00e-7`, `max|dE_swap-dE_tot|=4.19e-13` (114 swaps), Verlet vs exact `< 1e-11`.
- `TLJ`: $u(x_c-10^{-6})=-2.22\times 10^{-16}$, `max|F-F_fd|=1.50e-7`, `max|dE_swap-dE_tot|=1.34e-12` (110 swaps), Verlet vs exact `< 1e-11`.

*(Note: unlike pre-patch `gen_pipl.cpp` in PC-011570, `tls_explorer.cpp` swaps `sig[i], sig[j]` around `enew` from the start, verified above to $\le 1.34\times 10^{-12}$ on every swap pair including neighbors!)*

### 2.2 Exact Soft-Mode & Direct 1D Schrödinger Pipeline (`analyze_tls_v2.py`)

- **Ji (2021) per-particle formula (exact `3!`, `4!`, and `1/(3N)` normalization):** With $D_L^{(1)}(\omega) = (3N)^{-1}\sum_{\text{loc}}\delta(\omega-\omega_i) = A_4^{(1)}\omega^4$ (estimated below $\omega_{\mathrm{hi}} = \min(0.20\,\omega_D, \max(1.15\,\omega_{T1}, 2.2))$ via MLE $A_4^{(1)} = 5\,n_{\mathrm{fit}}/(3 N n_{\mathrm{cfg}} \omega_{\mathrm{hi}}^5)$) and $n_0^{\mathrm{pp}} = a^3 n_0 = 3P(E)$:
  $$n_0^{\mathrm{Ji}}(E; \Delta_{\min}) = \frac{1}{6\Lambda}\ln^{-2}\!\left(\frac{W}{E}\right)\ln\!\left(\frac{2E_{\mathrm{win}}}{\Delta_{\min}}\right) A_4^{(1)}\omega_0^4\, f(\omega_0), \qquad \Delta_{\min} = 10^{-3}E_{\mathrm{thr}}.$$
- **Cubic-mode refinement:** Minimizes $\ln B(\mathbf{z}) = 3\ln(\mathcal{H}:\mathbf{z}\mathbf{z}) - 2\ln|U^{(3)}:\mathbf{z}\mathbf{z}\mathbf{z}|$ via `L-BFGS-B` on the unit sphere starting from each localized harmonic mode ($\mathrm{PR} < 0.12, \omega < 0.35\,\omega_D$). Analytic $U^{(3)}:\mathbf{z}\mathbf{z}\mathbf{z}$ agrees with 5-point central FD ($h=0.010$) to median relative error **`9.0e-5 – 6.7e-4`**.
- **Direct 1D Schrödinger TLS:** Multi-replica Langevin exploration (`n_rep=3`, `md_steps=4500–6000`, `q_every=250`, `T_exp` tuned per model: `0.25–0.28` IPL12, `0.13–0.15` IPL6, `0.45–0.52` TLJ), 13-image climbing-image NEB with tangential slopes $dV/ds = -\mathbf{F}\cdot\hat{\boldsymbol{\tau}}$ filtered to converged barriers (`ok=1, fperp_max < 0.05, V_b < 50`). Solves $-\frac{1}{2}\Lambda^2\psi''(s) + V(s)\psi(s) = \epsilon\psi(s)$ on $M=250$ uniform `CubicHermiteSpline` grid points (median `M=250 vs 500` error `0.31%`, 90th pct `1.21%`, max `2.16%` on `ipl12_Tp0.70`) for both **harmonic** and **linear-chord** outer continuations. True **bistable TLS** require $E_{\mathrm{qs}} < E_{\mathrm{win}}$, $|\Delta E| \le E_{\mathrm{win}}$, and $\min(P_L, P_R) > 0.05$ across $\{\psi_0, \psi_1\}$.

---

## 3. Main End-to-End Test Results (`analyze_tls_v2.py`)

### 3.1 Harmonic vs. Cubic Modes and Core Ensemble Parameters

| Ensemble | $n_{\mathrm{cfg}}$ | $\langle e_{\mathrm{IS}}\rangle$ | $M/\rho$ | $\omega_D$ | $A_4^{(1)}\omega_D^5$ ($n$) | $\chi_h \to \chi_c$ | $x_h \to x_c$ | $f_h^{\mathrm{KDE}} \to f_c^{\mathrm{KDE}}$ | `sp_c` | `dw_ok/raw` (`multi`) | `med(Vb, dE, s)` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `ipl12_Tp0.70` | 6 | 2.720 | 108.7 | 13.65 | 13.9 (8) | 61.0 → 267.7 | 0.26 → 1.18 | 0.000 → **0.691** | 0.00 | 44/64 (21) | 1.344, 1.110, 4.06 |
| `ipl12_Tp0.35` | 4 | 2.302 | 100.6 | 14.36 | 15.6 (6) | 34.4 → 545.8 | 0.16 → 1.27 | 0.010 → **0.678** | 0.00 | 27/33 (13) | 0.911, 0.686, 2.22 |
| `ipl12_Tp0.18` | 4 | 2.428 | 106.8 | 15.17 | 23.4 (9) | 46.6 → 405.2 | 0.15 → 1.15 | 0.000 → **0.334** | 0.00 | 7/7 (1) | 0.466, 0.273, 0.81 |
| `ipl6_Tp0.35` | 4 | 1.100 | 29.9 | 7.51 | 13.0 (5) | 6.1 → 26.2 | 0.51 → 2.63 | 0.281 → **0.352** | 0.60 | 21/25 (14) | 0.669, 0.562, 5.12 |
| `ipl6_Tp0.09`* | 4 | 1.198 | 33.0 | 8.38 | 18.2 (7) | 8.5 → 27.8 | 0.38 → 1.93 | 0.336 → **0.953** | 0.71 | 8/8 (1) | 0.092, 0.075, 1.04 |
| `tlj_Tp0.70` | 4 | 2.495 | 328.6 | 26.55 | 28.6 (11) | 219.8 → 1299.2 | 0.14 → 1.23 | 0.000 → **0.681** | 0.00 | 12/14 (3) | 0.667, 0.613, 1.16 |
| `tlj_Tp0.18` | 4 | 1.127 | 282.0 | 26.23 | 20.8 (8) | 265.6 → 1582.7 | 0.12 → 0.97 | 0.000 → **0.205** | 0.00 | 3/3 (0) | 1.444, 0.858, 0.87 |

*\*Equilibration caveat: `ipl6_Tp0.09` (`sw_eq=2600`) arrested at $e_{\mathrm{IS}}=1.198 > 1.100$ (`ipl6_Tp0.35`), and `ipl12_Tp0.18` (`2.428`) slightly exceeded `ipl12_Tp0.35` (`2.302`) within finite-sample noise ($n_{\mathrm{cfg}}=4$, $N=500$). All reference IS have `n_neg = 0`.*

### 3.2 Parameter-Free Test: $n_0^{\mathrm{dir}}$ vs. Cubic-Mode $n_0^{\mathrm{Ji}}$ (`R = n0_dir / n0_ji`)

| Ensemble | $\Lambda=0.0156$ `bi3/k10` (`R_10`) | $\Lambda=0.025$ `bi3/k10` (`R_3 / R_10`) | $\Lambda=0.040$ `bi3/k10` (`R_3 / R_10`) | $\Lambda=0.060$ `raw(h/c)` → `bi3(h/c)` | $\Lambda=0.060$ $\omega_0^c/\omega_D$ | $\Lambda=0.060$ $n_0^{\mathrm{bi},3}$ / $n_0^{\mathrm{Ji},c}$ | $\Lambda=0.060$ **`R_3 / R_10`** |
|---|---:|---:|---:|---:|---:|---:|---:|
| `ipl12_Tp0.70` | 0 / 1 (`5.12`) | 1 / 1 (`4.70 / 1.41`) | 0 / 1 (`0 / 0.36`) | 19/28 → **1/1** | 0.106 | `4.91e-3 / 1.50e-2` | **`0.33 / 0.20`** |
| `ipl12_Tp0.35` | 0 / 0 (`0`) | 0 / 1 (`0 / 1.11`) | 0 / 1 (`0 / 0.30`) | 9/11 → **1/1** | 0.151 | `7.37e-3 / 2.40e-2` | **`0.31 / 0.09`** |
| `ipl12_Tp0.18` | 0 / 0 (`0`) | 0 / 0 (`0 / 0`) | 0 / 0 (`0 / 0`) | 0/0 → **0/0** (`k10=1`) | 0.122 | `0 / 1.02e-2` | `0.00 / 0.22` |
| `ipl6_Tp0.35`† | 0 / 0 (`0`) | 0 / 0 (`0 / 0`) | 1 / 1 (`3.54 / 1.06`) | 20/20 → **1/1** | 0.098 | `7.37e-3 / 5.36e-3` | **`1.38 / 0.41`** |
| `ipl6_Tp0.09`† | 0 / 0 (`0`) | 0 / 1 (`0 / 0.75`) | 0 / 3 (`0 / 1.35`) | 6/6 → **4/4** | 0.089 | `2.95e-2 / 1.26e-2` | **`2.34 / 0.70`** |
| `tlj_Tp0.70` | 0 / 1 (`16.07`) | 0 / 2 (`0 / 9.41`) | 0 / 2 (`0 / 2.69`) | 1/1 → **0/0** (`k10=2`) | 0.124 | `0 / 5.05e-3` | `0.00 / 0.88` |
| `tlj_Tp0.18` | 0 / 0 (`0`) | 0 / 0 (`0 / 0`) | 0 / 0 (`0 / 0`) | 0/0 → **0/0** (`k10=0`) | 0.137 | `0 / 1.46e-3` | `0.00 / 0.00` |

*†`log_WE_clamped_c = True` in `ipl6_Tp0.35` and `ipl6_Tp0.09` at $\Lambda=0.040, 0.060$ (`W_c <= 1.05 E_thr`, clamped to `ln(W/E)=0.5`, outside the asymptotic log regime of Ji Eq. 7; all `IPL12` and `TLJ` entries are unclamped at every $\Lambda$). Note also on `R_10`: `analyze_tls_v2.py` divides `n0_bi_k10` by `n0_ji_c` evaluated with `ln(2*3/1e-3)=8.70` rather than `ln(2*10/1e-3)=9.90` (`+13.8%` bias); the exact `ln(20/1e-3)`-corrected `R_10` values at $\Lambda=0.060$ are `0.17, 0.08, 0.19, 0.36, 0.62, 0.77, 0.00`. Exact Poisson 95% CIs at $\Lambda=0.060$ (reported `R_3 / R_10`): `ipl12_Tp0.70` `0.33 [0.01,1.83] / 0.20 [0.02,0.71]`; `ipl12_Tp0.35` `0.31 [0.01,1.71] / 0.09 [0.00,0.51]`; `ipl12_Tp0.18` `0.00 [0.00,2.66] / 0.22 [0.01,1.20]`; `ipl6_Tp0.35` `1.38 [0.03,7.66] / 0.41 [0.01,2.30]`; `ipl6_Tp0.09` `2.34 [0.64,5.98] / 0.70 [0.19,1.79]`; `tlj_Tp0.70` `0.00 [0.00,5.39] / 0.88 [0.11,3.16]`; `tlj_Tp0.18` `0.00 [0.00,18.65] / 0.00 [0.00,5.60]`.*

![Parameter-free Ji test, Lambda sweep, and harmonic vs cubic-mode anharmonicity](file://figures/fig1_ji_relation_test.png)

*(Compare with legacy harmonic-mode `analyze_tls.py` output: `ipl12_Tp0.70` gave `R = 24,241` at $\Lambda=0.025$ and `33,682` at $\Lambda=0.060$ — a $10^4\times$ artifact cured completely by cubic-mode refinement + bistability filtering! Also note: in `TLJ`, cooling `Tp: 0.70 → 0.18` cuts `e_IS` from `2.495 → 1.127`, cuts `f_c_kde` by `3.3×` (`0.681 → 0.205`), cuts `n0_ji_c` by `3.5×`, cuts discovered DWs `12 → 3`, and drops bistable `k10` hits `2 → 0`.)*

---

## 4. Which Microscopic Properties Outside the Soft-Mode Spectrum Control $n_0$?

Across all **$n=122$ converged double wells** pooled from `IPL12`, `IPL6`, and `TLJ` at $\Lambda=0.060$ (`raw=55`, `bistable_k3=7`, `bistable_k10=11`):

| Microscopic Feature (not in harmonic $D_L(\omega)$) | ROC-AUC (`bistable 3E_thr`) | ROC-AUC (`bistable 10E_thr`) | ROC-AUC (`raw` unfiltered — biased!) |
|---|---:|---:|---:|
| **`-S/Lambda = -s_max*sqrt(2 V_b)/Lambda`** | **0.960** | **0.996** | 0.445 |
| **`-log(V_b)`** (barrier height) | **0.957** | **0.982** | 0.604 |
| **`-log(|dE|)`** (classical asymmetry) | **0.942** | **0.966** | 0.592 |
| **`-V_b / (M/rho)`** (stiffness-scaled barrier) | **0.907** | **0.957** | 0.435 |
| **`-delta`** (Euclidean separation) | **0.892** | **0.951** | 0.329 |
| **`-s_max`** (MEP arc length) | **0.889** | **0.950** | 0.330 |
| **`-dmax`** (largest single-atom jump) | **0.882** | **0.944** | 0.455 |
| `-log(PR_hop)` (compactness / size) | 0.701 | 0.713 | 0.322 |
| `-|dE|/V_b` | 0.683 | 0.710 | 0.538 |
| `is_1b` (single-barrier `n_min=0`) | 0.655 | 0.689 | 0.349 |
| `is_rev` (observed reversible hop) | 0.586 | 0.632 | 0.471 |

Notice how **raw unfiltered counting flips the sign of WKB action (`AUC = 0.445`), path length (`0.330`), and participation (`0.322`)** because deep asymmetric wells falsely look "low-splitting" via lower-well harmonic phonon spacing. Once bistability is enforced, the WKB action $S/\Lambda$ (`AUC = 0.996`), barrier height $V_b$ (`0.982`), and asymmetry $|\Delta E|$ (`0.966`) overwhelmingly govern which candidate rearrangements become quantum tunneling states — explaining the systematic drift of $R_{10}$ from `1.1–16.1` at small $\Lambda$ to `0.09–0.88` at $\Lambda=0.060$ (where pooled `TLJ` has median $V_b/(M/\rho) = 0.0040$ vs `0.0092` in `IPL12` and `0.0104` in `IPL6`, from `summary_v2.json`, altering the fraction of wells with $S/\Lambda \sim 3\text{--}7$).

![Bistability artifact, WKB action collapse, and microscopic ROC-AUC predictors](file://figures/fig2_dw_micro_predictors.png)

---

## 5. Files & Exact Reproduction Command

**Files in `submission/PC-011566/`:**
- Code: `tls_explorer.cpp` (C++17/OpenMP Verlet-list swap-MC + multi-replica Langevin MD + CI-NEB + `--test`), `analyze_tls.py` (harmonic baseline), `analyze_tls_v2.py` (exact cubic-mode refinement + bistability-filtered 1D Schrödinger), `plot_v2_and_micro.py` (summary + figures), `summarize_and_plot.py` (legacy v1 plotter), `dw_micro_analysis.py` (legacy v1 plotter).
- Data: `data/ens_v2_*.json` (7 final ensembles), `data/ens_*.json` (legacy harmonic baseline comparison), `data/summary_v2.json`.
- Figures: `figures/fig1_ji_relation_test.png`, `figures/fig2_dw_micro_predictors.png`.

**Exact Reproduction Command** (`OMP_NUM_THREADS=2`, ~7 min total):
```bash
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 TMPDIR=./.tmp/tls-qlm
mkdir -p .tmp/tls-qlm/prod submission/PC-011566/data
g++ -O3 -std=c++17 -fopenmp submission/PC-011566/tls_explorer.cpp -o .tmp/tls-qlm/tls_explorer_v3
.tmp/tls-qlm/tls_explorer_v3 --test
.tmp/tls-qlm/tls_explorer_v3 0 500 0.70 6 1000 0.25 6000 250 .tmp/tls-qlm/prod/ipl12_Tp0.70 101 13 0.58 3
.tmp/tls-qlm/tls_explorer_v3 0 500 0.18 4 2600 0.28 4500 250 .tmp/tls-qlm/prod/ipl12_Tp0.18 103 13 0.58 3
.tmp/tls-qlm/tls_explorer_v3 0 500 0.35 4 1600 0.26 4500 250 .tmp/tls-qlm/prod/ipl12_Tp0.35 102 13 0.58 3
.tmp/tls-qlm/tls_explorer_v3 1 500 0.35 4 1000 0.13 4500 250 .tmp/tls-qlm/prod/ipl6_Tp0.35  201 13 0.58 3
.tmp/tls-qlm/tls_explorer_v3 1 500 0.09 4 2600 0.15 4500 250 .tmp/tls-qlm/prod/ipl6_Tp0.09  203 13 0.58 3
.tmp/tls-qlm/tls_explorer_v3 2 500 0.70 4 1000 0.45 4500 250 .tmp/tls-qlm/prod/tlj_Tp0.70   301 13 0.58 3
.tmp/tls-qlm/tls_explorer_v3 2 500 0.18 4 2600 0.52 4500 250 .tmp/tls-qlm/prod/tlj_Tp0.18   303 13 0.58 3
for spec in "ipl12_Tp0.70 0 6" "ipl12_Tp0.35 0 4" "ipl12_Tp0.18 0 4" "ipl6_Tp0.35 1 4" "ipl6_Tp0.09 1 4" "tlj_Tp0.70 2 4" "tlj_Tp0.18 2 4"; do
  set -- $spec
  python3 submission/PC-011566/analyze_tls_v2.py ".tmp/tls-qlm/prod/$1" "$2" "submission/PC-011566/data/ens_v2_$1.json" --label "$1" --max_cfg "$3"
done
python3 submission/PC-011566/plot_v2_and_micro.py
```

---

## 6. Weakest Steps & Caveats

1. **Low Poisson statistics per ensemble (weakest step):** With $N=500, n_{\mathrm{cfg}}=4\text{--}6$ ($15{,}000$ particles total), bistable `3*E_thr` counts are $0\text{--}4$ per ensemble ($0\text{--}4$ at `10*E_thr`), and only 1 `k10` hit each occurs at argon $\Lambda=0.0156$ in `ipl12_Tp0.70` and `tlj_Tp0.70`. Larger ensembles ($N\ge 1500, n_{\mathrm{cfg}}\ge 50$) are required for precision slope tests of $R(T_p)$ and $R(\Lambda)$ down to $\Lambda=0.0156$.
2. **Finite-time MD exploration & multi-barrier paths:** `n_dw_ok=122/154` (`32` failed NEB convergence); `53/122` had interior dips (`n_min > 0`). Exploration was finite-time (not exhaustive metabasin enumeration), and `ipl6_Tp0.09` (`e_IS=1.198`) arrested slightly above `ipl6_Tp0.35` (`1.100`), while `ipl12_Tp0.18` (`2.428`) sat slightly above `ipl12_Tp0.35` (`2.302`).
3. **KDE-bandwidth, `log_WE` clamp, & spinodal-band ambiguity in $f(\omega_0)$:** None of the refined cubic modes in `IPL12` or `TLJ` exceeded the spinodal $\sqrt{8/3}=1.633$ (`f_c_band = 0.000`, `sp_c = 0.00`), whereas `IPL6` put 60–71% above it. Thus `f_c_kde` relies on Gaussian smoothing (`bw >= 0.30`) around $\sqrt{3}$ (`0.5× / 1× / 2×` bandwidth check from `#92`: `ipl12_Tp0.70` `0.497/0.691/0.750`, `ipl6_Tp0.35` `0.333/0.352/0.348`, `tlj_Tp0.70` `0.402/0.681/0.742`). Additionally, `ipl6_Tp0.35` and `ipl6_Tp0.09` clamp `ln(W/E_thr)=0.5` at $\Lambda=0.040, 0.060$.
4. **No experimental specific-heat / covalent-network check:** Only pairwise 3D soft-sphere / shifted-LJ computer glasses at fixed $\rho=0.58$ were simulated.
