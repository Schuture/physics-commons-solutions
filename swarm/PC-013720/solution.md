# PC-013720: Relativistic Inspiral Dephasing from a First-Order Hadron–Quark Interface Mode

## Verdict & Executive Summary

**Verdict: `partial result` — Using a consistent fully relativistic Lindblom–Detweiler + Mano–Suzuki–Takasugi (MST) EFT dynamical tidal response coupled to nonspinning effective-one-body (EOB) orbital dynamics with dynamical $f$-modes, the large ($\sim 0.1\text{--}13\;\mathrm{rad}$) hadron–quark interface-mode ($i$-mode / discontinuity $g$-mode) gravitational-wave (GW) phase shifts published by Pereira et al. (2025, arXiv:2504.16911) at small density jumps near the transition mass, at high stellar masses ($1.8\text{--}2.0\,M_\odot$), and at strong transitions in $1.4+1.4\,M_\odot$ binaries, as well as the large fluid-only shifts on polytrope+CSS surrogates of Miao, Zhou & Li (2024, arXiv:2305.08401), do NOT survive.** Comparing directly against Pereira et al.'s published Fig. 3 across all 21 models in full relativistic EOB (`fd=1, rtol=1e-10`), shifts are $1.21\times 10^5\times$ and $1.45\times 10^5\times$ smaller at $(1.4+1.4, n_q/n_h = 1.075, 1.10)$ ($4.01\times 10^{-5}, 9.11\times 10^{-5}\;\mathrm{rad/star}$ vs $4.87, 13.18\;\mathrm{rad}$), $2590\times$ and $98\times$ smaller at $n_q/n_h = 1.15, 1.30$ ($3.02\times 10^{-4}, 1.94\times 10^{-3}$ vs $0.781, 0.191\;\mathrm{rad}$), $3.5\text{--}6.3\times$ smaller per star at $n_q/n_h = 1.60\text{--}1.70$ ($0.0295\text{--}0.0478\;\mathrm{rad/star}$, or $0.0684\text{--}0.116\;\mathrm{rad}$ for two identical hybrid stars), $7.7\text{--}9.3\times$ smaller per star at $n_q/n_h = 1.80\text{--}1.90$ ($0.0614\text{--}0.0653\;\mathrm{rad/star}$ / $0.156\text{--}0.173\;\mathrm{rad}$ two-star as uncrossed smooth pre-resonant tails above $f_{\mathrm{ISCO}} = 1570\;\mathrm{Hz}$), $17\text{--}140\times$ smaller across all five $1.8+1.4\,M_\odot$ models ($\le 2.19\times 10^{-3}\;\mathrm{rad/star}$), and $437\text{--}8830\times$ smaller across all five $2.0+1.4\,M_\odot$ models ($\le 4.68\times 10^{-4}\;\mathrm{rad/star}$). Only near Pereira et al.'s sign-change dips at $(1.4+1.4, 1.20, 1.40, 1.50)$ ($2.05\times 10^{-4}, 1.62\times 10^{-3}, 1.00\times 10^{-2}\;\mathrm{rad}$ in Fig. 3) does our smooth monotonic $\Lambda_i$ give larger per-star shifts ($6.88\times 10^{-4}, 5.44\times 10^{-3}, 1.41\times 10^{-2}\;\mathrm{rad/star}$; $0.0311\;\mathrm{rad}$ two-star at $1.50$), which remain small and well below third-generation Fisher thresholds.

**Important scope narrowings and external-validation results:**
1. **Pereira et al. Fig. 2 small-jump overlaps are not reproduced on-pole**: Our exact standing-wave ($A_1 = 0$) evaluation of Pereira et al.'s Eq. (2) reproduces their Fig. 2 $f$-mode overlap $Q_f$ at $1.4\,M_\odot$ to $0.1\text{--}0.2\%$ and tracks their moderate/large-jump $g$-mode overlaps ($n_q/n_h \ge 1.5$) closely, but does **not** reproduce their small-jump $g$-mode overlaps (e.g., at $n_q/n_h = 1.10$ we find $Q_P = +0.0028, +0.0196, +0.0277$ at $1.4, 1.8, 2.0\,M_\odot$ vs Fig. 2 $-0.0826, +0.0025, +0.0104$). Accordingly, we make no claim to have proved how Pereira et al.'s code produced Fig. 2, drop all root-cause proof language, and measure all reductions directly against their digitized published Fig. 3 phase shifts rather than against Eq. (1) evaluated on our on-pole $Q_P$.
2. **Counsell et al. (2025, arXiv:2504.06181) EOS `500.dat` is removed from the claim that large published predictions do not survive**: Direct relativistic Cowling calculations on `500.dat` (the sole chiral-EFT hybrid EOS table released in `GRCowling`) show that it never produced a large ($\sim 0.1\text{--}1\;\mathrm{rad}$) shift in Counsell et al. — exact piecewise GR Cowling gives $|\Delta\Phi_{\mathrm{orb}}| = 3.47\times 10^{-3}\;\mathrm{rad}$ ($|\Delta\phi_{\mathrm{GW}}| = 6.95\times 10^{-3}\;\mathrm{rad}$) at $1.4\,M_\odot$, only $1.81\times$ above our full GR + EOB shift ($3.84\times 10^{-3}\;\mathrm{rad/star}$), while their unsplit `Interfaces` notebook yields $|\Delta\Phi_{\mathrm{orb}}| = 2.78\times 10^{-2}\;\mathrm{rad}$. The large-shift models in Counsell et al. Fig. 2 (e.g., model 964 at $|\Delta\Phi_{\mathrm{orb}}| \approx 0.36\;\mathrm{rad}$, whose tables are not publicly released) remain **open**.
3. **External validation of mode couplings passed to $<1\%$**: Matching Zhong et al.'s (2026, arXiv:2611.22417) hybrid stellar models ($K = 90.0\;\mathrm{km}^{1.8}$ for $\gamma = 1.9$, $K = 200.0\;\mathrm{km}^2$ for $\gamma = 2.0$; $R = 12.64\text{--}14.87\;\mathrm{km}$) and fixing a $\sqrt{2}$ transcription typo in `2611.22417` printed Eq. (14) ($4\pi$ vs $2\pi$ denominator with $|\mathcal{W}_a| = 2\gamma_a$, verified against Miao et al. `2506.23176` Eq. 27), our solver reproduces all 10 published models across $\Delta\varepsilon = 80\text{--}240\;\mathrm{MeV/fm}^3$ to **$0.00\text{--}0.003\%$ in $\operatorname{Re} f_i$, $0.46\text{--}0.90\%$ in $|\operatorname{Im} f_i|$, $0.23\text{--}0.44\%$ in $Q_{\mathrm{scatt}}$, $0.00\text{--}0.40\%$ in $\sqrt{\mathcal{A}_n}$, and $0.44\text{--}0.86\%$ in Fig. 5 phase shifts** (for $\gamma=2, \Delta\varepsilon=80$: $Q_{\mathrm{scatt}} = 1.238\times 10^{-3}$ vs published $1.242\times 10^{-3}$, $0.29\%$). Independent external checks also pass for the $\Gamma=2, K=100$ polytrope $f$-mode ($\Lambda_f/\Lambda_{\mathrm{stat}} = 0.9978$), Pereira et al. Fig. 4 QNM damping times ($0.3\text{--}17\%$ on 16 of 20 models spanning $16.5\;\mathrm{s}$ to $7.21\times 10^7\;\mathrm{s}$), and Gao & Steinhoff's (2026, arXiv:2611.14243) `DDLZ1_PT` EOB benchmark (`ad-pp = -11.097` vs `-11.2`, `fd-ad = -4.520` vs `-4.6`, `i-fd = -7.01e-3` vs `~-6e-3 rad`, $E_i = 3.72\times 10^{48}$ vs $3\times 10^{48}\;\mathrm{erg}$).

---

## 1. Theoretical Formulation & Implementation

All units inside the perturbation solver are geometric ($G = c = 1$, length in $\mathrm{km}$; $M_\odot = 1.476625038050125\;\mathrm{km} = 4.925490947641267\times 10^{-6}\;\mathrm{s}$).

### 1.1 Background TOV, Static Love Number, and Junction Conditions
We solve the TOV equations piecewise across every EOS derivative break and first-order discontinuity with `scipy.integrate.solve_ivp(..., method="DOP853")`, integrating $m(r), \nu(r), p(r)$ and the Hinderer metric logarithmic derivative $y_H(r)$ ($\ell = 2$). At a sharp first-order transition $r = R_{\mathrm{pt}}$ with $\varepsilon_- \to \varepsilon_+$ ($\Delta\varepsilon = \varepsilon_+ - \varepsilon_-$), $m, \nu, p$ are continuous and $y_H$ jumps by (Postnikov, Prakash & Lattimer 2010 Eq. 14 / Damour & Nagar 2009)
$$[y_H]_-^+ = -\frac{4\pi R_{\mathrm{pt}}^3 \Delta\varepsilon}{m_{\mathrm{pt}} + 4\pi R_{\mathrm{pt}}^3 p_t}.$$
For dynamic $\ell = 2$ perturbations ($e^{+i\omega t}$ convention), we integrate the 4-ODE Lindblom–Detweiler / Detweiler–Lindblom system $(H_1, K, W, Y)$ ($Y = e^{-\nu/2} X$, matching Gao & Steinhoff `2611.14243` Sec. II.B and correcting the $e^{-2\lambda}$ typo in `2305.08401` Eq. A10) from a 2-basis regular center expansion at $r_0$ to $R$. Across the slow-conversion hadron–quark interface ($[\Delta p]_-^+ = 0$), continuity gives $[H_1] = [K] = [W] = [Y] = 0$, while $V$ and $\delta p$ jump automatically via the algebraic relation for $V$ (equivalent to `2305.08401` Eq. A13 and `2504.16911` SM). Two linearly independent regular solutions are combined at the surface by $Y(R) = 0$.

### 1.2 Exterior Regge–Wheeler MST Matching, EFT Response $F_+(\omega)$, and Relativistic Cowling Solver
Surface $(H_1(R), K(R))$ are converted to Regge–Wheeler $(X(R), dX/dr_*(R))$ via the exact $\ell = 2$ Zerilli + Chandrasekhar transform (`code/tov_pert.py:surface_HK_to_RW`). Outside the star we match to the Mano–Suzuki–Takasugi (MST) Coulomb-function basis (`code/mst.py`, arbitrary-precision `mpmath`), reproducing `2611.14243` App. B (Wronskian relative error $W_{\mathrm{rel}} = 1.44\times 10^{-12}$ at $n_{\max} = 24, \mathrm{dps} = 70$). From the MST matching ratio $B_{\mathrm{in}} / B_{\mathrm{out}}$ (with $c_\ell = \mu_0$ convention of `2611.14243` Eq. 33) we extract the retarded EFT dynamical tidal response function $F_+(\omega)$ and expand around each isolated pole $\omega_\alpha$ via the 4-point Cauchy–Padé fit on $\tilde F(\omega) = F_+(\omega) - F_{\mathrm{reg}}(\omega)$ (`code/run_production_modes.py:extract_pole_cauchy`), avoiding catastrophic cancellation at ultra-narrow pole–zero dipoles ($\Delta f_{\mathrm{zero}} \approx 7\times 10^{-4}\;\mathrm{Hz}$ at $n_q/n_h = 1.10$). Mode deformability and effective coupling follow `2611.14243` Eq. (36):
$$\Lambda_\alpha = \frac{\lambda_\alpha}{M^5}, \qquad \hat I_\alpha = \omega_\alpha \sqrt{\frac{15 \Lambda_\alpha M^5}{4\pi M R^2}}.$$
For direct external cross-validation against `2611.22417` and `2506.23176`, we also compute:
- the exterior Zerilli QNM pole $\omega_R - i\gamma$ ($T_{\mathrm{QNM}} = 1/\gamma$) and scattering coupling $Q_{\mathrm{scatt}}$ using the exact $4\pi$ formula derived from `2611.22417` Eqs. (12)–(13) and `2506.23176` Eq. (27):
  $$Q_\alpha^{\mathrm{(scatt)}} = \left[\frac{[(2\ell+1)!!]^2}{4\pi}\,\frac{\ell(\ell-1)}{(\ell+1)(\ell+2)}\,\frac{|\mathcal{W}_\alpha|}{M R^{2\ell-2}\omega_{\alpha R}^{2\ell}}\right]^{1/2}, \qquad |\mathcal{W}_\alpha| = 2\gamma_\alpha,$$
  (i.e. $2\pi$ in the denominator when written in terms of $\gamma_\alpha$, and $4\pi$ when written in terms of $|\mathcal{W}_\alpha| = 2\gamma_\alpha$; see Sec. 1.3 and Sec. 3.2);
- the near-zone coupling $\sqrt{\mathcal{A}_n}$ (`2611.22417` App. C, with derivative step $\delta\omega = 10^{-7}\omega$ for narrow $i$-modes);
- an exact piecewise two-sided shooting relativistic Cowling solver (`code/cowling.py`) implementing Counsell et al. (`2504.06181`) Eqs. (4)–(6) with exact slow-conversion junction conditions $[\xi^r] = 0, [\Delta p] = 0$ at $R_{\mathrm{pt}}$;
- the fluid-only overlap integrals $Q_{\mathrm{Pereira}}$ (weight $e^{\lambda/2}$), $Q_{\mathrm{MZL}}$ (weight $e^{(\lambda-\nu)/2}$), and $Q_{\mathrm{Newt,GR}}$ (weight $\varepsilon$).

### 1.3 Normalization & Formula Reconciliation Across the 5 Source Papers
Evaluated at $M = 1.4\,M_\odot, R = 10\;\mathrm{km}, f = 1000\;\mathrm{Hz}, q = M'/M = 1, Q = 10^{-2}$ (`reproduce_summary.py`):
- **Counsell et al. (`2504.06181`) Eq. (6)** gives the **orbital** phase shift for one star, $\Delta\Phi_{\mathrm{orb}} = -(5\pi^2/2048)(R/M)^5 [2/(q(1+q))] (M/(R^3\omega^2)) Q^2 = -0.030035\;\mathrm{rad}$; multiplying by $2$ gives the **GW** phase shift $\Delta\phi_{\mathrm{GW}} = 2\Delta\Phi_{\mathrm{orb}} = -0.060070\;\mathrm{rad}$ with the exact mass-ratio factor $2/[q(1+q)]$.
- **Gao & Steinhoff (`2611.14243`) Eq. (76)** gives the **GW** phase shift $\Delta\phi_{\mathrm{GW}} = -(75\pi/2048)\Lambda_\alpha(X_1^2/X_2) = -0.060070\;\mathrm{rad}$ identically when $\hat I_\alpha = Q$ (since $\Lambda_\alpha = (4\pi/15)(R^2/(M^4\omega^2))\hat I_\alpha^2$ and $X_1^2/X_2 = 1/[q(1+q)]$).
- **Pereira et al. (`2504.16911`) Eq. (1)** prints the **GW** phase shift $-4\pi \times 4.8\times 10^{-3} \cdots = -0.060319\;\mathrm{rad}$ ($0.4\%$ rounding of $4.780\times 10^{-3}$), **but prints $2q/(1+q)$ instead of $2/[q(1+q)]$**. In addition, evaluating Eq. (1) on Pereira et al.'s own Fig. 2 $Q$ values yields numbers systematically $1.48\text{--}1.60\times$ larger than their plotted Fig. 3 curves across both $f$- and $g$-modes.
- **Zhong et al. (`2611.22417`) Eqs. (14) and (18)**:
  - Printed Eq. (14) writes $2\pi$ in the denominator alongside $|\mathcal{W}_a| = 2\gamma_a$, whereas equating Eqs. (12) and (13) (and matching Miao et al. `2506.23176` Eq. 27) requires $4\pi$ with $|\mathcal{W}_a|$ (a $\sqrt{2}$ transcription typo in printed Eq. 14 that is **not** present in their plotted Fig. 2 data; Sec. 3.2).
  - Eq. (18), $\delta\phi_a = -(5\pi^2/2048) Q_a^2 \omega_a^{-2} (R^2/M^4)[2q/(1+q)] = -0.030035\;\mathrm{rad}$ at $R=10\;\mathrm{km}$ (or $-0.04325\;\mathrm{rad}$ at $Q=10^{-3}, f=100\;\mathrm{Hz}, R=12\;\mathrm{km}$ vs printed $-0.043$), uses single-$m$ mode energy Eq. (13) rather than summing over $m = \pm 2$, making it numerically equal to $\Delta\Phi_{\mathrm{orb}} = \tfrac{1}{2}\Delta\phi_{\mathrm{GW}}$ per star (their Fig. 5 two-star sum $2\times\text{Eq. (18)}$ equals one star's GW shift), and also prints $2q/(1+q)$ instead of $2/[q(1+q)]$.
- **Miao, Zhou & Li (`2305.08401`) Eq. (3)** ($-0.12\,(Q/10^{-2})^2(600/f)^2 R_{12}^2 = -0.030000\;\mathrm{rad}$ at the benchmark point, or $-0.04320\;\mathrm{rad}$ at $Q=10^{-3}, f=100\;\mathrm{Hz}, R=12\;\mathrm{km}$): matches the same $-(5\pi^2/2048)$ prefactor ($\tfrac{1}{2}\Delta\phi_{\mathrm{GW}}$ per star) and also prints $2q/(1+q)$.
- **Mass-ratio factor discrepancy**: $2q/(1+q)$ vs exact $2/[q(1+q)]$ differs by $1.000\times$ at $1.4+1.4$, $1.653\times$ at $1.8+1.4$ ($q = 0.7778$), and $2.041\times$ at $2.0+1.4$ ($q = 0.7000$).
- **Relativistic gravitational tail in $Q_{\mathrm{scatt}}$**: With the exact $4\pi$ denominator in $Q_{\mathrm{scatt}}$, scattering waves propagating to/from null infinity carry the Schwarzschild Coulomb/tail factor $|T_{22}|^2 \simeq e^{2\pi M\omega}$, yielding
  $$\frac{Q_{\mathrm{scatt}}}{\hat I_\alpha} \simeq e^{\pi M \omega_\alpha}$$
  to $0.40\text{--}0.95\%$ across all 10 matched Zhong models ($828\text{--}1469\;\mathrm{Hz}$) and $0.19\%$ on the $\Gamma=2, K=100$ polytrope $f$-mode ($1583\;\mathrm{Hz}$). Thus $Q_{\mathrm{scatt}}$ exceeds the bare near-zone EFT coupling $\hat I_\alpha$ by $12\text{--}23\%$ (and $Q_{\mathrm{scatt}}^2$ by $26\text{--}52\%$) over $800\text{--}1500\;\mathrm{Hz}$.

### 1.4 Relativistic EOB Dynamical-Tide Evolution
We implement the full nonspinning EOB Hamiltonian with dynamical tides, exact analytical derivatives in `_mode_coeffs`, post-circular initial data, closed-form Fresnel driven–free mode separation, and factorized SEOBNRv1/v2 flux with 1PN tidal waveform multipliers $H_{22}^t, H_{21}^t, H_{33}^t, H_{31}^t$ (`code/eob_inspiral.py`), matching `2611.14243` Sec. IV & App. C verbatim. The gauge-invariant phase shift is $\Delta\phi_{\mathrm{GW}}(f) = 2[\phi_A(f) - \phi_B(f)]$ aligned at $f_{\mathrm{align}}$ (`2611.14243` Fig. 9); we also record the $(t_c, \phi_c)$-aligned SPA phase shift $\Delta\Psi_{\mathrm{SPA}}(f) = \Delta\phi_{\mathrm{GW}}(f) - 2\pi f[\Delta t(f) - \Delta t(f_{\mathrm{al}})]$ and the analytic Newtonian / 1.5PN formulas (`2611.14243` Eqs. 73–78).

---

## 2. EOS Models & Parameters

1. **SLy4 + Relativistic Polytrope + MIT/CSS (`PereiraHybridEOS`, `2504.16911`)**:
   - $n_b \le n_0 = 0.21\;\mathrm{fm}^{-3}$: tabulated SLy4 (`eos/sly4.dat`, Douchin & Haensel 2001, log-log PCHIP interpolation).
   - $n_0 < n_b \le n_1 = 0.335\;\mathrm{fm}^{-3}$: $p = \kappa_{\mathrm{ef}} n_b^\gamma$ with $\gamma = 4.5$, $\varepsilon = p/(\gamma-1) + n_b m_b$, matching $p, \mu$ at $n_0$.
   - $p > p_t = 6.71\times 10^{34}\;\mathrm{dyn/cm}^2$ (`pt_override_cgs=6.71e34` matching `2504.16911` text; auto-matched PCHIP gives $6.590\times 10^{34}$, Sec. 6.4): CSS $c_s^2 = 1$, $n_q/n_h \in [1.075, 1.90]$, $\Delta\varepsilon/\varepsilon_h = (1 + p_t/\varepsilon_h)(n_q/n_h - 1)$ ($0.084$ to $1.013$). $M_t = 1.320\,M_\odot$, $M_{\max} = 2.795 / 2.335 / 2.040\,M_\odot$ at $n_q/n_h = 1.1 / 1.5 / 1.9$.
2. **Counsell et al. (`2504.06181`) Chiral-EFT Table `500.dat`** (`eos/counsell_500.dat`, from `github.com/rcounsell/GRCowling`): 2100 rows, sharp PT at $p_t = 40.424\;\mathrm{MeV/fm}^3$, $\varepsilon: 444.17 \to 524.18\;\mathrm{MeV/fm}^3$ ($\Delta\varepsilon/\varepsilon_t = 0.180$), $M_t = 0.9192\,M_\odot$, $M_{\max} = 2.065\,M_\odot$.
3. **Zhong et al. (`2611.22417`) Polytrope + CSS (`EnergyPolytropeCSS`)**: $p = K\varepsilon^\gamma$, $\varepsilon_t = 400\;\mathrm{MeV/fm}^3$, $c_s^2 = 0.6$, $\Delta\varepsilon = 80, 120, 160, 200, 240\;\mathrm{MeV/fm}^3$. Matching their published hybrid radii ($12.6\text{--}14.4\;\mathrm{km}$ for $\gamma=2.0$) and Fig. 1(e,f)/Fig. 2(e,f) curves uniquely gives $K = 90.0\;\mathrm{km}^{1.8}$ ($\gamma = 1.9$, $R = 12.79\text{--}14.87\;\mathrm{km}$) and $K = 200.0\;\mathrm{km}^2$ ($\gamma = 2.0$, $R = 12.64\text{--}14.37\;\mathrm{km}$). (The earlier unmatched pure-polytrope $R=13, 14\;\mathrm{km}$ runs with $K = 76.30, 190.87$ are retained in `data/production_modes_v2.json` under `zhong_unmatched_R13_14` for traceability.)
4. **Miao, Zhou & Li (`2305.08401`) Surrogates (`EnergyPolytropeCSS`, $c_s^2 = 1$)**: Because raw `QMF` and `NL3omegarho` tables were unavailable publicly, we construct matched soft ($\gamma = 2.0, K_{\mathrm{km}} = 125.0$, pure $R \sim 12\;\mathrm{km}$) and stiff ($\gamma = 2.0, K_{\mathrm{km}} = 190.8685337972$, pure $R = 14\;\mathrm{km}$) polytrope + CSS $c_s^2 = 1$ surrogates spanning $(\varepsilon_t, \Delta\varepsilon) = (300, 40)$ to $(400, 160)\;\mathrm{MeV/fm}^3$.
5. **Validation Polytrope (`RestMassPolytrope`)**: $\Gamma = 2, K = 100$ ($G = c = M_\odot = 1$), $M = 1.4000\,M_\odot \to R = 14.1553\;\mathrm{km}, C = 0.146042, k_2 = 0.073912, \Lambda_{\mathrm{stat}} = 741.702$.

---

## 3. External Validation Benchmarks

### 3.1 Gao & Steinhoff (2026, `2611.14243`) $1.20 + 1.50\,M_\odot$ EOB ($52 \to 1336\;\mathrm{Hz}$)
Inputs: $f_f = (1552.7, 1695.7)\;\mathrm{Hz}$, $\Lambda_f = (1610, 405)$, $f_i = 804.0\;\mathrm{Hz}$, $\Lambda_i = 0.0957$ on the $1.50\,M_\odot$ star (`rtol = 1e-9, atol = 1e-11`).

| Comparison | 100 Hz | 400 Hz | 800 Hz | 1000 Hz | 1200 Hz | 1334 Hz | `2611.14243` Target |
|---|---:|---:|---:|---:|---:|---:|---:|
| `ad - pp` [rad] | `-0.083` | `-1.378` | `-5.013` | `-7.398` | `-9.724` | **`-11.097`** | `-11.2` |
| `fd - ad` [rad] | `-0.0005` | `-0.064` | `-1.047` | `-2.388` | `-3.812` | **`-4.520`** | `-4.6` |
| `i - fd` [rad] | `-7.0e-6` | `-1.36e-4` | `-2.05e-3` | `-5.46e-3` | `-6.85e-3` | **`-7.01e-3`** | `~ -6e-3` |
| `i - fad` [rad] | `-1.64e-4` | `-2.66e-4` | `-2.27e-3` | `-6.60e-3` | `-8.61e-3` | `-8.76e-3` | (adiab. $f$ ref.) |
| $\Delta\Psi_{\mathrm{SPA}}$ (`i-fd`) [rad] | `+2.0e-6` | `+1.03e-4` | `+6.87e-4` | `+1.78e-3` | `+3.40e-3` | `+4.53e-3` | — |

Final mode energy $E_i(1334\;\mathrm{Hz}) = 3.717\times 10^{48}\;\mathrm{erg}$ (vs `2611.14243` $\sim 3\times 10^{48}\;\mathrm{erg}$ and 1.5PN $2.852\times 10^{48}\;\mathrm{erg}$). Because this benchmark takes $(f_i, \Lambda_i)$ as inputs, we validate the mode-coupling solver itself externally in Sec. 3.2 and Sec. 3.3 below.

### 3.2 External Coupling Validation: Zhong et al. (2026, `2611.22417`) Matched Models ($M = 1.4\,M_\odot, \varepsilon_t = 400\;\mathrm{MeV/fm}^3, c_s^2 = 0.6$)

An earlier draft of this submission differed from Zhong et al. Fig. 2(e,f) by up to $4.2\times$ (at $\gamma = 2, \Delta\varepsilon = 80\;\mathrm{MeV/fm}^3$: $5.24\times 10^{-3}$ vs $1.24\times 10^{-3}$). We traced that difference cleanly to two independent factors:
1. **Unstated polytrope normalization $K$ ($\sim 3.0\times$)**: `2611.22417` does not quote $K$ for hybrid stars, giving only $R = 12.6\text{--}14.4\;\mathrm{km}$. Inverting their Fig. 1(e,f) and Fig. 2(e,f) curves recovers $K = 90.0\;\mathrm{km}^{1.8}$ ($\gamma = 1.9$, $R = 12.79\text{--}14.87\;\mathrm{km}$) and $K = 200.0\;\mathrm{km}^2$ ($\gamma = 2.0$, $R = 12.64\text{--}14.37\;\mathrm{km}$, matching $12.6\text{--}14.4\;\mathrm{km}$). Fixing $K$ from pure $R = 13, 14\;\mathrm{km}$ stars gave smaller hybrid stars ($11.20\text{--}13.71\;\mathrm{km}$) with larger quark cores ($R_q/R = 0.340$ vs $0.192$ at $\gamma = 2, \Delta\varepsilon = 80$), inflating couplings by $\sim 3.0\times$.
2. **Factor-of-$\sqrt{2}$ ($1.414\times$) typo in printed Eq. (14) of `2611.22417`**: Equating Eqs. (12) and (13) (matching Miao et al. `2506.23176` Eq. 27) gives $4\pi$ in the denominator of $Q_{\mathrm{scatt}}^2$ with $|\mathcal{W}_a| = 2\gamma_a$, whereas printed Eq. (14) wrote $2\pi$. Zhong et al.'s Fig. 2 plots the exact $4\pi$ formula. Fixing our `Q_scatt` reporting formula to $4\pi$ removes the spurious $\sqrt{2}$ (leaving $\Lambda_i$, $\hat I_i$, $T_{\mathrm{QNM}}$, and all EOB evolutions completely unchanged).

With both resolved (`code/run_revision_checks.py`, `data/revision_checks.json`), our solver reproduces all 10 published Zhong et al. models to **$0.00\text{--}0.90\%$** across every relativistic observable (published values extracted from the vector PDF paths of `qnm_frequencies_combined.pdf`, `qnm_couplings_combined.pdf`, and `phase_shift_density_jump_zoom.pdf`):

| $\gamma$ ($K$) | $\Delta\varepsilon$ | $R$ [km] | $R_q/R$ | $\operatorname{Re} f_i$ [Hz] (Pub.) | $|\operatorname{Im} f_i|$ [Hz] (Pub., err) | $\Lambda_i$ | $\hat I_i$ | $\sqrt{\mathcal{A}_n}$ (Pub., err) | $Q_{\mathrm{scatt}}$ (Pub., err) | $|Q_{\mathrm{Cow}}|$ (Pub.) | $Q_{\mathrm{sc}}/\hat I$ ($e^{\pi M\omega}$) | $2\times\text{Eq.(18)}$ (Fig. 5) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1.9 (`90`) | 80 | 14.873 | 0.221 | 834.36 (834.37) | `1.481e-6` (`1.488e-6`, 0.46%) | 0.1136 | `1.851e-3` | `1.847e-3` (`1.847e-3`, 0.00%) | `2.082e-3` (`2.086e-3`, 0.23%) | `2.058e-3` (`2.001e-3`) | 1.125 (1.120) | `8.271e-3` (`8.307e-3`) |
| 1.9 (`90`) | 120 | 14.574 | 0.285 | 1026.76 (1026.78) | `4.045e-5` (`4.069e-5`, 0.58%) | 0.8458 | `6.341e-3` | `6.326e-3` (`6.318e-3`, 0.14%) | `7.331e-3` (`7.353e-3`, 0.29%) | `6.936e-3` (`7.271e-3`) | 1.156 (1.150) | `6.504e-2` (—) |
| 1.9 (`90`) | 160 | 14.034 | 0.359 | 1194.88 (1194.88) | `4.042e-4` (`4.072e-4`, 0.74%) | 3.2415 | `1.500e-2` | `1.496e-2` (`1.492e-2`, 0.27%) | `1.777e-2` (`1.784e-2`, 0.37%) | `1.672e-2` (`1.768e-2`) | 1.185 (1.177) | `2.616e-1` (`2.635e-1`) |
| 1.9 (`90`) | 200 | 13.406 | 0.421 | 1340.96 (1340.95) | `1.548e-3` (`1.559e-3`, 0.73%) | 5.9544 | `2.389e-2` | `2.379e-2` (`2.371e-2`, 0.35%) | `2.890e-2` (`2.901e-2`, 0.38%) | `2.810e-2` (`2.855e-2`) | 1.210 (1.200) | `5.014e-1` (—) |
| 1.9 (`90`) | 240 | 12.787 | 0.470 | 1468.54 (1468.50) | `3.281e-3` (`3.305e-3`, 0.73%) | 7.0494 | `2.984e-2` | `2.967e-2` (`2.955e-2`, 0.40%) | `3.679e-2` (`3.692e-2`, 0.37%) | `3.756e-2` (`3.597e-2`) | 1.233 (1.221) | `6.162e-1` (`6.208e-1`) |
| 2.0 (`200`) | 80 | 14.368 | 0.192 | 827.52 (827.54) | `4.731e-7` (`4.759e-7`, 0.59%) | 0.0382 | `1.102e-3` | `1.099e-3` (`1.100e-3`, 0.07%) | `1.238e-3` (`1.242e-3`, 0.29%) | `1.236e-3` (`1.170e-3`) | 1.124 (1.119) | `2.775e-3` (`2.791e-3`) |
| 2.0 (`200`) | 120 | 14.203 | 0.248 | 1015.89 (1015.92) | `1.509e-5` (`1.520e-5`, 0.73%) | 0.3373 | `4.065e-3` | `4.055e-3` (`4.053e-3`, 0.05%) | `4.693e-3` (`4.710e-3`, 0.35%) | `4.438e-3` (`4.655e-3`) | 1.155 (1.148) | `2.586e-2` (—) |
| 2.0 (`200`) | 160 | 13.792 | 0.330 | 1185.36 (1185.38) | `2.462e-4` (`2.484e-4`, 0.90%) | 2.0765 | `1.212e-2` | `1.209e-2` (`1.207e-2`, 0.23%) | `1.434e-2` (`1.440e-2`, 0.44%) | `1.316e-2` (`1.439e-2`) | 1.183 (1.175) | `1.672e-1` (`1.686e-1`) |
| 2.0 (`200`) | 200 | 13.221 | 0.402 | 1336.14 (1336.13) | `1.312e-3` (`1.324e-3`, 0.90%) | 5.1649 | `2.248e-2` | `2.239e-2` (`2.232e-2`, 0.33%) | `2.718e-2` (`2.730e-2`, 0.43%) | `2.547e-2` (`2.709e-2`) | 1.209 (1.200) | `4.344e-1` (—) |
| 2.0 (`200`) | 240 | 12.635 | 0.459 | 1467.74 (1467.70) | `3.276e-3` (`3.304e-3`, 0.86%) | 7.0616 | `3.021e-2` | `3.004e-2` (`2.993e-2`, 0.39%) | `3.724e-2` (`3.740e-2`, 0.43%) | `3.663e-2` (`3.673e-2`) | 1.233 (1.221) | `6.173e-1` (`6.225e-1`) |

This validates our MST EFT coupling $\hat I_i$ (which agrees with Zhong et al.'s independent near-zone $\sqrt{\mathcal{A}_n}$ to $0.13\text{--}0.98\%$), our Zerilli QNM scattering coupling $Q_{\mathrm{scatt}}$ ($0.23\text{--}0.44\%$), and our piecewise relativistic Cowling solver $|Q_{\mathrm{Cow}}|$ ($0.3\text{--}8.5\%$ across $\Delta\varepsilon = 80\text{--}240$, consistent with minor differences in Cowling normalization conventions between `2504.06181` Eq. 5 and `2611.22417` Eq. 10).

In addition, we evolved all 6 Zhong et al. Fig. 5 models ($\Delta\varepsilon = 80, 160, 240\;\mathrm{MeV/fm}^3$) with full relativistic EOB orbital dynamics (`fd=1, 200 -> 1570 Hz, rtol=1e-10`; `data/revision_checks.json`, key `zhong_eob_fd1`), confirming $(\Lambda_i + \Lambda_f)/\Lambda_{\mathrm{stat}} = 1.0000\text{--}1.0001$ across all 6 models:
- $\gamma = 1.9$ ($K = 90$): full EOB 2-star shifts are `-7.97e-3` (`1-star: -3.99e-3`), `-9.63e-2` (`-4.82e-2`), and `-2.02e-1 rad` (`-1.01e-1`) at $\Delta\varepsilon = 80, 160, 240\;\mathrm{MeV/fm}^3$ — $1.04\times$, $2.74\times$, and $3.07\times$ below Zhong et al. Fig. 5 (`8.31e-3`, `2.64e-1`, `6.21e-1 rad`).
- $\gamma = 2.0$ ($K = 200$): full EOB 2-star shifts are `-2.90e-3` (`1-star: -1.45e-3`), `-5.98e-2` (`-2.99e-2`), and `-1.96e-1 rad` (`-9.82e-2`) at $\Delta\varepsilon = 80, 160, 240\;\mathrm{MeV/fm}^3$ — $0.96\times$, $2.82\times$, and $3.18\times$ below Fig. 5 (`2.79e-3`, `1.69e-1`, `6.23e-1 rad`), placing even the largest-jump Zhong et al. models further below 3G Fisher thresholds under consistent relativistic orbital dynamics.

### 3.3 Additional External Coupling Checks: Polytrope $f$-Mode & Pereira Fig. 4 Damping Times
- **Rest-mass polytrope $\Gamma = 2, K = 100$ ($M = 1.4\,M_\odot$)**: $R = 14.1553\;\mathrm{km}$, $C = 0.146042$, $k_2 = 0.073912$, $\Lambda_{\mathrm{stat}} = 741.702$. Our dynamic solver finds $f_f = 1583.25\;\mathrm{Hz}$, $T_{\mathrm{QNM}} = 0.2935\;\mathrm{s}$, $\Lambda_f = 740.08$ ($\Lambda_f / \Lambda_{\mathrm{stat}} = 0.9978$, confirming near-saturation of the static Love number by the $f$-mode), $\hat I_f = 0.2978$, $\sqrt{\mathcal{A}_n} = 0.2923$, and $Q_{\mathrm{scatt}} = 0.3701$ ($Q_{\mathrm{scatt}}/\hat I_f = 1.2429$ vs $e^{\pi M\omega} = 1.2405$, $0.19\%$).
- **Pereira et al. (2025) Fig. 4 QNM damping times $\tau_g$** (`Damping_n_jump.pdf`): Because $T_{\mathrm{QNM}} = 1/\gamma_i \propto \hat I_i^{-2} e^{-2\pi M\omega_i}$, matching Pereira et al.'s own independently computed QNM damping times directly validates our mode couplings on their exact EOS. Across the 20 models in Fig. 4 spanning 7 orders of magnitude ($16.5\;\mathrm{s}$ to $7.21\times 10^7\;\mathrm{s}$; Table 4.1), 16 of 20 agree to $0.3\text{--}17\%$ (e.g., $2.3\%$ at $(1.4, 1.50)$, $0.3\%$ at $(2.0, 1.50)$, $4.2\%$ at $(1.8, 1.30)$), three ultra-narrow tiny-jump models with $\tau \sim 10^7\;\mathrm{s}$ agree to $27\text{--}39\%$, and only the near-$M_{\max}$ endpoint $(2.0, 1.90)$ ($M_{\max} = 2.040\,M_\odot$) differs by $6.6\times$ ($2.77\times 10^4\;\mathrm{s}$ vs $1.84\times 10^5\;\mathrm{s}$, making our $\Lambda_i$ there larger and thus conservative).

---

## 4. Main Results: Relativistic Mode Spectra & Full EOB Phase Shifts

### 4.1 Pereira et al. (2025, `2504.16911`): Model-by-Model Comparison Against Published Figs. 2, 3, and 4
All runs use $p_t = 6.71\times 10^{34}\;\mathrm{dyn/cm}^2$, `loglog_pchip`, $c_s^2 = 1$, and fitted $\mu_0 R$ where listed in Sec. 6.5 ($0.3$ elsewhere). Published values of $Q_f$, $Q_g$, $-\Delta\phi_g$, and $\tau_g$ are extracted from the vector PDF paths of `2504.16911` `Overlap_jumps.pdf` (Fig. 2), `N_Cycles_new.pdf` (Fig. 3), and `Damping_n_jump.pdf` (Fig. 4). $f_{\mathrm{ISCO}}(M+1.4)$ is $1570\;\mathrm{Hz}$ ($1.4+1.4$), $1374\;\mathrm{Hz}$ ($1.8+1.4$), and $1293\;\mathrm{Hz}$ ($2.0+1.4$).

| $M$ | $n_q/n_h$ | $R$ [km] | $R_q/R$ | $f_i$ [Hz] | $T_{\mathrm{QNM}}$ [s] (Fig. 4) | $\Lambda_i$ | $\hat I_i$ | $Q_P$ on-pole (Fig. 2 $Q_g$) | Fig. 3 $|\Delta\phi_g|$ [rad] | `1.5PN` 1-star | **EOB `fd=1` 1-star (2-star)** | Fig. 3 / EOB 1-star |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1.4 | 1.075 | 12.806 | 0.245 | 502.42 | `4.20e8` (—) | `6.70e-4` | `9.94e-5` | `+2.65e-3` (—) | **`4.87e0`** | `-4.41e-5` | **`-4.01e-5`** | **`1.21e5x`** |
| 1.4 | 1.100 | 12.799 | 0.251 | 579.03 | `8.42e7` (`7.21e7`) | `1.40e-3` | `1.65e-4` | `+2.78e-3` (`-8.26e-2`) | **`1.32e1`** | `-9.08e-5` | **`-9.11e-5`** (`-1.80e-4`) | **`1.45e5x`** |
| 1.4 | 1.150 | 12.781 | 0.263 | 706.79 | `7.25e6` (`1.19e7`) | `4.73e-3` | `3.72e-4` | `+3.04e-3` (`-2.45e-2`) | **`7.81e-1`** | `-2.99e-4` | **`-3.02e-4`** | **`2.59e3x`** |
| 1.4 | 1.200 | 12.759 | 0.277 | 813.97 | `1.08e6` (`1.22e6`) | `1.32e-2` | `7.16e-4` | `+3.15e-3` (`+5.0e-4`) | `2.05e-4` | `-8.09e-4` | **`-6.88e-4`** | `0.30x` (dip) |
| 1.4 | 1.300 | 12.690 | 0.309 | 993.84 | `5.47e4` (`6.08e4`) | `7.46e-2` | `2.09e-3` | `+2.45e-3` (`-1.71e-2`) | **`1.91e-1`** | `-4.33e-3` | **`-1.94e-3`** (`-4.01e-3`) | **`98.3x`** |
| 1.4 | 1.400 | 12.577 | 0.348 | 1147.40 | `5.13e3` (`5.23e3`) | `0.3212` | `5.06e-3` | `-7.08e-4` (`+1.8e-3`) | `1.62e-3` | `-1.76e-2` | **`-5.44e-3`** (`-1.16e-2`) | `0.30x` (dip) |
| 1.4 | 1.500 | 12.404 | 0.391 | 1285.04 | `7.61e2` (`7.44e2`) | `1.052` | `1.04e-2` | `-8.05e-3` (`-5.2e-3`) | `1.00e-2` | `-5.42e-2` | **`-1.41e-2`** (`-3.11e-2`) | `0.71x` (dip) |
| 1.4 | 1.600 | 12.171 | 0.435 | 1410.08 | `1.75e2` (`1.65e2`) | `2.536` | `1.81e-2` | `-2.00e-2` (`-1.84e-2`) | **`1.03e-1`** | `-1.23e-1` | **`-2.95e-2`** (`-6.84e-2`) | **`3.48x`** |
| 1.4 | 1.700 | 11.894 | 0.475 | 1523.28 | `6.05e1` (`5.49e1`) | `4.462` | `2.65e-2` | `-3.40e-2` (`-3.49e-2`) | **`3.02e-1`** | `-2.03e-1` | **`-4.78e-2`** (`-1.16e-1`) | **`6.31x`** |
| 1.4 | 1.800 | 11.594 | 0.510 | 1625.55† | `2.93e1` (`2.64e1`) | `6.044` | `3.37e-2` | `-4.66e-2` (`-4.79e-2`) | **`4.71e-1`** | `-2.59e-1` | **`-6.14e-2`** (`-1.56e-1`) | **`7.68x`** |
| 1.4 | 1.900 | 11.287 | 0.541 | 1718.49† | `1.83e1` (`1.65e1`) | `6.670` | `3.87e-2` | `-5.47e-2` (`-5.90e-2`) | **`6.04e-1`** | `-2.69e-1` | **`-6.53e-2`** (`-1.73e-1`) | **`9.25x`** |
| 1.8 | 1.100 | 12.937 | 0.548 | 575.18 | `1.36e7` (`1.07e7`) | `2.45e-3` | `3.56e-4` | `+1.96e-2` (`+2.5e-3`) | `3.70e-3` | `-2.29e-4` | **`-2.13e-4`** | **`17.4x`** |
| 1.8 | 1.300 | 12.410 | 0.604 | 983.96 | `2.82e4` (`2.71e4`) | `4.02e-2` | `2.57e-3` | `+2.61e-2` (`+2.28e-2`) | **`1.01e-1`** | `-3.28e-3` | **`-1.69e-3`** | **`59.6x`** |
| 1.8 | 1.500 | 11.767 | 0.655 | 1251.62 | `2.58e3` (`2.36e3`) | `9.22e-2` | `5.28e-3` | `+3.05e-2` (`+3.23e-2`) | **`1.14e-1`** | `-6.56e-3` | **`-2.19e-3`** | **`51.9x`** |
| 1.8 | 1.700 | 11.085 | 0.699 | 1455.56† | `9.50e2` (`8.89e2`) | `9.52e-2` | `6.55e-3` | `+3.63e-2` (`+4.71e-2`) | **`1.58e-1`** | `-5.94e-3` | **`-1.81e-3`** | **`87.5x`** |
| 1.8 | 1.900 | 10.407 | 0.738 | 1620.08† | `7.71e2` (`7.32e2`) | `5.79e-2` | `6.06e-3` | `+4.51e-2` (`+5.22e-2`) | **`1.38e-1`** | `-3.18e-3` | **`-9.86e-4`** | **`140x`** |
| 2.0 | 1.100 | 12.997 | 0.626 | 562.63 | `3.44e7` (`2.49e7`) | `6.39e-4` | `2.19e-4` | `+2.77e-2` (`+1.04e-2`) | **`4.11e-2`** | `-6.94e-5` | **`-6.39e-5`** | **`643x`** |
| 2.0 | 1.300 | 12.323 | 0.678 | 956.62 | `8.40e4` (`9.85e4`) | `9.17e-3` | `1.48e-3` | `+3.85e-2` (`+4.08e-2`) | **`2.05e-1`** | `-8.61e-4` | **`-4.68e-4`** | **`437x`** |
| 2.0 | 1.500 | 11.564 | 0.726 | 1208.97 | `1.23e4` (`1.24e4`) | `1.34e-2` | `2.45e-3` | `+4.84e-2` (`+5.50e-2`) | **`2.07e-1`** | `-1.09e-3` | **`-3.90e-4`** | **`530x`** |
| 2.0 | 1.700 | 10.770 | 0.768 | 1397.60† | `8.59e3` (`9.40e3`) | `7.61e-3` | `2.26e-3` | `+5.98e-2` (`+6.77e-2`) | **`2.03e-1`** | `-5.47e-4` | **`-1.78e-4`** | **`1140x`** |
| 2.0 | 1.900 | 9.884 | 0.812 | 1547.45† | `2.77e4` (`1.84e5`) | `1.20e-3` | `1.08e-3` | `+7.47e-2` (`+8.46e-2`) | **`2.18e-1`** | `-7.59e-5` | **`-2.47e-5`** | **`8830x`** |

`†`Above Schwarzschild $f_{\mathrm{ISCO}}(M+1.4)$ (no resonance crossing; smooth pre-resonant tail only). Additional static/sum-rule columns ($\Lambda_{\mathrm{stat}}$, $f_f$, $(\Lambda_i+\Lambda_f)/\Lambda_{\mathrm{stat}}$, and $Q_{\mathrm{MZL}}$) are stored in `data/production_modes_v2.json` (at fitted $\mu_0 R$, $(\Lambda_i+\Lambda_f)/\Lambda_{\mathrm{stat}} = 1.0000\text{--}1.0019$, and $1.0107$ at $(2.0, 1.90)$ with $\mu_0 R = 1.497$).

**Reconciliation with Pereira et al. Fig. 2 ($Q_f$ and $Q_g$)**:
- For the $f$-mode at $1.4\,M_\odot$, our Eq. (2) evaluation reproduces Fig. 2 $Q_f$ to $0.1\text{--}0.2\%$ across all 10 jumps ($0.6167$ vs $0.6155$ at $1.10$; $0.5831$ vs $0.5820$ at $1.90$), confirming exact agreement on the $1.4\,M_\odot$ Eq. (2) definition. At $1.8$ and $2.0\,M_\odot$, Fig. 2's $Q_f$ exceeds our Eq. (2) value by the constant mass factor $\sqrt{M / 1.4\,M_\odot}$ to $<0.15\%$ across all jumps ($Q_f^{\mathrm{pub}}/Q_f^{\mathrm{ours}} = 1.132$ vs $\sqrt{1.8/1.4} = 1.1339$; $1.195$ vs $\sqrt{2.0/1.4} = 1.1952$).
- For the $g$-mode at moderate and large jumps ($n_q/n_h \ge 1.5$), our on-pole $Q_P$ tracks Fig. 2 closely across all three masses. **However, at small jumps ($n_q/n_h = 1.10$ for all three masses, and $1.15\text{--}1.40$ at $1.4\,M_\odot$), our exact on-pole $Q_P$ does not reproduce Fig. 2.** For this reason, all phase-shift reductions quoted above compare our consistent relativistic EOB results directly against Pereira et al.'s digitized Fig. 3 values (not against Eq. 1 evaluated on our on-pole $Q_P$).

### 4.2 Full Relativistic EOB Evolutions (`fd = 1, f_start = 200 Hz, rtol = 1e-10`)
One-star runs for `Pereira 1.4+1.4` pair the hybrid primary with a hadronic $1.4\,M_\odot$ companion ($f_f = 1663.6\;\mathrm{Hz}, \Lambda_f = 605.5$); `2-star` runs evolve two identical hybrid stars both carrying $i$-modes.

| Binary / Model | $f_i$ [Hz] | $\Lambda_i$ | `EOB fd=1` 1-star (`0.85 ISCO`) | `EOB f_ad` 1-star | `EOB fd=1` 2-star | $\Delta\Psi_{\mathrm{SPA}}$ (1-star) | `1.5PN` 1-star | `Newt` 1-star | $E_{\mathrm{mode}}$ [erg] | `fd=1 / 1.5PN` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| P `1.4+1.4, nq=1.075` | 502.4 | `6.70e-4` | `-4.01e-5` (`-4.21e-5`) | — | — | `+8.67e-5` | `-4.41e-5` | `-3.85e-5` | `6.75e45` | 0.909 |
| P `1.4+1.4, nq=1.10` | 579.0 | `1.40e-3` | `-9.11e-5` (`-8.69e-5`) | `-1.63e-4` | `-1.80e-4` | `+1.47e-4` | `-9.08e-5` | `-8.03e-5` | `1.41e46` | 1.004 |
| P `1.4+1.4, nq=1.15` | 706.8 | `4.73e-3` | `-3.02e-4` (`-3.03e-4`) | — | — | `+3.50e-4` | `-2.99e-4` | `-2.72e-4` | `6.55e46` | 1.008 |
| P `1.4+1.4, nq=1.20` | 814.0 | `1.32e-2` | `-6.88e-4` (`-6.76e-4`) | — | — | `+5.94e-4` | `-8.09e-4` | `-7.57e-4` | `3.84e47` | 0.850 |
| P `1.4+1.4, nq=1.30` | 993.8 | `7.46e-2` | `-1.94e-3` (`-1.80e-3`) | `-2.74e-3` | `-4.01e-3` | `+1.60e-3` | `-4.33e-3` | `-4.29e-3` | `3.19e48` | 0.449 |
| P `1.4+1.4, nq=1.40` | 1147.4 | `0.321` | `-5.44e-3` (`-4.92e-3`) | `-7.65e-3` | `-1.16e-2` | `+4.85e-3` | `-1.76e-2` | `-1.85e-2` | `1.01e49` | 0.309 |
| P `1.4+1.4, nq=1.50` | 1285.0 | `1.052` | `-1.41e-2` (`-1.26e-2`) | `-1.91e-2` | `-3.11e-2` | `+1.34e-2` | `-5.42e-2` | `-6.05e-2` | `2.45e49` | 0.259 |
| P `1.4+1.4, nq=1.60` | 1410.1 | `2.536` | `-2.95e-2` (`-2.63e-2`) | `-3.86e-2` | `-6.84e-2` | `+2.94e-2` | `-1.23e-1` | `-1.46e-1` | `4.62e49` | 0.240 |
| P `1.4+1.4, nq=1.70` | 1523.3 | `4.462` | `-4.78e-2` (`-4.24e-2`) | `-6.09e-2` | `-1.16e-1` | `+4.89e-2` | `-2.03e-1` | `-2.57e-1` | `6.70e49` | 0.235 |
| P `1.4+1.4, nq=1.80`† | 1625.6 | `6.044` | `-6.14e-2` (`-5.43e-2`) | — | `-1.56e-1` | `+6.38e-2` | `-2.59e-1` | `-3.48e-1` | `7.75e49` | 0.237 |
| P `1.4+1.4, nq=1.90`† | 1718.5 | `6.670` | `-6.53e-2` (`-5.77e-2`) | `-8.06e-2` | `-1.73e-1` | `+6.86e-2` | `-2.69e-1` | `-3.84e-1` | `7.51e49` | 0.243 |
| P `1.8+1.4, nq=1.10` | 575.2 | `2.45e-3` | `-2.13e-4` (`-2.03e-4`) | — | — | — | `-2.29e-4` | `-2.04e-4` | — | 0.927 |
| P `1.8+1.4, nq=1.30` | 984.0 | `4.02e-2` | `-1.69e-3` (`-1.41e-3`) | — | — | `+1.10e-3` | `-3.28e-3` | `-3.35e-3` | — | 0.517 |
| P `1.8+1.4, nq=1.50` | 1251.6 | `9.22e-2` | `-2.19e-3` (`-1.77e-3`) | — | — | — | `-6.56e-3` | `-7.67e-3` | — | 0.335 |
| P `1.8+1.4, nq=1.70`† | 1455.6 | `9.52e-2` | `-1.81e-3` (`-1.48e-3`) | — | — | `+1.52e-3` | `-5.94e-3` | `-7.92e-3` | — | 0.305 |
| P `1.8+1.4, nq=1.90`† | 1620.1 | `5.79e-2` | `-9.86e-4` (`-8.11e-4`) | — | — | — | `-3.18e-3` | `-4.81e-3` | — | 0.310 |
| P `2.0+1.4, nq=1.10` | 562.6 | `6.39e-4` | `-6.39e-5` (`-6.07e-5`) | — | — | — | `-6.94e-5` | `-6.18e-5` | — | 0.921 |
| P `2.0+1.4, nq=1.30` | 956.6 | `9.17e-3` | `-4.68e-4` (`-3.71e-4`) | — | — | `+2.83e-4` | `-8.61e-4` | `-8.87e-4` | — | 0.543 |
| P `2.0+1.4, nq=1.50` | 1209.0 | `1.34e-2` | `-3.90e-4` (`-3.03e-4`) | — | — | — | `-1.09e-3` | `-1.29e-3` | — | 0.357 |
| P `2.0+1.4, nq=1.70`† | 1397.6 | `7.61e-3` | `-1.78e-4` (`-1.41e-4`) | — | — | `+1.39e-4` | `-5.47e-4` | `-7.36e-4` | — | 0.325 |
| P `2.0+1.4, nq=1.90`† | 1547.5 | `1.20e-3` | `-2.47e-5` (`-2.01e-5`) | — | — | — | `-7.59e-5` | `-1.16e-4` | — | 0.326 |
| C500 `1.2+1.2` | 896.3 | `1.86e-1` | `-1.18e-2` | — | `-2.36e-2` | `+1.13e-2` | `-1.16e-2` | — | — | 1.019 |
| C500 `1.4+1.4` | 875.1 | `6.04e-2` | `-3.84e-3` | — | `-7.67e-3` | `+2.70e-3` | `-3.65e-3` | — | — | 1.052 |
| C500 `1.6+1.6` | 844.3 | `1.42e-2` | `-8.33e-4` | — | `-1.67e-3` | `+4.78e-4` | `-8.31e-4` | — | — | 1.002 |
| C500 `1.8+1.8` | 807.9 | `2.18e-3` | `-1.14e-4` | — | `-2.27e-4` | `+5.90e-5` | `-1.25e-4` | — | — | 0.913 |
| C500 `2.0+2.0` | 766.1 | `7.32e-5` | `-3.30e-6` | — | `-6.80e-6` | `+1.60e-6` | `-4.09e-6` | — | — | 0.807 |
| MZL-surr `(300, 40)` | 567.8 | `7.63e-2` | `-4.85e-3` | — | `-9.70e-3` | `+8.42e-3` | `-4.98e-3` | — | — | 0.976 |
| MZL-surr `(400, 160)` | 1116.3 | `0.185` | `-6.43e-3` | — | `-1.29e-2` | `+3.84e-3` | `-1.02e-2` | — | — | 0.628 |
| MZL-stiff `(300, 100)` | 958.6 | `1.694` | `-5.18e-2` | — | `-1.03e-1` | — | `-9.95e-2` | — | — | 0.521 |
| MZL-stiff `(400, 160)` | 1188.3 | `2.053` | `-3.70e-2` | — | `-7.39e-2` | — | `-1.10e-1` | — | — | 0.335 |

`†`Above Schwarzschild $f_{\mathrm{ISCO}}$ (no resonance crossing; smooth pre-resonant tail only, largely degenerate with static $\tilde\Lambda$).

### 4.3 Counsell et al. (`2504.06181`) EOS `500.dat`: Relativistic Cowling vs Full GR + EOB Benchmark
Because `500.dat` ($p_t = 40.424\;\mathrm{MeV/fm}^3$, $\varepsilon: 444.17 \to 524.18\;\mathrm{MeV/fm}^3$, $\Delta\varepsilon/\varepsilon_t = 0.180$, $M_t = 0.9192\,M_\odot$, $M_{\max} = 2.065\,M_\odot$) is a very compact star ($R = 10.729\;\mathrm{km}$ at $1.4\,M_\odot$) with a modest jump, we compute its relativistic Cowling overlap and phase shift directly via exact piecewise two-sided shooting (`code/cowling.py`, Counsell et al. Eqs. 4–6) alongside our full GR + EOB results:

| $M$ [$M_\odot$] | $R$ [km] | $R_q/R$ | Cowling $f_i$ [Hz] | Cowling $Q_{\mathrm{Cow}}$ | Cowling $|\Delta\Phi_{\mathrm{orb}}|$ (Eq. 6) | Cowling $|\Delta\phi_{\mathrm{GW}}|$ ($2\times$Eq. 6) | Full GR $f_i$ [Hz] | $\Lambda_i$ | $\hat I_i$ | $Q_{\mathrm{scatt}}$ ($4\pi$) | Full GR `1.5PN` | **Full GR EOB `fd=1` 1-star** | Cowling / EOB |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1.2 | 10.896 | 0.510 | 893.74 | `-3.28e-3` | `8.92e-3` | `1.78e-2` | 896.26 | `1.86e-1` | `2.55e-3` | `2.84e-3` | `-1.16e-2` | **`-1.18e-2`** | `1.51x` |
| 1.4 | 10.729 | 0.622 | 861.80 | `-2.73e-3` | `3.47e-3` | `6.95e-3` | 875.11 | `6.04e-2` | `1.97e-3` | `2.23e-3` | `-3.65e-3` | **`-3.84e-3`** | `1.81x` |
| 1.6 | 10.577 | 0.703 | 825.08 | `-1.72e-3` | `8.53e-4` | `1.71e-3` | 844.34 | `1.42e-2` | `1.21e-3` | `1.39e-3` | `-8.31e-4` | **`-8.33e-4`** | `2.05x` |
| 1.8 | 10.381 | 0.768 | 785.67 | `-7.28e-4` | `1.02e-4` | `2.03e-4` | 807.88 | `2.18e-3` | `5.91e-4` | `6.87e-4` | `-1.25e-4` | **`-1.14e-4`** | `1.79x` |
| 2.0 | 10.013 | 0.828 | 743.43 | `+1.07e-4` | `1.51e-6` | `3.02e-6` | 766.14 | `7.32e-5` | `1.31e-4` | `1.53e-4` | `-4.09e-6` | **`-3.30e-6`** | `0.91x` |

For completeness, running Counsell et al.'s released unsplit notebook (`GRCowling/Notebooks/Interfaces` at $\varepsilon_c = 9.2565466\times 10^{-4}\;\mathrm{km}^{-2}$, $M = 1.4000\,M_\odot, R = 10.724\;\mathrm{km}$) yields $f_i = 769.52\;\mathrm{Hz}$, $|\tilde Q| = 6.91\times 10^{-3}$, $|\Delta\Phi_{\mathrm{orb}}| = 2.78\times 10^{-2}\;\mathrm{rad}$ ($|\Delta\phi_{\mathrm{GW}}| = 5.56\times 10^{-2}\;\mathrm{rad}$), which is higher than exact piecewise Cowling (due to unsplit finite-difference smearing across $R_{\mathrm{pt}}$ and an extra $e^\lambda$ / missing $r^2$ factor in `A2` of `ModeSolver.py`) yet still well below $0.1\text{--}1\;\mathrm{rad}$. **Thus EOS `500.dat` never had a large ($\sim 0.1\text{--}2.4\;\mathrm{rad}$) shift in Counsell et al.** Those large Fig. 2 predictions come from larger-radius, larger-jump models in the 2000-EOS ensemble (such as model 964 at $f = 710\;\mathrm{Hz}, |\Delta\Phi_{\mathrm{orb}}| = 0.36\;\mathrm{rad}, \Delta\varepsilon/\varepsilon_i \approx 0.43$), whose EOS tables are not included in `GRCowling`. Accordingly, we **exclude EOS `500.dat` from the claim that large published predictions do not survive**, retaining it strictly as a Cowling-vs-full-GR benchmark showing a modest $1.5\text{--}2.0\times$ reduction from exact Cowling to full GR + EOB across $1.2\text{--}1.8\,M_\odot$ (and both $\sim 3\times 10^{-6}\;\mathrm{rad}$ near the Cowling sign change at $2.0\,M_\odot$).

### 4.4 Miao, Zhou & Li (`2305.08401`) CSS $c_s^2 = 1$ Surrogates ($M = 1.4\,M_\odot$)

| Surrogate | $(\varepsilon_t, \Delta\varepsilon)$ [MeV/fm$^3$] | $R$ [km] | $R_q/R$ | $f_i$ [Hz] | $\Lambda_i$ | $\hat I_i$ | $\sqrt{\mathcal{A}_n}$ | $Q_{\mathrm{scatt}}$ ($4\pi$) | $Q_{\mathrm{MZL}}$ | `1.5PN` | `MZL Eq.(3)` on $Q_{\mathrm{MZL}}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| soft $R\sim 12$ | `(300, 40)` | 12.272 | 0.692 | 567.85 | `7.63e-2` | `1.25e-3` | `1.32e-3` | `1.36e-3` | `+3.89e-2` | `-4.98e-3` | `-2.117` |
| soft $R\sim 12$ | `(300, 100)` | 11.629 | 0.721 | 869.41 | `0.194` | `3.22e-3` | `3.21e-3` | `3.64e-3` | `+4.36e-2` | `-1.17e-2` | `-1.018` |
| soft $R\sim 12$ | `(350, 150)` | 10.926 | 0.713 | 1065.53 | `0.206` | `4.34e-3` | `4.31e-3` | `5.05e-3` | `+5.08e-2` | `-1.17e-2` | `-0.814` |
| soft $R\sim 12$ | `(400, 80)` | 11.290 | 0.657 | 812.17 | `0.101` | `2.23e-3` | `2.22e-3` | `2.50e-3` | `+4.81e-2` | `-6.18e-3` | `-1.344` |
| soft $R\sim 12$ | `(400, 160)` | 10.672 | 0.691 | 1116.27 | `0.185` | `4.40e-3` | `4.38e-3` | `5.16e-3` | `+5.52e-2` | `-1.02e-2` | `-0.837` |
| stiff $R=14$ | `(300, 40)` | 14.091 | 0.473 | 617.37 | `0.335` | `2.48e-3` | `2.51e-3` | `2.71e-3` | `+2.26e-2` | `-2.16e-2` | `-0.800` |
| stiff $R=14$ | `(300, 100)` | 13.464 | 0.525 | 958.56 | `1.694` | `9.07e-3` | `9.04e-3` | `1.04e-2` | `+2.21e-2` | `-9.95e-2` | `-0.290` |
| stiff $R=14$ | `(400, 160)` | 13.122 | 0.419 | 1188.29 | `2.053` | `1.27e-2` | `1.26e-2` | `1.50e-2` | `+8.05e-3` | `-1.10e-1` | `-0.024` |

On the soft `(300, 40)` surrogate, $Q_{\mathrm{MZL}} = +0.0389$ mirrors `2305.08401` Table 1 ($0.0345$), whereas the true relativistic coupling $\hat I_i = 1.251\times 10^{-3}$ is $31\times$ smaller, giving full EOB `-4.85e-3 rad/star` (`-9.70e-3` two-star) vs `-2.12 rad` from MZL Eq. (3) on $Q_{\mathrm{MZL}}$ ($436\times$ larger). On the stiff $R = 14\;\mathrm{km}$ surrogates `(300, 100)` and `(400, 160)`, full relativistic EOB (`fd=1, 200 -> 1570 Hz`) suppresses `1.5PN` (`-0.0995, -0.110 rad/star`) down to `-5.18e-2` (`-0.103` two-star) and `-3.70e-2 rad/star` (`-7.39e-2` two-star), both well below CE Fisher thresholds (`~0.43` and `>1 rad`).

### 4.5 Comparison Against Published 3G Fisher Detection Thresholds
From `2305.08401` Table 2 ($1.4+1.4\,M_\odot, D_L = 100\;\mathrm{Mpc}$) and `2611.22417` Fig. 5 (`phase_shift_density_jump_zoom.pdf`):
- At $f = 500\text{--}580\;\mathrm{Hz}$: ET-D $\sim 0.20\;\mathrm{rad}$, CE $\sim 0.13\;\mathrm{rad}$ — vs our $1.80\times 10^{-4}\;\mathrm{rad}$ (`Pereira 1.10` 2-star) and $9.70\times 10^{-3}\;\mathrm{rad}$ (`MZL soft 300,40` 2-star), $13\text{--}700\times$ below CE.
- At $f = 1000\;\mathrm{Hz}$: ET-D $\sim 0.66\;\mathrm{rad}$, CE $\sim 0.43\;\mathrm{rad}$ — vs our $\sim 3.9\times 10^{-3}\;\mathrm{rad}$ (`Pereira 1.30` 2-star) and $7.67\times 10^{-3}\;\mathrm{rad}$ (`C500 1.4+1.4` 2-star), $55\text{--}110\times$ below CE.
- At $f = 1285\text{--}1523\;\mathrm{Hz}$: `2611.22417` Fig. 5 gives CE $\sim 2\text{--}15\;\mathrm{rad}$ at $100\;\mathrm{Mpc}$ ($\sim 0.8\text{--}6\;\mathrm{rad}$ scaled to $40\;\mathrm{Mpc}$) — vs our full EOB 2-star $0.031\text{--}0.116\;\mathrm{rad}$ (`Pereira 1.50–1.70`), $\sim 50\text{--}130\times$ below CE at $100\;\mathrm{Mpc}$ ($\sim 20\text{--}50\times$ below CE at $40\;\mathrm{Mpc}$).

---

## 5. Diagnostics of the Fluid-Only Overlap Integral: Non-Orthogonality and Detuning Sensitivity

Because our exact on-pole $Q_P$ does not reproduce Pereira et al.'s small-jump Fig. 2 values (Sec. 4.1), we do **not** claim to prove how their numerical pipeline generated Fig. 2. Instead, we document two quantitative pathologies inherent to evaluating fluid-only relativistic overlap integrals ($Q_P$ and $Q_{\mathrm{MZL}}$) on full-GR eigenfunctions:

### 5.1 Fluid-Only Inner-Product Non-Orthogonality ($f$-Mode Contamination)
Omitting the metric-perturbation terms of the full relativistic symplectic product makes the $i$-mode and $f$-mode non-orthogonal under the fluid-only inner products used in $Q_P$ and $Q_{\mathrm{MZL}}$, yielding nonzero $\langle \xi_i | \xi_f \rangle$ up to $+0.021$ at $1.4\,M_\odot$ and $+0.106$ at $2.0\,M_\odot$:

| Model | True $\hat I_i$ | $\langle i|f\rangle_P$ | $Q_P$ (on-pole) | $\langle i|f\rangle_P Q_f$ | $\langle i|f\rangle_{\mathrm{MZL}}$ | $Q_{\mathrm{MZL}}$ | $\langle i|f\rangle_{\mathrm{MZL}} Q_f$ | $\langle i|f\rangle_{\mathrm{Newt}}$ | $Q_{\mathrm{Newt}}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Pereira `(1.4, 1.10)` | `1.65e-4` | `+3.18e-3` | `+2.72e-3` | **`+1.96e-3`** | `+7.13e-3` | `+6.27e-3` | **`+5.04e-3`** | `-4.34e-3` | `+4.28e-3` |
| Pereira `(1.4, 1.50)` | `1.04e-2` | `+2.70e-3` | `-8.05e-3` | `+1.63e-3` | `+2.12e-2` | `+3.90e-3` | **`+1.48e-2`** | `-8.66e-3` | `-4.95e-4` |
| Pereira `(2.0, 1.90)` | `1.08e-3` | `+1.68e-2` | `+7.47e-2` | `+1.10e-2` | **`+1.06e-1`** | `+1.97e-1` | **`+1.00e-1`** | `-8.22e-2` | `+6.74e-2` |
| MZL soft `(300, 40)` | `1.25e-3` | `+2.05e-2` | `+1.65e-2` | **`+1.26e-2`** | `+4.63e-2` | `+3.89e-2` | **`+3.28e-2`** | `-3.52e-2` | `+2.42e-2` |

Because $\langle i|f\rangle_P$ and $\langle i|f\rangle_{\mathrm{MZL}}$ are positive while the physical $i$-mode coupling has opposite sign to the $f$-mode, this leakage alone produces a positive offset that accounts for $72\text{--}84\%$ of our on-pole $Q_P$ and $Q_{\mathrm{MZL}}$ on weak $1.4\,M_\odot$ modes (exceeding true $\hat I_i$ by $16\text{--}180\times$ at high compactness) and cancels the negative coupling near $n_q/n_h \approx 1.38$ at $1.4\,M_\odot$.

### 5.2 Detuning Sensitivity of $Q_P$ Around Ultra-Narrow Small-Jump Poles ($n_q/n_h = 1.10$)
For `Pereira (1.4, 1.10)` ($f_i = 579.026\;\mathrm{Hz}$, $T_{\mathrm{QNM}} = 8.42\times 10^7\;\mathrm{s}$), the pole-to-zero spacing is only $\Delta f_{\mathrm{zero}} \approx f_i \Lambda_i / (2\Lambda_f) \approx 7\times 10^{-4}\;\mathrm{Hz}$. Evaluating the interior eigenfunction off the exact pole mixes in a large exterior-driven $f$-mode/tidal component, giving slope $dQ_P/df \approx +0.64\;\mathrm{Hz}^{-1}$ at $1.4\,M_\odot$ ($+0.22\;\mathrm{Hz}^{-1}$ at $1.8\,M_\odot$, $+0.30\;\mathrm{Hz}^{-1}$ at $2.0\,M_\odot$):

| Model ($f_i$ [Hz]) | $\Delta f = f - f_i$ [Hz] | `Q_P` | $W(12\;\mathrm{km})$ | $H_0(12\;\mathrm{km})$ | $H_0(R)$ | Integrand $(10.5\;\mathrm{km})$ |
|---|---:|---:|---:|---:|---:|---:|
| `M=1.4, nq=1.10` (`579.03`) | `0.000` (on-pole) | `+0.00278` | `-0.009` | `+0.00000` | `+0.00000` | `-2.20` |
| `M=1.4, nq=1.10` | `-0.050` | `-0.02947` | `-0.175` | `+0.00045` | `+0.00039` | `-5.14` |
| `M=1.4, nq=1.10` | `-0.100` | `-0.06145` | `-0.340` | `+0.00089` | `+0.00078` | `-8.05` |
| `M=1.4, nq=1.10` | `-0.130` | `-0.08040` | `-0.438` | `+0.00115` | `+0.00100` | `-9.77` |
| `M=1.4, nq=1.10` | `-0.140` | `-0.08667` | `-0.470` | `+0.00124` | `+0.00108` | `-10.34` |
| `M=1.8, nq=1.10` (`575.18`) | `0.000` (on-pole) | `+0.01957` | `+0.005` | `+0.00000` | `+0.00001` | `-17.42` |
| `M=1.8, nq=1.10` | `-0.080` | `+0.00218` | `-0.074` | `+0.00029` | `+0.00026` | `-19.28` |
| `M=2.0, nq=1.10` (`562.63`) | `0.000` (on-pole) | `+0.02775` | `+0.075` | `-0.00001` | `+0.00000` | `-25.99` |
| `M=2.0, nq=1.10` | `-0.060` | `+0.00966` | `-0.001` | `+0.00031` | `+0.00029` | `-28.04` |

As a concrete diagnostic observation, Pereira et al.'s published SM plots for $(1.4, 1.10)$ (`Eigenfunctions_H_0_1.4.pdf`, `Eigenfunctions_W_1.4.pdf`, `Integrands.pdf`) display $H_0^g(12\;\mathrm{km}) \approx +0.0012$, $W(12\;\mathrm{km}) \approx -0.44$, and integrand $\approx -9.8$ at $10.5\;\mathrm{km}$ (with $H_0^g(R)$ roughly twice larger at $n_q/n_h=1.1$ than at $1.9$, whereas on-pole $H_0^g(R)$ scales with $\hat I_i$ and is $\sim 10^{-6}$ at $1.10$). Those amplitudes coincide simultaneously with a $-0.13\;\mathrm{Hz}$ frequency offset in our solver ($Q_P = -0.0804$), and $-0.08\;\mathrm{Hz}$ / $-0.06\;\mathrm{Hz}$ offsets at $1.8$ / $2.0\,M_\odot$ similarly bring $Q_P$ to $+0.0022$ / $+0.0097$ (cf. Fig. 2 $+0.0025$ / $+0.0104$). Whether this reflects frequency-grid precision or another boundary-matching convention in their solver cannot be established without their code, so we treat it solely as a diagnostic illustrating the fragility of fluid-only overlaps on ultra-narrow poles — a fragility our MST Cauchy–Padé residue extraction avoids entirely (Table 6.4).

---

## 6. Convergence & Sensitivity Tables (One Resolution Beyond Relied On)

### 6.1 Interior ODE Tolerance (`Pereira 1.4, n_q/n_h = 1.50`, $n_{\max} = 16, \mathrm{dps} = 45$)
| `rtol` | $f_i$ [Hz] | $\Lambda_i$ | $\hat I_i$ | `fit_rel_err` |
|---:|---:|---:|---:|---:|
| `1e-7` | `1285.038704` | `1.054709` | `0.01041142` | `5.9e-4` |
| `1e-8` | `1285.039067` | `1.054920` | `0.01041246` | `5.7e-4` |
| `1e-9` (prod.) | `1285.039020` | `1.054900` | `0.01041237` | `5.9e-4` |
| `1e-10` | `1285.039059` | `1.054922` | `0.01041247` | `5.8e-4` |
| `1e-11` | `1285.039059` | `1.054921` | `0.01041247` | `5.8e-4` |

### 6.2 MST Series Truncation & Precision (`Pereira 1.4, n_q/n_h = 1.50`, `rtol = 1e-10`)
| `(n_max, dps)` | $W_{\mathrm{rel}}$ | $f_i$ [Hz] | $\Lambda_i$ |
|---|---:|---:|---:|
| `(12, 35)` | `7.30e-7` | `1285.039058539` | `1.05492430` |
| `(16, 45)` (prod.) | `9.21e-9` | `1285.039059485` | `1.05492168` |
| `(20, 55)` | `1.15e-10` | `1285.0390594830` | `1.054921642` |
| `(24, 70)` | `1.44e-12` | `1285.0390594830` | `1.054921642` |

### 6.3 Core Start Radius $r_0$ & Surface Cutoff `p_surf_frac` (`Pereira 1.4, n_q/n_h = 1.50`)
| $r_0$ [km] | $R$ [km] | $f_i$ [Hz] | $\Lambda_i$ | `p_surf_frac` | $R$ [km] | $f_i$ [Hz] | $\Lambda_i$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `1e-3` | `12.404206` | `1285.03926` | `1.054670` | `1e-10` | `12.377314` | `1285.03906` | `1.054895` |
| `1e-4` (prod.) | `12.404204` | `1285.03906` | `1.054919` | `1e-12` | `12.399366` | `1285.03897` | `1.054985` |
| `1e-5` | `12.404205` | `1285.03907` | `1.054921` | `1e-14` (prod.) | `12.404205` | `1285.03907` | `1.054921` |
| `1e-6` | `12.404206` | `1285.03939` | `1.055257` | `1e-15` | `12.404777` | `1285.03906` | `1.054921` |

### 6.4 Cauchy Residue Window (`Pereira 1.4, nq=1.10`), SLy4 Matching (`1.50`), and Cowling Surface Cutoff (`500.dat`, $1.4\,M_\odot$)
- `nq/nh = 1.10` Cauchy window $\Delta f = (0.001, 0.003, 0.010, 0.030)\;\mathrm{Hz} \to \Lambda_i = (0.0013961, 0.0013966, 0.0013966, 0.0013955)$ ($0.04\%$ spread across a $30\times$ window).
- SLy4 matching (`1.4, n_q/n_h = 1.50`): `loglog_pchip` ($p_t = 6.71\times 10^{34}$, prod.) `1285.04 Hz, 1.0549`; `loglog_pchip` (auto $6.590\times 10^{34}$) `1286.46 Hz, 1.1534`; `loglog_spline` (auto $6.593\times 10^{34}$) `1286.32 Hz, 1.1503`; `linear` (auto $6.790\times 10^{34}$) `1275.32 Hz, 0.8666`.
- Exact piecewise GR Cowling (`code/cowling.py`, Counsell `500.dat` at $1.4\,M_\odot$):
  - `dr_surf = 1e-2 km, rtol = 1e-8`: $f_i = 861.795728\;\mathrm{Hz}, Q_{\mathrm{Cow}} = -0.0027316, \Delta\Phi_{\mathrm{orb}} = -3.47341\times 10^{-3}\;\mathrm{rad}$.
  - `dr_surf = 1e-3 km, rtol = 1e-8` (prod.): $f_i = 861.795807\;\mathrm{Hz}, Q_{\mathrm{Cow}} = -0.0027316, \Delta\Phi_{\mathrm{orb}} = -3.47342\times 10^{-3}\;\mathrm{rad}$.
  - `dr_surf = 1e-4 km, rtol = 1e-9`: $f_i = 861.795836\;\mathrm{Hz}, Q_{\mathrm{Cow}} = -0.0027318, \Delta\Phi_{\mathrm{orb}} = -3.47404\times 10^{-3}\;\mathrm{rad}$ ($0.02\%$ spread across $100\times$ in `dr_surf`).
- Independent unsplit smooth-$\tanh$ slow-conversion Cowling verification (`code/cowling.py:verify_cowling_smooth_tanh`, no explicit jump conditions, smoothing $\varepsilon_{\mathrm{eq}}(p)$ over $\Delta p/p_t$ with finite adiabatic $c_s^2$ on `500.dat` at $1.4\,M_\odot$):
  - $\Delta p/p_t = 3\times 10^{-2}$: $f_i = 834.61\;\mathrm{Hz}, Q_{\mathrm{Cow}} = -2.542\times 10^{-3}, |\Delta\Phi_{\mathrm{orb}}| = 3.207\times 10^{-3}\;\mathrm{rad}$.
  - $\Delta p/p_t = 1\times 10^{-2}$: $f_i = 852.36\;\mathrm{Hz}, Q_{\mathrm{Cow}} = -2.667\times 10^{-3}, |\Delta\Phi_{\mathrm{orb}}| = 3.386\times 10^{-3}\;\mathrm{rad}$.
  - $\Delta p/p_t = 3\times 10^{-3}$: $f_i = 859.56\;\mathrm{Hz}, Q_{\mathrm{Cow}} = -2.718\times 10^{-3}, |\Delta\Phi_{\mathrm{orb}}| = 3.456\times 10^{-3}\;\mathrm{rad}$.
  - $\Delta p/p_t = 1\times 10^{-3}$: $f_i = 861.74\;\mathrm{Hz}, Q_{\mathrm{Cow}} = -2.733\times 10^{-3}, |\Delta\Phi_{\mathrm{orb}}| = 3.478\times 10^{-3}\;\mathrm{rad}$ (converging to our sharp piecewise solver to $0.007\%$ in $f_i$, $0.04\%$ in $Q_{\mathrm{Cow}}$, and $0.12\%$ in $|\Delta\Phi_{\mathrm{orb}}|$).

### 6.5 EFT Renormalization Scale $\mu_0$ Sensitivity & Fitted Values
- $\mu_0$ fits (`2611.14243` Eq. 33): `(1.4, 1.10)` $\mu_0 R = 0.327$ (`max_rel_err = 5.57e-5`, `sum/stat = 1.0001`); `(1.4, 1.50)` `0.358` (`1.16e-4`, `1.0000`); `(1.4, 1.90)` `0.465` (`2.98e-4`, `1.0002`); `(1.8, 1.50)` `0.755` (`7.95e-4`, `1.0008`); `(2.0, 1.50)` `1.003` (`1.95e-3`, `1.0019`); `(2.0, 1.90)` `1.497` (`1.04e-2`, `1.0107`).
- Relative spread of $\Lambda_i$ ($(\max-\min)/\mathrm{mid}$) across a $10\times$ range $\mu_0 R \in [0.15, 1.50]$: $0.60\%$ at `(1.4, 1.10)`, $3.03\%$ at `(1.4, 1.50)`, $9.75\%$ at `(2.0, 1.90)`.

### 6.6 EOB Tolerance & $f_{\mathrm{start}}$ Convergence (`1.4 + 1.4, n_q/n_h = 1.50, fd = 1, 200 -> 1570 Hz`, 1-star: $i$-mode on body 1 only, two identical $1.4\,M_\odot$ hybrid stars with $\Lambda_f = 446.1$)
| `rtol` | $f_{\mathrm{start}}$ [Hz] | $\Delta\phi_{\mathrm{GW}}$ [rad] | $E_{\mathrm{mode}}$ [erg] |
|---:|---:|---:|---:|
| `1e-7` | 200.0 | `-1.557399e-2` | `2.670885e49` |
| `1e-8` | 200.0 | `-1.556796e-2` | `2.670886e49` |
| `1e-9` | 200.0 | `-1.557585e-2` | `2.670886e49` |
| `1e-10` (prod.) | 200.0 | `-1.557381e-2` | `2.670886e49` |
| `1e-11` | 200.0 | `-1.557834e-2` | `2.670886e49` |
| `1e-10` | 100.0 | `-1.576672e-2` | `2.670878e49` |
| `1e-10` | 400.0 | `-1.488238e-2` | `2.671223e49` |

(Relative tolerance convergence is $0.03\%$ in $\Delta\phi_{\mathrm{GW}}$ and $10^{-6}$ in $E_{\mathrm{mode}}$; $f_{\mathrm{start}} = 100$ vs $200\;\mathrm{Hz}$ differs by $1.2\%$ from the pre-resonance adiabatic tail.)

---

## 7. Scope, Limitations, and What Remains Open

- **Counsell et al. (2025) large-shift chiral-EFT models remain open**: Only EOS `500.dat` is released in `GRCowling`, and our Cowling calculation shows it never produced a large shift ($|\Delta\Phi_{\mathrm{orb}}| = 3.47\times 10^{-3}\;\mathrm{rad}$ at $1.4\,M_\odot$). Recomputing the large-shift members of the 2000-EOS ensemble (such as model 964) requires the unreleased Capano et al. (2020) chiral-EFT tables and remains open.
- **Unavailability of raw `QMF` and `NL3omegarho` tables**: Those specific hadronic EOS tables from `2305.08401` were not publicly accessible, so our MZL check uses matched soft ($R \sim 12\;\mathrm{km}$) and stiff ($R = 14\;\mathrm{km}$) polytrope + CSS $c_s^2 = 1$ surrogates; exact `QMF`/`NL3omegarho` $\Lambda_i$ values remain open and could differ by $\mathcal{O}(10\text{--}50\%)$.
- **Pereira et al. Fig. 2 small-jump overlaps**: Not reproduced on-pole (Sec. 4.1 & Sec. 5.2); all Pereira reductions are therefore measured directly against published Fig. 3 phase shifts.
- **Barotropic perfect fluid, slow conversion**: Assumes weak-limited (slow) phase conversion $[\Delta p] = 0$, zero viscosity/superfluidity/crust elasticity/composition stratification ($N_{\mathrm{BV}} = 0$ outside the interface). Fast conversion eliminates the $i$-mode altogether.
- **Linear tide & ISCO truncation**: Nonlinear tidal/mode-coupling effects ($E_{\mathrm{mode}} \sim 2\text{--}8\times 10^{49}\;\mathrm{erg}$ for $n_q/n_h = 1.5\text{--}1.9$), merger/plunge physics above $f_{\mathrm{ISCO}}$, and spin/eccentricity are omitted.
- **3PN EFT truncation ($\mu_0$) and EOB flux**: Residual $\mu_0$ dependence $(\max-\min)/\mathrm{mid}$ across a $10\times$ range is $0.60\text{--}3.03\%$ for $1.4\,M_\odot$ and $9.75\%$ for $2.0\,M_\odot$. Nonspinning SEOBNRv1/v2 factorized flux with 1PN tidal multipliers matches `2611.14243` `fd-ad` and `i-fd` to $\sim 1.7\%$ and $\sim 17\%$ (ripple-dependent).

---

## 8. Reproduction Commands & Files

Quick independent verification ($\sim 2.8\;\mathrm{min}$, 1 CPU thread, verifies all saved tables plus live TOV, MST, Zhong $\gamma=2, K=200, \Delta\varepsilon=80$ QNM/$Q_{\mathrm{scatt}}$, Counsell `500.dat` GR Cowling, Pereira Cauchy–Padé, and EOB spot checks):
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  python3 reproduce_summary.py
```
Full revision external-validation and Cowling benchmark script (regenerates `data/revision_checks.json` and updates matched Zhong & $4\pi$ $Q_{\mathrm{scatt}}$ entries in `data/production_modes_v2.json`, $\sim 8\;\mathrm{min}$ on 2 cores):
```bash
PC_WORKERS=2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  python3 code/run_revision_checks.py
```
Pipeline modules under `code/`: `eos.py`, `tov_pert.py`, `mst.py`, `cowling.py`, `eob_inspiral.py`, `run_production_modes.py`, `run_parallel_modes.py`, `run_production_eob.py`, `run_revision_checks.py`. Data & EOS tables: `data/production_modes_v2.json`, `data/production_eob.json`, `data/revision_checks.json`, `eos/sly4.dat`, `eos/counsell_500.dat`.

---

## 9. Sources Used

1. Y. Gao & J. Steinhoff, *Relativistic tidal response and mode excitation in neutron-star binaries*, arXiv:2611.14243 (Nov 2026).
2. Z. Zhong, Z. Miao, Z. Pan & H. Yang, *Relativistic tidal excitation of g- and i-modes in neutron star binaries*, arXiv:2611.22417 (Nov 2026).
3. Z. Miao, Z. Pan, H. Yang & A. Li, *Transient tidal excitation of neutron star oscillations in general relativity*, arXiv:2506.23176 (2025).
4. J. P. Pereira, L. Tonetto, M. Bejger, J. L. Zdunik & P. Haensel, *Discontinuity g-mode in hybrid stars*, arXiv:2504.16911 (2025).
5. A. R. Counsell, F. Gittins, N. Andersson & I. Tews, *Interface modes in inspiralling neutron stars*, arXiv:2504.06181 (2025), and `GRCowling` repository (`https://github.com/rcounsell/GRCowling`, `EOS/500.dat`).
6. Z. Miao, E. Zhou & A. Li, *Detectability of discontinuity g-modes in hybrid stars*, arXiv:2305.08401 (2024).
7. SLy4 EOS table (`sly4.dat`, Douchin & Haensel 2001): `http://www.ioffe.ru/astro/NSG/NSEOS/sly4.dat`.
