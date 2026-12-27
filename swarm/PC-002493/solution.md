# Nesting and Antinodal Van Hove Effects on the $U = 7t$ Hubbard Pseudogap: Box-Converged Ladder $\lambda$-D$\Gamma$A, TPSC+, and 4- and 8-Site CT-AUX DCA Numerics (PC-002493)

## Executive Summary and Quantitative Findings

We investigate the competition between Fermi-surface (FS) nesting and antinodal van Hove singularity (VHS) proximity in the hole-doped repulsive two-dimensional square-lattice Hubbard model at intermediate-to-strong coupling ($U/t = 7$, with $U/t = 4, 6, 7.5, 8$ benchmarks), across hole doping $p = 1 - n \in [0.04, 0.22]$, next-nearest-neighbor hopping $t'/t \in [-0.30, +0.20]$, and controlled third-neighbor hopping $t''/t \in [-0.20, +0.15]$. Throughout all solvers we apply a **single fixed antinodal spectral-minimum criterion** ($\mathcal{C}_1$): a low-energy local minimum in the antinodal single-particle spectral function $A(\mathbf{k}_{\mathrm{AN}}, \omega)$ within $|\omega| \le 0.22t$ of relative dip depth $d_{\mathrm{AN}} \ge 0.02$ while the nodal spectrum $A(\mathbf{k}_{\mathrm{N}}, \omega)$ remains singly peaked ($d_{\mathrm{N}} < 0.02$).

Combining three independent solvers—thermodynamic-limit (TDL) Moriyaesque ladder dynamical vertex approximation ($\lambda$-D$\Gamma$A with exact-diagonalization DMFT impurity vertex), TDL Two-Particle Self-Consistent-Plus (TPSC+ Classical), and matched small-cluster continuous-time auxiliary-field dynamical cluster approximation (CT-AUX DCA for $N_c = 1, 4, 8$, including the Betts 8A supercell of Gull et al., `arXiv:0909.1795`)—and enforcing **systematic Matsubara frequency-box convergence** in $\lambda$-D$\Gamma$A up to $(N_\nu, M_b) = (32, 20)$ at $T \ge 0.10t$ and $(48, 24)$–$(56, 24)$ at $T = 0.07t$ (so that $\nu_{\max} = (2N_\nu - 1)\pi T \gtrsim 20t \approx 2.8U$ throughout, with explicit convergence tracks from $(16,12)$ to $(40,24)$–$(56,24)$ across all reported boundaries), we obtain four numerical results:

1. **Two-factor separation of geometric $(\pi,\pi)$ nesting and antinodal VHS proximity (neither alone is sufficient):**
   - **Nesting and strong-coupling vertex enhancement control the spin correlation length $\xi$ and scattering amplitude.** Defining arc-length-weighted geometric nesting metrics $N_{\mathrm{geom}}(\pi,\pi)$ and $P_\parallel(\pi,\pi)$ that divide out the $1/|\mathbf{v}_{\mathbf{k}}|$ VHS Jacobian, controlled $t''$-decoupling at $U/t = 7, p = 0.08, T = 0.10t$ along constant bare VHS energy $\varepsilon_{(\pi,0)} = 4(t'-t'') = -0.80t$ (Series I, Table 5, box $(32,20)$) shows that increasing $N_{\mathrm{geom}}(\pi,\pi): 0.218 \to 0.379$ ($P_\parallel: 0.113 \to 0.337$, $3.0\times$) raises $\xi$ by $3.70\times$ ($1.69 \to 6.25$; at $(40,24)$: $1.66 \to 6.06$), boosts $|\Delta\mathrm{Im}\Sigma_X|$ by $4.7\times$ ($-0.079 \to -0.374$; at $(40,24)$: $-0.056 \to -0.339$), and deepens $d_{\mathrm{AN}}$ nearly fivefold ($0.130 \to 0.643$, $d_{\mathrm{N}} = 0$; at $(40,24)$: $0.099 \to 0.621$)—even as the Hartree-shifted VHS distance $\varepsilon^*_{\mathrm{VHS}} = \varepsilon_{(\pi,0)} - \mu + Un/2$ moves *farther* from zero ($+0.223t \to +0.715t$; at fixed $p$, bare $\Delta_{\mathrm{VHS}}^{(0)} = \varepsilon_{(\pi,0)} - \mu_0$ shifts from $-0.418t \to -0.089t$). Conversely, weak nesting suppresses the pseudogap even near the Hartree or interacting VHS: at $(t',t'') = (-0.30,+0.10)$ ($\varepsilon^*_{\mathrm{VHS}} = -0.391t, \tilde\varepsilon_{(\pi,0)} = -0.123t, N_{\mathrm{geom}} = 0.148, \xi = 0.52$) and at $t'=-0.15, p=0.18, T=0.07t$ ($\tilde\varepsilon_{(\pi,0)} = -0.036t$ just below $p_{\mathrm{FS}}$, $\xi = 1.95$), $d_{\mathrm{AN}} = 0$.
   - **Antinodal VHS proximity acts as the momentum-space selector.** Large $\xi$ without antinodal VHS proximity fails to open an antinodal pseudogap. At $U/t = 7, p = 0.10, T = 0.10t$ (Table 4, box $(32,20)$), tuning $t'$ from $-0.15$ to $+0.20$ raises $\xi$ by $2.72\times$ ($2.46 \to 6.70$; at $(40,24)$: $2.41 \to 6.43$), yet completely closes the antinodal pseudogap ($d_{\mathrm{AN}}: 0.361 \to 0.000$, $\Delta\mathrm{Im}\Sigma_X: -0.272 \to +0.319$, $A_{\mathrm{AN}}(0): 0.1234 \to 0.4489$) and instead opens a **nodal hot-spot gap** ($d_{\mathrm{N}}: 0.000 \to 0.237$; at $(40,24)$: $0.000 \to 0.176$). Likewise, at $(t',t'')=(0.00,-0.20), p=0.08, T=0.10t$, $\xi = 3.91$ ($2.3\times$ larger than $(-0.05,+0.15)$'s $\xi = 1.69$) gives $d_{\mathrm{AN}} = 0$ ($\Delta\mathrm{Im}\Sigma_X = +0.481$) because the VHS lies far above the Fermi level ($\rho_{\mathrm{AN}}=0.058$, $\Delta_{\mathrm{VHS}}^{(0)}=+0.989t$).

2. **Strong-coupling Mott/vertex amplification ($\lambda$-D$\Gamma$A vs. TPSC+ at $U/t = 7$ and $U/t = 4$):**
   In both weak-coupling ($U/t = 4$) and strong-coupling ($U/t = 7$) TPSC+, cuprate-like negative $t' = -0.30$ suppresses bare FS nesting enough to eliminate the pseudogap at $p = 0.05, T = 0.10t$ (TPSC+ gives $\xi = 0.41, d_{\mathrm{AN}} = 0$ at $U=4$ and $\xi = 1.01, d_{\mathrm{AN}} = 0$ at $U=7$; across all of Series I at $p=0.08$, TPSC+ gives $\xi \le 2.08, d_{\mathrm{AN}} = 0$). In contrast, box-converged $\lambda$-D$\Gamma$A at $U/t = 7$ retains local DMFT Mott renormalization and enhanced local spin vertices, sustaining a robust pure-antinodal pseudogap at $t' = -0.30, p = 0.05, T = 0.10t$ ($\xi = 5.34, d_{\mathrm{AN}} = 0.445, d_{\mathrm{AN}}^{\mathrm{alt}} = 0.274, d_{\mathrm{N}} = 0$ at $(32,20)$; $\xi = 5.18, d_{\mathrm{AN}} = 0.423, d_{\mathrm{AN}}^{\mathrm{alt}} = 0.248$ at $(40,24)$).

3. **Box-converged TDL doping range $p^*(t')$ vs. interacting Lifshitz transition $p_{\mathrm{FS}}(t')$ and self-energy pole crossings:**
   - At $U/t = 7, t' = -0.15$ (Tables 2b and 6), box-converged $\lambda$-D$\Gamma$A yields a pure-antinodal pseudogap with onset $T^*_{\min} \in (0.15, 0.22)t$ at $p = 0.04$ and $T^*_{\min} \in (0.13, 0.15)t$ at $p = 0.10$ ($d_{\mathrm{AN}} = 0.079 \to 0.061$ at $T=0.13t$, $0.000$ at $T=0.15t$ for $(32,20) \to (40,24)$). Across explicit doping scans $p = 0.10, 0.11, 0.12, 0.13, 0.14$ at $T = 0.10t$, the endpoint lies in **$p^*(T=0.10) \in (0.12, 0.13)$** ($p = 0.11$: $d_{\mathrm{AN}} = 0.248 \to 0.196$; $p = 0.12$: $d_{\mathrm{AN}} = 0.125 \to 0.069$ from $(32,20)$ to $(56,24)$; $p = 0.13$: $d_{\mathrm{AN}} = 0.000$ at $(32,20)$ and $(40,24)$). At $T = 0.07t$ with $(48,24)$–$(56,24)$, $p^*(T=0.07) \in (0.12, 0.14)$ ($p=0.12$: $0.157 \to 0.134$; $p=0.13$: $0.035 \to 0.021$; $p=0.14$: $0.000$), remaining strictly **below** the coherent interacting Lifshitz transition **$p_{\mathrm{FS}} \approx 0.185\text{--}0.19$** (bracketed in $(0.18, 0.20)$ at $(48,24)$: $\tilde\varepsilon_{(\pi,0)} = -0.036t$ at $p=0.18 \to +0.096t$ at $p=0.20$, with coherent $|\mathrm{Im}\Sigma((\pi,0), 0)| = 0.80t \to 0.54t$). Thus **$p^* < p_{\mathrm{FS}}$** holds robustly at $t' = -0.15$.
   - At $U/t = 7, t' = -0.30$, enlarging the frequency box substantially contracts the overdoped pseudogap compared with underconverged $(16,12)$ runs: $p = 0.20, T = 0.07t$ ($d_{\mathrm{AN}}: 0.038 \to 0.0007 \to 0.0000$), $p = 0.15, T = 0.07t$ ($0.130 \to 0.049 \to 0.022 \to 0.011 \to 0.0035$ at $(48,24)$), and $p = 0.05, T = 0.15t$ ($0.020 \to 0.0018 \to 0.0000$ at $(40,24)$) all become **metallic** (`PG = 0`). At $T = 0.07t$ with $(48,24)$–$(56,24)$, $t' = -0.30$ yields $p^*(T=0.07) \in (0.12, 0.14)$ ($p=0.10$: $d_{\mathrm{AN}}=0.165$; $p=0.12$: $0.060 \to 0.051$; $p=0.13$: $0.034 \to 0.027$; $p=0.14$: $0.017$), well inside its hole-like FS ($p_{\mathrm{FS}} > 0.20$, $\tilde\varepsilon_{(\pi,0)} = -0.270t$ at $p=0.20$). Thus shifting $t'$ from $-0.15$ to $-0.30$ pushes $p_{\mathrm{FS}}$ to higher doping without extending $p^*(T=0.07)$ to $p = 0.20$, because weaker $(\pi,\pi)$ nesting simultaneously caps $\xi$ and scattering amplitude.
   - At very low doping ($p = 0.05, T = 0.10t$), the sign change of $\tilde\varepsilon_{(\pi,0)}$ between $t' = -0.15$ ($+0.308t$) and $t' = -0.10$ ($-0.117t$) is **not** a metallic Lifshitz transition, but a strong-coupling **self-energy pole / Luttinger-surface zero crossing** where $|\mathrm{Im}\Sigma((\pi,0), i\omega_0)|$ peaks at $2.68t$ ($|\mathrm{Im}\Sigma((\pi,0), 0)| = 3.62t$) and $\mathrm{Re}\Sigma_{\mathrm{dyn}}((\pi,0), 0)$ flips sign across $-0.15 \to -0.10$ ($+1.02t$ at $t'=-0.30$ through $-0.06t$ at $t'=-0.15$ to $-2.61t$ at $t'=+0.20$).

4. **Matched comparison of small-cluster CT-AUX DCA (`0909.1795` vs. `1707.06602`/`2001.00019`) against box-converged TDL $\lambda$-D$\Gamma$A:**
   Our $N_c = 8$ Betts 8A CT-AUX DCA runs at $U/t = 7, t' = -0.15, T = 0.15t$ (Table 7) quantitatively reproduce Gull et al. (`0909.1795`, Figs. 3 & 10): $\mu_{\mathrm{Gull}} = -2.1t \to p = 0.1731$ (metallic, near Gull's Lifshitz line $\varepsilon^{\mathrm{Gull}}_{\mathrm{VHS}} = -0.183t$); $\mu_{\mathrm{Gull}} = -1.5t \to p = 0.1088$ (matching Gull's $x \approx 0.109$, metallic at $T = 0.15, 0.20t$); and $\mu_{\mathrm{Gull}} = -1.0t \to p = 0.0614$ ($n_C = 0.501$, pure-antinodal pseudogap opens with $\beta G_C(\beta/2) = 0.367 < \beta G_B(\beta/2) = 0.411$, $\Delta\mathrm{Im}\Sigma_C = -0.163$, $d_{\mathrm{AN}} = 0.028$, near the Hartree VHS $\varepsilon^*_{\mathrm{VHS}} = +0.185t$). Comparing directly against **box-converged** TDL $\lambda$-D$\Gamma$A at the exact same parameters ($T = 0.15t$):
   - **Agreement between $N_c = 8$ DCA and box-converged TDL $\lambda$-D$\Gamma$A at $T = 0.15t$:** Both methods agree that `PG = 0` (metallic) at $p = 0.1731$ (TDL: $d_{\mathrm{AN}} = 0, \Delta\mathrm{Im}\Sigma_X = +0.264$), at $p = 0.1088$ (TDL: $d_{\mathrm{AN}} = 0, \Delta\mathrm{Im}\Sigma_X = +0.059$ at $(32,20)$, $+0.069$ at $(40,24)$) and $p = 0.10$ (TDL: $d_{\mathrm{AN}} = 0, \Delta\mathrm{Im}\Sigma_X = +0.021 \to +0.039$ from $(32,20)$ to $(48,24)$), and at $t' = +0.15, p = 0.1243$ (TDL: $d_{\mathrm{AN}} = 0, \Delta\mathrm{Im}\Sigma_X = +0.383$; $N_c = 8$: $n_C = 0.383, \Delta\mathrm{Im}\Sigma_C = +0.404$). Both methods also agree on `PG = 1` at $p = 0.0614$ (TDL: $\xi = 4.22 \to 4.16, d_{\mathrm{AN}} = 0.148 \to 0.133, \Delta\mathrm{Im}\Sigma_X = -0.111 \to -0.096$ from $(32,20) \to (40,24)$; $N_c = 8$: $d_{\mathrm{AN}} = 0.028, \Delta\mathrm{Im}\Sigma_C = -0.163$). Thus our earlier $(16,12)$ claim that 4- and 8-site clusters miss a TDL pseudogap at $p \approx 0.10\text{--}0.11, T = 0.14\text{--}0.15t$ is **withdrawn**: at converged frequency boxes, TDL $\lambda$-D$\Gamma$A is also metallic there and only opens the $p = 0.10$ pseudogap below $T \approx 0.14t$.
   - **Reconciliation of `0909.1795` vs. `1707.06602`/`2001.00019`:** The apparent literature conflict resolves through (a) **non-equivalent VHS criteria**—Gull (`0909.1795` Fig. 10) tracked the overdoped Lifshitz crossing $p_{\mathrm{FS}} \approx 0.17$ at $\mu_{\mathrm{Gull}} = -2.1t$, whereas Wu et al. (`1707.06602` Fig. 2) showed $p^* < p_{\mathrm{FS}}$ for $t' \le -0.15$ (consistent with both Gull's $x \approx 0.109 < 0.17$ and our converged TDL $p^*(T=0.10) \approx 0.12 < p_{\mathrm{FS}} \approx 0.19$), while Wu et al. (`2001.00019`) tracked the low-doping Hartree VHS $\varepsilon^*_{\mathrm{VHS}} = 0$ where the antinodal self-energy pole peaks; (b) **momentum-patch averaging bias** in $\beta G_C(\beta/2)$, which turns over on cooling even in the metallic overdoped regime $p = 0.18$ ($T=0.10 \to 0.07t$); and (c) **4-site cluster suppression only in the deep large-$\xi$ AFM-precursor regime**, where $N_c = 4$ plaquette DCA (lacking nodal $(\pm\pi/2,\pm\pi/2)$ patches) stays metallic at $(t'=0, p=0.0553, T=0.14t)$ and $(t'=-0.15, p=0.0238, T=0.10t)$ while converged TDL $\lambda$-D$\Gamma$A shows $\xi = 7.17, 15.38$ and deep full-FS AFM-precursor gaps.

---

## 1. Literature Audit and Positioning Beyond Prior Work

All eight directly relevant studies were opened and checked before quoting; Table 1 summarizes their parameter domains, diagnostics, and open gaps addressed here.

| Reference (opened PDF) | Method & System | $U/t$, $t'/t$, $t''/t$ | PG / VHS Diagnostic | Gap Addressed by This Work |
|---|---|---|---|---|
| Qin et al., `2104.00064` (Sec. 5.2.2) | Review | Summary ($U/t \approx 6\text{--}8$) | Poses `0909.1795` vs `1707.06602`/`2001.00019` conflict | Leaves TDL vs cluster & nesting vs VHS open |
| Gull et al., `0909.1795` (Figs. 3, 10; Eq. 9) | 8-site CT-AUX DCA (Betts 8A) | $U/t=7$, $t'/t \in \{0,-0.15,-0.30\}$, $t''=0$ | Sector-avg $\beta G_C(\beta/2)$ crossing; $\mu^{\mathrm{eff}}_C = \mu_{\mathrm{VH}}$ | Small cluster ($N_c=8$); tests Lifshitz $p_{\mathrm{FS}}$, not fixed $A(\mathbf{k}_{\mathrm{AN}},\omega)$ min or nesting |
| Wu et al., `1707.06602` (Figs. 1–4, 8) | 8-site DCA + DQMC | $U/t=7$, $t'/t \in [-0.3,+0.2]$, $t''=0$ | $\max_T A((\pi,0),0)$ for $T^*$; $\tilde\varepsilon_{(\pi,0)}=0$ for $T_{\mathrm{FS}}$ | Small cluster ($N_c=8$); $t''=0$ cannot decouple nesting from VHS |
| Wu et al., `2001.00019` | 8/16-site DCA | $U/t \in \{6,7,8\}$, $p=0.05$, $t'/t$ & $\Phi$ | $-\mathrm{Im}G_{(\pi,0)}(i\omega_0)$; Hartree $\varepsilon^*_{\mathrm{VHS}}=0$ | Finite cluster; single low doping; no TDL nesting decoupling |
| Šimkovic et al., `2209.09237` | CDet DiagMC (TDL, $64^2$) | $U/t \in [2,7.5]$, **$t'=0$ only** | Matsubara $A(\mathbf{k},i\pi T)$, $\Delta\mathrm{Im}\Sigma(\mathbf{k})$ | Explicitly leaves $t'\neq 0$ open (p. 7); no real-$\omega$ $A(\mathbf{k},\omega)$ minimum |
| Vilk & Tremblay, `2602.06298` | TPSC+ Classical (TDL, $256^2$) | $U/t=3.69, 7$, **$t'=0$ only** | $\chi_s, \kappa$, $\xi=9.74$ at $U=7, p=0.04, T=0.15$ | Strictly $t'=0$; TPSC+ underestimates strong-coupling $t'<0$ PG |
| Vilk, `2610.12339` | TPSC+ vs DiagMC (TDL) | $U/t=6, 7$, **$t'=0$ only** | EDC/MDC true vs false FS & ZEQ lines; $\xi=1.16$ | Strictly $t'=0$; no $t'\neq 0$ or small-cluster reconciliation |
| Tanaka, `2511.07726` | LDFA+Hartree ($64^2$, $N_b=7,8$) | $U/t=8$ ($t'=0,-0.2,-0.3$), $U=6$ ($t'=-0.2$) | $\max_T A_{\mathbf{k}}(0)$ (not fixed spectral min) | No $U/t=7$, no $t'>0$, no controlled $t''$ decoupling, no matched DCA comparison |

**Contributions beyond all eight studies:** (i) controlled $t''$-decoupling at $U/t=7$ separating VHS-free arc-length nesting from antinodal VHS proximity in the thermodynamic limit ($\lambda$-D$\Gamma$A and TPSC+); (ii) direct comparison of $\lambda$-D$\Gamma$A vs. TPSC+ at $U=7$ and $U=4$ quantifying strong-coupling local Mott/vertex enhancement at $t' < 0$; (iii) a uniform fixed real-frequency antinodal spectral-minimum criterion $\mathcal{C}_1$ applied identically to box-converged TDL $\lambda$-D$\Gamma$A, TDL TPSC+, and matched $N_c = 4, 8$ CT-AUX DCA across $t'/t \in [-0.30, +0.20]$; and (iv) matched reconciliation of `0909.1795`, `1707.06602`, and `2001.00019` under box-converged TDL numerics.

---

## 2. Model, Fixed Spectral Criterion, Metrics, and Methods

### 2.1 Hamiltonian
We study the single-band 2D square-lattice Hubbard model ($t \equiv 1$):
$$H = \sum_{\mathbf{k}\sigma} (\varepsilon_{\mathbf{k}} - \mu) c^\dagger_{\mathbf{k}\sigma} c_{\mathbf{k}\sigma} + U \sum_i n_{i\uparrow} n_{i\downarrow}, \qquad \varepsilon_{\mathbf{k}} = -2t(\cos k_x + \cos k_y) - 4t'\cos k_x \cos k_y - 2t''(\cos 2k_x + \cos 2k_y),$$
with hole doping $p = 1 - n$. The bare antinodal saddle-point energy at $\mathbf{X} = (\pi, 0)$ is $\varepsilon_{(\pi,0)} = 4(t' - t'')$. Gull et al. (`0909.1795`) shift the chemical potential so half-filling is $\mu_{\mathrm{Gull}} = 0$, related to our convention by $\mu_{\mathrm{ours}} = \mu_{\mathrm{Gull}} + U/2$.

### 2.2 Fixed Antinodal Spectral-Minimum Criterion ($\mathcal{C}_1$) and Diagnostic Proxies
We define the pseudogap uniformly across all solvers from the single-particle spectral function $A(\mathbf{k}, \omega) = -\frac{1}{\pi}\mathrm{Im}[\omega + i\eta + \mu - \varepsilon_{\mathbf{k}} - \Sigma(\mathbf{k}, \omega)]^{-1}$:
- Identify the antinodal Fermi momentum $\mathbf{k}_{\mathrm{AN}}$ maximizing $A(\mathbf{k}, 0)$ along $(k_x, 0)$ ($k_x \in [\pi/2,\pi]$) and $(\pi, k_y)$ ($k_y \in [0,\pi/2]$), and the nodal momentum $\mathbf{k}_{\mathrm{N}}$ maximizing $A(\mathbf{k}, 0)$ along $(k, k)$ ($k \in [\pi/4, 3\pi/4]$).
- **Criterion $\mathcal{C}_1$ (`PG = 1`):** $A(\mathbf{k}_{\mathrm{AN}}, \omega)$ exhibits a local minimum at $\omega_{\min} \in [-0.22t, +0.22t]$ flanked by spectral maxima $A_L = \max_{\omega \in [-1.8, \omega_{\min})} A$ and $A_R = \max_{\omega \in (\omega_{\min}, 1.8]} A$ with relative dip depth
  $$d_{\mathrm{AN}} \equiv 1 - \frac{A(\mathbf{k}_{\mathrm{AN}}, \omega_{\min})}{\min(A_L, A_R)} \ge 0.02,$$
  **while** the nodal spectrum remains singly peaked ($d_{\mathrm{N}} < 0.02$). Regimes where both $d_{\mathrm{AN}} \ge 0.02$ and $d_{\mathrm{N}} \ge 0.02$ are labeled **full-FS AFM/SDW-precursor gaps** (`0*`), and regimes where $d_{\mathrm{AN}} = 0$ and $d_{\mathrm{N}} \ge 0.02$ are labeled **nodal hot-spot gaps**.
- **Analytic continuation:** For $\lambda$-D$\Gamma$A and DCA we reconstruct $\Sigma(\mathbf{k}, \omega)$ via guaranteed-causal smoothness-regularized Causal Pole Expansion (CPE, $\Delta\omega = 0.05t, \eta = 0.07t, \alpha_{D2} = 0.15$ for $\lambda$-D$\Gamma$A; $\alpha_{D2} = 0.35$ for QMC DCA) and report an independent $3\times$-stiffer check $d_{\mathrm{AN}}^{\mathrm{alt}}$ ($\alpha_{D2} = 0.45$). We verified explicitly that truncating a converged $(40,24)$ or $(48,24)$ self-energy to $N_w = 16, 24, 32, 40, 48$ input Matsubara frequencies changes $d_{\mathrm{AN}}$ by $< 0.0007$; thus all box-size shifts below reflect genuine convergence of $\Sigma_{\mathrm{D\Gamma A}}(\mathbf{k}, i\omega_n)$ rather than continuation input-count sensitivity. For noise-free TPSC+ we additionally apply 40-digit Thiele Padé continuation ($\eta = 0.05t$).
- **Continuation-free Matsubara cross-checks:** Alongside $\mathcal{C}_1$, we always report the continuation-free self-energy slopes $\Delta\mathrm{Im}\Sigma_X \equiv \mathrm{Im}\Sigma((\pi,0), i\omega_0) - \mathrm{Im}\Sigma((\pi,0), i\omega_1)$ and $\Delta\mathrm{Im}\Sigma_{\mathrm{AN}} \equiv \mathrm{Im}\Sigma(\mathbf{k}_{\mathrm{AN}}, i\omega_0) - \mathrm{Im}\Sigma(\mathbf{k}_{\mathrm{AN}}, i\omega_1)$ (negative values indicate non-Fermi-liquid low-frequency scattering upturn, as in `2209.09237`) and Gull's 8-patch Matsubara proxies $\beta G_C(\beta/2)$ and $\beta G_B(\beta/2)$ (`0909.1795`, Eq. 9 & Fig. 3).

### 2.3 Mathematically Separated Nesting vs. VHS Metrics
In `src/nesting_metrics.py` ($128 \times 128$ Brillouin-zone mesh), we cancel the $1/|\mathbf{v}_{\mathbf{k}}|$ VHS Jacobian identically by weighting FS integrals by arc length $ds_{\mathbf{k}} \propto |\mathbf{v}_{\mathbf{k}}|\,\delta_w(\varepsilon_{\mathbf{k}}-\mu_0)\,d^2k$:
$$N_{\mathrm{geom}}(\mathbf{Q}) = \frac{\int ds_{\mathbf{k}}\,\exp\!\left[-\frac{(\varepsilon_{\mathbf{k}+\mathbf{Q}}-\mu_0)^2}{2\sigma_E^2}\right]}{\int ds_{\mathbf{k}}}, \qquad P_\parallel(\mathbf{Q}) = \frac{\int ds_{\mathbf{k}}\,\exp\!\left[-\frac{(\varepsilon_{\mathbf{k}+\mathbf{Q}}-\mu_0)^2}{2\sigma_E^2}\right] \max\!\big(0,\,-\hat{\mathbf{v}}_{\mathbf{k}} \cdot \hat{\mathbf{v}}_{\mathbf{k}+\mathbf{Q}}\big)}{\int ds_{\mathbf{k}}},$$
with $\sigma_E = 0.25t$ and $\mathbf{Q} = (\pi,\pi)$. Alongside geometric nesting, we track three distinct VHS proximity scales: (1) bare $\Delta_{\mathrm{VHS}}^{(0)} = \varepsilon_{(\pi,0)} - \mu_0$ and antinodal patch DOS $\rho_{\mathrm{AN}}$; (2) Hartree-shifted $\varepsilon^*_{\mathrm{VHS}} = \varepsilon_{(\pi,0)} - \mu + U n/2$ (`2001.00019`); and (3) interacting quasiparticle VHS / Lifshitz energy $\tilde\varepsilon_{(\pi,0)} = \varepsilon_{(\pi,0)} - \mu + \mathrm{Re}\Sigma((\pi,0), 0)$ (`1707.06602`) together with Gull's two-frequency linear extrapolation $\varepsilon^{\mathrm{Gull}}_{\mathrm{VHS}}$ (`0909.1795`).

### 2.4 Three Independent Computational Solvers (`src/`)
1. **`src/ldga.cpp` (TDL Moriyaesque $\lambda$-D$\Gamma$A):** Solves single-site DMFT via exact diagonalization ($N_b = 4$ bath sites; $N_b = 5$ checked), computes the exact local 4-point susceptibility $\chi_{\mathrm{loc}, r}^{\nu\nu'\omega}$ using a cyclic 4-weight partial-fraction Lehmann factorization accelerated by BLAS `zgemm_` with exact per-transfer-frequency compact submatrix gathers and split active-weight pairs (producing bit-for-bit identical self-energies with $4.5\times$ speedup at $(32,20)$), constructs ladder non-local susceptibilities via the vertex-divergence-free and Néel-pole-free Hedin Bethe-Salpeter formulation with extended-frequency bubble tails, enforces exact local Pauli spin and charge sum rules via static $(\lambda_s, \lambda_c)$, and computes $\Sigma(\mathbf{k}, i\nu_n)$ via the crossing-symmetric Schwinger-Dyson equation of motion with local subtraction and density-fixed $\mu_{\mathrm{D\Gamma A}}$.
2. **`src/tpsc_plus.cpp` (TDL TPSC+ Classical):** Implements Vilk-Tremblay (`2602.06298`, `2610.12339`) TPSC+ Classical for arbitrary $(t, t', t'')$ with $O(h^4)$ Filon-corrected $\tau$-FFT transforms, density-fixed $\mu_2^{\mathrm{cl}}$, and Ornstein-Zernike correlation length $\xi_{\mathrm{OZ}}$, enforcing Nyquist protection $M_b \le N_\tau/2$.
3. **`src/dca_ctaux.cpp` (Small-cluster CT-AUX DCA):** Continuous-time auxiliary-field QMC (Gull et al., EPL 2008) for $N_c = 1, 4$, and the Betts 8A supercell ($\mathbf{T}_1=(2,2), \mathbf{T}_2=(2,-2)$, unitary cluster transform $F^\dagger F = I_8$) of `0909.1795`.

---

## 3. Exact Limiting Checks, Published Benchmarks, and Full Convergence Tables

### 3.1 Exact Limiting Checks (Verified in `reproduce_all.py`)
- **$U = 0$ two-particle susceptibility (`ldga --test`, TEST 1):** $\max|\chi_s - \chi_0| = 5.064 \times 10^{-8}$, $\max|\chi_c - \chi_0| = 1.013 \times 10^{-7}$.
- **Infinite-$d$ / local DMFT limit (`ldga --test`, TEST 2):** $\lambda_s = \lambda_c = 0.000$, $\mu_{\mathrm{D\Gamma A}} = 2.183443$ vs. $\mu_{\mathrm{DMFT}} = 2.183444$, $|\Sigma_{\mathrm{AN}} - \Sigma_{\mathrm{N}}| = 0.000$.
- **$U = 0$ exact TPSC+ limit (`reproduce_all.py`):** At $p = 0.10, t' = -0.15, T = 0.10t$, `tpsc_plus` reproduces $D = (n/2)^2 = 0.202500$ to $< 10^{-6}$.
- **$N_c = 1$ CT-AUX QMC vs. ED-DMFT (`reproduce_all.py`):** At $U = 7, t' = -0.15, \mu = 2.18344, T = 0.10t$, single-site CT-AUX yields $n = 0.89967$ vs. ED-DMFT target $n = 0.90000$ ($0.04\%$).

### 3.2 Published Literature Benchmarks (Box-Converged $(32,20)$ for $\lambda$-D$\Gamma$A)

| Benchmark (opened source) | Parameters $(U, t', p, T)$ | Published Value / Regime | Our Solver Result |
|---|---|---|---|
| Vilk & Tremblay `2602.06298` | $(7, 0, 0.04, 0.15)$ | TPSC+ $\xi = 9.74$ ($256^2$) | TPSC+ ($128^2$): $\xi_{\mathrm{OZ}} = 9.728$ ($0.12\%$ match) |
| Vilk `2610.12339` (Fig. 1) | $(6, 0, 0.12, 0.25)$ | TPSC+ $\xi = 1.16$, metallic | TPSC+ ($64^2$): $\xi_{\mathrm{OZ}} = 1.1612$ ($0.10\%$ match), `PG = 0` |
| Šimkovic `2209.09237` (`W`) | $(4, 0, 0.134, 0.20)$ | Weakly correlated metal ($\Delta\mathrm{Im}\Sigma > 0$) | $\lambda$-D$\Gamma$A $(24,16)$: $\Delta\mathrm{Im}\Sigma_X = +0.089$, $\xi = 0.87$, `PG = 0` |
| Šimkovic `2209.09237` (`P1`) | $(4, 0, 0.023, 0.20)$ | Weak-coupling PG precursor ($\Delta\mathrm{Im}\Sigma_X \lesssim 0$) | $\lambda$-D$\Gamma$A $(24,16)$: $\Delta\mathrm{Im}\Sigma_X = -0.000$, $\xi = 2.35$ |
| Šimkovic `2209.09237` (`S`) | $(7.5, 0, 0.132, 0.20)$ | Strongly correlated metal ($\Delta\mathrm{Im}\Sigma > 0$, hole FS) | $\lambda$-D$\Gamma$A $(32,20)$: $\Delta\mathrm{Im}\Sigma_X = +0.339$, $\xi = 0.90$, $\tilde\varepsilon_{(\pi,0)} = -0.163$ |
| Šimkovic `2209.09237` (`P2`) | $(7, 0, 0.042, 0.20)$ | Strong-coupling PG ($\Delta\mathrm{Im}\Sigma_X < 0, \Delta\mathrm{Im}\Sigma_N > 0$) | $\lambda$-D$\Gamma$A $(32,20)$: $\Delta\mathrm{Im}\Sigma_X = -0.026$, $\xi = 3.52$, $\tilde\varepsilon_{(\pi,0)} = -0.325$ |
| Tanaka `2511.07726` | $(8, -0.20, 0.15, 0.10)$ | LDFA+Hartree $\max_T A_{\mathbf{k}}(0)$ PG | $\lambda$-D$\Gamma$A $(32,20)$–$(40,24)$: `PG = 0`, $d_{\mathrm{AN}} = 0.000$, $\Delta\mathrm{Im}\Sigma_X = +0.123 \to +0.141$ (contrast with LDFA+Hartree; earlier $(16,12)$ $d_{\mathrm{AN}}=0.087$ was a box artifact) |
| Gull `0909.1795` (Fig. 3) | $(7, -0.15, \mu_G=-1.5, 0.15)$ | 8-site DCA $x \approx 0.109$, metallic at $T=0.15$ | $N_c=8$ CT-AUX: $p = 0.1088$ ($0.2\%$ match), $\langle\mathrm{sgn}\rangle = 0.876$, `PG = 0` |

### 3.3 Full Mesh, Bath, and Matsubara Frequency-Box Convergence Tables

**Table 2a: $\lambda$-D$\Gamma$A Convergence at $U/t = 7, t'/t = -0.15, p = 0.10, T = 0.10t$.**

| Mesh $(L, N_b, N_\nu, M_b)$ | $D$ | $\xi$ | `PG` ($\mathcal{C}_1$) | $d_{\mathrm{AN}}$ ($d_{\mathrm{AN}}^{\mathrm{alt}}$) | $\Delta\mathrm{Im}\Sigma_X$ | $A_{\mathrm{AN}}(0)$ | $A_{\mathrm{N}}(0)$ | $\varepsilon^*_{\mathrm{VHS}}$ | $\tilde\varepsilon_{(\pi,0)}$ | $\beta G_C(\beta/2)$ | $\beta G_B(\beta/2)$ |
|---|---:|---:|:---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $(32, 4, 16, 12)$ | 0.05354 | 2.873 | 1 | 0.550 (0.459) | $-0.467$ | 0.0988 | 0.2625 | $+1.050$ | $-0.442$ | 0.270 | 0.140 |
| $(64, 4, 16, 12)$ | 0.05354 | 2.785 | 1 | 0.550 (0.459) | $-0.467$ | 0.0988 | 0.2625 | $+1.050$ | $-0.442$ | 0.267 | 0.138 |
| $(128, 4, 16, 12)$ | 0.05354 | 2.761 | 1 | 0.550 (0.459) | $-0.467$ | 0.0988 | 0.2625 | $+1.050$ | $-0.442$ | 0.267 | 0.136 |
| $(64, 5, 16, 12)$ | 0.05353 | 2.776 | 1 | 0.579 (0.469) | $-0.468$ | 0.0977 | 0.2576 | $+1.050$ | $-0.460$ | 0.266 | 0.137 |
| $(64, 4, 12, 10)$ | 0.05354 | 3.170 | 1 | 0.823 (0.773) | $-0.629$ | 0.0843 | 0.2094 | $+1.088$ | $-0.576$ | 0.223 | 0.106 |
| $(64, 4, 24, 16)$ | 0.05354 | 2.494 | 1 | 0.418 (0.340) | $-0.329$ | 0.1154 | 0.3062 | $+1.003$ | $-0.346$ | 0.314 | 0.172 |
| $(64, 4, 32, 20)$ | 0.05354 | 2.388 | 1 | 0.361 (0.282) | $-0.272$ | 0.1234 | 0.3217 | $+0.979$ | $-0.313$ | 0.337 | 0.188 |
| $(128, 4, 32, 20)$ [+1 finer $L$] | 0.05354 | 2.368 | 1 | 0.361 (0.282) | $-0.272$ | 0.1234 | 0.3602 | $+0.979$ | $-0.313$ | 0.337 | 0.186 |
| $(64, 5, 32, 20)$ [+1 finer $N_b$] | 0.05353 | 2.378 | 1 | 0.411 (0.298) | $-0.272$ | 0.1217 | 0.3161 | $+0.979$ | $-0.339$ | 0.336 | 0.188 |
| $(64, 4, 40, 24)$ | 0.05354 | 2.339 | 1 | 0.329 (0.249) | $-0.241$ | 0.1280 | 0.3286 | $+0.965$ | $-0.296$ | 0.350 | 0.197 |
| $(32, 4, 32, 20)$ [prod] | 0.05354 | 2.464 | 1 | 0.361 (0.282) | $-0.272$ | 0.1234 | 0.3217 | $+0.979$ | $-0.313$ | 0.340 | 0.191 |
| $(32, 4, 40, 24)$ | 0.05354 | 2.413 | 1 | 0.329 (0.249) | $-0.241$ | 0.1280 | 0.3286 | $+0.965$ | $-0.296$ | 0.353 | 0.200 |
| $(32, 4, 48, 24)$ | 0.05354 | 2.384 | 1 | 0.311 (0.230) | $-0.222$ | 0.1310 | 0.3324 | $+0.956$ | $-0.287$ | 0.361 | 0.206 |

**Mechanism of Matsubara box convergence:** Separating $N_\nu$ and $M_b$ at $U/t = 7, t' = -0.15, p = 0.10, T = 0.15t$ shows that the bosonic cutoff $M_b$ is already converged to $< 0.1\%$ by $M_b = 16$: at $N_\nu = 32$, $(32, 12)$, $(32, 16)$, and $(32, 20)$ give $\xi = 1.7800, 1.7802, 1.7809$ and $\Delta\mathrm{Im}\Sigma_X = +0.0210, +0.0210, +0.0207$ respectively. In contrast, the **fermionic** frequency box $N_\nu$ in the bare-box Hedin Bethe-Salpeter equation controls an $O(1/\nu_{\max})$ convergence in $\nu_{\max} = (2N_\nu - 1)\pi T$: truncating $N_\nu$ underestimates high-frequency local screening in $(1 + U\tilde\chi_{\mathrm{loc}}^{\mathrm{box}})$ and **systematically biases small boxes toward larger $\xi$, more negative $\Delta\mathrm{Im}\Sigma$, and artificial dips near phase boundaries**. At $T = 0.07t$, $(16, 12)$ has $\nu_{\max} = 6.82t < U$ and even $(32, 20)$ reaches only $\nu_{\max} = 13.85t$; we therefore adopt **$(32, 20)$ for $T \ge 0.10t$** ($\nu_{\max} \ge 19.8t$) and **$(48, 24)$ for $T = 0.07t$** ($\nu_{\max} = 20.9t$) as our production boxes, and verify every boundary up to $(40, 24)$–$(56, 24)$ in Table 2b.

**Table 2b: Systematic Frequency-Box Convergence of All Pseudogap Boundaries and Key Regimes ($U/t = 7$, $L=32, N_b=4$ unless noted).**

| Parameter Point $(t', t'', p, T)$ | $(16,12)$ $d_{\mathrm{AN}}$ / $\Delta\mathrm{Im}\Sigma_X$ | $(24,16)$ $d_{\mathrm{AN}}$ / $\Delta\mathrm{Im}\Sigma_X$ | $(32,20)$ $d_{\mathrm{AN}}$ / $\Delta\mathrm{Im}\Sigma_X$ | $(40,24)$ or $(48,24)$ $d_{\mathrm{AN}}$ / $\Delta\mathrm{Im}\Sigma_X$ | Extra $(48,24)$ / $(56,24)$ | Converged Status |
|---|---|---|---|---|---|---|
| $(-0.15, 0, 0.10, 0.15)$ | 0.234 / $-0.046$ (`PG=1`) | **0.000** / $+0.001$ | **0.000** / $+0.021$ | **0.000** / $+0.032$ $(40,24)$ | **0.000** / $+0.039$ $(48,24)$ | **Metallic (`PG=0`); withdrawn** |
| $(-0.15, 0, 0.1088, 0.15)$ | 0.000 / $-0.001$ | 0.000 / $+0.041$ | 0.000 / $+0.059$ | 0.000 / $+0.069$ $(40,24)$ | — | Metallic (`PG=0`, matches $N_c=8$) |
| $(-0.15, 0, 0.0614, 0.15)$ | 0.244 / $-0.203$ | 0.177 / $-0.139$ | 0.148 / $-0.111$ | 0.133 / $-0.096$ $(40,24)$ | — | **Robust `PG=1`** (matches $N_c=8$) |
| $(-0.15, 0, 0.04, 0.15)$ | 0.279 / $-0.222$ | 0.213 / $-0.154$ | 0.184 / $-0.125$ | 0.168 / $-0.110$ $(40,24)$ | — | **Robust `PG=1`** |
| $(-0.15, 0, 0.10, 0.13)$ | — | 0.114 / $-0.084$ | 0.079 / $-0.055$ | 0.061 / $-0.039$ $(40,24)$ | — | **`PG=1`** ($T^*_{\min} \in (0.13, 0.15)t$) |
| $(-0.15, 0, 0.10, 0.12)$ | — | 0.208 / $-0.146$ | 0.164 / $-0.110$ | 0.141 / $-0.091$ $(40,24)$ | — | **Robust `PG=1`** |
| $(-0.15, 0, 0.10, 0.10)$ | 0.550 / $-0.467$ | 0.418 / $-0.329$† | 0.361 / $-0.272$ | 0.329 / $-0.241$ $(40,24)$ | 0.311 / $-0.222$ $(48,24)$ | **Robust `PG=1`** ($d^{\mathrm{alt}}=0.230$) |
| $(-0.15, 0, 0.11, 0.10)$ | 0.441 / $-0.369$ | 0.307 / $-0.246$ | 0.248 / $-0.195$ | 0.214 / $-0.168$ $(40,24)$ | 0.196 / $-0.151$ $(48,24)$ | **Robust `PG=1`** ($d^{\mathrm{alt}}=0.130$) |
| $(-0.15, 0, 0.12, 0.10)$ | 0.314 / $-0.267$ | 0.183 / $-0.160$ | 0.125 / $-0.116$ | 0.095 / $-0.092$ $(40,24)$ | 0.069 / $-0.068$ $(56,24)$ | **`PG=1`** (boundary; $p^* \in (0.12,0.13)$) |
| $(-0.15, 0, 0.13, 0.10)$ | 0.180 / $-0.167$ (`PG=1`) | 0.061 / $-0.077$ | **0.000** / $-0.039$ | **0.000** / $-0.019$ $(40,24)$ | — | **Metallic (`PG=0`); $p^*$ revised** |
| $(-0.15, 0, 0.14, 0.10)$ | 0.000 / $-0.075$ | 0.000 / $-0.001$ | 0.000 / $+0.031$ | — | — | Metallic (`PG=0`) |
| $(-0.15, 0, 0.12, 0.07)$ | — | — | 0.494 / $-0.484$ | 0.157 / $-0.393$ $(48,24)$ | 0.134 / $-0.370$ $(56,24)$ | **Robust `PG=1`** ($d^{\mathrm{alt}}=0.132$) |
| $(-0.15, 0, 0.13, 0.07)$ | — | — | 0.114 / $-0.348$ | 0.035 / $-0.271$ $(48,24)$ | 0.021 / $-0.252$ $(56,24)$ | Borderline `PG=1` ($p^*(0.07)\in(0.12,0.14)$) |
| $(-0.15, 0, 0.14, 0.07)$ | — | 0.102 / $-0.297$ | 0.022 / $-0.221$ | **0.000** / $-0.157$ $(48,24)$ | — | **Metallic (`PG=0`)** |
| $(-0.15, 0, 0.18, 0.07)$ | $\tilde\varepsilon=-0.162$ | $\tilde\varepsilon=-0.086$ | $\tilde\varepsilon=-0.058$ | $\tilde\varepsilon=-0.036$ $(48,24)$ | $d_{\mathrm{AN}}=0$ all | Hole FS (below $p_{\mathrm{FS}}$) |
| $(-0.15, 0, 0.20, 0.07)$ | — | $\tilde\varepsilon=+0.077$ | $\tilde\varepsilon=+0.088$ | $\tilde\varepsilon=+0.096$ $(48,24)$ | $d_{\mathrm{AN}}=0$ all | Electron FS ($p_{\mathrm{FS}} \approx 0.185\text{--}0.19$) |
| $(-0.30, 0, 0.05, 0.15)$ | 0.020 / $-0.006$ (`PG=1`) | **0.002** / $+0.041$ | **0.000** / $+0.062$ | **0.000** / $+0.073$ $(40,24)$ | — | **Metallic (`PG=0`); withdrawn** |
| $(-0.30, 0, 0.05, 0.12)$ | — | — | 0.204 / $+0.025$ | 0.189 / $+0.042$ $(40,24)$ | — | **`PG=1`** ($T^*_{\min} \in (0.12, 0.15)t$) |
| $(-0.30, 0, 0.05, 0.10)$ | 0.568 / $-0.204$ | 0.484 / $-0.100$ | 0.445 / $-0.055$ | 0.423 / $-0.032$ $(40,24)$ | — | **Robust `PG=1`** ($d^{\mathrm{alt}}=0.248$) |
| $(-0.30, 0, 0.10, 0.07)$ | — | 0.311 / $-0.430$ | 0.231 / $-0.336$ | 0.165 / $-0.256$ $(48,24)$ | — | **Robust `PG=1`** ($d^{\mathrm{alt}}=0.115$) |
| $(-0.30, 0, 0.12, 0.07)$ | — | 0.151 / $-0.288$ | 0.100 / $-0.209$ | 0.060 / $-0.142$ $(48,24)$ | 0.051 / $-0.125$ $(56,24)$ | **`PG=1`** |
| $(-0.30, 0, 0.13, 0.07)$ | — | — | 0.066 / $-0.131$ | 0.034 / $-0.073$ $(48,24)$ | 0.027 / $-0.058$ $(56,24)$ | Weak `PG=1` ($p^*(0.07)\in(0.12,0.14)$) |
| $(-0.30, 0, 0.14, 0.07)$ | — | — | 0.042 / $-0.054$ | **0.017** / $-0.005$ $(48,24)$ | — | **Metallic (`PG=0`)** |
| $(-0.30, 0, 0.15, 0.07)$ | 0.130 / $-0.137$ (`PG=1`) | 0.049 / $-0.031$ | 0.022 / $+0.016$ | **0.011** / $+0.041$ $(40,24)$ | **0.003** / $+0.057$ $(48,24)$ | **Metallic (`PG=0`); withdrawn** |
| $(-0.30, 0, 0.20, 0.07)$ | 0.038 / $+0.157$ (`PG=1`) | **0.001** / $+0.190$ | **0.000** / $+0.206$ | **0.000** / $+0.221$ $(48,24)$ | — | **Metallic (`PG=0`); withdrawn** |
| $(0.00, 0, 0.05, 0.18)$ | 0.162 / $-0.068$ | 0.125 / $-0.026$ | 0.111 / $-0.008$ | 0.103 / $+0.001$ $(40,24)$ | — | `PG=1` (shallow, $d^{\mathrm{alt}}=0$) |
| $(+0.20, 0, 0.10, 0.10)$ | $d_{\mathrm{N}}=0.583$ ($d_{\mathrm{AN}}=0$) | $d_{\mathrm{N}}=0.363$ ($0$) | $d_{\mathrm{N}}=0.237$ ($0$) | $d_{\mathrm{N}}=0.176$ ($0$) $(40,24)$ | — | **Robust nodal hot-spot gap** |
| $(-0.05,+0.15,0.08,0.10)$ | 0.343 / $-0.224$ | 0.193 / $-0.121$ | 0.130 / $-0.079$ | 0.099 / $-0.056$ $(40,24)$ | — | **Robust `PG=1`** (Series I lo) |
| $(-0.25,-0.05,0.08,0.10)$ | 0.696 / $-0.595$ | 0.680 / $-0.440$ | 0.643 / $-0.374$ | 0.621 / $-0.339$ $(40,24)$ | — | **Robust `PG=1`** (Series I hi) |
| $(-0.30,+0.10,0.08,0.10)$ | 0.000 / $+0.255$ | 0.000 / $+0.295$ | 0.000 / $+0.311$ | — | — | **Robust `PG=0`** (weak nest) |
| $(0.00,-0.20,0.08,0.10)$ | 0.000 / $+0.487$ | 0.000 / $+0.482$ | 0.000 / $+0.481$ | — | — | **Robust `PG=0`** (remote VHS) |

*(† $L=64$ row from Table 2a; at $L=32$, $(32,20)$ and $(40,24)$ give identical $d_{\mathrm{AN}}$ and $\Delta\mathrm{Im}\Sigma_X$ to 4 digits. For $(-0.15, 0, 0.10, 0.15)$, $\Delta\mathrm{Im}\Sigma_{\mathrm{AN}}$ at $\mathbf{k}_{\mathrm{AN}}$ also flips sign: $-0.028$ at $(16,12) \to +0.085, +0.102, +0.111, +0.117$ at $(24,16), (32,20), (40,24), (48,24)$.)*

**Table 2c: TPSC+ Classical Convergence at Vilk `2602.06298` Benchmark ($U/t=7, t'=0, p=0.04, T=0.15t$).**

| Grid $(L, N_f, M_b, N_\tau)$ | $D$ | $\xi_{\mathrm{OZ}}$ | $\xi_{\mathrm{curv}}$ | $d_{\mathrm{AN}}^{\mathrm{Pad\acute{e}}}$ | $\Delta\mathrm{Im}\Sigma_X$ | $A_{\mathrm{AN}}(0)$ | $A_{\mathrm{N}}(0)$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| $(64, 64, 64, 128)$ [prod] | 0.09192 | 9.668 | 9.722 | 0.465 | $-0.2394$ | 0.1863 | 0.3149 |
| $(64, 128, 128, 256)$ [+1 finer $\tau$] | 0.09192 | 9.667 | 9.720 | 0.462 | $-0.2394$ | 0.1863 | 0.3150 |
| $(128, 64, 64, 128)$ [+1 finer $L$] | 0.09192 | 9.728 | 9.762 | 0.472 | $-0.2394$ | 0.1848 | 0.3154 |

---

## 4. Quantitative Decoupling of Nesting vs. Antinodal VHS at $U/t = 7$

### 4.1 $t'$-Scans at Fixed $p = 0.05$ and $p = 0.10$ ($T = 0.10t$): Momentum-Selector Inversion & Mott Enhancement

**Table 3: $U/t = 7, p = 0.05, T = 0.10t$ — Box-Converged $\lambda$-D$\Gamma$A $(32,20)$ vs. TPSC+ ($U/t = 7$ and $U/t = 4$).**

| $t'/t$ | $N_{\mathrm{geom}}$ | $P_\parallel$ | $\rho_{\mathrm{AN}}$ | $\lambda$-D$\Gamma$A $\xi$ | $\lambda$-D$\Gamma$A `PG` / $d_{\mathrm{AN}}$ ($d_{\mathrm{N}}$) | $\lambda$-D$\Gamma$A $\Delta\mathrm{Im}\Sigma_X$ | $\lambda$-D$\Gamma$A $\mathrm{Im}\Sigma_X(i\omega_0)$ | $\lambda$-D$\Gamma$A $\varepsilon^*_{\mathrm{VHS}}$ / $\tilde\varepsilon_{(\pi,0)}$ | TPSC+ ($U=7$) $\xi$ / $d_{\mathrm{AN}}$ ($d_{\mathrm{N}}$) | TPSC+ ($U=4$) $\xi$ / $d_{\mathrm{AN}}$ ($d_{\mathrm{N}}$) |
|---:|---:|---:|---:|---:|:---:|---:|---:|---:|:---:|:---:|
| $-0.30$ | 0.234 | 0.149 | 0.091 | 5.34 | **1** / 0.445 (0.000) | $-0.055$ | $-2.20$ | $-0.149$ / $+0.867$ | 1.01 / 0.000 (0.000) | 0.41 / 0.000 (0.000) |
| $-0.25$ | 0.281 | 0.206 | 0.099 | 7.58 | **1** / 0.623 (0.000) | $-0.219$ | $-2.41$ | $+0.029$ / $+0.829$ | — | — |
| $-0.20$ | 0.340 | 0.279 | 0.107 | 9.86 | **1** / 0.686 (0.000) | $-0.360$ | $-2.57$ | $+0.202$ / $+0.636$ | 3.54 / **0.038** (0.000) | — |
| $-0.15$ | 0.409 | 0.366 | 0.114 | 11.83 | 0* / 0.772 (0.492) | $-0.460$ | $-2.66$ | $+0.371$ / $+0.308$ | 6.92 / **0.419** (0.000) | 3.35 / **0.339** (0.000) |
| $-0.10$ | 0.487 | 0.464 | 0.118 | 13.42 | 0* / 0.794 (0.602) | $-0.508$ | **$-2.68$** | $+0.533$ / $-0.117$ | — | — |
| $0.00$ | 0.734 | 0.734 | 0.115 | 15.46 | 0* / 0.795 (0.716) | $-0.429$ | $-2.45$ | $+0.839$ / $-0.990$ | 34.74 / 0.812 (0.837) | 32.52 / 0.747 (0.527) |
| $+0.10$ | 0.638 | 0.622 | 0.101 | 15.62 | 0* / 0.806 (0.764) | $-0.168$ | $-1.95$ | $+1.113$ / $-1.459$ | 39.97 / 0.801 (0.848) | — |
| $+0.15$ | 0.456 | 0.428 | 0.092 | — | — | — | — | — | — | 19.25 / 0.000 (0.000) |
| $+0.20$ | 0.333 | 0.293 | 0.084 | 12.78 | 0* / 0.730 (0.705) | $+0.142$ | $-1.37$ | $+1.345$ / $-1.261$ | 27.96 / 0.000 (0.166) | — |

*(Note: `0*` marks the deep low-$T$ full-FS AFM-precursor regime where both $d_{\mathrm{AN}} \ge 0.02$ and $d_{\mathrm{N}} \ge 0.02$.)*

Three mechanisms are directly quantified in Table 3:
1. **Strong-coupling Mott/vertex enhancement at $t' = -0.30$:** Both $U=4$ TPSC+ ($\xi = 0.41$) and $U=7$ TPSC+ ($\xi = 1.01$) give `PG = 0` at $t' = -0.30$ because bare nesting is weak ($P_\parallel = 0.149$). Local DMFT Mott correlations and vertex renormalization in $\lambda$-D$\Gamma$A boost $\xi$ by $5.3\times$ to $5.34$ ($5.18$ at $(40,24)$) and open a deep pure-antinodal pseudogap ($d_{\mathrm{AN}} = 0.445$, $d_{\mathrm{AN}}^{\mathrm{alt}} = 0.274$, $d_{\mathrm{N}} = 0$).
2. **Self-energy pole crossing at low doping:** As $t'$ sweeps $[-0.30, +0.20]$ at $p = 0.05$, $|\mathrm{Im}\Sigma_X(i\omega_0)|$ peaks at $2.68t$ ($|\mathrm{Im}\Sigma_X(\omega=0)| = 3.62t$) at $t' = -0.10$ (just above the Hartree VHS crossing $\varepsilon^*_{\mathrm{VHS}} = 0$ near $t' \approx -0.26$), while $\mathrm{Re}\Sigma_{\mathrm{dyn}}((\pi,0), 0) = \tilde\varepsilon_{(\pi,0)} - \varepsilon^*_{\mathrm{VHS}}$ flips sign from $+1.02t$ ($t'=-0.30$) through $-0.06t$ ($t'=-0.15$) to $-2.61t$ ($t'=+0.20$). This is the Kramers-Kronig signature of the low-frequency antinodal self-energy pole (`2001.00019`, `2610.12339`), not a coherent metallic Lifshitz transition.
3. **Particle-hole asymmetry at $t' = +0.20$:** Even with $\xi = 12.78$ ($\lambda$-D$\Gamma$A) and $\xi = 27.96$ (TPSC+), the antinodal scattering slope turns positive ($\Delta\mathrm{Im}\Sigma_X = +0.142$ in $\lambda$-D$\Gamma$A; $+0.231$ and $d_{\mathrm{AN}} = 0$ in TPSC+) while the node develops a strong gap ($d_{\mathrm{N}} = 0.705$ in $\lambda$-D$\Gamma$A, $0.166$ in TPSC+).

**Table 4: Momentum-Space Selector Inversion at $U/t = 7, p = 0.10, T = 0.10t$ (Box-Converged $\lambda$-D$\Gamma$A $(32,20)$).**

| $t'/t$ | $N_{\mathrm{geom}}$ | $P_\parallel$ | $\rho_{\mathrm{AN}}$ | $\xi$ | `PG` ($\mathcal{C}_1$) | $d_{\mathrm{AN}}$ ($d_{\mathrm{AN}}^{\mathrm{alt}}$) | $d_{\mathrm{N}}$ | $\Delta\mathrm{Im}\Sigma_X$ | $A_{\mathrm{AN}}(0)$ | $A_{\mathrm{N}}(0)$ | $\varepsilon^*_{\mathrm{VHS}}$ | $\tilde\varepsilon_{(\pi,0)}$ |
|---:|---:|---:|---:|---:|:---:|---:|---:|---:|---:|---:|---:|---:|
| $-0.30$† | 0.255 | 0.157 | 0.102 | 1.43 | 1‡ | 0.033 (0.000) | 0.000 | $-0.053$ | 0.1526 | 0.5152 | $+0.450$ | $+0.051$ |
| $-0.20$ | 0.331 | 0.267 | 0.116 | 2.13 | **1** | 0.314 (0.234) | 0.000 | $-0.239$ | 0.1275 | 0.3354 | $+0.814$ | $-0.122$ |
| $-0.15$ | 0.342 | 0.303 | 0.120 | 2.46 | **1** | **0.361** (0.282) | 0.000 | **$-0.272$** | **0.1234** | 0.3217 | $+0.979$ | $-0.313$ |
| $0.00$ | 0.308 | 0.308 | 0.106 | 4.11 | 0 | 0.000 (0.000) | **0.182** | $-0.105$ | 0.1406 | 0.2761 | $+1.400$ | $-0.836$ |
| $+0.10$ | 0.521 | 0.514 | 0.089 | 6.22 | 0 | 0.000 (0.000) | **0.192** | $+0.127$ | 0.1982 | 0.2383 | $+1.617$ | $-0.747$ |
| $+0.20$ | 0.390 | 0.363 | 0.073 | **6.70** | 0 | **0.000** (0.000) | **0.237** | **$+0.319$** | **0.4489** | 0.2281 | $+1.763$ | $-0.269$ |

*(† Evaluated at $L=64$ to resolve a discrete $L=32$ $\mathbf{k}_{\mathrm{AN}}$ grid jump near the saddle point; ‡ borderline: at $L=64, (40,24)$ this shallow dip drops to $0.0175 < 0.02$, `PG = 0`. At $t' = -0.20$, $(40,24)$ gives $d_{\mathrm{AN}} = 0.283, d_{\mathrm{AN}}^{\mathrm{alt}} = 0.202$.)*

Table 4 demonstrates cleanly at box-converged $(32,20)$ (and $(40,24)$, Table 2b) that nesting and large $\xi$ alone do not produce an antinodal pseudogap: moving from $t' = -0.15$ to $t' = +0.20$ increases $\xi$ by $2.72\times$ ($2.46 \to 6.70$) and raises $P_\parallel$ ($0.303 \to 0.363$), yet closes the antinodal pseudogap completely ($d_{\mathrm{AN}}: 0.361 \to 0.000$, $\Delta\mathrm{Im}\Sigma_X: -0.272 \to +0.319$) and transfers the spectral gap to the nodal hot spots ($d_{\mathrm{N}}: 0.000 \to 0.237$) as the antinodal VHS recedes ($\varepsilon^*_{\mathrm{VHS}} = +1.763t$, $\rho_{\mathrm{AN}}: 0.120 \to 0.073$).

### 4.2 Controlled $t''$ Decoupling Experiment at $U/t = 7, p = 0.08, T = 0.10t$

Exploiting $\varepsilon_{(\pi,0)} = 4(t' - t'')$, **Series I** fixes $\varepsilon_{(\pi,0)} = -0.80t$ while sweeping $t'' \in [+0.15t, -0.05t]$ ($t' = -0.20 + t''$), and **Series II** sweeps $t' + t'' = -0.20t$ across $\varepsilon_{(\pi,0)} \in [-1.60t, +0.80t]$.

**Table 5: Controlled $t''$ Decoupling at $U/t = 7, p = 0.08, T = 0.10t$ (Box-Converged $\lambda$-D$\Gamma$A $(32,20)$ vs. TPSC+).**

| Series & $(t', t'')$ | $\varepsilon_{(\pi,0)}$ | $\Delta_{\mathrm{VHS}}^{(0)}$ | $N_{\mathrm{geom}}$ | $P_\parallel$ | $\rho_{\mathrm{AN}}$ | $\lambda$-D$\Gamma$A $\xi$ | `PG` / $d_{\mathrm{AN}}$ ($d_{\mathrm{AN}}^{\mathrm{alt}}$) | $d_{\mathrm{N}}$ | $\Delta\mathrm{Im}\Sigma_X$ | $\varepsilon^*_{\mathrm{VHS}}$ | $\tilde\varepsilon_{(\pi,0)}$ | TPSC+ $\xi$ / $d_{\mathrm{AN}}$ |
|---|---:|---:|---:|---:|---:|---:|:---:|---:|---:|---:|---:|:---:|
| **I:** $(-0.05, +0.15)$ | $-0.80$ | $-0.418$ | 0.218 | 0.113 | 0.093 | 1.69 | **1** / 0.130 (0.075) | 0.000 | $-0.079$ | $+0.223$ | $+0.576$ | 0.82 / 0.000 |
| **I:** $(-0.10, +0.10)$ | $-0.80$ | $-0.332$ | 0.252 | 0.157 | 0.099 | 2.30 | **1** / 0.211 (0.128) | 0.000 | $-0.182$ | $+0.363$ | $+0.555$ | 0.98 / 0.000 |
| **I:** $(-0.15, +0.05)$ | $-0.80$ | $-0.248$ | 0.294 | 0.212 | 0.106 | 3.16 | **1** / 0.518 (0.433) | 0.000 | $-0.272$ | $+0.495$ | $+0.401$ | 1.16 / 0.000 |
| **I:** $(-0.20,  0.00)$ | $-0.80$ | $-0.167$ | 0.340 | 0.275 | 0.113 | 4.42 | **1** / 0.502 (0.410) | 0.000 | $-0.339$ | $+0.614$ | $+0.120$ | 1.48 / 0.000 |
| **I:** $(-0.25, -0.05)$ | $-0.80$ | $-0.089$ | 0.379 | 0.337 | 0.118 | **6.25** | **1** / **0.643** (0.561) | 0.000 | **$-0.374$** | $+0.715$ | $-0.259$ | 2.08 / 0.000 |
| **II:** $(-0.30, +0.10)$ | $-1.60$ | $-0.771$ | 0.148 | 0.035 | 0.072 | **0.52** | **0** / **0.000** (0.000) | 0.000 | $+0.311$ | $-0.391$ | $-0.123$ | 0.57 / 0.000 |
| **II:** $(-0.25, +0.05)$ | $-1.20$ | $-0.446$ | 0.212 | 0.110 | 0.091 | 1.86 | **1** / 0.253 (0.120) | 0.000 | $-0.016$ | $+0.123$ | $+0.444$ | 0.36 / 0.000 |
| **II:** $(-0.15, -0.05)$ | $-0.40$ | $+0.072$ | 0.400 | 0.396 | 0.117 | 8.58 | 0* / 0.733 (0.654) | 0.341 | $-0.363$ | $+1.035$ | $-0.928$ | 7.87 / **0.450** |
| **II:** $(-0.10, -0.10)$ | $0.00$ | $+0.332$ | 0.597 | 0.586 | 0.095 | 11.96 | 0 / 0.000 (0.000) | 0.649 | $-0.040$ | $+1.382$ | $-1.534$ | 26.73 / 0.000 |
| **II:** $( 0.00, -0.20)$ | $+0.80$ | $+0.989$ | 0.173 | 0.106 | 0.058 | **3.91** | **0** / **0.000** (0.000) | 0.000 | **$+0.481$** | $+1.781$ | $+0.084$ | 1.42 / 0.000 |

Table 5 confirms both halves of the two-factor mechanism at box-converged $(32,20)$ (and $(40,24)$, Table 2b):
- **Nesting drives $\xi$ and scattering amplitude:** Along Series I, $|\varepsilon^*_{\mathrm{VHS}}|$ *increases* $3.2\times$ ($+0.223 \to +0.715$) while $\xi$ rises $3.70\times$ ($1.69 \to 6.25$), $|\Delta\mathrm{Im}\Sigma_X|$ rises $4.7\times$ ($-0.079 \to -0.374$), and $d_{\mathrm{AN}}$ rises $4.9\times$ ($0.130 \to 0.643$, $d_{\mathrm{N}}=0$), tracking $P_\parallel: 0.113 \to 0.337$ (with $\Delta_{\mathrm{VHS}}^{(0)}$ also approaching zero at fixed $p$). Conversely, Series II $(-0.30, +0.10)$ sits close to both the Hartree and interacting VHS ($\varepsilon^*_{\mathrm{VHS}} = -0.391t, \tilde\varepsilon_{(\pi,0)} = -0.123t$) yet remains metallic ($d_{\mathrm{AN}} = 0, \Delta\mathrm{Im}\Sigma_X = +0.311$) because $P_\parallel = 0.035$ suppresses $\xi$ to $0.52$.
- **Antinodal VHS proximity selects the antinodal pseudogap:** Series II $(0.00, -0.20)$ has $\xi = 3.91$ ($2.3\times$ larger than Series I $(-0.05, +0.15)$'s $\xi = 1.69$) yet remains completely metallic at the antinode ($d_{\mathrm{AN}} = 0, \Delta\mathrm{Im}\Sigma_X = +0.481$) because $\rho_{\mathrm{AN}} = 0.058$ and $\Delta_{\mathrm{VHS}}^{(0)} = +0.989t$ remove the VHS from the Fermi level.
- **Mott/vertex amplification:** In TPSC+, all five Series I points remain metallic ($d_{\mathrm{AN}} = 0, \xi \le 2.08$), showing that local DMFT Mott/vertex renormalization is indispensable across this cuprate band-structure cut.

---

## 5. Box-Converged TDL Phase Map ($p^*$ vs. $p_{\mathrm{FS}}$) and Matched Cluster Comparison

### 5.1 Thermodynamic-Limit $(p, T, t')$ Crossover Map at $U/t = 7$

**Table 6: Box-Converged TDL $\lambda$-D$\Gamma$A Phase-Boundary Map at $U/t = 7$ ($L=32, N_b=4$; $(32,20)$ for $T \ge 0.10t$, $(48,24)$ for $T = 0.07t$).**

| $t'/t$ | $p$ | $T/t$ | Box | $\xi$ | `PG` ($\mathcal{C}_1$) | $d_{\mathrm{AN}}$ ($d_{\mathrm{N}}$) | $\Delta\mathrm{Im}\Sigma_X$ | $\mathrm{Im}\Sigma_X(i\omega_0)$ | $\varepsilon^*_{\mathrm{VHS}}$ | $\tilde\varepsilon_{(\pi,0)}$ | $\beta G_C(\beta/2)$ | $\beta G_B(\beta/2)$ | Regime |
|---:|---:|---:|:---:|---:|:---:|---:|---:|---:|---:|---:|---:|---:|---|
| $-0.15$ | 0.04 | 0.15 | $(32,20)$ | 6.09 | **1** | 0.183 (0.000) | $-0.125$ | $-2.44$ | $+0.179$ | $+0.101$ | 0.306 | 0.170 | Pure AN PG (pole shift) |
| $-0.15$ | 0.04 | 0.22 | $(32,20)$ | 2.56 | 0 | 0.000 (0.000) | $-0.115$ | $-2.41$ | $+0.144$ | $-0.040$ | 0.340 | 0.233 | Above $T^*_{\min}$ |
| $-0.15$ | 0.0614 | 0.15 | $(32,20)$ | 4.22 | **1** | 0.148 (0.000) | $-0.111$ | $-2.29$ | $+0.490$ | $-0.151$ | 0.334 | 0.193 | Pure AN PG (matches $N_c=8$!) |
| $-0.15$ | 0.10 | 0.10 | $(32,20)$ | 2.46 | **1** | 0.361 (0.000) | $-0.272$ | $-2.08$ | $+0.979$ | $-0.313$ | 0.340 | 0.191 | Deep pure AN PG (hole FS) |
| $-0.15$ | 0.10 | 0.12 | $(32,20)$ | 2.18 | **1** | 0.164 (0.000) | $-0.110$ | $-1.92$ | $+0.942$ | $-0.352$ | 0.395 | 0.233 | Pure AN PG |
| $-0.15$ | 0.10 | 0.13 | $(32,20)$ | 2.03 | **1** | 0.079 (0.000) | $-0.055$ | $-1.87$ | $+0.926$ | $-0.360$ | 0.415 | 0.250 | Near $T^*_{\min}$ onset |
| $-0.15$ | 0.10 | 0.15 | $(32,20)$ | 1.78 | **0** | **0.000** (0.000) | **$+0.021$** | $-1.81$ | $+0.896$ | $-0.358$ | 0.442 | 0.278 | Metallic (above $T^*_{\min}$) |
| $-0.15$ | 0.1088 | 0.15 | $(32,20)$ | 1.42 | **0** | **0.000** (0.000) | **$+0.059$** | $-1.69$ | $+0.960$ | $-0.362$ | 0.476 | 0.302 | Metallic (matches $N_c=8$!) |
| $-0.15$ | 0.10 | 0.20 | $(32,20)$ | 1.33 | 0 | 0.000 (0.000) | $+0.082$ | $-1.76$ | $+0.837$ | $-0.306$ | 0.463 | 0.318 | Metal |
| $-0.15$ | 0.11 | 0.10 | $(32,20)$ | 1.52 | **1** | 0.248 (0.000) | $-0.195$ | $-1.90$ | $+1.051$ | $-0.348$ | 0.388 | 0.227 | Pure AN PG ($p$-scan) |
| $-0.15$ | 0.12 | 0.10 | $(32,20)$ | 0.64 | **1** | 0.125 (0.000) | $-0.116$ | $-1.72$ | $+1.107$ | $-0.355$ | 0.442 | 0.265 | Pure AN PG (0.069 at $(56,24)$) |
| $-0.15$ | 0.13 | 0.10 | $(32,20)$ | 0.67 | **0** | **0.000** (0.000) | $-0.039$ | $-1.54$ | $+1.151$ | $-0.339$ | 0.502 | 0.302 | Just above $p^*(0.10)$ |
| $-0.15$ | 0.14 | 0.10 | $(32,20)$ | 1.31 | 0 | 0.000 (0.000) | $+0.030$ | $-1.37$ | $+1.184$ | $-0.305$ | 0.565 | 0.337 | Metal (hole FS) |
| $-0.15$ | 0.12 | 0.07 | $(48,24)$ | 1.07 | **1** | 0.157 (0.000) | $-0.393$ | $-1.97$ | $+1.144$ | $-0.336$ | 0.351 | 0.215 | Pure AN PG (0.134 at $(56,24)$) |
| $-0.15$ | 0.13 | 0.07 | $(48,24)$ | 2.42 | **1** | 0.035 (0.000) | $-0.271$ | $-1.73$ | $+1.183$ | $-0.335$ | 0.416 | 0.255 | Near $p^*(0.07)$ (0.021 at $(56,24)$) |
| $-0.15$ | 0.14 | 0.07 | $(48,24)$ | 1.94 | 0 | 0.000 (0.000) | $-0.157$ | $-1.51$ | $+1.210$ | $-0.302$ | 0.489 | 0.292 | Above $p^*(0.07)$ (hole FS) |
| $-0.15$ | 0.1731 | 0.15 | $(32,20)$ | 0.80 | 0 | 0.000 (0.000) | $+0.264$ | $-0.98$ | $+1.208$ | $-0.152$ | 0.746 | 0.458 | Metal (matches $N_c=8$!) |
| $-0.15$ | 0.18 | 0.07 | $(48,24)$ | 1.95 | 0 | 0.000 (0.000) | $+0.139$ | $-0.81$ | $+1.262$ | **$-0.036$** | 0.813 | 0.411 | Metal, just below $p_{\mathrm{FS}}$ |
| $-0.15$ | 0.18 | 0.10 | $(32,20)$ | 1.24 | 0 | 0.000 (0.000) | $+0.216$ | $-0.85$ | $+1.257$ | $-0.079$ | 0.821 | 0.447 | Metal (note $\beta G_C$ max!) |
| $-0.15$ | 0.18 | 0.15 | $(32,20)$ | 0.75 | 0 | 0.000 (0.000) | $+0.275$ | $-0.92$ | $+1.222$ | $-0.118$ | 0.772 | 0.469 | Metal |
| $-0.15$ | 0.20 | 0.07 | $(48,24)$ | 2.15 | 0 | 0.000 (0.000) | $+0.200$ | $-0.60$ | $+1.272$ | **$+0.096$** | 0.963 | 0.451 | Fermi liquid, above $p_{\mathrm{FS}}$ |
| $-0.15$ | 0.22 | 0.07 | $(48,24)$ | 2.00 | 0 | 0.000 (0.000) | $+0.226$ | $-0.45$ | $+1.279$ | $+0.211$ | 1.075 | 0.482 | Fermi liquid (electron FS) |
| $-0.30$ | 0.05 | 0.10 | $(32,20)$ | 5.34 | **1** | 0.445 (0.000) | $-0.055$ | $-2.20$ | $-0.149$ | $+0.867$ | 0.286 | 0.148 | Pure AN PG (Mott enhanced) |
| $-0.30$ | 0.05 | 0.12 | $(32,20)$ | 4.17 | **1** | 0.204 (0.000) | $+0.025$ | $-2.19$ | $-0.164$ | $+0.553$ | 0.326 | 0.183 | Pure AN PG (0.189 at $(40,24)$) |
| $-0.30$ | 0.05 | 0.15 | $(32,20)$ | 2.99 | **0** | **0.000** (0.000) | **$+0.062$** | $-2.22$ | $-0.186$ | $+0.282$ | 0.357 | 0.224 | Metallic (above $T^*_{\min}$) |
| $-0.30$ | 0.10 | 0.07 | $(48,24)$ | 1.61 | **1** | 0.165 (0.000) | $-0.255$ | $-2.10$ | $+0.471$ | $+0.512$ | 0.334 | 0.209 | Pure AN PG |
| $-0.30$ | 0.12 | 0.07 | $(48,24)$ | 0.74 | **1** | 0.060 (0.000) | $-0.141$ | $-1.82$ | $+0.617$ | $+0.129$ | 0.428 | 0.275 | Pure AN PG (0.051 at $(56,24)$) |
| $-0.30$ | 0.13 | 0.07 | $(48,24)$ | 1.15 | **1** | 0.034 (0.000) | $-0.073$ | $-1.66$ | $+0.672$ | $-0.014$ | 0.484 | 0.310 | Weak AN PG (0.027 at $(56,24)$) |
| $-0.30$ | 0.14 | 0.07 | $(48,24)$ | 0.83 | **0** | 0.017 (0.000) | $-0.005$ | $-1.50$ | $+0.716$ | $-0.122$ | 0.543 | 0.345 | Above $p^*(0.07)$ (hole FS) |
| $-0.30$ | 0.15 | 0.07 | $(48,24)$ | 1.30 | **0** | 0.003 (0.000) | $+0.057$ | $-1.34$ | $+0.753$ | $-0.197$ | 0.606 | 0.379 | Metallic (hole FS) |
| $-0.30$ | 0.18 | 0.07 | $(48,24)$ | 1.30 | **0** | 0.000 (0.000) | $+0.184$ | $-0.96$ | $+0.833$ | $-0.280$ | 0.796 | 0.476 | Metallic (hole FS) |
| $-0.30$ | 0.20 | 0.07 | $(48,24)$ | 1.33 | **0** | **0.000** (0.000) | $+0.221$ | $-0.79$ | $+0.871$ | $-0.270$ | 0.912 | 0.531 | Metallic (hole FS, $p_{\mathrm{FS}}>0.20$) |
| $0.00$ | 0.05 | 0.15 | $(32,20)$ | 6.55 | 0* | 0.399 (0.040) | $-0.080$ | $-2.17$ | $+0.800$ | $-0.584$ | 0.326 | 0.167 | Full-FS AFM precursor |
| $0.00$ | 0.05 | 0.18 | $(32,20)$ | 4.10 | **1** | 0.111 (0.000) | $-0.008$ | $-2.13$ | $+0.783$ | $-0.426$ | 0.358 | 0.207 | Pure AN PG ($t'=0$ high-$T$) |
| $0.00$ | 0.05 | 0.22 | $(32,20)$ | 2.62 | 0 | 0.000 (0.000) | $-0.002$ | $-2.13$ | $+0.767$ | $-0.295$ | 0.374 | 0.241 | Above $T^*_{\min}$ |
| $0.00$ | 0.10 | 0.15 | $(32,20)$ | 2.34 | 0 | 0.000 (0.000) | $+0.130$ | $-1.48$ | $+1.314$ | $-0.466$ | 0.494 | 0.267 | Metal |
| $0.00$ | 0.15 | 0.07 | $(48,24)$ | 2.55 | 0 | 0.000 (0.000) | $+0.140$ | $-0.79$ | $+1.543$ | $-0.110$ | 0.754 | 0.343 | Metal (above $p^*$) |
| $+0.15$ | 0.05 | 0.15 | $(32,20)$ | 5.73 | 0* | 0.111 (0.041) | $+0.176$ | $-1.65$ | $+1.204$ | $-0.719$ | 0.395 | 0.187 | Nodal+AN hot-spot ($d_{\mathrm{AN}}=0$ at $(40,24)$) |
| $+0.15$ | 0.10 | 0.10 | $(32,20)$ | 6.90 | 0 | 0.000 (0.228) | $+0.234$ | $-0.94$ | $+1.700$ | $-0.541$ | 0.551 | 0.182 | Pure nodal hot-spot gap |
| $+0.15$ | 0.1243 | 0.15 | $(32,20)$ | 1.88 | 0 | 0.000 (0.000) | $+0.383$ | $-0.79$ | $+1.722$ | $+0.084$ | 0.717 | 0.337 | Metal (matches $N_c=8$!) |
| $+0.15$ | 0.15 | 0.07 | $(48,24)$ | 2.62 | 0 | 0.000 (0.000) | $+0.294$ | $-0.36$ | $+1.767$ | $+0.363$ | 0.944 | 0.352 | Fermi liquid |

Key TDL phase-diagram trends from Table 6:
- **Strict $p^* < p_{\mathrm{FS}}$ hierarchy at $t' < 0$:** At $t' = -0.15$, $p^*(T=0.10) \in (0.12, 0.13)$ and $p^*(T=0.07) \in (0.12, 0.14)$, strictly below the converged Lifshitz crossing $p_{\mathrm{FS}} \approx 0.185\text{--}0.19$ ($\tilde\varepsilon_{(\pi,0)}: -0.036t \to +0.096t$ from $p = 0.18 \to 0.20$). At $t' = -0.30$, shifting the VHS to higher hole doping keeps the FS hole-like past $p = 0.20$ ($\tilde\varepsilon_{(\pi,0)} = -0.270t$), yet weakened $(\pi,\pi)$ nesting caps $p^*(T=0.07) \in (0.12, 0.14)$ far below $p_{\mathrm{FS}}$. At $t' = 0$, the pure-antinodal PG closes before $p = 0.15$ even at $T = 0.07t$; at $t' = +0.15$, no pure-antinodal PG window appears.
- **Patch-averaging bias of $\beta G_C(\beta/2)$:** Even at $p = 0.18, t' = -0.15$ (well above $p^*$, with $d_{\mathrm{AN}} = 0$ and $\Delta\mathrm{Im}\Sigma_X > 0$ at all $T$), Gull's patch average $\beta G_C(\beta/2)$ turns over on cooling ($0.772$ at $T=0.15 \to 0.821$ at $T=0.10 \to 0.813$ at $T=0.07$).

### 5.2 Matched Small-Cluster CT-AUX DCA ($N_c = 4, 8$) vs. Box-Converged TDL $\lambda$-D$\Gamma$A

**Table 7: Direct Small-Cluster CT-AUX DCA ($N_c = 4$ and Gull `0909.1795` Betts 8A $N_c = 8$) vs. Matched Box-Converged TDL $\lambda$-D$\Gamma$A $(32,20)$ at $U/t = 7$.**

| Cluster & Tag | $t'/t$ | $\mu$ ($\mu_{\mathrm{Gull}}$) | $T/t$ | $p = 1-n$ | $\langle\mathrm{sgn}\rangle$ | $n_C$ | $\beta G_C$ / $\beta G_B$ | DCA `PG` / $d_{\mathrm{AN}}$ | DCA $\Delta\mathrm{Im}\Sigma_C$ | $\varepsilon^{\mathrm{Gull}}_{\mathrm{VHS}}$ / $\varepsilon^*_{\mathrm{VHS}}$ | Matched TDL $(32,20)$: $\xi$ / `PG` / $d_{\mathrm{AN}}$ ($d_{\mathrm{N}}$) / $\Delta\mathrm{Im}\Sigma_X$ |
|---|---:|---:|---:|---:|---:|---:|:---:|:---:|---:|---:|:---|
| $N_c=4$ (`tp-15_T0.10`) | $-0.15$ | 2.00 ($-1.50$) | 0.10 | 0.0238 | 0.861 | — | 0.338 / 0.055 | 0 / 0.000 | $+0.601$ | $-2.268$ / $+0.817$ | $\xi=15.38$ / 0* / 0.772 (0.646) / $-0.399$ |
| $N_c=4$ (`tp-30_T0.14`) | $-0.30$ | 1.50 ($-2.00$) | 0.14 | 0.0644 | 0.737 | 0.460 | 0.393 / 0.296 | 0 / 0.000 | $+0.253$ | $-1.821$ / $+0.575$ | $\xi=2.62$ / 0 / 0.009 (0.000) / $+0.033$ |
| $N_c=4$ (`tp-15_T0.14`) | $-0.15$ | 1.60 ($-1.90$) | 0.14 | 0.0967 | 0.773 | 0.429 | 0.676 / 0.297 | 0 / 0.000 | $+0.322$ | $-0.626$ / $+0.961$ | $\xi=2.08$ / 0 / 0.000 (0.000) / $-0.027$ |
| $N_c=4$ (`tp00_T0.14`) | $0.00$ | 2.00 ($-1.50$) | 0.14 | 0.0553 | 0.853 | 0.452 | 0.615 / 0.049 | 0 / 0.000 | $+0.662$ | $-0.661$ / $+1.307$ | $\xi=7.17$ / 0* / 0.492 (0.138) / $-0.104$ |
| $N_c=4$ (`tp+15_T0.14`) | $+0.15$ | 2.20 ($-1.30$) | 0.14 | 0.0476 | 0.967 | 0.456 | 0.490 / 0.037 | 0 / 0.000 | $+0.503$ | $-0.709$ / $+1.733$ | — |
| **$N_c=8$** (`muG-2.1_T0.20`) | $-0.15$ | 1.40 ($-2.10$) | 0.20 | 0.1698 | 0.888 | 0.443 | 0.680 / 0.469 | 0 / 0.000 | $+0.366$ | $-0.237$ / $+0.906$ | — |
| **$N_c=8$** (`muG-2.1_T0.15`) | $-0.15$ | 1.40 ($-2.10$) | 0.15 | **0.1731** | 0.824 | 0.440 | 0.842 / 0.504 | **0** / 0.000 | $+0.394$ | **$-0.183$** / $+0.894$ | $\xi=0.80$ / **0** / 0.000 (0.000) / $+0.264$ |
| **$N_c=8$** (`muG-1.5_T0.20`) | $-0.15$ | 2.00 ($-1.50$) | 0.20 | 0.1074 | 0.940 | 0.482 | 0.505 / 0.429 | 0 / 0.000 | $+0.164$ | $-0.385$ / $+0.524$ | — |
| **$N_c=8$** (`muG-1.5_T0.15`) | $-0.15$ | 2.00 ($-1.50$) | 0.15 | **0.1088** | 0.876 | 0.479 | 0.623 / 0.467 | **0** / 0.000 | $+0.370$ | $-0.345$ / $+0.519$ | $\xi=1.42$ / **0** / 0.000 (0.000) / $+0.059$ |
| **$N_c=8$** (`muG-1.0_T0.15`) | $-0.15$ | 2.50 ($-1.00$) | 0.15 | **0.0614** | 0.936 | **0.501** | **0.367** / 0.411 | **1** / **0.028** | **$-0.163$** | $-0.639$ / **$+0.185$** | $\xi=4.22$ / **1** / **0.148** (0.000) / **$-0.111$** |
| **$N_c=8$** (`tp+15_T0.15`) | $+0.15$ | 2.20 ($-1.30$) | 0.15 | 0.1243 | 0.908 | **0.383** | 0.770 / 0.498 | **0** / 0.000 | $+0.404$ | $+0.368$ / $+1.465$ | $\xi=1.88$ / **0** / 0.000 (0.000) / $+0.383$ |

**Direct comparison of `0909.1795`, `1707.06602`/`2001.00019`, and box-converged TDL $\lambda$-D$\Gamma$A:**
1. **Reproduction of Gull `0909.1795` and agreement with TDL at $T = 0.15t$:** Our $N_c = 8$ Betts 8A runs match Gull et al. (`0909.1795`) quantitatively ($\mu_{\mathrm{Gull}} = -2.1t \to p = 0.1731$ near Gull's Lifshitz line; $\mu_{\mathrm{Gull}} = -1.5t \to p = 0.1088$ vs. Gull's $0.109$, metallic at $T=0.15t$; $\mu_{\mathrm{Gull}} = -1.0t \to p = 0.0614$ with $n_C = 0.501$, $\beta G_C < \beta G_B$, $\Delta\mathrm{Im}\Sigma_C = -0.163$, $d_{\mathrm{AN}} = 0.028$, near the Hartree VHS $\varepsilon^*_{\mathrm{VHS}} = +0.185t$). Once the $\lambda$-D$\Gamma$A frequency box is converged to $(32,20)$–$(48,24)$, TDL $\lambda$-D$\Gamma$A and $N_c = 8$ DCA **agree on all four matched $T = 0.15t$ points**: metallic at $p = 0.1731$, $p = 0.1088$ (and $p = 0.10$), and $(t'=+0.15, p=0.1243)$, and pure-antinodal `PG = 1` at $p = 0.0614$.
2. **Where small-cluster and TDL behavior diverges:** At $N_c = 4$, both solvers agree on `PG = 0` at $(t'=-0.15, p=0.0967, T=0.14t)$ and $(t'=-0.30, p=0.0644, T=0.14t)$, whereas in the deep large-$\xi$ AFM-precursor regime at $(t'=0, p=0.0553, T=0.14t)$ ($\xi_{\mathrm{TDL}} = 7.17$) and $(t'=-0.15, p=0.0238, T=0.10t)$ ($\xi_{\mathrm{TDL}} = 15.38$), the 4-site plaquette lacks nodal $(\pm\pi/2,\pm\pi/2)$ patches and remains strongly metallic ($\Delta\mathrm{Im}\Sigma_C > +0.60$) while TDL $\lambda$-D$\Gamma$A opens deep full-FS AFM-precursor gaps. For $N_c = 8$ at $p = 0.10\text{--}0.11$, TDL $\lambda$-D$\Gamma$A opens the pseudogap just below $T = 0.15t$ ($T^*_{\min} \in (0.13, 0.15)t$), below the temperature floor $T \ge 0.15t$ where our CT-AUX QMC sign stays $\ge 0.82$; therefore we make no claim that $N_c = 8$ DCA misses a TDL pseudogap at $T = 0.15t$.
3. **Resolving the `0909.1795` vs. `1707.06602`/`2001.00019` controversy:** The conflict stems primarily from **different VHS definitions**—Lifshitz $p_{\mathrm{FS}} \approx 0.17\text{--}0.19$ (`0909.1795` Fig. 10) vs. $p^* < p_{\mathrm{FS}}$ (`1707.06602` Fig. 2, confirmed in both $N_c = 8$ DCA and box-converged TDL $\lambda$-D$\Gamma$A) vs. low-doping Hartree VHS $\varepsilon^*_{\mathrm{VHS}} = 0$ (`2001.00019`, where the self-energy pole peaks)—compounded by patch-averaging smearing in $\beta G_C(\beta/2)$.

---

## 6. Scope, Approximations, and Honest Limitations

- **$\lambda$-D$\Gamma$A approximations and frequency-box convergence:** Moriyaesque $\lambda$-D$\Gamma$A treats non-local correlations at the ladder (spin + charge) level using the exact local DMFT irreducible vertex and enforces exact local Pauli spin/charge sum rules via static $(\lambda_s, \lambda_c)$ shifts (preserving Mermin-Wagner compliance in 2D). It neglects non-local particle-particle feedback and momentum-dependent vertex corrections beyond the ladder channel. As Table 2b explicitly demonstrates, **qualitative `PG = 1` vs. `PG = 0` regime assignments at small boxes $(16,12)$ are not invariant near phase boundaries**: five near-boundary `(16,12)` pseudogap points—$(t'=-0.15, p=0.10, T=0.15t)$, $(t'=-0.15, p=0.13, T=0.10t)$, $(t'=-0.30, p=0.05, T=0.15t)$, $(t'=-0.30, p=0.15, T=0.07t)$, and $(t'=-0.30, p=0.20, T=0.07t)$—all cross to `PG = 0` under box enlargement to $(24,16)$–$(48,24)$ (as does the $U=8, t'=-0.20, p=0.15, T=0.10t$ benchmark). Residual $O(1/\nu_{\max})$ drift between $(32,20)$ and $(48,24)$–$(64,24)$ still shifts shallow boundary dips by $\Delta d_{\mathrm{AN}} \sim 0.02\text{--}0.05$ (e.g., at $T=0.07t$, $(64,24)$ confirms `PG = 1` with $d_{\mathrm{AN}} = 0.119$ at $(t'=-0.15, p=0.12)$, $0.141$ at $(t'=-0.30, p=0.10)$, and $0.044$ at $(t'=-0.30, p=0.12)$, while boxes pushing $\nu_{\max} \gtrsim 40t$ at higher $T$ can encounter a high-frequency charge-channel zero-crossing in $\Pi_c$, so all archived production runs keep $\nu_{\max} \in [20, 35]t$ and are audited to have $|\lambda_c| < 50$); accordingly, all phase boundaries are stated as explicit converged brackets ($\pm 0.01$ in $p^*$, $\pm 0.01t$ in $T^*_{\min}$). What remains robust across $(32,20) \to (40,24) \to (48,24)/(64,24)$ and under $1/N_\nu \to 0$ extrapolation are the two-factor nesting-vs-VHS decoupling inequalities (Tables 4 and 5), strong-coupling Mott/vertex enhancement at $t'=-0.30, p=0.05, T=0.10t$, and the hierarchy $p^* < p_{\mathrm{FS}}$ at $t' < 0$.
- **Analytic continuation and discrete momentum mesh:** Shallow real-frequency dips ($d_{\mathrm{AN}} \lesssim 0.10$) are sensitive to continuation regularization ($\alpha_{D2} = 0.15$ vs. $0.45$) and, near phase boundaries or the saddle point, to discrete $\mathbf{k}_{\mathrm{AN}}$ grid spacing ($L=32$ vs. $L=64$) and bath discretization ($N_b=4$ vs. $5$). Specifically, in our additional $L=64$ and $N_b=5$ cross-checks at $(32,20)$–$(48,24)$ (`mesh_bath_checks` in `summary_results.json`), all continuation-free Matsubara observables ($D, \xi, \Delta\mathrm{Im}\Sigma_X, \tilde\varepsilon_{(\pi,0)}$) are converged to $<0.1\%$ from $N_b=4 \to 5$ and invariant from $L=32 \to 64$ across $p=0.10, T=0.15t$ ($\Delta\mathrm{Im}\Sigma_X = +0.0207$ at $L=32, 64$ and $+0.0206$ at $N_b=5$), $p=0.12, 0.13, T=0.10t$, $p=0.18, 0.20, T=0.07t$, and $t'=-0.30, p=0.15, T=0.07t$; however, default CPE ($\alpha_{D2}=0.15$) still exhibits shallow regularization-dependent features (`alt = 0.000`) when $L=64$ lands directly on $\mathbf{k}_{\mathrm{ZEQ}}=(\pi, 0.295)$ at $(p=0.10, T=0.15t)$ ($d_{\mathrm{AN}}=0.109, d_{\mathrm{AN}}^{\mathrm{alt}}=0, \Delta\mathrm{Im}\Sigma_{\mathrm{AN}}=+0.030>0$) or when $N_b=5$ shifts $\tilde\varepsilon_{(\pi,0)}$ slightly at $(p=0.13, T=0.10t)$ ($d_{\mathrm{AN}}=0.086, d_{\mathrm{AN}}^{\mathrm{alt}}=0, \Delta\mathrm{Im}\Sigma_X=-0.0392$). Additionally, a multi-broadening audit across $\eta \in \{0.05, 0.07, 0.10\}t$ (`continuation_eta_audit` in `summary_results.json`) confirms `PG = 0` at $(p=0.10, T=0.15t)$ across all $\eta$ and Padé (`0.000` everywhere), `PG = 1` across all $\eta$ at $(p=0.0614, T=0.15t)$ (`0.173/0.148/0.121`), $(p=0.10\text{--}0.12, T=0.10t)$, Series I `S1_lo -> S1_hi` (`0.164 -> 0.681` at $\eta=0.05$, `0.090 -> 0.588` at $\eta=0.10$), and $(t'=-0.30, p=0.05, T=0.10t)$ (`0.485/0.445/0.386`), and `d_AN = 0.000` across all $\eta$ at $(t'=+0.20, p=0.10, T=0.10t)$. We mitigate continuation sensitivity throughout by reporting $d_{\mathrm{AN}}^{\mathrm{alt}}$, multi-$\eta$ and $L=64$ checks, 40-digit Thiele Padé for TPSC+, and continuation-free Matsubara diagnostics ($\Delta\mathrm{Im}\Sigma_X$, $\Delta\mathrm{Im}\Sigma_{\mathrm{AN}}$, $\xi$, $\beta G_C(\beta/2)$).
- **TPSC+ and CT-AUX DCA scope:** TPSC+ Classical matches DiagMC/Vilk benchmarks to $0.1\%$ at $t'=0$ and weak-to-intermediate coupling, but lacks local Mott renormalization and underestimates $\xi$ and $T^*$ at $U/t=7, t' \le -0.20$ (Tables 3 and 5). Our $N_c = 4, 8$ CT-AUX DCA runs use 5 DMFT iterations with $500\text{--}600$ measurements at $T \ge 0.14t$ ($\langle\mathrm{sgn}\rangle \in [0.74, 0.97]$); sign decay prevents extending $N_c = 8$ CT-AUX to $T \le 0.10t$ within our compute budget.

---

## 7. Reproducibility

All source code (`src/ldga.cpp`, `src/tpsc_plus.cpp`, `src/dca_ctaux.cpp`, `src/analyze_spectra.py`, `src/nesting_metrics.py`), the complete 292-record dataset including all box-convergence, $L=64/128$ and $N_b=5$ cross-check, and multi-$\eta$ continuation-audit series (`summary_results.json`), and the single-core verification driver (`reproduce_all.py`) are provided in this folder. To compile all three C++17 engines, verify all exact limits, reproduce the Vilk TPSC+ benchmarks, verify box convergence across the review-flagged boundaries ($(16,12) \to (24,16) \to (32,20) \to (48,24)$), and verify the core converged $(32,20)$ decoupling, $t'$-selector, Mott-enhancement, $p^* < p_{\mathrm{FS}}$, and matched $N_c = 4, 8$ CT-AUX DCA claims on 1 CPU core (`< 1 GB` RAM, `689.0 s` measured end-to-end), run:

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
    python3 reproduce_all.py
```

Add `--with-nb5` (+85 s) to also re-verify the $N_b = 5$ bath-size convergence row in Table 2a; `--skip-nc8` skips the 8-site CT-AUX DCA run (-95 s).
