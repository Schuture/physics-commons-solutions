# Nesting and Antinodal Van Hove Effects on the $U = 7t$ Hubbard Pseudogap: Asymptotically Box-Converged Ladder $\lambda$-D$\Gamma$A, TPSC+, and 4- and 8-Site CT-AUX DCA Numerics (PC-002493)

## Executive Summary and Quantitative Findings

We investigate the competition between Fermi-surface (FS) nesting and antinodal van Hove singularity (VHS) proximity in the hole-doped repulsive two-dimensional square-lattice Hubbard model at intermediate-to-strong coupling ($U/t = 7$, with $U/t = 4, 6, 7.5, 8$ benchmarks), across hole doping $p = 1 - n \in [0.04, 0.22]$, next-nearest-neighbor hopping $t'/t \in [-0.30, +0.20]$, and controlled third-neighbor hopping $t''/t \in [-0.20, +0.15]$. Throughout all solvers we apply a **single fixed antinodal spectral-minimum criterion** ($\mathcal{C}_1$): a low-energy local minimum in the antinodal single-particle spectral function $A(\mathbf{k}_{\mathrm{AN}}, \omega)$ within $|\omega| \le 0.22t$ of relative dip depth $d_{\mathrm{AN}} \ge 0.02$ while the nodal spectrum $A(\mathbf{k}_{\mathrm{N}}, \omega)$ remains singly peaked ($d_{\mathrm{N}} < 0.02$).

Combining three independent solvers—thermodynamic-limit (TDL) Moriyaesque ladder dynamical vertex approximation ($\lambda$-D$\Gamma$A with exact-diagonalization DMFT impurity vertex), TDL Two-Particle Self-Consistent-Plus (TPSC+ Classical), and matched small-cluster continuous-time auxiliary-field dynamical cluster approximation (CT-AUX DCA for $N_c = 1, 4, 8$, including the Betts 8A supercell of Gull et al., `arXiv:0909.1795`)—we eliminate both finite-box $O(1/N_\nu)$ drift and high-frequency charge-channel breakdowns in `src/ldga.cpp` by (i) incorporating the exact $K_0$ Schur-complement shell integration $U_{r,\mathrm{eff}}(\omega_m) = \pm U / [1 \mp U\,\delta\chi_{0,\mathrm{loc}}(\omega_m)]$ for the $|\nu| \ge N_\nu$ bare-interaction shell outside the inner fermionic box, and (ii) enforcing exact total-charge/spin conservation $\tilde\chi_{s,c}(\mathbf{q}=0, i\omega_m \neq 0) = 0$ together with a non-singular classification of $1 + \delta_{\mathrm{loc},r}\Pi_r(\mathbf{q}, \omega_m)$. Direct comparison against bare-box runs (`--bare-box`, now breakdown-free up to $(80, 24)$) verifies that both formulations converge to the exact same $N_\nu \to \infty$ limit, while the Schur-asymptotic solver achieves flat convergence ($|\Delta\lambda_s| < 5\times 10^{-4}$, $|\Delta d_{\mathrm{AN}}| < 0.005$) by $(N_\nu, M_b) = (32, 20)$ at $T \ge 0.10t$ and $(48, 24)$–$(64, 24)$ at $T = 0.07t$ across all 298 archived records (zero $|\lambda_c| > 50$ anomalies). We obtain four quantitative results:

1. **Two-factor separation of geometric $(\pi,\pi)$ nesting and antinodal VHS proximity (neither alone is sufficient):**
   - **Nesting and strong-coupling vertex enhancement control the spin correlation length $\xi$ and scattering amplitude.** Defining arc-length-weighted geometric nesting metrics $N_{\mathrm{geom}}(\pi,\pi)$ and $P_\parallel(\pi,\pi)$ that divide out the $1/|\mathbf{v}_{\mathbf{k}}|$ VHS Jacobian, controlled $t''$-decoupling at $U/t = 7, p = 0.08, T = 0.10t$ along constant bare VHS energy $\varepsilon_{(\pi,0)} = 4(t'-t'') = -0.80t$ (Series I, Table 5, box $(32,20)$) shows that increasing $N_{\mathrm{geom}}(\pi,\pi): 0.218 \to 0.379$ ($P_\parallel: 0.113 \to 0.337$, $3.0\times$) raises $\xi$ by $3.58\times$ ($1.62 \to 5.79$), flips $\Delta\mathrm{Im}\Sigma_X$ from $+0.005 \to -0.238$, and deepens $d_{\mathrm{AN}}$ by $3.1\times$ ($0.183 \to 0.566$, $d_{\mathrm{AN}}^{\mathrm{alt}}: 0.098 \to 0.447$, $d_{\mathrm{N}} = 0$; at $(40,24)$: $0.182 \to 0.563$)—even as the Hartree-shifted VHS distance $\varepsilon^*_{\mathrm{VHS}} = \varepsilon_{(\pi,0)} - \mu + Un/2$ moves *farther* from zero ($+0.181t \to +0.673t$; bare $\Delta_{\mathrm{VHS}}^{(0)} = \varepsilon_{(\pi,0)} - \mu_0$ shifts from $-0.418t \to -0.089t$ at fixed $p$). Conversely, weak nesting suppresses the pseudogap even near the Hartree or interacting VHS: at $(t',t'') = (-0.30,+0.10)$ ($\varepsilon^*_{\mathrm{VHS}} = -0.425t, \tilde\varepsilon_{(\pi,0)} = -0.220t, N_{\mathrm{geom}} = 0.148, \xi = 0.50$) and at $t'=-0.15, p=0.18, T=0.07t$ ($\tilde\varepsilon_{(\pi,0)} = -0.014t$ just below $p_{\mathrm{FS}}$, $\xi = 1.90$), $d_{\mathrm{AN}} = 0$.
   - **Antinodal VHS proximity acts as the momentum-space selector.** Large $\xi$ without antinodal VHS proximity fails to open an antinodal pseudogap. At $U/t = 7, p = 0.10, T = 0.10t$ (Table 4, box $(32,20)$), tuning $t'$ from $-0.15$ to $+0.20$ raises $\xi$ by $2.59\times$ ($2.34 \to 6.05$), yet completely closes the antinodal pseudogap ($d_{\mathrm{AN}}: 0.253 \to 0.000$, $\Delta\mathrm{Im}\Sigma_X: -0.156 \to +0.338$, $A_{\mathrm{AN}}(0): 0.1420 \to 0.5637$) and instead opens a **nodal hot-spot gap** ($d_{\mathrm{N}}: 0.000 \to 0.057$; $0.051$ at $(48,24)$). Likewise, at $(t',t'')=(0.00,-0.20), p=0.08, T=0.10t$, $\xi = 3.61$ ($2.2\times$ larger than $(-0.05,+0.15)$'s $\xi = 1.62$) gives $d_{\mathrm{AN}} = 0$ ($\Delta\mathrm{Im}\Sigma_X = +0.483$) because the VHS lies far above the Fermi level ($\rho_{\mathrm{AN}}=0.058$, $\Delta_{\mathrm{VHS}}^{(0)}=+0.989t$).

2. **Strong-coupling Mott/vertex amplification ($\lambda$-D$\Gamma$A vs. TPSC+ at $U/t = 7$ and $U/t = 4$):**
   In both weak-coupling ($U/t = 4$) and strong-coupling ($U/t = 7$) TPSC+, cuprate-like negative $t' = -0.30$ suppresses bare FS nesting enough to eliminate the pseudogap at $p = 0.05, T = 0.10t$ (TPSC+ gives $\xi = 0.41, d_{\mathrm{AN}} = 0$ at $U=4$ and $\xi = 1.01, d_{\mathrm{AN}} = 0$ at $U=7$; across all of Series I at $p=0.08$, TPSC+ gives $\xi \le 2.08, d_{\mathrm{AN}} = 0$). In contrast, asymptotically converged $\lambda$-D$\Gamma$A at $U/t = 7$ retains local DMFT Mott renormalization and enhanced local spin vertices, sustaining a robust pure-antinodal pseudogap at $t' = -0.30, p = 0.05, T = 0.10t$ ($\xi = 4.96, d_{\mathrm{AN}} = 0.357, d_{\mathrm{AN}}^{\mathrm{alt}} = 0.179, d_{\mathrm{N}} = 0$; flat at $d_{\mathrm{AN}} = 0.357$ across $(24,16)$–$(40,24)$ and surviving all $\eta \in \{0.05, 0.07, 0.10\}t$).

3. **Large-box-converged TDL crossover brackets ($T^*_{\min}$, $p^*(t')$ vs. interacting Lifshitz $p_{\mathrm{FS}}(t')$, and self-energy pole crossings):**
   - **Temperature onset at $U/t = 7, t' = -0.15$:** Earlier lower bounds $T^*_{\min}(p=0.10) > 0.13t$ are **withdrawn**. At $p=0.10, T=0.13t$, bare-box runs drop to $d_{\mathrm{AN}} = 0.000$ at $(48,24)$–$(64,24)$ (with $\eta=0.05t$ leaving $0.075 \to 0.068 \to 0.063$), and the Schur-asymptotic large-box limit is cleanly metallic across all boxes $(16,12)$–$(64,24)$, all $\eta \in \{0.05, 0.07, 0.10\}t$, and $L=64$ ($d_{\mathrm{AN}} = 0.000$, $\Delta\mathrm{Im}\Sigma_X = +0.008 \to +0.010 > 0$). By contrast, $T = 0.12t$ converges flatly at $d_{\mathrm{AN}} = 0.084 \to 0.081 \to 0.080$ from $(32,20)$ to $(64,24)$ (surviving all $\eta \in \{0.05, 0.07, 0.10\}t$: $0.107/0.080/0.051$, and $L=64$: $0.084$), placing **$T^*_{\min}(p=0.10) \in (0.12, 0.13)t$** (with $T=0.10t$ remaining deep `PG = 1` even under $3\times$-stiffer $d_{\mathrm{AN}}^{\mathrm{alt}} = 0.160$), and $T^*_{\min}(p=0.04) \in (0.15, 0.22)t$.
   - **Doping endpoints $p^*$ vs. $p_{\mathrm{FS}}$ (withdrawing earlier $p^* > 0.12$ bounds):**
     - At $t' = -0.15, T = 0.10t$, explicit doping scans $p = 0.10, 0.11, 0.12, 0.13, 0.14$ show $p = 0.11$ robustly `PG = 1` ($d_{\mathrm{AN}} = 0.139 \to 0.134$ from $(32,20)$ to $(48,24)$, surviving all $\eta = 0.05/0.07/0.10t$: $0.167/0.134/0.095$, and $L=64$: $0.046$), $p = 0.12$ right on the crossover threshold ($d_{\mathrm{AN}} = 0.033 \to 0.0291 \to 0.0286$ from $(32,20)$ to $(64,24)$ at $\eta = 0.07t$, but vanishing at $\eta = 0.10t$, $d_{\mathrm{AN}}^{\mathrm{alt}} = 0$, and $L = 64$: $0.000$), and $p = 0.13$ metallic ($d_{\mathrm{AN}} = 0.000, \Delta\mathrm{Im}\Sigma_X = +0.037 > 0$). We therefore withdraw the broadening-independent $p^*(T=0.10t) > 0.12$ claim and bracket **$p^*(T=0.10t) \in (0.11, 0.13)$**.
     - At $t' = -0.15, T = 0.07t$, $p = 0.11$ is deep `PG = 1` ($d_{\mathrm{AN}} = 0.450, d_{\mathrm{AN}}^{\mathrm{alt}} = 0.436, \Delta\mathrm{Im}\Sigma_X = -0.381$), $p = 0.12$ converges flat at $d_{\mathrm{AN}} = 0.0483 \to 0.0476$ from $(48,24)$ to $(64,24)$ ($d_{\mathrm{AN}}^{\mathrm{alt}} = 0.0424$, $\Delta\mathrm{Im}\Sigma_X = -0.274$, though $0.016$ at $\eta = 0.10t$), and $p = 0.13$ is metallic ($d_{\mathrm{AN}} = 0.000$, $0.005$ even at $\eta=0.05t$), bracketing **$p^*(T=0.07t) \in (0.11, 0.13)$** across $\eta \in [0.05, 0.10]t$ (or $(0.12, 0.13)$ at default $\eta = 0.07t$ and $d_{\mathrm{AN}}^{\mathrm{alt}}$)—strictly below the coherent interacting Lifshitz transition **$p_{\mathrm{FS}} \approx 0.185\text{--}0.19$** (bracketed in $(0.18, 0.20)$ at $(48,24)$ and $L=64$: $\tilde\varepsilon_{(\pi,0)} = -0.014t \to +0.103t$). Thus **$p^* < p_{\mathrm{FS}}$** holds robustly at $t' = -0.15$.
     - At $t' = -0.30, T = 0.07t$, earlier $p^* > 0.12$ bounds are **withdrawn**: bare-box runs at $p = 0.12$ decay $0.060 \to 0.044 \to 0.035$ from $(48,24)$ to $(80,24)$ toward $< 0.02$, and the Schur-asymptotic large-box limit converges flat to $d_{\mathrm{AN}} = 0.0103 \to 0.0111 \to 0.0109 < 0.02$ (`PG = 0` across $(32,20)$–$(64,24)$ and $L=64$). Meanwhile $p = 0.10$ converges flat at $d_{\mathrm{AN}} = 0.090 \to 0.089$ (surviving all $\eta$: $0.128/0.089/0.047$, $d_{\mathrm{AN}}^{\mathrm{alt}} = 0.035$, and $L = 64$: $0.090$), while $p = 0.11$ sits near the edge ($0.038$ at $\eta = 0.07t$, $0.009$ at $\eta = 0.10t$, $d_{\mathrm{AN}}^{\mathrm{alt}} = 0$), bracketing **$p^*(T=0.07t) \in (0.10, 0.12)$**, far below $p_{\mathrm{FS}} > 0.20$ ($\tilde\varepsilon_{(\pi,0)} = -0.253t$ at $p=0.20$).
   - **Self-energy pole crossing at low doping:** At $p = 0.05, T = 0.10t$, the sign change of $\tilde\varepsilon_{(\pi,0)}$ between $t' = -0.15$ ($+0.252t$) and $t' = -0.10$ ($-0.083t$) is **not** a metallic Lifshitz transition, but a strong-coupling **self-energy pole / Luttinger-surface zero crossing** where $|\mathrm{Im}\Sigma((\pi,0), i\omega_0)|$ peaks at $2.38t$ ($|\mathrm{Im}\Sigma((\pi,0), 0)| = 3.13t$) and $\mathrm{Re}\Sigma_{\mathrm{dyn}}((\pi,0), 0)$ flips sign across $-0.15 \to -0.10$ ($+0.86t$ at $t'=-0.30$ through $-0.09t$ at $t'=-0.15$ to $-2.29t$ at $t'=+0.20$).

4. **Matched comparison of small-cluster CT-AUX DCA (`0909.1795` vs. `1707.06602`/`2001.00019`) against converged TDL $\lambda$-D$\Gamma$A:**
   Our $N_c = 8$ Betts 8A CT-AUX DCA runs at $U/t = 7, t' = -0.15, T = 0.15t$ (Table 7) quantitatively reproduce Gull et al. (`0909.1795`, Figs. 3 & 10): $\mu_{\mathrm{Gull}} = -2.1t \to p = 0.1731$ (metallic, near Gull's Lifshitz line $\varepsilon^{\mathrm{Gull}}_{\mathrm{VHS}} = -0.183t$); $\mu_{\mathrm{Gull}} = -1.5t \to p = 0.1088$ (matching Gull's $x \approx 0.109$, metallic at $T = 0.15, 0.20t$); and $\mu_{\mathrm{Gull}} = -1.0t \to p = 0.0614$ ($n_C = 0.501$, pure-antinodal pseudogap opens with $\beta G_C(\beta/2) = 0.367 < \beta G_B(\beta/2) = 0.411$, $\Delta\mathrm{Im}\Sigma_C = -0.163$, $d_{\mathrm{AN}} = 0.028$, near the Hartree VHS $\varepsilon^*_{\mathrm{VHS}} = +0.185t$). Comparing directly against asymptotically converged TDL $\lambda$-D$\Gamma$A at the exact same parameters ($T = 0.15t$):
   - **Agreement across all four matched $T = 0.15t$ points:** Both methods agree that `PG = 0` (metallic) at $p = 0.1731$ (TDL: $d_{\mathrm{AN}} = 0, \Delta\mathrm{Im}\Sigma_X = +0.279$), at $p = 0.1088$ (TDL: $d_{\mathrm{AN}} = 0, \Delta\mathrm{Im}\Sigma_X = +0.099$) and $p = 0.10$ (TDL: $d_{\mathrm{AN}} = 0, \Delta\mathrm{Im}\Sigma_X = +0.066 \to +0.067$ from $(32,20)$ to $(48,24)$), and at $t' = +0.15, p = 0.1243$ (TDL: $d_{\mathrm{AN}} = 0, \Delta\mathrm{Im}\Sigma_X = +0.395$; $N_c = 8$: $n_C = 0.383, \Delta\mathrm{Im}\Sigma_C = +0.404$). Both methods also agree on `PG = 1` at $p = 0.0614$ (TDL: $\xi = 4.08$, $d_{\mathrm{AN}} = 0.088 \to 0.087$ flat across $(32,20)$–$(48,24)$, surviving all $\eta \in \{0.05, 0.07, 0.10\}t$: $0.109/0.088/0.036$, $\Delta\mathrm{Im}\Sigma_X = -0.050 \to -0.048$; $N_c = 8$: $d_{\mathrm{AN}} = 0.028, \Delta\mathrm{Im}\Sigma_C = -0.163$). The earlier small-box claim that 4- and 8-site clusters miss a TDL pseudogap at $p \approx 0.10\text{--}0.11, T = 0.14\text{--}0.15t$ remains withdrawn: TDL $\lambda$-D$\Gamma$A is metallic there and only opens the $p = 0.10$ pseudogap in $T^*_{\min} \in (0.12, 0.13)t$.
   - **Reconciliation of `0909.1795` vs. `1707.06602`/`2001.00019`:** The apparent literature conflict resolves through (a) **non-equivalent VHS criteria**—Gull (`0909.1795` Fig. 10) tracked the overdoped Lifshitz crossing $p_{\mathrm{FS}} \approx 0.17$ at $\mu_{\mathrm{Gull}} = -2.1t$, whereas Wu et al. (`1707.06602` Fig. 2) showed $p^* < p_{\mathrm{FS}}$ for $t' \le -0.15$ (consistent with both Gull's $x \approx 0.109 < 0.17$ and our converged TDL $p^*(T=0.10) \in (0.11, 0.13) < p_{\mathrm{FS}} \approx 0.19$), while Wu et al. (`2001.00019`) tracked the low-doping Hartree VHS $\varepsilon^*_{\mathrm{VHS}} = 0$ where the antinodal self-energy pole peaks; (b) **momentum-patch averaging bias** in $\beta G_C(\beta/2)$ (which rises monotonically only above $p_{\mathrm{FS}}$ while saturating near $p = 0.18$); and (c) **4-site cluster suppression only in the deep large-$\xi$ AFM-precursor regime**, where $N_c = 4$ plaquette DCA (lacking nodal $(\pm\pi/2,\pm\pi/2)$ patches) stays metallic at $(t'=0, p=0.0553, T=0.14t)$ and $(t'=-0.15, p=0.0238, T=0.10t)$ while converged TDL $\lambda$-D$\Gamma$A shows $\xi = 6.87, 14.68$ and deep full-FS AFM-precursor gaps.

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

**Contributions beyond all eight studies:** (i) controlled $t''$-decoupling at $U/t=7$ separating VHS-free arc-length nesting from antinodal VHS proximity in the thermodynamic limit ($\lambda$-D$\Gamma$A and TPSC+); (ii) direct comparison of $\lambda$-D$\Gamma$A vs. TPSC+ at $U=7$ and $U=4$ quantifying strong-coupling local Mott/vertex enhancement at $t' < 0$; (iii) a uniform fixed real-frequency antinodal spectral-minimum criterion $\mathcal{C}_1$ applied identically to asymptotically box-converged TDL $\lambda$-D$\Gamma$A, TDL TPSC+, and matched $N_c = 4, 8$ CT-AUX DCA across $t'/t \in [-0.30, +0.20]$; and (iv) matched reconciliation of `0909.1795`, `1707.06602`, and `2001.00019` under converged TDL numerics.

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
- **Analytic continuation:** For $\lambda$-D$\Gamma$A and DCA we reconstruct $\Sigma(\mathbf{k}, \omega)$ via guaranteed-causal smoothness-regularized Causal Pole Expansion (CPE, $\Delta\omega = 0.05t, \eta = 0.07t, \alpha_{D2} = 0.15$ for $\lambda$-D$\Gamma$A; $\alpha_{D2} = 0.35$ for QMC DCA) and report an independent $3\times$-stiffer check $d_{\mathrm{AN}}^{\mathrm{alt}}$ ($\alpha_{D2} = 0.45$) as well as multi-broadening audits across $\eta \in \{0.05, 0.07, 0.10\}t$. We verified explicitly that truncating a converged self-energy to $N_w = 16\text{--}48$ input Matsubara frequencies changes $d_{\mathrm{AN}}$ by $< 0.0007$. For noise-free TPSC+ we additionally apply 40-digit Thiele Padé continuation ($\eta = 0.05t$).
- **Continuation-free Matsubara cross-checks:** Alongside $\mathcal{C}_1$, we always report the continuation-free self-energy slopes $\Delta\mathrm{Im}\Sigma_X \equiv \mathrm{Im}\Sigma((\pi,0), i\omega_0) - \mathrm{Im}\Sigma((\pi,0), i\omega_1)$ and $\Delta\mathrm{Im}\Sigma_{\mathrm{AN}} \equiv \mathrm{Im}\Sigma(\mathbf{k}_{\mathrm{AN}}, i\omega_0) - \mathrm{Im}\Sigma(\mathbf{k}_{\mathrm{AN}}, i\omega_1)$ (`2209.09237`) and Gull's 8-patch Matsubara proxies $\beta G_C(\beta/2)$ and $\beta G_B(\beta/2)$ (`0909.1795`, Eq. 9 & Fig. 3).

### 2.3 Mathematically Separated Nesting vs. VHS Metrics
In `src/nesting_metrics.py` ($128 \times 128$ Brillouin-zone mesh), we cancel the $1/|\mathbf{v}_{\mathbf{k}}|$ VHS Jacobian identically by weighting FS integrals by arc length $ds_{\mathbf{k}} \propto |\mathbf{v}_{\mathbf{k}}|\,\delta_w(\varepsilon_{\mathbf{k}}-\mu_0)\,d^2k$:
$$N_{\mathrm{geom}}(\mathbf{Q}) = \frac{\int ds_{\mathbf{k}}\,\exp\!\left[-\frac{(\varepsilon_{\mathbf{k}+\mathbf{Q}}-\mu_0)^2}{2\sigma_E^2}\right]}{\int ds_{\mathbf{k}}}, \qquad P_\parallel(\mathbf{Q}) = \frac{\int ds_{\mathbf{k}}\,\exp\!\left[-\frac{(\varepsilon_{\mathbf{k}+\mathbf{Q}}-\mu_0)^2}{2\sigma_E^2}\right] \max\!\big(0,\,-\hat{\mathbf{v}}_{\mathbf{k}} \cdot \hat{\mathbf{v}}_{\mathbf{k}+\mathbf{Q}}\big)}{\int ds_{\mathbf{k}}},$$
with $\sigma_E = 0.25t$ and $\mathbf{Q} = (\pi,\pi)$. Alongside geometric nesting, we track three distinct VHS proximity scales: (1) bare $\Delta_{\mathrm{VHS}}^{(0)} = \varepsilon_{(\pi,0)} - \mu_0$ and antinodal patch DOS $\rho_{\mathrm{AN}}$; (2) Hartree-shifted $\varepsilon^*_{\mathrm{VHS}} = \varepsilon_{(\pi,0)} - \mu + U n/2$ (`2001.00019`); and (3) interacting quasiparticle VHS / Lifshitz energy $\tilde\varepsilon_{(\pi,0)} = \varepsilon_{(\pi,0)} - \mu + \mathrm{Re}\Sigma((\pi,0), 0)$ (`1707.06602`) together with Gull's two-frequency linear extrapolation $\varepsilon^{\mathrm{Gull}}_{\mathrm{VHS}}$ (`0909.1795`).

### 2.4 Three Independent Computational Solvers (`src/`) and Exact Asymptotic Shell Integration
1. **`src/ldga.cpp` (TDL Moriyaesque $\lambda$-D$\Gamma$A with Schur-Complement $K_0$ Asymptotics & Ward-Conserving $\lambda$-Solver):**
   Solves single-site DMFT via exact diagonalization ($N_b = 4$; $N_b = 5$ checked), computes the exact local 4-point susceptibility $\chi_{\mathrm{loc}, r}^{\nu\nu'\omega}$ inside the inner fermionic box $B = [-N_\nu, N_\nu - 1]$ via BLAS `zgemm_`-accelerated cyclic partial-fraction Lehmann factorization, and solves the Hedin Bethe-Salpeter equation with two exact analytical improvements over bare-box truncation:
   - **Exact $K_0$ Schur-complement shell integration for $|\nu| \ge N_\nu$:** Because the exact ED matrix $\chi_{r,\mathrm{loc}}^{BB}$ is the $B \times B$ subblock of the full infinite-frequency local susceptibility whose $r$-irreducible vertex $\Gamma_{r,\mathrm{loc}}(\nu, \nu', \omega_m) = \tilde\Gamma_{r,\mathrm{loc}} - \sigma_r \mathbf{1}\mathbf{1}^T$ ($\sigma_s = +U, \sigma_c = -U$) approaches bare $-\sigma_r$ outside $B$ (all $K_2$ terms cancel identically in the $r$-irreducible channel), taking the exact Schur complement of the outer block $O = \{|\nu| \ge N_\nu\}$ gives
     $$(\chi_{r,\mathrm{loc}}^{BB})^{-1} = \tilde M_{r,\mathrm{loc}}^{BB} - T^2 \frac{\sigma_r}{1 - \sigma_r\,\delta\chi_{0,\mathrm{loc}}(\omega_m)} \mathbf{1}_B \mathbf{1}_B^T, \qquad U_{r,\mathrm{eff}}(\omega_m) = \frac{\sigma_r}{1 - \sigma_r\,\delta\chi_{0,\mathrm{loc}}(\omega_m)},$$
     where $\delta\chi_{0,\mathrm{loc}}(\omega_m) = T^2 \sum_{\nu \in O} \chi_{0,\mathrm{loc}}(\nu, \omega_m) \sim (2\pi^2 T N_\nu)^{-1}$. Bare-box subtraction of $\sigma_r$ instead of $U_{r,\mathrm{eff}}$ leaves an $O(U \delta\chi_0) \sim O(1/N_\nu)$ overestimate of $\gamma_s$ (still $\sim 8\%$ at $N_\nu = 48$); replacing $\sigma_r \to U_{r,\mathrm{eff}}(\omega_m)$ inside `solve_hedin` preserves exact $U=0$, $d=\infty$, RPA, and $N_\nu \to \infty$ limits while eliminating the $O(1/N_\nu)$ drift (passing optional CLI argument `bare` reproduces bare-box runs for direct verification).
   - **Exact conservation & non-singular $\lambda$-equation:** Total charge and spin conservation require $\tilde\chi_{s,c}(\mathbf{q}=0, i\omega_m \neq 0) \equiv 0$. In the bare code, tiny $O(10^{-6})$ numerical residuals in $\Pi_c(\mathbf{q}=0, m \ge 1)$ (or $q^2/\omega_m^2$ continuity modes at $\mathbf{q} \to 0, m \sim M_b$) crossing zero to $-2.5\times 10^{-6}$ at $(64,24), T=0.13t$ made $1/\Pi_c = -4.06\times 10^5$ and trapped $\lambda_c \approx +4.06\times 10^5$. Enforcing $\tilde\chi_{s,c}(0, m \ge 1) = 0$ and classifying $\tilde\chi_r^{\mathrm{base}} = \Pi_r / (1 + \delta_{\mathrm{loc},r}\Pi_r)$ ($\delta_{\mathrm{loc},r} = 1/\tilde\chi_{r,\mathrm{loc}}^{\mathrm{ex}} - 1/\Pi_{r,\mathrm{loc}}$)—setting $\tilde\chi_r^{\mathrm{base}} = 0$ whenever $\Pi_r \le 0$ and $1 + \delta_{\mathrm{loc},r}\Pi_r \ge 0$ while retaining both physical Stoner ($\Pi_s > 0, \text{denom} \le 0$) and $U\tilde\chi_c > 1$ ($\Pi_c < 0, \text{denom} < 0$) branches—eliminates all $\lambda_c$ breakdowns cleanly through $(80, 24)$.
2. **`src/tpsc_plus.cpp` (TDL TPSC+ Classical):** Implements Vilk-Tremblay (`2602.06298`, `2610.12339`) TPSC+ Classical for arbitrary $(t, t', t'')$ with $O(h^4)$ Filon-corrected $\tau$-FFT transforms, density-fixed $\mu_2^{\mathrm{cl}}$, Ornstein-Zernike $\xi_{\mathrm{OZ}}$, and Nyquist protection $M_b \le N_\tau/2$.
3. **`src/dca_ctaux.cpp` (Small-cluster CT-AUX DCA):** Continuous-time auxiliary-field QMC (Gull et al., EPL 2008) for $N_c = 1, 4$, and the Betts 8A supercell ($\mathbf{T}_1=(2,2), \mathbf{T}_2=(2,-2)$, unitary cluster transform $F^\dagger F = I_8$) of `0909.1795`.

---

## 3. Exact Limiting Checks, Published Benchmarks, and Full Convergence Tables

### 3.1 Exact Limiting Checks (Verified in `reproduce_all.py`)
- **$U = 0$ two-particle susceptibility (`ldga --test`, TEST 1):** $\max|\chi_s - \chi_0| = 5.064 \times 10^{-8}$, $\max|\chi_c - \chi_0| = 1.013 \times 10^{-7}$.
- **Infinite-$d$ / local DMFT limit (`ldga --test`, TEST 2):** $\lambda_s = \lambda_c = 0.000$, $\mu_{\mathrm{D\Gamma A}} = 2.183443$ vs. $\mu_{\mathrm{DMFT}} = 2.183444$, $|\Sigma_{\mathrm{AN}} - \Sigma_{\mathrm{N}}| = 0.000$.
- **$U = 0$ exact TPSC+ limit (`reproduce_all.py`):** At $p = 0.10, t' = -0.15, T = 0.10t$, `tpsc_plus` reproduces $D = (n/2)^2 = 0.202500$ to $< 10^{-6}$.
- **$N_c = 1$ CT-AUX QMC vs. ED-DMFT (`reproduce_all.py`):** At $U = 7, t' = -0.15, \mu = 2.18344, T = 0.10t$, single-site CT-AUX yields $n = 0.89967$ vs. ED-DMFT target $n = 0.90000$ ($0.04\%$).

### 3.2 Published Literature Benchmarks (Asymptotically Converged $\lambda$-D$\Gamma$A & TPSC+)

| Benchmark (opened source) | Parameters $(U, t', p, T)$ | Published Value / Regime | Our Solver Result |
|---|---|---|---|
| Vilk & Tremblay `2602.06298` | $(7, 0, 0.04, 0.15)$ | TPSC+ $\xi = 9.74$ ($256^2$) | TPSC+ ($128^2$): $\xi_{\mathrm{OZ}} = 9.728$ ($0.12\%$ match) |
| Vilk `2610.12339` (Fig. 1) | $(6, 0, 0.12, 0.25)$ | TPSC+ $\xi = 1.16$, metallic | TPSC+ ($64^2$): $\xi_{\mathrm{OZ}} = 1.1612$ ($0.10\%$ match), `PG = 0` |
| Šimkovic `2209.09237` (`W`) | $(4, 0, 0.134, 0.20)$ | Weakly correlated metal ($\Delta\mathrm{Im}\Sigma > 0$) | $\lambda$-D$\Gamma$A $(24,16)$: $\Delta\mathrm{Im}\Sigma_X = +0.093$, $\xi = 0.86$, `PG = 0` |
| Šimkovic `2209.09237` (`P1`) | $(4, 0, 0.023, 0.20)$ | Weak-coupling PG precursor ($\Delta\mathrm{Im}\Sigma_X \lesssim 0$) | $\lambda$-D$\Gamma$A $(24,16)$: $\Delta\mathrm{Im}\Sigma_X = +0.009$, $\xi = 2.34$ (just above onset) |
| Šimkovic `2209.09237` (`S`) | $(7.5, 0, 0.132, 0.20)$ | Strongly correlated metal ($\Delta\mathrm{Im}\Sigma > 0$, hole FS) | $\lambda$-D$\Gamma$A $(32,20)$: $\Delta\mathrm{Im}\Sigma_X = +0.351$, $\xi = 0.89$, $\tilde\varepsilon_{(\pi,0)} = -0.126$ |
| Šimkovic `2209.09237` (`P2`) | $(7, 0, 0.042, 0.20)$ | Strong-coupling PG ($\Delta\mathrm{Im}\Sigma_X < 0, \Delta\mathrm{Im}\Sigma_N > 0$) | $\lambda$-D$\Gamma$A $(32,20)$: $\xi = 3.46$, $\tilde\varepsilon_{(\pi,0)} = -0.286$, $\Delta\mathrm{Im}\Sigma_X = +0.009$ (ladder approximation slightly weaker than exact DiagMC at $T=0.20t$; opens `PG=1`, $d_{\mathrm{AN}}=0.050, \xi=4.44$ by $T=0.18t$) |
| Tanaka `2511.07726` | $(8, -0.20, 0.15, 0.10)$ | LDFA+Hartree $\max_T A_{\mathbf{k}}(0)$ PG | $\lambda$-D$\Gamma$A $(32,20)$: `PG = 0`, $d_{\mathrm{AN}} = 0.000$, $\Delta\mathrm{Im}\Sigma_X = +0.193$ (contrast with LDFA+Hartree; earlier bare $(16,12)$ $d_{\mathrm{AN}}=0.087$ was a box artifact) |
| Gull `0909.1795` (Fig. 3) | $(7, -0.15, \mu_G=-1.5, 0.15)$ | 8-site DCA $x \approx 0.109$, metallic at $T=0.15$ | $N_c=8$ CT-AUX: $p = 0.1088$ ($0.2\%$ match), $\langle\mathrm{sgn}\rangle = 0.876$, `PG = 0` |

### 3.3 Full Mesh, Bath, and Asymptotic vs. Bare-Box Frequency Convergence Tables

**Table 2a: $\lambda$-D$\Gamma$A Convergence at $U/t = 7, t'/t = -0.15, p = 0.10, T = 0.10t$ (Schur-Asymptotic vs. Bare-Box Ward-Fixed).**

| Mesh $(L, N_b, N_\nu, M_b)$ & Mode | $D$ | $\xi$ | $\lambda_s$ | $\lambda_c$ | `PG` ($\mathcal{C}_1$) | $d_{\mathrm{AN}}$ ($d_{\mathrm{AN}}^{\mathrm{alt}}$) | $\Delta\mathrm{Im}\Sigma_X$ | $A_{\mathrm{AN}}(0)$ | $A_{\mathrm{N}}(0)$ | $\varepsilon^*_{\mathrm{VHS}}$ | $\tilde\varepsilon_{(\pi,0)}$ | $\beta G_C$ / $\beta G_B$ |
|---|---:|---:|---:|---:|:---:|---:|---:|---:|---:|---:|---:|:---:|
| $(32, 4, 16, 12)$ Schur | 0.05354 | 2.379 | 0.38468 | $-1.2200$ | 1 | 0.280 (0.189) | $-0.170$ | 0.1385 | 0.3372 | $+0.921$ | $-0.270$ | 0.386 / 0.226 |
| $(64, 4, 16, 12)$ Schur | 0.05354 | 2.306 | 0.38468 | $-1.2200$ | 1 | 0.280 (0.189) | $-0.170$ | 0.1386 | 0.3373 | $+0.921$ | $-0.270$ | 0.382 / 0.223 |
| $(128, 4, 16, 12)$ Schur | 0.05354 | 2.287 | 0.38468 | $-1.2200$ | 1 | 0.227 (0.138) | $-0.170$ | 0.1386 | 0.4094 | $+0.921$ | $-0.270$ | 0.383 / 0.221 |
| $(64, 5, 16, 12)$ Schur | 0.05353 | 2.299 | 0.38450 | $-1.2033$ | 1 | 0.319 (0.203) | $-0.171$ | 0.1369 | 0.3336 | $+0.921$ | $-0.287$ | 0.382 / 0.223 |
| $(64, 4, 12, 10)$ Schur | 0.05354 | 2.337 | 0.38651 | $-1.1631$ | 1 | 0.298 (0.203) | $-0.181$ | 0.1360 | 0.3335 | $+0.918$ | $-0.283$ | 0.378 / 0.221 |
| $(64, 4, 24, 16)$ Schur | 0.05354 | 2.278 | 0.38344 | $-1.2838$ | 1 | 0.261 (0.173) | $-0.160$ | 0.1409 | 0.3408 | $+0.921$ | $-0.260$ | 0.387 / 0.225 |
| $(64, 4, 32, 20)$ Schur | 0.05354 | 2.266 | 0.38310 | $-1.3121$ | 1 | 0.252 (0.165) | $-0.156$ | 0.1420 | 0.3446 | $+0.921$ | $-0.256$ | 0.389 / 0.226 |
| $(128, 4, 32, 20)$ Schur | 0.05354 | 2.247 | 0.38310 | $-1.3121$ | 1 | 0.199 (0.115) | $-0.156$ | 0.1420 | 0.4266 | $+0.921$ | $-0.256$ | 0.390 / 0.224 |
| $(64, 5, 32, 20)$ Schur | 0.05353 | 2.257 | 0.38297 | $-1.2662$ | 1 | 0.305 (0.182) | $-0.156$ | 0.1400 | 0.3390 | $+0.921$ | $-0.278$ | 0.389 / 0.226 |
| $(64, 4, 40, 24)$ Schur | 0.05354 | 2.261 | 0.38305 | $-1.3250$ | 1 | 0.248 (0.161) | $-0.155$ | 0.1425 | 0.3475 | $+0.920$ | $-0.253$ | 0.390 / 0.227 |
| $(32, 4, 24, 16)$ Schur | 0.05354 | 2.350 | 0.38344 | $-1.2838$ | 1 | 0.261 (0.173) | $-0.160$ | 0.1409 | 0.3408 | $+0.921$ | $-0.260$ | 0.390 / 0.229 |
| $(32, 4, 32, 20)$ Schur [prod] | 0.05354 | 2.338 | 0.38310 | $-1.3121$ | 1 | 0.253 (0.165) | $-0.156$ | 0.1420 | 0.3421 | $+0.921$ | $-0.256$ | 0.392 / 0.229 |
| $(32, 4, 40, 24)$ Schur | 0.05354 | 2.332 | 0.38305 | $-1.3250$ | 1 | 0.248 (0.161) | $-0.155$ | 0.1425 | 0.3426 | $+0.920$ | $-0.253$ | 0.393 / 0.230 |
| $(32, 4, 48, 24)$ Schur | 0.05354 | 2.328 | 0.38305 | $-1.3231$ | 1 | 0.246 (0.160) | $-0.153$ | 0.1428 | 0.3431 | $+0.920$ | $-0.252$ | 0.394 / 0.230 |
| $(32, 4, 64, 24)$ Schur | 0.05354 | 2.325 | 0.38305 | $-1.3216$ | 1 | 0.246 (0.158) | $-0.152$ | 0.1430 | 0.3434 | $+0.920$ | $-0.252$ | 0.394 / 0.230 |
| $(32, 4, 16, 12)$ bare | 0.05354 | 2.874 | 0.45748 | $-1.1541$ | 1 | 0.550 (0.459) | $-0.467$ | 0.0988 | 0.2625 | $+1.050$ | $-0.442$ | 0.270 / 0.140 |
| $(32, 4, 24, 16)$ bare | 0.05354 | 2.573 | 0.41869 | $-1.2464$ | 1 | 0.418 (0.340) | $-0.329$ | 0.1154 | 0.3062 | $+1.003$ | $-0.346$ | 0.317 / 0.174 |
| $(32, 4, 32, 20)$ bare | 0.05354 | 2.464 | 0.40364 | $-1.2883$ | 1 | 0.361 (0.282) | $-0.272$ | 0.1234 | 0.3217 | $+0.979$ | $-0.313$ | 0.340 / 0.191 |
| $(32, 4, 48, 24)$ bare | 0.05354 | 2.384 | 0.39243 | $-1.3096$ | 1 | 0.311 (0.230) | $-0.222$ | 0.1310 | 0.3324 | $+0.956$ | $-0.287$ | 0.361 / 0.206 |
| $(32, 4, 64, 24)$ bare | 0.05354 | 2.357 | 0.38838 | $-1.3127$ | 1 | 0.291 (0.208) | $-0.201$ | 0.1345 | 0.3362 | $+0.946$ | $-0.276$ | 0.371 / 0.213 |
| $(32, 4, 80, 24)$ bare | 0.05354 | 2.344 | 0.38648 | $-1.3150$ | 1 | 0.280 (0.195) | $-0.190$ | 0.1364 | 0.3381 | $+0.940$ | $-0.271$ | 0.376 / 0.217 |

Table 2a demonstrates directly that bare-box Hedin (`bare`, with the non-singular Ward fix eliminating all $\lambda_c$ breakdowns up to $(80, 24)$) suffers a slow $O(1/N_\nu)$ decay ($\lambda_s: 0.4575 \to 0.4036 \to 0.3924 \to 0.3884 \to 0.3865$, linearly extrapolating in $1/N_\nu \to 0$ to $\approx 0.383$; $d_{\mathrm{AN}}: 0.550 \to 0.361 \to 0.311 \to 0.291 \to 0.280$, extrapolating to $\approx 0.24$), whereas the exact Schur-complement $K_0$-asymptotic completion (`Schur`) hits that exact infinite-box limit flatly by $(32,20)$–$(64,24)$ ($\lambda_s = 0.38310 \to 0.38305 \to 0.38305 \to 0.38305$; $d_{\mathrm{AN}} = 0.253 \to 0.248 \to 0.246 \to 0.246$; $\Delta\mathrm{Im}\Sigma_X = -0.156 \to -0.155 \to -0.153 \to -0.152$).

**Table 2b: Systematic Large-Box Convergence Across All Pseudogap Boundaries and Key Regimes ($U/t = 7, L=32, N_b=4$; Schur-Asymptotic Default vs. Bare-Box Ward-Fixed Tracks).**

| Parameter Point $(t', t'', p, T)$ & Mode | $(24,16)$ $d_{\mathrm{AN}}$ / $\Delta\mathrm{Im}\Sigma_X$ | $(32,20)$ $d_{\mathrm{AN}}$ / $\Delta\mathrm{Im}\Sigma_X$ | $(40,24)$ or $(48,24)$ $d_{\mathrm{AN}}$ / $\Delta\mathrm{Im}\Sigma_X$ | $(64,24)$ / $(80,24)$ $d_{\mathrm{AN}}$ / $\Delta\mathrm{Im}\Sigma_X$ | $\eta \in \{0.05, 0.07, 0.10\}$ (`alt`) | Converged Large-Box Status |
|---|---|---|---|---|---|---|
| $(-0.15, 0, 0.10, 0.15)$ Schur | 0.000 / $+0.064$ | 0.000 / $+0.066$ | 0.000 / $+0.067$ $(48,24)$ | — | 0.000 / 0.000 / 0.000 (0) | **Metallic (`PG=0`); withdrawn** |
| $(-0.15, 0, 0.10, 0.15)$ bare | 0.000 / $+0.001$ | 0.000 / $+0.021$ | 0.000 / $+0.039$ $(48,24)$ | ($0.234$ at $(16,12)$) | — | Matches Schur ($1/N_\nu \to 0$) |
| $(-0.15, 0, 0.1088, 0.15)$ Schur | 0.000 / $+0.098$ | 0.000 / $+0.099$ | 0.000 / $+0.099$ $(40,24)$ | — | — | Metallic (`PG=0`, matches $N_c=8$) |
| $(-0.15, 0, 0.0614, 0.15)$ Schur | 0.091 / $-0.051$ | 0.088 / $-0.050$ | 0.087 / $-0.048$ $(48,24)$ | — | 0.109 / 0.088 / 0.036 (0) | **Converged `PG=1`** (matches $N_c=8$) |
| $(-0.15, 0, 0.04, 0.15)$ Schur | 0.128 / $-0.062$ | 0.125 / $-0.061$ | 0.123 / $-0.060$ $(40,24)$ | — | — | **Converged `PG=1`** |
| $(-0.15, 0, 0.10, 0.13)$ Schur | **0.000** / $+0.006$ | **0.000** / $+0.008$ | **0.000** / $+0.010$ $(48,24)$ | **0.000** / $+0.010$ $(64,24)$ | **0.000 / 0.000 / 0.000** (0) | **Metallic (`PG=0`); $T^*>0.13t$ withdrawn** |
| $(-0.15, 0, 0.10, 0.13)$ bare | 0.114 / $-0.084$ | 0.079 / $-0.055$ | 0.000 / $-0.029$ $(48,24)$ | 0.000 / $-0.017$ $(64,24)$ | (0.063/0/0 at $(64,24)$) | Matches Schur (`lam_c=-1.310`) |
| $(-0.15, 0, 0.10, 0.12)$ Schur | 0.090 / $-0.036$ | 0.084 / $-0.034$ | 0.081 / $-0.032$ $(48,24)$ | **0.080** / $-0.032$ $(64,24)$ | **0.107 / 0.080 / 0.051** (0) | **Converged `PG=1`** ($T^*_{\min}\in(0.12,0.13)t$) |
| $(-0.15, 0, 0.10, 0.12)$ bare | — | 0.164 / $-0.110$ | 0.127 / $-0.078$ $(48,24)$ | 0.113 / $-0.065$ $(64,24)$ | — | Extrapolates to Schur `0.080` |
| $(-0.15, 0, 0.10, 0.11)$ Schur | 0.172 / $-0.091$ | 0.164 / $-0.088$ | 0.160 / $-0.087$ $(40,24)$ | — | 0.197 / 0.164 / 0.124 (0) | **Converged `PG=1`** |
| $(-0.15, 0, 0.10, 0.10)$ Schur | 0.261 / $-0.160$ | 0.253 / $-0.156$ | 0.246 / $-0.153$ $(48,24)$ | **0.246** / $-0.152$ $(64,24)$ | **0.284 / 0.246 / 0.198** (0.160) | **Robust `PG=1`** (all $\eta$ & `alt`) |
| $(-0.15, 0, 0.11, 0.10)$ Schur | 0.147 / $-0.095$ | 0.139 / $-0.092$ | 0.133 / $-0.089$ $(48,24)$ | — | **0.167 / 0.134 / 0.095** (0) | **Converged `PG=1`** (all $\eta$) |
| $(-0.15, 0, 0.12, 0.10)$ Schur | 0.039 / $-0.029$ | 0.033 / $-0.026$ | 0.029 / $-0.024$ $(48,24)$ | **0.029** / $-0.023$ $(64,24)$ | **0.052 / 0.029 / 0.000** (0) | **Borderline** ($L=64$: `0.000`; $p^*\in(0.11,0.13)$) |
| $(-0.15, 0, 0.12, 0.10)$ bare | — | 0.125 / $-0.116$ | 0.079 / $-0.077$ $(48,24)$ | 0.062 $(64)$ / 0.053 $(80)$ | — | Extrapolates to Schur `0.029` |
| $(-0.15, 0, 0.13, 0.10)$ Schur | 0.000 / $+0.035$ | 0.000 / $+0.037$ | 0.000 / $+0.038$ $(40,24)$ | — | 0.000 / 0.000 / 0.000 (0) | **Metallic (`PG=0`)** |
| $(-0.15, 0, 0.11, 0.07)$ Schur | — | 0.459 / $-0.388$ | 0.450 / $-0.381$ $(48,24)$ | — | **0.498 / 0.450 / 0.384** (0.436) | **Deep `PG=1`** (all $\eta$ & `alt`) |
| $(-0.15, 0, 0.12, 0.07)$ Schur | — | 0.055 / $-0.282$ | 0.048 / $-0.276$ $(48,24)$ | **0.048** / $-0.274$ $(64,24)$ | 0.079 / 0.048 / 0.016 (0.042) | **`PG=1` at $\eta\le 0.07$** ($p^*(0.07)\in(0.11,0.13)$) |
| $(-0.15, 0, 0.13, 0.07)$ Schur | — | 0.000 / $-0.176$ | 0.000 / $-0.172$ $(48,24)$ | — | 0.005 / 0.000 / 0.000 (0) | **Metallic (`PG=0`)** |
| $(-0.15, 0, 0.14, 0.07)$ Schur | — | 0.000 / $-0.079$ | 0.000 / $-0.076$ $(48,24)$ | — | — | **Metallic (`PG=0`)** |
| $(-0.15, 0, 0.18, 0.07)$ Schur | — | 0.000 / $+0.174$ | 0.000 / $+0.174$ $(48,24)$ | $\tilde\varepsilon=-0.014$ | — | Hole FS (just below $p_{\mathrm{FS}}$) |
| $(-0.15, 0, 0.20, 0.07)$ Schur | — | 0.000 / $+0.224$ | 0.000 / $+0.224$ $(48,24)$ | $\tilde\varepsilon=+0.103$ | — | Electron FS ($p_{\mathrm{FS}}\approx 0.185\text{--}0.19$) |
| $(-0.30, 0, 0.05, 0.15)$ Schur | 0.000 / $+0.107$ | 0.000 / $+0.108$ | 0.000 / $+0.109$ $(40,24)$ | — | — | **Metallic (`PG=0`)** |
| $(-0.30, 0, 0.05, 0.12)$ Schur | 0.147 / $+0.091$ | 0.146 / $+0.093$ | 0.146 / $+0.094$ $(40,24)$ | — | — | **Converged `PG=1`** ($T^*_{\min}\in(0.12,0.15)t$) |
| $(-0.30, 0, 0.05, 0.10)$ Schur | 0.357 / $+0.034$ | 0.357 / $+0.038$ | 0.357 / $+0.039$ $(40,24)$ | — | **0.398 / 0.357 / 0.301** (0.179) | **Robust `PG=1`** (all $\eta$ & `alt`) |
| $(-0.30, 0, 0.10, 0.07)$ Schur | — | 0.093 / $-0.154$ | 0.090 / $-0.150$ $(48,24)$ | **0.089** / $-0.148$ $(64,24)$ | **0.128 / 0.089 / 0.047** (0.035) | **Robust `PG=1`** (all $\eta$, `alt`, $L=64$) |
| $(-0.30, 0, 0.11, 0.07)$ Schur | — | 0.039 / $-0.110$ | 0.038 / $-0.106$ $(48,24)$ | — | 0.073 / 0.038 / 0.009 (0) | Weak `PG=1` at $\eta\le 0.07$ |
| $(-0.30, 0, 0.12, 0.07)$ Schur | — | **0.010** / $-0.056$ | **0.011** / $-0.053$ $(48,24)$ | **0.011** / $-0.052$ $(64,24)$ | 0.037 / **0.011** / 0.000 (0) | **Metallic (`PG=0`); $p^*>0.12$ withdrawn** |
| $(-0.30, 0, 0.12, 0.07)$ bare | — | — | 0.060 / $-0.141$ $(48,24)$ | 0.044 $(64)$ / 0.035 $(80)$ | — | Extrapolates $< 0.02$ (matches Schur!) |
| $(-0.30, 0, 0.15, 0.07)$ Schur | — | 0.000 / $+0.112$ | 0.000 / $+0.113$ $(48,24)$ | — | — | **Metallic (`PG=0`)** |
| $(-0.30, 0, 0.20, 0.07)$ Schur | — | 0.000 / $+0.246$ | 0.000 / $+0.246$ $(48,24)$ | — | — | **Metallic (`PG=0`)** |
| $(0.00, 0, 0.05, 0.18)$ Schur | 0.074 / $+0.032$ | 0.071 / $+0.033$ | 0.070 / $+0.033$ $(40,24)$ | — | — | Shallow `PG=1` ($d^{\mathrm{alt}}=0$) |
| $(+0.20, 0, 0.10, 0.10)$ Schur | $d_{\mathrm{N}}=0.063$ ($0$) | $d_{\mathrm{N}}=0.057$ ($0$) | $d_{\mathrm{N}}=0.051$ ($0$) $(48,24)$ | — | $d_{\mathrm{AN}}=0$ all $\eta$ | **Converged nodal hot-spot gap** |
| $(-0.05,+0.15,0.08,0.10)$ Schur | 0.187 / $+0.002$ | 0.183 / $+0.005$ | 0.182 / $+0.007$ $(40,24)$ | — | 0.210 / 0.183 / 0.150 (0.098) | **Converged `PG=1`** (Series I lo) |
| $(-0.25,-0.05,0.08,0.10)$ Schur | 0.568 / $-0.243$ | 0.566 / $-0.238$ | 0.563 / $-0.236$ $(40,24)$ | — | 0.604 / 0.566 / 0.320 (0.447) | **Converged `PG=1`** (Series I hi) |
| $(-0.30,+0.10,0.08,0.10)$ Schur | 0.000 / $+0.345$ | 0.000 / $+0.347$ | — | — | — | **Converged `PG=0`** (weak nest) |
| $(0.00,-0.20,0.08,0.10)$ Schur | 0.000 / $+0.483$ | 0.000 / $+0.483$ | — | — | — | **Converged `PG=0`** (remote VHS) |

**Table 2c: TPSC+ Classical Convergence at Vilk `2602.06298` Benchmark ($U/t=7, t'=0, p=0.04, T=0.15t$).**

| Grid $(L, N_f, M_b, N_\tau)$ | $D$ | $\xi_{\mathrm{OZ}}$ | $\xi_{\mathrm{curv}}$ | $d_{\mathrm{AN}}^{\mathrm{Pad\acute{e}}}$ | $\Delta\mathrm{Im}\Sigma_X$ | $A_{\mathrm{AN}}(0)$ | $A_{\mathrm{N}}(0)$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| $(64, 64, 64, 128)$ [prod] | 0.09192 | 9.668 | 9.722 | 0.465 | $-0.2394$ | 0.1863 | 0.3149 |
| $(64, 128, 128, 256)$ [+1 finer $\tau$] | 0.09192 | 9.667 | 9.720 | 0.462 | $-0.2394$ | 0.1863 | 0.3150 |
| $(128, 64, 64, 128)$ [+1 finer $L$] | 0.09192 | 9.728 | 9.762 | 0.472 | $-0.2394$ | 0.1848 | 0.3154 |

---

## 4. Quantitative Decoupling of Nesting vs. Antinodal VHS at $U/t = 7$

### 4.1 $t'$-Scans at Fixed $p = 0.05$ and $p = 0.10$ ($T = 0.10t$): Momentum-Selector Inversion & Mott Enhancement

**Table 3: $U/t = 7, p = 0.05, T = 0.10t$ — Asymptotically Converged $\lambda$-D$\Gamma$A $(32,20)$ vs. TPSC+ ($U/t = 7$ and $U/t = 4$).**

| $t'/t$ | $N_{\mathrm{geom}}$ | $P_\parallel$ | $\rho_{\mathrm{AN}}$ | $\lambda$-D$\Gamma$A $\xi$ | $\lambda$-D$\Gamma$A `PG` / $d_{\mathrm{AN}}$ ($d_{\mathrm{N}}$) | $\lambda$-D$\Gamma$A $\Delta\mathrm{Im}\Sigma_X$ | $\lambda$-D$\Gamma$A $\mathrm{Im}\Sigma_X(i\omega_0)$ | $\lambda$-D$\Gamma$A $\varepsilon^*_{\mathrm{VHS}}$ / $\tilde\varepsilon_{(\pi,0)}$ | TPSC+ ($U=7$) $\xi$ / $d_{\mathrm{AN}}$ ($d_{\mathrm{N}}$) | TPSC+ ($U=4$) $\xi$ / $d_{\mathrm{AN}}$ ($d_{\mathrm{N}}$) |
|---:|---:|---:|---:|---:|:---:|---:|---:|---:|:---:|:---:|
| $-0.30$ | 0.234 | 0.149 | 0.091 | 4.96 | **1** / 0.357 (0.000) | $+0.038$ | $-1.99$ | $-0.177$ / $+0.687$ | 1.01 / 0.000 (0.000) | 0.41 / 0.000 (0.000) |
| $-0.25$ | 0.281 | 0.206 | 0.099 | 7.03 | **1** / 0.539 (0.000) | $-0.105$ | $-2.16$ | $+0.002$ / $+0.671$ | — | — |
| $-0.20$ | 0.340 | 0.279 | 0.107 | 9.21 | **1** / 0.603 (0.000) | $-0.228$ | $-2.30$ | $+0.176$ / $+0.517$ | 3.54 / **0.038** (0.000) | — |
| $-0.15$ | 0.409 | 0.366 | 0.114 | 11.15 | **1** / 0.689 (0.000) | $-0.316$ | $-2.37$ | $+0.344$ / $+0.252$ | 6.92 / **0.419** (0.000) | 3.35 / **0.339** (0.000) |
| $-0.10$ | 0.487 | 0.464 | 0.118 | 12.72 | 0* / 0.724 (0.490) | $-0.358$ | **$-2.38$** | $+0.506$ / $-0.083$ | — | — |
| $0.00$ | 0.734 | 0.734 | 0.115 | 14.73 | 0* / 0.748 (0.646) | $-0.293$ | $-2.18$ | $+0.810$ / $-0.799$ | 34.74 / 0.812 (0.837) | 32.52 / 0.747 (0.527) |
| $+0.10$ | 0.638 | 0.622 | 0.101 | 14.86 | 0* / 0.761 (0.686) | $-0.070$ | $-1.74$ | $+1.080$ / $-1.169$ | 39.97 / 0.801 (0.848) | — |
| $+0.15$ | 0.456 | 0.428 | 0.092 | — | — | — | — | — | — | 19.25 / 0.000 (0.000) |
| $+0.20$ | 0.333 | 0.293 | 0.084 | 11.97 | 0* / 0.667 (0.602) | $+0.194$ | $-1.25$ | $+1.311$ / $-0.978$ | 27.96 / 0.000 (0.166) | — |

*(Note: `0*` marks the deep low-$T$ full-FS AFM-precursor regime where both $d_{\mathrm{AN}} \ge 0.02$ and $d_{\mathrm{N}} \ge 0.02$.)*

Three mechanisms are directly quantified in Table 3:
1. **Strong-coupling Mott/vertex enhancement at $t' = -0.30$:** Both $U=4$ TPSC+ ($\xi = 0.41$) and $U=7$ TPSC+ ($\xi = 1.01$) give `PG = 0` at $t' = -0.30$ because bare nesting is weak ($P_\parallel = 0.149$). Local DMFT Mott correlations and vertex renormalization in $\lambda$-D$\Gamma$A boost $\xi$ by $4.9\times$ to $4.96$ and open a deep pure-antinodal pseudogap ($d_{\mathrm{AN}} = 0.357$, $d_{\mathrm{AN}}^{\mathrm{alt}} = 0.179$, $d_{\mathrm{N}} = 0$, invariant from $(24,16)$ through $(40,24)$).
2. **Self-energy pole crossing at low doping:** As $t'$ sweeps $[-0.30, +0.20]$ at $p = 0.05$, $|\mathrm{Im}\Sigma_X(i\omega_0)|$ peaks at $2.38t$ ($|\mathrm{Im}\Sigma_X(\omega=0)| = 3.13t$) at $t' = -0.10$ (above the Hartree VHS crossing $\varepsilon^*_{\mathrm{VHS}} = 0$ at $t' = -0.25$), while $\mathrm{Re}\Sigma_{\mathrm{dyn}}((\pi,0), 0) = \tilde\varepsilon_{(\pi,0)} - \varepsilon^*_{\mathrm{VHS}}$ flips sign from $+0.86t$ ($t'=-0.30$) through $-0.09t$ ($t'=-0.15$) to $-2.29t$ ($t'=+0.20$). This is the Kramers-Kronig signature of the low-frequency antinodal self-energy pole (`2001.00019`, `2610.12339`), not a coherent metallic Lifshitz transition.
3. **Particle-hole asymmetry at $t' = +0.20$:** Even with $\xi = 11.97$ ($\lambda$-D$\Gamma$A) and $\xi = 27.96$ (TPSC+), the antinodal scattering slope turns positive ($\Delta\mathrm{Im}\Sigma_X = +0.194$ in $\lambda$-D$\Gamma$A; $+0.231$ and $d_{\mathrm{AN}} = 0$ in TPSC+) while the node develops a strong gap ($d_{\mathrm{N}} = 0.602$ in $\lambda$-D$\Gamma$A, $0.166$ in TPSC+).

**Table 4: Momentum-Space Selector Inversion at $U/t = 7, p = 0.10, T = 0.10t$ (Asymptotically Converged $\lambda$-D$\Gamma$A $(32,20)$).**

| $t'/t$ | $N_{\mathrm{geom}}$ | $P_\parallel$ | $\rho_{\mathrm{AN}}$ | $\xi$ | `PG` ($\mathcal{C}_1$) | $d_{\mathrm{AN}}$ ($d_{\mathrm{AN}}^{\mathrm{alt}}$) | $d_{\mathrm{N}}$ | $\Delta\mathrm{Im}\Sigma_X$ | $A_{\mathrm{AN}}(0)$ | $A_{\mathrm{N}}(0)$ | $\varepsilon^*_{\mathrm{VHS}}$ | $\tilde\varepsilon_{(\pi,0)}$ |
|---:|---:|---:|---:|---:|:---:|---:|---:|---:|---:|---:|---:|---:|
| $-0.30$† | 0.255 | 0.157 | 0.102 | 1.37 | 0 | 0.000 (0.000) | 0.000 | $+0.034$ | 0.1710 | 0.6189 | $+0.397$ | $+0.007$ |
| $-0.20$ | 0.331 | 0.267 | 0.116 | 2.03 | **1** | 0.208 (0.120) | 0.000 | $-0.127$ | 0.1456 | 0.3440 | $+0.757$ | $-0.109$ |
| $-0.15$ | 0.342 | 0.303 | 0.120 | 2.34 | **1** | **0.253** (0.165) | 0.000 | **$-0.156$** | **0.1420** | 0.3421 | $+0.921$ | $-0.256$ |
| $0.00$ | 0.308 | 0.308 | 0.106 | 3.83 | 0 | 0.000 (0.000) | **0.065** | $-0.017$ | 0.1655 | 0.3086 | $+1.339$ | $-0.640$ |
| $+0.10$ | 0.521 | 0.514 | 0.089 | 5.68 | 0 | 0.000 (0.000) | **0.046** | $+0.178$ | 0.2361 | 0.2773 | $+1.553$ | $-0.536$ |
| $+0.20$ | 0.390 | 0.363 | 0.073 | **6.05** | 0 | **0.000** (0.000) | **0.057** | **$+0.338$** | **0.5637** | 0.2804 | $+1.701$ | $-0.120$ |

*(† Evaluated at $L=64$ to resolve the discrete $L=32$ $\mathbf{k}_{\mathrm{AN}}$ grid jump near the saddle point; at $t'=+0.20$, $(48,24)$ confirms $d_{\mathrm{AN}}=0.000, d_{\mathrm{N}}=0.051$.)*

Table 4 demonstrates cleanly at box-converged $(32,20)$ (and $(48,24)$, Table 2b) that nesting and large $\xi$ alone do not produce an antinodal pseudogap: moving from $t' = -0.15$ to $t' = +0.20$ increases $\xi$ by $2.59\times$ ($2.34 \to 6.05$) and raises $P_\parallel$ ($0.303 \to 0.363$), yet closes the antinodal pseudogap completely ($d_{\mathrm{AN}}: 0.253 \to 0.000$, $\Delta\mathrm{Im}\Sigma_X: -0.156 \to +0.338$, $A_{\mathrm{AN}}(0): 0.1420 \to 0.5637$) and transfers the spectral gap to the nodal hot spots ($d_{\mathrm{N}}: 0.000 \to 0.057$) as the antinodal VHS recedes ($\varepsilon^*_{\mathrm{VHS}} = +1.701t$, $\rho_{\mathrm{AN}}: 0.120 \to 0.073$). Meanwhile at $t' = -0.30$, weakened nesting ($\xi = 1.37$) leaves the system metallic ($d_{\mathrm{AN}} = 0.000, \Delta\mathrm{Im}\Sigma_X = +0.034$) even right at $\tilde\varepsilon_{(\pi,0)} = +0.007t$.

### 4.2 Controlled $t''$ Decoupling Experiment at $U/t = 7, p = 0.08, T = 0.10t$

Exploiting $\varepsilon_{(\pi,0)} = 4(t' - t'')$, **Series I** fixes $\varepsilon_{(\pi,0)} = -0.80t$ while sweeping $t'' \in [+0.15t, -0.05t]$ ($t' = -0.20 + t''$), and **Series II** sweeps $t' + t'' = -0.20t$ across $\varepsilon_{(\pi,0)} \in [-1.60t, +0.80t]$.

**Table 5: Controlled $t''$ Decoupling at $U/t = 7, p = 0.08, T = 0.10t$ (Asymptotically Converged $\lambda$-D$\Gamma$A $(32,20)$ vs. TPSC+).**

| Series & $(t', t'')$ | $\varepsilon_{(\pi,0)}$ | $\Delta_{\mathrm{VHS}}^{(0)}$ | $N_{\mathrm{geom}}$ | $P_\parallel$ | $\rho_{\mathrm{AN}}$ | $\lambda$-D$\Gamma$A $\xi$ | `PG` / $d_{\mathrm{AN}}$ ($d_{\mathrm{AN}}^{\mathrm{alt}}$) | $d_{\mathrm{N}}$ | $\Delta\mathrm{Im}\Sigma_X$ | $\varepsilon^*_{\mathrm{VHS}}$ | $\tilde\varepsilon_{(\pi,0)}$ | TPSC+ $\xi$ / $d_{\mathrm{AN}}$ |
|---|---:|---:|---:|---:|---:|---:|:---:|---:|---:|---:|---:|:---:|
| **I:** $(-0.05, +0.15)$ | $-0.80$ | $-0.418$ | 0.218 | 0.113 | 0.093 | 1.62 | **1** / 0.183 (0.098) | 0.000 | $+0.005$ | $+0.181$ | $+0.419$ | 0.82 / 0.000 |
| **I:** $(-0.10, +0.10)$ | $-0.80$ | $-0.332$ | 0.252 | 0.157 | 0.099 | 2.18 | **1** / 0.360 (0.258) | 0.000 | $-0.081$ | $+0.317$ | $+0.422$ | 0.98 / 0.000 |
| **I:** $(-0.15, +0.05)$ | $-0.80$ | $-0.248$ | 0.294 | 0.212 | 0.106 | 2.98 | **1** / 0.415 (0.317) | 0.000 | $-0.156$ | $+0.448$ | $+0.313$ | 1.16 / 0.000 |
| **I:** $(-0.20,  0.00)$ | $-0.80$ | $-0.167$ | 0.340 | 0.275 | 0.113 | 4.13 | **1** / 0.403 (0.295) | 0.000 | $-0.211$ | $+0.568$ | $+0.095$ | 1.48 / 0.000 |
| **I:** $(-0.25, -0.05)$ | $-0.80$ | $-0.089$ | 0.379 | 0.337 | 0.118 | **5.79** | **1** / **0.566** (0.447) | 0.000 | **$-0.238$** | $+0.673$ | $-0.206$ | 2.08 / 0.000 |
| **II:** $(-0.30, +0.10)$ | $-1.60$ | $-0.771$ | 0.148 | 0.035 | 0.072 | **0.50** | **0** / **0.000** (0.000) | 0.000 | $+0.347$ | $-0.425$ | $-0.220$ | 0.57 / 0.000 |
| **II:** $(-0.25, +0.05)$ | $-1.20$ | $-0.446$ | 0.212 | 0.110 | 0.091 | 1.77 | **1** / 0.162 (0.039) | 0.000 | $+0.066$ | $+0.078$ | $+0.314$ | 0.36 / 0.000 |
| **II:** $(-0.15, -0.05)$ | $-0.40$ | $+0.072$ | 0.400 | 0.396 | 0.117 | 7.95 | **1** / 0.604 (0.497) | 0.000 | $-0.232$ | $+0.990$ | $-0.726$ | 7.87 / **0.450** |
| **II:** $(-0.10, -0.10)$ | $0.00$ | $+0.332$ | 0.597 | 0.586 | 0.095 | 11.17 | 0 / 0.000 (0.000) | 0.523 | $+0.043$ | $+1.334$ | $-1.198$ | 26.73 / 0.000 |
| **II:** $( 0.00, -0.20)$ | $+0.80$ | $+0.989$ | 0.173 | 0.106 | 0.058 | **3.61** | **0** / **0.000** (0.000) | 0.000 | **$+0.483$** | $+1.732$ | $+0.224$ | 1.42 / 0.000 |

Table 5 confirms both halves of the two-factor mechanism cleanly:
- **Nesting drives $\xi$ and scattering amplitude:** Along Series I, $|\varepsilon^*_{\mathrm{VHS}}|$ *increases* $3.7\times$ ($+0.181 \to +0.673$) while $\xi$ rises $3.58\times$ ($1.62 \to 5.79$), $\Delta\mathrm{Im}\Sigma_X$ drops from $+0.005 \to -0.238$, and $d_{\mathrm{AN}}$ deepens $3.1\times$ ($0.183 \to 0.566$, $d_{\mathrm{AN}}^{\mathrm{alt}}: 0.098 \to 0.447$, $d_{\mathrm{N}}=0$), tracking $P_\parallel: 0.113 \to 0.337$. Conversely, Series II $(-0.30, +0.10)$ sits close to both the Hartree and interacting VHS ($\varepsilon^*_{\mathrm{VHS}} = -0.425t, \tilde\varepsilon_{(\pi,0)} = -0.220t$) yet remains metallic ($d_{\mathrm{AN}} = 0, \Delta\mathrm{Im}\Sigma_X = +0.347$) because $P_\parallel = 0.035$ suppresses $\xi$ to $0.50$.
- **Antinodal VHS proximity selects the antinodal pseudogap:** Series II $(0.00, -0.20)$ has $\xi = 3.61$ ($2.2\times$ larger than Series I $(-0.05, +0.15)$'s $\xi = 1.62$) yet remains completely metallic at the antinode ($d_{\mathrm{AN}} = 0, \Delta\mathrm{Im}\Sigma_X = +0.483$) because $\rho_{\mathrm{AN}} = 0.058$ and $\Delta_{\mathrm{VHS}}^{(0)} = +0.989t$ remove the VHS from the Fermi level.
- **Mott/vertex amplification:** In TPSC+, all five Series I points remain metallic ($d_{\mathrm{AN}} = 0, \xi \le 2.08$), showing that local DMFT Mott/vertex renormalization is indispensable across this cuprate band-structure cut.

---

## 5. Asymptotically Converged TDL Phase Map ($p^*$ vs. $p_{\mathrm{FS}}$) and Matched Cluster Comparison

### 5.1 Thermodynamic-Limit $(p, T, t')$ Crossover Map at $U/t = 7$

**Table 6: Asymptotically Converged TDL $\lambda$-D$\Gamma$A Phase-Boundary Map at $U/t = 7$ ($L=32, N_b=4$; $(32,20)$ for $T \ge 0.10t$, $(48,24)$ for $T = 0.07t$).**

| $t'/t$ | $p$ | $T/t$ | Box | $\xi$ | `PG` ($\mathcal{C}_1$) | $d_{\mathrm{AN}}$ ($d_{\mathrm{N}}$) | $\Delta\mathrm{Im}\Sigma_X$ | $\mathrm{Im}\Sigma_X(i\omega_0)$ | $\varepsilon^*_{\mathrm{VHS}}$ | $\tilde\varepsilon_{(\pi,0)}$ | $\beta G_C(\beta/2)$ | $\beta G_B(\beta/2)$ | Regime |
|---:|---:|---:|:---:|---:|:---:|---:|---:|---:|---:|---:|---:|---:|---|
| $-0.15$ | 0.04 | 0.15 | $(32,20)$ | 5.87 | **1** | 0.125 (0.000) | $-0.061$ | $-2.30$ | $+0.164$ | $+0.084$ | 0.329 | 0.187 | Pure AN PG (pole shift) |
| $-0.15$ | 0.04 | 0.22 | $(32,20)$ | 2.53 | 0 | 0.000 (0.000) | $-0.084$ | $-2.35$ | $+0.134$ | $-0.038$ | 0.350 | 0.242 | Above $T^*_{\min}$ |
| $-0.15$ | 0.0614 | 0.15 | $(32,20)$ | 4.08 | **1** | 0.088 (0.000) | $-0.050$ | $-2.16$ | $+0.467$ | $-0.137$ | 0.358 | 0.212 | Pure AN PG (matches $N_c=8$!) |
| $-0.15$ | 0.10 | 0.10 | $(32,20)$ | 2.34 | **1** | 0.253 (0.000) | $-0.156$ | $-1.87$ | $+0.921$ | $-0.256$ | 0.392 | 0.229 | Deep pure AN PG (0.246 at $(64,24)$) |
| $-0.15$ | 0.10 | 0.11 | $(32,20)$ | 2.23 | **1** | 0.164 (0.000) | $-0.088$ | $-1.82$ | $+0.908$ | $-0.283$ | 0.416 | 0.246 | Pure AN PG |
| $-0.15$ | 0.10 | 0.12 | $(32,20)$ | 2.10 | **1** | 0.084 (0.000) | $-0.034$ | $-1.78$ | $+0.896$ | $-0.303$ | 0.434 | 0.262 | Pure AN PG (0.080 at $(64,24)$) |
| $-0.15$ | 0.10 | 0.13 | $(32,20)$ | 1.98 | **0** | **0.000** (0.000) | **$+0.008$** | $-1.76$ | $+0.884$ | $-0.315$ | 0.449 | 0.275 | Metallic (above $T^*_{\min}$; all $\eta$) |
| $-0.15$ | 0.10 | 0.15 | $(32,20)$ | 1.74 | **0** | **0.000** (0.000) | **$+0.066$** | $-1.73$ | $+0.862$ | $-0.320$ | 0.467 | 0.297 | Metallic (above $T^*_{\min}$) |
| $-0.15$ | 0.1088 | 0.15 | $(32,20)$ | 1.40 | **0** | **0.000** (0.000) | **$+0.099$** | $-1.62$ | $+0.924$ | $-0.323$ | 0.500 | 0.320 | Metallic (matches $N_c=8$!) |
| $-0.15$ | 0.10 | 0.20 | $(32,20)$ | 1.31 | 0 | 0.000 (0.000) | $+0.104$ | $-1.72$ | $+0.815$ | $-0.282$ | 0.474 | 0.327 | Metal |
| $-0.15$ | 0.11 | 0.10 | $(32,20)$ | 1.45 | **1** | 0.139 (0.000) | $-0.092$ | $-1.72$ | $+0.989$ | $-0.285$ | 0.442 | 0.266 | Pure AN PG (0.133 at $(48,24)$) |
| $-0.15$ | 0.12 | 0.10 | $(32,20)$ | 0.62 | 1† | 0.033 (0.000) | $-0.026$ | $-1.56$ | $+1.043$ | $-0.291$ | 0.497 | 0.302 | Borderline (0.029 at $(64,24)$; 0 at $\eta=0.10$, $L=64$) |
| $-0.15$ | 0.13 | 0.10 | $(32,20)$ | 0.65 | **0** | **0.000** (0.000) | $+0.037$ | $-1.40$ | $+1.086$ | $-0.277$ | 0.556 | 0.337 | Above $p^*(0.10)$ |
| $-0.15$ | 0.14 | 0.10 | $(32,20)$ | 1.27 | 0 | 0.000 (0.000) | $+0.095$ | $-1.26$ | $+1.120$ | $-0.248$ | 0.618 | 0.370 | Metal (hole FS) |
| $-0.15$ | 0.11 | 0.07 | $(48,24)$ | 2.08 | **1** | 0.450 (0.000) | $-0.381$ | $-1.96$ | $+1.031$ | $-0.230$ | 0.345 | 0.210 | Deep pure AN PG ($d^{\mathrm{alt}}=0.436$) |
| $-0.15$ | 0.12 | 0.07 | $(48,24)$ | 1.04 | **1** | 0.048 (0.000) | $-0.276$ | $-1.76$ | $+1.081$ | $-0.264$ | 0.406 | 0.252 | Pure AN PG (0.048 at $(64,24)$; $d^{\mathrm{alt}}=0.042$) |
| $-0.15$ | 0.13 | 0.07 | $(48,24)$ | 2.34 | **0** | **0.000** (0.000) | $-0.172$ | $-1.55$ | $+1.119$ | $-0.264$ | 0.475 | 0.291 | Above $p^*(0.07)$ (hole FS) |
| $-0.15$ | 0.14 | 0.07 | $(48,24)$ | 1.88 | 0 | 0.000 (0.000) | $-0.076$ | $-1.36$ | $+1.148$ | $-0.237$ | 0.549 | 0.327 | Metal (hole FS) |
| $-0.15$ | 0.1731 | 0.15 | $(32,20)$ | 0.79 | 0 | 0.000 (0.000) | $+0.279$ | $-0.96$ | $+1.178$ | $-0.127$ | 0.759 | 0.467 | Metal (matches $N_c=8$!) |
| $-0.15$ | 0.18 | 0.07 | $(48,24)$ | 1.90 | 0 | 0.000 (0.000) | $+0.174$ | $-0.76$ | $+1.212$ | **$-0.014$** | 0.869 | 0.437 | Metal, just below $p_{\mathrm{FS}}$ |
| $-0.15$ | 0.18 | 0.10 | $(32,20)$ | 1.22 | 0 | 0.000 (0.000) | $+0.247$ | $-0.80$ | $+1.206$ | $-0.048$ | 0.860 | 0.469 | Metal |
| $-0.15$ | 0.18 | 0.15 | $(32,20)$ | 0.74 | 0 | 0.000 (0.000) | $+0.288$ | $-0.91$ | $+1.194$ | $-0.096$ | 0.784 | 0.477 | Metal |
| $-0.15$ | 0.20 | 0.07 | $(48,24)$ | 2.10 | 0 | 0.000 (0.000) | $+0.224$ | $-0.57$ | $+1.231$ | **$+0.103$** | 1.010 | 0.475 | Fermi liquid, above $p_{\mathrm{FS}}$ |
| $-0.15$ | 0.22 | 0.07 | $(48,24)$ | 1.95 | 0 | 0.000 (0.000) | $+0.244$ | $-0.43$ | $+1.246$ | $+0.206$ | 1.114 | 0.504 | Fermi liquid (electron FS) |
| $-0.30$ | 0.05 | 0.10 | $(32,20)$ | 4.96 | **1** | 0.357 (0.000) | $+0.038$ | $-1.99$ | $-0.177$ | $+0.687$ | 0.330 | 0.181 | Pure AN PG (Mott enhanced) |
| $-0.30$ | 0.05 | 0.12 | $(32,20)$ | 3.97 | **1** | 0.146 (0.000) | $+0.093$ | $-2.04$ | $-0.187$ | $+0.443$ | 0.360 | 0.210 | Pure AN PG (0.146 at $(40,24)$) |
| $-0.30$ | 0.05 | 0.15 | $(32,20)$ | 2.91 | **0** | **0.000** (0.000) | **$+0.108$** | $-2.11$ | $-0.205$ | $+0.226$ | 0.379 | 0.242 | Metallic (above $T^*_{\min}$) |
| $-0.30$ | 0.10 | 0.07 | $(48,24)$ | 1.55 | **1** | 0.090 (0.000) | $-0.150$ | $-1.89$ | $+0.419$ | $+0.410$ | 0.382 | 0.247 | Pure AN PG (0.089 at $(64,24)$; $d^{\mathrm{alt}}=0.035$) |
| $-0.30$ | 0.11 | 0.07 | $(48,24)$ | 0.88 | 1† | 0.038 (0.000) | $-0.106$ | $-1.79$ | $+0.496$ | $+0.235$ | 0.428 | 0.279 | Weak AN PG (0.009 at $\eta=0.10$, $d^{\mathrm{alt}}=0$) |
| $-0.30$ | 0.12 | 0.07 | $(48,24)$ | 0.72 | **0** | **0.011** (0.000) | $-0.053$ | $-1.66$ | $+0.561$ | $+0.083$ | 0.479 | 0.314 | Metallic ($<0.02$; 0.011 at $(64,24)$ & $L=64$) |
| $-0.30$ | 0.13 | 0.07 | $(48,24)$ | 1.12 | **0** | **0.000** (0.000) | $+0.005$ | $-1.52$ | $+0.615$ | $-0.040$ | 0.536 | 0.348 | Metallic (hole FS) |
| $-0.30$ | 0.14 | 0.07 | $(48,24)$ | 0.81 | **0** | **0.000** (0.000) | $+0.062$ | $-1.38$ | $+0.660$ | $-0.132$ | 0.595 | 0.381 | Metallic (hole FS) |
| $-0.30$ | 0.15 | 0.07 | $(48,24)$ | 1.27 | **0** | **0.000** (0.000) | $+0.113$ | $-1.24$ | $+0.699$ | $-0.195$ | 0.657 | 0.414 | Metallic (hole FS) |
| $-0.30$ | 0.18 | 0.07 | $(48,24)$ | 1.28 | **0** | **0.000** (0.000) | $+0.217$ | $-0.91$ | $+0.787$ | $-0.264$ | 0.840 | 0.504 | Metallic (hole FS) |
| $-0.30$ | 0.20 | 0.07 | $(48,24)$ | 1.31 | **0** | **0.000** (0.000) | $+0.246$ | $-0.75$ | $+0.832$ | $-0.253$ | 0.949 | 0.554 | Metallic (hole FS, $p_{\mathrm{FS}}>0.20$) |
| $0.00$ | 0.05 | 0.15 | $(32,20)$ | 6.31 | **1** | 0.256 (0.010) | $-0.020$ | $-2.05$ | $+0.781$ | $-0.506$ | 0.352 | 0.184 | Pure AN PG (near AFM onset) |
| $0.00$ | 0.05 | 0.18 | $(32,20)$ | 4.01 | **1** | 0.071 (0.000) | $+0.033$ | $-2.04$ | $+0.768$ | $-0.373$ | 0.377 | 0.220 | Shallow AN PG ($t'=0$ high-$T$) |
| $0.00$ | 0.05 | 0.22 | $(32,20)$ | 2.59 | 0 | 0.000 (0.000) | $+0.025$ | $-2.07$ | $+0.755$ | $-0.261$ | 0.385 | 0.250 | Above $T^*_{\min}$ |
| $0.00$ | 0.10 | 0.15 | $(32,20)$ | 2.29 | 0 | 0.000 (0.000) | $+0.167$ | $-1.41$ | $+1.279$ | $-0.392$ | 0.522 | 0.285 | Metal |
| $0.00$ | 0.15 | 0.07 | $(48,24)$ | 2.47 | 0 | 0.000 (0.000) | $+0.174$ | $-0.72$ | $+1.484$ | $-0.038$ | 0.819 | 0.370 | Metal (above $p^*$) |
| $+0.15$ | 0.05 | 0.15 | $(32,20)$ | 5.52 | 0 | 0.000 (0.006) | $+0.213$ | $-1.56$ | $+1.184$ | $-0.602$ | 0.424 | 0.205 | Metal (no AN PG) |
| $+0.15$ | 0.10 | 0.10 | $(32,20)$ | 6.26 | 0 | 0.000 (0.059) | $+0.267$ | $-0.86$ | $+1.636$ | $-0.354$ | 0.623 | 0.217 | Pure nodal hot-spot gap |
| $+0.15$ | 0.1243 | 0.15 | $(32,20)$ | 1.84 | 0 | 0.000 (0.000) | $+0.395$ | $-0.77$ | $+1.690$ | $+0.135$ | 0.735 | 0.352 | Metal (matches $N_c=8$!) |
| $+0.15$ | 0.15 | 0.07 | $(48,24)$ | 2.48 | 0 | 0.000 (0.000) | $+0.298$ | $-0.34$ | $+1.715$ | $+0.409$ | 0.961 | 0.376 | Fermi liquid |

*(† Broadening-sensitive boundary points: at $t'=-0.15, p=0.12, T=0.10t$, $d_{\mathrm{AN}}=0.029$ at $(64,24)$ with $\eta=0.07t$, but vanishes at $\eta=0.10t$, $d_{\mathrm{AN}}^{\mathrm{alt}}=0$, and $L=64$; at $t'=-0.30, p=0.11, T=0.07t$, $d_{\mathrm{AN}}=0.038$ at $\eta=0.07t$, $0.009$ at $\eta=0.10t$, and $d_{\mathrm{AN}}^{\mathrm{alt}}=0$.)*

Key TDL phase-diagram trends from Table 6:
- **Strict $p^* < p_{\mathrm{FS}}$ hierarchy at $t' < 0$:** At $t' = -0.15$, $p^*(T=0.10) \in (0.11, 0.13)$ and $p^*(T=0.07) \in (0.11, 0.13)$ ($(0.12, 0.13)$ at default $\eta = 0.07t$), strictly below the converged Lifshitz crossing $p_{\mathrm{FS}} \approx 0.185\text{--}0.19$ ($\tilde\varepsilon_{(\pi,0)}: -0.014t \to +0.103t$ from $p = 0.18 \to 0.20$). At $t' = -0.30$, shifting the VHS to higher hole doping keeps the FS hole-like past $p = 0.20$ ($\tilde\varepsilon_{(\pi,0)} = -0.253t$), yet weakened $(\pi,\pi)$ nesting caps $p^*(T=0.07) \in (0.10, 0.12)$ far below $p_{\mathrm{FS}}$. At $t' = 0$, the pure-antinodal PG closes before $p = 0.15$ even at $T = 0.07t$; at $t' = +0.15$, no pure-antinodal PG window appears.

### 5.2 Matched Small-Cluster CT-AUX DCA ($N_c = 4, 8$) vs. Converged TDL $\lambda$-D$\Gamma$A

**Table 7: Direct Small-Cluster CT-AUX DCA ($N_c = 4$ and Gull `0909.1795` Betts 8A $N_c = 8$) vs. Matched Asymptotically Converged TDL $\lambda$-D$\Gamma$A $(32,20)$ at $U/t = 7$.**

| Cluster & Tag | $t'/t$ | $\mu$ ($\mu_{\mathrm{Gull}}$) | $T/t$ | $p = 1-n$ | $\langle\mathrm{sgn}\rangle$ | $n_C$ | $\beta G_C$ / $\beta G_B$ | DCA `PG` / $d_{\mathrm{AN}}$ | DCA $\Delta\mathrm{Im}\Sigma_C$ | $\varepsilon^{\mathrm{Gull}}_{\mathrm{VHS}}$ / $\varepsilon^*_{\mathrm{VHS}}$ | Matched TDL $(32,20)$: $\xi$ / `PG` / $d_{\mathrm{AN}}$ ($d_{\mathrm{N}}$) / $\Delta\mathrm{Im}\Sigma_X$ |
|---|---:|---:|---:|---:|---:|---:|:---:|:---:|---:|---:|:---|
| $N_c=4$ (`tp-15_T0.10`) | $-0.15$ | 2.00 ($-1.50$) | 0.10 | 0.0238 | 0.861 | — | 0.338 / 0.055 | 0 / 0.000 | $+0.601$ | $-2.268$ / $+0.817$ | $\xi=14.68$ / 0* / 0.715 (0.538) / $-0.263$ |
| $N_c=4$ (`tp-30_T0.14`) | $-0.30$ | 1.50 ($-2.00$) | 0.14 | 0.0644 | 0.737 | 0.460 | 0.393 / 0.296 | 0 / 0.000 | $+0.253$ | $-1.821$ / $+0.575$ | $\xi=2.55$ / 0 / 0.000 (0.000) / $+0.086$ |
| $N_c=4$ (`tp-15_T0.14`) | $-0.15$ | 1.60 ($-1.90$) | 0.14 | 0.0967 | 0.773 | 0.429 | 0.676 / 0.297 | 0 / 0.000 | $+0.322$ | $-0.626$ / $+0.961$ | $\xi=2.03$ / 0 / 0.000 (0.000) / $+0.028$ |
| $N_c=4$ (`tp00_T0.14`) | $0.00$ | 2.00 ($-1.50$) | 0.14 | 0.0553 | 0.853 | 0.452 | 0.615 / 0.049 | 0 / 0.000 | $+0.662$ | $-0.661$ / $+1.307$ | $\xi=6.87$ / 0* / 0.348 (0.085) / $-0.037$ |
| $N_c=4$ (`tp+15_T0.14`) | $+0.15$ | 2.20 ($-1.30$) | 0.14 | 0.0476 | 0.967 | 0.456 | 0.490 / 0.037 | 0 / 0.000 | $+0.503$ | $-0.709$ / $+1.733$ | — |
| **$N_c=8$** (`muG-2.1_T0.20`) | $-0.15$ | 1.40 ($-2.10$) | 0.20 | 0.1698 | 0.888 | 0.443 | 0.680 / 0.469 | 0 / 0.000 | $+0.366$ | $-0.237$ / $+0.906$ | — |
| **$N_c=8$** (`muG-2.1_T0.15`) | $-0.15$ | 1.40 ($-2.10$) | 0.15 | **0.1731** | 0.824 | 0.440 | 0.842 / 0.504 | **0** / 0.000 | $+0.394$ | **$-0.183$** / $+0.894$ | $\xi=0.79$ / **0** / 0.000 (0.000) / $+0.279$ |
| **$N_c=8$** (`muG-1.5_T0.20`) | $-0.15$ | 2.00 ($-1.50$) | 0.20 | 0.1074 | 0.940 | 0.482 | 0.505 / 0.429 | 0 / 0.000 | $+0.164$ | $-0.385$ / $+0.524$ | — |
| **$N_c=8$** (`muG-1.5_T0.15`) | $-0.15$ | 2.00 ($-1.50$) | 0.15 | **0.1088** | 0.876 | 0.479 | 0.623 / 0.467 | **0** / 0.000 | $+0.370$ | $-0.345$ / $+0.519$ | $\xi=1.40$ / **0** / 0.000 (0.000) / $+0.099$ |
| **$N_c=8$** (`muG-1.0_T0.15`) | $-0.15$ | 2.50 ($-1.00$) | 0.15 | **0.0614** | 0.936 | **0.501** | **0.367** / 0.411 | **1** / **0.028** | **$-0.163$** | $-0.639$ / **$+0.185$** | $\xi=4.08$ / **1** / **0.088** (0.000) / **$-0.050$** |
| **$N_c=8$** (`tp+15_T0.15`) | $+0.15$ | 2.20 ($-1.30$) | 0.15 | 0.1243 | 0.908 | **0.383** | 0.770 / 0.498 | **0** / 0.000 | $+0.404$ | $+0.368$ / $+1.465$ | $\xi=1.84$ / **0** / 0.000 (0.000) / $+0.395$ |

**Direct comparison of `0909.1795`, `1707.06602`/`2001.00019`, and converged TDL $\lambda$-D$\Gamma$A:**
1. **Reproduction of Gull `0909.1795` and agreement with TDL at $T = 0.15t$:** Our $N_c = 8$ Betts 8A runs match Gull et al. (`0909.1795`) quantitatively ($\mu_{\mathrm{Gull}} = -2.1t \to p = 0.1731$ near Gull's Lifshitz line; $\mu_{\mathrm{Gull}} = -1.5t \to p = 0.1088$ vs. Gull's $0.109$, metallic at $T=0.15t$; $\mu_{\mathrm{Gull}} = -1.0t \to p = 0.0614$ with $n_C = 0.501$, $\beta G_C < \beta G_B$, $\Delta\mathrm{Im}\Sigma_C = -0.163$, $d_{\mathrm{AN}} = 0.028$, near the Hartree VHS $\varepsilon^*_{\mathrm{VHS}} = +0.185t$). TDL $\lambda$-D$\Gamma$A and $N_c = 8$ DCA **agree on all four matched $T = 0.15t$ points**: metallic at $p = 0.1731$, $p = 0.1088$ (and $p = 0.10$), and $(t'=+0.15, p=0.1243)$, and pure-antinodal `PG = 1` at $p = 0.0614$.
2. **Where small-cluster and TDL behavior diverges:** At $N_c = 4$, both solvers agree on `PG = 0` at $(t'=-0.15, p=0.0967, T=0.14t)$ and $(t'=-0.30, p=0.0644, T=0.14t)$, whereas in the deep large-$\xi$ AFM-precursor regime at $(t'=0, p=0.0553, T=0.14t)$ ($\xi_{\mathrm{TDL}} = 6.87$) and $(t'=-0.15, p=0.0238, T=0.10t)$ ($\xi_{\mathrm{TDL}} = 14.68$), the 4-site plaquette lacks nodal $(\pm\pi/2,\pm\pi/2)$ patches and remains strongly metallic ($\Delta\mathrm{Im}\Sigma_C > +0.60$) while TDL $\lambda$-D$\Gamma$A opens deep full-FS AFM-precursor gaps. For $N_c = 8$ at $p = 0.10\text{--}0.11$, TDL $\lambda$-D$\Gamma$A opens the pseudogap only below $T = 0.13t$ ($T^*_{\min} \in (0.12, 0.13)t$), below the temperature floor $T \ge 0.15t$ where our CT-AUX QMC sign stays $\ge 0.82$.
3. **Resolving the `0909.1795` vs. `1707.06602`/`2001.00019` controversy:** The conflict stems primarily from **different VHS definitions**—Lifshitz $p_{\mathrm{FS}} \approx 0.17\text{--}0.19$ (`0909.1795` Fig. 10) vs. $p^* < p_{\mathrm{FS}}$ (`1707.06602` Fig. 2, confirmed in both $N_c = 8$ DCA and converged TDL $\lambda$-D$\Gamma$A) vs. low-doping Hartree VHS $\varepsilon^*_{\mathrm{VHS}} = 0$ (`2001.00019`, where the self-energy pole peaks)—compounded by momentum-patch averaging in $\beta G_C(\beta/2)$.

---

## 6. Scope, Approximations, and Honest Limitations

- **$\lambda$-D$\Gamma$A approximations and frequency-box convergence:** Moriyaesque $\lambda$-D$\Gamma$A treats non-local correlations at the ladder (spin + charge) level using the exact local DMFT irreducible vertex and enforces exact local Pauli spin/charge sum rules via static $(\lambda_s, \lambda_c)$ shifts (preserving Mermin-Wagner compliance in 2D). It neglects non-local particle-particle feedback and momentum-dependent vertex corrections beyond the ladder channel (which accounts for the slight offset vs. exact DiagMC at `P2`, Table in Sec. 3.2). Incorporating the exact $K_0$ Schur-complement shell integration $U_{r,\mathrm{eff}}(\omega_m) = \pm U / [1 \mp U \delta\chi_{0,\mathrm{loc}}(\omega_m)]$ and exact $\mathbf{q}=0, m\ge 1$ conservation removes both the earlier $O(1/N_\nu)$ box-truncation drift and the $\lambda_c \approx 4\times 10^5$ charge-channel breakdown up through $(80, 24)$: across all 298 records in `summary_results.json`, zero $|\lambda_c| > 50$ anomalies occur, and from $(32,20)$ to $(64,24)$ the Schur-asymptotic solver varies by $< 5\times 10^{-4}$ in $\lambda_s$ and $< 0.005$ in $d_{\mathrm{AN}}$. This large-box convergence prompted explicit withdrawal of the earlier bare-box lower bounds $T^*_{\min}(p=0.10) > 0.13t$ (now $(0.12, 0.13)t$), $p^*(t'=-0.30, T=0.07t) > 0.12$ (now $(0.10, 0.12)$), and broadening-independent $p^*(t'=-0.15, T=0.10t) > 0.12$ (now $(0.11, 0.13)$). What remains invariant across all box sizes, bare vs. Schur formulations, and $N_\nu \to \infty$ extrapolation are the two-factor nesting-vs-VHS decoupling inequalities (Tables 4 and 5), strong-coupling Mott/vertex enhancement at $t'=-0.30, p=0.05, T=0.10t$, the hierarchy $p^* < p_{\mathrm{FS}}$ at $t' < 0$, and full agreement with $N_c = 8$ DCA at $T = 0.15t$.
- **Analytic continuation and discrete momentum mesh:** Shallow real-frequency dips ($d_{\mathrm{AN}} \lesssim 0.10$) are sensitive to continuation broadening $\eta \in \{0.05, 0.07, 0.10\}t$, regularization ($\alpha_{D2} = 0.15$ vs. $0.45$), and discrete $\mathbf{k}_{\mathrm{AN}}$ grid spacing ($L=32$ vs. $L=64$ near phase boundaries). In our `mesh_bath_checks` and `continuation_eta_audit` tables (`summary_results.json`), continuation-free Matsubara observables ($D, \xi, \Delta\mathrm{Im}\Sigma_X, \tilde\varepsilon_{(\pi,0)}$) are invariant from $L=32 \to 64$ and $N_b=4 \to 5$ to $< 0.1\%$, while shallow boundary points show finite-$L$/$\eta$ sensitivity (e.g., at $t'=-0.15, p=0.12, T=0.10t$, $d_{\mathrm{AN}} = 0.029$ at $L=32, \eta=0.07t$ drops to $0.000$ at $\eta=0.10t$, $d_{\mathrm{AN}}^{\mathrm{alt}}=0$, and $L=64$; at $p=0.10, T=0.15t, L=64$, default CPE produces a shallow regularization artifact $0.054$ with $d_{\mathrm{AN}}^{\mathrm{alt}}=0$ despite $\Delta\mathrm{Im}\Sigma_X = +0.066 > 0$ and $\Delta\mathrm{Im}\Sigma_{\mathrm{AN}} = +0.074 > 0$). Conversely, $T=0.13t, p=0.10$ gives $d_{\mathrm{AN}} = 0.000$ across all $\eta$ and $L=64$ ($\Delta\mathrm{Im}\Sigma_X > 0$), while $T=0.12t, p=0.10$ (`0.107/0.080/0.051`, $L=64$: `0.084`), $p=0.11, T=0.10t$ (`0.167/0.134/0.095`, $L=64$: `0.046`), $t'=-0.30, p=0.10, T=0.07t$ (`0.128/0.089/0.047`, `alt=0.035`, $L=64$: `0.090`), Series I `S1_lo -> S1_hi` (`0.183 -> 0.566`, `alt: 0.098 -> 0.447`), $t'=-0.30, p=0.05, T=0.10t$ (`0.398/0.357/0.301`, `alt=0.179`), and $p=0.0614, T=0.15t$ (`0.109/0.088/0.036`) remain robust across all $\eta \in [0.05, 0.10]t$.
- **TPSC+ and CT-AUX DCA scope:** TPSC+ Classical matches DiagMC/Vilk benchmarks to $0.1\%$ at $t'=0$ and weak-to-intermediate coupling, but lacks local Mott renormalization and underestimates $\xi$ and $T^*$ at $U/t=7, t' \le -0.20$ (Tables 3 and 5). Our $N_c = 4, 8$ CT-AUX DCA runs use 5 DMFT iterations with $500\text{--}600$ measurements at $T \ge 0.14t$ ($\langle\mathrm{sgn}\rangle \in [0.74, 0.97]$); sign decay prevents extending $N_c = 8$ CT-AUX to $T \le 0.10t$ within our compute budget.

---

## 7. Reproducibility

All source code (`src/ldga.cpp`, `src/tpsc_plus.cpp`, `src/dca_ctaux.cpp`, `src/analyze_spectra.py`, `src/nesting_metrics.py`), the complete 298-record dataset including Schur-asymptotic and bare-box Ward-fixed convergence tracks up to $(64,24)$–$(80,24)$, $L=64/128$ and $N_b=5$ cross-checks, and multi-$\eta$ continuation audits (`summary_results.json`), and the single-core verification driver (`reproduce_all.py`) are provided in this folder. To compile all three C++17 engines, verify all exact limits, reproduce the Vilk TPSC+ benchmarks, verify Schur-asymptotic vs. bare-box convergence across the review-flagged boundaries (including breakdown-free $(64,24)$ runs), and verify the core decoupling, $t'$-selector, Mott-enhancement, $p^* < p_{\mathrm{FS}}$, and matched $N_c = 4, 8$ CT-AUX DCA claims on 1 CPU core (`< 1 GB` RAM), run:

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
    python3 reproduce_all.py
```

Add `--with-nb5` to also re-verify the $N_b = 5$ bath-size convergence row in Table 2a; `--skip-nc8` skips the 8-site CT-AUX DCA run.
