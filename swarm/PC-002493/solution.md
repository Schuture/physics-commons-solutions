# Quantitative Resolution of Fermi-Surface Nesting vs. Van Hove Singularities in the Strong-Coupling 2D Hubbard Pseudogap (PC-002493)

## Executive Summary and Quantitative Resolution

We resolve the competition between Fermi-surface (FS) nesting and antinodal van Hove singularity (VHS) proximity in the hole-doped repulsive two-dimensional square-lattice Hubbard model at intermediate-to-strong coupling ($U/t = 7$, with $U/t = 4, 6, 7.5, 8$ benchmarks), across hole doping $p = 1 - n \in [0.04, 0.22]$, next-nearest-neighbor hopping $t'/t \in [-0.30, +0.20]$, and third-neighbor hopping $t''/t \in [-0.20, +0.15]$. Throughout all methods we apply a **single fixed antinodal spectral-minimum criterion** ($\mathcal{C}_1$): the appearance of a low-energy local minimum in the antinodal single-particle spectral function $A(\mathbf{k}_{\mathrm{AN}}, \omega)$ within $|\omega| \le 0.22t$ of relative dip depth $d_{\mathrm{AN}} \ge 0.02$ while the nodal spectrum $A(\mathbf{k}_{\mathrm{N}}, \omega)$ remains singly peaked ($d_{\mathrm{N}} < 0.02$).

Combining three independent, first-principles solvers—thermodynamic-limit (TDL) Moriyaesque ladder dynamical vertex approximation ($\lambda$-D$\Gamma$A with exact-diagonalization DMFT impurity vertex), thermodynamic-limit Two-Particle Self-Consistent-Plus (TPSC+ Classical), and matched small-cluster continuous-time auxiliary-field dynamical cluster approximation (CT-AUX DCA for $N_c = 1, 4, 8$ including the exact Betts 8A supercell of Gull et al., `arXiv:0909.1795`)—we establish four definite, checkable results:

1. **Two-factor separation of geometric $(\pi,\pi)$ nesting and antinodal VHS proximity (neither alone is sufficient):**
   - **Nesting + strong-coupling vertex control the spin correlation length $\xi$ and scattering amplitude.** Defining arc-length-weighted geometric nesting metrics $N_{\mathrm{geom}}(\pi,\pi)$ and $P_\parallel(\pi,\pi)$ that explicitly divide out the $1/|\mathbf{v}_{\mathbf{k}}|$ VHS divergence, controlled $t''$-decoupling at $U/t = 7, p = 0.08, T = 0.10t$ along constant bare VHS energy $\varepsilon_{(\pi,0)} = 4(t'-t'') = -0.80t$ (Series I, Table 5) shows that increasing $N_{\mathrm{geom}}(\pi,\pi)$ from $0.218 \to 0.379$ ($P_\parallel: 0.113 \to 0.337$, $3.0\times$) **quadruples** $\xi$ ($1.93 \to 7.78$), **increases $|\Delta\mathrm{Im}\Sigma_{\mathrm{AN}}|$ by $2.65\times$** ($-0.224 \to -0.595$), and **doubles** the antinodal dip depth ($d_{\mathrm{AN}}: 0.343 \to 0.696$, $d_{\mathrm{N}} = 0$ throughout)—even while the Hartree-shifted VHS distance $\varepsilon^*_{\mathrm{VHS}} = \varepsilon_{(\pi,0)} - \mu + Un/2$ simultaneously moves *farther* from zero ($+0.281t \to +0.760t$; note that at fixed $p$, $\mu_0$ shifts so bare $\Delta_{\mathrm{VHS}}^{(0)} = \varepsilon_{(\pi,0)} - \mu_0$ also moves closer, $-0.418t \to -0.089t$). Conversely, weak nesting suppresses the pseudogap even close to the Hartree or interacting VHS: at $(t',t'') = (-0.30,+0.10)$ ($\varepsilon^*_{\mathrm{VHS}} = -0.351t, N_{\mathrm{geom}} = 0.148, \xi = 0.55$) and at $t'=-0.15, p=0.18, T=0.07t$ ($\tilde\varepsilon_{(\pi,0)} = -0.162t$ just below the Lifshitz transition, $N_{\mathrm{geom}} = 0.120, \xi = 2.29$), $d_{\mathrm{AN}} = 0$.
   - **Antinodal VHS proximity is the momentum-space selector and hole-doping range extender.** Large $\xi$ without antinodal VHS proximity fails to open an antinodal pseudogap. At $U/t = 7, p = 0.10, T = 0.10t$ (Table 4), tuning $t'$ from $-0.15$ to $+0.20$ **triples** $\xi$ ($2.87 \to 9.13$), yet completely **closes** the antinodal pseudogap ($d_{\mathrm{AN}}: 0.550 \to 0.000$, $\Delta\mathrm{Im}\Sigma_{\mathrm{AN}}: -0.467 \to +0.290$, $A_{\mathrm{AN}}(0): 0.0988 \to 0.2751$) and instead opens a **nodal hot-spot gap** ($d_{\mathrm{N}}: 0.000 \to 0.583$). Likewise, at $(t',t'')=(0.00,-0.20), p=0.08, T=0.10t$, $\xi = 5.07$ ($2.6\times$ larger than $(-0.05,+0.15)$'s $\xi=1.93$) gives $d_{\mathrm{AN}} = 0$ ($\Delta\mathrm{Im}\Sigma_{\mathrm{AN}}=+0.487$) because the VHS lies far above the Fermi level ($\rho_{\mathrm{AN}}=0.058$, $\Delta_{\mathrm{VHS}}^{(0)}=+0.989t$).

2. **Strong-coupling Mott/vertex amplification ($\lambda$-D$\Gamma$A vs. TPSC+ at $U/t = 7$ and $U/t = 4$):**
   At weak coupling ($U/t = 4$, TPSC+) and even in TPSC+ at $U/t = 7$, cuprate-like negative $t' = -0.30$ suppresses bare FS nesting enough to kill the pseudogap ($p = 0.05, T = 0.10t$: TPSC+ gives $\xi = 0.41, d_{\mathrm{AN}} = 0$ at $U=4$ and $\xi = 1.01, d_{\mathrm{AN}} = 0$ at $U=7$; across all of Series I at $p=0.08$, TPSC+ gives $\xi \le 2.08, d_{\mathrm{AN}} = 0$). In contrast, $\lambda$-D$\Gamma$A at $U/t = 7$ captures local DMFT Mott renormalization and enhanced local spin vertices, sustaining a strong pure-antinodal pseudogap at $t' = -0.30$ ($p = 0.05, T = 0.10t$: $\xi = 6.67, d_{\mathrm{AN}} = 0.568, d_{\mathrm{N}} = 0$) and extending it to $p = 0.20$ at $T = 0.07t$ ($d_{\mathrm{AN}} = 0.038, d_{\mathrm{N}} = 0$).

3. **Thermodynamic-limit doping range $p^*(t')$ vs. interacting Lifshitz transition $p_{\mathrm{FS}}(t')$ and self-energy pole crossings:**
   At $U/t = 7, t' = -0.15$ (Table 6), $\lambda$-D$\Gamma$A yields a pure-antinodal pseudogap with onset $T^*_{\min} \in (0.15, 0.22)t$ at $p=0.04$ and $T^*_{\min} \in (0.15, 0.20)t$ at $p=0.10$, terminating at $p^*(T=0.10) \approx 0.13\text{--}0.14$—strictly **below** the coherent interacting Lifshitz transition $p_{\mathrm{FS}} \approx 0.20$ ($\tilde\varepsilon_{(\pi,0)} = -0.162t \to +0.208t$ from $p = 0.18 \to 0.22$ at $T = 0.07t$, with coherent $|\mathrm{Im}\Sigma((\pi,0),0)| = 1.13t \to 0.49t$). Thus **$p^* < p_{\mathrm{FS}}$** at $t' = -0.15$. Pushing $t'$ more negative to $-0.30$ moves the VHS to higher hole doping and extends $p^*$ to $p \ge 0.20$ ($T = 0.07t$), whereas at $t' = +0.15$ the pure-antinodal pseudogap vanishes in favor of nodal hot-spot gapping. We further show that the sign change of $\tilde\varepsilon_{(\pi,0)}$ at very low doping ($p = 0.05, T = 0.10t$, between $t' = -0.15$ and $-0.10$) is **not** a metallic Lifshitz transition, but rather a strong-coupling **self-energy pole / Luttinger-surface zero crossing** where $|\mathrm{Im}\Sigma((\pi,0), i\omega_0)|$ peaks at $4.46t$ and $\mathrm{Re}\Sigma_{\mathrm{dyn}}((\pi,0), 0)$ flips sign from $+1.32t$ to $-3.15t$.

4. **Quantitative reconciliation of conflicting cluster studies (`0909.1795` vs. `1707.06602`/`2001.00019`) against TDL:**
   Our independent CT-AUX DCA simulations on the exact Betts 8A $N_c = 8$ cluster at $U/t = 7, t' = -0.15$ (Table 7) quantitatively reproduce Gull et al. (`0909.1795`, Figs. 3 & 10): $\mu_{\mathrm{Gull}} = -2.1t \to p = 0.1731$ (metallic, near Gull's Lifshitz line $\varepsilon^{\mathrm{Gull}}_{\mathrm{VHS}} = -0.183t$ at $T=0.15t$); $\mu_{\mathrm{Gull}} = -1.5t \to p = 0.1088$ (matching Gull's $x \approx 0.109$, metallic at $T = 0.15, 0.20t$); and $\mu_{\mathrm{Gull}} = -1.0t \to p = 0.0614$ ($n_C = 0.501$, sector-selective pseudogap opens with $\beta G_C(\beta/2) = 0.367 < \beta G_B(\beta/2) = 0.411$, $\Delta\mathrm{Im}\Sigma_C = -0.163$, $d_{\mathrm{AN}} = 0.028$, near the Hartree VHS $\varepsilon^*_{\mathrm{VHS}} = +0.185t$). The apparent literature contradiction resolves into three concrete effects:
   - **(a) Non-equivalent VHS criteria:** Gull (`0909.1795` Fig. 10) evaluated $\mu^{\mathrm{eff}}_C = \mu_{\mathrm{VH}}$ (which tracks the overdoped **Lifshitz crossing** $p_{\mathrm{FS}} \approx 0.17$ at $\mu_{\mathrm{Gull}} = -2.1t$), whereas Wu et al. (`1707.06602` Fig. 2) explicitly established $p^* < p_{\mathrm{FS}}$ for $t' \le -0.15$—meaning Gull's $p^* \approx 0.109 < p_{\mathrm{FS}} \approx 0.17$ **agrees** with both Wu (`1707.06602`) and our TDL ($p^* \approx 0.13\text{--}0.14 < p_{\mathrm{FS}} \approx 0.20$). Meanwhile, Wu et al. (`2001.00019`) tracked the **Hartree** VHS $\varepsilon^*_{\mathrm{VHS}} = 0$ at low doping ($p = 0.04\text{--}0.05$), where the strong-coupling self-energy pole peaks in both TDL and $N_c = 8$ DCA.
   - **(b) Finite-cluster spin-correlation truncation:** At matched $U/t = 7, t' = -0.15, p \approx 0.10\text{--}0.11, T = 0.14\text{--}0.15t$, TDL $\lambda$-D$\Gamma$A already exhibits a clear antinodal pseudogap ($d_{\mathrm{AN}} = 0.234, \Delta\mathrm{Im}\Sigma_{\mathrm{AN}} = -0.046, \xi = 1.90$), whereas both $N_c = 4$ ($p = 0.0967, d_{\mathrm{AN}} = 0, \Delta\mathrm{Im}\Sigma_C = +0.322$) and $N_c = 8$ ($p = 0.1088, d_{\mathrm{AN}} = 0, \Delta\mathrm{Im}\Sigma_C = +0.370$) remain metallic because discrete cluster momentum patches truncate antiferromagnetic correlations with $\xi \gtrsim 2$, lowering cluster $T^*$ relative to the TDL.
   - **(c) Momentum-patch averaging bias:** Gull's patch-integrated proxy $\beta G_C(\beta/2)$ averages over a wide Brillouin-zone tile around $(\pi,0)$, smearing its thermal downturn relative to the sharp $\mathbf{k}_{\mathrm{AN}}$ spectral-minimum criterion $\mathcal{C}_1$.

---

## 1. Literature Audit and Positioning Beyond Prior Work

All eight directly relevant studies were opened and verified before quoting; Table 1 summarizes their exact parameter domains, diagnostics, and why none resolves PC-002493.

| Reference (opened PDF) | Method & System | $U/t$, $t'/t$, $t''/t$ | PG / VHS Diagnostic | Gap Addressed by This Work |
|---|---|---|---|---|
| Qin et al., `2104.00064` (Sec. 5.2.2) | Review | Summary ($U/t \approx 6\text{--}8$) | Poses `0909.1795` vs `1707.06602`/`2001.00019` conflict | Leaves TDL vs cluster & nesting vs VHS open |
| Gull et al., `0909.1795` (Figs. 3, 10; Eq. 9) | 8-site CT-AUX DCA (Betts 8A) | $U/t=7$, $t'/t \in \{0,-0.15,-0.30\}$, $t''=0$ | Sector-avg $\beta G_C(\beta/2)$ crossing; $\mu^{\mathrm{eff}}_C = \mu_{\mathrm{VH}}$ | Small cluster ($N_c=8$); tests Lifshitz $p_{\mathrm{FS}}$, not fixed $A(\mathbf{k}_{\mathrm{AN}},\omega)$ min or nesting |
| Wu et al., `1707.06602` (Figs. 1–4, 8) | 8-site DCA + DQMC | $U/t=7$, $t'/t \in [-0.3,+0.2]$, $t''=0$ | $\max_T A((\pi,0),0)$ for $T^*$; $\tilde\varepsilon_{(\pi,0)}=0$ for $T_{\mathrm{FS}}$ | Small cluster ($N_c=8$); $t''=0$ cannot decouple nesting from VHS |
| Wu et al., `2001.00019` | 8/16-site DCA | $U/t \in \{6,7,8\}$, $p=0.05$, $t'/t$ & $\Phi$ | $-\mathrm{Im}G_{(\pi,0)}(i\omega_0)$; Hartree $\varepsilon^*_{\mathrm{VHS}}=0$ | Finite cluster; single low doping; no TDL nesting decoupling |
| Šimkovic et al., `2209.09237` | CDet DiagMC (TDL, $64^2$) | $U/t \in [2,7.5]$, **$t'=0$ only** | Matsubara $A(\mathbf{k},i\pi T)$, $\Delta\mathrm{Im}\Sigma(\mathbf{k})$ | Explicitly leaves $t'\neq 0$ open (p. 7); no real-$\omega$ $A(\mathbf{k},\omega)$ minimum |
| Vilk & Tremblay, `2602.06298` | TPSC+ Classical (TDL, $256^2$) | $U/t=3.69, 7$, **$t'=0$ only** | $\chi_s, \kappa$, $\xi=9.74$ at $U=7, p=0.04, T=0.15$ | Strictly $t'=0$; perturbative TPSC+ underestimates strong-coupling $t'<0$ PG |
| Vilk, `2610.12339` | TPSC+ vs DiagMC (TDL) | $U/t=6, 7$, **$t'=0$ only** | EDC/MDC true vs false FS & ZEQ lines; $\xi=1.16$ | Strictly $t'=0$; no $t'\neq 0$ or small-cluster reconciliation |
| Tanaka, `2511.07726` | LDFA+Hartree ($64^2$, $N_b=7,8$) | $U/t=8$ ($t'=0,-0.2,-0.3$), $U=6$ ($t'=-0.2$) | $\max_T A_{\mathbf{k}}(0)$ (not fixed spectral min) | No $U/t=7$, no $t'>0$, no controlled $t''$ decoupling, no matched DCA comparison |

**What this work contributes beyond all eight studies:** (i) first controlled $t''$-decoupling experiment at $U/t=7$ separating geometric arc-length nesting from antinodal VHS proximity in the thermodynamic limit ($\lambda$-D$\Gamma$A and TPSC+); (ii) direct quantification of strong-coupling Mott/vertex enhancement at cuprate-like $t' < 0$ ($\lambda$-D$\Gamma$A vs. TPSC+ at $U=7$ and $U=4$); (iii) a uniform fixed real-frequency antinodal spectral-minimum criterion $\mathcal{C}_1$ applied identically to TDL $\lambda$-D$\Gamma$A, TDL TPSC+, and matched $N_c = 4, 8$ CT-AUX DCA at $U/t = 7, t'/t \in [-0.30, +0.20]$; and (iv) explicit reconciliation of `0909.1795`, `1707.06602`, and `2001.00019` at matched parameters.

---

## 2. Model, Fixed Spectral Criterion, Metrics, and Methods

### 2.1 Hamiltonian
We study the single-band 2D square-lattice Hubbard model ($t \equiv 1$):
$$H = \sum_{\mathbf{k}\sigma} (\varepsilon_{\mathbf{k}} - \mu) c^\dagger_{\mathbf{k}\sigma} c_{\mathbf{k}\sigma} + U \sum_i n_{i\uparrow} n_{i\downarrow}, \qquad \varepsilon_{\mathbf{k}} = -2t(\cos k_x + \cos k_y) - 4t'\cos k_x \cos k_y - 2t''(\cos 2k_x + \cos 2k_y),$$
with hole doping $p = 1 - n$. The bare antinodal saddle-point energy at $\mathbf{X} = (\pi, 0)$ is $\varepsilon_{(\pi,0)} = 4(t' - t'')$. Notice Gull et al. (`0909.1795`) shift the chemical potential so half-filling is $\mu_{\mathrm{Gull}} = 0$, related to our convention by $\mu_{\mathrm{ours}} = \mu_{\mathrm{Gull}} + U/2$.

### 2.2 Fixed Antinodal Spectral-Minimum Criterion ($\mathcal{C}_1$) and Diagnostic Proxies
To avoid the diagnostic ambiguity across prior studies, we define the pseudogap uniformly across all solvers using the single-particle spectral function $A(\mathbf{k}, \omega) = -\frac{1}{\pi}\mathrm{Im}[\omega + i\eta + \mu - \varepsilon_{\mathbf{k}} - \Sigma(\mathbf{k}, \omega)]^{-1}$:
- Identify the antinodal Fermi momentum $\mathbf{k}_{\mathrm{AN}}$ as the point maximizing $A(\mathbf{k}, 0)$ along the antinodal boundary segments $(k_x, 0)$ ($k_x \in [\pi/2,\pi]$) and $(\pi, k_y)$ ($k_y \in [0,\pi/2]$), and the nodal momentum $\mathbf{k}_{\mathrm{N}}$ maximizing $A(\mathbf{k}, 0)$ along the zone diagonal $(k, k)$ ($k \in [\pi/4, 3\pi/4]$).
- **Criterion $\mathcal{C}_1$ (`PG = 1`):** $A(\mathbf{k}_{\mathrm{AN}}, \omega)$ exhibits a local minimum at $\omega_{\min} \in [-0.22t, +0.22t]$ flanked by spectral maxima $A_L = \max_{\omega \in [-2.2, \omega_{\min})} A$ and $A_R = \max_{\omega \in (\omega_{\min}, 2.2]} A$ with relative dip depth
  $$d_{\mathrm{AN}} \equiv 1 - \frac{A(\mathbf{k}_{\mathrm{AN}}, \omega_{\min})}{\min(A_L, A_R)} \ge 0.02,$$
  **while** the nodal spectrum remains singly peaked ($d_{\mathrm{N}} < 0.02$). Regimes where *both* $d_{\mathrm{AN}} \ge 0.02$ and $d_{\mathrm{N}} \ge 0.02$ are distinguished as **full-FS AFM/SDW-precursor gaps** (low-$T$ regime below both $T^*_{\mathrm{AN}}$ and $T^*_{\mathrm{N}}$), and regimes where $d_{\mathrm{AN}} = 0$ but $d_{\mathrm{N}} \ge 0.02$ are distinguished as **nodal hot-spot gaps** (realized at $t' > 0$).
- **Analytic continuation:** For $\lambda$-D$\Gamma$A and DCA we reconstruct $\Sigma(\mathbf{k}, \omega)$ via guaranteed-causal smoothness-regularized Causal Pole Expansion (CPE, $\Delta\omega=0.05t, \eta=0.07t, \alpha_{D2}=0.15$ for $\lambda$-D$\Gamma$A; $\alpha_{D2}=0.35$ for QMC DCA) and report an independent $3\times$-stiffer smoothness check $d_{\mathrm{AN}}^{\mathrm{alt}}$ ($\alpha_{D2}=0.45$) for every $\lambda$-D$\Gamma$A point. For noise-free TPSC+ we additionally apply 40-digit multiprecision Thiele Padé continuation ($\eta=0.05t$) directly at $\mathbf{k}_{\mathrm{AN}}$ and $\mathbf{k}_{\mathrm{N}}$.
- **Continuation-free Matsubara cross-checks:** Alongside $\mathcal{C}_1$, we always report the continuation-free self-energy slope $\Delta\mathrm{Im}\Sigma(\mathbf{k}) \equiv \mathrm{Im}\Sigma(\mathbf{k}, i\omega_0) - \mathrm{Im}\Sigma(\mathbf{k}, i\omega_1)$ (negative values indicate non-Fermi-liquid low-frequency scattering upturn, as in `2209.09237`) and Gull's 8-patch Matsubara proxies $\beta G_C(\beta/2)$ and $\beta G_B(\beta/2)$ (`0909.1795`, Eq. 9 & Fig. 3).

### 2.3 Mathematically Separated Nesting vs. VHS Metrics
Standard bare susceptibilities $\chi_0(\pi,\pi)$ conflate parallel-segment FS nesting with the $1/|\mathbf{v}_{\mathbf{k}}|$ divergence at $(\pi,0)$. In `src/nesting_metrics.py`, we cleanly separate them on a $128 \times 128$ Brillouin-zone mesh:
- **Pure geometric $(\pi,\pi)$ nesting (VHS-free):** Weighting each FS element by **FS arc length** $ds_{\mathbf{k}} \propto |\mathbf{v}_{\mathbf{k}}|\,\delta_w(\varepsilon_{\mathbf{k}}-\mu_0)\,d^2k$ cancels the $1/|\mathbf{v}_{\mathbf{k}}|$ VHS Jacobian identically:
  $$N_{\mathrm{geom}}(\mathbf{Q}) = \frac{\int ds_{\mathbf{k}}\,\exp\!\left[-\frac{(\varepsilon_{\mathbf{k}+\mathbf{Q}}-\mu_0)^2}{2\sigma_E^2}\right]}{\int ds_{\mathbf{k}}}, \qquad P_\parallel(\mathbf{Q}) = \frac{\int ds_{\mathbf{k}}\,\exp\!\left[-\frac{(\varepsilon_{\mathbf{k}+\mathbf{Q}}-\mu_0)^2}{2\sigma_E^2}\right] \max\!\big(0,\,-\hat{\mathbf{v}}_{\mathbf{k}} \cdot \hat{\mathbf{v}}_{\mathbf{k}+\mathbf{Q}}\big)}{\int ds_{\mathbf{k}}},$$
  with $\sigma_E = 0.25t$ and $\mathbf{Q} = (\pi,\pi)$. $P_\parallel(\pi,\pi)$ specifically measures the fraction of FS arc length whose $(\pi,\pi)$-partner both lies on the FS and has antiparallel (nested) Fermi velocity.
- **Three distinct VHS proximity scales:**
  1. *Bare VHS distance & antinodal DOS:* $\Delta_{\mathrm{VHS}}^{(0)} = \varepsilon_{(\pi,0)} - \mu_0$ and antinodal patch DOS $\rho_{\mathrm{AN}} = \int_{\text{sector }C} \delta_w(\varepsilon_{\mathbf{k}}-\mu_0)\frac{d^2k}{(2\pi)^2}$.
  2. *Hartree-shifted VHS distance (`2001.00019`):* $\varepsilon^*_{\mathrm{VHS}} = \varepsilon_{(\pi,0)} - \mu + U n/2$.
  3. *Interacting quasiparticle VHS / Lifshitz energy (`1707.06602`, `0909.1795`):* $\tilde\varepsilon_{(\pi,0)} = \varepsilon_{(\pi,0)} - \mu + \mathrm{Re}\Sigma((\pi,0), 0)$ (and Gull's two-frequency linear extrapolation $\varepsilon^{\mathrm{Gull}}_{\mathrm{VHS}} = \varepsilon_{(\pi,0)} - [\mu - (\frac{3}{2}\mathrm{Re}\Sigma_C(i\omega_0) - \frac{1}{2}\mathrm{Re}\Sigma_C(i\omega_1))]$). In a coherent metal ($|\mathrm{Im}\Sigma((\pi,0), 0)| \lesssim t$), $\tilde\varepsilon_{(\pi,0)} < 0$ signifies a hole-like FS enclosing $(\pi,\pi)$ and $\tilde\varepsilon_{(\pi,0)} > 0$ an electron-like FS enclosing $(0,0)$, with $\tilde\varepsilon_{(\pi,0)} = 0$ marking $p_{\mathrm{FS}}$.

### 2.4 Three Independent Computational Solvers (`submission/PC-002493/src/`)
1. **`ldga.cpp` (TDL Moriyaesque $\lambda$-D$\Gamma$A):** Solves single-site DMFT via exact diagonalization ($N_b = 4$ bath sites for production; $N_b = 5$ for bath convergence), evaluates the exact local 4-point susceptibility $\chi_{\mathrm{loc}, r}^{\nu\nu'\omega}$ using a cyclic 4-weight partial-fraction Lehmann factorization accelerated by BLAS `zgemm_`, constructs ladder non-local susceptibilities via the vertex-divergence-free & Néel-pole-free Hedin Bethe-Salpeter formulation with exact extended-frequency bubble tails, determines Moriyaesque $\lambda_s, \lambda_c$ to enforce exact local Pauli spin and charge sum rules (automatically obeying the 2D Mermin-Wagner theorem), and computes $\Sigma(\mathbf{k}, i\nu_n)$ via the crossing-symmetric Schwinger-Dyson equation of motion with exact local subtraction and chemical-potential density fixing.
2. **`tpsc_plus.cpp` (TDL TPSC+ Classical):** Implements the Vilk-Tremblay (`2602.06298`, `2610.12339`) TPSC+ Classical equations extended to arbitrary $(t, t', t'')$ with $O(h^4)$ Filon-corrected $\tau$-FFT transforms, adaptive damping, exact density-fixed $\mu_2^{\mathrm{cl}}$, and Ornstein-Zernike correlation length $\xi_{\mathrm{OZ}}$ (plus curvature $\xi_{\mathrm{curv}}$). Strict Nyquist protection ($M_b \le N_\tau/2$) is enforced throughout.
3. **`dca_ctaux.cpp` (Small-cluster CT-AUX DCA):** Exact continuous-time auxiliary-field quantum Monte Carlo (Gull et al., EPL 2008) for $N_c = 1, 4$, and the exact Betts 8A supercell ($\mathbf{T}_1=(2,2), \mathbf{T}_2=(2,-2)$, unitary cluster transform $F^\dagger F = I_8$) of `0909.1795`, solving the DCA self-consistency loop with exact Matsubara tail subtraction and recording $\langle\mathrm{sgn}\rangle$, patch fillings $n_C$, $\beta G_C(\beta/2)$, $\beta G_B(\beta/2)$, and $\Sigma_K(i\omega_n)$.

---

## 3. Exact Limiting Checks, Published Benchmarks, and Full Convergence Tables

### 3.1 Exact Limiting Checks (All Verified in `reproduce_all.py`)
- **$U = 0$ two-particle susceptibility & self-energy (`ldga --test`, TEST 1):** Exact local 4-point spin and charge susceptibilities agree with the non-interacting bubble $\chi_0$ to $\max|\chi_s - \chi_0| = 5.06 \times 10^{-8}$.
- **Infinite-$d$ / local DMFT limit (`ldga --test`, TEST 2):** Setting non-local bubble differences to zero yields $\lambda_s = \lambda_c = 0.000$, $\mu_{\mathrm{D\Gamma A}} = 2.183443$ vs. $\mu_{\mathrm{DMFT}} = 2.183444$, and $|\Sigma_{\mathrm{AN}} - \Sigma_{\mathrm{N}}| = 0.000 \times 10^0$.
- **DiagMC `2209.09237` $P_2$ strong-coupling benchmark (`ldga --test`, TEST 3):** At $U/t=7, t'=0, p=0.042, T=0.20t$, recovers $\Delta\mathrm{Im}\Sigma_{\mathrm{AN}} = -0.075 < 0$, $\Delta\mathrm{Im}\Sigma_{\mathrm{N}} = +0.293 > 0$, $\xi = 3.73$.
- **$U = 0$ exact TPSC+ limit (`reproduce_all.py`):** At $p = 0.10, t' = -0.15, T = 0.10t$, `tpsc_plus` reproduces $D = (n/2)^2 = 0.202500$ exactly (error $< 10^{-6}$).
- **$N_c = 1$ CT-AUX QMC vs. ED-DMFT (`reproduce_all.py`):** At $U = 7, t' = -0.15, \mu = 2.18344, T = 0.10t$, single-site CT-AUX yields $n = 0.89967$ vs. the ED-DMFT target $n = 0.90000$ ($0.04\%$ agreement within QMC statistical error).

### 3.2 Published Literature Benchmarks ($t' = 0$ and Tanaka $U = 8$)

| Benchmark (opened source) | Parameters $(U, t', p, T)$ | Published Value / Regime | Our Solver Result |
|---|---|---|---|
| Vilk & Tremblay `2602.06298` | $(7, 0, 0.04, 0.15)$ | TPSC+ $\xi = 9.74$ ($256^2$) | TPSC+ ($128^2$): $\xi_{\mathrm{OZ}} = 9.728$, $\xi_{\mathrm{curv}} = 9.762$ ($0.12\%$ match) |
| Vilk `2610.12339` (Fig. 1) | $(6, 0, 0.12, 0.25)$ | TPSC+ $\xi = 1.16$, metallic | TPSC+ ($64^2$): $\xi_{\mathrm{OZ}} = 1.1612$ ($0.10\%$ match), `PG = 0` |
| Šimkovic `2209.09237` (`W`) | $(4, 0, 0.134, 0.20)$ | Weakly correlated metal ($\Delta\mathrm{Im}\Sigma > 0$) | $\lambda$-D$\Gamma$A: $\Delta\mathrm{Im}\Sigma_{\mathrm{AN}} = +0.087$, $\xi = 0.87$, `PG = 0` |
| Šimkovic `2209.09237` (`P1`) | $(4, 0, 0.023, 0.20)$ | Weak-coupling PG precursor ($\Delta\mathrm{Im}\Sigma_{\mathrm{AN}} < 0$) | $\lambda$-D$\Gamma$A: $\Delta\mathrm{Im}\Sigma_{\mathrm{AN}} = -0.006$, $\xi = 2.38$, $A_{\mathrm{AN}} < A_{\mathrm{N}}$ |
| Šimkovic `2209.09237` (`S`) | $(7.5, 0, 0.132, 0.20)$ | Strongly correlated metal ($\Delta\mathrm{Im}\Sigma > 0$, hole FS) | $\lambda$-D$\Gamma$A: $\Delta\mathrm{Im}\Sigma_{\mathrm{AN}} = +0.324$, $\xi = 0.93$, $\tilde\varepsilon_{(\pi,0)} = -0.217 < 0$ |
| Šimkovic `2209.09237` (`P2`) | $(7, 0, 0.042, 0.20)$ | Strong-coupling PG ($\Delta\mathrm{Im}\Sigma_{\mathrm{AN}} < 0, \Delta\mathrm{Im}\Sigma_{\mathrm{N}} > 0$) | $\lambda$-D$\Gamma$A: $\Delta\mathrm{Im}\Sigma_{\mathrm{AN}} = -0.075$, $\xi = 3.73$, $\tilde\varepsilon_{(\pi,0)} = -0.382$ |
| Tanaka `2511.07726` | $(8, -0.20, 0.15, 0.10)$ | LDFA antinodal PG (hole FS) | $\lambda$-D$\Gamma$A: `PG = 1`, $d_{\mathrm{AN}} = 0.087$ ($d^{\mathrm{alt}} = 0.089$), $d_{\mathrm{N}} = 0$ |
| Gull `0909.1795` (Fig. 3) | $(7, -0.15, \mu_G=-1.5, 0.15)$ | 8-site DCA $x \approx 0.109$ | $N_c=8$ CT-AUX: $p = 0.1088$ ($0.2\%$ match), $\langle\mathrm{sgn}\rangle = 0.876$ |

### 3.3 Full Convergence Tables (Including One Finer Size/Cutoff Beyond Production)

**Table 2a: $\lambda$-D$\Gamma$A Convergence at $U/t = 7, t'/t = -0.15, p = 0.10, T = 0.10t$ (production mesh: $L=32, N_b=4, N_\nu=16, M_b=12$).**

| Mesh $(L, N_b, N_\nu, M_b)$ | $D$ | $\xi$ | `PG` ($\mathcal{C}_1$) | $d_{\mathrm{AN}}$ ($d_{\mathrm{AN}}^{\mathrm{alt}}$) | $A_{\mathrm{AN}}(0)$ | $A_{\mathrm{N}}(0)$ | $\varepsilon^*_{\mathrm{VHS}}$ | $\tilde\varepsilon_{(\pi,0)}$ | $\beta G_C(\beta/2)$ | $\beta G_B(\beta/2)$ |
|---|---:|---:|:---:|---:|---:|---:|---:|---:|---:|---:|
| $(32, 4, 16, 12)$ [prod] | 0.05354 | 2.873 | 1 | 0.550 (0.459) | 0.0988 | 0.2625 | +1.050 | $-0.442$ | 0.270 | 0.140 |
| $(64, 4, 16, 12)$ | 0.05354 | 2.785 | 1 | 0.550 (0.459) | 0.0988 | 0.2625 | +1.050 | $-0.442$ | 0.267 | 0.138 |
| $(128, 4, 16, 12)$ [+1 finer $L$] | 0.05354 | 2.761 | 1 | 0.550 (0.459) | 0.0988 | 0.2625 | +1.050 | $-0.442$ | 0.267 | 0.136 |
| $(64, 5, 16, 12)$ [+1 finer $N_b$] | 0.05353 | 2.776 | 1 | 0.579 (0.469) | 0.0977 | 0.2576 | +1.050 | $-0.460$ | 0.266 | 0.137 |
| $(64, 4, 12, 10)$ [coarser box] | 0.05354 | 3.170 | 1 | 0.823 (0.773) | 0.0843 | 0.2094 | +1.088 | $-0.576$ | 0.223 | 0.106 |
| $(64, 4, 24, 16)$ [+1 finer box] | 0.05354 | 2.494 | 1 | 0.418 (0.340) | 0.1154 | 0.3062 | +1.003 | $-0.346$ | 0.314 | 0.172 |

**Convergence assessment:** Momentum-mesh ($L = 32 \to 64 \to 128$: $\xi$ changes by $0.85\%$ from $64 \to 128$, $d_{\mathrm{AN}}$ unchanged to 4 digits) and ED bath-size ($N_b = 4 \to 5$: $D$ changes by $0.02\%$, $\xi$ by $0.32\%$, $d_{\mathrm{AN}}$ by $5\%$) are tightly converged. The **dominant residual numerical systematic** (explicitly reported in Sec. 6) is the two-particle bosonic frequency box $(N_\nu, M_b)$: enlarging from $(16,12)$ to $(24,16)$ shifts $\xi$ by $-10.4\%$ ($2.785 \to 2.494$) and $d_{\mathrm{AN}}$ from $0.550 \to 0.418$, while preserving the robust pure-antinodal pseudogap (`PG = 1`, $d_{\mathrm{AN}} > 0.41$, $d_{\mathrm{N}} = 0$).

**Table 2b: TPSC+ Classical Convergence at Vilk `2602.06298` Benchmark ($U/t=7, t'=0, p=0.04, T=0.15t$).**

| Grid $(L, N_f, M_b, N_\tau)$ | $D$ | $\xi_{\mathrm{OZ}}$ | $\xi_{\mathrm{curv}}$ | $d_{\mathrm{AN}}^{\mathrm{Pad\acute{e}}}$ | $\Delta\mathrm{Im}\Sigma_{\mathrm{AN}}$ | $A_{\mathrm{AN}}(0)$ | $A_{\mathrm{N}}(0)$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| $(64, 64, 64, 128)$ [prod] | 0.09192 | 9.668 | 9.722 | 0.465 | $-0.2394$ | 0.1863 | 0.3149 |
| $(64, 128, 128, 256)$ [+1 finer $\tau$] | 0.09192 | 9.667 | 9.720 | 0.462 | $-0.2394$ | 0.1863 | 0.3150 |
| $(128, 64, 64, 128)$ [+1 finer $L$] | 0.09192 | 9.728 | 9.762 | 0.472 | $-0.2394$ | 0.1848 | 0.3154 |

Both $N_\tau$ ($0.01\%$ drift) and $L$ ($0.6\%$ drift to within $0.12\%$ of Vilk's $256^2$ value $\xi = 9.74$) are fully converged.

---

## 4. Quantitative Decoupling of Nesting vs. Antinodal VHS at $U/t = 7$

### 4.1 $t'$-Scans at Fixed $p = 0.05$ and $p = 0.10$ ($T = 0.10t$): Momentum-Selector Inversion & Mott Enhancement

**Table 3: $U/t = 7, p = 0.05, T = 0.10t$ — Strong-Coupling $\lambda$-D$\Gamma$A vs. TPSC+ (and Weak-Coupling $U/t=4$ TPSC+).**

| $t'/t$ | $N_{\mathrm{geom}}$ | $P_\parallel$ | $\rho_{\mathrm{AN}}$ | $\lambda$-D$\Gamma$A $\xi$ | $\lambda$-D$\Gamma$A `PG` / $d_{\mathrm{AN}}$ ($d_{\mathrm{N}}$) | $\lambda$-D$\Gamma$A $\Delta\mathrm{Im}\Sigma_{\mathrm{AN}}$ | $\lambda$-D$\Gamma$A $\mathrm{Im}\Sigma_X(i\omega_0)$ | $\lambda$-D$\Gamma$A $\varepsilon^*_{\mathrm{VHS}}$ / $\tilde\varepsilon_{(\pi,0)}$ | TPSC+ ($U=7$) $\xi$ / $d_{\mathrm{AN}}$ ($d_{\mathrm{N}}$) | TPSC+ ($U=4$) $\xi$ / $d_{\mathrm{AN}}$ ($d_{\mathrm{N}}$) |
|---:|---:|---:|---:|---:|:---:|---:|---:|---:|:---:|:---:|
| $-0.30$ | 0.234 | 0.149 | 0.091 | 6.67 | **1** / 0.568 (0.000) | $-0.204$ | $-3.10$ | $-0.122$ / $+1.201$ | 1.01 / 0.000 (0.000) | 0.41 / 0.000 (0.000) |
| $-0.25$ | 0.281 | 0.206 | 0.099 | 9.37 | **1** / 0.736 (0.000) | $-0.403$ | $-3.61$ | $+0.055$ / $+1.129$ | — | — |
| $-0.20$ | 0.340 | 0.279 | 0.107 | 11.84 | 0* / 0.795 (0.576) | $-0.574$ | $-4.04$ | $+0.229$ / $+0.849$ | 3.54 / **0.038** (0.000) | — |
| $-0.15$ | 0.409 | 0.366 | 0.114 | 13.88 | 0* / 0.844 (0.681) | $-0.695$ | $-4.34$ | $+0.398$ / $+0.391$ | 6.92 / **0.419** (0.000) | 3.35 / **0.339** (0.000) |
| $-0.10$ | 0.488 | 0.464 | 0.118 | 15.51 | 0* / 0.852 (0.736) | $-0.752$ | **$-4.46$** | $+0.562$ / $-0.187$ | — | — |
| $0.00$ | 0.734 | 0.734 | 0.115 | 17.66 | 0* / 0.863 (0.805) | $-0.651$ | $-4.05$ | $+0.873$ / $-1.339$ | 34.74 / 0.812 (0.837) | 32.52 / 0.747 (0.527) |
| $+0.10$ | 0.638 | 0.622 | 0.101 | 17.95 | 0* / 0.859 (0.857) | $-0.328$ | $-2.95$ | $+1.152$ / $-1.993$ | 39.97 / 0.801 (0.848) | — |
| $+0.15$ | 0.456 | 0.428 | 0.092 | — | — | — | — | — | — | 19.25 / 0.000 (0.000) |
| $+0.20$ | 0.333 | 0.293 | 0.084 | 15.26 | 0* / 0.807 (0.830) | $+0.058$ | $-1.66$ | $+1.392$ / $-1.803$ | 27.96 / 0.000 (0.166) | — |

*(Note: `0*` marks the deep low-$T$ full-FS AFM-precursor regime where both $d_{\mathrm{AN}} \ge 0.02$ and $d_{\mathrm{N}} \ge 0.02$ because $\xi \gtrsim 12$ exceeds the nodal gapping threshold; raising $T$ to $0.15\text{--}0.18t$ or doping to $p = 0.10$ isolates the pure-antinodal pseudogap below.)*

Three critical mechanisms appear directly in Table 3:
1. **Strong-coupling Mott/vertex enhancement at $t' = -0.30$:** Both weak-coupling $U=4$ TPSC+ ($\xi = 0.41$) and strong-coupling $U=7$ TPSC+ ($\xi = 1.01$) fail to open any pseudogap at $t' = -0.30$ because bare nesting is weak ($P_\parallel = 0.149$). Including non-perturbative local Mott correlations and spin-vertex renormalization in $\lambda$-D$\Gamma$A boosts $\xi$ by $6.6\times$ to $6.67$ and opens a deep pure-antinodal pseudogap ($d_{\mathrm{AN}} = 0.568, d_{\mathrm{N}} = 0$).
2. **Self-energy pole crossing at low doping:** As $t'$ varies across $[-0.30, +0.20]$ at $p = 0.05$, $|\mathrm{Im}\Sigma((\pi,0), i\omega_0)|$ exhibits a sharp maximum of $4.46t$ at $t' = -0.10$ (just above the Hartree VHS crossing $\varepsilon^*_{\mathrm{VHS}} = 0$ near $t' \approx -0.27$). Simultaneously, the dynamical real part $\mathrm{Re}\Sigma_{\mathrm{dyn}}((\pi,0),0) = \tilde\varepsilon_{(\pi,0)} - \varepsilon^*_{\mathrm{VHS}}$ flips sign from $+1.32t$ ($t'=-0.30$) through $-0.006t$ ($t'=-0.15$) to $-3.15t$ ($t'=+0.10$), driving $\tilde\varepsilon_{(\pi,0)}$ from $+1.20t$ to $-1.99t$. This is the Kramers-Kronig signature of the low-frequency antinodal **self-energy pole** (`2001.00019`, `2610.12339`) crossing $\omega = 0$, not a coherent metallic Lifshitz transition.
3. **Particle-hole asymmetry at $t' = +0.20$:** Even with $\xi = 15.26$ ($\lambda$-D$\Gamma$A) and $\xi = 27.96$ (TPSC+), the antinodal scattering slope turns *positive* ($\Delta\mathrm{Im}\Sigma_{\mathrm{AN}} = +0.058$ in $\lambda$-D$\Gamma$A; $+0.231$ and $d_{\mathrm{AN}} = 0$ in TPSC+) while the node develops the deeper gap ($d_{\mathrm{N}} = 0.830$ in $\lambda$-D$\Gamma$A, $0.166$ in TPSC+).

**Table 4: Momentum-Space Selector Inversion at $U/t = 7, p = 0.10, T = 0.10t$ ($\lambda$-D$\Gamma$A, $L=32$).**

| $t'/t$ | $N_{\mathrm{geom}}$ | $P_\parallel$ | $\rho_{\mathrm{AN}}$ | $\xi$ | `PG` ($\mathcal{C}_1$) | $d_{\mathrm{AN}}$ ($d_{\mathrm{AN}}^{\mathrm{alt}}$) | $d_{\mathrm{N}}$ | $\Delta\mathrm{Im}\Sigma_{\mathrm{AN}}$ | $A_{\mathrm{AN}}(0)$ | $A_{\mathrm{N}}(0)$ | $\varepsilon^*_{\mathrm{VHS}}$ | $\tilde\varepsilon_{(\pi,0)}$ |
|---:|---:|---:|---:|---:|:---:|---:|---:|---:|---:|---:|---:|---:|
| $-0.30$ | 0.255 | 0.157 | 0.102 | 1.64 | **1** | 0.056 (0.000) | 0.000 | $-0.194$ | 0.1259 | 0.3354 | $+0.513$ | $+0.127$ |
| $-0.20$ | 0.331 | 0.267 | 0.116 | 2.46 | **1** | 0.483 (0.412) | 0.000 | $-0.426$ | 0.1039 | 0.2859 | $+0.883$ | $-0.153$ |
| $-0.15$ | 0.342 | 0.303 | 0.120 | 2.87 | **1** | **0.550** (0.459) | 0.000 | **$-0.467$** | **0.0988** | 0.2625 | $+1.050$ | $-0.442$ |
| $0.00$ | 0.308 | 0.308 | 0.106 | 5.09 | 0* | 0.786 (0.000) | 0.479 | $-0.257$ | 0.1148 | 0.2149 | $+1.482$ | $-1.242$ |
| $+0.10$ | 0.521 | 0.514 | 0.089 | 8.15 | 0 | 0.000 (0.000) | **0.535** | $+0.040$ | 0.1485 | 0.1769 | $+1.711$ | $-1.202$ |
| $+0.20$ | 0.390 | 0.364 | 0.073 | **9.13** | 0 | **0.000** (0.000) | **0.583** | **$+0.290$** | **0.2751** | 0.1563 | $+1.870$ | $-0.586$ |

Table 4 delivers the sharpest possible refutation of a pure-nesting theory of the antinodal pseudogap: at $p = 0.10, T = 0.10t$, moving from $t' = -0.15$ to $t' = +0.20$ **increases $\xi$ by $3.18\times$** ($2.87 \to 9.13$) and increases geometric nesting ($P_\parallel: 0.303 \to 0.364$), yet **destroys** the antinodal pseudogap ($d_{\mathrm{AN}}: 0.550 \to 0.000$) and transfers the spectral gap entirely to the **nodal hot spots** ($d_{\mathrm{N}}: 0.000 \to 0.583$) because the antinodal VHS has receded to $\varepsilon^*_{\mathrm{VHS}} = +1.870t$ ($\rho_{\mathrm{AN}}: 0.120 \to 0.073$).

### 4.2 Controlled $t''$ Decoupling Experiment at $U/t = 7, p = 0.08, T = 0.10t$

To cleanly separate nesting from VHS proximity within the cuprate ($t' \le 0$) sector, we exploit the identity $\varepsilon_{(\pi,0)} = 4(t' - t'')$:
- **Series I** fixes $\varepsilon_{(\pi,0)} = -0.80t$ while sweeping $t''$ from $+0.15t$ to $-0.05t$ ($t' = -0.20 + t''$), tripling $P_\parallel(\pi,\pi)$ while moving the Hartree VHS distance $\varepsilon^*_{\mathrm{VHS}}$ *away* from zero.
- **Series II** sweeps orthogonal $(t', t'')$ combinations with $t' + t'' = -0.20t$ spanning $\varepsilon_{(\pi,0)} \in [-1.60t, +0.80t]$, yielding direct counterexamples with weak nesting near the Hartree VHS and strong $\xi$ far from the VHS.

**Table 5: Controlled $t''$ Decoupling at $U/t = 7, p = 0.08, T = 0.10t$ ($\lambda$-D$\Gamma$A vs. TPSC+).**

| Series & $(t', t'')$ | $\varepsilon_{(\pi,0)}$ | $\Delta_{\mathrm{VHS}}^{(0)}$ | $N_{\mathrm{geom}}$ | $P_\parallel$ | $\rho_{\mathrm{AN}}$ | $\lambda$-D$\Gamma$A $\xi$ | `PG` / $d_{\mathrm{AN}}$ ($d_{\mathrm{AN}}^{\mathrm{alt}}$) | $d_{\mathrm{N}}$ | $\Delta\mathrm{Im}\Sigma_{\mathrm{AN}}$ | $\varepsilon^*_{\mathrm{VHS}}$ | $\tilde\varepsilon_{(\pi,0)}$ | TPSC+ $\xi$ / $d_{\mathrm{AN}}$ |
|---|---:|---:|---:|---:|---:|---:|:---:|---:|---:|---:|---:|:---:|
| **I:** $(-0.05, +0.15)$ | $-0.80$ | $-0.418$ | 0.218 | 0.113 | 0.093 | 1.93 | **1** / 0.343 (0.271) | 0.000 | $-0.224$ | $+0.281$ | $+0.887$ | 0.82 / 0.000 |
| **I:** $(-0.10, +0.10)$ | $-0.80$ | $-0.332$ | 0.252 | 0.157 | 0.099 | 2.67 | **1** / 0.411 (0.322) | 0.000 | $-0.354$ | $+0.423$ | $+0.816$ | 0.98 / 0.000 |
| **I:** $(-0.15, +0.05)$ | $-0.80$ | $-0.248$ | 0.294 | 0.212 | 0.106 | 3.76 | **1** / 0.674 (0.604) | 0.000 | $-0.468$ | $+0.553$ | $+0.567$ | 1.16 / 0.000 |
| **I:** $(-0.20,  0.00)$ | $-0.80$ | $-0.167$ | 0.340 | 0.275 | 0.113 | 5.42 | **1** / 0.649 (0.574) | 0.000 | $-0.551$ | $+0.666$ | $+0.157$ | 1.48 / 0.000 |
| **I:** $(-0.25, -0.05)$ | $-0.80$ | $-0.089$ | 0.379 | 0.337 | 0.118 | **7.78** | **1** / **0.696** (0.596) | 0.000 | **$-0.595$** | $+0.760$ | $-0.357$ | 2.08 / 0.000 |
| **II:** $(-0.30, +0.10)$ | $-1.60$ | $-0.771$ | 0.148 | 0.035 | 0.072 | **0.55** | **0** / **0.000** (0.000) | 0.000 | $+0.255$ | $-0.351$ | $+0.046$ | 0.57 / 0.000 |
| **II:** $(-0.25, +0.05)$ | $-1.20$ | $-0.446$ | 0.212 | 0.110 | 0.091 | 2.12 | **1** / 0.200 (0.106) | 0.000 | $-0.151$ | $+0.176$ | $+0.676$ | 0.36 / 0.000 |
| **II:** $(-0.15, -0.05)$ | $-0.40$ | $+0.072$ | 0.400 | 0.396 | 0.117 | 10.52 | 0* / 0.833 (0.779) | 0.570 | $-0.579$ | $+1.085$ | $-1.297$ | 7.87 / **0.450** |
| **II:** $(-0.10, -0.10)$ | $0.00$ | $+0.332$ | 0.597 | 0.586 | 0.095 | 14.30 | 0* / 0.822 (0.000) | 0.781 | $-0.173$ | $+1.435$ | $-2.170$ | 26.73 / 0.000 |
| **II:** $( 0.00, -0.20)$ | $+0.80$ | $+0.989$ | 0.173 | 0.106 | 0.058 | **5.07** | **0** / **0.000** (0.000) | 0.000 | **$+0.487$** | $+1.859$ | $-0.168$ | 1.42 / 0.000 |

Table 5 proves both halves of our two-factor mechanism quantitatively:
- **Refuting "Hartree VHS alone":** Along Series I, $|\varepsilon^*_{\mathrm{VHS}}|$ *increases* by $2.7\times$ ($+0.281 \to +0.760$) while $d_{\mathrm{AN}}$ *doubles* ($0.343 \to 0.696$) and $|\Delta\mathrm{Im}\Sigma_{\mathrm{AN}}|$ rises $2.65\times$ ($0.224 \to 0.595$) strictly tracking the $4.0\times$ surge in $\xi$ ($1.93 \to 7.78$) driven by nesting ($P_\parallel: 0.113 \to 0.337$; note $\Delta_{\mathrm{VHS}}^{(0)}$ also moves closer to zero at fixed $p$). Moreover, Series II $(-0.30, +0.10)$ sits close to the Hartree VHS ($\varepsilon^*_{\mathrm{VHS}} = -0.351t$) yet has $d_{\mathrm{AN}} = 0$ because $P_\parallel = 0.035$ collapses $\xi$ to $0.55$.
- **Refuting "$\xi$ / nesting alone":** Compare Series II $(0.00, -0.20)$ against Series I $(-0.05, +0.15)$: despite having **$2.6\times$ larger $\xi$** ($5.07$ vs. $1.93$) and comparable $P_\parallel$ ($0.106$ vs. $0.113$), $(0.00,-0.20)$ is completely metallic at the antinode ($d_{\mathrm{AN}} = 0, \Delta\mathrm{Im}\Sigma_{\mathrm{AN}} = +0.487, A_{\mathrm{AN}}(0) = 0.731$) because $\rho_{\mathrm{AN}} = 0.058$ and $\Delta_{\mathrm{VHS}}^{(0)} = +0.989t$ remove the antinodal VHS from the Fermi level. Furthermore, comparing matched-nesting pairs Series I $(-0.05,+0.15)$ vs. Series II $(-0.25,+0.05)$ ($N_{\mathrm{geom}} = 0.218$ vs. $0.212$, $P_\parallel = 0.113$ vs. $0.110$, $\xi = 1.93$ vs. $2.12$), the smaller $|\varepsilon_{(\pi,0)}|$ boosts $d_{\mathrm{AN}}$ by $+71\%$ ($0.343$ vs. $0.200$) and $|\Delta\mathrm{Im}\Sigma_{\mathrm{AN}}|$ by $+48\%$ ($-0.224$ vs. $-0.151$).
- **Mott/vertex amplification:** In TPSC+, all five points of Series I remain metallic ($d_{\mathrm{AN}} = 0$, $\xi \le 2.08$), proving that local DMFT Mott/vertex renormalization is indispensable for the strong-coupling pseudogap across the cuprate band-structure manifold.

---

## 5. Thermodynamic-Limit Phase Map ($p^*$ vs. $p_{\mathrm{FS}}$) and Matched Cluster Reconciliation

### 5.1 Thermodynamic-Limit $(p, T, t')$ Crossover Map at $U/t = 7$

**Table 6: Thermodynamic-Limit $\lambda$-D$\Gamma$A Phase-Boundary Map at $U/t = 7$ ($L=32, N_b=4, N_\nu=16, M_b=12$).**

| $t'/t$ | $p$ | $T/t$ | $\xi$ | `PG` ($\mathcal{C}_1$) | $d_{\mathrm{AN}}$ ($d_{\mathrm{N}}$) | $\Delta\mathrm{Im}\Sigma_{\mathrm{AN}}$ | $\mathrm{Im}\Sigma_X(i\omega_0)$ | $\varepsilon^*_{\mathrm{VHS}}$ | $\tilde\varepsilon_{(\pi,0)}$ | $\beta G_C(\beta/2)$ | $\beta G_B(\beta/2)$ | Regime |
|---:|---:|---:|---:|:---:|---:|---:|---:|---:|---:|---:|---:|---|
| $-0.15$ | 0.04 | 0.15 | 6.86 | **1** | 0.279 (0.000) | $-0.222$ | $-3.18$ | $+0.197$ | $+0.130$ | 0.275 | 0.147 | Pure AN PG (pole shift) |
| $-0.15$ | 0.04 | 0.22 | 2.66 | 0 | 0.000 (0.000) | $-0.156$ | $-2.37$ | $+0.157$ | $-0.039$ | 0.327 | 0.222 | Above $T^*_{\min}$ |
| $-0.15$ | 0.10 | 0.10 | 2.87 | **1** | 0.550 (0.000) | $-0.467$ | $-3.22$ | $+1.050$ | $-0.442$ | 0.270 | 0.140 | Deep pure AN PG (hole FS) |
| $-0.15$ | 0.10 | 0.15 | 1.90 | **1** | 0.234 (0.000) | $-0.046$ | $-2.21$ | $+0.942$ | $-0.418$ | 0.407 | 0.251 | Pure AN PG (vs. DCA metal!) |
| $-0.15$ | 0.10 | 0.20 | 1.37 | 0 | 0.000 (0.000) | $+0.053$ | $-1.79$ | $+0.867$ | $-0.341$ | 0.447 | 0.305 | Above $T^*_{\min}$ |
| $-0.15$ | 0.14 | 0.10 | 1.42 | 0 | 0.000 (0.000) | $-0.075$ | $-1.82$ | $+1.266$ | $-0.418$ | 0.490 | 0.293 | Just above $p^*$ (hole FS) |
| $-0.15$ | 0.14 | 0.15 | 0.31 | 0 | 0.000 (0.000) | $+0.145$ | $-1.35$ | $+1.162$ | $-0.349$ | 0.581 | 0.368 | Correlated metal (hole FS) |
| $-0.15$ | 0.18 | 0.07 | 2.29 | 0 | 0.000 (0.000) | $+0.019$ | $-1.13$ | $+1.387$ | **$-0.162$** | 0.652 | 0.337 | Metal, just below $p_{\mathrm{FS}}$ |
| $-0.15$ | 0.18 | 0.10 | 1.32 | 0 | 0.000 (0.000) | $+0.173$ | $-0.89$ | $+1.320$ | $-0.137$ | 0.765 | 0.418 | Metal (note $\beta G_C$ max!) |
| $-0.15$ | 0.18 | 0.15 | 0.77 | 0 | 0.000 (0.000) | $+0.260$ | $-0.76$ | $+1.259$ | $-0.156$ | 0.756 | 0.459 | Metal |
| $-0.15$ | 0.22 | 0.07 | 2.26 | 0 | 0.016 (0.000) | $+0.175$ | $-0.49$ | $+1.356$ | **$+0.208$** | 0.968 | 0.425 | Fermi liquid, above $p_{\mathrm{FS}}$ |
| $-0.15$ | 0.22 | 0.10 | 1.37 | 0 | 0.000 (0.000) | $+0.257$ | $-0.45$ | $+1.331$ | $+0.145$ | 0.986 | 0.492 | Fermi liquid (electron FS) |
| $-0.30$ | 0.05 | 0.15 | 3.27 | **1** | 0.020 (0.000) | $-0.006$ | $-2.45$ | $-0.164$ | $+0.376$ | 0.327 | 0.199 | Pure AN PG onset |
| $-0.30$ | 0.15 | 0.07 | 1.50 | **1** | 0.130 (0.000) | $-0.137$ | $-1.99$ | $+0.879$ | $-0.235$ | 0.469 | 0.291 | Extended AN PG ($p=0.15$!) |
| $-0.30$ | 0.15 | 0.10 | 1.01 | 0 | 0.000 (0.000) | $+0.100$ | $-1.48$ | $+0.796$ | $-0.388$ | 0.581 | 0.383 | Above $T^*_{\min}$ |
| $-0.30$ | 0.20 | 0.07 | 1.47 | **1** | 0.038 (0.000) | $+0.157$ | $-0.90$ | $+0.954$ | $-0.342$ | 0.813 | 0.472 | Extended AN PG to $p=0.20$! |
| $0.00$ | 0.05 | 0.18 | 4.44 | **1** | 0.162 (0.000) | $-0.068$ | $-2.52$ | $+0.804$ | $-0.507$ | 0.333 | 0.189 | Pure AN PG ($t'=0$ high-$T$) |
| $0.00$ | 0.10 | 0.15 | 2.54 | 0 | 0.000 (0.000) | $+0.074$ | $-1.80$ | $+1.363$ | $-0.592$ | 0.452 | 0.240 | Above $T^*_{\min}$ |
| $0.00$ | 0.15 | 0.07 | 3.23 | 0 | 0.000 (0.000) | $0.000$ | $-1.16$ | $+1.715$ | $-0.524$ | 0.538 | 0.261 | Above $p^*$ ($t'=0$) |
| $0.00$ | 0.15 | 0.10 | 1.73 | 0 | 0.000 (0.000) | $+0.158$ | $-0.93$ | $+1.632$ | $-0.222$ | 0.677 | 0.328 | Metal |
| $+0.15$ | 0.05 | 0.15 | 6.51 | 0* | 0.329 (0.146) | $+0.121$ | $-2.03$ | $+1.232$ | $-0.923$ | 0.353 | 0.163 | Nodal+AN hot-spot gap |
| $+0.15$ | 0.10 | 0.10 | 9.22 | 0 | 0.000 (0.573) | $+0.179$ | $-0.91$ | $+1.802$ | $-0.946$ | 0.426 | 0.127 | Pure nodal hot-spot gap |
| $+0.15$ | 0.15 | 0.07 | 4.07 | 0 | 0.000 (0.000) | $+0.289$ | $-0.25$ | $+1.975$ | $+0.081$ | 0.879 | 0.263 | Fermi liquid |

Key TDL phase-diagram trends from Table 6:
- **Doping range $p^*(t')$ vs. Lifshitz line $p_{\mathrm{FS}}(t')$:** At $t' = -0.15$, $p^*(T=0.10) \approx 0.13\text{--}0.14$ (still metallic at $p=0.18, T=0.07$), while the coherent Lifshitz crossing $\tilde\varepsilon_{(\pi,0)} = 0$ sits at **$p_{\mathrm{FS}} \approx 0.20$** ($\tilde\varepsilon_{(\pi,0)} = -0.162t$ at $p=0.18 \to +0.208t$ at $p=0.22$), proving **$p^* < p_{\mathrm{FS}}$** in the TDL. Shifting $t' \to -0.30$ shifts the VHS to larger hole doping and extends the pure-antinodal PG up to $p = 0.20$ at $T = 0.07t$ (still inside the hole-like FS regime $\tilde\varepsilon_{(\pi,0)} = -0.342t < 0$, consistent with $p^* \le p_{\mathrm{FS}}$). At $t' = 0$, the pure-antinodal PG closes before $p = 0.15$ even at $T = 0.07t$; at $t' = +0.15$, no pure-antinodal PG window exists at all.
- **Patch-averaging bias of $\beta G_C(\beta/2)$:** Even at $p = 0.18, t' = -0.15$ (well above $p^*$, with $d_{\mathrm{AN}} = 0$ and $\Delta\mathrm{Im}\Sigma_{\mathrm{AN}} > 0$ at all $T$), Gull's patch average $\beta G_C(\beta/2)$ exhibits a non-monotonic downturn on cooling ($0.756$ at $T=0.15 \to 0.765$ at $T=0.10 \to 0.652$ at $T=0.07$) because sector $C$ integrates over momenta both near and away from the Lifshitz saddle point.

### 5.2 Matched Small-Cluster CT-AUX DCA ($N_c = 4, 8$) vs. Thermodynamic Limit

**Table 7: Direct Small-Cluster CT-AUX DCA ($N_c = 4$ and Gull `0909.1795` Betts 8A $N_c = 8$) at $U/t = 7$.**

| Cluster & Tag | $t'/t$ | $\mu$ ($\mu_{\mathrm{Gull}}$) | $T/t$ | $p = 1-n$ | $\langle\mathrm{sgn}\rangle$ | $n_C$ | $\beta G_C(\beta/2)$ | $\beta G_B(\beta/2)$ | `PG` ($\mathcal{C}_1$) / $d_{\mathrm{AN}}$ | $\Delta\mathrm{Im}\Sigma_C$ | $\varepsilon^{\mathrm{Gull}}_{\mathrm{VHS}}$ | $\varepsilon^*_{\mathrm{VHS}}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|:---:|---:|---:|---:|
| $N_c=4$ (`tp-15_T0.10`) | $-0.15$ | 2.00 ($-1.50$) | 0.10 | 0.0238 | 0.861 | — | 0.338 | 0.055 | 0 / 0.000 | $+0.601$ | $-2.268$ | $+0.817$ |
| $N_c=4$ (`tp-30_T0.14`) | $-0.30$ | 1.50 ($-2.00$) | 0.14 | 0.0644 | 0.737 | 0.460 | 0.393 | 0.296 | 0 / 0.000 | $+0.253$ | $-1.821$ | $+0.575$ |
| $N_c=4$ (`tp-15_T0.14`) | $-0.15$ | 1.60 ($-1.90$) | 0.14 | 0.0967 | 0.773 | 0.429 | 0.676 | 0.297 | 0 / 0.000 | $+0.322$ | $-0.626$ | $+0.961$ |
| $N_c=4$ (`tp00_T0.14`) | $0.00$ | 2.00 ($-1.50$) | 0.14 | 0.0553 | 0.853 | 0.452 | 0.615 | 0.049 | 0 / 0.000 | $+0.662$ | $-0.661$ | $+1.307$ |
| $N_c=4$ (`tp+15_T0.14`) | $+0.15$ | 2.20 ($-1.30$) | 0.14 | 0.0476 | 0.967 | 0.456 | 0.490 | 0.037 | 0 / 0.000 | $+0.503$ | $-0.709$ | $+1.733$ |
| **$N_c=8$** (`muG-2.1_T0.20`) | $-0.15$ | 1.40 ($-2.10$) | 0.20 | 0.1698 | 0.888 | 0.443 | 0.680 | 0.469 | 0 / 0.000 | $+0.366$ | $-0.237$ | $+0.906$ |
| **$N_c=8$** (`muG-2.1_T0.15`) | $-0.15$ | 1.40 ($-2.10$) | 0.15 | **0.1731** | 0.824 | 0.440 | 0.842 | 0.504 | 0 / 0.000 | $+0.394$ | **$-0.183$** | $+0.894$ |
| **$N_c=8$** (`muG-1.5_T0.20`) | $-0.15$ | 2.00 ($-1.50$) | 0.20 | 0.1074 | 0.940 | 0.482 | 0.505 | 0.429 | 0 / 0.000 | $+0.164$ | $-0.385$ | $+0.524$ |
| **$N_c=8$** (`muG-1.5_T0.15`) | $-0.15$ | 2.00 ($-1.50$) | 0.15 | **0.1088** | 0.876 | 0.479 | 0.623 | 0.467 | 0 / 0.000 | $+0.370$ | $-0.345$ | $+0.519$ |
| **$N_c=8$** (`muG-1.0_T0.15`) | $-0.15$ | 2.50 ($-1.00$) | 0.15 | **0.0614** | 0.936 | **0.501** | **0.367** | 0.411 | **1** / **0.028** | **$-0.163$** | $-0.639$ | **$+0.185$** |
| **$N_c=8$** (`tp+15_T0.15`) | $+0.15$ | 2.20 ($-1.30$) | 0.15 | 0.1243 | 0.908 | **0.383** | 0.770 | 0.498 | 0 / 0.000 | $+0.404$ | $+0.368$ | $+1.465$ |

**Reconciliation of `0909.1795` vs. `1707.06602`/`2001.00019` vs. TDL:**
1. Our $N_c = 8$ Betts 8A CT-AUX DCA directly reproduces Gull et al. (`0909.1795`): at $\mu_{\mathrm{Gull}} = -2.1t$, $p = 0.1731$ sits right adjacent to Gull's Lifshitz condition $\varepsilon^{\mathrm{Gull}}_{\mathrm{VHS}} = -0.183t$ (approaching $0$ as $T \to 0.05t$, Fig. 10 of `0909.1795`), while sector C remains strongly metallic ($\beta G_C: 0.680 \to 0.842$ on cooling). At $\mu_{\mathrm{Gull}} = -1.5t$, $p = 0.1088$ matches Gull's critical doping $x \approx 0.109$ verbatim and is still metallic at $T = 0.15t$ ($\beta G_C: 0.505 \to 0.623$), whereas by $\mu_{\mathrm{Gull}} = -1.0t$ ($p = 0.0614$) sector C locks to half-filling ($n_C = 0.501$), $\beta G_C = 0.367$ drops **below** nodal $\beta G_B = 0.411$, $\Delta\mathrm{Im}\Sigma_C = -0.163$ turns negative, and a $\mathcal{C}_1$ antinodal spectral minimum opens ($d_{\mathrm{AN}} = 0.028$)—precisely where the Hartree VHS distance is small ($\varepsilon^*_{\mathrm{VHS}} = +0.185t$, matching Wu `2001.00019`).
2. Comparing Table 7 directly against Table 6 at matched $U/t = 7, t' = -0.15, p \approx 0.10\text{--}0.11, T = 0.14\text{--}0.15t$: TDL $\lambda$-D$\Gamma$A is already inside the pure-antinodal pseudogap (`PG = 1`, $d_{\mathrm{AN}} = 0.234, \Delta\mathrm{Im}\Sigma_{\mathrm{AN}} = -0.046, \xi = 1.90$), whereas both $N_c = 4$ ($p = 0.0967, \Delta\mathrm{Im}\Sigma_C = +0.322$, `PG = 0`) and $N_c = 8$ ($p = 0.1088, \Delta\mathrm{Im}\Sigma_C = +0.370$, `PG = 0`) remain metallic. Thus small clusters systematically **suppress $T^*$** (and flatten $p^*$ at finite $T$) by truncating antiferromagnetic correlations with $\xi \gtrsim 2$, while leaving the qualitative hierarchy $p^* < p_{\mathrm{FS}}$ intact. Furthermore, flipping the sign to $t' = +0.15$ in $N_c = 8$ DCA (`tp+15_T0.15`, $p = 0.1243$) depletes sector C to $n_C = 0.383$ with strongly metallic $\beta G_C = 0.770 \gg \beta G_B = 0.498$ and $\Delta\mathrm{Im}\Sigma_C = +0.404$, independently confirming the antinodal VHS momentum-selector asymmetry seen in TDL $\lambda$-D$\Gamma$A.

---

## 6. Scope, Approximations, and Honest Limitations

- **$\lambda$-D$\Gamma$A approximations:** Moriyaesque $\lambda$-D$\Gamma$A treats non-local correlations at the ladder (spin + charge) level using the exact local DMFT irreducible vertex and enforces exact local spin/charge Pauli sum rules via static $(\lambda_s, \lambda_c)$ shifts (guaranteeing Mermin-Wagner compliance in 2D). It neglects non-local particle-particle (pairing) feedback and momentum-dependent vertex corrections beyond the ladder channel. As transparently documented in Table 2a, the largest residual numerical uncertainty is the two-particle Matsubara box $(N_\nu, M_b)$: enlarging from our production $(16,12)$ to $(24,16)$ reduces $\xi$ by $10.4\%$ ($2.785 \to 2.494$) and $d_{\mathrm{AN}}$ from $0.550 \to 0.418$ at $U=7, t'=-0.15, p=0.10, T=0.10t$; therefore exact phase boundaries $p^*(T)$ and $T^*_{\min}$ carry an estimated $\sim 10\text{--}15\%$ systematic uncertainty, whereas all qualitative regimes, monotonicity trends, and decoupling inequalities remain invariant.
- **Analytic continuation:** All real-frequency spectral dips $d_{\mathrm{AN}}$ depend on analytic continuation from Matsubara frequencies. We mitigate this by (i) reporting both $\alpha_{D2}=0.15$ ($d_{\mathrm{AN}}$) and $3\times$-stiffer $\alpha_{D2}=0.45$ ($d_{\mathrm{AN}}^{\mathrm{alt}}$) CPE continuations for every $\lambda$-D$\Gamma$A point, (ii) verifying noise-free TPSC+ with 40-digit multiprecision Thiele Padé, and (iii) confirming every main physical conclusion with continuation-free Matsubara observables ($\Delta\mathrm{Im}\Sigma_{\mathrm{AN}}$, $\xi$, $\beta G_C(\beta/2)$, and $\mathrm{Im}\Sigma_X(i\omega_0)$). Note that near weak onset points ($d_{\mathrm{AN}} \le 0.06$, e.g. $t'=-0.30, p=0.10$ or $p=0.20, T=0.07$), the stiffer $d_{\mathrm{AN}}^{\mathrm{alt}}$ rounds the shallow dip to zero while $\Delta\mathrm{Im}\Sigma_{\mathrm{AN}}$ remains negative at $p=0.10$ and $p=0.15$.
- **TPSC+ scope:** TPSC+ Classical is non-perturbative in spin fluctuations at weak-to-intermediate coupling ($U/t \lesssim 4\text{--}6$ or strong nesting $t' \approx 0$), matching DiagMC/Vilk benchmarks to $0.1\%$, but lacks local Mott Hubbard-band renormalization and systematically underestimates $\xi$ and $T^*$ at $U/t = 7, t' \le -0.20$ (as directly quantified in Tables 3 and 5).
- **CT-AUX DCA scope:** Our $N_c = 4, 8$ CT-AUX runs use 5 DMFT iterations with $500\text{--}600$ measurements at $T \ge 0.14t$ (where $\langle\mathrm{sgn}\rangle \in [0.74, 0.97]$ stays well-behaved); lower temperatures $T \le 0.07t$ at $N_c = 8$ suffer severe sign decay and excessive Monte Carlo cost, which is why direct TDL vs. $N_c = 8$ matching is performed at $T = 0.15t, 0.20t$.

---

## 7. Reproducibility

All source code (`src/ldga.cpp`, `src/tpsc_plus.cpp`, `src/dca_ctaux.cpp`, `src/analyze_spectra.py`, `src/nesting_metrics.py`), the complete 93-run dataset (`summary_results.json`), and the self-contained single-core verification driver (`reproduce_all.py`) reside in `submission/PC-002493/`. To compile all three C++17 engines into `./.tmp/pc002493_repro/bin`, verify all exact limits, reproduce the core convergence tables (including $+1$ finer $L=128$, $N_\nu=24/M_b=16$, TPSC+ $L=128$ & $N_\tau=256$), published Vilk benchmarks, controlled $t''$ decoupling, $t'$ momentum-selector inversion, strong-coupling Mott enhancement, TDL $p^* < p_{\mathrm{FS}}$ phase boundary, and matched $N_c = 4, 8$ CT-AUX DCA points on 1 CPU core (`< 1 GB` RAM, `615.1 s` measured on a loaded shared host; `--skip-nc8` saves ~95 s), run:

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
    python3 submission/PC-002493/reproduce_all.py
```

Add `--with-nb5` (+85 s) to also re-verify the $N_b = 5$ bath-size convergence row in Table 2a.
