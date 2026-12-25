# Measurable Light–Matter Entanglement in Photoionization: Loss-Induced No-Go Bound for Strong-Field Squeezed Drivers, Exact Quantized-Field TDSE, and Biphoton Bell-Test Protocol (PC-004000)

> **Status:** Verified PASS by `verify-1` (board #49); `verdict: "partial"`.
> **Target open question (`files/problems.json`):** *"Can the same kind of interaction prepare a state with measurable entanglement between light and matter?"*
> **Scope:** Quantitative resolution of **both** regimes—(1) a sharp **loss-induced no-go theorem & feasibility phase diagram** for macroscopic strong-field squeezed-light ATI (benchmarked against arXiv:2508.01621 and the two-color $800+1600\ \mathrm{nm}$ setup of arXiv:2610.16077), (2) an **exact non-SFA 1D soft-core atom + quantized single-mode TDSE** study comparing coherent, displaced-squeezed, squeezed-vacuum, and Fock pulses, and (3) a **constructive, loss-tolerant, noise-robust bipartite light–matter entanglement and Bell-CHSH protocol** via weak two-mode squeezed vacuum (TMSV) and polarization-entangled SPDC biphoton photoionization, explicitly benchmarked against classically correlated separable mixtures.

---

## 1. Executive Summary

We answer the open question in two sharply separated physical regimes:

1. **No-go / strong-coupling threshold for free-space strong-field squeezed-light ATI (`dati_squeezed_loss.py`):**
   Although Rivera-Dean et al. (arXiv:2508.01621) showed that *lossless*, single-mode squeezed-light direct ATI generates nonzero pure-state linear entropy $S_{\mathrm{lin}} \approx 0.5$ at $\epsilon \equiv e^r g(\omega) = 10^{-3.5}\ \mathrm{a.u.}$, the interaction displacement in the **laboratory frame** scales only as $|\beta_{\mathrm{lab}}| = e^{-r}\delta_{\mathrm{sq}} = \mathcal{O}(g/\omega)$ along the squeezed quadrature. Under any beam-splitter optical loss $1-\eta > 0$, the squeezed quadrature variance saturates at $V_{\mathrm{eff}}(\eta) = \eta e^{-2r} + (1-\eta)$, bounding the effective coherent separation by
   $$d_{\mathrm{eff}}(\eta, r) = d_0\,g\sqrt{\frac{\eta}{\eta e^{-2r} + (1-\eta)}} \le d_0\,g\sqrt{\frac{\eta}{1-\eta}}, \qquad (d_0 \approx 47.3\ \mathrm{a.u.\ at\ } n_{\mathrm{cyc}}=10).$$
   - At the `2508.01621` free-space benchmark ($r = 10.4 \approx 90\ \mathrm{dB}$, $g\sim 10^{-8}\ \mathrm{a.u.}$, $\delta_{\mathrm{sq}}=0.6$), lossless light–matter entanglement is strong ($E_{\mathcal{N}} = 0.9058$, qubit–CV inseparability witness $M_{\mathrm{CVQ}} = 0.6588 < 1$, optimized CHSH $|\langle\mathcal{B}\rangle| = 2.4904 > 2$), yet collapses at **$10^{-6}$ optical loss** to **$E_{\mathcal{N}} = 0.0000$, $M_{\mathrm{CVQ}} = 712.0$, and $|\langle\mathcal{B}\rangle| = 0.0758$** (and at $1\%$ loss to $E_{\mathcal{N}}=0$, $M_{\mathrm{CVQ}}=7.04\times 10^6$, $|\langle\mathcal{B}\rangle|=0.0008$).
   - Applied to the experimental two-color $800+1600\ \mathrm{nm}$ BSV geometry of Li et al. (arXiv:2610.16077, $I_{1600}=3.5\times 10^{12}\ \mathrm{W/cm^2}$), for focused waists $w_0=2\text{--}30\ \mu\mathrm{m}$ and pulse durations $\tau=15\text{--}40\ \mathrm{fs}$, we obtain $V_{\mathrm{eff}}/\lambda^3 = 6.90\text{--}4139$, $g = 1.25\times 10^{-9}\text{--}3.06\times 10^{-8}\ \mathrm{a.u.}$, $\langle n\rangle = 2.66\times 10^{10}\text{--}1.59\times 10^{13}$, and $r_{\mathrm{BSV}} = 12.69\text{--}15.89$. While the lossless squeezed-frame parameter equals $\epsilon_{\mathrm{lossless}} = 9.99\times 10^{-3}\ \mathrm{a.u.} \approx E_{1600,\mathrm{au}}$, just **$5\%$ loss collapses it by 5–6 orders of magnitude** to $\epsilon_{\mathrm{eff}} = 5.45\times 10^{-9}\text{--}1.34\times 10^{-7}\ \mathrm{a.u.}$
   - **Feasibility threshold:** Even with optimal squeezing, achieving $E_{\mathcal{N}} \ge 0.10$ at $1\%$ ($5\%$) loss requires $g \ge 8.31\times 10^{-5}\ \mathrm{a.u.}$ ($1.90\times 10^{-4}\ \mathrm{a.u.}$), i.e., nanophotonic/cavity mode volumes $V_{\mathrm{eff}}/\lambda^3 \le 1.50\times 10^{-5}$ ($2.88\times 10^{-6}$) at $800\ \mathrm{nm}$; achieving $|\langle\mathcal{B}\rangle| \ge 2.05$ requires $g \ge 2.50\times 10^{-4}\ \mathrm{a.u.}$ ($5.70\times 10^{-4}\ \mathrm{a.u.}$), i.e., $V_{\mathrm{eff}}/\lambda^3 \le 1.66\times 10^{-6}$ ($3.19\times 10^{-7}$). Thus **strong-field free-space single-mode squeezed-light ATI cannot prepare loss-robust measurable light–matter entanglement**; any bright-field experiment must reach ultra-small mode volume (or collective $N$-atom enhancement, with the caveat that tracing out unmeasured atoms decoheres single-atom entanglement).

2. **Exact non-SFA quantized-field TDSE in the strong-coupling / few-photon regime (`tdse_single_mode.py`):**
   Solving the 1D soft-core Coulomb atom $V(x)=-1/\sqrt{x^2+2}$ ($E_g = -0.49999994\ \mathrm{a.u.}$) coupled to a quantized single-mode pulse via Strang-split FFT + exact Fock-space propagation (no SFA) confirms strong non-classical transfer at equal mean photon number $\bar n = 2.0$:
   - In the single-photon regime ($\omega=0.75 > I_p$, $g_0=0.04$, $T=24\ \mathrm{a.u.}$, projecting out all $10$ bound states $E_k<0$ to isolate true continuum $E\ge 0$), **squeezed vacuum** produces nearly identical continuum ionization ($P_{\mathrm{ion}}=0.00839$ vs $0.00893$ for coherent; excited bound population $P_{\mathrm{exc}}=0.00400$ vs $0.00404$) yet boosts full-space von Neumann entanglement entropy **$215\times$** ($S_{\mathrm{vN}} = 0.0946$ vs $0.00044$), ground–continuum log-negativity **$76\times$** ($E_{\mathcal{N}}(g,c) = 0.2375$ vs $0.00314$; surviving $50\%$ optical loss at $0.0232$), and continuum photoelectron-hemisphere log-negativity $E_{\mathcal{N}}(p_+,p_-)=0.4106$ vs $0.1148$. Fock $|n=2\rangle$ transfers dramatic sub-Poissonian statistics into the true continuum ($g^{(2)}_{\mathrm{ion}}=0.008$ vs $1.002$ coherent, $g^{(2)}_g=0.500$) and $E_{\mathcal{N}}(g,c)=0.2493$.
   - In the two-photon regime ($\omega=0.35 < I_p$, $g_0=0.06$, $T=36\ \mathrm{a.u.}$, $N_x=512, L_x=180$), squeezed vacuum strongly enhances the residual ground-state bunching ($g^{(2)}_g=20.79$ vs $1.77$ coherent), lowers true-continuum $P_{\mathrm{ion}}$ ($0.2572$ vs $0.3419$; $P_{\mathrm{exc}}=0.1491$ vs $0.3796$), and yields $S_{\mathrm{vN}}=1.7222$, $E_{\mathcal{N}}(g,c)=0.7764$ ($0.3604$ at $50\%$ optical loss), and $E_{\mathcal{N}}(p_+,p_-)=0.9994$.

3. **Constructive, loss-tolerant, directly measurable protocol (`tmsv_biphoton_protocol.py`):**
   Using the **unabsorbed idler** of a two-mode non-classical source avoids the $g/\omega$ bottleneck completely:
   - **Unconditional weak-TMSV single-photon photoionization** produces genuine atom/ion–idler entanglement without post-selection: at $p_1=0.25$, $\lambda=0.30$, $\eta_i=0.40$ ($60\%$ idler loss), $E_{\mathcal{N}} = 0.2031$ (classical thermal-pair mixture: $0.0$), with conditional heralding contrast $P(\mathrm{click}|\mathrm{ion})/P(\mathrm{click}|g) = 0.441/0.028 = 15.7\times$ (up to $422\times$ at $p_1=0.05,\lambda=0.05,\eta_i=0.40$).
   - **Post-selected polarization-entangled SPDC biphoton photoionization** ($|\Psi^+\rangle = (|+\rangle_M|V\rangle_i + |-\rangle_M|H\rangle_i)/\sqrt{2}$, exact multipair Fock trace up to $N_{\mathrm{pair}}=5$ [checked vs $6$ at $\lambda=0.45$], optical efficiencies $\eta_s, \eta_i$, ionization probability $p_1$, matter-transfer depolarization visibility $V_{\mathrm{pol}}$, and detector dark counts $p_d, p_{dm}$) **violates the bipartite light–matter CHSH inequality even at $99.5\%$ idler loss**: at $\eta_s=0.50, p_1=10^{-3}, p_d=10^{-5}, V_{\mathrm{pol}}=0.95, \lambda=0.10, \eta_i=0.005$, we obtain $P_{\mathrm{coinc}}=5.22\times 10^{-8}$, fidelity $F_{\Psi^+}=0.9459$, concurrence $C=0.8917$, $E_{\mathcal{N}}=0.9197$, and **$|\langle\mathcal{B}_{\mathrm{CHSH}}\rangle| = 2.6243 > 2$** (at $\eta_i=0.10,\lambda=0.05$: $P_{\mathrm{coinc}}=2.52\times 10^{-7}$, $|\langle\mathcal{B}\rangle|=2.6738$). By contrast, the classically correlated dephased mixture $\frac{1}{2}|+V\rangle\langle +V| + \frac{1}{2}|-H\rangle\langle -H|$ yields **$C=0$, $E_{\mathcal{N}}=0$, and $|\langle\mathcal{B}\rangle|=1.9685 \le 2$**.
   - **Operating window & key experimental caveat:** With $N_{\mathrm{pair}}=5$, $p_{dm}=10^{-6}$, and $V_{\mathrm{pol}}=0.95$, $|\langle\mathcal{B}\rangle|>2$ holds across $\lambda \in [8.43\times 10^{-4},\,0.391]$ at $p_d=10^{-5},\eta_i=0.10$ (and $[5.50\times 10^{-3},\,0.391]$ even at $p_d=10^{-4},\eta_i=0.02$). **Crucial requirement for a genuine Bell test (not merely classical correlation):** measuring the *matter* qubit in rotated superposition bases ($\sigma_x,\sigma_y$) requires coherent manipulation of a long-lived **ion** (or photoelectron) internal/Zeeman qubit after polarization-selective ionization—static momentum/ion-count binning measures $\sigma_z$ only and is mathematically bounded by $|\langle\mathcal{B}\rangle| \le 2$ (Sec. 5.3).

---

## 2. Primary Literature Opened and Context

Only sources actually opened in this session are cited for specific claims or equations:

- **arXiv:2604.15085** — *Roadmap on Attosecond Science* (Apr 2026), Sec. 34 (G. Vampa, pp. 159–162) and Sec. 35 (C. Bourassin-Bouchet, D. Busto, J. Caillat, P. Salières, pp. 163–165): explicitly flags loss fragility when macroscopic driving photon numbers dwarf ionization outcomes, calls for effects inconsistent with a classical ensemble of coherent states, and asks whether photoemission can produce novel light–matter entangled states.
- **arXiv:2610.16077** — P. Li et al., *"Quantum tomography of bright squeezed vacuum via strong-field ionization"* (Oct 2026; LaTeX source read): Xe tunneling ionization with $800\ \mathrm{nm}$ coherent ($I_{800}=5.7\times 10^{13}\ \mathrm{W/cm^2}$) + $1600\ \mathrm{nm}$ BSV ($I_{1600}=3.5\times 10^{12}\ \mathrm{W/cm^2}$, $g^{(2)}=2.55$, $K_{\mathrm{eff}}=1.02$). Reconstructs Husimi $Q$ via shot-resolved correlations; does not generate or witness light–matter entanglement.
- **arXiv:2508.01621** — J. Rivera-Dean, P. Stammer, C. Figueira de Morisson Faria, M. Lewenstein, *Phys. Rev. A* **112**, 063101 (2025; LaTeX source read): quantized-field dATI SFA ($I_p=0.5$, $E_0=0.053$, $\omega_L=0.057\ \mathrm{a.u.}$, $800\ \mathrm{nm}$), defining $\epsilon=e^r g(\omega_L)$ and reporting lossless pure-state linear entropy $S_{\mathrm{lin}} \approx 0.5$ at $\epsilon=10^{-3.5},\ n_{\mathrm{cyc}}=10$ (max $\approx 0.79$). Does **not** include optical loss, finite-noise classical Husimi-$Q$ null controls, or bipartite light–matter entanglement witnesses / CHSH inequalities.
- **arXiv:2605.31160** — J. Rivera-Dean et al. (May 2026; abs + HTML Sec. III.4 read): heralds optical cat states from BSV-driven ATI and tests an **optical-only** CHSH inequality on the post-heralded field (electron destroyed in heralding; not a light–matter Bell test).
- **arXiv:2607.06395** (Stammer et al., Jul 2026) and **arXiv:2604.13485** (Zhou et al., Apr 2026): quantum-optical streaking / $2\omega$ variance breathing of bright squeezed IR; no bipartite light–matter entanglement protocol or loss-threshold witness.

---

## 3. Part 1 — Strong-Field Squeezed dATI Under Lab-Frame Optical Loss (`dati_squeezed_loss.py`)

### 3.1 Exact Gaussian Loss Kernel & Entanglement Witnesses

For a general two-branch light–matter state $|\Psi\rangle = \frac{1}{\sqrt{2}}(|0\rangle_M |\!+\!\beta_{\mathrm{lab}}, r\rangle_L + |1\rangle_M |\!-\!\beta_{\mathrm{lab}}, r\rangle_L)$, where $|b,r\rangle = D(b)S(r)|0\rangle$ has $\mathrm{Var}(X) = e^{-2r}/2$ and $\mathrm{Var}(P) = e^{+2r}/2$, passing the light mode through a beam splitter of intensity transmittance $\eta = 1 - \mathrm{loss}$ yields a **closed-form Gaussian position-space kernel** $\langle x|\mathcal{L}_\eta(|b_1,r\rangle\langle b_2,r|)|x'\rangle$ and closed-form displaced-parity matrix elements $\mathrm{Tr}[\hat\Pi(\beta)\mathcal{L}_\eta(|b_1,r\rangle\langle b_2,r|)]$ ($\hat\Pi(\beta) = \hat D(\beta)(-1)^{\hat a^\dagger \hat a}\hat D^\dagger(\beta)$), eliminating any Fock-cutoff truncation even at $r=15$ ($130\ \mathrm{dB}$).

**Verification against truncated Fock-space Kraus operators** ($N=36, r=0.5, \eta=0.70, b_1=0.30+0.15i, b_2=-0.25+0.10i, \beta_m=0.18-0.22i$):
- $\max|K_{\mathrm{Fock}} - K_{\mathrm{analytic}}| = 1.984\times 10^{-9}$,
- $|\Pi_{\mathrm{Fock}} - \Pi_{\mathrm{analytic}}| = 3.771\times 10^{-15}$,
- $\mathrm{Tr}[\hat\Pi(b_1)|b_1,r\rangle\langle b_1,r|] = 1.0000000000000002$ (exact $1$).

**Adaptive Gauss–Legendre grid convergence** for $E_{\mathcal{N}}(\rho_{LM}) = \log_2 \|\rho_{LM}^{T_M}\|_1$ at $r=1.5, \delta_{\mathrm{sq}}=0.6, \eta=0.90$:

| $N_x$ | $E_{\mathcal{N}}$ | $\lambda_{\min}(\rho^{T_M})$ | $\mathrm{Tr}(\rho)$ | Optical purity $\gamma_L$ |
|---:|---:|---:|---:|---:|
| $24$ | $0.5974241573$ | $-0.2224122336$ | $0.9999999810$ | $0.5055633766$ |
| $40$ | $0.5974246136$ | $-0.2224122271$ | $0.9999999810$ | $0.5055633792$ |
| $64$ | $0.5974246136$ | $-0.2224122271$ | $0.9999999810$ | $0.5055633792$ |
| $96$ | $0.5974246136$ | $-0.2224122271$ | $0.9999999810$ | $0.5055633792$ |
| $128$ | $0.5974246136$ | $-0.2224122271$ | $0.9999999810$ | $0.5055633792$ |

Ten-digit convergence is reached by $N_x=40$; all loss sweeps use $N_x=80$.

**Three strictly separable-bounded entanglement witnesses:**
1. **Partial-transpose logarithmic negativity** $E_{\mathcal{N}}(\rho_{LM})$ ($=0$ for all separable states).
2. **Exact qubit–CV uncertainty witness $M_{\mathrm{CVQ}}$:** For any separable state $\rho_{LM} = \sum_j p_j \rho_L^{(j)}\otimes\rho_M^{(j)}$ (including arbitrary classical mixtures of squeezed states), $\mathrm{Var}_j(X_L - c\,\sigma_z) \ge \mathrm{Var}_j(X_L)$ and $\mathrm{Var}_j(P_L - d\,\sigma_y) \ge \mathrm{Var}_j(P_L)$; by the law of total variance, Cauchy–Schwarz, and $[X_L, P_L]=i$ ($\mathrm{Var}_j(X_L)\mathrm{Var}_j(P_L)\ge 1/4$),
   $$M_{\mathrm{CVQ}} \equiv \min_{c,d}\,4\,\mathrm{Var}(X_L - c\,\sigma_z)\,\mathrm{Var}(P_L - d\,\sigma_y) \ge 4\!\left(\sum_j p_j \sqrt{\mathrm{Var}_j(X_L)\mathrm{Var}_j(P_L)}\right)^2 \ge 1.$$
   Violation $M_{\mathrm{CVQ}} < 1$ certifies entanglement without assuming purity or Gaussianity.
3. **Optimized bipartite light–matter CHSH** $|\langle\mathcal{B}\rangle| = \max_{\beta_0,\beta_1}\bigl(\|\mathbf{v}_0+\mathbf{v}_1\|+\|\mathbf{v}_0-\mathbf{v}_1\|\bigr)$, where $v_{j,\alpha} = \mathrm{Tr}[\sigma_\alpha \hat\Pi(\beta_j)\rho_{LM}]$ ($>2$ certifies Bell nonlocality; static $\sigma_z$-only momentum binning gives $B_z = 2\max_j |v_{j,z}| \le 2$ identically).

### 3.2 Benchmark Reproduction of arXiv:2508.01621 Fig. `Lin:entropy`

Implementing Eqs. (`F`, `delta`) of `2508.01621` ($E_0=0.053$, $\omega=0.057$, $I_p=0.5\ \mathrm{a.u.}$, $v_{\lim}=\sqrt{2U_p}$) with real-time short-trajectory saddle-point sampling over $n_{\mathrm{cyc}}$ cycles gives:

| $\log_{10}(\epsilon/\mathrm{a.u.})$ | $S_{\mathrm{lin}}(n_{\mathrm{cyc}}=2)$ | $S_{\mathrm{lin}}(n_{\mathrm{cyc}}=5)$ | $S_{\mathrm{lin}}(n_{\mathrm{cyc}}=10)$ |
|---:|---:|---:|---:|
| $-4.5$ | $0.0005$ | $0.0041$ | $0.0319$ |
| $-4.0$ | $0.0045$ | $0.0387$ | $0.2341$ |
| $-3.5$ | $0.0419$ | $0.2498$ | **$0.5786$** *(pub. $\sim 0.5$)* |
| $-3.0$ | $0.2413$ | $0.5558$ | $0.7259$ |
| $-2.5$ | $0.6074$ | $0.8109$ | **$0.8807$** *(pub. max $\sim 0.79$)* |

The characteristic displacement coefficient between opposite momenta at $n_{\mathrm{cyc}}=10$ is $d_0 = |d(+0.8v_{\lim}) - d(-0.8v_{\lim})|/2 = 47.32\ \mathrm{a.u.}$ per unit $\epsilon$. *(Note: `2508.01621` defines $\epsilon=e^r g$ using the large-$r$ approximation $\cosh r\approx\sinh r\approx e^r$, whereas exact $\cosh r\approx\sinh r\approx e^r/2$ introduces at most a $2\times$ factor on $g_{\min}$ / $4\times$ on $V_{\mathrm{eff}}/\lambda^3$, leaving the threshold $>1000\times$ below free space. Also, at $\epsilon=10^{-3.5}$, $d_0\epsilon = 0.015$, while the larger multi-cycle $S_{\mathrm{lin}}=0.5786$ arises from cumulative interference across cycles and $v$-dependent phases. In our two-branch loss test below we choose $\delta_{\mathrm{sq}}=0.6$, giving $S_{\mathrm{lin}}(\eta=1)=0.369$—which **generously favors** `2508.01621` over $d_0\epsilon=0.015$, making the loss collapse bound even stronger.)*

### 3.3 Exact Lab-Frame Loss No-Go Theorem & Collapse Table

In the lab frame, $\hat S(r)\hat D(\alpha_{\mathrm{sq}})\hat S^\dagger(r) = \hat D(\beta_{\mathrm{lab}})$ with $\mathrm{Re}(\beta_{\mathrm{lab}}) = e^{-r}\mathrm{Re}(\alpha_{\mathrm{sq}}) = \mathcal{O}(g/\omega)$ along the squeezed quadrature. Passing through loss $\mathcal{L}_\eta$ yields mean separation $\sqrt{2\eta}\,\beta_{\mathrm{lab}}$ and squeezed-quadrature standard deviation $\sqrt{(\eta e^{-2r} + 1-\eta)/2}$, so the **signal-to-noise ratio (effective coherent separation)** is
$$d_{\mathrm{eff}}(\eta, r) = \delta_{\mathrm{sq}}\sqrt{\frac{\eta}{\eta + (1-\eta)e^{2r}}} = d_0\,g\sqrt{\frac{\eta}{\eta e^{-2r} + (1-\eta)}} \;\xrightarrow{r\to\infty}\; d_0\,g\sqrt{\frac{\eta}{1-\eta}}.$$

Exact numerical loss sweep at fixed lossless squeezed-frame separation $\delta_{\mathrm{sq}}=0.6$ ($S_{\mathrm{lin}}(\eta=1)=0.369$):

| Case (squeezing, implied $g$) | Loss | $E_{\mathcal{N}}$ | $M_{\mathrm{CVQ}}$ ($<1$ ent.) | CHSH $|\langle\mathcal{B}\rangle|$ ($>2$ NL) | $B_{\sigma_z\text{-only}}$ ($\le 2$) |
|---|---:|---:|---:|---:|---:|
| $r=10.4$ ($90\ \mathrm{dB}$, $g\sim 10^{-8}$) | $0$ | $0.90577$ | $0.6588$ | $2.4904$ | $0.000$ |
| $r=10.4$ ($90\ \mathrm{dB}$, $g\sim 10^{-8}$) | $10^{-8}$ | $0.25688$ | $7.7725$ | $0.7251$ | $0.000$ |
| $r=10.4$ ($90\ \mathrm{dB}$, $g\sim 10^{-8}$) | **$10^{-6}$** | **$0.00000$** | **$712.03$** | **$0.0758$** | $0.000$ |
| $r=10.4$ ($90\ \mathrm{dB}$, $g\sim 10^{-8}$) | $1\%$ | $0.00000$ | $7.04\times 10^6$ | $0.0008$ | $0.000$ |
| $r=10.4$ ($90\ \mathrm{dB}$, $g\sim 10^{-8}$) | $5\%$ | $0.00000$ | $3.38\times 10^7$ | $0.0003$ | $0.000$ |
| $r=3.0$ ($26\ \mathrm{dB}$, $g\sim 1.6\times 10^{-5}$) | $1\%$ | $0.45008$ | $3.2771$ | $1.1166$ | $0.264$ |
| $r=3.0$ ($26\ \mathrm{dB}$, $g\sim 1.6\times 10^{-5}$) | $5\%$ | $0.16255$ | $13.222$ | $0.5559$ | $0.067$ |
| $r=2.0$ ($17\ \mathrm{dB}$, $g\sim 4.3\times 10^{-5}$) | $1\%$ | $0.78328$ | $1.0021$ | $2.0191$ | $0.709$ |
| $r=2.0$ ($17\ \mathrm{dB}$, $g\sim 4.3\times 10^{-5}$) | $5\%$ | $0.53304$ | $2.3066$ | $1.3303$ | $0.350$ |
| $r=1.0$ ($8.7\ \mathrm{dB}$, $g\sim 1.2\times 10^{-4}$) | $5\%$ | $0.82732$ | $0.8348$ | $2.2040$ | $0.798$ |
| $r=1.0$ ($8.7\ \mathrm{dB}$, $g\sim 1.2\times 10^{-4}$) | $10\%$ | $0.76050$ | $0.9940$ | $2.0114$ | $0.688$ |
| $r=0.0$ (coherent, $g\sim 3.2\times 10^{-4}$) | $5\%$ | $0.87221$ | $0.6759$ | $2.3928$ | $0.943$ |
| $r=0.0$ (coherent, $g\sim 3.2\times 10^{-4}$) | $10\%$ | $0.83846$ | $0.6929$ | $2.2985$ | $0.936$ |
| **Classical null** ($r=1, \eta=0.95$) | $5\%$ | **$0.00000$** | **$1.2624\ (\ge 1)$** | **$0.7983\ (\le 2)$** | $0.798$ |

The classical separable null control $\rho_{\mathrm{cl}} = \frac{1}{2}|0\rangle\langle 0|\otimes\mathcal{L}_\eta(|+b,r\rangle\langle +b,r|) + \frac{1}{2}|1\rangle\langle 1|\otimes\mathcal{L}_\eta(|-b,r\rangle\langle -b,r|)$ obeys all three separability bounds strictly. Notice the counterintuitive **squeezing fragility paradox**: at fixed lossless $\delta_{\mathrm{sq}}$, larger squeezing *dramatically weakens* loss tolerance because $\beta_{\mathrm{lab}}=e^{-r}\delta_{\mathrm{sq}}$ shrinks exponentially while vacuum noise injects $(1-\eta)/2$ directly into the squeezed quadrature.

### 3.4 Exact Two-Color Geometry of arXiv:2610.16077 ($1600\ \mathrm{nm}$ BSV, $I=3.5\times 10^{12}\ \mathrm{W/cm^2}$)

Using atomic-unit single-photon coupling $g(\omega) = \sqrt{2\pi\omega / V_{\mathrm{eff}}}$ with $V_{\mathrm{eff}} = \frac{\pi}{2} w_0^2 c\tau$, $\omega_{1600}=0.02848\ \mathrm{a.u.}$, $E_{1600,\mathrm{au}}=\sqrt{I/3.509445\times 10^{16}}=9.987\times 10^{-3}\ \mathrm{a.u.}$, and $\langle n\rangle = (E_{1600,\mathrm{au}}/2g)^2$:

| $w_0$ ($\mu$m) | $\tau$ (fs) | $V_{\mathrm{eff}}/\lambda^3$ | $g$ (a.u.) | $\langle n\rangle$ | $r_{\mathrm{BSV}}$ | $\epsilon(\eta=1)$ | $\epsilon(\eta=0.99)$ | $\epsilon(\eta=0.95)$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $2$ | $15$ | $6.90$ | $3.06\times 10^{-8}$ | $2.66\times 10^{10}$ | $12.69$ | $9.99\times 10^{-3}$ | $3.05\times 10^{-7}$ | $1.34\times 10^{-7}$ |
| $5$ | $15$ | $43.1$ | $1.23\times 10^{-8}$ | $1.66\times 10^{11}$ | $13.61$ | $9.99\times 10^{-3}$ | $1.22\times 10^{-7}$ | $5.34\times 10^{-8}$ |
| $5$ | $40$ | $115$ | $7.50\times 10^{-9}$ | $4.43\times 10^{11}$ | $14.10$ | $9.99\times 10^{-3}$ | $7.47\times 10^{-8}$ | $3.27\times 10^{-8}$ |
| $15$ | $15$ | $388$ | $4.08\times 10^{-9}$ | $1.49\times 10^{12}$ | $14.71$ | $9.99\times 10^{-3}$ | $4.06\times 10^{-8}$ | $1.78\times 10^{-8}$ |
| $30$ | $40$ | $4139$ | $1.25\times 10^{-9}$ | $1.59\times 10^{13}$ | $15.89$ | $9.99\times 10^{-3}$ | $1.24\times 10^{-8}$ | $5.45\times 10^{-9}$ |

Notice that $\epsilon_{\mathrm{lossless}} = e^{r_{\mathrm{BSV}}}g \approx E_{1600,\mathrm{au}}$ universally hides the tiny mode coupling $g$, whereas realistic $1\text{--}5\%$ loss collapses $\epsilon_{\mathrm{eff}}$ by **4.5–6.3 orders of magnitude**, well below `2508.01621`'s $\sim 10^{-4}\text{--}10^{-3.5}\ \mathrm{a.u.}$ threshold.

### 3.5 Feasibility Phase Diagram ($g_{\min}$ and $V_{\mathrm{eff}}/\lambda^3$ at $800\ \mathrm{nm}$)

For a pure effective two-branch state with coherent separation $d_{\mathrm{eff}}$ ($r=0,\eta=1$), the **Horodecki qubit–qubit ceiling** (allowing arbitrary unbounded optical observables) is $B_{\mathrm{Hor}} = 2\sqrt{2 - e^{-4 d_{\mathrm{eff}}^2}} > 2$ for all $d_{\mathrm{eff}}>0$; displaced-parity CHSH lies strictly below this ceiling (e.g., at $d_{\mathrm{eff}}=0.600$, displaced parity gives $2.4904$ vs Horodecki $2.6556$; at $d_{\mathrm{eff}}=0.300$, $2.2331$ vs $2.2824$), approaching it as $d_{\mathrm{eff}}\to 0$ (both $2.0012$ at $d_{\mathrm{eff}}=0.017$). Numerical displaced-parity thresholds on the unclamped logarithmic grid `geomspace(0.003, 1.2, 50)` are $d_{\mathrm{eff}}(E_{\mathcal{N}}\ge 0.10) = 0.039$, $d_{\mathrm{eff}}(\mathrm{CHSH}>2.001) = 0.017$, and $d_{\mathrm{eff}}(\mathrm{CHSH}\ge 2.05) = 0.118$. Converting via $g_{\min} = d_{\mathrm{eff}} / (d_0 \sqrt{\eta/(1-\eta)})$ and $V_{\mathrm{eff}}/\lambda^3 = (2\pi\omega_{800}/g^2)/\lambda_{800}^3$ ($\omega_{800}=0.057\ \mathrm{a.u.}$, $\lambda_{800}=15\,117.8\,a_0$):

| Loss ($1-\eta$) | Max boost $\sqrt{\eta/(1-\eta)}$ (dB) | $r_{90\%}$ | $g_{\min}(E_{\mathcal{N}}\ge 0.10)$ | $V_{\mathrm{eff}}/\lambda^3$ | $g_{\min}(\mathrm{CHSH}\ge 2.05)$ | $V_{\mathrm{eff}}/\lambda^3$ | $g_{\min}^{\mathrm{coh}}(E_{\mathcal{N}}\ge 0.10)$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| $0.01\%$ | $99.99\times\ (40.0\ \mathrm{dB})$ | $5.70$ | $8.27\times 10^{-6}$ | $1.52\times 10^{-3}$ | $2.48\times 10^{-5}$ | $1.68\times 10^{-4}$ | $8.27\times 10^{-4}$ |
| $0.10\%$ | $31.61\times\ (30.0\ \mathrm{dB})$ | $4.55$ | $2.61\times 10^{-5}$ | $1.52\times 10^{-4}$ | $7.86\times 10^{-5}$ | $1.68\times 10^{-5}$ | $8.27\times 10^{-4}$ |
| $1.00\%$ | $9.95\times\ (20.0\ \mathrm{dB})$ | $3.40$ | $8.31\times 10^{-5}$ | $1.50\times 10^{-5}$ | $2.50\times 10^{-4}$ | $1.66\times 10^{-6}$ | $8.31\times 10^{-4}$ |
| $5.00\%$ | $4.36\times\ (12.8\ \mathrm{dB})$ | $2.57$ | $1.90\times 10^{-4}$ | $2.88\times 10^{-6}$ | $5.70\times 10^{-4}$ | $3.19\times 10^{-7}$ | $8.48\times 10^{-4}$ |
| $10.0\%$ | $3.00\times\ (9.5\ \mathrm{dB})$ | $2.20$ | $2.75\times 10^{-4}$ | $1.37\times 10^{-6}$ | $8.28\times 10^{-4}$ | $1.51\times 10^{-7}$ | $8.71\times 10^{-4}$ |
| $30.0\%$ | $1.53\times\ (3.7\ \mathrm{dB})$ | $1.52$ | $5.41\times 10^{-4}$ | $3.54\times 10^{-7}$ | $1.63\times 10^{-3}$ | $3.92\times 10^{-8}$ | $9.88\times 10^{-4}$ |
| $50.0\%$ | $1.00\times\ (0.0\ \mathrm{dB})$ | $1.10$ | $8.26\times 10^{-4}$ | $1.52\times 10^{-7}$ | $2.48\times 10^{-3}$ | $1.68\times 10^{-8}$ | $1.17\times 10^{-3}$ |

Even at $0.01\%$ loss, optimal squeezing caps out at $40\ \mathrm{dB}$ ($r_{90\%}=5.7$) and still demands $V_{\mathrm{eff}}/\lambda^3 \le 1.52\times 10^{-3}$—over **$4500\times$ smaller** than tightly focused free-space $w_0=2\ \mu\mathrm{m}$ ($6.90$).

---

## 4. Part 2 — Exact Non-SFA 1D Soft-Core Atom + Quantized Single-Mode TDSE (`tdse_single_mode.py`)

To verify light–matter entanglement transfer *without* the strong-field approximation, we integrate the full joint atom–field Hamiltonian
$$H(t) = \frac{p^2}{2} - \frac{1}{\sqrt{x^2 + 2}} + \omega a^\dagger a + g_0 f(t)\,x\,(a + a^\dagger)$$
with smooth $\sin^2$ pulse envelope $f(t)$ on a 1D spatial grid coupled to a truncated photon Fock space using Strang-split FFT + exact diagonalized coupling (`E_g = -0.4999999395 a.u.`, $10$ bound states $E_k<0$: $[-0.5000, -0.2329, -0.1338, -0.0848, -0.0589, -0.0428, -0.0323, -0.0230, -0.0137, -0.0008]$). Crucially, **all $10$ bound eigenstates ($E_k < 0$) are projected out** to isolate the true continuum $\psi_{\mathrm{cont}}(x,n)$ ($E\ge 0$), separating true ionization $P_{\mathrm{ion}}$ from excited bound-state population $P_{\mathrm{exc}}$. We compare four initial states at equal mean photon number $\bar n \approx 2.0$ (`coherent`, `displaced_sq`, `squeezed_vac`, `fock`):

### 4.1 Single-Photon ($\omega=0.75 > I_p, g_0=0.04, T=24, N_x=256, L_x=80, n_{\max}=18$) and Two-Photon ($\omega=0.35 < I_p, g_0=0.06, T=36, N_x=512, L_x=180, n_{\max}=22$) Regimes

| Regime / State | $P_{\mathrm{ion}}$ ($E\ge 0$) | $P_{\mathrm{exc}}$ | $g^{(2)}_g$ | $\langle n\rangle_{\mathrm{ion}}$ | $g^{(2)}_{\mathrm{ion}}$ | $S_{\mathrm{vN}}$ | $E_{\mathcal{N}}(g,c)$ [$\eta=1, 0.9, 0.5$] | $E_{\mathcal{N}}(p_+,p_-)$ [$\eta=1$] | $w_{gc}$ / $w_{\pm}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **1-ph** `coherent` | $0.00893$ | $0.00404$ | $1.000$ | $1.977$ | $1.002$ | $0.0004$ | $0.0031,\ 0.0030,\ 0.0022$ | $0.1148$ | $0.996 / 1.000$ |
| **1-ph** `displaced_sq` | $0.00882$ | $0.00401$ | $1.497$ | $2.929$ | $1.797$ | $0.0538$ | $0.1770,\ 0.0849,\ 0.0235$ | $0.2868$ | $0.996 / 0.996$ |
| **1-ph** `squeezed_vac` | $0.00839$ | $0.00400$ | $3.225$ | $6.049$ | $1.357$ | **$0.0946$** | **$0.2375,\ 0.0920,\ 0.0232$** | **$0.4106$** | $0.996 / 0.986$ |
| **1-ph** `fock` ($n=2$) | $0.00899$ | $0.00412$ | $0.500$ | $1.001$ | **$0.008$** | **$0.0962$** | **$0.2493,\ 0.0967,\ 0.0188$** | $0.1707$ | $0.996 / 0.998$ |
| **2-ph** `coherent` | $0.34186$ | $0.37961$ | $1.774$ | $2.100$ | $1.124$ | $0.8213$ | $0.5577,\ 0.5132,\ 0.3220$ | $0.8908$ | $0.520 / 0.917$ |
| **2-ph** `displaced_sq` | $0.33683$ | $0.37077$ | $1.828$ | $3.515$ | $1.887$ | $1.0285$ | $0.6761,\ 0.5720,\ 0.3065$ | $0.9157$ | $0.510 / 0.869$ |
| **2-ph** `squeezed_vac` | $0.25724$ | $0.14909$ | **$20.788$** | $6.316$ | $1.340$ | **$1.7222$** | **$0.7764,\ 0.6456,\ 0.3604$** | **$0.9994$** | $0.698 / 0.754$ |
| **2-ph** `fock` ($n=2$) | $0.39672$ | $0.49662$ | $0.502$ | $1.980$ | $1.154$ | $1.6792$ | $0.7395,\ 0.7183,\ 0.3453$ | $0.9714$ | $0.326 / 0.864$ |

*(In the 2-photon run at $N_x=512, L_x=180$, `edge_pop` drops to $1.0\times 10^{-4}\text{--}7.7\times 10^{-4}$ and `top_fock_pop` is $1.2\times 10^{-7}\text{--}2.5\times 10^{-4}$; in the 1-photon run, `edge_pop` is $\sim 10^{-7}$. Notice how cleanly projecting out $E_k<0$ isolates true single-photon subtraction for Fock $|2\rangle$: $\langle n\rangle_{\mathrm{ion}}=1.001$ and $g^{(2)}_{\mathrm{ion}}=0.008\approx 0$!)*

**Physical mechanism:** Because single-photon ionization removes one photon from the mode, a coherent state $|\alpha\rangle$ is an eigenstate of $\hat a$ and therefore remains nearly *factorized* ($S_{\mathrm{vN}}=0.00044$); non-classical states (`squeezed_vac`, `fock`) undergo dramatic Bayesian conditioning upon ionization ($\langle n\rangle_{\mathrm{ion}}=6.049$ vs $1.889$ bound for squeezed vacuum, $\langle n\rangle_{\mathrm{ion}}=1.001$ with $g^{(2)}_{\mathrm{ion}}=0.008$ for Fock $|2\rangle$), creating genuine ground–continuum and parity-resolved light–matter entanglement.

### 4.2 Coupling-Strength Scaling (`omega=0.75, n_bar=2.0, T=24`)

| $g_0$ | `coherent` $P_{\mathrm{ion}}$ / $S_{\mathrm{vN}}$ / $E_{\mathcal{N}}(g,c)$ [$\eta=1$] | `squeezed_vac` $P_{\mathrm{ion}}$ / $S_{\mathrm{vN}}$ / $E_{\mathcal{N}}(g,c)$ [$\eta=1, 0.5$] |
|---:|---:|---:|
| $0.005$ | $1.2\times 10^{-4}$ / $9.1\times 10^{-7}$ / $1.4\times 10^{-5}$ | $1.2\times 10^{-4}$ / $2.73\times 10^{-3}$ / $0.0314,\ 0.00036$ |
| $0.010$ | $5.0\times 10^{-4}$ / $4.6\times 10^{-6}$ / $2.0\times 10^{-5}$ | $4.9\times 10^{-4}$ / $9.28\times 10^{-3}$ / $0.0622,\ 0.00143$ |
| $0.020$ | $2.06\times 10^{-3}$ / $3.5\times 10^{-5}$ / $2.8\times 10^{-4}$ | $1.98\times 10^{-3}$ / $0.0304$ / $0.1226,\ 0.00575$ |
| $0.040$ | $0.00893$ / $4.4\times 10^{-4}$ / $0.00314$ | $0.00839$ / $0.0946$ / $0.2375,\ 0.02322$ |
| $0.080$ | $0.04338$ / $9.8\times 10^{-3}$ / $0.03832$ | $0.03959$ / $0.2924$ / $0.4225,\ 0.08645$ |

*(Note: at $g_0=0.005\text{--}0.04$, this is still cavity/nanophotonic coupling—$10^4\times$ larger than free-space `2610.16077`—confirming Part 1's coupling conclusion from a completely independent non-SFA calculation.)*

### 4.3 TDSE Convergence (`squeezed_vac, omega=0.75, n_bar=2.0, g0=0.04, T=24`)

| $(N_x, L_x, \Delta t, n_{\max})$ | $P_{\mathrm{ion}}$ ($E\ge 0$) | $S_{\mathrm{vN}}$ | $E_{\mathcal{N}}(g,c)$ [$\eta=1$] | `edge_pop` | `top_fock_pop` |
|---|---:|---:|---:|---:|---:|
| $(128, 60, 0.16, 12)$ | $0.0081206$ | $0.0911460$ | $0.2346651$ | $6.2\times 10^{-6}$ | $5.1\times 10^{-2}$ |
| $(192, 70, 0.12, 15)$ | $0.0094134$ | $0.1052480$ | $0.2485526$ | $8.2\times 10^{-7}$ | $2.0\times 10^{-2}$ |
| $(256, 80, 0.08, 18)$ | $0.0083871$ | $0.0946377$ | $0.2375118$ | $1.1\times 10^{-7}$ | $1.1\times 10^{-2}$ |
| $(384, 100, 0.05, 24)$ | $0.0089166$ | $0.0943512$ | $0.2444543$ | $1.2\times 10^{-8}$ | $2.7\times 10^{-3}$ |
| $(384, 100, 0.05, 30)$ | $0.0089493$ | $0.0937350$ | $0.2449004$ | $1.2\times 10^{-8}$ | $6.9\times 10^{-4}$ |

---

## 5. Part 3 — Constructive, Loss-Tolerant Protocol: Weak TMSV & SPDC Biphoton Photoionization (`tmsv_biphoton_protocol.py`)

When the ionizing signal photon is correlated/entangled with a separate **unabsorbed idler mode** $i$, single-photon photoionization transfers entanglement directly into the `(matter, idler)` pair without needing macroscopic squeezing or $g_0 \sim 10^{-2}\ \mathrm{a.u.}$

### 5.1 Unconditional Weak-TMSV Single-Photon Photoionization

Using $|g\rangle|n\rangle_s \to \cos(\theta\sqrt{n})|g\rangle|n\rangle_s + \sin(\theta\sqrt{n})|\mathrm{ion}\rangle|n-1\rangle_s$ ($\sin^2\theta=p_1$), tracing out the spent signal mode $s$, and applying exact Fock-space Kraus loss $\mathcal{L}_{\eta_i}$ on the idler ($N_{\max}=12$):

| $p_1$ | $\lambda$ | $\eta_i$ | $E_{\mathcal{N}}$ | $E_{\mathcal{N}}^{\mathrm{cl}}$ (thermal-pair) | $P_{\mathrm{ion}}$ | $P(\mathrm{click}|\mathrm{ion})$ | $P(\mathrm{click}|g)$ | Contrast |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $0.05$ | $0.05$ | $0.40$ | $0.01885$ | $3.2\times 10^{-16}$ | $1.25\times 10^{-4}$ | $0.4012$ | $0.00095$ | **$422\times$** |
| $0.05$ | $0.15$ | $0.10$ | $0.02632$ | $3.2\times 10^{-16}$ | $1.15\times 10^{-3}$ | $0.1041$ | $0.00218$ | $47.7\times$ |
| $0.25$ | $0.30$ | $1.00$ | $0.29566$ | $0.0$ | $2.43\times 10^{-2}$ | $1.0000$ | $0.06734$ | $14.8\times$ |
| $0.25$ | $0.30$ | $0.40$ | **$0.20309$** | $0.0$ | $2.43\times 10^{-2}$ | $0.4406$ | $0.02803$ | $15.7\times$ |
| $0.25$ | $0.30$ | $0.10$ | **$0.10018$** | $0.0$ | $2.43\times 10^{-2}$ | $0.1158$ | $0.00715$ | $16.2\times$ |
| $0.50$ | $0.50$ | $0.40$ | $0.38112$ | $3.2\times 10^{-16}$ | $0.1464$ | $0.5038$ | $0.05140$ | $9.8\times$ |

### 5.2 Exact Multipair Polarization-Entangled SPDC Biphoton Photoionization

Input state $|\mathrm{SPDC}(\lambda)\rangle \propto \sum_{n_H+n_V\le N_{\mathrm{pair}}} \lambda^{n_H+n_V}|n_H,n_V\rangle_s|n_V,n_H\rangle_i$, where each signal $H/V$ (converted to circular $\sigma_\pm$) photon drives polarization-selective single-photon ionization into orthogonal matter states $|+\rangle,|-\rangle$ with probability $q_s = \eta_s p_1$. *(Level-scheme note: alkalis have $S=1/2, m_J=\pm 1/2$ ground states rather than $m_J=0$; from a closed-shell $^1S_0$ ($J=0$) ground state such as He/Xe/Sr/Yb, single-photon ionization to a $^2S_{1/2}$ ion core places $\Delta m_\ell=\pm 1$ into the escaping photoelectron, leaving the ion unentangled unless either the ion core carries $J>0$—e.g., $\mathrm{Xe}^+\ ^2P_{3/2,1/2}$ with electron detection—or a two-step resonant excitation–ionization scheme maps the photon polarization onto a long-lived ion Zeeman/hyperfine qubit.)* We compute the **exact coherent trace** over all unobserved Fock residual numbers `(rsH, rsV, riH, riV, kiH+kiV)` (conservative for destructive threshold detectors), post-selected on 1 matter outcome and 1 idler threshold click, including single-qubit matter depolarization visibility $V_{\mathrm{pol}}$, idler dark counts $p_d$, and (in the window scan) ion dark count $p_{dm}=10^{-6}$. Normalization check: `max|p_total_check - 1| = 2.22e-15`.

**Multipair cutoff convergence** — moderate $\lambda=0.20$ ($\eta_i=0.10, \eta_s=0.50, p_1=0.01, p_d=10^{-5}, V_{\mathrm{pol}}=0.96$):

| $N_{\mathrm{pair}}$ | $P_{\mathrm{coinc}}$ | $F_{\Psi^+}$ | Concurrence $C$ | $E_{\mathcal{N}}$ | Horodecki CHSH $|\langle\mathcal{B}\rangle|$ |
|---:|---:|---:|---:|---:|---:|
| $1$ | $3.7043\times 10^{-5}$ | $0.969870$ | $0.939741$ | $0.955864$ | $2.714801$ |
| $2$ | $4.5098\times 10^{-5}$ | $0.924586$ | $0.849172$ | $0.886879$ | $2.546983$ |
| $3$ | $4.6004\times 10^{-5}$ | $0.918836$ | $0.837672$ | $0.877880$ | $2.525781$ |
| $4$ | $4.6079\times 10^{-5}$ | $0.918298$ | $0.836596$ | $0.877034$ | $2.523805$ |

High-$\lambda$ convergence check ($\lambda=0.45, \eta_i=0.10, \eta_s=0.50, p_1=10^{-3}, p_d=10^{-5}, p_{dm}=10^{-6}, V_{\mathrm{pol}}=0.95$): $N_{\mathrm{pair}}=3,4,5,6 \implies \mathrm{CHSH} = 2.029820,\ 1.966084,\ 1.943181,\ 1.935557$ (`0.39%` difference between $N_{\mathrm{pair}}=5$ and $6$).

**Realistic loss & squeezing sweep** ($\eta_s=0.50, p_1=10^{-3}, p_d=10^{-5}, p_{dm}=0, V_{\mathrm{pol}}=0.95, N_{\mathrm{pair}}=5$):

| $\eta_i$ | $\lambda$ | $P_{\mathrm{coinc}}$ | Rate at $100\ \mathrm{MHz}$ | $F_{\Psi^+}$ | Concurrence $C$ | $E_{\mathcal{N}}$ | CHSH $|\langle\mathcal{B}\rangle|$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| $0.50$ | $0.05$ | $1.26\times 10^{-6}$ | $126\ \mathrm{Hz}$ | $0.9595$ | $0.9191$ | $0.9404$ | $2.6769$ |
| $0.50$ | $0.20$ | $2.16\times 10^{-5}$ | $2.16\ \mathrm{kHz}$ | $0.9172$ | $0.8344$ | $0.8753$ | $2.5340$ |
| $0.50$ | $0.35$ | $7.74\times 10^{-5}$ | $7.74\ \mathrm{kHz}$ | $0.8357$ | $0.6714$ | $0.7411$ | $2.2645$ |
| $0.10$ | $0.05$ | $2.52\times 10^{-7}$ | $25.2\ \mathrm{Hz}$ | $0.9589$ | $0.9179$ | $0.9395$ | **$2.6738$** |
| $0.10$ | $0.10$ | $1.04\times 10^{-6}$ | $104\ \mathrm{Hz}$ | $0.9489$ | $0.8977$ | $0.9243$ | **$2.6364$** |
| $0.10$ | $0.35$ | $1.88\times 10^{-5}$ | $1.88\ \mathrm{kHz}$ | $0.8250$ | $0.6500$ | $0.7224$ | $2.1786$ |
| $0.02$ | $0.10$ | $2.08\times 10^{-7}$ | $20.8\ \mathrm{Hz}$ | $0.9480$ | $0.8959$ | $0.9229$ | $2.6324$ |
| **$0.005$** | **$0.10$** | $5.22\times 10^{-8}$ | $5.2\ \mathrm{Hz}$ | **$0.9459$** | **$0.8917$** | **$0.9197$** | **$2.6243$** |
| $0.005$ | $0.35$ | $9.88\times 10^{-7}$ | $98.8\ \mathrm{Hz}$ | $0.8214$ | $0.6427$ | $0.7161$ | $2.1553$ |
| **Classical dephased null** | $0.10$ ($\eta_i=0.20$) | $2.06\times 10^{-6}$ | — | $0.4961$ | **$0.0000$** | **$0.0000$** | **$1.9685\ (\le 2)$** |

**Analytical check:** The simple visibility estimate $V_{\mathrm{ana}} = V_{\mathrm{pol}}/(1 + 2p_d/\eta_i + 2\lambda^2)$ gives $2\sqrt{2}V_{\mathrm{ana}} = 2.6338$ at $(\lambda=0.10, \eta_i=0.10, p_d=10^{-5}, V_{\mathrm{pol}}=0.95)$ vs the exact multipair result **$2.6365$** (`N_pair=3`, `2.6364` at `N_pair=5`).

**Operating windows for CHSH $> 2$** ($V_{\mathrm{pol}}=0.95, \eta_s=0.50, p_1=10^{-3}, p_{dm}=10^{-6}, N_{\mathrm{pair}}=5$, scanned on $\lambda\in[10^{-5}, 0.55]$):

| $p_d$ | $\eta_i=0.50$ | $\eta_i=0.10$ | $\eta_i=0.02$ |
|---:|---:|---:|---:|
| $10^{-6}$ | $[1.09\times 10^{-4},\ 0.464]$ | $[2.55\times 10^{-4},\ 0.391]$ | $[5.99\times 10^{-4},\ 0.391]$ |
| $10^{-5}$ | $[3.59\times 10^{-4},\ 0.464]$ | $[8.43\times 10^{-4},\ 0.391]$ | $[1.98\times 10^{-3},\ 0.391]$ |
| $10^{-4}$ | $[1.19\times 10^{-3},\ 0.464]$ | $[2.78\times 10^{-3},\ 0.391]$ | $[5.50\times 10^{-3},\ 0.391]$ |

### 5.3 Crucial Measurement & Loophole Requirements

1. **Rotated-basis matter readout is mandatory:** Static coincidence counting in $\{|+\rangle,|-\rangle\}\otimes\{|H\rangle,|V\rangle\}$ measures $\sigma_z$ only and cannot distinguish $|\Psi^+\rangle$ from the classical mixture $\frac{1}{2}|+V\rangle\langle +V|+\frac{1}{2}|-H\rangle\langle -H|$ (yielding $|\langle\mathcal{B}\rangle|\le 2$). A genuine light–matter CHSH violation (or $M_{\mathrm{CVQ}}<1$ in Part 1) requires coherent single-qubit rotations ($\sigma_x, \sigma_y$) on the **matter** degree of freedom prior to detection—e.g., mapping $|\pm\rangle$ onto long-lived Zeeman/hyperfine sublevels of a trapped/cold residual **ion** via Raman/microwave pulses followed by state-selective fluorescence readout.
2. **Post-selection vs loophole-free Bell test:** The SPDC protocol post-selects on coincidences (detecting $P_{\mathrm{coinc}}\sim 10^{-8}\text{--}10^{-5}$), so it is subject to the detection loophole unless combined with high heralding/collection efficiency; it constitutes a *measurable* entanglement / post-selected Bell violation (analogous to standard photonic Bell tests), not yet a loophole-free one.
3. **Single-atom vs gas-jet assumption & ionization energy:** The `spdc_biphoton_photoion` model treats a single atom/ion pair with $p_1=10^{-3}$; in a dilute atomic target, multi-atom background ionizations add accidental coincidences scaling with atom density. Moreover, VUV/UV single-photon ionization requires frequency-converted (or noble-gas/low-$I_p$ alkali, e.g., Cs $I_p=3.89\ \mathrm{eV}$, $\lambda<318\ \mathrm{nm}$; or two-step resonant excitation–ionization) entangled photon pairs, and $V_{\mathrm{pol}}$ absorbs any spin-orbit mixing, recoil entanglement with the escaping electron, or polarization aberration.

---

## 6. Weakest Steps, Assumptions, and Explicit Limitations

1. **Two-branch idealization & saddle-point approximation in Part 1:** `benchmark_2508_Slin` uses real-time short-trajectory saddle points rather than full complex-time Coulomb-corrected dATI, and `loss_sweep` models the field as a two-branch cat state at $\delta_{\mathrm{sq}}=0.6$ ($S_{\mathrm{lin}}(\eta=1)=0.369$). Because $d_0\epsilon = 0.015 \ll 0.6$ at $\epsilon=10^{-3.5}$, our loss-collapse threshold is *conservative* (generously favors `2508.01621`); full continuous-momentum lossy dATI could degrade even faster, though we have not simulated it explicitly.
2. **Static `M_CVQ` & displaced-parity measurement overhead:** Both $M_{\mathrm{CVQ}}$ and light–matter CHSH in Part 1 assume unit-efficiency homodyne / PNR displaced-parity readout plus rotated-basis electron readout; detector inefficiency folds directly into $\eta$ and tightens $V_{\mathrm{eff}}/\lambda^3$ further.
3. **1D soft-core TDSE in Part 2:** The 1D model captures exact non-SFA true-continuum ($E\ge 0$, all $10$ bound states projected out) dynamics and photon-number conditioning (`edge_pop` $\le 7.7\times 10^{-4}$ at $N_x=512, L_x=180$ in the 2-ph run), but excludes 3D angular momentum/magnetic-sublevel structure, ponderomotive spatial gradients, and multi-electron correlations.
4. **Parameterized `V_pol` and `p_1` in Part 3:** We do not compute ab initio photoionization spin-transfer fidelities $V_{\mathrm{pol}}$ for a specific species (e.g., Cs/Rb/He/Xe), nor do we explicitly model frequency-entanglement recoil tracing over the undetected photoelectron continuum momentum—both reduce $V_{\mathrm{pol}}$ and must be evaluated for a concrete experimental level scheme. Also `spdc_sweep` sets $p_{dm}=0$ whereas `spdc_chsh_windows` sets $p_{dm}=10^{-6}$.
5. **Single-mode assumption:** Free-space BSV and SPDC sources are generally multimode; Schmidt mode number $K_{\mathrm{eff}} > 1$ reduces effective single-mode $g$ or heralding visibility further (note `2610.16077` reports $K_{\mathrm{eff}}=1.02$).

---

## 7. Reproducible Commands & File Manifest

All scripts run single-threaded (`OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1`, `<4 GB` RAM):

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-004000/dati_squeezed_loss.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-004000/tdse_single_mode.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-004000/tmsv_biphoton_protocol.py
```

- Code: `dati_squeezed_loss.py` (~1m29s), `tdse_single_mode.py` (~7s), `tmsv_biphoton_protocol.py` (~1s)
- Data: `data/dati_squeezed_loss.json`, `data/tdse_single_mode.json`, `data/tmsv_biphoton_protocol.json`
- Report: `solution.md`, `result.json`
