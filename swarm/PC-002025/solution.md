# PC-002025: Pairing Pressure and Gap Beyond the Leading Hierarchy in High-Isospin QCD

## 1. Summary & Main Findings

At $T = 0$, $\mu_B = 0$, and $\mu_u = -\mu_d = \mu \equiv \mu_I^{\rm NPLQCD}/2 \equiv \mu_I^{\rm RJB}$ (so $P_{\rm SB} = \mu^4/(2\pi^2) = (\mu_I^{\rm NPLQCD})^4/(32\pi^2)$, $N_c = 3$, $N_f = 2$ filled Fermi seas, color-singlet $\bar{q}q$ Casimir $C_F = (N_c^2 - 1)/(2N_c) = 4/3$, Debye mass $m_D^2 = N_f g^2 \mu^2 / (2\pi^2)$), we address the scale-hierarchy and perturbative-audit questions of `PC-002025` through four reproducible calculations:

1. **Exact 2PI resolution of the $\pm g/6$ sign conflict** between Fujimoto (`arXiv:2312.11443`, PRD 109, 054035, Eq. (92); cited in NPLQCD `arXiv:2406.09273`, PRL 134, 011903, Eq. (9)) and Fujimoto (`arXiv:2508.19728`, Eq. (143)):
   - In the exact 2PI Cornwall–Jackiw–Tomboulis (CJT) functional, the normal self-energy backreaction $\delta A = \Sigma^+(\Delta) - \Sigma^+(0)$ cancels the positive $\mathcal{O}(\bar{g}^2 \ln^2(M/\Delta))$ term that appears when $A$ is held fixed, yielding
     $$\delta P = \frac{N_c}{2\pi^2}\mu^2 \Delta_*^2\left(1 - \frac{g}{6} + \mathcal{O}(g^2)\right) = \frac{N_c}{2\pi^2}\mu^2 \Delta_{\rm pole}^2\left(1 + \frac{g}{6} + \mathcal{O}(g^2)\right)$$
     in the pure Son-log limit (where $\Delta_{\rm pole} = Z(\Delta_{\rm pole})\Delta_*$, $\Delta_* \equiv \Delta(0,\mu)$). Thus **$-g/6$ (`2508.19728` Eq. (143)) holds for the unrenormalized gap $\Delta_*$**, whereas **$+g/6$ holds only in terms of the physical pole gap $\Delta_{\rm pole}$** (and in the full frequency-dependent 1D HDL Eliashberg solution, $\delta P/\delta P_{\rm BCS}(\Delta_{\rm pole}) \approx 1.02\text{--}1.05$ across $g \in [0.15, 2.20]$).
   - We also note a typographical error in `2508.19728` Eq. (142): $67/3 + (11/3)\beta_0 + 0.224 N_f = 58.23$ for $N_f=2$ ($\beta_0 = 11 - 2N_f/3$), whereas the massless NNLO constant verified directly from Kurkela–Romatschke–Vuorinen (`arXiv:0912.1856`) and `2312.11443` Eq. (11) is $18 - 0.99793 N_f = 16.0041$ at $\bar{\Lambda}=2\mu$ (matching $10.374 - 0.536 N_f + \beta_0 \ln 2 = 16.0024$).

2. **Exact sharp three-momentum cutoff and $\overline{\rm MS}$ audit of Geißel, Gorda, & Braun (`arXiv:2403.18010`, Eqs. (4), (52)–(54), Table 1) and Rehberg-Juditzky, Geißel, & Braun (`arXiv:2610.25882`, Eqs. (14), (40)–(42)):**
   - Explicit $24\times 24$ (color$\times$flavor$\times$Dirac) matrix traces verify the exact integrand structure of `2403.18010` Eq. (52) and `2610.25882` Eq. (40), and show a factor-of-$N_f$ ($=2$) omission between Line 2 and Line 3 of `2403.18010` Eq. (52) (`Line 2 / Line 3 = 2.000000`) and between Eq. (40) (which includes $N_f=2$, confirmed by exact Feynman-gauge RG cancellation with $Z_\psi$) and Eq. (42) of `2610.25882`. In `2610.25882` Eq. (41), the explicit $N_f = 2$ on the LHS cancels the algebraic factor $1/2$ on the RHS, while the denominator contains an extra `2` (`2 h_\pm^2 \Delta_\pi^2 2 P_+ P_-`), and the Table 1 caption prints `$\mu_0/m_\pi \approx 7\text{ GeV}$` (`7` is dimensionless, $\mu_0 \approx 0.977\text{ GeV} = \mu_I^{\rm NPLQCD}/2$).
   - Evaluating Eq. (52) of `2403.18010` directly with **the same sharp three-momentum cutoff $|\mathbf{p}|<\Lambda, |\mathbf{q}|<\Lambda$** ($P_0, Q_0 \in (-\infty, \infty)$) and fitting the exact 12-parameter ansatz Eq. (54) across $\bar{\Lambda} \in \{10, 20, 40, 80\}$ and $|\bar{\Delta}| \in \{0.005, 0.01, 0.02, 0.05, 0.10\}$ (`max_fit_err = 5.7e-8`) gives:
     - **Cutoff-normalization-invariant coefficient $c_{2,3}$:** Because $c_{2,1}\ln\bar{\chi} + c_{2,3}\ln\bar{\chi}\ln\bar{\Lambda}$ shifts $c_{2,1} \to c_{2,1} + c_{2,3}\ln\alpha$ under $\Lambda \to \alpha\Lambda$, $c_{2,1}$ depends on cutoff normalization (and in $\overline{\rm MS}$ on $\mu_{\rm ren}$), whereas **$c_{2,3}$ is strictly invariant under $\Lambda \to \alpha\Lambda$** and universal across sharp 3D ($|\mathbf{q}|<\Lambda$ or $|\mathbf{p}-\mathbf{q}|<\Lambda$), sharp 4D ($|Q|<\Lambda$), and $\overline{\rm MS}$ ($\mu_{\rm ren}=\Lambda$) regulators:
       $$c_{2,3}^{\rm exact} = -\frac{2}{(16\pi^2)^2} = -8.020\times 10^{-5} \quad (\text{12-term sharp-3D fit: } -8.018\times 10^{-5}).$$
       This is **$21.2\times$ smaller** than `2403.18010` Table 1's $c_{2,3} = -0.0017(1)$ (and $10.6\times$ smaller even if restoring the omitted $N_f = 2$ factor).
     - **Sharp-3D-cutoff $c_{2,1}$ and remaining Table 1 coefficients:** At $\bar{\Lambda} = \Lambda/\mu$, our sharp-3D-cutoff fit gives $c_{2,1}^{\rm 3D,lit} = -4.008\times 10^{-5}$ (analytic $-1/(16\pi^2)^2 = -4.010\times 10^{-5}$) for literal Eq. (52) and $c_{2,1}^{\rm 3D,vacsub} = -8.016\times 10^{-5}$ (analytic $-2/(16\pi^2)^2$) when vacuum tadpoles are dropped, with $c_{1,0} = +4.91\times 10^{-5}$, $c_{2,0} = -5.01\times 10^{-4}$, $c_{2,2} = +2.64\times 10^{-4}$ — all $900\text{--}1700\times$ smaller than Table 1 (`+0.0442, -0.816, +0.450`), while shifting $c_{2,1}^{\rm 3D}$ to $+0.0026$ using the true $c_{2,3}$ would require an unphysical rescaling $\alpha = e^{-32.9} \approx 5\times 10^{-15}$. Thus our sharp-3D-cutoff evaluation of Eq. (52) does not reproduce Table 1 of `2403.18010`; moreover, because $c_{2,3} \neq 0$ in Feynman gauge reflects uncancelled quark wavefunction renormalization $Z_\psi$ without the omitted anomalous–anomalous ($V_\psi W_\psi$) diagram, neither the published $c_{2,1}$ nor an isolated single-diagram $c_{2,1}^{\rm 3D}$ is scheme/normalization-independent on its own.

3. **Complete 6-function $(A_+, A_-, \xi_+, \xi_-, \Delta_+, \Delta_-)$ covariant Landau-gauge HDL 2PI CJT Eliashberg solution** relaxing $\mu \gg m_D \gg \Delta$, now including the exact spatial self-energy $\Sigma_v$ ($v_F = \partial\xi_+/\partial k \neq 1$), separate particle/antiparticle sectors, exact off-FS $P_L^{0i}$ kernels, and an $O(4)$-invariant radial UV regulator $W_\Lambda(K) = [1 + (K/\Lambda)^p]^{-1}$:
   - **UV-cutoff independence & exact 2PI stationarity verified:** Fixing the antiparticle sign of $P_L^{0i}$, solving all six coupled self-energies $(A_\pm, \xi_\pm, \Delta_\pm)$ at fixed bare chemical potential $\mu_{\rm bare}$ (centered so $k_F = \mu$ identically in normal and gapped states), and regulating UV momenta $O(4)$-symmetrically restores vacuum Landau-gauge $Z_2(\mu=0, m_D=0) = 1$ to $0.04\%$, achieves exact 2PI stationarity $|P_{\rm full} - P_{\rm stat}|/P_{\rm SB} \approx 3\times 10^{-11}$, and renders $\delta P/P_{\rm SB}$ **strictly positive and UV-cutoff-independent**: at $g = 2.0$, $\delta P/P_{\rm SB} = +0.01616, +0.01668, +0.01691, +0.01687, +0.01688$ across $\Lambda/\mu = 6, 10, 20, 30, 60$ ($\le 0.24\%$ variation over $\Lambda = 20\text{--}60\mu$), `+0.01697 / +0.01691 / +0.01677` for $p = 6, 8, 12$, and converges within $-0.82\%$ in $\delta P/P_{\rm SB}$ (`-0.65%` in $\Delta_{\rm pole}$, `-0.02%` in $v_F$) across four grids up to $(68, 48, 80, 64)$.
   - **Weak-coupling validation:** Cancellation-free difference iteration validates the 6-function solver down to $g = 0.5$ ($\Delta_*/\mu = 1.734\times 10^{-8}$, $v_F = 0.9826$, $v_F\,\delta P/\delta P_{\rm BCS}(\Delta_*) = 0.9367$ vs $1 - g/6 = 0.9167$), complementing 1D exact-HDL checks down to $g = 0.08$ ($\Delta_{\rm pole}/\mu = 2.15\times 10^{-71}$).
   - **Key physical result:** Including $\Sigma_v$ suppresses the Fermi velocity ($v_F = 0.819$ ungapped / $0.752$ gapped screening at $\mu_I = 2.0\text{ GeV}, X=1$, enhancing the Fermi-surface density of states by $1/v_F \approx 1.22\text{--}1.33\times$), raising the 2D gap and pairing pressure relative to $B=1$ truncations while still suppressing the gap by **$\sim 5.7\times$** vs Son's $J=0$ weak-coupling $\Delta_*$: at $\mu_I^{\rm NPLQCD} = 2.0\text{ GeV}$ ($\mu = 1.0\text{ GeV}$, $X=1$, $g = 1.941$ from 3-loop $N_f=3\to 5$ $\overline{\rm MS}$ running with $\alpha_s(M_Z)=0.1180$), $\Delta_{\rm pole} = 65.0\text{ MeV}$ ($\delta P/P_{\rm SB} = 0.0144$) with gapped quark-loop screening and $76.6\text{ MeV}$ ($\delta P/P_{\rm SB} = 0.0218$) with momentum-running $\alpha_s(Q)$ ($Q_{\rm IR}=0.65\text{ GeV}$), versus Son $J=0$: $\Delta_* = 370.5\text{ MeV}$ ($\delta P/P_{\rm SB} = 0.2786$). Across $X \in [0.5, 2.0]$ at $\mu_I = 2.0\text{ GeV}$, $\delta P/P_{\rm SB} \in [0.0039, 0.0897]$ (`HDL_2D_gapped`) or $[0.0068, 0.0622]$ (`HDL_2D_gapped_run_065`).

4. **Answer to `still_open` (cutoff-independent bootstrap $\chi^2$ comparison vs NPLQCD `2406.09273`, `publish_data.h5`):**
   - **No:** within this 1-loop covariant Landau-gauge HDL 2PI CJT approximation (including $\Sigma_v$, without vertex corrections, non-HDL hard gluon exchange, the $F_a F_a$ two-loop diagram beyond HDL, $\mathcal{O}(\alpha_s^3)$ ungapped terms, or nonperturbative condensates), self-consistent pairing **does not materially extend** the range of quantitative agreement with cold lattice QCD beyond ungapped NNLO pQCD.
   - Using all 2000 bootstraps of NPLQCD (`publish_data.h5`, $P/P_{\rm SB}$, $\varepsilon/\varepsilon_{\rm SB}$, $c_s^2$), the lowest $\mu_I^{\rm NPLQCD}$ satisfying quantitative agreement at $X=1$ is:
     - **Ungapped NNLO pQCD:** $\mu_{I,\min} = 3.0\text{ GeV}$ ($\text{rms} \le 1\sigma$; at $2.8\text{ GeV}$, $\text{rms} = 1.009$), $2.8\text{ GeV}$ (correlated SVD $p \ge 0.05$, $p=0.311$), $2.4\text{ GeV}$ ($X\in[0.5,2]$ band $\text{rms}\le 1\sigma$).
     - **Complete 6-function $O(4)$ 2D HDL CJT (ungapped, gapped screening, or running $\alpha_s$):** $\mu_{I,\min} = 2.8\text{ GeV}$ ($\text{rms}\le 1\sigma$ and $p_{\rm SVD}\ge 0.05$), $2.4\text{ GeV}$ (band $\text{rms}\le 1\sigma$) — a shift of only **$0.0\text{--}0.2\text{ GeV}$**, now verified **cutoff-independent** at the $2.8\text{ GeV}$ cut (`HDL_2D_gapped` RMS pull $= 0.9682, 0.9677, 0.9676$ for $\Lambda = 10, 20, 30\mu$).
     - At $\mu_I^{\rm NPLQCD} = 2.0\text{ GeV}$ ($X=1$), the NPLQCD excess over NNLO pQCD is $1.084 - 0.694 = +0.390$ ($\pm 0.146$), whereas 6-function 2D HDL pairing contributes only $+0.013\text{ to }+0.029$ ($\sim 3\text{--}7\%$ of the deficit; even at the $X=0.5$ edge where $\delta P/P_{\rm SB} = 0.090$, $P_{\rm NNLO}$ drops to $0.547$ so $P_{\rm tot}/P_{\rm SB} = 0.636$ remains $3.1\sigma$ below NPLQCD).

![EOS comparison vs NPLQCD](fig1_eos_comparison.png)
![Gap suppression and +/- g/6 2PI audit](fig2_gap_and_audits.png)
![UV-cutoff independence and sharp-3D GGB audit](fig3_cutoff_and_ggb_audit.png)

---

## 2. Exact 2PI Resolution of the $\pm g/6$ Sign Conflict

### 2.1 Origin of the Discrepancy

In `2312.11443` Eq. (90), integrating the NLO correction around the Fermi surface gives accurately
$$\delta P_{\rm NLO}^{\rm Eq.\,(90)} = \bar{g}^2 N_c \frac{\mu^2 \Delta^2}{\pi^2}\left[\frac{1}{2} + 2\ln\frac{\delta}{\tilde{b}\mu} - \ln\frac{\Delta}{2\tilde{b}\mu}\right], \qquad \bar{g} \equiv \frac{g}{3\sqrt{2}\pi}.$$
Using $\ln(\Delta/(2\tilde{b}\mu)) = -3\pi^2/(2g) + \mathcal{O}(\ln g)$ yields $+\frac{g}{6} \cdot \frac{N_c \mu^2\Delta^2}{2\pi^2}$ (`2312.11443` Eq. (92), `2406.09273` Eq. (9)). However, `2312.11443` Eqs. (84)–(85) truncate the exact 2PI functional
$$P = \operatorname{Tr}\ln S^{-1} - \frac{1}{2}\operatorname{Tr}(1 - S_0^{-1}S)$$
by dropping both the normal self-energy backreaction $\delta A = \Sigma^+(\Delta) - \Sigma^+(0)$ and the $(1-Z)A^2$ piece of $\operatorname{Tr}(S_0^{-1}S)$.

In the exact 2PI Son-log system (frequency $\omega \in [\omega_{\min}, \delta]$, $M = 10$, $\delta = M/e$, $\bar{g} = g/(3\sqrt{2}\pi)$, $K_- = \bar{g}^2 \ln\frac{|\omega_1+\omega_2|}{|\omega_1-\omega_2|}$, $K_+ = \bar{g}^2 \ln\frac{M^2}{|\omega_1^2-\omega_2^2|}$):
$$A(\omega) = \omega + \int d\omega'\, K_-(\omega,\omega')\frac{A(\omega')}{R(\omega')}, \qquad \Delta(\omega) = \int d\omega'\, K_+(\omega,\omega')\frac{\Delta(\omega')}{R(\omega')}, \qquad R = \sqrt{A^2+\Delta^2}.$$
The exact condensation pressure (subtracting the normal state $A_0(\omega) = \omega + \int K_- d\omega'$) is
$$\delta P = \frac{N_c}{2\pi^2}\mu^2 \cdot 2\int_0^\delta d\omega\left[\frac{\Delta^2}{R+A} + \delta A(\omega) - \omega\frac{\Delta^2}{R(R+A)}\right], \qquad \delta A = -K_-\!\left(\frac{\Delta^2}{R(R+A)}\right).$$
Splitting $\delta P = \delta P_{\rm fixed\,A} + \delta P_{\delta A}$, the fixed-$A$ part carries a large positive $\mathcal{O}(\bar{g}^2\ln^2(M/\Delta)) = \mathcal{O}(1)$ term that the backreaction $\delta A$ cancels, leaving $\delta P / [\frac{N_c}{2\pi^2}\mu^2\Delta_*^2] = Z(\Delta_*)(1+\mathcal{O}(g^2)) = 1 - g/6 + \mathcal{O}(g^2)$, while in terms of the physical pole gap $\Delta_{\rm pole}$ satisfying $A(\Delta_{\rm pole})\Delta_{\rm pole} = \Delta(\Delta_{\rm pole})$ (so $\Delta_{\rm pole} \simeq Z(\Delta_{\rm pole})\Delta_*$), $\delta P / [\frac{N_c}{2\pi^2}\mu^2\Delta_{\rm pole}^2] = Z(\Delta_{\rm pole})^{-1} = 1 + g/6 + \mathcal{O}(g^2)$.

### 2.2 Numerical Verification (2PI Son-log & Exact 1D HDL)

**Pure 2PI Son-log** ($N=400$, convergence residual $< 10^{-12}$, `results_data.json['part1_2pi_sonlog']`):

| $\bar{g}$ | $g$ | $\delta P_{\rm fixed\,A}/\delta P_{\rm BCS}(\Delta_*)$ | $\delta P_{\delta A}/\delta P_{\rm BCS}(\Delta_*)$ | $\delta P/\delta P_{\rm BCS}(\Delta_*)$ | Slope$/(g/6)$ | $\delta P/\delta P_{\rm BCS}(\Delta_{\rm pole})$ | Slope$/(g/6)$ | $Z(\Delta_*)$ | Slope$/(g/6)$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.03 | 0.400 | 1.728 | $-0.793$ | 0.93533 | $-0.970$ | 1.06503 | $+0.976$ | 0.93725 | $-0.942$ |
| 0.04 | 0.533 | 1.685 | $-0.770$ | 0.91485 | $-0.958$ | 1.08637 | $+0.972$ | 0.91825 | $-0.920$ |
| 0.06 | 0.800 | 1.603 | $-0.728$ | 0.87562 | $-0.933$ | 1.12521 | $+0.939$ | 0.88239 | $-0.882$ |
| 0.08 | 1.066 | 1.527 | $-0.689$ | 0.83840 | $-0.909$ | 1.16225 | $+0.913$ | 0.84960 | $-0.846$ |
| 0.12 | 1.599 | 1.390 | $-0.620$ | 0.76980 | $-0.864$ | 1.23069 | $+0.865$ | 0.79237 | $-0.779$ |
| 0.16 | 2.133 | 1.270 | $-0.562$ | 0.70842 | $-0.820$ | 1.29071 | $+0.818$ | 0.74497 | $-0.718$ |
| 0.20 | 2.666 | 1.166 | $-0.512$ | 0.65356 | $-0.780$ | 1.34218 | $+0.770$ | 0.70600 | $-0.662$ |

All three slopes approach **$-1, +1, -1$** as $g \to 0$.

**Exact 1D covariant Landau-gauge HDL Eliashberg** (`results_data.json['part1_g_scan']`, $N=260, n_u=128$):

| $g$ | $\delta P/\delta P_{\rm BCS}(\Delta_*)$ | $1 - g/6$ | $1 + g/6$ | $Z(\Delta_{\rm pole})$ | $\delta P/\delta P_{\rm BCS}(\Delta_{\rm pole})$ | $b_0(Z) - b_0(\text{no }Z)$ |
|---:|---:|---:|---:|---:|---:|---:|
| 0.15 | 0.9769 | 0.9750 | 1.0250 | 0.9807 | 1.0328 | $-0.5967$ |
| 0.20 | 0.9708 | 0.9667 | 1.0333 | 0.9758 | 1.0339 | $-0.5423$ |
| 0.30 | 0.9595 | 0.9500 | 1.0500 | 0.9673 | 1.0328 | $-0.4579$ |
| 0.40 | 0.9487 | 0.9333 | 1.0667 | 0.9602 | 1.0329 | $-0.3962$ |
| 0.60 | 0.9288 | 0.9000 | 1.1000 | 0.9480 | 1.0379 | $-0.3143$ |
| 0.80 | 0.9109 | 0.8667 | 1.1333 | 0.9373 | 1.0425 | $-0.2645$ |
| 1.20 | 0.8768 | 0.8000 | 1.2000 | 0.9171 | 1.0528 | $-0.2093$ |
| 1.80 | 0.8041 | 0.7000 | 1.3000 | 0.8866 | 1.0453 | $-0.1742$ |
| 2.20 | 0.7392 | 0.6333 | 1.3667 | 0.8659 | 1.0233 | $-0.1651$ |

In the complete 6-function $O(4)$ 2D HDL CJT solution (Sec. 4), the Fermi-surface density of states carries $1/v_F$, and $v_F\,\delta P/\delta P_{\rm BCS}(\Delta_*)$ approaches $1 - g/6$ smoothly as $g \to 0$ (`0.9367` at $g=0.5$, `0.9290` at $g=0.8$, `0.9226` at $g=1.2$, `0.9103` at $g=1.6$, `0.8717` at $g=2.0$).

---

## 3. Sharp Three-Momentum Cutoff and $\overline{\rm MS}$ Audit of `2403.18010` Eqs. (52)–(54) / Table 1 and `2610.25882` Eqs. (14), (40)–(42)

### 3.1 Trace Structure, Factor of $N_f$, and Typographical Checks
- **Explicit $24\times 24$ (color$\times$flavor$\times$Dirac) trace verification:** Using the exact Feynman-gauge gluon propagator and $X_\psi^\Delta, X_\psi^0$ from `2403.18010` Eq. (21) and `2610.25882` Eq. (33):
  - For the ungapped two-loop sunset, $\operatorname{Tr}[g_\mu T^a X_\psi^0(P) g_\mu T^a X_\psi^0(Q)] = -64 (P_-\cdot Q_-)/(P_-^2 Q_-^2)$ (ratio `1.000000`), reproducing $\Gamma_2^{\rm ungapped}/V_4 = +\frac{g^2}{2\pi^2}P_{\rm free}$ exactly.
  - For the gapped–ungapped cross diagram, the full trace carries the flavor factor $N_f = 2$:
    $$\frac{\Gamma_{\rm quark}^{\rm 2-loop}}{V_4} = N_f \cdot 8 g^2 \chi \mathcal{C} \int_{P,Q} \left[\frac{P_-\cdot Q_-}{P_-^2}(\chi + 2 P_+\cdot P_-) - P_+\cdot Q_-\right]\frac{1}{\mathrm{Den}_P\, Q_-^2 (P-Q)^2}, \qquad \mathcal{C} = \begin{cases} d_A/N_c = 8/3 & (\text{2SC}),\\ N_g/2 = 4 & (\text{isospin}).\end{cases}$$
    In `2403.18010` Eq. (52), `Line 2 / Line 3 (printed) = 2.000000` (the explicit $N_f = 2$ flavor trace is dropped between Line 2 and Line 3). In `2610.25882`, Eq. (40) retains the explicit $N_f$, Eq. (41) writes $N_f \int_{P,Q}[\dots]$ on the LHS so $N_f = 2$ cancels the algebraic $1/2$ from $P_-\cdot Q_- = \frac{1}{2}[P_-^2 + Q_-^2 - (P-Q)^2]$ on the RHS (the only typo in Eq. (41) is the extra `2` in `2 h_\pm^2 \Delta_\pi^2 2 P_+ P_-`), and Eq. (42) then omits $N_f = 2$ when citing the numerical fit from `2403.18010` Eq. (53).
  - **Independent RG check:** In Feynman gauge, the quark wavefunction counterterm $Z_\psi = 1 - g^2 C_F/(16\pi^2\varepsilon)$ induces $\frac{d U_1}{d\ln\mu_{\rm ren}} = +\frac{1}{2\pi^4}g^2\mu^2\chi\ln\chi$ in isospin QCD (and $+\frac{1}{3\pi^4}g^2\mu^2\chi\ln\chi$ in 2SC). Because $\frac{dc_{2,1}}{d\ln\mu_{\rm ren}} = -\frac{2}{(16\pi^2)^2}$, exact cancellation $\frac{d(U_1+U_2)}{d\ln\mu_{\rm ren}} = 0$ holds with the full $N_f \cdot 8 \mathcal{C} = 16\mathcal{C}$ prefactor (`-1/(2 pi^4)` for isospin, `-1/(3 pi^4)` for 2SC), confirming the $24\times 24$ trace independently.
- **Table 1 caption (`2610.25882`):** prints `$\mu_I/m_\pi = \mu_0/m_\pi \approx 7\text{ GeV}$` (`7` is dimensionless; $\mu_0 \approx 7 m_\pi = 0.977\text{ GeV} = \mu_I^{\rm NPLQCD}/2$).

### 3.2 Sharp Three-Momentum Cutoff Evaluation and 12-Parameter Fit of `2403.18010` Eq. (54) / Table 1

In `2403.18010` Appendix A (Eqs. (52)–(54), Table 1), the integral
$$I(\bar{\chi}, \bar{\Lambda}) \equiv \int_{|\mathbf{p}|<\Lambda} \frac{d^4 P}{(2\pi)^4} \int_{|\mathbf{q}|<\Lambda} \frac{d^4 Q}{(2\pi)^4} \left[\frac{P_-\cdot Q_-}{P_-^2}(\bar{\chi} + 2 P_+\cdot P_-) - P_+\cdot Q_-\right] \frac{1}{\mathrm{Den}_P\, Q_-^2 (P-Q)^2}$$
(with $\mu = 1$, $\bar{\chi} = h^2|\bar{\Delta}|^2$, $\bar{\Lambda} = \Lambda/\mu$) is evaluated with a **sharp three-momentum cutoff** and fitted to the 12-parameter ansatz Eq. (54):
$$I(\bar{\chi}, \bar{\Lambda}) = \bar{\Lambda}^2\big(c_{1,0} + c_{1,1}\ln\bar{\Lambda} + c_{1,2}\ln\bar{\chi} + c_{1,3}\ln\bar{\chi}\ln\bar{\Lambda}\big) + \big(c_{2,0} + c_{2,1}\ln\bar{\chi} + c_{2,2}\ln\bar{\Lambda} + c_{2,3}\ln\bar{\chi}\ln\bar{\Lambda}\big) + \bar{\chi}\big(c_{3,0} + c_{3,1}\ln\bar{\chi} + c_{3,2}\ln\bar{\Lambda} + c_{3,3}\ln\bar{\chi}\ln\bar{\Lambda}\big).$$
Completing squares decomposes $I(\bar{\chi}, \bar{\Lambda}) = I_{\rm bub} + I_{\rm pq} + I_{\rm tad,\Lambda} + I_{\rm tad,m}$, where the exact $Q_0$-contour and angular integration over $|\mathbf{q}| < \Lambda$ yields closed-form 1D integrals for $B_0^{\rm 3D}(P; \Lambda)$ and $I_{0,Q_-}^{\rm 3D}(P; \Lambda)$ (`rjb_exact_2loop.py`, independently cross-checked against un-rearranged 3D real-axis quadrature without square completion or contour residues via `verify_direct_real_axis_3d()` to $1.05\times 10^{-3}$ on $B_0$ and $2.22\times 10^{-3}$ on $I_0$, `results_data.json['rjb_direct_3d_check']`), while $\int_{|\mathbf{q}|<\Lambda}\frac{d^4Q}{(2\pi)^4}\frac{1}{(P-Q)^2} = \frac{\Lambda^2 - p^2/3}{8\pi^2}$ and $\int_{|\mathbf{q}|<\Lambda}\frac{d^4Q}{(2\pi)^4}\frac{1}{Q_-^2} = \frac{\Lambda^2 - \mu^2}{8\pi^2}$.

**Exact analytic Fermi-surface residues across regulators:**
Near $(P_0, p) = (r\cos\theta, 1 + r\sin\theta)$, $\int_{\rm FS}\frac{d^4P}{(2\pi)^4}\frac{1}{\mathrm{Den}_P} = -\frac{1}{16\pi^2}\ln\bar{\chi} + \text{const}$, and for large $\Lambda \gg \mu$:
$$B_0^{\rm 3D}(P; \Lambda) = \Delta B_0(P) + \frac{1}{16\pi^2}\left[\ln\frac{4\Lambda^2}{P_-^2} + \mathcal{O}\left(\frac{P^2}{\Lambda^2}\right)\right] = B_0^{\overline{\rm MS}}(P; \mu_{\rm ren} = 2\Lambda/e) + \mathcal{O}(\Lambda^{-2}).$$
Evaluating the exact angular averages around the Fermi surface (where the $-p^2/(24\pi^2)$ finite piece of $I_{\rm pq}$ contributes $-1/(16\pi^2)$, cancelling $I_{\rm tad,m} = +1/(16\pi^2)$ identically; cross-checked numerically to 6 digits, and verified identically for a gluon-momentum cutoff $|\mathbf{p}-\mathbf{q}| < \Lambda$ to $\mathcal{O}(\Lambda^{-2})$) yields:
- **Universal, cutoff-normalization-invariant $c_{2,3}$:** Under any rescaling $\Lambda \to \alpha\Lambda$, $c_{2,1} \to c_{2,1} + c_{2,3}\ln\alpha$, while **$c_{2,3}$ is strictly invariant**:
  $$c_{2,3}^{\rm exact} = -\frac{2}{(16\pi^2)^2} = -8.0203\times 10^{-5}$$
  for sharp 3D ($|\mathbf{q}|<\Lambda$ or $|\mathbf{p}-\mathbf{q}|<\Lambda$), sharp 4D ($|Q|<\Lambda$), and $\overline{\rm MS}$ ($\mu_{\rm ren} = \Lambda$).
- **Regulator-dependent $c_{2,1}$ (at $\bar{\Lambda}=\Lambda/\mu$ or $\mu_{\rm ren}=\mu$):**
  - Sharp 3D $|\mathbf{p}|,|\mathbf{q}|<\Lambda$ (literal Eq. (52)): $c_{2,1} = -\frac{1}{(16\pi^2)^2} = -4.0101\times 10^{-5}$.
  - Sharp 3D $|\mathbf{p}|,|\mathbf{q}|<\Lambda$ (vacuum tadpoles dropped): $c_{2,1} = -\frac{2}{(16\pi^2)^2} = -8.0203\times 10^{-5}$.
  - Sharp 4D $|Q|<\Lambda$ (vacuum tadpoles dropped): $c_{2,1} = -\frac{3-\ln 4}{(16\pi^2)^2} = -6.4712\times 10^{-5}$.
  - $\overline{\rm MS}$ inner loop ($\mu_{\rm ren} = \mu$): $c_{2,1} = -\frac{4-\ln 4}{(16\pi^2)^2} = -1.0481\times 10^{-4}$ (with $c_{2,3} = 0$ at fixed $\mu_{\rm ren}$).

**12-parameter least-squares fit of Eq. (54) across $\bar{\Lambda} \in \{10, 20, 40, 80\}$, $|\bar{\Delta}| \in \{0.005, 0.01, 0.02, 0.05, 0.10\}$ (`results_data.json['part2_rjb_audit']['ggb_eq54_fits']`):**

| Evaluation / Regulator | $c_{1,0}$ | $c_{2,0}$ | $c_{2,1}$ | $c_{2,2}$ | $c_{2,3}$ (norm.-inv.) | $(16\pi^2)^2 c_{2,1}$ | $(16\pi^2)^2 c_{2,3}$ | Max fit residual |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Sharp 3D $\|\mathbf{p}\|,\|\mathbf{q}\|<\Lambda$ (literal Eq. 52) | $+4.91\times 10^{-5}$ | $-5.01\times 10^{-4}$ | $-4.008\times 10^{-5}$ | $+2.64\times 10^{-4}$ | $-8.018\times 10^{-5}$ | $-0.9995$ (ex. $-1$) | $-1.9994$ (ex. $-2$) | $5.7\times 10^{-8}$ |
| Sharp 3D $\|\mathbf{p}\|,\|\mathbf{q}\|<\Lambda$ (vac. tad. dropped) | $+6.24\times 10^{-5}$ | $-5.55\times 10^{-4}$ | $-8.016\times 10^{-5}$ | $+3.45\times 10^{-4}$ | $-8.018\times 10^{-5}$ | $-1.9989$ (ex. $-2$) | $-1.9994$ (ex. $-2$) | $5.6\times 10^{-8}$ |
| $\overline{\rm MS}$ inner loop ($\mu_{\rm ren} = \Lambda$), $\|\mathbf{p}\|<\Lambda$ | $+7.03\times 10^{-5}$ | $-5.92\times 10^{-4}$ | $-1.051\times 10^{-4}$ | $+3.95\times 10^{-4}$ | $-8.007\times 10^{-5}$ | $-2.6204$ (ex. $-2.6137$) | $-1.9966$ (ex. $-2$) | $5.6\times 10^{-8}$ |
| $\overline{\rm MS}$ inner loop ($\mu_{\rm ren} = \mu$), $\|\mathbf{p}\|<\Lambda$ | $+6.93\times 10^{-5}$ | $+2.38\times 10^{-4}$ | $-1.045\times 10^{-4}$ | $-1.83\times 10^{-4}$ | $-1.3\times 10^{-7}$ | $-2.6047$ (ex. $-2.6137$) | $-0.0033$ (ex. $0$) | $5.5\times 10^{-8}$ |
| **Published `2403.18010` Table 1** | **$+4.42\times 10^{-2}$** | **$-8.16\times 10^{-1}$** | **$+2.6(1)\times 10^{-3}$** | **$+4.50\times 10^{-1}$** | **$-1.7(1)\times 10^{-3}$** | **$+64.8(2.5)$** | **$-42.4(2.5)$** | — |

**Conclusions of the sharp-cutoff audit:**
1. Every regulator-independent check confirms `rjb_exact_2loop.py` to $< 10^{-3}$ relative accuracy on the analytic residues. Yet **we cannot reproduce Table 1 of `2403.18010` with the same sharp three-momentum cutoff**: the cutoff-normalization-invariant coefficient $c_{2,3} = -8.018\times 10^{-5}$ is **$21.2\times$ smaller** than Table 1's $-0.0017(1)$ (or $10.6\times$ smaller if restoring the omitted $N_f=2$ factor), and $c_{1,0}, c_{2,0}, c_{2,2}$ are $900\text{--}1700\times$ smaller than Table 1.
2. While $c_{2,1}$ indeed depends on the normalization of $\Lambda$ whenever $c_{2,3}\neq 0$, shifting our sharp-3D-cutoff $c_{2,1} = -4.01\times 10^{-5}$ to $+0.0026$ with the exact $c_{2,3} = -8.02\times 10^{-5}$ would require $\Lambda \to \alpha\Lambda$ with $\alpha = e^{-32.9} \approx 5\times 10^{-15}$ (or $6\times 10^{-8}$ with $N_f=2$).
3. Importantly, because $c_{2,3}\neq 0$ in Feynman gauge arises from the uncancelled quark wavefunction anomalous dimension $Z_\psi$ of this single cross diagram (with the anomalous–anomalous $V_\psi W_\psi$ diagram omitted; cf. `2504.03834` Appendix C), **an isolated evaluation of Eq. (52) does not yield a scheme- or normalization-independent value of $\gamma_1^{(2)}$** on its own. Direct $8\times 8$ Dirac–Nambu evaluation in general covariant gauge $\xi$ (`rjb_exact_2loop.verify_gauge_invariance_c23()`, `results_data.json['rjb_gauge_invariance_c23']`) confirms across $\xi \in \{0, 0.5, 1, 3\}$ that $(16\pi^2)^2 c_{2,3}^{\rm cross}(\xi) = -2\xi$ (`+0.000003, -0.999999, -2.000000, -6.000006`) while the omitted $V_\psi W_\psi$ diagram contributes $(16\pi^2)^2 c_{2,3}^{\rm anom}(\xi) = +(6 + 2\xi)$ (`+6.000017, +7.000019, +8.000020, +12.000026`, combining both UV$\times$IR shells), summing to the strictly gauge-independent $+6/(16\pi^2)^2$ (`+6.000020` in all four gauges, matching the 1-loop QCD mass anomalous dimension $\gamma_m = 3 C_F g^2/(8\pi^2)$). Notably, $c_{2,3}^{\rm cross}(\xi = 0) = 0$ is also the exact RG reason why our covariant Landau-gauge 2PI CJT solver in Sec. 4 is free of $\ln\Lambda$ UV divergences in the normal self-energy sector. For diagnostic comparison in Sec. 5 (`RJB_2610_c21_audit`), replacing `+0.0026` with our literal sharp-3D-cutoff $c_{2,1} = -1/(16\pi^2)^2$ gives $\gamma_1 = 3 - \frac{1}{4\pi^2}g^2 \approx 3 - 0.025 g^2$ (almost indistinguishable from the LO pairing term $\gamma_1 = 3$).

### 3.3 Unexpanded $\mathcal{O}(|\bar{\Delta}|^4)$ Remainder in Eq. (40)

At $\Lambda/\mu = 40$, $\mu_{\rm ren} = \mu$, subtracting the leading $\ln\bar{\chi}$ term from $I_{\rm tot}(0.005)$ isolates the exact higher-order $\mathcal{O}(\bar{\chi})$ (= $\mathcal{O}(|\bar{\Delta}|^4)$ in $\Gamma^{\rm 2-loop}$) remainder (units of $(16\pi^2)^{-2}$):

| $|\Delta|/\mu$ | $\bar{\chi} = (|\Delta|/\mu)^2$ | Remainder $\times (16\pi^2)^2$ | Remainder$/\bar{\chi}$ | $(I_{\rm mat}+I_{\rm tad})\times (16\pi^2)^2$ |
|---:|---:|---:|---:|---:|
| 0.005 | 0.000025 | 0.0000 | — | $-15.75$ |
| 0.010 | 0.00010 | $+0.0012$ | 12.0 | $-10.70$ |
| 0.020 | 0.00040 | $+0.0061$ | 15.2 | $-6.60$ |
| 0.050 | 0.00250 | $+0.0357$ | 14.3 | $-2.65$ |
| 0.100 | 0.01000 | $+0.1340$ | 13.4 | $-0.73$ |
| 0.150 | 0.02250 | $+0.2893$ | 12.9 | $-0.01$ |
| 0.200 | 0.04000 | $+0.4985$ | 12.5 | $+0.32$ |
| 0.300 | 0.09000 | $+1.0719$ | 11.9 | $+0.59$ |
| 0.400 | 0.16000 | $+1.8429$ | 11.5 | $+0.65$ |
| 0.500 | 0.25000 | $+2.8038$ | 11.2 | $+0.65$ |

---

## 4. Complete 6-Function $O(4)$-Regulated Covariant Landau-Gauge HDL 2PI CJT Calculation

### 4.1 Exact 6-Function Equations, UV-Cutoff Independence, and Diagnosis of Sharp-Box Artifact

Writing the Euclidean Nambu–Gorkov inverse quark propagator in the particle/antiparticle energy-projector basis $\Lambda_e(\hat{k}) = \frac{1}{2}(1 - i e \gamma_0 \hat{k}\cdot\vec{\gamma})$ ($e = \pm 1$) with six real functions $(A_e(k_0, k), \xi_e(k_0, k), \Delta_e(k_0, k))$, denominator $D_e = (A_e k_0)^2 + \xi_e^2 + \Delta_e^2$, and bare dispersion $\xi_{0,e} = k - e\mu_{\rm bare}$, the exact 2PI CJT pressure functional in covariant Landau gauge $D_{\mu\nu}(P) = P^L_{\mu\nu} D_L^{\rm cov}(P) + P^T_{\mu\nu} D_T(P)$ with $O(4)$-invariant UV-regulated measure $d\mu_\Lambda(K) = W_\Lambda(K)\frac{d^4 K}{(2\pi)^4}$, $W_\Lambda(K) = [1 + (K/\Lambda)^p]^{-1}$, is
$$P_{\rm CJT}[S] = \frac{N_c}{\pi^3} \int_0^\infty dk_0 \int_0^\infty k^2 dk\, W_\Lambda(K) \sum_{e=\pm 1}\Big[\ln D_e - 2\big((A_e-1)k_0 s_{A,e} + (\xi_e - \xi_{0,e}) s_{X,e} + \Delta_e s_{D,e}\big)\Big] + \Phi_2[s_A, s_X, s_D],$$
where $s_{A,e} = A_e k_0/D_e$, $s_{X,e} = \xi_e/D_e$, $s_{D,e} = \Delta_e/D_e$, and exact $8\times 8$ Dirac–Nambu matrix traces (verified to `0.0` machine precision) give
$$\Phi_2[S] = \frac{N_c}{\pi^3}\frac{g^2 C_F}{4\pi^3} \int_{K,Q} W_\Lambda(K) W_\Lambda(Q) \sum_{e_k, e_q = \pm 1}\Big[K_D(e_r) s_{D,k} s_{D,q} + K_A(e_r) s_{A,k} s_{A,q} - e_r K_A(e_r) s_{X,k} s_{X,q} + 2 K_c(e_r) s_{A,k} s_{X,q}\Big],$$
with $e_r \equiv e_k e_q$ and exact angular-averaged kernels:
- $K_D(e_r) = \frac{1}{2}\int_{-1}^1 d\cos\theta\, r_f(P) [c_{L00}(e_r) D_{L00} + c_{Lij}(e_r) D_{Lij} + c_T(e_r) D_T]$,
- $K_A(e_r) = \frac{1}{2}\int_{-1}^1 d\cos\theta\, r_f(P) [-c_{L00}(e_r) D_{L00} + c_{Lij}(e_r) D_{Lij} + c_T(e_r) D_T]$,
- $K_X(e_r) = -e_r K_A(e_r)$,
- $K_c(e_r) = \frac{1}{2}\int_{-1}^1 d\cos\theta\, r_f(P)\,\frac{|P_0| p}{P^2} D_L^{\rm cov}(|P_0|, p)\,(e_r \hat{p}\cdot\hat{k} + \hat{p}\cdot\hat{q})$, satisfying $K_c(+1; q, k) = -K_c(+1; k, q)$ and $K_c(-1; q, k) = +K_c(-1; k, q)$.

Varying $P_{\rm CJT}$ with respect to all six components yields the exact coupled Dyson–Eliashberg equations for $(A_+, A_-, \xi_+, \xi_-, \Delta_+, \Delta_-)$ (all six signs verified to $\le 3.3\times 10^{-16}$ against $8\times 8$ matrices). In the normal state ($\Delta_\pm = 0$), we adjust $\mu_{\rm bare}$ once so that the interacting Fermi surface stays centered at $k_F = \mu$ ($\xi_{0,+}(0, \mu) = 0$; at $g=2.0$, $\mu_{\rm bare}/\mu = 0.9993$), then freeze $\mu_{\rm bare}$ identically when solving the gapped state via cancellation-free difference iteration for $(\delta A_\pm, \delta\xi_\pm, \Delta_\pm)$. At convergence, $P_{\rm full} = P_{\rm stat}$ holds to $\sim 3\times 10^{-11}$.

**Why the original truncated solver drifted negative at large sharp cutoff:** Three errors caused the `+0.0061 -> +0.0023 -> -0.0075` sign flip at $(k_{\max}, \omega_{\max}) = (3,6), (10,20), (30,60)\mu$:
1. The antiparticle $P_L^{0i}$ kernel had `pk + eq*pq` instead of `er*pk + pq` (missing the factor `eq`), causing particle and antiparticle UV tails to add ($\delta A \sim -c/K^3$) and producing a linear $-c\Lambda$ UV divergence in $\delta P_{\rm stat}$.
2. Sharing a single $(A_+, \Delta_+)$ across $e = \pm 1$ and holding $B = 1$ ($\Sigma_v = 0$) while evaluating `P_stat` broke exact 2PI stationarity ($P_{\rm full} - P_{\rm stat} = +7.7\times 10^{-3}$ even at $\Lambda=20\mu$, row `no_xi_smooth_Lam20` below), leaving an uncancelled $-\ln(\Lambda/\mu)$ UV divergence in `P_stat`.
3. A rectangular box cutoff $(k_{\max}, \omega_{\max})$ breaks UV $O(4)$ rotational symmetry, injecting an aspect-ratio-dependent vacuum shift into Landau-gauge $Z_2$ (`A_vac = 1.028` for `(10, 20)` vs `0.973` for `(20, 10)`), whereas $W_\Lambda(K) = [1+(K/\Lambda)^8]^{-1}$ preserves $A_{\rm vac} = B_{\rm vac} = 0.9996$ ($0.04\%$) and makes $\delta P$ UV-finite because $Z_2(\text{Landau}) = 1$ has zero anomalous dimension.

### 4.2 Grid Convergence, UV-Cutoff / Regulator Independence, and Weak-Coupling Validation

**4-grid discretization convergence at $g = 2.0$, $\Lambda = 20\mu$, $p = 8$ (`results_data.json['convergence_2d_g2']`; percentages vs finest grid):**

| $(N_\omega, N_k, n_u, \nu_u)$ | $\Delta_*/\mu$ | $\Delta_{\rm pole}/\mu$ | $Z(\Delta_{\rm pole})$ | $v_F$ | $\delta P/P_{\rm SB}$ | $|P_{\rm full}-P_{\rm stat}|/P_{\rm SB}$ | `errD` |
|---|---:|---:|---:|---:|---:|---:|---:|
| $(32, 24, 32, 32)$ | 0.072459 ($-0.24\%$) | 0.071095 ($-0.12\%$) | 0.99987 ($+0.36\%$) | 0.8139 ($+0.42\%$) | 0.016955 ($-0.54\%$) | $3.4\times 10^{-11}$ | $<10^{-9}$ |
| $(44, 32, 48, 48)$ **(prod)** | 0.072386 ($-0.34\%$) | 0.070718 ($-0.65\%$) | 0.99419 ($-0.21\%$) | 0.8104 ($-0.02\%$) | 0.016909 ($-0.82\%$) | $3.2\times 10^{-11}$ | $<10^{-9}$ |
| $(56, 40, 64, 64)$ | 0.072802 ($+0.23\%$) | 0.071428 ($+0.34\%$) | 0.99761 ($+0.13\%$) | 0.8105 ($+0.00\%$) | 0.017146 ($+0.58\%$) | $3.0\times 10^{-11}$ | $<10^{-9}$ |
| $(68, 48, 80, 64)$ | 0.072634 (ref) | 0.071182 (ref) | 0.99627 (ref) | 0.8105 (ref) | 0.017048 (ref) | $3.0\times 10^{-11}$ | $<10^{-9}$ |

**UV-cutoff and regulator-shape independence at $g = 2.0$ (`results_data.json['cutoff_and_regulator_g2']`):**

| Regulator / Run | $\Lambda/\mu$ | $\Delta_*/\mu$ | $\Delta_{\rm pole}/\mu$ | $Z(\Delta_{\rm pole})$ | $v_F$ | $\delta P_{\rm stat}/P_{\rm SB}$ | $\delta P_{\rm full}/P_{\rm SB}$ | $P_{\rm full}-P_{\rm stat}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `smooth_o4_Lam6_p8` | 6 | 0.07085 | 0.06928 | 0.99429 | 0.8124 | $+0.016162$ | $+0.016162$ | $-2.7\times 10^{-11}$ |
| `smooth_o4_Lam10_p8` | 10 | 0.07191 | 0.07015 | 0.99442 | 0.8109 | $+0.016681$ | $+0.016681$ | $-3.0\times 10^{-11}$ |
| `smooth_o4_Lam20_p8` **(prod)** | 20 | 0.07239 | 0.07072 | 0.99419 | 0.8104 | $+0.016909$ | $+0.016909$ | $-3.2\times 10^{-11}$ |
| `smooth_o4_Lam30_p8` | 30 | 0.07236 | 0.07060 | 0.99321 | 0.8109 | $+0.016868$ | $+0.016868$ | $-3.2\times 10^{-11}$ |
| `smooth_o4_Lam60_p8` | 60 | 0.07240 | 0.07032 | 0.99415 | 0.8119 | $+0.016885$ | $+0.016885$ | $-3.3\times 10^{-11}$ |
| `smooth_o4_Lam20_p6` | 20 ($p=6$) | 0.07248 | 0.07094 | 0.99567 | 0.8108 | $+0.016968$ | $+0.016968$ | $-3.1\times 10^{-11}$ |
| `smooth_o4_Lam20_p12` | 20 ($p=12$) | 0.07215 | 0.07023 | 0.99114 | 0.8096 | $+0.016767$ | $+0.016767$ | $-3.2\times 10^{-11}$ |
| `sphere_Lam10` ($K\le\Lambda$) | 10 | 0.07067 | 0.06792 | 0.98039 | 0.8075 | $+0.015950$ | $+0.015950$ | $-2.9\times 10^{-11}$ |
| `sphere_Lam30` ($K\le\Lambda$) | 30 | 0.07177 | 0.06934 | 0.98553 | 0.8086 | $+0.016515$ | $+0.016515$ | $-3.0\times 10^{-11}$ |
| `box_k10_w20` | $(10,20)$ | 0.07006 | 0.06647 | 0.96942 | 0.8050 | $+0.015570$ | $+0.015570$ | $-3.2\times 10^{-11}$ |
| `box_k30_w60` | $(30,60)$ | 0.07063 | 0.06723 | 0.97123 | 0.8056 | $+0.015841$ | $+0.015841$ | $-3.0\times 10^{-11}$ |
| `box_k20_w20` | $(20,20)$ | 0.07194 | 0.06944 | 0.98776 | 0.8092 | $+0.016618$ | $+0.016618$ | $-3.4\times 10^{-11}$ |
| `box_k20_w10` | $(20,10)$ | 0.07453 | 0.07462 | 1.02242 | 0.8164 | $+0.018246$ | $+0.018246$ | $-3.8\times 10^{-11}$ |
| `no_xi_smooth_Lam20` ($B=1$) | 20 | 0.05746 | 0.05584 | 0.98719 | 1.0000 | $+0.006556$ | $+0.014260$ | $+7.7\times 10^{-3}$ |

Across $\Lambda/\mu = 20 \to 60$, $\delta P/P_{\rm SB}$ varies by $\le 0.24\%$ (`0.01691 -> 0.01687 -> 0.01688`), and across $p = 6, 8, 12$ by $\le 0.8\%$. Moreover, subtracting the 1-loop vacuum self-energy $\Sigma_{\rm vac}$ ($\mu=0, m_D=0$ on the same grid/regulator) as a bare kinetic counterterm (`vac_subtract=True` in `full_2d_and_lattice.solve_2d_hdl`, `results_data.json['vac_subtracted_boxes_g2']`) preserves exact 2PI stationarity ($|P_{\rm full}-P_{\rm stat}|/P_{\rm SB} = 3.2\times 10^{-11}$) and collapses the 17% aspect-ratio spread of all four rectangular boxes—`(10,20)`, `(30,60)`, `(20,20)`, `(20,10)`—directly onto the $O(4)$ limit: $\delta P/P_{\rm SB} = +0.016730, +0.016970, +0.016942, +0.016901$ (with $Z = 0.9955\text{--}0.9965$, $v_F = 0.8119\text{--}0.8122$), while `smooth_o4` ($\Lambda=20\mu$) shifts by only $+0.12\%$ (`0.016909 -> 0.016930`), confirming that $W_\Lambda(K)$ already respects UV $O(4)$ invariance (and the unsubtracted midpoint of `(10,20)` and `(20,10)` is `0.016908` vs `O(4)` `0.016909`).

**Weak-coupling 6-function $O(4)$ validation ($\Lambda = 20\mu, p = 8$, `results_data.json['weak_coupling_2d_o4']`):**

| $g$ | $\Delta_*/\mu$ | $\Delta_{\rm pole}/\mu$ | $Z(\Delta_{\rm pole})$ | $v_F$ | $v_F\,\delta P/\delta P_{\rm BCS}(\Delta_*)$ ($1 - g/6$) | $v_F\,\delta P/\delta P_{\rm BCS}(\Delta_{\rm pole})$ |
|---:|---:|---:|---:|---:|---:|---:|
| 0.5 | $1.734\times 10^{-8}$ | $1.599\times 10^{-8}$ | 0.96742 | 0.9826 | 0.9367 (0.9167) | 1.1021 |
| 0.8 | $7.312\times 10^{-5}$ | $7.054\times 10^{-5}$ | 0.96784 | 0.9598 | 0.9290 (0.8667) | 0.9982 |
| 1.2 | $4.179\times 10^{-3}$ | $4.019\times 10^{-3}$ | 0.97432 | 0.9180 | 0.9226 (0.8000) | 0.9977 |
| 1.6 | $2.560\times 10^{-2}$ | $2.478\times 10^{-2}$ | 0.98617 | 0.8676 | 0.9103 (0.7333) | 0.9714 |
| 2.0 | $7.239\times 10^{-2}$ | $7.072\times 10^{-2}$ | 0.99419 | 0.8104 | 0.8717 (0.6667) | 0.9133 |

*(1D exact-HDL validation additionally confirmed Son's prefactor $512\pi^4$ and $b_0(Z) - b_0(\text{no }Z) \to -(\pi^2+4)/16 = -0.8669$ down to $g = 0.08$, $\Delta_{\rm pole}/\mu = 2.15\times 10^{-71}$.)*

### 4.3 Gap and Pairing Pressure vs $\mu_I^{\rm NPLQCD}$ ($X = 1.0$, 3-loop $N_f=3\to 5$ $\overline{\rm MS}$)

| $\mu_I^{\rm NPLQCD}$ [GeV] | $g(2\mu)$ | $P_{\rm NNLO}/P_{\rm SB}$ | Son $J=0$ $\Delta_*$ [MeV] ($\delta P/P_{\rm SB}$) | RG ${}^1S_0$ $\Delta_*$ [MeV] ($\delta P/P_{\rm SB}$) | 1D HDL $\Delta_p$ [MeV] ($\delta P/P_{\rm SB}$) | 2D 6-func $\Delta_p$ [MeV] ($\delta P/P_{\rm SB}$, $v_F$) | 2D gapped $\Delta_p$ [MeV] ($\delta P/P_{\rm SB}$) | 2D gap+run($0.65$) $\Delta_p$ [MeV] ($\delta P/P_{\rm SB}$) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1.50 | 2.088 | 0.6207 | 330.1 (0.3789) | 96.9 (0.0327) | 48.3 (0.0128) | 62.9 (0.0241, 0.797) | 66.5 (0.0274) | 72.6 (0.0348) |
| 2.00 | 1.941 | 0.6936 | 370.5 (0.2786) | 102.4 (0.0213) | 49.3 (0.0076) | 62.0 (0.0131, 0.819) | 65.0 (0.0144) | 76.6 (0.0218) |
| 2.50 | 1.848 | 0.7336 | 403.2 (0.2160) | 107.6 (0.0154) | 50.6 (0.0051) | 62.4 (0.0085, 0.833) | 64.6 (0.0092) | 79.9 (0.0150) |
| 3.14 | 1.766 | 0.7650 | 438.5 (0.1651) | 113.8 (0.0111) | 52.5 (0.0035) | 64.1 (0.0056, 0.845) | 65.8 (0.0060) | 83.1 (0.0102) |
| 6.00 | 1.595 | 0.8217 | 567.2 (0.0787) | 140.0 (0.0048) | 62.2 (0.0014) | 73.2 (0.0020, 0.868) | 74.4 (0.0021) | 94.7 (0.0035) |
| 20.0 | 1.388 | 0.8753 | 950.7 (0.0208) | 226.4 (0.0012) | 96.2 (0.0003) | 109.7 (0.0004, 0.895) | 110.4 (0.0004) | 139.4 (0.0007) |

**Scale and IR-cutoff sensitivities:**
- Scale band $X \in [0.5, 2.0]$ at $\mu_I = 2.0\text{ GeV}$: `HDL_2D_gapped` gives $\Delta_{\rm pole} \in [33.8, 159.4]\text{ MeV}$, $\delta P/P_{\rm SB} \in [0.0039, 0.0897]$, $P_{\rm tot}/P_{\rm SB} \in [0.636, 0.762]$ (vs `pQCD_NNLO`: $[0.547, 0.758]$); `HDL_2D_gapped_run_065` gives $\Delta_{\rm pole} \in [43.3, 128.0]\text{ MeV}$, $\delta P/P_{\rm SB} \in [0.0068, 0.0622]$, $P_{\rm tot}/P_{\rm SB} \in [0.609, 0.765]$. Because $2X\mu$ approaches the 3-loop $\overline{\rm MS}$ Landau pole near $\mu = 0.50\text{ GeV}$ at $X=0.5$ (skipped for $2X\mu < 0.55\text{ GeV}$), the $X \in [0.5, 2]$ band is perturbatively meaningful for $\mu_I \ge 1.5\text{ GeV}$.
- IR-cutoff sensitivity of running $\alpha_s(Q)$ ($X=1$): lowering $Q_{\rm IR}$ from $0.65$ to $0.55\text{ GeV}$ shifts $\Delta_{\rm pole}$ from $76.6 \to 87.1\text{ MeV}$ ($\delta P/P_{\rm SB}$ from $0.0218 \to 0.0293$) at $\mu_I = 2.0\text{ GeV}$, and from $83.1 \to 89.6\text{ MeV}$ ($0.0102 \to 0.0122$) at $\mu_I = 3.14\text{ GeV}$.
- Flavor-number coupling-scheme sensitivity (`results_data.json['nf2_scheme_sensitivity']`): using pure $N_f=2$ 3-loop $\overline{\rm MS}$ running anchored at $\alpha_s(10\text{ GeV})=0.179$ ($X=1$) gives larger coupling ($g=2.191$ at $\mu_I=2.0\text{ GeV}$, $1.919$ at $3.0\text{ GeV}$), raising `HDL_2D_gapped` pairing to $\Delta_{\rm pole}=108.9\text{ MeV}$ ($v_F=0.658$, $\delta P/P_{\rm SB}=0.0410$) at $2.0\text{ GeV}$ and $92.4\text{ MeV}$ ($v_F=0.760$, $0.0130$) at $3.0\text{ GeV}$, while lowering $P_{\rm NNLO}/P_{\rm SB}$ to $0.5621$ and $0.7036$, so $P_{\rm tot}/P_{\rm SB} = 0.6031$ and $0.7166$ remain even further below NPLQCD than in the $N_f=3\to 5$ baseline. Replacing finite-difference `np.gradient` with `CubicSpline` changes $c_s^2(\mu_I)$ by at most $0.0053$ across $\mu_I \in [1.5, 3.14]\text{ GeV}$.

---

## 5. Full Bootstrap $\chi^2$ Comparison with NPLQCD (`2406.09273`)

We use all 2000 bootstrap samples of `lattice/{pressure, energy_density, speed_of_sound2}` in `publish_data.h5` ($\mu_I \in [0.140, 3.140]\text{ GeV}$, 300 grid points; Brandt–Cuteri–Endrődi `2212.14016` $T=0$ data span $[0.050, 0.299]\text{ GeV}$ in the $\chi$PT/BEC regime). Selected NPLQCD values: $\mu_I = 1.505$: $P/P_{\rm SB} = 1.393\pm 0.146$, $c_s^2 = 0.462\pm 0.027$; $2.016$: $1.084\pm 0.146$, $c_s^2 = 0.416\pm 0.026$; $2.528$: $0.960\pm 0.147$, $c_s^2 = 0.375\pm 0.053$; $3.040$: $0.916\pm 0.166$, $c_s^2 = 0.341\pm 0.141$; $3.140$: $0.913\pm 0.174$, $c_s^2 = 0.481\pm 0.263$.

For each cut $\mu_I \ge \mu_{I,\min}$, we compute both the diagonal RMS pull and the scale-free correlated $\chi^2_{\rm SVD}/\text{dof}$ (correlation matrix eigenvalues $> 10^{-6}\lambda_{\max}$, exact $\chi^2$ $p$-value):

| Model | $\mu_{I,\min}$ ($X=1$, $\text{rms}\le 1\sigma$) | $\mu_{I,\min}$ ($X=1$, $p_{\rm SVD}\ge 0.05$) | $\mu_{I,\min}$ (band $\text{rms}\le 1\sigma$) | At $2.0\text{ GeV}$: pull, $\chi^2_{\rm SVD}/\text{dof}$ ($p$), $c_s^2$ pull | At $2.6\text{ GeV}$: pull, $\chi^2_{\rm SVD}/\text{dof}$ ($p$) | At $2.8\text{ GeV}$: rms, $p_{\rm SVD}$ |
|---|---:|---:|---:|---|---|---|
| `pQCD_NNLO` | 3.0 | 2.8 | 2.4 | $-1.56$, $12.22$ (0.000), $-1.41$ | $-1.11$, $2.90$ (0.008) | 1.009, 0.311 |
| `HDL_1D` | 2.8 | 2.8 | 2.4 | $-1.53$, $11.88$ (0.000), $-1.39$ | $-1.09$, $2.81$ (0.010) | 0.985, 0.332 |
| `HDL_2D` (6-func $O(4)$) | 2.8 | 2.8 | 2.4 | $-1.51$, $11.57$ (0.000), $-1.38$ | $-1.07$, $2.73$ (0.012) | 0.970, 0.349 |
| `HDL_2D_gapped` (6-func $O(4)$) | 2.8 | 2.8 | 2.4 | $-1.50$, $11.48$ (0.000), $-1.38$ | $-1.07$, $2.72$ (0.012) | 0.968, 0.353 |
| `HDL_2D_gapped_run_065` | 2.8 | 2.8 | 2.4 | $-1.47$, $11.32$ (0.000), $-1.36$ | $-1.04$, $2.63$ (0.015) | 0.939, 0.377 |
| `HDL_2D_gapped_run_055` | 2.8 | 2.8 | — | $-1.44$, $10.81$ (0.000), $-1.35$ | $-1.02$, $2.53$ (0.019) | 0.925, 0.404 |
| `RG_1S0_corr` | 2.8 | 2.8 | 2.4 | $-1.46$, $11.43$ (0.000), $-1.36$ | $-1.03$, $2.65$ (0.014) | 0.934, 0.373 |
| `Son_J0_corr` ($1-g/6$) | 1.6 | 2.4 | 1.6 | $-0.15$, $5.49$ (0.000), $-0.90$ | $+0.06$, $0.71$ (0.645) | 0.089, 0.945 |
| `Son_J0_plus_g6` ($1+g/6$) | 1.2 | 1.8 | 1.2 | $+1.12$, $1.39$ (0.194), $-0.48$ | $+1.07$, $0.32$ (0.926) | 1.018, 0.860 |
| `RJB_2610_prescribed` | 1.2 | 2.2 | 1.2 | $+0.39$, $2.28$ (0.020), $-0.72$ | $+0.47$, $0.25$ (0.961) | 0.454, 0.981 |
| `RJB_2610_c21_audit` | 1.8 | 2.6 | 1.6 | $-0.57$, $7.22$ (0.000), $-1.09$ | $-0.27$, $1.22$ (0.290) | 0.222, 0.826 |

**Direct cutoff stability of the $2.8\text{ GeV}$ NPLQCD cut (`results_data.json['cutoff_stability_nplqcd_2p8']`):** For `HDL_2D_gapped` ($X=1$), re-evaluating the $2.8\text{ GeV}$ cut across $\Lambda/\mu = 10, 20, 30$ gives RMS pulls of **$0.9682, 0.9677, 0.9676$** ($p_{\rm SVD} = 0.3527, 0.3533, 0.3536$; $\delta P/P_{\rm SB}(2.90\text{ GeV}) = 0.00683, 0.00690, 0.00691$), confirming that the $3.0 \to 2.8\text{ GeV}$ diagonal RMS shift is cutoff-independent (while $p_{\rm SVD} \ge 0.05$ remains at $2.8\text{ GeV}$ and band $\text{rms} \le 1\sigma$ at $2.4\text{ GeV}$). The 2D 6-function speed of sound squared at $X=1$ (`HDL_2D_gapped`) is $c_s^2 = 0.311, 0.316, 0.319, 0.322$ at $\mu_I = 1.50, 2.00, 2.50, 3.14\text{ GeV}$ — still well below NPLQCD $0.462\text{--}0.341$.

---

## 6. Scope, Limitations, and Weakest Step

- **Scope:** $T=0$, $\mu_B=0$, $N_c=3$, $N_f=2$ massless active Fermi seas (whereas NPLQCD `2406.09273` uses $N_f=2+1$ physical quark masses, $\mu_s=0$, continuum-extrapolated lattice data); complete 6-function $(A_\pm, \xi_\pm, \Delta_\pm)$ covariant Landau-gauge 1-loop HDL 2PI CJT approximation (including $\Sigma_v$ and off-FS $P_L^{0i}$).
- **What is omitted (and therefore remains open):**
  1. **Vertex corrections, non-HDL hard gluon exchange ($q \sim \mu$), and gauge-dependence beyond Landau gauge**, as well as the omitted anomalous–anomalous ($V_\psi W_\psi$) two-loop diagram in full perturbative QCD.
  2. **Ungapped $\mathcal{O}(\alpha_s^3)$ ($\text{N}^3\text{LO}$) pressure** (recall $\text{NLO}\to\text{NNLO}$ shifts $P/P_{\rm SB}$ by $-0.115$ at $\mu_I=2.0\text{ GeV}$).
  3. **Nonperturbative power corrections** (gluon/chiral condensates, instanton-induced pairing, or BEC–BCS crossover dynamics; cf. Bai & Chen `2410.19678`).
  4. **Origin of the `2403.18010` Table 1 discrepancy** (our sharp-3D-cutoff evaluation of Eq. (52) does not reproduce Table 1's $c_{2,3} = -0.0017(1)$ or $c_{1,0}, c_{2,0}, c_{2,2}$) and a complete gauge- and scheme-independent $\mathcal{O}(g^2 |\Delta|^2)$ pressure coefficient including $Z_\psi$ and $V_\psi W_\psi$.
- **Weakest step:** Truncating the 2PI kernel to 1-loop covariant Landau-gauge HDL gluon exchange (with no vertex corrections, no non-HDL $q\sim\mu$ scattering, and no nonperturbative/instanton pairing enhancement) at $g \approx 1.8\text{--}2.1$ ($\alpha_s \approx 0.25\text{--}0.35$), where $\alpha_s$ is not parametrically small, together with comparing massless $N_f=2$ calculations against $N_f=2+1$ physical-mass NPLQCD data.

---

## 7. Files & Reproduction Command

All files in this folder are self-contained:
- `eliashberg_2d.py`: exact $\log p$ covariant Landau-gauge 1D HDL Eliashberg solver and exact angular kernels (with corrected `eq` sign in $P_L^{0i}$).
- `full_2d_and_lattice.py`: 3-loop $\overline{\rm MS}$ RK4 $\alpha_s(Q)$ ($N_f=3\to 5$ and $N_f=2$), massless NNLO ungapped baseline, and complete 6-function $O(4)$-regulated 2D HDL 2PI CJT solver with exact `dP_full == dP_stat` check and optional 1-loop vacuum counterterm subtraction (`vac_subtract=True`).
- `rjb_exact_2loop.py`: exact sharp three-momentum cutoff $|\mathbf{p}|,|\mathbf{q}|<\Lambda$ and $\overline{\rm MS}$ evaluators of `2403.18010` Eq. (52) / `2610.25882` Eq. (40), 12-parameter Eq. (54) least-squares fitter, direct real-axis 3D quadrature cross-check (`verify_direct_real_axis_3d`), and general covariant gauge $\xi$ $8\times 8$ trace verification (`verify_gauge_invariance_c23`).
- `bootstrap_utils.py`: NPLQCD `publish_data.h5` loader (download: `https://arxiv.org/src/2406.09273v3/anc/publish_data.h5`), correlated SVD $\chi^2$, and exact $\ln\mu$ finite-difference $c_s^2, \varepsilon/\varepsilon_{\rm SB}$.
- `run_all_pc002025.py`: master production driver generating `results_data.json`.
- `make_plots.py`: generates `fig1_eos_comparison.png`, `fig2_gap_and_audits.png`, and `fig3_cutoff_and_ggb_audit.png` from `results_data.json`.
- `results_data.json`: complete numerical dataset.

**Reproduce everything on 1 CPU core (~25 min):**
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  NPLQCD_H5=/path/to/publish_data.h5 \
  python3 -u run_all_pc002025.py && \
OMP_NUM_THREADS=1 python3 make_plots.py
```

---

## 8. References
- Y. Bai and T.-K. Chen, *Approaching Stable Quark Matter*, Eur. Phys. J. C 86, 147 (2026), `arXiv:2410.19678v3`.
- Y. Fujimoto, *Renormalization group analysis of color superconductivity revisited*, `arXiv:2508.19728v1` (2025).
- T. Rehberg-Juditzky, A. Geißel, and J. Braun, *Thermodynamics of two-flavor isospin-asymmetric superfluid quark matter at next-to-leading order*, `arXiv:2610.25882v1` (2026).
- Y. Fujimoto, *Enhanced contribution of the pairing gap to the QCD equation of state at large isospin chemical potential*, Phys. Rev. D 109, 054035 (2024), `arXiv:2312.11443`.
- A. Geißel, T. Gorda, and J. Braun, *Pressure and speed of sound in two-flavor color-superconducting quark matter at next-to-leading order*, Phys. Rev. D 110, 014034 (2024), `arXiv:2403.18010`.
- A. Geißel, T. Gorda, and J. Braun, *Color Superconductivity under Neutron-Star Conditions at Next-to-Leading Order*, Phys. Rev. Lett. 135, 211901 (2025), `arXiv:2504.03834`.
- R. Abbott et al. (NPLQCD), *QCD constraints on isospin-dense matter and the nuclear equation of state*, Phys. Rev. Lett. 134, 011903 (2025), `arXiv:2406.09273` (`anc/publish_data.h5`).
- A. Kurkela, P. Romatschke, and A. Vuorinen, *Cold Quark Matter*, Phys. Rev. D 81, 105021 (2010), `arXiv:0912.1856`.
- B. B. Brandt, F. Cuteri, and G. Endrődi, *Equation of state and speed of sound of isospin-asymmetric QCD on the lattice*, JHEP 07 (2023) 055, `arXiv:2212.14016`.
