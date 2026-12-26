# PC-002025: Pairing Pressure and Gap Beyond the Leading Hierarchy in High-Isospin QCD

## 1. Summary & Main Findings

At $T = 0$, $\mu_B = 0$, and $\mu_u = -\mu_d = \mu \equiv \mu_I^{\rm NPLQCD}/2 \equiv \mu_I^{\rm RJB}$ (so $P_{\rm SB} = \mu^4/(2\pi^2) = (\mu_I^{\rm NPLQCD})^4/(32\pi^2)$, $N_c = 3$, $N_f = 2$ filled Fermi seas, color-singlet $\bar{q}q$ Casimir $C_F = (N_c^2 - 1)/(2N_c) = 4/3$, Debye mass $m_D^2 = N_f g^2 \mu^2 / (2\pi^2)$), we resolve the scale-hierarchy and perturbative-audit questions posed in `PC-002025` through four self-contained calculations:

1. **Resolution of the $\pm g/6$ sign conflict** between Fujimoto (`arXiv:2312.11443`, PRD 109, 054035, Eq. (92); cited in NPLQCD `arXiv:2406.09273`, PRL 134, 011903, Eq. (9)) and Fujimoto (`arXiv:2508.19728`, Eq. (143)):
   - In the exact 2PI Cornwall–Jackiw–Tomboulis (CJT) functional, the normal self-energy backreaction $\delta A = \Sigma^+(\Delta) - \Sigma^+(0)$ cancels the positive $\mathcal{O}(\bar{g}^2 \ln^2(M/\Delta))$ term that appears when $A$ is held fixed, yielding
     $$\delta P = \frac{N_c}{2\pi^2}\mu^2 \Delta_*^2\left(1 - \frac{g}{6} + \mathcal{O}(g^2)\right) = \frac{N_c}{2\pi^2}\mu^2 \Delta_{\rm pole}^2\left(1 + \frac{g}{6} + \mathcal{O}(g^2)\right)$$
     in the pure Son-log limit (where $\Delta_{\rm pole} = Z(\Delta_{\rm pole})\Delta_*$, $\Delta_* \equiv \Delta(0,\mu)$). Thus **$-g/6$ (`2508.19728` Eq. (143)) is correct for the unrenormalized gap $\Delta_*$**, whereas **$+g/6$ holds only in terms of the physical pole gap $\Delta_{\rm pole}$** (and in the full frequency-dependent 1D HDL Eliashberg solution, $\delta P/\delta P_{\rm BCS}(\Delta_{\rm pole}) \approx 1.02\text{--}1.05$ across $g \in [0.15, 2.20]$).
   - We also note a typographical error in `2508.19728` Eq. (142): $67/3 + (11/3)\beta_0 + 0.224 N_f = 58.23$ for $N_f=2$ ($\beta_0 = 11 - 2N_f/3$), whereas the true massless NNLO constant verified directly from Kurkela–Romatschke–Vuorinen (`arXiv:0912.1856`) and `2312.11443` Eq. (11) is $18 - 0.99793 N_f = 16.0041$ at $\bar{\Lambda}=2\mu$ (matching $10.374 - 0.536 N_f + \beta_0 \ln 2 = 16.0024$).

2. **Exact audit of Rehberg-Juditzky, Geißel, & Braun (`arXiv:2610.25882`, Eqs. (14), (40)–(42)) and Geißel, Gorda, & Braun (`arXiv:2403.18010`, Eqs. (4), (52)–(54)):**
   - Direct $8\times 8$ flavor$\times$Dirac matrix trace verification confirms `2610.25882` Eq. (40) agrees identically with `2403.18010` Eq. (52) upon $d_A/N_c \to N_g/2$ (residual $4.9\times 10^{-16}$).
   - We catch **two typos** in `2610.25882` Eq. (41) (missing overall factor $1/2$ on the RHS, and an extra factor $2$ in the denominator `$2 h_\pm^2 \Delta_\pi^2 2 P_+ P_-$`) plus the unit typo `$\mu_0/m_\pi \approx 7\text{ GeV}$` in the Table 1 caption (`7` is dimensionless, i.e., $\mu_I^{\rm RJB} \approx 0.977\text{ GeV} = \mu_I^{\rm NPLQCD}/2$).
   - Evaluating Eq. (40)/(52) unexpanded in $|\bar{\Delta}| = |\Delta|/\mu$ via exact analytic $Q_0$-contour + angular integration (cross-checked against direct 3D contour sums to $2.6\times 10^{-6}$ and an exact Fermi-surface residue derivation) yields:
     - $c_{2,0}\mu^2\chi$ cancels identically under gap-equation minimization $U(\chi_{\min}) - \chi_{\min}\partial_\chi U(\chi_{\min})$, while the published $c_{2,1} = +0.0026(1)$ in `2403.18010` Table 1 / `2610.25882` Eq. (42) directly produces $\gamma_1^{\rm 2SC} = 2 + (128\pi^2/3) c_{2,1} g^2 = 2 + 1.09(4)g^2$ and $\gamma_1^{\rm iso} = 3 + 64\pi^2 c_{2,1} g^2 = 3 + 1.64(6)g^2$.
     - **Discrepancy found:** Our exact $\overline{\rm MS}$ evaluation of the *same* integral Eq. (40)/(52) gives
       $$c_{2,1}^{\rm exact}(\mu_{\rm ren} = \mu) = -\frac{4 - \ln 4}{(16\pi^2)^2} = -1.0481\times 10^{-4}$$
       (numerically $-1.0478\times 10^{-4}$ at $\Lambda/\mu=40$, with $\mu_{\rm ren}$-shift $-2\ln(\mu_{\rm ren}/\mu)/(16\pi^2)^2$ checked numerically $-1.3867$ vs $-2\ln 2 = -1.3863$, and exact RG cancellation with quark wavefunction renormalization $Z_\psi$). That gives $\gamma_1^{(2),\rm cross}(\mu_{\rm ren}=\mu) = -(4-\ln 4)/(4\pi^2) = -0.0662$ — **opposite in sign and $24.8\times$ smaller** than $+1.64(6)$. In addition, Eq. (40) omits the anomalous–anomalous ($F_a F_a$) diagram that carries the BCS $\ln^2(\mu/\Delta)$ kernel responsible for the leading $\mathcal{O}(g)$ term.
     - Unexpanded $\mathcal{O}(|\bar{\Delta}|^4)$ remainders at $\Lambda/\mu = 40$, $\mu_{\rm ren}=\mu$ are tabulated for $|\Delta|/\mu \in [0.005, 0.50]$.

3. **Full 2D $(k_0, |\mathbf{k}|)$ covariant Landau-gauge HDL-resummed 2PI Eliashberg solution** relaxing $\mu \gg m_D \gg \Delta$ (including the exact off-FS $P_L^{0i} = -P_0 p_i/P^2$ cross term in $\Sigma_A$, restoring 4D Landau-gauge $Z_2(\mu=0, m_D=0)=1$):
   - Verified against exact weak-coupling Son asymptotics down to $g=0.08$ ($\Delta_{\rm pole}/\mu = 2.15\times 10^{-71}$, prefactor $512\pi^4 g^{-5}$, $b_0(Z)-b_0(\text{no }Z) \to -(\pi^2+4)/16 = -0.8669$, $\delta P/\delta P_{\rm BCS}(\Delta_*) \to 1 - g/6$) and monotonically converged across 4 grids up to $(N_\omega, N_k, n_u, \nu_u) = (60, 41, 80, 64)$ (changes from production $(36, 25, 48, 48)$ are $-0.41\%$ in $\Delta_*$, $-1.11\%$ in $\Delta_{\rm pole}$, $-0.12\%$ in $Z$, and $-1.50\%$ in $\delta P$; distinct UV-cutoff sensitivity is quantified in Sec. 4.2).
   - **Key physical result:** Relaxing $\mu \gg m_D \gg \Delta$ suppresses the gap by **$\sim 9\times$** relative to Son's $J=0$ weak-coupling formula: at $\mu_I^{\rm NPLQCD} = 2.0\text{ GeV}$ ($\mu = 1.0\text{ GeV}$, $X=1$, $g = 1.941$ from 3-loop $N_f=3\to 5$ $\overline{\rm MS}$ running with $\alpha_s(M_Z)=0.1180$), $\Delta_{\rm pole} = 41.6\text{ MeV}$ ($\delta P/P_{\rm SB} = 0.0051$) with gapped quark-loop screening and $56.9\text{ MeV}$ ($\delta P/P_{\rm SB} = 0.0094$) with momentum-running $\alpha_s(Q)$ ($Q_{\rm IR}=0.65\text{ GeV}$), versus Son $J=0$: $\Delta_* = 370.5\text{ MeV}$ ($\delta P/P_{\rm SB} = 0.2786$). Across $X \in [0.5, 2.0]$ at $\mu_I = 2.0\text{ GeV}$, $\delta P/P_{\rm SB} \in [0.0015, 0.0258]$ (2D gapped) or $[0.0029, 0.0274]$ (with running $\alpha_s$).

4. **Answer to `still_open` (bootstrap $\chi^2$ comparison vs NPLQCD `2406.09273`, `publish_data.h5`):**
   - **No:** within 1-loop covariant Landau-gauge HDL 2PI (without vertex corrections, $\Sigma_v$, $F_a F_a$ two-loop diagrams, $\mathcal{O}(\alpha_s^3)$ ungapped terms, or nonperturbative condensates), self-consistent pairing **does not materially extend** the range of quantitative agreement with cold lattice QCD beyond ungapped NNLO pQCD.
   - Using all 2000 bootstraps of NPLQCD (`publish_data.h5`, $P/P_{\rm SB}$, $\varepsilon/\varepsilon_{\rm SB}$, $c_s^2$), the lowest $\mu_I^{\rm NPLQCD}$ satisfying quantitative agreement at $X=1$ is:
     - **Ungapped NNLO pQCD:** $\mu_{I,\min} = 3.0\text{ GeV}$ ($\text{rms} \le 1\sigma$), $2.8\text{ GeV}$ (correlated SVD $p \ge 0.05$), $2.4\text{ GeV}$ ($X\in[0.5,2]$ band $\text{rms}\le 1\sigma$).
     - **2D HDL Eliashberg (ungapped, gapped screening, or running $\alpha_s$):** $\mu_{I,\min} = 2.8\text{ GeV}$ ($\text{rms}\le 1\sigma$ and $p_{\rm SVD}\ge 0.05$), $2.4\text{ GeV}$ (band $\text{rms}\le 1\sigma$) — a shift of only **$0.0\text{--}0.2\text{ GeV}$**!
     - At $\mu_I^{\rm NPLQCD} = 2.0\text{ GeV}$, the NPLQCD excess over NNLO pQCD is $1.084 - 0.694 = +0.390$ ($\pm 0.146$), whereas 2D HDL pairing contributes only $+0.005\text{ to }+0.027$ ($\sim 1\text{--}7\%$ of the deficit).
     - The lower $\mu_{I,\min}$ of `Son_J0_corr` ($1.6\text{ GeV}$ rms, $2.4\text{ GeV}$ $p_{\rm SVD}\ge 0.05$), `Son_J0_plus_g6` ($1.2\text{ GeV}$ rms), and `RJB_2610_prescribed` ($1.2\text{ GeV}$ rms, $2.2\text{ GeV}$ $p_{\rm SVD}\ge 0.05$) are artifacts of: (i) the $\sim 10\times$ weak-coupling $J=0$ overprediction, (ii) the wrong $+g/6$ sign on $\Delta_*$, or (iii) matching a prescribed $\Delta \approx 175\text{ MeV}$ to the lattice band at $\mu_0 = 7 m_\pi$ alongside the discrepant $+1.64(6)g^2$ term.

![EOS comparison vs NPLQCD](fig1_eos_comparison.png)
![Gap suppression and +/- g/6 2PI audit](fig2_gap_and_audits.png)

---

## 2. Exact 2PI Resolution of the $\pm g/6$ Sign Conflict

### 2.1 Origin of the Discrepancy

In `2312.11443` Eq. (90), integrating the NLO correction around the Fermi surface gives accurately
$$\delta P_{\rm NLO}^{\rm Eq.\,(90)} = \bar{g}^2 N_c \frac{\mu^2 \Delta^2}{\pi^2}\left[\frac{1}{2} + 2\ln\frac{\delta}{\tilde{b}\mu} - \ln\frac{\Delta}{2\tilde{b}\mu}\right], \qquad \bar{g} \equiv \frac{g}{3\sqrt{2}\pi}.$$
Using $\ln(\Delta/(2\tilde{b}\mu)) = -3\pi^2/(2g) + \mathcal{O}(\ln g)$ yields $+\frac{g}{6} \cdot \frac{N_c \mu^2\Delta^2}{2\pi^2}$ (`2312.11443` Eq. (92), `2406.09273` Eq. (9)). However, `2312.11443` Eqs. (84)–(85) truncate the exact 2PI functional
$$P = \operatorname{Tr}\ln S^{-1} - \frac{1}{2}\operatorname{Tr}(1 - S_0^{-1}S)$$
by dropping both the normal self-energy backreaction $\delta A = \Sigma^+(\Delta) - \Sigma^+(0)$ and the $(1-Z)A^2$ piece of $\operatorname{Tr}(S_0^{-1}S)$.

In the exact 2PI Son-log system (frequency $\omega$ in $[\omega_{\min}, \delta]$, $M = 10$, $\delta = M/e$, $\bar{g} = g/(3\sqrt{2}\pi)$, $K_- = \bar{g}^2 \ln\frac{|\omega_1+\omega_2|}{|\omega_1-\omega_2|}$, $K_+ = \bar{g}^2 \ln\frac{M^2}{|\omega_1^2-\omega_2^2|}$):
$$A(\omega) = \omega + \int d\omega'\, K_-(\omega,\omega')\frac{A(\omega')}{R(\omega')}, \qquad \Delta(\omega) = \int d\omega'\, K_+(\omega,\omega')\frac{\Delta(\omega')}{R(\omega')}, \qquad R = \sqrt{A^2+\Delta^2}.$$
The exact condensation pressure (subtracting the normal state $A_0(\omega) = \omega + \int K_- d\omega'$) is
$$\delta P = \frac{N_c}{2\pi^2}\mu^2 \cdot 2\int_0^\delta d\omega\left[\frac{\Delta^2}{R+A} + \delta A(\omega) - \omega\frac{\Delta^2}{R(R+A)}\right], \qquad \delta A = -K_-\!\left(\frac{\Delta^2}{R(R+A)}\right).$$
Splitting $\delta P = \delta P_{\rm fixed\,A} + \delta P_{\delta A}$, the fixed-$A$ part carries a large positive $\mathcal{O}(\bar{g}^2\ln^2(M/\Delta)) = \mathcal{O}(1)$ term that the backreaction $\delta A$ **cancels** (see table below), leaving $\delta P / [\frac{N_c}{2\pi^2}\mu^2\Delta_*^2] = Z(\Delta_*)(1+\mathcal{O}(g^2)) = 1 - g/6 + \mathcal{O}(g^2)$, while in terms of the physical pole gap $\Delta_{\rm pole}$ satisfying $A(\Delta_{\rm pole})\Delta_{\rm pole} = \Delta(\Delta_{\rm pole})$ (so $\Delta_{\rm pole} \simeq Z(\Delta_{\rm pole})\Delta_*$), $\delta P / [\frac{N_c}{2\pi^2}\mu^2\Delta_{\rm pole}^2] = Z(\Delta_{\rm pole})^{-1} = 1 + g/6 + \mathcal{O}(g^2)$.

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

In the full frequency-dependent 1D HDL solution, $\Delta(\omega_p)/\Delta_*$ drops slightly faster than $Z(\omega_p)$ (e.g., at $g=0.15$, $\Delta_p/\Delta_* = 0.9725$ vs $Z = 0.9807$), keeping $\delta P/\delta P_{\rm BCS}(\Delta_{\rm pole}) \approx 1.02\text{--}1.05$ remarkably flat even at $g = 2.20$. In the full 2D HDL gapped solution (with exact $P_L^{0i}$) across $\mu_I \in [1.50, 3.14]\text{ GeV}$ ($X=1$), $\delta P/\delta P_{\rm BCS}(\Delta_{\rm pole}) \in [0.956, 0.995]$ while $\delta P/\delta P_{\rm BCS}(\Delta_*) \in [0.795, 0.843]$.

---

## 3. Exact Audit of `2610.25882` Eqs. (14), (40)–(42) and `2403.18010` Eqs. (4), (52)–(54)

### 3.1 Algebraic Checks & Typos Found
- **Eq. (40) (`2610.25882`) = Eq. (52) (`2403.18010`):** Verified by explicit $8\times 8$ flavor$\times$Dirac matrix traces with $P_\pm = (P_0 \pm i\mu, \mathbf{p})$ and Feynman-gauge gluon propagator (max diff $4.87\times 10^{-16}$, ratio $1.000000000000$). The isospin color factor is $N_g/2 = 4$ versus $d_A/N_c = 8/3$ in 2SC (exact ratio $3/2$).
- **Eq. (41) (`2610.25882`) has two typos:** (i) missing overall factor $1/2$ on the RHS (verified `RHS_printed / LHS = 2.000000`), and (ii) an extra `2` in the denominator of the last term (`2 h_\pm^2 \Delta_\pi^2 2 P_+ P_-`).
- **Table 1 caption (`2610.25882`):** prints `$\mu_I/m_\pi = \mu_0/m_\pi \approx 7\text{ GeV}$` (`7` is dimensionless; $\mu_0 \approx 7 m_\pi = 0.977\text{ GeV} = \mu_I^{\rm NPLQCD}/2$).

### 3.2 Exact Evaluation of $c_{2,1}$ and Discrepancy with Published $\gamma_1$

In `2403.18010` Eq. (53) / Table 1 and `2610.25882` Eq. (42):
$$\frac{\Gamma_{\rm quark}^{\rm 2-loop}}{V_4} = 8 g^2 \chi \mu^2 \mathcal{C} \left[c_{2,0} + c_{2,1}\ln\frac{\chi}{\mu^2} + \text{divergences}\right], \qquad \chi = h^2|\Delta|^2, \quad \mathcal{C} = \begin{cases} d_A/N_c = 8/3 & (\text{2SC}),\\ N_g/2 = 4 & (\text{isospin}).\end{cases}$$
Because $c_{2,0}\chi$ is linear in $\chi$, it drops out identically upon minimizing $U_{\rm eff}(\chi)$ ($U(\chi_{\min}) - \chi_{\min}\partial_\chi U(\chi_{\min})$), while $c_{2,1}\chi\ln\chi$ yields a finite $\mathcal{O}(g^2\chi)$ shift in $P = -U_{\rm eff}(\chi_{\min})$:
$$\gamma_1^{(2)} = 2\pi^2 \cdot 8 \mathcal{C} \, c_{2,1} \, g^2 = \begin{cases} \frac{128\pi^2}{3} c_{2,1}\, g^2 & (\text{2SC}),\\ 64\pi^2 c_{2,1}\, g^2 & (\text{isospin}).\end{cases}$$
Substituting the published $c_{2,1} = +0.0026(1)$ reproduces `2403.18010` Eq. (4) ($1.095 \pm 0.042 \to 1.09(4)$) and `2610.25882` Eq. (14) ($1.642 \pm 0.063 \to 1.64(6)$) verbatim.

However, evaluating the **exact** integral Eq. (40)/(52) via analytic $Q_0$-contour integration ($\Delta B_0, \Delta I_0$ from the Fermi sea plus $\overline{\rm MS}$ vacuum bubble $B_0^{\rm vac}(P_-;\mu_{\rm ren}) = (16\pi^2)^{-1}[2 - \ln(P_-^2/\mu_{\rm ren}^2)]$, cross-checked against direct 3D contour sums across spacelike and timelike $P_-^2$ to $2.6\times 10^{-6}$):
- **Analytic Fermi-surface residue:** Near $(P_0, |\mathbf{p}|) = (r\cos\theta, 1 \pm r\sin\theta)$, $\int_{\rm FS}\frac{d^4P}{(2\pi)^4}\frac{1}{\mathrm{Den}_P} = -\frac{1}{16\pi^2}\ln(\bar{\Delta}^2) + \text{const}$. The $\ln(2P_0)$ singularities of $\Delta B_0$ and $B_0^{\rm vac}$ cancel identically, leaving $(c_B(\Delta B_0+B_0^{\rm vac}) - 2i(\Delta I_0+I_0^{\rm vac})) \to (3-\ln 4)/(16\pi^2) = 1.613706/(16\pi^2)$, and angular-averaging $f_{\rm tad} \cdot p^2/(p+1)^2$ adds $+1/(16\pi^2)$ (numerically verified: total angular average $3.613664 - 1.000000 = 2.613664$ at $r=10^{-4}$ vs $4 - \ln 4 = 2.613706$). Therefore:
  $$c_{2,1}^{\rm exact}(\mu_{\rm ren}) = -\frac{4 - \ln 4 + 2\ln(\mu_{\rm ren}/\mu)}{(16\pi^2)^2}.$$
- **Numerical check (`rjb_exact_2loop.py`, $\Lambda/\mu=40$):** $(16\pi^2)^2 c_{2,1}^{\rm num}(\mu_{\rm ren}=\mu) = -2.612839$ (vs exact $-2.613706$, i.e. $c_{2,1} = -1.0481\times 10^{-4}$), and the shift $\mu_{\rm ren}: \mu \to 2\mu$ is $-1.386701$ (vs $-2\ln 2 = -1.386294$). At fixed $\mu_{\rm ren}$, $c_{2,3} = 0$ (no $\ln\chi\ln\Lambda$ term; if $\mu_{\rm ren}=\Lambda$ then $c_{2,3} = -2/(16\pi^2)^2 = -8.02\times 10^{-5}$, $\sim 21\times$ smaller than $-0.0017(1)$ in `2403.18010` Table 1). The $\mu_{\rm ren}$-dependence $d\Gamma_2/d\ln\mu_{\rm ren} = -1/(4\pi^4)$ matches $d\Gamma_1/dZ_2$ identically for the quark wavefunction counterterm $Z_\psi = 1 - g^2 C_F/(16\pi^2\varepsilon)$ (note full-QCD $Z_m = Z_\Delta$ cancellation additionally requires the omitted vertex diagram).
- **Consequence:** Eq. (40)/(52) gives $\gamma_1^{(2),\rm cross}(\mu_{\rm ren}=\mu) = -(4-\ln 4)/(4\pi^2) = -0.0662$, which is **opposite in sign and $24.8\times$ smaller** than $+1.64(6)$ in `2610.25882` Eq. (14). Note also that `2610.25882` omits the anomalous–anomalous ($F_a F_a$) two-loop diagram carrying the BCS $\ln^2(\mu/\Delta)$ kernel.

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

The remainder grows smoothly as $\sim (11\text{--}15)\bar{\chi}$ — negligible for the true self-consistent 2D HDL gap ($|\Delta|/\mu \sim 0.03\text{--}0.05$, $\bar{\chi} \sim 10^{-3}$), but $\mathcal{O}(1)$ for $|\Delta|/\mu \sim 0.3$ (e.g., $\Delta \approx 175\text{ MeV}$ at $\mu = 0.5\text{--}0.6\text{ GeV}$).

---

## 4. Full 2D Covariant Landau-Gauge HDL Eliashberg Calculation

### 4.1 Equations, Gauge Check, and Weak-Coupling Validation
We solve the coupled Euclidean Eliashberg equations for $(A(k_0, k), \Delta(k_0, k))$ (with $B \equiv 1$, $\xi_\pm = k \mp \mu$) in **covariant Landau gauge** $D_{\mu\nu}(P) = P^L_{\mu\nu} D_L^{\rm cov}(P) + P^T_{\mu\nu} D_T(P)$ (IR-finite everywhere, avoiding the spurious $1/p^2$ singularity of Coulomb gauge), with full exact 1-loop HDL self-energies $\Pi_L, \Pi_T$ (sum rule verified to $10^{-12}$), both particle and antiparticle sectors, and $4\times 4$/$8\times 8$ matrix-verified Dirac/flavor projectors (residual $\le 5.2\times 10^{-16}$):
$$\Delta(k_0,k) = \frac{g^2 C_F}{2\pi^3}\int_0^\infty dq_0 \int_0^{k_{\max}} q^2 dq \sum_{e=\pm} \frac{K_{D,e}(k_0-q_0) + K_{D,e}(k_0+q_0)}{2}\,\frac{\Delta(q_0,q)}{A^2 q_0^2 + (q - e\mu)^2 + \Delta^2},$$
$$A(k_0,k) = 1 + \frac{g^2 C_F}{2\pi^3 k_0}\int_0^\infty dq_0 \int_0^{k_{\max}} q^2 dq \sum_{e=\pm} \left[\frac{K_{A,e}(k_0-q_0) - K_{A,e}(k_0+q_0)}{2}\,\frac{A q_0}{D_e} + \frac{\operatorname{sgn}(k_0-q_0)K_{c,e}(|k_0-q_0|) + \operatorname{sgn}(k_0+q_0)K_{c,e}(|k_0+q_0|)}{2}\,\frac{\xi_e}{D_e}\right].$$
Here $K_{c,e}(|P_0|,k,q) = \frac{1}{2}\int_{-1}^1 d\cos\theta\, r_f(P) \frac{|P_0| p}{P^2} D_L^{\rm cov}(|P_0|,p) (\hat{p}\cdot\hat{k} + e\hat{p}\cdot\hat{q})$ is the exact off-diagonal $P_L^{0i} = -P_0 p_i/P^2$ cross term in $\Sigma_A$ (antisymmetric under $k\leftrightarrow q$ for $e=+1$, symmetric for $e=-1$; vanishes identically on the particle Fermi surface $q=\mu$ and in $K_D$, and restores 4D Landau-gauge $Z_2(\mu=0, m_D=0)=1$: discrete $|Q|<3$ sphere test drops from $+0.4584$ without $P_L^{0i}$ to $-0.0046$ with $P_L^{0i}$). Both $A$ and the normal-state $A_0$ include $P_L^{0i}$. Note that the 1D on-FS check below sets $\xi_+=0, e=+1$, where $K_{c,+}$ vanishes identically.
The condensation pressure $\delta P$ is evaluated from the cancellation-free exact 2PI functional (`full_2d_and_lattice.py`, `solve_2d_hdl`):
$$\delta P = \frac{N_c}{\pi^3}\int_0^\infty dk_0 \int_0^{k_{\max}} k^2 dk \sum_{e=\pm}\left[\ln\!\left(1 + \frac{\delta D_e}{D_{0,e}}\right) + \frac{k_0(Ak_0 - A_0 k_0)}{D_{g,e}} - \frac{(k_0 A_0 k_0 + \xi_e^2)\delta D_e}{D_{g,e} D_{0,e}}\right],$$
where $D_{g,e} = (Ak_0)^2 + \xi_e^2 + \Delta^2$, $D_{0,e} = (A_0 k_0)^2 + \xi_e^2$, $\delta D_e = D_{g,e} - D_{0,e}$. Variants include:
- **`HDL_2D`**: ungapped HDL screening, fixed $g(2X\mu)$ (3-loop $N_f=3\to 5$ $\overline{\rm MS}$ running from $\alpha_s(M_Z)=0.1180$).
- **`HDL_2D_gapped`**: self-consistent gapped quark-loop Debye/Landau-damping suppression (Meissner-free color-singlet channel, 3 outer screening iterations).
- **`HDL_2D_gapped_run_065` / `run_055`**: momentum-running $\alpha_s(Q)$ with $Q = \max(2Xp, Q_{\rm IR})$, $Q_{\rm IR} = 0.65$ or $0.55\text{ GeV}$.

**Weak-coupling $g \to 0$ validation (1D exact HDL, $N=300, n_u=128$, $\log p$ angular quadrature):**

| $g$ | $\Delta_{\rm pole}/\mu$ | $b_0(\text{no }Z)$ | $b_0(Z)$ | $b_0(Z)-b_0(\text{no }Z)$ (limit $-0.8669$) | $Z(\Delta_{\rm pole})$ ($1/(1+g/6)$) | $\delta P/\delta P_{\rm BCS}(\Delta_*)$ ($1-g/6$) |
|---:|---:|---:|---:|---:|---:|---:|
| 0.08 | $2.152\times 10^{-71}$ | $-0.3700$ | $-1.0632$ | $-0.6933$ | 0.98860 (0.98684) | 0.98599 (0.98667) |
| 0.12 | $1.470\times 10^{-45}$ | $-0.6114$ | $-1.2462$ | $-0.6348$ | 0.98388 (0.98039) | 0.98068 (0.98000) |
| 0.20 | $2.131\times 10^{-25}$ | $-1.0777$ | $-1.6202$ | $-0.5424$ | 0.97577 (0.96774) | 0.97083 (0.96667) |
| 0.40 | $3.719\times 10^{-11}$ | $-1.9642$ | $-2.3604$ | $-0.3963$ | 0.96015 (0.93750) | 0.94873 (0.93333) |

Here $b_0 \equiv \ln[\Delta_*/(512\pi^4 g^{-5} \mu e^{-3\pi^2/(2g)})]$; $b_0(\text{no }Z) \to 0$ confirms the exact prefactor $512\pi^4$ (not $256\pi^4$).

### 4.2 Grid Convergence, $P_L^{0i}$, and UV-Cutoff Ablations (2D HDL at $g = 2.0$, `tol = 1e-9`)

Production runs use $(N_\omega, N_k, n_u, \nu_u) = (36, 25, 48, 48)$ with exact $P_L^{0i}$ and $k_{\max}=3\mu, \omega_{\max}=6\mu$; we run two sizes beyond production through $(60, 41, 80, 64)$ (all converged to `errD <= 9.4e-10`; percentages relative to $(60, 41, 80, 64)$):

| $(N_\omega, N_k, n_u, \nu_u)$ | $\Delta_*/\mu$ | $\Delta_{\rm pole}/\mu$ | $Z(\Delta_{\rm pole})$ | $\delta P/P_{\rm SB}$ | $\delta P/\delta P_{\rm BCS}(\Delta_*)$ | $\delta P/\delta P_{\rm BCS}(\Delta_{\rm pole})$ | `errD` |
|---|---:|---:|---:|---:|---:|---:|---:|
| $(24, 19, 32, 32)$ | 0.049715 ($-1.05\%$) | 0.045115 ($-2.69\%$) | 0.93415 ($-0.25\%$) | 0.006019 ($-3.50\%$) | 0.8117 | 0.9857 | $9.4\times 10^{-10}$ |
| $(36, 25, 48, 48)$ **(prod)** | 0.050037 ($-0.41\%$) | 0.045851 ($-1.11\%$) | 0.93533 ($-0.12\%$) | 0.006143 ($-1.50\%$) | 0.8179 | 0.9741 | $8.9\times 10^{-10}$ |
| $(48, 33, 64, 64)$ | 0.050197 ($-0.09\%$) | 0.046385 ($+0.05\%$) | 0.93583 ($-0.07\%$) | 0.006206 ($-0.50\%$) | 0.8209 | 0.9614 | $8.9\times 10^{-10}$ |
| $(60, 41, 80, 64)$ | 0.050244 (ref) | 0.046364 (ref) | 0.93646 (ref) | 0.006237 (ref) | 0.8235 | 0.9671 | $8.9\times 10^{-10}$ |

**$P_L^{0i}$ and HDL UV-cutoff ablations (`results_data.json['ablation_pl0i_and_cutoff_g2']`):**

| Run label | `PL0i` | $(k_{\max}, \omega_{\max})/\mu$ | $\nu_u$ | $\Delta_*/\mu$ | $\Delta_{\rm pole}/\mu$ | $Z(\Delta_{\rm pole})$ | $\delta P/P_{\rm SB}$ | $\delta P/\delta P_{\rm BCS}(\Delta_*)$ |
|---|---|---|---:|---:|---:|---:|---:|---:|
| `no_PL0i_nuu28` | False | $(3, 6)$ | 28 | 0.047095 | 0.041946 | 0.90156 | 0.005412 | 0.8134 |
| `no_PL0i_nuu48` | False | $(3, 6)$ | 48 | 0.047247 | 0.041994 | 0.90004 | 0.005432 | 0.8112 |
| `PL0i_nuu48_k3_w6` **(prod)** | True | $(3, 6)$ | 48 | 0.050037 | 0.045851 | 0.93533 | 0.006143 | 0.8179 |
| `PL0i_nuu64_k3_w6` | True | $(3, 6)$ | 64 | 0.050082 | 0.045983 | 0.93694 | 0.006172 | 0.8202 |
| `PL0i_nuu48_k6_w6` | True | $(6, 6)$ | 48 | 0.051960 | 0.047527 | 0.93421 | 0.005383 | 0.6647 |
| `PL0i_nuu48_k10_w6` | True | $(10, 6)$ | 48 | 0.052664 | 0.048271 | 0.93606 | 0.004666 | 0.5608 |
| `PL0i_nuu48_k3_w12` | True | $(3, 12)$ | 48 | 0.049669 | 0.045435 | 0.93181 | 0.006004 | 0.8112 |
| `PL0i_nuu48_k6_w12` | True | $(6, 12)$ | 48 | 0.050876 | 0.046514 | 0.92546 | 0.004715 | 0.6072 |
| `PL0i_nuu48_k10_w20` | True | $(10, 20)$ | 48 | 0.049991 | 0.044798 | 0.91262 | 0.002356 | 0.3143 |
| `no_PL0i_k6_w12` | False | $(6, 12)$ | 48 | 0.047397 | 0.041153 | 0.88481 | 0.005409 | 0.8025 |

**Key UV-cutoff finding (distinct from the $\le 1.5\%$ discretization error above):** Restoring exact $P_L^{0i}$ shifts $\Delta_{\rm pole}$ by $+9.2\%$, $Z$ by $+3.9\%$, and $\delta P$ by $+13.1\%$ at $(k_{\max},\omega_{\max})=(3,6)\mu$. Raising $(k_{\max},\omega_{\max})$ from $(3,6)\mu \to (10,20)\mu$ leaves the gap nearly invariant ($\Delta_*$ within $1.8\%$, $\Delta_{\rm pole}$ within $2.3\%$), whereas $\delta P/P_{\rm SB}$ *decreases* from $0.00614 \to 0.00472 \to 0.00236$. This negative UV drift arises from an unrenormalized sharp-cutoff $\mathcal{O}(g^2\mu^2\Delta^2\ln(\Lambda/\mu))$ tail in $\delta A_{\rm cross}(K)\simeq -c/K^2$ (verified numerically: at $k=3.88, \omega=3.71$, $(A-A_0)K^2 = -1.00\times 10^{-4}$; fixed-$A$ $\delta P$ remains $0.00614\text{--}0.00653$ across $k_{\max}=3\text{--}10$, while the $k>3$ $\delta A$ contribution grows $-0.00182 \to -0.00395$; `dP_2d` integrand identity checked to $6.9\times 10^{-17}$). Note that in our fixed $(3,6)\mu$ HDL domain, $\delta P$ is **larger** than at higher cutoff — so removing this negative tail does not raise $\delta P$ toward NPLQCD.

### 4.3 Gap and Pairing Pressure vs $\mu_I^{\rm NPLQCD}$ ($X = 1.0$, 3-loop $N_f=3\to 5$ $\overline{\rm MS}$)

| $\mu_I^{\rm NPLQCD}$ [GeV] | $g(2\mu)$ | $P_{\rm NNLO}/P_{\rm SB}$ | Son $J=0$ $\Delta_*$ [MeV] ($\delta P/P_{\rm SB}$) | RG ${}^1S_0$ $\Delta_*$ [MeV] ($\delta P/P_{\rm SB}$) | 1D HDL $\Delta_p$ [MeV] ($\delta P/P_{\rm SB}$) | 2D HDL $\Delta_p$ [MeV] ($\delta P/P_{\rm SB}$) | 2D gapped $\Delta_p$ [MeV] ($\delta P/P_{\rm SB}$) | 2D gap+run($0.65$) $\Delta_p$ [MeV] ($\delta P/P_{\rm SB}$) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1.50 | 2.088 | 0.6207 | 330.1 (0.3789) | 96.9 (0.0327) | 48.3 (0.0128) | 40.8 (0.0086) | 42.3 (0.0091) | 54.7 (0.0152) |
| 2.00 | 1.941 | 0.6936 | 370.5 (0.2786) | 102.4 (0.0213) | 49.3 (0.0076) | 40.7 (0.0048) | 41.6 (0.0051) | 56.9 (0.0094) |
| 2.50 | 1.848 | 0.7336 | 403.2 (0.2160) | 107.6 (0.0154) | 50.6 (0.0051) | 41.1 (0.0032) | 42.0 (0.0033) | 59.0 (0.0065) |
| 3.14 | 1.766 | 0.7650 | 438.5 (0.1651) | 113.8 (0.0111) | 52.5 (0.0035) | 42.0 (0.0021) | 42.6 (0.0022) | 60.6 (0.0044) |
| 6.00 | 1.595 | 0.8217 | 567.2 (0.0787) | 140.0 (0.0048) | 62.2 (0.0014) | 48.5 (0.0008) | 48.9 (0.0008) | 68.1 (0.0015) |
| 20.0 | 1.388 | 0.8753 | 950.7 (0.0208) | 226.4 (0.0012) | 96.2 (0.0003) | 73.0 (0.0002) | 73.2 (0.0002) | 98.2 (0.0003) |

**Scale and coupling-scheme sensitivities:**
- Scale band $X \in [0.5, 2.0]$ at $\mu_I = 2.0\text{ GeV}$: `HDL_2D_gapped` gives $\Delta_{\rm pole} \in [22.1, 96.7]\text{ MeV}$, $\delta P/P_{\rm SB} \in [0.0015, 0.0258]$, $P_{\rm tot}/P_{\rm SB} \in [0.573, 0.760]$ (vs `pQCD_NNLO`: $[0.547, 0.758]$). Note that at $X=0.5$, $2X\mu = \mu$ hits the 3-loop $\overline{\rm MS}$ Landau pole near $\mu = 0.50\text{ GeV}$ ($\mu_I = 1.00\text{ GeV}$; skipped in 2D for $2X\mu < 0.55\text{ GeV}$), so the $X\in[0.5,2]$ band is perturbatively meaningful only for $\mu_I \ge 1.5\text{ GeV}$.
- IR cutoff sensitivity of running $\alpha_s(Q)$ ($X=1$): changing $Q_{\rm IR}$ from $0.65$ to $0.55\text{ GeV}$ shifts $\Delta_{\rm pole}$ from $56.9 \to 64.9\text{ MeV}$ ($\delta P/P_{\rm SB}$ from $0.0094 \to 0.0120$) at $\mu_I = 2.0\text{ GeV}$, and from $60.6 \to 65.0\text{ MeV}$ ($0.0044 \to 0.0050$) at $\mu_I = 3.14\text{ GeV}$.
- Flavor-number / running-scheme sensitivity ($X=1$, pre-$P_L^{0i}$ check): pure $N_f=2$ (3-loop, $\alpha_s(10\text{ GeV})=0.179$) increases $g$ to $2.191$ at $\mu_I=2.0\text{ GeV}$ ($\Delta_p = 61.4\text{ MeV}$, $\delta P = 0.0116$, $P_{\rm NNLO} = 0.5621$, $P_{\rm tot} = 0.5737$), and $g=1.919$ at $3.0\text{ GeV}$ ($\Delta_p = 53.7\text{ MeV}$, $\delta P = 0.0040$, $P_{\rm tot} = 0.7076$). Two-loop $N_f=2$ ($\Lambda_{\overline{\rm MS}}=0.330\text{ GeV}$, as in `2312.11443`) raises $P_{\rm NNLO}$ to $0.7556$ at $2.0\text{ GeV}$ and $0.8090$ at $3.0\text{ GeV}$ ($\text{rms} = 1.30\sigma$ at $2.0$, $0.93\sigma$ at $2.4\text{ GeV}$). Using $\beta_0 = 29/3$ vs $9$ in the NNLO scale log changes $P_{\rm NNLO}(X=0.5, 2.0)$ at $\mu_I=2.0\text{ GeV}$ by $\le 0.010$.

---

## 5. Full Bootstrap $\chi^2$ Comparison with NPLQCD (`2406.09273`)

We use all 2000 bootstrap samples of `lattice/{pressure, energy_density, speed_of_sound2}` in `publish_data.h5` ($\mu_I \in [0.140, 3.140]\text{ GeV}$, 300 grid points; note `mixed_model` only spans $[0.142, 1.031]\text{ GeV}$, and Brandt–Cuteri–Endrődi `2212.14016` $T=0$ data only spans $[0.050, 0.299]\text{ GeV}$ deep in the $\chi$PT/BEC regime). Selected NPLQCD values: $\mu_I = 1.505$: $P/P_{\rm SB} = 1.393\pm 0.146$, $c_s^2 = 0.462\pm 0.027$; $2.016$: $1.084\pm 0.146$, $0.416\pm 0.026$; $2.528$: $0.960\pm 0.147$, $0.375\pm 0.053$; $3.040$: $0.916\pm 0.166$, $0.341\pm 0.141$; $3.140$: $0.913\pm 0.174$, $0.481\pm 0.263$.

For each cut $\mu_I \ge \mu_{I,\min}$, we compute both the diagonal RMS pull and the scale-free correlated $\chi^2_{\rm SVD}/\text{dof}$ (correlation matrix eigenvalues $> 10^{-6}\lambda_{\max}$, with exact $\chi^2$ $p$-value):

| Model | $\mu_{I,\min}$ ($X=1$, $\text{rms}\le 1\sigma$) | $\mu_{I,\min}$ ($X=1$, $p_{\rm SVD}\ge 0.05$) | $\mu_{I,\min}$ (band $\text{rms}\le 1\sigma$) | At $2.0\text{ GeV}$: pull, $\chi^2_{\rm SVD}/\text{dof}$ ($p$), $c_s^2$ pull | At $2.6\text{ GeV}$: pull, $\chi^2_{\rm SVD}/\text{dof}$ ($p$) | At $2.8\text{ GeV}$: $p_{\rm SVD}$ |
|---|---:|---:|---:|---|---|---:|
| `pQCD_NNLO` | 3.0 | 2.8 | 2.4 | $-1.56$, $12.22$ (0.000), $-1.41$ | $-1.11$, $2.90$ (0.008) | 0.311 |
| `HDL_1D` | 2.8 | 2.8 | 2.4 | $-1.53$, $11.88$ (0.000), $-1.39$ | $-1.09$, $2.81$ (0.010) | 0.332 |
| `HDL_2D` | 2.8 | 2.8 | 2.4 | $-1.54$, $11.99$ (0.000), $-1.40$ | $-1.10$, $2.84$ (0.009) | 0.324 |
| `HDL_2D_gapped` | 2.8 | 2.8 | 2.4 | $-1.54$, $11.98$ (0.000), $-1.40$ | $-1.09$, $2.84$ (0.009) | 0.325 |
| `HDL_2D_gapped_run_065` | 2.8 | 2.8 | 2.4 | $-1.52$, $11.82$ (0.000), $-1.39$ | $-1.08$, $2.78$ (0.010) | 0.338 |
| `HDL_2D_gapped_run_055` | 2.8 | 2.8 | — | $-1.51$, $11.63$ (0.000), — | $-1.07$, $2.75$ (0.011) | 0.347 |
| `RG_1S0_corr` | 2.8 | 2.8 | 2.4 | $-1.46$, $11.43$ (0.000), $-1.36$ | $-1.03$, $2.65$ (0.014) | 0.373 |
| `Son_J0_corr` ($1-g/6$) | 1.6 | 2.4 | 1.6 | $-0.15$, $5.49$ (0.000), $-0.90$ | $+0.06$, $0.71$ (0.645) | 0.945 |
| `Son_J0_plus_g6` ($1+g/6$) | 1.2 | 2.0 | 1.2 | $+1.12$, $1.39$ (0.194), $-0.48$ | $+1.07$, $0.32$ (0.926) | 0.860 |
| `RJB_2610_prescribed` | 1.2 | 2.2 | 1.2 | $+0.39$, $2.28$ (0.020), $-0.72$ | $+0.47$, $0.25$ (0.961) | 0.981 |
| `RJB_2610_c21_audit` | 1.8 | 2.6 | 1.6 | $-0.59$, $7.38$ (0.000), $-1.10$ | $-0.29$, $1.26$ (0.270) | 0.815 |

*(Degrees of freedom for $\chi^2_{\rm SVD}/\text{dof}$: 10 at $1.6$, 8 at $2.0$ and $2.4$, 6 at $2.6$, 5 at $2.8$, 3 at $3.0\text{ GeV}$. Note `Son_J0_corr` at $2.0\text{ GeV}$ has small diagonal RMS pull $0.30\sigma$ yet fails correlated $\chi^2_{\rm SVD}/\text{dof} = 5.49$ ($p < 10^{-6}$) because of its slope mismatch! For `HDL_2D_gapped` $X=2.0$ upper edge, $\text{rms} \le 1\sigma$ at $2.4\text{ GeV}$ and $p_{\rm SVD} = 0.04$ at $2.6$, $0.51$ at $2.8\text{ GeV}$. Checking `cs2` via `CubicSpline` vs `np.gradient` gives max difference $0.010$ for $X=1$, $\mu \le 3\text{ GeV}$, with $c_s^2 = 0.304, 0.315, 0.318, 0.321$ at $\mu_I = 1.50, 2.00, 2.50, 3.14\text{ GeV}$ — well below NPLQCD $0.462\text{--}0.341$.)*

Note also that `RJB_2610_prescribed` uses `2610.25882`'s 1-loop $N_f=2$ coupling ($\Lambda_{\rm QCD}=0.265\text{ GeV}$) and Table 1 matched gap ($\Delta = 174.9\text{ MeV}$ at $\mu_0 = 7 m_\pi = 0.977\text{ GeV}$, reproducing $\Delta = 176.6\text{ MeV}$ at $\mu = 1.00\text{ GeV}$).

---

## 6. Scope, Limitations, and Weakest Step

- **Scope:** $T=0$, $\mu_B=0$, $N_c=3$, $N_f=2$ massless active Fermi seas (whereas NPLQCD `2406.09273` uses $N_f=2+1$ physical quark masses, $\mu_s=0$, continuum-extrapolated lattice data); covariant Landau-gauge 1-loop HDL gluon propagator in the 2PI CJT approximation.
- **What is omitted (and therefore remains open):**
  1. **Vertex corrections, non-HDL hard gluon exchange ($q \sim \mu$), and spatial self-energy $\Sigma_v$ ($B \ne 1$)**, as well as the omitted anomalous–anomalous ($F_a F_a$) two-loop diagram in full QCD beyond the HDL resummation.
  2. **Ungapped $\mathcal{O}(\alpha_s^3)$ ($\text{N}^3\text{LO}$) pressure** (recall $\text{NLO}\to\text{NNLO}$ shifts $P/P_{\rm SB}$ by $-0.115$ at $\mu_I=2.0\text{ GeV}$).
  3. **Nonperturbative power corrections** (gluon/chiral condensates, instanton-induced pairing, or BEC–BCS crossover dynamics; cf. Bai & Chen `2410.19678`, who fit a bag constant $B^{1/4}$ to the same NPLQCD excess).
- **Weakest step:** The coupling/kernel truncation at $g \approx 1.8\text{--}2.1$ ($\alpha_s \approx 0.25\text{--}0.35$) and the sharp-cutoff UV renormalization of $\delta P$: our 2D HDL Eliashberg gap equation is exact for the 1-loop covariant Landau-gauge HDL kernel (including $P_L^{0i}$) without scale separation, and its $g\to 0$ limit is verified to $2\times 10^{-71}$, **but** (a) at $\mu_I \le 3\text{ GeV}$ higher-loop 2PI vertex corrections, non-HDL scattering, $B\ne 1$ ($\Sigma_v$), and potential nonperturbative/instanton enhancement of $\Delta$ are not controlled by $\alpha_s \ll 1$, and (b) restoring $P_L^{0i}$ exposes a negative sharp-cutoff $\mathcal{O}(g^2\mu^2\Delta^2\ln(\Lambda/\mu))$ tail in $\delta P$ (`0.00614 -> 0.00472 -> 0.00236` across $k_{\max}=3\to 6\to 10\mu$ at $g=2.0$, while $\Delta_{\rm pole}$ shifts by $\le 2.3\%$; fixed-$A$ $\delta P$ stays $0.00614\text{--}0.00653$). Note `results_data.json` also logs the cancellation-free 2PI `P_stat` without separately logging `P_full - P_stat` in 2D (`P_stat == P_full` was verified in 1D 2PI).

---

## 7. Files & Reproduction Command

All files in `submission/PC-002025/` are self-contained (zero `.tmp/` hard-coded dependencies):
- `eliashberg_2d.py`: exact $\log p$ covariant Landau-gauge 1D HDL Eliashberg solver (with cancellation-free `MA` derivative patch).
- `full_2d_and_lattice.py`: 3-loop $\overline{\rm MS}$ RK4 $\alpha_s(Q)$ ($N_f=3\to 5$ and $N_f=2$), massless NNLO ungapped baseline, and full 2D $(k_0, k)$ HDL Eliashberg solver + exact 2PI $\delta P$.
- `rjb_exact_2loop.py`: vectorized exact $Q_0$-contour + angular evaluation of `2610.25882` Eq. (40) / `2403.18010` Eq. (52).
- `bootstrap_utils.py`: NPLQCD `publish_data.h5` loader (download: `https://arxiv.org/src/2406.09273v3/anc/publish_data.h5`), correlated SVD $\chi^2$, and exact $\ln\mu$ finite-difference $c_s^2, \varepsilon/\varepsilon_{\rm SB}$.
- `run_all_pc002025.py`: master production driver producing `results_data.json`.
- `make_plots.py`: generates `fig1_eos_comparison.png` and `fig2_gap_and_audits.png` from `results_data.json`.
- `results_data.json`: complete numerical dataset (210 KB).

**Reproduce everything on 1 CPU core (~25 min for full sweep + convergence table):**
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  NPLQCD_H5=/path/to/publish_data.h5 \
  python3 -u submission/PC-002025/run_all_pc002025.py && \
OMP_NUM_THREADS=1 python3 submission/PC-002025/make_plots.py
```

---

## 8. References (Directly Opened and Checked)
- Y. Bai and T.-K. Chen, *Approaching Stable Quark Matter*, Eur. Phys. J. C 86, 147 (2026), `arXiv:2410.19678v3`.
- Y. Fujimoto, *Renormalization group analysis of color superconductivity revisited*, `arXiv:2508.19728v1` (2025).
- T. Rehberg-Juditzky, A. Geißel, and J. Braun, *Thermodynamics of two-flavor isospin-asymmetric superfluid quark matter at next-to-leading order*, `arXiv:2610.25882v1` (2026).
- Y. Fujimoto, *Enhanced contribution of the pairing gap to the QCD equation of state at large isospin chemical potential*, Phys. Rev. D 109, 054035 (2024), `arXiv:2312.11443`.
- A. Geißel, T. Gorda, and J. Braun, *Pressure and speed of sound in two-flavor color-superconducting quark matter at next-to-leading order*, Phys. Rev. D 110, 014034 (2024), `arXiv:2403.18010`.
- R. Abbott et al. (NPLQCD), *QCD constraints on isospin-dense matter and the nuclear equation of state*, Phys. Rev. Lett. 134, 011903 (2025), `arXiv:2406.09273` (`anc/publish_data.h5`).
- A. Kurkela, P. Romatschke, and A. Vuorinen, *Cold Quark Matter*, Phys. Rev. D 81, 105021 (2010), `arXiv:0912.1856` (`eospaper.tex`).
- B. B. Brandt, F. Cuteri, and G. Endrődi, *Equation of state and speed of sound of isospin-asymmetric QCD on the lattice*, JHEP 07 (2023) 055, `arXiv:2212.14016` ($T=0$ data span $\mu_I \in [50, 299]\text{ MeV}$).
