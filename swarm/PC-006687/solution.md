# Matching Chiral EFT Three-Neutron Forces to Threshold Parameters $(c_A, c_B)$ of the Relativistic Three-Neutron $K$ Matrix

## 1. Summary of Main Results

In the relativistic field-theory (RFT) three-neutron formalism of Draper, Hansen, Romero-López, and Sharpe (arXiv:2303.10219) and its implementation by Schaaf and Sharpe (arXiv:2512.24508), the nonrelativistic threshold expansion of the divergence-free lab-frame three-neutron $K$ matrix is
$$
M_N^2 \mathcal{K}_{\mathrm{df},3}^{\mathsf{lab}} = \frac{1}{\Lambda_{\mathrm{EFT}}^2}\left(c_A \mathcal{K}_A + c_B \mathcal{K}_B\right) + \mathcal{O}\!\left(\frac{p^4}{\Lambda_{\mathrm{EFT}}^4}\right),
$$
where
$$
\mathcal{K}_A = \overline{\mathcal{A}}\!\left[\chi_p^\dagger (\boldsymbol{\sigma}\cdot\mathbf{p})(\boldsymbol{\sigma}\cdot\mathbf{k})\chi_k\,\chi_{a'}^\dagger \chi_a\,\chi_{b'}^\dagger \chi_b\right], \qquad
\mathcal{K}_B = \overline{\mathcal{A}}\!\left[(\mathbf{p}\cdot\mathbf{k})\,\chi_p^\dagger \chi_k\,\chi_{a'}^\dagger \chi_a\,\chi_{b'}^\dagger \chi_b\right],
$$
and $\overline{\mathcal{A}}$ antisymmetrizes separately over outgoing $\{\mathbf{p},\mathbf{a}',\mathbf{b}'\}$ and incoming $\{\mathbf{k},\mathbf{a},\mathbf{b}\}$ labels (36 terms, no $1/6$ prefactor; verified to $<10^{-14}$ against Appendices B and C of arXiv:2512.24508 in both CM and moving frames). The sign convention is $\mathcal{K}_2>0$ attractive and $c_{A,B}>0$ attractive, with $\det[1 + \mathcal{K}_{\mathrm{df},3} F_3] = 0$.

Using the exact RFT on-shell subtraction $\mathcal{K}_{\mathrm{df},3} = \mathrm{Re}[\mathcal{M}_3 - \mathcal{A}\{\mathcal{D}_\infty^{(u,u)}\}] + \text{(}\rho\text{-terms)}$ and smooth spectator cutoff $H(\mathbf{k}) = J(z(\sigma_k))$ from arXiv:2512.24508, we derive and numerically verify **three distinct classes** of chiral EFT contributions (reported below at $\Lambda_{\mathrm{EFT}} = M_\pi = 138.03\text{ MeV}$ with isosymmetric parameters $M_N = 938.918\text{ MeV}$, $F_\pi = 92.4\text{ MeV}$, $g_A = 1.29$ from Reinert, Krebs, and Epelbaum, arXiv:1711.08821; the arXiv:2512.24508 parameter choice $M_\pi/M_N = 0.15$, $g_A = 1.276$ is tabulated in Sec. 3):

1. **Irreducible chiral 3N forces ($\mathrm{N}^2\mathrm{LO}$ and $\mathrm{N}^3\mathrm{LO}$, $H$-independent at tree/1PI level since $H(\mathbf{p})=H(\mathbf{k})=1$ near threshold):**
   - At $\mathrm{N}^2\mathrm{LO}$ ($\nu=3$), $c_4$, $c_D$, $c_E$ vanish identically by isospin/Pauli exclusion and $c_3$ starts at $\mathcal{O}(p^4)$. **Only $c_1$ contributes, exclusively to $c_A$:**
     $$
     c_A^{(3)} = \frac{4 g_A^2 M_N^5 c_1}{F_\pi^4}\left(\frac{\Lambda_{\mathrm{EFT}}}{M_\pi}\right)^2, \qquad c_B^{(3)} = 0.
     $$
     For set 1 (Roy-Steiner) $c_1 = -0.74\text{ GeV}^{-1}$, $c_A^{(3)} = -4.93\times 10^4$ (repulsive); for set 2 (Büttiker-Meißner) $c_1 = -0.81\text{ GeV}^{-1}$, $c_A^{(3)} = -5.40\times 10^4$. The large numerical magnitude arises solely from normalizing $M_N^2 \mathcal{K}_{\mathrm{df},3}$ by $M_\pi^{-2}$ rather than the chiral scale $(F_\pi^4 \Lambda_\chi)^{-1}$, since $(M_N/F_\pi)^4 \approx 1.07\times 10^4$ while $4 g_A^2 c_1 M_N = -4.62$.
   - At $\mathrm{N}^3\mathrm{LO}$ ($\nu=4$), the parameter-free long-range 3N forces ($V_{2\pi}^{(4)}$, $V_{2\pi\text{-}1\pi}^{(4)}$, $V_{\mathrm{ring}}^{(4)}$ diagrams (1–2), and Weinberg–Tomozawa ring diagram $V_{\mathrm{ring}}^{(5),\mathrm{WT}}$ from Bernard, Epelbaum, Krebs, and Meißner, arXiv:0712.1967) give:
     $$
     \delta c_A^{(4),\mathrm{LR}} = \frac{g_A^4 M_N^5 M_\pi}{\pi F_\pi^6}\left(-\frac{1}{16}-\frac{5}{64}+\frac{9}{32}-\frac{35 g_A^2}{768}+\frac{1}{64}\right)\left(\frac{\Lambda_{\mathrm{EFT}}}{M_\pi}\right)^2, \qquad
     c_B^{(4),\mathrm{LR}} = \frac{g_A^4 M_N^5 M_\pi}{\pi F_\pi^6}\left(\frac{15 g_A^2}{512}-\frac{41}{768}\right)\left(\frac{\Lambda_{\mathrm{EFT}}}{M_\pi}\right)^2.
     $$
     With $\mathrm{N}^3\mathrm{LO}$ set 1 $c_1 = -1.07\text{ GeV}^{-1}$, $c_A^{(3+4),\mathrm{LR}} = -5.98\times 10^4$ (a $+21.3\%$ shift relative to $\mathrm{N}^2\mathrm{LO}$, consistent with $M_\pi/\Lambda_b \approx 0.23$) and $c_B^{(4),\mathrm{LR}} = -6.61\times 10^2$ ($V_{\mathrm{ring}}^{(4)}$ diagrams (1–2) and $V_{\mathrm{ring}}^{(5),\mathrm{WT}}$ are the first irreducible chiral 3N forces generating nonzero $c_B$, with a strong accidental cancellation between $+6954.9$ and $-7615.7$).
   - The $\mathrm{N}^3\mathrm{LO}$ short-range $2\pi$-contact and $1/m$ relativistic terms (Bernard et al., arXiv:1108.3816) depend on $C_T = (\tilde C_{3S1} - \tilde C_{1S0})/(16\pi)$ (entering $c_B$ only, $-862.25\,C_T\,[\mathrm{GeV}^2]$) and $-(C_S - 3 C_T)(2\bar\beta_9 - 1) = -C_0^{{}^1\!S_0}(2\bar\beta_9 - 1)$ (entering $c_A$ only, vanishing at $\bar\beta_9 = 1/2$). All other $1/m$ terms vanish at $\mathcal{O}(p^2)$.

2. **RFT on-shell subtraction residual from iterated two-neutron forces (tree level, $\nu = 2$):**
   - At Weinberg order $\nu=2$, the leading-order two-neutron potential $V_{2N}^{(0)} = C_0^{{}^1\!S_0} P_0 + V_{\mathrm{OPE}}$ produces **two same-order tree-level RFT subtraction residuals** in $c_B$ (with $c_A = 0$ identically for both, and $C_0 \times C_0 = 0$), using the exact fermionic one-exchange kernel $\mathcal{D}_\infty^{(u,u),(1)} = -\mathcal{M}_2 G_\infty^{\mathsf{lab}} \mathcal{M}_2 = +\mathcal{M}_2 P_{\mathrm{SW}} \mathcal{M}_2 / (b^2 - M_N^2)$ (since $G^{\mathsf{lab}} = -P_{\mathrm{SW}} G^{\mathsf{scal}}$ in arXiv:2303.10219 Eq. (3.27) and arXiv:2512.24508 Eq. (2.11); verified to $10^{-15}$ against exact 3-particle Slater-determinant second-order perturbation theory $\mathcal{M}_3^{(2)} = -8 M_N^3 \langle\Psi_{\mathrm{out}}|H_2 G_0 H_2|\Psi_{\mathrm{in}}\rangle_{\mathrm{conn}}$, covariant Dirac Feynman rules, and the finite-volume QC3 $\det[1 + \mathcal{K}_{\mathrm{df},3} F_3] = 0$):
     - **Parameter-free $\mathrm{OPE}\times\mathrm{OPE}$**: the covariant Dirac Feynman amplitude minus its on-shell intermediate-$b$ counterpart scales as $\mathcal{O}(p^4)$, whereas the true RFT on-shell partial-wave subtraction produces a regulator-independent, $H$-independent, $\mathcal{O}(M_N/M_\pi)$-enhanced pure-$c_B$ residual (identical for $\ell_{\max}=\infty$ and $\ell_{\max}=1$):
       $$
       c_A^{(\mathrm{OPE}^2)} = 0, \qquad c_B^{(\mathrm{OPE}^2)} = +\frac{g_A^4 M_N^6}{4 F_\pi^4 M_\pi^2}\left(\frac{\Lambda_{\mathrm{EFT}}}{M_\pi}\right)^2 = +3.415\times 10^5,
       $$
       decomposing into $-3.415\times 10^5$ from $s=0\times s=0$ and $+6.831\times 10^5$ from $s=0\times s=1$. Relativistic boost/Wigner-rotation corrections enter only at $\mathcal{O}(p^4/M_N^2)$.
     - **Same-order $C_0 \times \mathrm{OPE}$ (including both ${}^1\!S_0$ and spin-triplet $P$-wave ${}^3\!P_J$ pairs)**: keeping only the ${}^1\!S_0$ ($s=0, \ell=0$) projection of the pion-exchange side gives $-1.797\times 10^7$ at Born $a_{nn}=-18.9\text{ fm}$, but the spin-triplet $P$-wave ($s=1, \ell=1$) pairs contribute $-2\times$ that amount ($+3.594\times 10^7$), reversing the sign to the **same sign** as $\mathrm{OPE}\times\mathrm{OPE}$, identically for all partial waves and for the $\ell \le 1$ truncation of the two-body OPE amplitude:
       $$
       c_A^{(C_0\times\mathrm{OPE})} = 0, \qquad
       c_B^{(C_0\times\mathrm{OPE})} = +\frac{M_N^4 g_A^2}{4 F_\pi^2 M_\pi^2}\mathcal{M}_{2,0}\left(\frac{\Lambda_{\mathrm{EFT}}}{M_\pi}\right)^2
       = -\frac{2 g_A^2 M_N^6}{F_\pi^2 M_\pi^2} C_0^{{}^1\!S_0}\left(\frac{\Lambda_{\mathrm{EFT}}}{M_\pi}\right)^2.
       $$
       Thus the combined tree-level LO $2N$ subtraction residual is $c_B^{(\mathrm{LO}\,2N,\,\mathrm{tree})} = +\frac{g_A^2 M_N^6}{F_\pi^2 M_\pi^2}(\frac{g_A^2}{4 F_\pi^2} - 2 C_0^{{}^1\!S_0})(\frac{\Lambda_{\mathrm{EFT}}}{M_\pi})^2$. Fixing $C_0^{{}^1\!S_0}$ at Born level to $a_{nn}=-18.9\text{ fm}$ ($\mathcal{M}_{2,0}=+9040.7$, $C_0 = -1281.9\text{ GeV}^{-2}$) gives $c_B^{(C_0\times\mathrm{OPE})} = +1.797\times 10^7$ ($c_B/\mathcal{M}_{2,0} = +1987.6$; $52.6\times$ larger than $\mathrm{OPE}\times\mathrm{OPE}$), for a tree-level sum of $+1.831\times 10^7$. Using instead bare $C_0^{\mathrm{LO}}(\Lambda)$ tuned in the ${}^1\!S_0$ Lippmann–Schwinger equation to $a_{nn}=-18.9\text{ fm}$ ($\Lambda=350\text{–}600\text{ MeV}$) gives $c_B^{(C_0\times\mathrm{OPE})} = +1.14\text{–}1.44\times 10^6$ (combined $+1.48\text{–}1.79\times 10^6$), while higher-order regulated $\tilde C_{{}^1\!S_0}(\Lambda)$ spans $+6.80\times 10^5$ to $-1.18\times 10^6$.
     - **Consequence for the leading $c_B$ and comparison with 3NFs:** Because $C_0 \times \mathrm{OPE}$ enters at the same leading order as $\mathrm{OPE}\times\mathrm{OPE}$, depends strongly on how $C_0^{{}^1\!S_0}$ is fixed at unnaturally large $|a_{nn}|M_\pi \approx 13.2$, and changes sign upon two-body ${}^1\!S_0$ resummation even within the one-exchange diagram (Sec. 4.3: analytic KSW NLO one-exchange gives $c_B = -3.58\times 10^7$ via an exact UV-finite $a_{nn}^2$-enhanced pion-bubble term $-4.75\times 10^7$, matching exact half-off-shell LO Weinberg LS $-2.40\text{ to }-3.51\times 10^7$ for $\Lambda = 350\text{–}1000\text{ MeV}$, before adding the $+1.19\times 10^9$ all-orders ${}^1\!S_0$ $H$-cutoff ladder), **the leading two-nucleon contribution to $c_B$ is not yet uniquely determined**. Even at tree level, two-nucleon residuals overwhelm the irreducible chiral 3NF $c_B^{(4),\mathrm{LR}} = -661$ by $3\text{–}4$ orders of magnitude ($\mathrm{OPE}^2 = +3.42\times 10^5$ is $\sim 520\times |c_B^{(4),\mathrm{LR}}|$ and $\sim 6.9\times |c_A^{(3)}|$; Born LO $2N$ tree $= +1.83\times 10^7$ is $\sim 2.8\times 10^4\times |c_B^{(4),\mathrm{LR}}|$ and $\sim 370\times |c_A^{(3)}|$). While $c_A = 0$ across all tree-level LO $2N$ residuals, two-body-resummed ${}^1\!S_0$ one-exchange, and the entire pure-${}^1\!S_0$ $H$-cutoff STM ladder—making $c_A$ far cleaner than $c_B$ in those sectors—iterating ${}^3\!P_J$ OPE at one loop alongside physical ${}^1\!S_0$ (Sec. 4.3) already introduces $\mathcal{O}(10^6)$, $a_{nn}$-enhanced residuals into $c_A$ as well ($-1.51\times 10^6$ from two-body 1-loop ${}^3\!P_J\,\mathrm{OPE}^2\times{}^1\!S_0$ and $\Delta c_A(\epsilon_H:0\to 1)=+2.55\times 10^6$ from three-body 1-loop $2\times({}^3\!P_J,{}^3\!P_J,{}^1\!S_0)$, still $\sim 300\text{–}1000\times$ smaller than $c_B^{(H)}$ yet exceeding $|c_A^{(3)}|=4.93\times 10^4$).
   - For higher-order NN contact combinations in ${}^1\!S_0$, $C_0\times C_2 = 0$, $C_2\times\mathrm{OPE} = 0$ (exact cancellation between $s=0$ and $s=1$), and $C_2\times C_2$ gives $c_B = -\frac{1}{16} M_N^2 M_\pi^2 \mathcal{M}_{2,2}^2$ ($-9.55\times 10^9$ at $a_{nn}=-18.9\text{ fm}, r_{nn}=2.75\text{ fm}$).

3. **Spectator cutoff $H(\mathbf{k})$ dependence in the nonperturbative ${}^1\!S_0$ sector (all-orders $L=1$ STM equation):**
   - Because $H(\mathbf{k})=1$ on shell near threshold, $H(\mathbf{k})$ enters $\mathcal{K}_{\mathrm{df},3}$ starting at one loop (Bull's-head diagram) and all higher orders of the ${}^1\!S_0$ exchange ladder.
   - Solving the exact $L=1$ three-neutron STM equation (benchmarked to $1.75\times 10^{-13}$ against the exact Efimov constant $s_0 = 1.0062378251$) for $\mathcal{D}_\infty^{(H=1)} - \mathcal{D}_\infty^{(H)}$ with LO pionless EFT ($a_{nn} = -18.9\text{ fm}, r_0 = 0$) using a cancellation-free resolvent identity gives, at $p_0 = 1\text{ keV}$ and standard arXiv:2512.24508 cutoff ($\epsilon_H = 0$):
     $$
     c_B^{(\mathrm{STM},\,H)} = +1.191\times 10^9 \quad \left(\frac{c_B}{\mathcal{M}_2(0)^2} = +14.570\right), \qquad c_A = 0,
     $$
     roughly $2.06\times$ the one-loop Bull's-head value ($+5.795\times 10^8$). Changing $\epsilon_H = 0 \to 1$ shifts $c_B$ by $-7.26\times 10^8$; using the symmetric $H$ of arXiv:2303.13206 gives $+1.883\times 10^9$; a sharp LHC cutoff gives $+2.822\times 10^8$.
   - The exact $\mathcal{L}_\infty,\mathcal{R}_\infty$ matrix inversion converges cleanly for moderate $|a_{nn}| \le 2.0\text{ fm}$ (giving $c_B(\mathcal{K}/9) = +7.55\times 10^4, +6.98\times 10^5, +1.057\times 10^7$ at $a_{nn}=-0.5, -1.0, -2.0\text{ fm}$), but **at physical $a_{nn}=-18.9\text{ fm}$ the subthreshold dressing factor $\frac{1}{3} + \mathbf{M}_2(r)\boldsymbol{\rho}(r) = \frac{1}{3} - |q_r^*|H(r)/(-1/a_{nn}+|q_r^*|)$ crosses zero at $r = 6.03\text{ MeV}$ ($|q_r^*| = 5.22\text{ MeV}$)**, making naive subthreshold inversion of $\mathcal{L}_\infty$ ill-conditioned across that zero.
   - At the box kinematics of arXiv:2512.24508 ($n_P^2=1$ frame, lab energy $E = 3.0430 M_N \Rightarrow E^* = \sqrt{E^2-P^2} = 3.02674 M_N$, $M_N L = 20$, $p = 2\pi/L = 295\text{ MeV}$), a one-loop free-state estimate of the $\epsilon_H: 0\to 1$ shift drops from $+7.794\times 10^7$ (threshold) to $+1.371\times 10^3$ (suppression factor $1.76\times 10^{-5}$), corresponding to a free-state shift of $\sim -0.044\text{ MeV}$ ($\sim -4.7\times 10^{-5} M_N$). Because this is only a one-loop perturbative estimate (whereas full QC3 shifts reach $\sim 5\times 10^{-3} M_N$ at $c_B=100$ in arXiv:2512.24508), it illustrates strong kinematic suppression at box momenta rather than a complete explanation of the interacting QC3 $\epsilon_H$ stability.

4. **Accuracy and momentum range of the quadratic truncation:**
   - For $V_{c_1}^{(3)}$ alone, the mean relative Frobenius error $\|M_{\mathrm{exact}}-M_{\mathrm{quad}}\|_F/\|M_{\mathrm{exact}}\|_F \approx 5.8\,(p_{\mathrm{rms}}/M_\pi)^2$ reaches $1\%, 5\%, 10\%, 20\%, 50\%$ at $p_{\mathrm{rms}}/M_\pi = 0.039, 0.092, 0.129, 0.187, 0.300$ ($5.3, 12.7, 17.8, 25.8, 41.4\text{ MeV}$), practically independent of nonlocal/local chiral 3NF regulators ($\Lambda_{\mathrm{3NF}}=450$–$600\text{ MeV}$) below $0.5 M_\pi$.
   - For full $\mathrm{N}^2\mathrm{LO}$ $V_{2\pi}^{(3)} = V_{c_1}^{(3)} + V_{c_3}^{(3)}$ (set 1 RS), partial cancellation between the propagator expansion of $c_1$ and the $\mathcal{O}(p^4)$ $c_3$ term softens the error to $\approx 3.1\,(p_{\mathrm{rms}}/M_\pi)^2$, reaching $10\%, 20\%, 50\%$ at $p_{\mathrm{rms}}/M_\pi = 0.188, 0.279, 0.487$ ($26.0, 38.5, 67.2\text{ MeV}$). The $c_3$ term overtakes $c_1$ at $p_{\mathrm{rms}} \approx 0.50 M_\pi$ and accounts for $92\%$–$96\%$ of $V_{2\pi}^{(3)}$ at $M_N L = 20$ ($p_{\mathrm{rms}} = 1.01$–$2.01 M_\pi$).
   - For the tree-level LO $2N$ subtraction residuals (Part 3d of `rft_subtraction.py`, $N_{\mathrm{cfg}}=60$ random equal-energy CM configurations), the quadratic truncation breaks down even faster than for irreducible 3NFs: $10\% / 20\% / 50\%$ mean relative Frobenius error is reached at $p_{\mathrm{rms}}/M_\pi = 0.067 / 0.104 / 0.190$ ($9.3 / 14.3 / 26.2\text{ MeV}$) for $\mathrm{OPE}\times\mathrm{OPE}$ and $0.097 / 0.137 / 0.220$ ($13.4 / 19.0 / 30.4\text{ MeV}$) for full $C_0\times\mathrm{OPE}$ (independent of the $C_0$-fixing prescription).
   - **Crucially, for the $H$-dependent nonperturbative ${}^1\!S_0$ contribution**, the near-threshold virtual state at $|q^*| = 1/|a_{nn}| = 10.4\text{ MeV}$ breaks the quadratic threshold expansion at **$p_0 \sim 5\text{ MeV} \approx 0.036 M_\pi$** (already down to $38.6\%$ of its threshold value at $5\text{ MeV}$, and $19.2\%$ at $10\text{ MeV}$).

---

## 2. Exact Conventions and Mapping Identities

From Draper et al. (arXiv:2303.10219) and Schaaf & Sharpe (arXiv:2512.24508):
- Two-body amplitude: $\mathcal{M}_2^{(j,s,\ell)}(q^*)^{-1} = [q^*\cot\delta - i q^*]/(16\pi\sqrt{\sigma_k})$, so for an attractive potential $V_2 < 0$ ($a_{nn} < 0$), $\mathcal{M}_2(0) = -32\pi M_N a_{nn} > 0$, i.e., $\mathcal{M}_2 = -4 M_N^2 (V_t - V_u) = -8 M_N^2 V_{1S0}$.
- Quantization condition: $\det[1 + \mathcal{K}_{\mathrm{df},3} F_3] = 0$ with $F_3 = F/3 - F(\mathcal{K}_{2,L}^{-1} + F + G)^{-1}F$ and $G^{\mathsf{lab}} = -\delta_{m_{sp}m_{sa}}\delta_{m_{sa'}m_{sk}}\delta_{m_{sb'}m_{sb}} G^{\mathsf{scal}}$. Both $\mathcal{K}_A$ and $\mathcal{K}_B$ yield attractive shifts (lower energies) for $c_{A,B} > 0$.
- Three-body Born matching: With relativistic state normalization $|\mathbf{p}\rangle_{\mathrm{rel}} = \sqrt{2\omega_p}|\mathbf{p}\rangle_{\mathrm{NR}}$ and Hebeler–Schwenk (arXiv:0911.0483) matrix elements $\langle 1'2'3'|\mathcal{A}_{123} V_{\mathrm{3N}}|123\rangle = {}_{\mathrm{as}}\langle 1'2'3'|V_{\mathrm{3N}}|123\rangle_{\mathrm{as}}$ where $\mathcal{A}_{123} = \sum_{\pi\in S_3}\mathrm{sgn}(\pi)P_\pi$ (6 terms),
  $$
  \mathcal{M}_3^{\mathrm{Born}} = -(2 M_N)^3 \mathcal{A}_{123} V_{\mathrm{3N}} = -8 M_N^3 \mathcal{A}_{123} V_{\mathrm{3N}} + \mathcal{O}\!\left(\frac{p^2}{M_N^2}\right).
  $$
  Hence for $\Lambda_{\mathrm{EFT}}$, $M_N^2 \Lambda_{\mathrm{EFT}}^2 \mathcal{K}_{\mathrm{df},3}^{\mathrm{Born}} = -8 M_N^5 \Lambda_{\mathrm{EFT}}^2 \mathcal{A}_{123} V_{\mathrm{3N}}$.
- In Bernard et al. (arXiv:0712.1967, arXiv:1108.3816), $V_{\mathrm{3N}}^{\mathrm{full}} = \sum_{\pi\in S_3} V_{\mathrm{3N}}(\pi(1,2,3))$ (6 permutations). In `derive_matching.py`, we verified all 21 spin-momentum projections against $\mathcal{K}_A$ and $\mathcal{K}_B$ (and directly against Appendices B and C of arXiv:2512.24508, with max error $3.55\times 10^{-15}$ / $3.97\times 10^{-15}$ in CM frame and $8.88\times 10^{-16}$ / $7.11\times 10^{-15}$ in a moving frame, plus diagonal eigenvalue counts 2 for $\mathcal{K}_A$ and 4 for a single coplanar CM configuration of $\mathcal{K}_B$):

| Operator (after $\mathcal{A}_{123}\sum_{6\text{ perms}}$ unless noted) | $\mathcal{K}_A$ coeff | $\mathcal{K}_B$ coeff | Max rel. resid. |
|---|---:|---:|---:|
| $(\boldsymbol{\sigma}_1\cdot\mathbf{p}_1)(\boldsymbol{\sigma}_1\cdot\mathbf{k}_1)$ | $+1$ | $0$ | $<10^{-15}$ |
| $(\mathbf{p}_1\cdot\mathbf{k}_1)\,\mathbf{1}$ | $0$ | $+1$ | $<10^{-15}$ |
| $(\boldsymbol{\sigma}_1\cdot\mathbf{q}_1)(\boldsymbol{\sigma}_3\cdot\mathbf{q}_3)$ (CM & $\mathbf{P}\neq 0$) | $+1$ | $0$ | $<10^{-15}$ |
| $\sum_{i<j}(\boldsymbol{\sigma}_i\cdot\mathbf{q}_i)(\boldsymbol{\sigma}_j\cdot\mathbf{q}_j)$ (no $\sum_6$) | $+1/2$ | $0$ | $<10^{-15}$ |
| $(\boldsymbol{\sigma}_2\cdot\mathbf{q}_1)(\boldsymbol{\sigma}_3\cdot\mathbf{q}_3)$ ($F_2,F_6$ of 0712.1967) | $-1$ | $0$ | $<10^{-15}$ |
| $(\boldsymbol{\sigma}_2\cdot\mathbf{q}_3)(\boldsymbol{\sigma}_3\cdot\mathbf{q}_3)$ ($V_D, F_3, F_7$) | $0$ | $0$ | $<10^{-14}$ norm |
| $\mathbf{1}$ ($V_E$, all $\mathcal{O}(p^0)$), $(\mathbf{p}_1^2+\mathbf{k}_1^2)\mathbf{1}$ | $0$ | $0$ | $<10^{-14}$ norm |
| $\mathbf{q}_1^2\,\mathbf{1}$ | $0$ | $-2$ | $<10^{-15}$ |
| $(\mathbf{q}_1\cdot\mathbf{q}_3)\,\mathbf{1}$ | $0$ | $+1$ | $<10^{-15}$ |
| $\mathbf{q}_1^2(\boldsymbol{\sigma}_2\cdot\boldsymbol{\sigma}_3)$ ($V_{2\pi\text{-cont}}$) | $0$ | $+6$ | $<10^{-15}$ |
| $(\mathbf{q}_1\cdot\boldsymbol{\sigma}_1)(\mathbf{q}_1\cdot\boldsymbol{\sigma}_2) - \mathbf{q}_1^2(\boldsymbol{\sigma}_1\cdot\boldsymbol{\sigma}_2)$ | $0$ | $0$ | $<10^{-14}$ norm |
| Ring spin $t_1$ / $I_{\mathrm{spin}}$ | $+8$ | $+8$ | $<10^{-15}$ |
| Ring spin $t_3$ / $I_{\mathrm{spin}}$ | $+6$ | $+6$ | $<10^{-15}$ |
| WT ring spin ($V_{\mathrm{ring}}^{(5),\mathrm{WT}}$) / $I_{\mathrm{wt,sp}}$ | $-1$ | $-1$ | $<10^{-15}$ |
| `rel5` of 1108.3816 (in $g_A^2/(8 M_N F_\pi^2 M_\pi^2)$) | $-(C_S-3C_T)(2\bar\beta_9-1)$ | $0$ | $<10^{-15}$ |

---

## 3. Irreducible Chiral EFT 3N Forces: $\mathrm{N}^2\mathrm{LO}$ and $\mathrm{N}^3\mathrm{LO}$

### 3.1 $\mathrm{N}^2\mathrm{LO}$ ($\nu = 3$)
From Epelbaum et al. (arXiv:nucl-th/0208023) and Hebeler & Schwenk (arXiv:0911.0483), setting $\boldsymbol{\tau}_i\cdot\boldsymbol{\tau}_j = +1$ and $\boldsymbol{\tau}_1\cdot(\boldsymbol{\tau}_2\times\boldsymbol{\tau}_3) = 0$ eliminates $c_4$, while Pauli antisymmetry eliminates $V_D$ ($c_D$) and $V_E$ ($c_E$), leaving
$$
V_{2\pi}^{(3),\,3n} = \frac{g_A^2}{8 F_\pi^4}\sum_{6\text{ perms}}\frac{(\boldsymbol{\sigma}_1\cdot\mathbf{q}_1)(\boldsymbol{\sigma}_3\cdot\mathbf{q}_3)}{(q_1^2+M_\pi^2)(q_3^2+M_\pi^2)}\left(-4 c_1 M_\pi^2 + 2 c_3\,\mathbf{q}_1\cdot\mathbf{q}_3\right).
$$
Expanding to $\mathcal{O}(p^2)$ with $\mathbf{q}_i = \mathbf{p}_i - \mathbf{k}_i$, the $c_3$ piece is strictly $\mathcal{O}(p^4)$. For the $c_1$ piece, $(\sum_i \boldsymbol{\sigma}_i\cdot\mathbf{p}_i)(\sum_j \boldsymbol{\sigma}_j\cdot\mathbf{p}_j)$ and the $\mathbf{k}\mathbf{k}$ and $(\sum_i \boldsymbol{\sigma}_i\cdot\mathbf{p}_i)(\sum_j \boldsymbol{\sigma}_j\cdot\mathbf{k}_j)$ terms vanish under $\mathcal{A}_{123}$ (because $\mathcal{A}_{123}[\mathbf{1}] = 0$), leaving strictly $\sum_i (\boldsymbol{\sigma}_i\cdot\mathbf{p}_i)(\boldsymbol{\sigma}_i\cdot\mathbf{k}_i) \mapsto \frac{1}{2}\mathcal{K}_A$ (or $+1\,\mathcal{K}_A$ after $\sum_{6\text{ perms}}$). Thus
$$
c_A^{(3)} = -8 M_N^5 \Lambda_{\mathrm{EFT}}^2 \left(-\frac{g_A^2 c_1}{2 F_\pi^4 M_\pi^2}\right) = \frac{4 g_A^2 M_N^5 c_1}{F_\pi^4}\left(\frac{\Lambda_{\mathrm{EFT}}}{M_\pi}\right)^2, \qquad c_B^{(3)} = 0.
$$
Dirac-spinor relativistic corrections to $V_{2\pi}^{(3)}$ were tested directly in `derive_matching.py`: $\|\mathcal{M}_{\mathrm{rel}} - \mathcal{M}_{\mathrm{NR,quad}}\|_F / \epsilon^4 = 8.81\times 10^4, 8.26\times 10^4, 6.65\times 10^4, 3.80\times 10^4$ for $\epsilon = 0.005, 0.01, 0.02, 0.04\text{ GeV}$, confirming $\mathcal{O}(p^4/M_N^2)$ scaling. Local/nonlocal chiral 3NF regulators $f_R$ satisfy $f_R = 1 + \mathcal{O}(p^2/\Lambda_{\mathrm{3NF}}^2)$, so $c_A^{(3)}$ is strictly regulator-independent at threshold.

### 3.2 $\mathrm{N}^3\mathrm{LO}$ ($\nu = 4$)
From Bernard, Epelbaum, Krebs, and Meißner (arXiv:0712.1967 and arXiv:1108.3816), using $A(0) = 1/(4 M_\pi)$ and $\mathcal{O}(q^2)$ expansions in $d=3$ dimensional regularization (DR):
1. **$V_{2\pi}^{(4)}$ shift** ($\delta c_1 = -g_A^2 M_\pi/(64\pi F_\pi^2) = -0.1338\text{ GeV}^{-1}$): $\delta c_A = -g_A^4 M_N^5 M_\pi/(16\pi F_\pi^6)$, $\delta c_B = 0$.
2. **$V_{2\pi}^{(4)}$ diagram (20)** (Eq. (tpe3) of 0712.1967, bracket at $q=0$ is $\frac{5}{2}M_\pi^3$): $\delta c_A = -5 g_A^4 M_N^5 M_\pi/(64\pi F_\pi^6)$, $\delta c_B = 0$.
3. **$V_{2\pi\text{-}1\pi}^{(4)}$** ($F_2(0) + F_6(0) = 9 g_A^4 M_\pi/(256\pi F_\pi^6)$ multiplying $(\boldsymbol{\sigma}_2\cdot\mathbf{q}_1)(\boldsymbol{\sigma}_3\cdot\mathbf{q}_3)/M_\pi^2 \mapsto -\mathcal{K}_A$; $F_1 q_1^2, F_4 q_1^2, F_5 \to 0$; $F_3, F_7$ vanish by Pauli; $F_8$ vanishes by isospin): $\delta c_A = +9 g_A^4 M_N^5 M_\pi/(32\pi F_\pi^6)$, $\delta c_B = 0$ (partially canceling the $2\pi$ shift!).
4. **$V_{\mathrm{ring}}^{(4)}$ diagrams (1–2)** (Eq. (ring:temp) of 0712.1967, `sum_6`, setting $\mathbf{l}_2 = \mathbf{l}, \mathbf{l}_1 = \mathbf{l}-\mathbf{q}_3, \mathbf{l}_3 = \mathbf{l}+\mathbf{q}_1$):
   - Spin terms: $I_{\mathrm{spin}} = \frac{1}{3}\int \frac{d^3l}{(2\pi)^3}\frac{l^4}{(l^2+M_\pi^2)^4} = \frac{5}{192\pi M_\pi}$, projecting to $\frac{35}{96}(\mathcal{K}_A + \mathcal{K}_B)$ in units of $(g_A/(2 F_\pi))^6/(\pi M_\pi)$.
   - Scalar term ($-4(\mathbf{l}_1\cdot\mathbf{l}_2)(\mathbf{l}_1\cdot\mathbf{l}_3)(\mathbf{l}_2\cdot\mathbf{l}_3)$): its $\mathcal{O}(q^2)$ coefficient is strictly UV-convergent ($\int d^3l/l^4$), evaluated analytically in `sympy` DR as $\frac{79}{384\pi M_\pi}(q_1^2+q_3^2) + \frac{43}{192\pi M_\pi}(\mathbf{q}_1\cdot\mathbf{q}_3)$, projecting to $-\frac{115}{192}\mathcal{K}_B$.
   - Total diagrams (1–2): $\frac{35}{96}\mathcal{K}_A - \frac{15}{64}\mathcal{K}_B$ in $(g_A/(2 F_\pi))^6/(\pi M_\pi)$, giving $c_A = -\frac{35}{768\pi}\frac{g_A^6 M_N^5 M_\pi}{F_\pi^6}$ and $c_B = +\frac{15}{512\pi}\frac{g_A^6 M_N^5 M_\pi}{F_\pi^6}$.
5. **$V_{\mathrm{ring}}^{(5),\mathrm{WT}}$ Weinberg–Tomozawa ring diagram (5)** (Eq. (ring2) and App. B Eq. (ringS) $S_1\text{–}S_7$ of 0712.1967; diagrams (3–4) and $S_7$ vanish for $3n$, while $\boldsymbol{\tau}_1\cdot\boldsymbol{\tau}_2 = +1$ survives; converting Eq. (ring2)'s 3-permutation form to `sum_6` yields prefactor $g_A^4/(16 F_\pi^6)$):
   $$
   V_{\mathrm{ring}}^{(5),\mathrm{WT}} = \frac{g_A^4}{16 F_\pi^6}\sum_{6\text{ perms}}\int\frac{d^3l_1 d^3l_2 d^3l_3}{(2\pi)^3}\delta^3(\mathbf{l}_3-\mathbf{l}_2-\mathbf{q}_1)\delta^3(\mathbf{l}_2-\mathbf{l}_1-\mathbf{q}_3)\,\frac{(\mathbf{l}_1\cdot\mathbf{l}_2)(\mathbf{l}_2\cdot\mathbf{l}_3) - (\mathbf{l}_2\times\mathbf{l}_3\cdot\boldsymbol{\sigma}_1)(\mathbf{l}_1\times\mathbf{l}_2\cdot\boldsymbol{\sigma}_3)}{[l_1^2+M_\pi^2][l_2^2+M_\pi^2][l_3^2+M_\pi^2]}.
   $$
   - Spin term: $I_{\mathrm{wt,sp}} = \frac{1}{3}\int\frac{d^3l}{(2\pi)^3}\frac{l^2}{(l^2+M_\pi^2)^3} = \frac{1}{32\pi M_\pi}$, projecting to $-\frac{1}{32}(\mathcal{K}_A + \mathcal{K}_B)$ in units of $g_A^4/(16\pi F_\pi^6 M_\pi)$.
   - Scalar term: `sympy` $d=3$ DR gives $S_1(0,0) = -\frac{15 g_A^4 M_\pi}{512\pi F_\pi^6}$ (vanishing under $\mathcal{A}_{123}$) and $\mathcal{O}(q^2)$ coefficients $-\frac{5}{128\pi M_\pi}(q_1^2+q_3^2) - \frac{7}{384\pi M_\pi}(\mathbf{q}_1\cdot\mathbf{q}_3)$, projecting to $+\frac{53}{384}\mathcal{K}_B$.
   - Total diagram (5): $-\frac{1}{32}\mathcal{K}_A + \frac{41}{384}\mathcal{K}_B$ in $g_A^4/(16\pi F_\pi^6 M_\pi)$, giving $c_A = +\frac{g_A^4 M_N^5 M_\pi}{64\pi F_\pi^6}$ and $c_B = -\frac{41 g_A^4 M_N^5 M_\pi}{768\pi F_\pi^6}$. Cross-checked directly against Eq. (ringS) of 0712.1967 at $(q_1,q_3,z)=(0.02,0.015,-0.4)$ ($M_\pi=1$): $S_1$ ratio $1.000000$, $S_3$ ratio $0.999968$, $S_6$ ratio $0.999905$.
   - **Independent 3D Gauss-Legendre quadrature convergence of $V_{\mathrm{ring}}^{(4)}$ (1–2) and $V_{\mathrm{ring}}^{(5),\mathrm{WT}}$ (5) ($M_\pi = 1$, $\epsilon = 0.005$):**

| Grid ($N_r \times N_\theta \times N_\phi$) | $c_{q_1^2}$ err. | $c_{q_1\cdot q_3}$ err. | $t_1$ err. | $t_3$ err. | WT $c_{q_1^2}$ err. | WT $c_{q_1\cdot q_3}$ err. | WT spin err. |
|---|---:|---:|---:|---:|---:|---:|---:|
| `24x8x8` | $3.01\times 10^{-6}$ | $4.65\times 10^{-6}$ | $4.00\times 10^{-6}$ | $5.25\times 10^{-6}$ | $2.81\times 10^{-6}$ | $4.28\times 10^{-6}$ | $6.25\times 10^{-6}$ |
| `48x12x12` | $2.98\times 10^{-6}$ | $4.64\times 10^{-6}$ | $4.00\times 10^{-6}$ | $5.25\times 10^{-6}$ | $2.81\times 10^{-6}$ | $4.28\times 10^{-6}$ | $6.25\times 10^{-6}$ |
| `64x16x16` | $2.97\times 10^{-6}$ | $4.64\times 10^{-6}$ | $4.00\times 10^{-6}$ | $5.25\times 10^{-6}$ | $2.80\times 10^{-6}$ | $4.30\times 10^{-6}$ | $6.25\times 10^{-6}$ |
| `96x20x20` | $2.79\times 10^{-6}$ | $4.63\times 10^{-6}$ | $4.00\times 10^{-6}$ | $5.25\times 10^{-6}$ | $2.80\times 10^{-6}$ | $4.31\times 10^{-6}$ | $6.25\times 10^{-6}$ |

   (The $\sim 3\text{–}6\times 10^{-6}$ floor matches the $\mathcal{O}(\epsilon^2)$ finite-difference residual at $\epsilon=0.005$.)

6. **$V_{2\pi\text{-cont}}^{(4)}$ and $V_{1/m}^{(4)}$** (arXiv:1108.3816): $V_{1\pi\text{-cont}}^{(4)} = 0$ after antisymmetrization. $V_{2\pi\text{-cont}}^{(4)}$ gives pure $\mathcal{K}_B$ proportional to $C_T = (\tilde C_{3S1}-\tilde C_{1S0})/(16\pi)$:
   $$
   c_B^{(2\pi\text{-cont})} = -8 M_N^5 M_\pi^2 \left[\frac{g_A^4}{48\pi F_\pi^4}\cdot\frac{23}{24 M_\pi} - \frac{g_A^2}{24\pi F_\pi^4}\cdot\frac{5}{24 M_\pi}\right] 6\,C_T = -862.25\,C_T\,[\mathrm{GeV}^2]\quad(\text{RKE params}).
   $$
   Using illustrative $\mathrm{N}^4\mathrm{LO}^+$ values from Table 2 of arXiv:1711.08821, $C_T$ ranges from $-3.58\text{ GeV}^{-2}$ ($\Lambda=350\text{ MeV}$, $c_B=+3088$) through $-0.20\text{ GeV}^{-2}$ ($\Lambda=450\text{ MeV}$, $c_B=+172$) to $+3.58\text{ GeV}^{-2}$ ($\Lambda=550\text{ MeV}$, $c_B=-3088$), suppressed by approximate Wigner $\mathrm{SU}(4)$ symmetry. Among all $1/m$ terms (`rel1`–`rel6`), only `rel5` survives at $\mathcal{O}(p^2)$, giving $c_A = +(g_A^2 M_N^4/F_\pi^2) C_0^{{}^1\!S_0}(2\bar\beta_9 - 1)$ (purely scheme-dependent: vanishes at $\bar\beta_9 = 1/2$, and spans $+7353$ to $-12777$ at $\bar\beta_9 = 0$ across $\Lambda = 350$–$550\text{ MeV}$).

### 3.3 Complete Numerical Table for Irreducible Chiral 3NFs ($\Lambda_{\mathrm{EFT}} = M_\pi$)

| Term | RKE params ($M_\pi = 138.03\text{ MeV}, g_A = 1.29$) $c_A$ / $c_B$ | 2512.24508 params ($M_\pi = 0.15 M_N, g_A = 1.276$) $c_A$ / $c_B$ |
|---|---:|---:|
| $V_{2\pi}^{(3)}$ ($\mathrm{N}^2\mathrm{LO}$ set 1 RS, $c_1=-0.74$) | $-49308.5$ / $0$ | $-48410.6$ / $0$ |
| $V_{2\pi}^{(3)}$ (set 2 BM, $c_1=-0.81$) | $-53972.8$ / $0$ | $-52990.0$ / $0$ |
| $V_{2\pi}^{(3)}$ ($\mathrm{N}^3\mathrm{LO}$ set 1 RS, $c_1=-1.07$) | $-71297.4$ / $0$ | $-69999.1$ / $0$ |
| $V_{2\pi}^{(3)}$ ($\mathrm{N}^4\mathrm{LO}$ set 1 RS, $c_1=-1.10$) | $-73296.4$ / $0$ | — |
| $V_{2\pi}^{(4)}$ $\delta c_1$ shift | $-8916.0$ / $0$ | $-8744.9$ / $0$ |
| $V_{2\pi}^{(4)}$ diag. (20) | $-11145.0$ / $0$ | $-10931.1$ / $0$ |
| $V_{2\pi\text{-}1\pi}^{(4)}$ ($F_2+F_6$) | $+40121.9$ / $0$ | $+39352.0$ / $0$ |
| $V_{\mathrm{ring}}^{(4)}$ (1–2) spin ($t_1+t_3$) | $-10818.7$ / $-10818.7$ | $-10382.0$ / $-10382.0$ |
| $V_{\mathrm{ring}}^{(4)}$ (1–2) scalar (DR) | $0$ / $+17773.6$ | $0$ / $+17056.2$ |
| $V_{\mathrm{ring}}^{(5),\mathrm{WT}}$ spin | $+2229.0$ / $+2229.0$ | $+2186.2$ / $+2186.2$ |
| $V_{\mathrm{ring}}^{(5),\mathrm{WT}}$ scalar (DR) | $0$ / $-9844.7$ | $0$ / $-9655.8$ |
| **$\mathrm{N}^3\mathrm{LO}$ LR shift** | **$+11471.2$ / $-660.9$** | **$+11480.2$ / $-795.4$** |
| **$\mathrm{N}^3\mathrm{LO}$ LR total (set 1 RS)** | **$-59826.1$ / $-660.9$** | **$-58518.9$ / $-795.4$** |

Rescaling $\Lambda_{\mathrm{EFT}}$ for $\mathrm{N}^2\mathrm{LO}$ $V_{2\pi}^{(3)}$ (set 1 RS): $c_A = -4.93\times 10^4$ ($\Lambda_{\mathrm{EFT}}=M_\pi$), $-2.21\times 10^4$ ($F_\pi$), $-2.28\times 10^6$ ($M_N$), $-3.49\times 10^6$ ($4\pi F_\pi$).

---

## 4. RFT On-Shell Subtraction and Spectator Cutoff $H(\mathbf{k})$ Matching

### 4.1 Tree-level LO $2N\times 2N$ ($\nu = 2$): $\mathrm{OPE}\times\mathrm{OPE}$, $C_0\times\mathrm{OPE}$, and NN Contacts
In `rft_subtraction.py`:
- **Exact Fermi-exchange sign of $\mathcal{M}_3^{(2)}$ and $\mathcal{D}_\infty^{(u,u),(1)}$**: In the three-neutron RFT formalism (Draper et al., arXiv:2303.10219 Eqs. (3.27), (3.55), (4.10); Schaaf & Sharpe, arXiv:2512.24508 Eqs. (2.2), (2.11)), Fermi statistics introduces an explicit minus sign in $G^{\mathsf{lab}} = -P_{\mathrm{SW}} G^{\mathsf{scal}}$ (where $P_{\mathrm{SW}}$ swaps spectator and pair particle 1, matching `einsum("abkn,pncd->pabkcd", ML, MR)`). Consequently, with $\mathbf{M}_2 = i \mathcal{M}_2$, $\mathbf{G}_\infty^{\mathsf{lab}} = -i P_{\mathrm{SW}} H(\mathbf{p})H(\mathbf{k})/(b^2-M_N^2)$, and $\mathbf{D}_\infty = i \mathcal{D}_\infty$, the one-exchange subtraction term has a **positive** sign in front of $P_{\mathrm{SW}}/(b^2-M_N^2)$ (opposite to the spinless boson sign):
  $$
  \mathcal{D}_\infty^{(u,u),(1)} = -\mathcal{M}_2 G_\infty^{\mathsf{lab}} \mathcal{M}_2 = +\frac{\mathcal{M}_2(\mathbf{p}) P_{\mathrm{SW}} \mathcal{M}_2(\mathbf{k})}{b^2 - M_N^2} H(\mathbf{p}) H(\mathbf{k}),
  $$
  so at tree level $\mathcal{K}_{\mathrm{df},3}^{(2)} = \mathcal{M}_3^{(2)} - \mathcal{A}[\mathcal{D}_\infty^{(u,u),(1)}] = +\mathcal{A}_{\mathrm{cyc}}[(\mathcal{M}_{2,\mathrm{off}}^L P_{\mathrm{SW}} \mathcal{M}_{2,\mathrm{off}}^R - \mathcal{M}_{2,\mathrm{on}}^L P_{\mathrm{SW}} \mathcal{M}_{2,\mathrm{on}}^R)/(b^2-M_N^2)]$. This sign is verified in `rft_subtraction.py` in three independent ways: (i) exact 3-particle Slater-determinant second-order perturbation theory $\mathcal{M}_3^{(2)} = -8 M_N^3 \langle\Psi_{\mathrm{out}}|H_2 G_0 H_2|\Psi_{\mathrm{in}}\rangle_{\mathrm{conn}}$ cancels $+\mathcal{A}_{\mathrm{cyc}}[\mathcal{D}_\infty^{(u,u),(1)}]$ for $C_0 \times C_0$ to relative error $2.36\times 10^{-15}$ and directly reproduces the positive signs of $\mathrm{OPE}\times\mathrm{OPE}$ ($+3.413\times 10^5$ at $\epsilon=0.5\text{ MeV}$) and $C_0\times\mathrm{OPE}$ ($+1.7965\times 10^7$ at $\epsilon=0.5\text{ MeV}$); (ii) the covariant Dirac Feynman amplitude for $\mathrm{OPE}\times\mathrm{OPE}$, including $(i)^3/i = -1$ from the three propagators, matches the NR Hilbert-space $\mathcal{M}_3^{(2)}$ to $1.61\times 10^{-5}$ at $\epsilon = 2\text{ MeV}$; and (iii) solving $\det[1 + \mathcal{K}_{\mathrm{df},3} F_3] = 0$ numerically for a two-channel switch model confirms the exact equivalence $\mathcal{K}_{\mathrm{df},3}^{\mathrm{equiv}} = +\mathcal{K}_2 P_{\mathrm{SW}} \mathcal{K}_2/(b^2-M_N^2)$ (ratio $0.999958$), matching Part 2 (Sec. 4.2). *(Note: an earlier version of Part 1 of `rft_subtraction.py` omitted this Fermi $(-1)$ in `M += -np.transpose(T, ...)`, flipping the overall sign of all Part 1 tree-level residuals uniformly; correcting it restores exact consistency with Part 2 and with $\mathcal{M}_3 = -8 M_N^3 T_3$.)*
- **Covariant Dirac check ($\mathrm{OPE}\times\mathrm{OPE}$)**: The full tree-level pseudovector $\mathrm{OPE}\times\mathrm{OPE}$ Feynman amplitude minus the same diagram with on-shell intermediate $b_{\mathrm{on}}$ (keeping the exact off-shell momenta inside the vertices) satisfies $\|\mathcal{M}_F - \mathcal{M}_S\|_F / \epsilon^4 = 7.08\times 10^6, 6.99\times 10^6, 6.65\times 10^6, 5.49\times 10^6$ for $\epsilon = 2, 4, 8, 16\text{ MeV}$ — strictly $\mathcal{O}(p^4)$.
- **True RFT partial-wave subtraction for $\mathrm{OPE}\times\mathrm{OPE}$**: In $\mathcal{D}_\infty^{(u,u)}$, $\mathcal{M}_2^{\mathrm{OPE}}$ is evaluated on shell ($|\mathbf{k}_p^*|=q_p^*$) times $(k_p^*/q_p^*)^{\ell'}(p_k^*/q_k^*)^\ell$. For ${}^1\!S_0$, $\mathcal{M}_2^{\mathrm{OPE}}(\mathbf{a}'^*_p,\mathbf{k}^*_p) = -\frac{M_N^2 g_A^2}{F_\pi^2 M_\pi^2}(2 a'^{*2}_p + 2 k_p^{*2}) + \mathcal{O}(p^4)$, leaving a difference $\delta\mathcal{M}_2 = -\frac{2 M_N^2 g_A^2}{F_\pi^2 M_\pi^2}(k_p^{*2}-q_p^{*2})P_0 = +\frac{M_N^2 g_A^2}{F_\pi^2 M_\pi^2}(b^2-M_N^2)P_0$ that cancels the $1/(b^2-M_N^2)$ pole, while the $\mathcal{O}(q^2/M_\pi^2)$ spin-triplet ($s=1, \ell=1$) piece is linear in $\mathbf{a}'^*_p$ and $\mathbf{k}_p^*$ so $\delta\mathcal{M}_2^{(s=1)} = \mathcal{O}(p^4)$. Both $\ell_{\max}=\infty$ and $\ell_{\max}=1$ give identically (residual $2.8\times 10^{-15}$):
  $$
  c_A^{(\mathrm{OPE}^2)} = 0, \qquad c_B^{(\mathrm{OPE}^2)} = +\frac{g_A^4 M_N^6}{4 F_\pi^4 M_\pi^2}\left(\frac{\Lambda_{\mathrm{EFT}}}{M_\pi}\right)^2 = +341530.88 \quad (\text{RKE params}; \; +314905.61 \text{ for 2512.24508 params}).
  $$
  The $s=0\times s=0$ piece gives $-341530.88$ and the $s=0\times s=1$ cross term gives $+683061.76$, summing to $+341530.88$. Adding exact relativistic kinematics and full 4-leg spin-1/2 Wigner rotations ($M_{\mathsf{lab}} = W_{\mathrm{out}}^\dagger M_{\mathrm{cmf}} W_{\mathrm{in}}$) to the $s=0\times s=0$ channel shifts $c_B$ by only $-7.97\times 10^{-6}$ ($0.0008\%$) at $2\text{ MeV}$ and $-4.95\times 10^{-3}$ at $50\text{ MeV}$ (purely $\mathcal{O}(p^4/M_N^2)$), and induces $c_A \propto p^2$. Testing local/nonlocal Gaussian and super-Gaussian NN regulators at $\Lambda = 450\text{–}600\text{ MeV}$ at $\epsilon = 1\text{ MeV}$ with exact full partial-wave on-shell subtraction ($\ell \le 5$) changes $c_B$ by $<0.03\%$ (all within $0.9972\text{–}0.9974$ of the analytic value, with the $0.26\%$ offset from $\mathcal{O}(\epsilon^2/M_\pi^2)$ higher-order terms at $\epsilon = 1\text{ MeV}$).
- **Complete same-order ($\nu=2$) $C_0\times\mathrm{OPE}$ subtraction residual (all partial waves and $\ell \le 1$ truncation)**:
  Expanding $\mathcal{M}_2^{\mathrm{OPE}}(\mathbf{a},\mathbf{k}) = \frac{M_N^2 g_A^2}{F_\pi^2}[N_2/M_\pi^2 - N_4/M_\pi^4 + \mathcal{O}(p^6/M_\pi^6)]$, the $\mathcal{O}(q^2/M_\pi^2)$ difference $\delta N_2 = -2(k^2-q^{*2})P_0$ yields an $\mathcal{O}(p^0)$ constant after dividing by $b^2-M_N^2 = -2(k^2-q^{*2})$ and vanishes under $\mathcal{A}$. The leading nonzero $C_0\times\mathrm{OPE}$ contribution therefore enters from $\delta N_4/M_\pi^4$ in **both** the spin-singlet ${}^1\!S_0$ ($s=0,\ell=0$) and spin-triplet ${}^3\!P_J$ ($s=1,\ell=1$) channels:
  - In $s=0, \ell=0$: $P_0 N_4 P_0|_{\ell'=\ell=0} = -2[(a^2+k^2)^2 + \frac{4}{3}a^2 k^2]P_0$, so $\delta N_4^{(s=0,\ell=0)} = -2(k^2-q^{*2})(k^2 + \frac{13}{3}q^{*2})P_0$ (setting $a^2=q^{*2}$), yielding raw coefficient $-\frac{1}{4}$ ($c_B = -1.797\times 10^7$ at Born $a_{nn}=-18.9\text{ fm}$, $c_B/\mathcal{M}_{2,0} = -1987.65$, $c_A = 0$, residual $5.2\times 10^{-16}$).
  - In $s=1, \ell=1$: $P_1 N_4 P_1 = -2 P_1[(a^2+k^2)O + 2(\mathbf{a}\cdot\mathbf{k})\{(\boldsymbol{\sigma}_1\cdot\mathbf{a})(\boldsymbol{\sigma}_2\cdot\mathbf{a}) + (\boldsymbol{\sigma}_1\cdot\mathbf{k})(\boldsymbol{\sigma}_2\cdot\mathbf{k})\}]P_1$, where $O = (\boldsymbol{\sigma}_1\cdot\mathbf{a})(\boldsymbol{\sigma}_2\cdot\mathbf{k}) + (\boldsymbol{\sigma}_1\cdot\mathbf{k})(\boldsymbol{\sigma}_2\cdot\mathbf{a})$. Projecting onto $\ell'=\ell=1$ via $a_i a_j a_m|_{\ell'=1} = \frac{a^2}{5}(\delta_{ij}a_m + \delta_{im}a_j + \delta_{jm}a_i)$ (and $\boldsymbol{\sigma}_1\cdot\boldsymbol{\sigma}_2 = +1$ on $P_1$) gives
    $$
    \delta N_4^{(s=1,\ell=1)} = -2(a^2+k^2-2 q^{*2})\,P_1\!\left[\frac{7}{5}O + \frac{2}{5}(\mathbf{a}\cdot\mathbf{k})\mathbf{1}\right]P_1.
    $$
    The $\frac{7}{5}O$ piece gives raw coefficient $+\frac{7}{20}$ ($+2.516\times 10^7$) and the $\frac{2}{5}(\mathbf{a}\cdot\mathbf{k})\mathbf{1}$ piece gives $+\frac{3}{20}$ ($+1.078\times 10^7$), summing to $+\frac{1}{2}$ ($+3.594\times 10^7$, $c_B/\mathcal{M}_{2,0} = +3975.29$, $c_A=0$, residual $5.0\times 10^{-16}$) — **exactly $-2\times$ the ${}^1\!S_0$ piece**.
  - Higher partial waves ($\ell=2$ ${}^1\!D_2$ and $\ell=3$ ${}^3\!P_2\text{--}{}^3\!F_2$): at $\mathcal{O}(q^4/M_\pi^4)$, these waves are already homogeneous of degree $a^{\ell'} k^\ell$ ($\ell'+\ell=4$), so the RFT barrier factors $(a/q^*)^{\ell'}(k/q^*)^\ell$ reproduce them identically ($\delta N_4^{(\ell\ge 2)} = 0$). Consequently, **both all partial waves and the $\ell \le 1$ truncation** (truncating both the two-body OPE amplitude and its RFT subtraction to $\ell\le 1$) yield the exact same total raw coefficient $-\frac{1}{4} + \frac{1}{2} = +\frac{1}{4}$ (residual $1.18\times 10^{-15}$):
    $$
    c_A^{(C_0\times\mathrm{OPE})} = 0, \qquad
    c_B^{(C_0\times\mathrm{OPE})} = +\frac{M_N^4 g_A^2}{4 F_\pi^2 M_\pi^2}\mathcal{M}_{2,0}\left(\frac{\Lambda_{\mathrm{EFT}}}{M_\pi}\right)^2
    = -\frac{2 g_A^2 M_N^6}{F_\pi^2 M_\pi^2} C_0^{{}^1\!S_0}\left(\frac{\Lambda_{\mathrm{EFT}}}{M_\pi}\right)^2
    = -\frac{8\pi g_A^2 M_N^5 a_{nn}}{F_\pi^2 M_\pi^2}\left(\frac{\Lambda_{\mathrm{EFT}}}{M_\pi}\right)^2.
    $$
    Direct numerical evaluation with the full OPE propagator $1/(q^2+M_\pi^2)$ and exact spherical-quadrature RFT subtraction confirms this at $\mathcal{O}(\epsilon^2)$: at $\epsilon = 1, 0.5\text{ MeV}$, all partial waves ($\ell \le 5$) give $c_B = +1.7951\times 10^7, +1.7965\times 10^7$ (ratios $0.99894, 0.99973$ to the exact $+1.79697\times 10^7$, residual $8.68\times 10^{-4} \to 2.17\times 10^{-4}$), $\ell \le 1$ truncated OPE gives $+1.7939\times 10^7, +1.7962\times 10^7$ (ratios $0.99832, 0.99958$, residual $8.28\times 10^{-4} \to 2.07\times 10^{-4}$), and $\ell \le 0$ (${}^1\!S_0$ only) gives $-1.7964\times 10^7$ (ratio $-0.99966$), with $|c_A| < 10^{-5}$ in all cases. (Note: keeping all partial waves in $\mathcal{M}_3$ while truncating only $\mathcal{D}_\infty$ to $\ell \le 1$ leaves an uncanceled ${}^1\!D_2 / {}^3\!P_2\text{--}{}^3\!F_2$ pole at $\mathcal{O}(p^2)$, giving fit residual $0.992$.)
  - **Regulator and relativistic checks for $C_0\times\mathrm{OPE}$**: Because the leading term originates at $\mathcal{O}(q^4/M_\pi^4)$, a local Gaussian ($n=1$) regulator $e^{-q^2/\Lambda^2}$ on OPE shifts $1/M_\pi^4 \to (1 + M_\pi^2/\Lambda^2)/M_\pi^4$, increasing $c_B^{(C_0\times\mathrm{OPE})}$ by $+7.62\%$ at $\Lambda = 500\text{ MeV}$ (ratio $1.0759$ at $\epsilon = 0.5\text{ MeV}$). By contrast, local/nonlocal super-Gaussian ($n=2$) regulators AND nonlocal Gaussian ($n=1$) regulators on OPE and/or $C_0$ leave $c_B^{(C_0\times\mathrm{OPE})}$ invariant at threshold (ratios $0.99972\text{–}0.99974$), because for nonlocal $n=1$ factors the $\mathcal{O}(q^4/(M_\pi^2\Lambda^2))$ shifts from $s=0$ and $s=1$ cancel identically ($+\frac{1}{4}-\frac{1}{4}=0$). Relativistic $1/M_N^2$ effects (full 4-leg Wigner rotations on the $\mathcal{O}(q^2/M_\pi^2)$ piece, and independent covariant Dirac four-fermion contact $\times$ pseudovector OPE minus RFT $\mathcal{D}_\infty$ at $\epsilon=1\text{ MeV}$) confirm the NR $c_B^{(C_0\times\mathrm{OPE})}$ up to $\mathcal{O}(M_\pi^2/M_N^2)$ ($-0.54\% = -\frac{1}{4} M_\pi^2/M_N^2$ for pure CMF $P_0$ + full Wigner; $-0.65\%$ [ratio $0.9935$] for Dirac scalar $(\bar n n)^2$; $-2.27\%$ [ratio $0.9773$] for Dirac vector $(\bar n\gamma_\mu n)^2$). At this subleading $\mathrm{N}^3\mathrm{LO}$ ($\nu=4$) $1/M_N^2$ order, relativistic off-shell/Wigner corrections also promote the NR-vanishing $\mathcal{O}(p^0)$ piece $\delta N_2/(b^2-M_N^2)$ into a completion-dependent $\delta c_A = \kappa (g_A^2 M_N^4/F_\pi^2) C_0^{{}^1\!S_0}$ ($\kappa = -1$ for CMF $P_0$ + full Wigner, $-3$ for Dirac scalar, $+1$ for Dirac vector), matching the exact chiral order and parametric form of the scheme-dependent $\mathrm{N}^3\mathrm{LO}$ $1/m$ relativistic 3NF `rel5` ($\propto C_0^{{}^1\!S_0}(2\bar\beta_9-1)$) in Sec. 3.2.
- **Combined tree-level LO ($\nu=2$) $2N\times 2N$ residual and $C_0$-fixing sensitivity**:
  Combining $\mathrm{OPE}\times\mathrm{OPE}$ and $C_0\times\mathrm{OPE}$ (both $\mathcal{O}(M_N^6/(F_\pi^4 M_\pi^2))$ in Weinberg counting since $C_0 \sim \mathcal{O}(1/F_\pi^2)$) gives
  $$
  c_A^{(\mathrm{LO}\,2N,\,\mathrm{tree})} = 0, \qquad
  c_B^{(\mathrm{LO}\,2N,\,\mathrm{tree})} = +\frac{g_A^2 M_N^6}{F_\pi^2 M_\pi^2}\left(\frac{g_A^2}{4 F_\pi^2} - 2 C_0^{{}^1\!S_0}\right)\left(\frac{\Lambda_{\mathrm{EFT}}}{M_\pi}\right)^2 = \left(+3.415\times 10^5 - 1.402\times 10^4\,C_0^{{}^1\!S_0}\,[\mathrm{GeV}^2]\right)\left(\frac{\Lambda_{\mathrm{EFT}}}{M_\pi}\right)^2.
  $$
  Crucially, at the physical unnaturally large scattering length $|a_{nn}|M_\pi \approx 13.2$, the value of $c_B^{(C_0\times\mathrm{OPE})}$ depends strongly on how $C_0^{{}^1\!S_0}$ is fixed (and cannot be separated cleanly from nonperturbative ${}^1\!S_0$ resummation and mixed $C_0^n\times\mathrm{OPE}$ loops):

| $C_0^{{}^1\!S_0}$ prescription (RKE params, $\Lambda_{\mathrm{EFT}} = M_\pi$) | $C_0^{{}^1\!S_0}$ $[\mathrm{GeV}^{-2}]$ | $c_B^{(C_0\times\mathrm{OPE})}$ | $c_B^{(\mathrm{OPE}^2)}$ | $c_B^{(\mathrm{LO}\,2N,\,\mathrm{tree})}$ sum | $c_B^{(C_0\times\mathrm{OPE})}/c_B^{(\mathrm{OPE}^2)}$ |
|---|---:|---:|---:|---:|---:|
| Born matching to physical $a_{nn} = -18.9\text{ fm}$ | $-1281.91$ | $+1.797\times 10^7$ | $+3.415\times 10^5$ | $+1.831\times 10^7$ | $+52.62$ |
| Born matching to natural $a_{nn} = -1.0\text{ fm}$ | $-67.83$ | $+9.508\times 10^5$ | $+3.415\times 10^5$ | $+1.292\times 10^6$ | $+2.78$ |
| Natural chiral estimate $-1/F_\pi^2$ | $-117.13$ | $+1.642\times 10^6$ | $+3.415\times 10^5$ | $+1.983\times 10^6$ | $+4.81$ |
| LO Weinberg LS bare $C_0^{\mathrm{LO}}(\Lambda=350\text{ MeV})$ ($n=2$ NL) | $-102.99$ | $+1.444\times 10^6$ | $+3.415\times 10^5$ | $+1.785\times 10^6$ | $+4.23$ |
| LO Weinberg LS bare $C_0^{\mathrm{LO}}(\Lambda=450\text{ MeV})$ ($n=2$ NL) | $-91.52$ | $+1.283\times 10^6$ | $+3.415\times 10^5$ | $+1.624\times 10^6$ | $+3.76$ |
| LO Weinberg LS bare $C_0^{\mathrm{LO}}(\Lambda=500\text{ MeV})$ ($n=2$ NL) | $-87.53$ | $+1.227\times 10^6$ | $+3.415\times 10^5$ | $+1.569\times 10^6$ | $+3.59$ |
| LO Weinberg LS bare $C_0^{\mathrm{LO}}(\Lambda=600\text{ MeV})$ ($n=2$ NL) | $-81.57$ | $+1.143\times 10^6$ | $+3.415\times 10^5$ | $+1.485\times 10^6$ | $+3.35$ |
| RKE $\mathrm{N}^4\mathrm{LO}^+$ Table 2 bare $C_{{}^1\!S_0}(\Lambda=350\text{ MeV})$ | $-48.54$ | $+6.805\times 10^5$ | $+3.415\times 10^5$ | $+1.022\times 10^6$ | $+1.99$ |
| RKE $\mathrm{N}^4\mathrm{LO}^+$ Table 2 bare $C_{{}^1\!S_0}(\Lambda=450\text{ MeV})$ | $+9.55$ | $-1.339\times 10^5$ | $+3.415\times 10^5$ | $+2.077\times 10^5$ | $-0.39$ |
| RKE $\mathrm{N}^4\mathrm{LO}^+$ Table 2 bare $C_{{}^1\!S_0}(\Lambda=550\text{ MeV})$ | $+84.35$ | $-1.182\times 10^6$ | $+3.415\times 10^5$ | $-8.409\times 10^5$ | $-3.46$ |

  (With arXiv:2512.24508 parameters $M_\pi = 0.15 M_N, g_A = 1.276$: $c_B^{(\mathrm{OPE}^2)} = +3.149\times 10^5$, Born $a_{nn}=-18.9\text{ fm}$ gives $c_B^{(C_0\times\mathrm{OPE})} = +1.692\times 10^7$ and sum $+1.724\times 10^7$, while arXiv:2512.24508's $\mathcal{M}_2(0)=4168.9$ [$a_{nn}=-8.71\text{ fm}$] gives $+7.798\times 10^6$ and sum $+8.113\times 10^6$.) Hence **the leading two-nucleon contribution to $c_B$ is not yet uniquely determined** at tree level alone, and in a full nonperturbative calculation NN contact off-shell terms must be combined consistently with iterated $C_0^n\times\mathrm{OPE}$ loops, the $H$-cutoff ${}^1\!S_0$ ladder (Sec. 4.2), and short-range 3N forces.
- **Higher-order NN contact combinations** (with $a_{nn}=-18.9\text{ fm}, r_{nn}=2.75\text{ fm}$): $C_0\times C_0 = 0$, $C_0\times C_2 = 0$ (norm $7.8\times 10^{-16}$), $C_2\times\mathrm{OPE} = 0$ (norm $6.3\times 10^{-19}$, exact cancellation between raw $+\frac{1}{4}$ from $s=0$ and $-\frac{1}{4}$ from $s=1$), and $C_2\times C_2$ gives $c_B = -\frac{1}{16} M_N^2 M_\pi^2 \mathcal{M}_{2,2}^2 = -9.55\times 10^9$ (residual $6.3\times 10^{-16}$).

### 4.2 All-Orders ${}^1\!S_0$ ($L=1$) STM Equation and Exact Spectator Cutoff $H(\mathbf{k})$
For pure ${}^1\!S_0$ ($s=0, \ell=0$) pairs with spectator orbital angular momentum $L=1$ ($J^P = \frac{1}{2}^-, \frac{3}{2}^-$), the RFT exchange ladder $\mathcal{D}_\infty^{(u,u)}$ reduces to a 1D integral equation with spin eigenvalue $\lambda_s = -1/2$ and kernel $K_1(p,r) = \frac{1}{4pr} H(p)H(r) Q_1\!\left(\frac{p^2+r^2-M_N E_{\mathrm{kin}}}{pr}\right)$. We verified:
- **Efimov benchmark** (boson $L=0$, $\lambda_s=+1$, factor $8/(\pi\sqrt{3})$): at the exact Efimov constant $s_0 = 1.0062378251$, the asymptotic Mellin eigenvalue equals $0.99999999999982$ (error $1.75\times 10^{-13}$), and at $s=0$ gives $2.4183991523120$ vs exact $4\pi/(3\sqrt{3}) = 2.4183991523123$.
- **Danilov asymptotic $3n$ $L=1$ eigenvalue** (factor $4/(\pi\sqrt{3})$, using Taylor-stabilized $Q_1(u)$ for $|u|<0.05$): $\lambda_{\max}^{\mathrm{asym}} = 0.1368771 < 1$ (no Thomas collapse; $H=1$ infinite-volume amplitude is strictly UV-finite without any 3-body counterterm).
- **Direct 3D $8\times 8$ spin-matrix cross-check**: confirmed exact conversion factor $\frac{3}{4}$ relating $d_1(p_0,p_0)/p_0^2$ to the coefficient of $\mathcal{K}_B$ ($I_{L=1}/I_{3D} = 0.08333260$ vs exact $1/12$; direct 3D match error $1.69\times 10^{-4}$ at $p=0.4\text{ MeV}, r_0=150\text{ MeV}$).
- **Cancellation-free resolvent identity**: $d_1 - d_H = (I - K_1 W)^{-1} \Delta K (I - W K_H)^{-1}$, verified against direct subtraction at $p_0 = 0.5\text{ MeV}$ to relative difference $1.78\times 10^{-9}$ and stable down to $p_0 = 1\text{ keV}$.

**Convergence at $p_0 = 1\text{ keV}$ (std $H$, $\epsilon_H = 0$, $a_{nn} = -18.9\text{ fm}$, $r_0 = 0$):**

| $N_{\mathrm{panel}}$ (total pts) | $c_B^{\text{1-loop}}$ | $c_B^{\text{all-orders}}$ | $r_{\max}$ [GeV] ($N=32$) | $c_B^{\text{all-orders}}$ |
|---:|---:|---:|---:|---:|
| 12 (120) | $5.794635\times 10^8$ | $1.190943\times 10^9$ | 2.0 | $1.190882\times 10^9$ |
| 16 (160) | $5.794621\times 10^8$ | $1.190932\times 10^9$ | 5.0 | $1.190885\times 10^9$ |
| 24 (240) | $5.794621\times 10^8$ | $1.190911\times 10^9$ | 10.0 | $1.190885\times 10^9$ |
| 32 (320) | $5.794621\times 10^8$ | $1.190885\times 10^9$ | 20.0 | $1.190885\times 10^9$ |
| **48 (480)** | **$5.794621\times 10^8$** | **$1.190846\times 10^9$** | — | — |

**Spectator cutoff $H(\mathbf{k})$ dependence ($p_0 = 1\text{ keV}$, $a_{nn}=-18.9\text{ fm}, r_0=0$, $c_A = 0$):**

| Cutoff $H$ | $c_B^{\text{1-loop}}$ | $c_B^{\text{all-orders}}$ | $c_B^{\text{all}} / \mathcal{M}_2(0)^2$ |
|---|---:|---:|---:|
| Standard $J(z)$, $\epsilon_H = 0$ (2512.24508) | $+5.795\times 10^8$ | $+1.191\times 10^9$ | $+14.570$ |
| Standard $J(z)$, $\epsilon_H = 1$ (2512.24508) | $+2.010\times 10^8$ | $+4.645\times 10^8$ | $+5.683$ |
| Symmetric $J_{\mathrm{sym}}(z)$, $\epsilon_H = 0$ (2303.13206) | $+9.547\times 10^8$ | $+1.883\times 10^9$ | $+23.033$ |
| Sharp LHC $\theta(\sigma_k - \sigma_{\mathrm{lhc}})$ | $+1.155\times 10^8$ | $+2.822\times 10^8$ | $+3.453$ |
| $\alpha = 0$ family (2303.13206) | $+1.004\times 10^9$ | $+1.964\times 10^9$ | $+24.033$ |
| $\alpha = 1$ family (2303.13206) | $+2.169\times 10^9$ | $+3.967\times 10^9$ | $+48.538$ |
| $\alpha = 2$ family (2303.13206) | $+7.956\times 10^9$ | $+1.309\times 10^{10}$ | $+160.193$ |

As $|a_{nn}|$ grows from $0.5\text{ fm}$ to $18.9\text{ fm}$, the all-orders/one-loop ratio increases from $1.054$ to $2.055$ due to the $\ln(|a_{nn}|M_\pi)$ rescattering enhancement. Note also that the exact $\mathcal{L}_\infty,\mathcal{R}_\infty$ inversion $\mathcal{T} = \mathcal{L}_\infty^{-1}\Delta\mathcal{D}\mathcal{R}_\infty^{-1}$, $\mathcal{K}_{\mathrm{df},3} = \mathcal{T}(1+\boldsymbol{\rho}\mathcal{L}_\infty\mathcal{T})^{-1}$ converges cleanly (reconstruction error $3.2\times 10^{-16}$) for $a_{nn}=-0.5,-1.0,-2.0\text{ fm}$ (yielding $c_B(\mathcal{K}/9) = 7.55\times 10^4, 6.98\times 10^5, 1.057\times 10^7$, vs $c_B(\Delta\mathcal{D}) = 6.32\times 10^4, 4.64\times 10^5, 3.23\times 10^6$), because $L_{\mathrm{diag}} = \frac{1}{3} + \mathbf{M}_2\boldsymbol{\rho} > 0$ everywhere. For $|a_{nn}| \gtrsim 3\text{ fm}$ (including physical $a_{nn}=-18.9\text{ fm}$), $L_{\mathrm{diag}}(r)$ crosses zero at $r = 6.03\text{ MeV}$ ($\min L_{\mathrm{diag}} = -0.416$), preventing naive subthreshold inversion of $\mathcal{L}_\infty$ at $E_{\mathrm{kin}}=0$.

**Comparison with arXiv:2512.24508 box kinematics:** Using the exact ${}^1\!S_0$ parametrization of arXiv:2512.24508 ($M_\pi = 0.15 M_N$, $\mathcal{M}_2(0) = 4168.9$), the one-loop $\epsilon_H: 0\to 1$ shift at threshold is $+7.794\times 10^7$ (purely in the pole-free window $r < 87\text{ MeV}$). In the $n_P^2 = 1$ frame at $M_N L = 20$ ($p = 2\pi/L = 295\text{ MeV}$), the lowest interacting $G_1$ level in Table 4 of arXiv:2512.24508 has lab energy $E = 3.0430 M_N$ (corresponding to free state $(0,0,1),(0,0,0),(0,0,0)$ at $E_{\mathrm{free}} = 3.0482 M_N$), hence CM energy $E^* = \sqrt{E^2 - P^2} = 3.02674 M_N$. Evaluating the one-loop $\epsilon_H: 0\to 1$ difference at $E^*$ gives $+1.371\times 10^3$ (suppression factor $1.76\times 10^{-5}$ relative to threshold), corresponding via $\Delta E = -\frac{1}{8}\Delta\mathcal{K}_{\mathrm{df},3}/(M_N^3 L^6)$ (with $\max\mathrm{eig}(\overline{\mathcal{A}}[\mathcal{K}_B])/p^2 = 4$ for this state) to a free-state estimate of $\Delta E \approx -0.044\text{ MeV} \approx -4.7\times 10^{-5} M_N$ ($-0.132\text{ MeV}$ for the excited cluster with eigenvalue $12$). Because this is only a one-loop free-state estimate—and full QC3 shifts in Fig. `G1AB` of arXiv:2512.24508 reach $\sim -5\times 10^{-3} M_N$ at $c_B = 100$—it should be viewed as a kinematic suppression check rather than a full interacting QC3 explanation of the $\sim 10^{-5} M_N$ stability reported in Sec. 5.2 of arXiv:2512.24508.

### 4.3 Two-Body-Resummed One-Exchange and Coupled ${}^1\!S_0 + {}^3\!P_J$ One-Loop Effects in $(c_A, c_B)$

To quantify directly how nonperturbative ${}^1\!S_0$ resummation and one-loop ${}^3\!P_J$ iterations alter the tree-level picture of Sec. 4.1, Part 3 of `rft_subtraction.py` computes three exact benchmarks at physical $a_{nn} = -18.9\text{ fm}$:

1. **Two-body-resummed ${}^1\!S_0$ one-exchange residual (analytic KSW & numerical LO Weinberg LS):**
   For any half-off-shell ${}^1\!S_0$ two-body amplitude $\mathcal{M}_2^{{}^1\!S_0}(q^*, k; q^{*2}) - \mathcal{M}_2^{{}^1\!S_0}(q^*, q^*; q^{*2}) = \alpha_2(q^*)(k^2-q^{*2}) + \alpha_4(k^4-q^{*4}) + \mathcal{O}(p^6)$, any term $f(q_p^*)(k_p^{*2}-q_p^{*2})$ (including non-analytic $-i q^*$ unitarity cuts, verified to norm $<3\times 10^{-18}$) cancels identically under $\mathcal{A}$, leaving pure $c_B$ ($c_A = 0$):
   - In **exact analytic KSW counting** (all-orders $C_0$ in DR + perturbative OPE, UV-finite and regulator-independent), the half-off-shell pion-bubble integral $I_\pi(k; q^*) = \frac{g_A^2 M_N M_\pi^2}{16\pi F_\pi^2 k}\arctan\!\left(\frac{k}{M_\pi - i q^*}\right)$ (verified numerically to $2.3\times 10^{-16}$) generates an exact $a_{nn}^2$-enhanced contribution via $\alpha_4$:
     $$
     c_B^{(\text{KSW 1-bub})} = -\frac{8\pi g_A^2 M_N^5 a_{nn}^2}{5 F_\pi^2 M_\pi}\left(\frac{\Lambda_{\mathrm{EFT}}}{M_\pi}\right)^2 = \frac{a_{nn} M_\pi}{5}\,c_B^{(C_0\times\mathrm{OPE},\,\text{Born})} = -4.751\times 10^7 \qquad (c_A = 0).
     $$
     Combining tree + 1-bubble $\alpha_0\alpha_4$ ($-6.548\times 10^7$), $\alpha_2^2$ ($-9.984\times 10^6$), $\alpha_2\times{}^3\!P_J$ ($+3.693\times 10^6$), and ${}^1\!S_0\times{}^3\!P_J$ ($+3.594\times 10^7$; note $\alpha_2^2 + \alpha_2\times{}^3\!P_J$ already includes $\mathrm{OPE}^2 = +3.415\times 10^5$) yields **$c_B^{(\text{KSW NLO 1-exch})} = -3.584\times 10^7$ ($c_A = 0$)**—**opposite in sign** to Born tree-level $+1.831\times 10^7$.
   - Solving the **exact half-off-shell LO Weinberg Lippmann–Schwinger equation** $T_2^{\mathrm{LO}} = V^{\mathrm{LO}} + V^{\mathrm{LO}} G_0 T_2^{\mathrm{LO}}$ (benchmarked against analytic KSW at $g_A = 0.01, \Lambda = 50\text{ GeV}$ to $<0.1\%$) at physical $a_{nn}=-18.9\text{ fm}$ converges smoothly as $\Lambda \to \infty$ to the KSW value (with $c_A = 0$):

| LO Weinberg LS regulator & $\Lambda$ | $C_0^{\mathrm{LO}}$ $[\mathrm{GeV}^{-2}]$ | $c_B(\alpha_0\alpha_4)$ | $c_B(\alpha_2^2)$ | $c_B({}^1\!S_0\times{}^3\!P_J)$ | $c_B(\alpha_2\times{}^3\!P_J)$ | Total resummed 1-exch $c_B$ |
|---|---:|---:|---:|---:|---:|---:|
| Nonlocal $n=2$, $\Lambda=350\text{ MeV}$ | $-102.99$ | $-5.398\times 10^7$ | $-9.565\times 10^6$ | $+3.594\times 10^7$ | $+3.615\times 10^6$ | $-2.399\times 10^7$ |
| Nonlocal $n=2$, $\Lambda=450\text{ MeV}$ | $-91.52$ | $-6.112\times 10^7$ | $-9.596\times 10^6$ | $+3.594\times 10^7$ | $+3.621\times 10^6$ | $-3.116\times 10^7$ |
| Nonlocal $n=2$, $\Lambda=500\text{ MeV}$ | $-87.53$ | $-6.253\times 10^7$ | $-9.596\times 10^6$ | $+3.594\times 10^7$ | $+3.621\times 10^6$ | $-3.257\times 10^7$ |
| Nonlocal $n=2$, $\Lambda=600\text{ MeV}$ | $-81.57$ | $-6.393\times 10^7$ | $-9.589\times 10^6$ | $+3.594\times 10^7$ | $+3.619\times 10^6$ | $-3.396\times 10^7$ |
| Nonlocal $n=2$, $\Lambda=1000\text{ MeV}$ | $-69.55$ | $-6.506\times 10^7$ | $-9.565\times 10^6$ | $+3.594\times 10^7$ | $+3.615\times 10^6$ | $-3.507\times 10^7$ |
| Local OPE $n=2$ / NL $C_0$, $350\text{–}600\text{ MeV}$ | $-100.5$ to $-79.0$ | $-5.24$ to $-6.35\times 10^7$ | $-6.19$ to $-7.43\times 10^6$ | $+3.594\times 10^7$ | $+2.91$ to $+3.19\times 10^6$ | $-1.971\text{ to }-3.177\times 10^7$ |
| Analytic KSW NLO ($\Lambda\to\infty$, DR) | — | $-6.548\times 10^7$ | $-9.984\times 10^6$ | $+3.594\times 10^7$ | $+3.693\times 10^6$ | $-3.584\times 10^7$ |

2. **Two-body one-loop iterated ${}^3\!P_J$ ($\mathrm{OPE}^2$) $\times$ ${}^1\!S_0$ (exact closed form, first two-nucleon $c_A \neq 0$):**
   Tree-level ${}^3\!P_J$ OPE gives $c_A = 0$ because it lacks the two-body spin-orbit structure $I_2 = i(\boldsymbol{\sigma}_1+\boldsymbol{\sigma}_2)\cdot(\mathbf{a}\times\mathbf{k})P_1$ (for which $(a^2+k^2-2q^{*2})I_2 \times P_0$ projects to $+\frac{1}{4}(\mathcal{K}_A - \mathcal{K}_B)$, residual $6.9\times 10^{-16}$). Iterating OPE once in the two-body ${}^3\!P_J$ channel ($V_{\mathrm{OPE}} G_0 V_{\mathrm{OPE}}$, including all intermediate partial waves such as ${}^3\!P_2\text{--}{}^3\!F_2$) yields UV-finite curvature coefficients $(B_0, B_1, B_2) = (-\frac{79}{2400}, +\frac{17}{4800}, -\frac{1}{96})\frac{M_N^3 g_A^4}{\pi F_\pi^4 M_\pi^3}$ (derived symbolically in `sympy` and confirmed by 3D numerical quadrature), giving the exact closed-form one-exchange residual:
   $$
   c_A^{(2\text{-body 1-loop }{}^3\!P_J\,\mathrm{OPE}^2\times{}^1\!S_0)} = -\frac{g_A^4 M_N^5}{384\pi F_\pi^4 M_\pi}\mathcal{M}_{2,0}\left(\frac{\Lambda_{\mathrm{EFT}}}{M_\pi}\right)^2 = -1.505\times 10^6, \qquad
   c_B = +\frac{g_A^4 M_N^5}{120\pi F_\pi^4 M_\pi}\mathcal{M}_{2,0}\left(\frac{\Lambda_{\mathrm{EFT}}}{M_\pi}\right)^2 = +4.816\times 10^6
   $$
   (ratio $c_B/c_A = -16/5$; also verified to $<10^{-5}$ by an independent $(J,L,S)$ partial-wave Lippmann–Schwinger solver for ${}^3\!P_0, {}^3\!P_1$, and coupled ${}^3\!P_2\text{--}{}^3\!F_2$; regulating 1-loop at $\Lambda = 500\text{ MeV}$ gives $c_A = -1.521\times 10^6, c_B = +4.642\times 10^6$, while iterating OPE to all orders in ${}^3\!P_0 + {}^3\!P_1 + ({}^3\!P_2\text{--}{}^3\!F_2)$ enhances the loop piece to $c_A = -1.74\text{ to }-2.18\times 10^6$ [$-1.98\times 10^6$ at $\Lambda=500\text{ MeV}$] and $c_B = +4.82\text{ to }+5.96\times 10^6$ across $\Lambda = 350\text{–}600\text{ MeV}$ due to the attractive ${}^3\!P_0$ tensor force).

3. **Three-body one-loop coupled ${}^3\!P_J\text{--}{}^3\!P_J\text{--}{}^1\!S_0$ Bull's-head and $H(\mathbf{k})$ dependence in $c_A$:**
   Direct checks of all one-loop Bull's-head topologies (verified against exact 3-particle Slater-determinant third-order perturbation theory to relative error $6.53\times 10^{-14}$) show that any diagram with at most one ${}^3\!P_J$ vertex or with ${}^1\!S_0$ separating two ${}^3\!P_J$ vertices gives $c_A = 0$; nonzero $c_A$ enters when two adjacent ${}^3\!P_J$ vertices couple to ${}^1\!S_0$ (`2 x (OPE_3P, OPE_3P, 1S0)`). Integrating the exact RFT on-shell $\mathcal{D}_\infty^{(2), H}$ in the pole-free window $r \in [0, M_\pi/\sqrt{3}]$ ($N_r = 16 \to 32$ converged to $0.08\%$) gives an exact cutoff shift $\Delta c_A(\epsilon_H: 0 \to 1) = +2.549\times 10^6$ ($\Delta c_B = +7.801\times 10^5$), shifting the complete one-loop $\mathcal{M}_3^{(3)} - \mathcal{D}_\infty^{(2), H}$ from $c_A = -1.353\times 10^6$ ($\epsilon_H = 0$, $c_B = -2.513\times 10^6$) to $c_A = +1.196\times 10^6$ ($\epsilon_H = 1$, $c_B = -1.732\times 10^6$). Thus, while $c_A$ vanishes at tree-level LO $2N$ and in the pure-${}^1\!S_0$ $H$-cutoff ladder (making it $\sim 300\text{–}1000\times$ less contaminated than $c_B^{(H)} \sim 10^9$), coupled ${}^3\!P_J\text{--}{}^1\!S_0$ one-loop two-nucleon effects already exceed $|c_A^{(3)}| = 4.93\times 10^4$, underscoring the need for a unified nonperturbative coupled-channel matching.

---

## 5. Accuracy and Momentum Range of the Quadratic Truncation

Using 200 random equal-energy on-shell 3n CM-frame configurations per momentum point (`truncation_range.py`; sample-size check at $p_{\mathrm{rms}} = 0.25 M_\pi$: $N_{\mathrm{cfg}} = 50, 100, 200, 400$ gives mean $V_{2\pi}$ error $0.1666, 0.1653, 0.1656, 0.1660$; at $0.50 M_\pi$: $0.5127, 0.5273, 0.5211, 0.5156$):

| $p_{\mathrm{rms}}/M_\pi$ | $V_{c_1}^{(3)}$ unreg | $V_{c_1}^{(3)}$ NL500 | $V_{c_1}^{(3)}$ loc500 ($n=2$) | $V_{2\pi}^{(3)}$ RS | $V_{2\pi}^{(3)}$ BM | $\mathrm{N}^3\mathrm{LO}$ $2\pi+2\pi 1\pi$ | $\|V_{c_3}\|/\|V_{c_1}\|$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.02 | 0.0023 | 0.0023 | 0.0023 | 0.0013 | 0.0015 | 0.0013 | 0.002 |
| 0.05 | 0.0148 | 0.0148 | 0.0148 | 0.0081 | 0.0095 | 0.0080 | 0.016 |
| 0.10 | 0.0582 | 0.0582 | 0.0582 | 0.0305 | 0.0350 | 0.0308 | 0.059 |
| 0.15 | 0.1297 | 0.1297 | 0.1298 | 0.0672 | 0.0758 | 0.0684 | 0.130 |
| 0.20 | 0.2254 | 0.2254 | 0.2256 | 0.1099 | 0.1203 | 0.1126 | 0.218 |
| 0.30 | 0.4988 | 0.4990 | 0.4998 | 0.2244 | 0.2311 | 0.2380 | 0.446 |
| 0.50 | 1.3708 | 1.3743 | 1.3796 | 0.5208 | 0.4784 | 0.5769 | 0.988 |
| 1.00 | 6.2270 | 6.4100 | 6.4639 | 1.5925 | 1.3385 | 1.8630 | 2.547 |
| 2.00 | 40.319 | 61.566 | 55.023 | 5.1171 | 4.2778 | 6.2753 | 6.894 |
| 2.60 | 94.152 | 312.19 | 201.34 | 8.2755 | 6.9327 | 10.119 | 10.578 |

**Breakdown momenta $p_{\mathrm{rms}}/M_\pi$ (mean relative Frobenius error):**
- $V_{c_1}^{(3)}$ (unreg, NL450/500/600, loc500 $n=2$): 1% at $0.039$, 5% at $0.092$, 10% at $0.129$, 20% at $0.187$, 50% at $0.300$. (Gaussian loc500 $n=1$ shifts these slightly down: 10% at $0.124$, 50% at $0.286$.)
- $V_{2\pi}^{(3)}$ (set 1 RS): 1% at $0.055$, 5% at $0.127$, 10% at $0.188$, 20% at $0.279$, 50% at $0.487$. (95th-percentile errors at $0.10, 0.20, 0.30, 0.50 M_\pi$ are $0.037, 0.130, 0.271, 0.660$.)
- $\mathrm{N}^3\mathrm{LO}$ ($2\pi + 2\pi 1\pi$; *excludes* both $V_{\mathrm{ring}}^{(4)}$ (1–2) and $V_{\mathrm{ring}}^{(5),\mathrm{WT}}$ (5)): 1% at $0.055$, 5% at $0.126$, 10% at $0.186$, 20% at $0.271$, 50% at $0.457$.
- Tree-level LO $2N$ subtraction residuals (`rft_subtraction.py` Part 3d, full-propagator $\ell\le 5$ RFT subtraction, $N_{\mathrm{cfg}}=60$): $\mathrm{OPE}\times\mathrm{OPE}$ reaches 1% at $0.020$, 5% at $0.047$, 10% at $0.067$, 20% at $0.104$, 50% at $0.190$; full $C_0\times\mathrm{OPE}$ (independent of $C_0$) reaches 1% at $0.029$, 5% at $0.067$, 10% at $0.097$, 20% at $0.137$, 50% at $0.220$.
- Relative error scales accurately as $\mathcal{O}(p^2)$: at $p_{\mathrm{rms}}/M_\pi = 0.02, 0.05, 0.08, 0.10, 0.15$, `err/(p/M_pi)^2` equals $5.77, 5.90, 5.91, 5.82, 5.76$ ($c_1$) and $3.16, 3.23, 3.15, 3.05, 2.99$ ($V_{2\pi}$).
- **Nonperturbative ${}^1\!S_0$ $H$-dependent piece:** because of the virtual bound state at $1/|a_{nn}| = 10.4\text{ MeV}$, $c_B^{\mathrm{eff}}(p_0)/c_B(0) = 0.998\;(10\text{ keV})$, $0.976\;(0.1\text{ MeV})$, $0.889\;(0.5\text{ MeV})$, $0.650\;(2\text{ MeV})$, $0.386\;(5\text{ MeV})$, $0.192\;(10\text{ MeV})$, $0.063\;(20\text{ MeV})$, $0.0027\;(100\text{ MeV})$.

**Perturbative free-state shifts $\max|\Delta E|$ [MeV] for $n_P^2 = 1$ states in arXiv:2512.24508 boxes** *(exact Slater-determinant expectation value $\langle\Psi|V^{\mathrm{full}}|\Psi\rangle = \mathcal{A}_{123}[V^{\mathrm{full}}]/L^6 = \overline{\mathcal{A}}[v]/L^6$, no $1/6$ factor; $\mathrm{N}^3\mathrm{LO}$ column excludes both ring diagrams)*:

| State ($E_{\mathrm{free}}$) | $M_N L$ ($L$ [fm]) | $p_{\mathrm{rms}}/M_\pi$ | $c_1$ quad | $c_1$ exact | $c_3$ exact | $V_{2\pi}$ exact | $V_{2\pi}$ NL500 | $\mathrm{N}^3\mathrm{LO}$ ($2\pi+2\pi 1\pi$) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| $(0,0,1),(0,0,0),(0,0,0)$ ($3.0482$) | 20.00 (4.20) | 1.01 | 1.652 | 0.0533 | 0.5937 | 0.6470 | 0.6299 | 0.5156 |
| $(0,0,1),(1,0,0),(-1,0,0)$ ($3.1446$) | 20.00 (4.20) | 2.01 | 6.607 | 0.0506 | 0.9615 | 1.0060 | 0.6540 | 0.7308 |
| $(0,0,1),(0,0,0),(0,0,0)$ ($3.0482$) | 26.67 (5.60) | 0.76 | 0.165 | 0.0130 | 0.0814 | 0.0943 | 0.0935 | 0.0817 |
| $(0,0,1),(1,0,0),(-1,0,0)$ ($3.1446$) | 26.67 (5.60) | 1.51 | 0.661 | 0.0139 | 0.1505 | 0.1626 | 0.1419 | 0.1300 |
| $(0,0,1),(0,0,0),(0,0,0)$ ($3.0482$) | 40.00 (8.41) | 0.50 | 0.00645 | 0.00141 | 0.00392 | 0.00532 | 0.00532 | 0.00496 |
| $(0,0,1),(1,0,0),(-1,0,0)$ ($3.1446$) | 40.00 (8.41) | 1.01 | 0.02581 | 0.00192 | 0.00961 | 0.01128 | 0.01098 | 0.00990 |

*(These are free-state expectation values; two-body ${}^1\!S_0$ rescattering modifies interacting finite-volume shifts.)*

---

## 6. Error Budget and Exact Scope

- **Chiral truncation (irreducible 3NF):** Going $\mathrm{N}^2\mathrm{LO} \to \mathrm{N}^3\mathrm{LO}$ (including the Roy-Steiner $c_1$ shift $-0.74 \to -1.07\text{ GeV}^{-1}$ and all parameter-free long-range diagrams including $V_{\mathrm{ring}}^{(5),\mathrm{WT}}$) shifts $c_A$ by $+21.3\%$ and turns on $c_B = -660.9$ ($1.1\%$ of $|c_A|$, arising from a strong accidental cancellation between $+6954.9$ from ring (1–2) and $-7615.7$ from WT ring (5); $c_B^{(4),\mathrm{LR}}$ crosses zero at $g_A = \sqrt{82/45} \approx 1.350$). Next order ($\mathrm{N}^4\mathrm{LO}$) is expected at the $\sim 5$–$10\%$ level for $c_A$ and includes the first pure short-range $\mathcal{O}(p^2)$ $3n$ contact terms ($E_i p^2$).
- **$\pi N$ LEC variation:** Set 1 RS vs set 2 BM shifts $c_A^{(3)}$ by $9.5\%$ at $\mathrm{N}^2\mathrm{LO}$ ($-4.93\times 10^4$ vs $-5.40\times 10^4$); $c_1$ shift from $\mathrm{N}^3\mathrm{LO}$ to $\mathrm{N}^4\mathrm{LO}$ is $2.8\%$.
- **Numerical precision:** Algebraic projections $<10^{-14}$; $V_{\mathrm{ring}}^{(4)}$ (1–2) and $V_{\mathrm{ring}}^{(5),\mathrm{WT}}$ (5) 3D quadrature $\sim 3\text{–}6\times 10^{-6}$; STM $N_{\mathrm{panel}} = 32 \to 48$ shift $0.003\%$; $r_{\max} = 10 \to 20\text{ GeV}$ shift $<10^{-8}$; Monte Carlo sampling of truncation curve $\sim 0.3$–$1\%$.
- **Regulator and scheme dependence:** For irreducible 3NFs, $c_A^{(3)}, c_A^{(4),\mathrm{LR}}, c_B^{(4),\mathrm{LR}}$ are independent of the 3NF regulator at threshold; `rel5` depends explicitly on $\bar\beta_9$ and $C_0^{{}^1\!S_0}$, and $V_{2\pi\text{-cont}}$ on $C_T$. For the tree-level LO $2N$ RFT subtraction, $c_B^{(\mathrm{OPE}^2)}$ is insensitive ($<0.03\%$) to chiral NN regulators at threshold, whereas same-order $c_B^{(C_0\times\mathrm{OPE})}$ is invariant under nonlocal $n=1$ and all $n=2$ regulators (shifting by $+M_\pi^2/\Lambda^2 = +7.6\%$ only for a local $n=1$ Gaussian on OPE at $\Lambda=500\text{ MeV}$) but depends strongly on how $C_0^{{}^1\!S_0}$ is fixed at large $a_{nn}$ (varying from $+1.80\times 10^7$ at Born $a_{nn}=-18.9\text{ fm}$ to $+1.14\text{–}1.44\times 10^6$ for LO Weinberg bare $C_0^{\mathrm{LO}}(\Lambda)$). In the nonperturbative ${}^1\!S_0$ exchange ladder, $c_B^{(\mathrm{STM},H)}$ varies by an order of magnitude across choices of $H(\mathbf{k})$ (and diverges as $\alpha\to 3$).
- **Scope / What remains open:** This work computes (i) irreducible $\mathrm{N}^2\mathrm{LO}$ and $\mathrm{N}^3\mathrm{LO}$ chiral 3NF matching to $(c_A,c_B)$, (ii) tree-level $\nu=2$ $\mathrm{OPE}\times\mathrm{OPE}$, full $C_0\times\mathrm{OPE}$ (${}^1\!S_0 + {}^3\!P_J$), and NN-contact RFT subtraction residuals, (iii) all-orders LO pionless-EFT ${}^1\!S_0$ ($L=1$) $H(\mathbf{k})$ matching, and (iv) two-body-resummed ${}^1\!S_0$ one-exchange (KSW & LO Weinberg LS) and one-loop coupled ${}^3\!P_J\text{--}{}^1\!S_0$ benchmarks for $(c_A, c_B)$. Because the leading two-nucleon contribution to $c_B$ depends strongly on how $C_0^{{}^1\!S_0}$ is fixed and changes sign upon nonperturbative ${}^1\!S_0$ resummation at physical $a_{nn}=-18.9\text{ fm}$ (and even $c_A$ receives $\mathcal{O}(10^6)$, $H$-dependent coupled ${}^3\!P_J\text{--}{}^1\!S_0$ residuals at one loop), **the leading two-nucleon $c_B$ is not yet uniquely determined**. This work does **not** perform a full nonperturbative coupled-channel (${}^1\!S_0 + {}^3\!P_J$ + iterated $C_0/\mathrm{OPE}/\mathrm{TPE}$) relativistic 3n Faddeev-to-RFT matching above threshold, does not include $\mathrm{N}^4\mathrm{LO}$ 3NFs, and does not extend the arXiv:2512.24508 parameterization to $\mathcal{O}(p^4)$ (which is required to capture $c_3$).

---

## 7. Reproduction and Files

Run `bash reproduce.sh` (or `./reproduce.sh`; 1 CPU core, `<3` GB RAM, ~2–3 minutes total):
- `derive_matching.py` $\to$ `matching_results.json`
- `rft_subtraction.py` $\to$ `rft_subtraction_results.json`
- `truncation_range.py` $\to$ `truncation_results.json`

## 8. References (All Opened Directly)

1. W. Schaaf and S. R. Sharpe, *Implementing the three-neutron quantization condition*, arXiv:2512.24508 (JHEP 04 (2026) 135).
2. Z. T. Draper, M. T. Hansen, F. Romero-López, and S. R. Sharpe, *Three relativistic neutrons in a finite volume*, arXiv:2303.10219 (JHEP 07 (2023) 226).
3. J. Baeza-Ballesteros, J. Bijnens, T. Husek, F. Romero-López, S. R. Sharpe, and M. Sjö, *The isospin-3 three-particle $K$-matrix at NLO in ChPT*, arXiv:2303.13206.
4. S. R. Sharpe, *Three-particle scattering amplitudes from lattice QCD*, arXiv:2601.04147 (PoS LATTICE2025 021).
5. E. Epelbaum, A. Nogga, W. Glöckle, H. Kamada, Ulf-G. Meißner, and H. Witała, *Three-Nucleon Forces from Chiral Effective Field Theory*, arXiv:nucl-th/0208023 (Phys. Rev. C 66, 064001 (2002)).
6. K. Hebeler and A. Schwenk, *Chiral three-nucleon forces and neutron matter*, arXiv:0911.0483 (Phys. Rev. C 82, 014314 (2010)).
7. V. Bernard, E. Epelbaum, H. Krebs, and Ulf-G. Meißner, *Subleading contributions to the chiral three-nucleon force I: long-range terms*, arXiv:0712.1967 (Phys. Rev. C 77, 064004 (2008)).
8. V. Bernard, E. Epelbaum, H. Krebs, and Ulf-G. Meißner, *Subleading contributions to the chiral three-nucleon force II: short-range terms and relativistic corrections*, arXiv:1108.3816 (Phys. Rev. C 84, 054001 (2011)).
9. P. Reinert, H. Krebs, and E. Epelbaum, *Semilocal momentum-space regularized chiral two-nucleon potentials up to fifth order*, arXiv:1711.08821 (Eur. Phys. J. A 54, 86 (2018)).
