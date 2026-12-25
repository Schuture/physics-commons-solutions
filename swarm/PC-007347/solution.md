# Solution to PC-007347: Effects of the Nonadditive Total-Spin Casimir $\vec{S}^2$ on Eigenstate Thermalization in $\mathrm{SU}(2)$-Symmetric Spin-1/2 Chains

## Executive Summary

This is a **partial result** on the question of PC-007347. We treat the three total-spin scaling regimes $S = O(1)$, $S = O(\sqrt{L})$ and $S = O(L)$ in bulk finite-temperature energy-density windows of nonintegrable $\mathrm{SU}(2)$-symmetric spin-$1/2$ chains, combining **(a) exact $\mathrm{SU}(2)$ representation-theory derivations** (generalized Weyl tensor-character projection, exact $\beta = 0$ $6j$/$9j$-recoupling sum rules, exact first frequency moments, and finite-$\beta$ high-temperature cumulant expansions) with **(b) exact diagonalization (ED) finite-size scaling** for $L = 10, 12, 14, 16, 18, 20$ on the periodic extended Heisenberg chain studied by Patil & Rigol (PRB 111, 205126, 2025; arXiv:2503.01846) and Noh et al. (APL Quantum 3, 026103, 2026; arXiv:2507.07249):
$$H = -\sum_{i=1}^{L} \vec{S}_i \cdot \vec{S}_{i+1} - \lambda \sum_{i=1}^{L} \vec{S}_i \cdot \vec{S}_{i+2}, \qquad \lambda = 3 \text{ (PBC)},$$
noting that $H = 2 H_{\mathrm{Noh}}$ for Noh et al.'s $\lambda_{\mathrm{Noh}} = 0.25$ chain ($\beta_{\mathrm{PR}} = \beta_{\mathrm{Noh}}/2$, $\Omega_{\mathrm{PR}} = 2\Omega_{\mathrm{Noh}}$).

### Main conclusions

Once the multiplet-resolved thermodynamic entropy $S_{\mathrm{th}}(E, S)$ and the kinematic Clebsch–Gordan factors are accounted for, we find no $O(L^{-1/2})$ correction from the nonadditivity of $\vec{S}^2$ in paramagnetic bulk energy windows. The status of the separate statements differs:

1. **Diagonal elements (Theorem 1, analytic).** In a phase with finite spin susceptibility $\chi_s(\beta)>0$ and finite correlation length $\xi(\beta)<\infty$, every local scalar ($k=0$) reduced diagonal function $T^{(0)}$ is an even function of $S+\tfrac12$, with no term linear in $S/L$, and every rank-$k\ge1$ local spherical tensor scales as $T^{(k)}\sim(S/L)^k$. For an $M=\langle S^z\rangle=0$ approximate microcanonical state ($S\lesssim O(\sqrt L)$), the difference between time average and thermal average is then $O(L^{-1})$ for $k=0$, zero for $k=1$, and $O(L^{-k/2})$ for $k\ge2$. Murthy et al. (PRL 130, 140402, 2023; arXiv:2206.05310) assume, for some systems, a term linear in $s/N$ in the rank-2 reduced element, which gives $O(L^{-1/2})$. This linear $s/N$ assumption fails in paramagnetic windows, so their example gives $O(1/L)$ there.
2. **Off-diagonal elements and the KMS relation (Theorems 2–3).** The infinite-temperature integrated weights and the first frequency moment are given in closed form, and their $\bar S$-dependence is $O(S/L^2)$ for the weights. For the frequency-resolved dynamical term in the fine-grained KMS parameter we obtain
   $$-\Gamma_S^{\mathrm{KMS}}(\Omega) = c_O(\beta,\Omega)\frac{S+\tfrac{1}{2}}{L^2} + \dots,$$
   that is $O(L^{-2})$, $O(L^{-3/2})$ and $O(L^{-1})$ in the three regimes. **This assumes that the spectral function is analytic in $(S+\tfrac12)/L$; it is proved only for infinite-temperature frequency moments and supported numerically for $L=16$–$20$.** Under this assumption the dynamical part $\Gamma_S$ does not follow the $s/\sqrt N$ ansatz of Noh et al. (arXiv:2507.07249). The $L^{-1/2}$ correction that they derive from the multiplet entropy (their Appendix B7, which leaves $\Gamma_S$ undecided) remains and is confirmed here.
3. **Origin of the $O(L^{-1/2})$ terms.** At $S\sim\sqrt L$ they come from the multiplet entropy, $-\partial_S S_{\mathrm{th}} = \frac{4S}{L}-\frac{2}{2S+1}+\dots$, and from the multiplicity derivative $\partial_S\ln(2S+1)$. The kinematic Clebsch–Gordan ratio $-\frac{1}{\Delta S}\ln[C(+\Delta S)/C(-\Delta S)]$ is $O(S^{-3})$, with prefactor $4/(S+\tfrac12)^3$ for $k=4$, $\Delta S=2$ ($+0.2533$ at $S=3$). In our data at $L\le20$ the nonmonotonic dependence on $S$ seen in Noh et al., Fig. 4(b), disappears when this term and the discrete entropy curvature are subtracted.
4. **Off-diagonal statistics (numerical finding for $L\le20$ only).** In well-populated bulk bins the distribution of off-diagonal elements is close to Gaussian ($\Gamma_O-\pi/2\lesssim$ a few $10^{-3}$), and the ratio of diagonal to off-diagonal variance is $2.1$–$2.4$, near the GOE value 2. The $\Delta S=+2$ channel of $B$ at $(S,S')=(4,6)$ has excess kurtosis $0.167\pm0.017$, which we attribute to variance mixing. For $S=O(L)$ the evidence is thin.

The infinite-temperature diagonal values with $S(S+1)/L^2$ dependence were already given by Patil & Rigol (arXiv:2503.01846, Eqs. 12–13 and App. C).

### Summary Table of Scaling Laws

| Quantity | Kinematic vs Dynamical | $S = O(1)$ | $S = O(\sqrt{L})$ | $S = O(L)$ |
|---|---|---|---|---|
| Diagonal reduced ME $T^{(0)}(E,S) - T^{(0)}(E,0)$ | Dynamical (Casimir-even) | $O(L^{-2})$ | $O(L^{-1})$ | $O(1)$ |
| Diagonal reduced ME $T^{(k)}(E,S)$ ($k \ge 1$) | Dynamical (Weyl proj.) | $O(L^{-k})$ | $O(L^{-k/2})$ | $O(1)$ |
| Murthy $M=0$ error $|\langle T^{(0)}\rangle_t - \langle T^{(0)}\rangle_{\mathrm{th}}|$ | Dynamical | $O(L^{-1})$ | $O(L^{-1})$ | N/A ($\mathrm{var}(S)>O(L)$) |
| Murthy $M=0$ error $|\langle T^{(k\ge 2)}\rangle_t - \langle T^{(k\ge 2)}\rangle_{\mathrm{th}}|$ | Dynamical | $O(L^{-k})$ | $O(L^{-k/2}) \le O(L^{-1})$ | N/A ($\mathrm{var}(S)>O(L)$) |
| Off-diag. variance $\overline{\lvert\langle\alpha'\|\hat{O}\|\alpha\rangle\rvert^2}$ | Dynamical ($S_{\mathrm{th}}$) | $e^{-S_{\mathrm{th}}}$ (log corr. $-2\ln L$ in $S_{\mathrm{th}}$) | $e^{-S_{\mathrm{th}}}$ (log corr. $-\tfrac{3}{2}\ln L$) | $e^{-S_{\mathrm{th}}}$ (log corr. $-\ln L$) |
| Off-diag. non-Gaussianity $|\Gamma_O - \pi/2|$, $|\kappa_4|$ | Dynamical | small (numerical, $L\le20$) | small (numerical, $L\le20$) | small, thin evidence ($L\le20$) |
| KMS $\Delta S = 0$ error $|\beta_{\mathrm{eff}} - \beta|$ | Dynamical | $O(L^{-1})$ | $O(L^{-1})$ | $O(L^{-1})$ |
| Multiplet entropy slope $-\Sigma_S - (\beta\gamma)_\infty$ | **Kinematic / entropy** | $O(1)$ | **$O(L^{-1/2})$** | $O(L^{-1})$ |
| Multiplet degeneracy shift $\partial_S \ln(2S+1)$ | **Kinematic (Weyl)** | $O(1)$ | **$O(L^{-1/2})$** | $O(L^{-1})$ |
| CG KMS ratio $-\frac{1}{\Delta S}\ln\frac{C(+\Delta S)}{C(-\Delta S)}$ ($m=q=0$) | **Kinematic (CG)** | $O(1)$ ($\sim S^{-3}$) | $O(L^{-3/2})$ | $O(L^{-3})$ |
| Integrated sum-rule derivative $\Gamma_S^{\mathrm{int}} = \partial_S \ln \bar{G}_{\mathrm{sym}}$ | **Dynamical (6j)** | **$O(L^{-2})$** | **$O(L^{-3/2})$** | **$O(L^{-1})$** |
| Symmetrized KMS residual $-\Gamma_S^{\mathrm{KMS}}(\Omega)$ (assuming analyticity in $(S+\frac12)/L$) | **Dynamical (ETH)** | **$O(L^{-2})$** | **$O(L^{-3/2})$** | **$O(L^{-1})$** |
| Single-channel directional $\Gamma_S(+\Omega)$ ($\Omega \neq 0$) | **Dynamical (shift)** | $O(L^{-1})$ | $O(L^{-1})$ | $O(L^{-1})$ |

---

## Part I: Analytic $\mathrm{SU}(2)$ Representation-Theory & High-$T$ Derivations

### 1. Theorem 1: Generalized Weyl Tensor-Character Projection and Diagonal ETH

Decompose the $L$-qubit Hilbert space via Schur–Weyl duality into spin-$S$ irreducible representations and invariant multiplicity spaces:
$$\mathcal{H} = \bigoplus_{S} \mathcal{H}_{\mathrm{sym}}^{(S)} \otimes \mathcal{H}_{\mathrm{inv}}^{(S)}, \qquad \dim \mathcal{H}_{\mathrm{sym}}^{(S)} = 2S+1, \qquad D_S(L) := \dim \mathcal{H}_{\mathrm{inv}}^{(S)} = \frac{2S+1}{L/2 + S + 1}\binom{L}{L/2 + S}.$$
Let $T^{(k)}_q$ be a local rank-$k$ spherical tensor operator acting on $O(1)$ sites, obeying the Wigner–Eckart theorem in the Shankar/Noh/Patil–Rigol convention $\langle \alpha', m' | T^{(k)}_q | \alpha, m \rangle = \langle S_{\alpha'}, m' | S_\alpha, m; k, q \rangle \langle \alpha' \| T^{(k)} \| \alpha \rangle$. For any $\mathrm{SU}(2)$-invariant Hamiltonian $H$ and $g \in \mathrm{SU}(2)$ represented by $U(g)$:
$$\mathrm{Tr}_{\mathcal{H}}\!\left[T^{(k)}_0 e^{-\beta H} U(g)\right] = \sum_{S} \mathrm{Tr}_{\mathcal{H}_{\mathrm{inv}}^{(S)}}\!\left[T^{(k)} e^{-\beta H}\right] \Phi_S^{(k)}(g), \qquad \Phi_S^{(k)}(g) := \sum_{m=-S}^{S} \langle S, m | S, m; k, 0 \rangle D^{(S)}_{mm}(g).$$
Writing any group element in conjugacy form $g = h(\Omega) e^{i\phi S^z} h(\Omega)^{-1}$ with rotation axis $\Omega = (\theta,\varphi)$ and angle $\phi \in [0, 2\pi]$, the Haar measure is $dg = \frac{1}{\pi}\sin^2(\phi/2)\,d\phi\,\frac{d\Omega}{4\pi}$. Because $e^{-\beta H + i\phi S^z}$ commutes with $S^z$, only $q=0$ survives under conjugation:
$$\mathrm{Tr}_{\mathcal{H}}\!\left[T^{(k)}_0 e^{-\beta H} U(h e^{i\phi S^z} h^{-1})\right] = D^{(k)}_{00}(h^{-1})\,\mathrm{Tr}_{\mathcal{H}}\!\left[T^{(k)}_0 e^{-\beta H + i\phi S^z}\right], \qquad \Phi_S^{(k)}(h e^{i\phi S^z} h^{-1}) = D^{(k)}_{00}(h^{-1})\,\chi_S^{(k)}(\phi),$$
where we define the **rank-$k$ tensor character**:
$$\chi_S^{(k)}(\phi) := \sum_{m=-S}^{S} \langle S, m | S, m; k, 0 \rangle e^{i m \phi}.$$
By Schur orthogonality of Wigner $D$-matrices on $\mathrm{SU}(2)$,
$$\int_{\mathrm{SU}(2)} dg\, \overline{\Phi_S^{(k)}(g)}\,\Phi_{S'}^{(k)}(g) = \frac{\delta_{S S'}}{2S+1} \sum_{m=-S}^{S} \langle S, m | S, m; k, 0 \rangle^2 = \frac{\delta_{S S'}}{2k+1} \qquad (2S, 2S' \ge k).$$
Since $\int \frac{d\Omega}{4\pi} |D^{(k)}_{00}(h(\Omega)^{-1})|^2 = \frac{1}{2}\int_{-1}^{1} P_k(u)^2\,du = \frac{1}{2k+1}$, the $(2k+1)$ factors cancel identically, yielding the **exact generalized Weyl orthogonality and projection identities**:
$$\frac{1}{\pi} \int_0^{2\pi} d\phi\, \sin^2\!\left(\frac{\phi}{2}\right) \overline{\chi_S^{(k)}(\phi)}\, \chi_{S'}^{(k)}(\phi) = \delta_{S S'} \qquad (2S, 2S' \ge k), \tag{1}$$
$$T^{(k)}(\beta, S) := \frac{\mathrm{Tr}_{\mathcal{H}_{\mathrm{inv}}^{(S)}}[T^{(k)} e^{-\beta H}]}{\mathrm{Tr}_{\mathcal{H}_{\mathrm{inv}}^{(S)}}[e^{-\beta H}]} = \frac{\int_0^{2\pi} d\phi\, \sin^2(\phi/2)\,\overline{\chi_S^{(k)}(\phi)}\, Z(\beta, i\phi)\, \langle T^{(k)}_0 \rangle_{\beta, i\phi}}{\int_0^{2\pi} d\phi\, \sin^2(\phi/2)\,\overline{\chi_S^{(0)}(\phi)}\, Z(\beta, i\phi)}. \tag{2}$$
We verified Eq. (1) numerically to machine precision ($\le 2.2 \times 10^{-16}$) for all $k = 0, 1, 2, 3, 4$ (`su2_eth_analytic.py`).

**Step 1 (Vanishing low-order cumulants in a paramagnetic phase):** Expand $\langle T^{(k)}_0 \rangle_{\beta, i\phi} := \mathrm{Tr}[T^{(k)}_0 e^{-\beta H + i\phi S^z}] / Z(\beta, i\phi)$ around $\phi = 0$. The operator $(S^z)^n$ decomposes purely into spherical tensors of rank $r \le n$, so by $\mathrm{SU}(2)$ invariance of $e^{-\beta H}$ and spin-flip parity ($\phi \to -\phi$):
$$\mathrm{Tr}\!\left[T^{(k)}_0 e^{-\beta H} (S^z)^n\right] = 0 \quad \forall\, n < k, \qquad \langle T^{(k)}_0 \rangle_{\beta, i\phi} = c_k(\beta)\,(i\phi)^k + c_{k+2}(\beta)\,(i\phi)^{k+2} + \dots, \tag{3}$$
where $c_k(\beta) = \frac{1}{k!} \langle T^{(k)}_0 (S^z)^k \rangle_{\beta, c}$. Crucially, in any paramagnetic phase with finite correlation length $\xi(\beta) < \infty$ (which in 1D short-range spin chains holds for *all* $\beta \in (-\infty, +\infty)$ by transfer-matrix analyticity), the connected cumulant $c_k(\beta)$ receives contributions only from spins within distance $O(\xi(\beta))$ of the support of $T^{(k)}_0$ (any disconnected pairing $\langle S_i^z S_j^z \rangle$ leaves $\langle T^{(k)}_0 (S^z)^{k-2}\rangle_\beta = 0$), so **$c_k(\beta) = O(1)$ independent of $L$**, while $\ln Z(\beta, i\phi) = L f(\beta) - \frac{1}{2} L\chi_s(\beta)\phi^2 + \frac{1}{24}L\kappa_4(\beta)\phi^4 + \dots$ with finite $\chi_s(\beta) > 0$.

**Step 2 (Exact evaluation for $k = 0$):** Since $\chi_S^{(0)}(\phi) = \frac{\sin(x\phi)}{\sin(\phi/2)}$ with $x := S + \tfrac{1}{2}$ is odd in $x$ while $\langle T^{(0)}_0 \rangle_{\beta, i\phi} = o_0(\beta) + o_2(\beta)\phi^2 + O(\phi^4)$ is even in $\phi$, both numerator and denominator of Eq. (2) are odd functions of $x$, so **$T^{(0)}(\beta, S)$ is an exact even function of $x = S + \tfrac{1}{2}$**, i.e., a function purely of the quadratic Casimir $C_2(S) = S(S+1) = x^2 - \tfrac{1}{4}$. Evaluating the Gaussian integrals with $A = L\chi_s(\beta)$, $\int_{-\infty}^\infty \phi^{2n+1}\sin(x\phi)e^{-A\phi^2/2}d\phi = (-\partial_x^2)^n\big[\sqrt{2\pi/A}\,(x/A)e^{-x^2/(2A)}\big]$ yields:
$$T^{(0)}(\beta, S) = o_0(\beta) + \frac{3 o_2(\beta)}{\chi_s(\beta)}\frac{1}{L} - \frac{o_2(\beta)}{\chi_s(\beta)^2}\frac{S(S+1)}{L^2} + O\!\left(\frac{1}{L^2}, \frac{S^4}{L^4}\right). \tag{4}$$
At $\beta = 0$ for Patil & Rigol's $A = -\frac{1}{\sqrt{3}L}\sum_i \vec{S}_i\cdot\vec{S}_{i+1}$, $\chi_s(0) = \frac{1}{4}$ and $o_2(0) = \frac{1}{16\sqrt{3}}$, giving $T^{(0)}(0, S) = \frac{1}{\sqrt{3}}[\frac{3}{4L} - \frac{S(S+1)}{L^2}] + O(L^{-2})$, matching Patil & Rigol Eq. (12) identically. There is **no linear $O(S/L)$ term at any finite $\beta$**.

**Step 3 (Exact evaluation for all $k \ge 1$):** Substituting $Z(\beta, i\phi) \simeq Z(\beta) e^{-A\phi^2/2}$ ($A = L\chi_s(\beta)$) into Eq. (2) in the subextensive regime $S \ll L$ ($S = O(1)$ and $S = O(\sqrt{L})$):
- For $S \gg k$, $\langle S, m | S, m; k, 0 \rangle \to P_k(m/S)$ (Legendre polynomial, verified since $\langle S,S|S,S;k,0\rangle \to 1$ and $\sum_m \langle S,m|S,m;k,0\rangle^2 = \frac{2S+1}{2k+1}$), so $\chi_S^{(k)}(\phi) \to 2S\,i^k j_k(x\phi)$ (spherical Bessel function). Rescaling $u = \sqrt{A}\,\phi$, $y = x/\sqrt{A}$ and applying the exact Weber–Sonine identity (proved by induction from $j_{k+1}(z) = -z^k \partial_z(z^{-k} j_k(z))$):
  $$\int_0^\infty du\, u^{k+2} j_k(y u)\, e^{-u^2/2} = \sqrt{\frac{\pi}{2}}\, y^k e^{-y^2/2}, \tag{5}$$
  the Gaussian factor $e^{-y^2/2}$ cancels identically between numerator and denominator for *every* $k \ge 0$, leaving ratio $A^{-k/2} y^k = (x/A)^k$ with unit prefactor.
- Including the exact discrete Clebsch–Gordan sum over $m = -S, \dots, S$ gives the exact finite-$S$ polynomial factor $\mathcal{P}_k(S) := 2^{-k}\sqrt{\prod_{j=1}^{k} [(2S+1)^2 - j^2]}$ (verified to $10^{-4}$–$10^{-6}$ in `su2_eth_analytic.py` for $k=1,2,3,4$ up to $L=1600$):
  $$T^{(k)}(\beta, S) = c_k(\beta)\, \frac{\mathcal{P}_k(S)}{\left[L\chi_s(\beta)\right]^k} \left[1 + O\!\left(\frac{1}{L}, \frac{S^2}{L^2}\right)\right] \qquad (S \ll L). \tag{6}$$
- In the extensive regime $S = s L = O(L)$, the integral Eq. (2) is dominated by the imaginary saddle $\phi_* = -i h(s)$ solving $\partial_h f(\beta, h) = s$, yielding $T^{(k)}(\beta, s L) = \langle T^{(k)}_0 \rangle_{\beta, h(s)} + O(L^{-1}) = O(1)$.
- Converting from fixed $(\beta, S)$ to microcanonical $(E, S)$ uses Eq. (4) for the scalar operator $H$: $E(\beta, S)/L = e_0(\beta) + e_1(\beta)/L + e_2(\beta) S(S+1)/L^2 + \dots$, so $\beta(E, S) = \beta_0(E/L) + O(L^{-1}, S(S+1)/L^2)$ preserves all scaling exponents in Eqs. (4) and (6).

**Explicit high-$T$ cumulants for the Patil–Rigol chain ($\lambda = 3$):** Exact cluster evaluation (`su2_eth_analytic.py`, converged to $10^{-4}$ between $L_{\mathrm{cl}} = 8$ and $10$) gives
$$\chi_s(\beta) = \frac{1}{4} + \frac{1}{2}\beta + \frac{3}{8}\beta^2 + O(\beta^3), \qquad c_2^{(B)}(\beta) = \frac{1}{8\sqrt{6}}\left(1 + \frac{15}{4}\beta + 5.375\beta^2 + O(\beta^3)\right),$$
so $T^{(2)}_{\mathrm{PR}}(\beta, S) / (S/L)^2 \to \frac{2}{\sqrt{6}}(1 - \frac{1}{4}\beta + O(\beta^2))$, specifically $0.81650$ at $\beta = 0$ and $0.79168$ at $\beta_{\mathrm{PR}} = 0.1$, while the $S(S+1)/L^2$ coefficient in $T^{(0)}_{\mathrm{PR}}(A)$ shifts from $-1/\sqrt{3} = -0.57735$ at $\beta = 0$ to $-0.51327$ at $\beta_{\mathrm{PR}} = 0.1$.

**Consequence for the assumption of Murthy et al.:** In Murthy et al. (PRL 130, 140402, 2023, Eq. (20)–(23) & Suppl. Notes 5–7), an initial $M = \langle S^z \rangle = 0$ approximate microcanonical state satisfies $\mathrm{var}(S_{x,y,z}) \le O(L)$, forcing $\langle S(S+1) \rangle = \sum_a \mathrm{var}(S_a) \le O(L)$ and hence $S \lesssim O(\sqrt{L})$. They obtain $O(L^{-1/2})$ by assuming, for some systems, a term linear in $S/L$ in the reduced element of a rank-2 operator; they do not make this assumption for $k=0$. By Eq. (6) this linear term is absent in a paramagnetic bulk window, so their example gives $O(1/L)$. For all ranks:
- For $k=0$: $|\langle T^{(0)}_0 \rangle_t - \langle T^{(0)}_0 \rangle_{\mathrm{th}}| \sim O(\langle S(S+1)\rangle / L^2) + O(L^{-1}) = \mathbf{O(L^{-1})}$.
- For $k=1$: the Clebsch–Gordan expectation value vanishes identically at $\langle \vec{S}\rangle = 0$.
- For all $k \ge 2$: $|\langle T^{(k)}_q \rangle_t - \langle T^{(k)}_q \rangle_{\mathrm{th}}| \sim |T^{(k)}(E, \sqrt{L})| = \mathbf{O(L^{-k/2}) \le O(L^{-1})}$.

The bound-cluster heuristic in Murthy et al. Suppl. Note 5 produces an $O(S/L)$ (or $O(1)$) reduced matrix element only if ferromagnetic clusters grow to macroscopic size ($\xi(\beta) \to \infty$, i.e., spontaneous symmetry breaking below $T_c$ in $d \ge 3$), not in a finite-temperature paramagnetic phase.

---

### 2. Theorem 2: Exact $\beta = 0$ $6j$/$9j$-Recoupling Off-Diagonal Sum Rules

For any Hermitian rank-$k$ spherical tensor $T^{(k)}_0$, Hermiticity implies $\langle \alpha \| T^{(k)} \| \alpha' \rangle = (-1)^k \sqrt{\frac{2S'+1}{2S+1}} \langle \alpha' \| T^{(k)} \| \alpha \rangle^*$, so the symmetric product entering Noh et al.'s ETH spectral function $G_{TT}(\bar{E}, \bar{S}; \Omega, \Delta S)$ is
$$\langle \alpha \| T^{(k)} \| \alpha' \rangle \langle \alpha' \| T^{(k)} \| \alpha \rangle = (-1)^k \sqrt{\frac{2S'+1}{2S+1}} \left|\langle \alpha' \| T^{(k)} \| \alpha \rangle\right|^2.$$
Define the exact $\beta = 0$ $\Omega$-integrated symmetric spectral weight between spin sectors $S$ and $S' = S + \Delta S$ (normalizing by the geometric-mean multiplicity $\sqrt{D_S(L) D_{S'}(L)}$, matching Patil & Rigol Sec. IV B):
$$\bar{G}_{\mathrm{sym}}^{(k)}(S, S') := \frac{1}{\sqrt{D_S(L) D_{S'}(L)}} \sum_{\alpha \in S,\, \alpha' \in S'} \sqrt{\frac{2S'+1}{2S+1}} \left|\langle \alpha' \| T^{(k)} \| \alpha \rangle\right|^2_{\mathrm{conn}}. \tag{7}$$
For a strictly local operator $T^{(k)}_A$ supported on $\ell$ sites acting between subsystem spins $j_A \to j_A'$, splitting the chain into $A$ ($\ell$ sites) and $B$ ($L-\ell$ sites, spin $J_B$, multiplicity $D_{J_B}(L-\ell)$) and applying the Wigner–Eckart $6j$-recoupling theorem gives the **exact, Hamiltonian-independent closed form**:
$$\bar{G}_{\mathrm{sym}}^{(k)}(S, S') = \frac{\sqrt{(2S+1)(2S'+1)}}{\sqrt{D_S(L) D_{S'}(L)}} \left|\langle j_A' \| T^{(k)}_A \| j_A \rangle_{\mathrm{Edm}}\right|^2 \sum_{J_B} D_{J_B}(L-\ell) \begin{Bmatrix} j_A' & S' & J_B \\ S & j_A & k \end{Bmatrix}^2 \quad (\Delta S \neq 0). \tag{8}$$

**Maximal spin-change theorem ($\Delta S = k$, $\ell = k$, $j_A = j_A' = k/2$):** Only a single bath spin $J_B = \bar{S} = S + k/2$ satisfies both triangle inequalities, and the $(2S+1)$, $(2S'+1)$ Weyl factors from $D_{J_B}/\sqrt{D_S D_{S'}}$ cancel those in the $6j$-symbol identically, yielding:
$$\bar{G}_{\mathrm{sym}}^{(k)}(\bar{S}, \Delta S = k) = c_k \prod_{r=1}^{k} \sqrt{\left(1 - \frac{2\bar{S} - k + 2r - 2}{L}\right)\left(1 + \frac{2\bar{S} - k + 2r + 2}{L}\right)} = c_k \prod_{r=1}^{k} \sqrt{\left(1 - \frac{2S + 2r - 2}{L}\right)\left(1 + \frac{2S + 2r + 2}{L}\right)} = c_k (1 - 4\bar{s}^2)^{k/2}\left[1 + O(L^{-1})\right], \tag{9}$$
where $\bar{s} = \bar{S}/L$. Its exact logarithmic derivative is
$$\Gamma_S^{\mathrm{int}} := \frac{\partial}{\partial \bar{S}} \ln \bar{G}_{\mathrm{sym}}^{(k)}(\bar{S}, \Delta S = k) = -\frac{4k\,(\bar{S} + \tfrac{1}{2})}{L^2(1 - 4\bar{s}^2)} + O(L^{-3}) = \begin{cases} O(L^{-2}), & S = O(1), \\ O(L^{-3/2}), & S = O(\sqrt{L}), \\ O(L^{-1}), & S = O(L). \end{cases} \tag{10}$$
Exact numerical evaluation of Eq. (8) up to $L = 10^4$ (`su2_eth_analytic.py`) confirms $\Gamma_S^{\mathrm{int}} = -\alpha_{k,\Delta S}\,\bar{S}/L^2$ for *all* channels: $\alpha_{1,1} = 4$, $\alpha_{2,0} = 8/3$, $\alpha_{2,1} = 4$, $\alpha_{2,2} = 8$, $\alpha_{4,2} \approx 9.2$, $\alpha_{4,4} = 16$.

**Translation-invariant sums & nonlocal Casimir conservation sum rule:** For $B_{\mathrm{tot}} = \frac{1}{\sqrt{6L}}\sum_i B_{i,i+1}$, expanding $\sum_{i,j} B_{i,i+1} B_{j,j+1}$ produces local ($\mathrm{loc}$), overlapping ($2\,\mathrm{ovl}$), and disjoint ($(L-3)\,\mathrm{disj}$) contributions. Because $\sum_{i<j} B_{ij} = 3(S^z)^2 - \vec{S}^2$ is globally diagonal in $(S, M)$, its connected matrix elements vanish identically, enforcing the exact identity $\mathrm{loc} + 2(L-2)\,\mathrm{ovl} + \binom{L-2}{2}\mathrm{disj} = 0$. For $\Delta S = \pm 2$, exact $9j$/$6j$ evaluation (checked to $10^{-14}$ against $L=6,8,10$ ED) gives $\mathrm{ovl} = -\frac{1}{L-2}\mathrm{loc}$ and $\mathrm{disj} = \frac{2}{(L-2)(L-3)}\mathrm{loc}$ for *every* $S$ and $L$, so overlapping and disjoint cross-terms cancel identically in $B_{\mathrm{tot}}$: $\bar{G}_{\mathrm{sym}}^{(B_{\mathrm{tot}})} = \frac{1}{6}\bar{G}_{\mathrm{sym}}^{(B_{\mathrm{loc}})}$, preserving Eq. (10) verbatim. For $\Delta S = 0$, the disjoint cross-term scales as $(L-3)\mathrm{disj} \sim O(S^2/L^2)$, which again gives $\Gamma_S^{\mathrm{int}} = O(S/L^2)$.

---

### 3. Theorem 3: First Frequency Moment and Fine-Grained KMS Decomposition

**Exact first frequency moment ($\beta = 0$):** In the extended Heisenberg chain $H(\lambda)$, the $\beta = 0$ average transition frequency $\langle \Omega \rangle_{S \to S+2} := M_1 / M_0 = \mathrm{Tr}[\Pi_S B^\dagger \Pi_{S+2}(HB - BH)] / \mathrm{Tr}[\Pi_S B^\dagger \Pi_{S+2} B]$ takes the exact closed forms (verified to $7.1 \times 10^{-15}$ against full $M=0$ ED at $L=6,8,10$ and to $4$–$5$ digits in $k \neq 0,\pi$ at $L=20$):
$$\langle \Omega \rangle_{S \to S+2}(B_{\mathrm{tot}}) = -\frac{(1+\lambda)(2\bar{S}+1)}{L-3} = \frac{L-1}{2(L-3)}\,\Delta E_0, \qquad \langle \Omega \rangle_{S \to S+2}(B_{\mathrm{loc}}) = -\frac{(1+2\lambda)(2\bar{S}+1)}{L-2}, \tag{11}$$
where $\Delta E_0 = E_0(S+2) - E_0(S) = -(1+\lambda)\frac{4\bar{S}+2}{L-1}$ is the sector mean-energy shift. Thus $\frac{\partial \langle \Omega \rangle}{\partial \bar{S}} = -\frac{2(1+\lambda)}{L-3} = O(L^{-1})$ in **all three spin regimes**, explaining the $\Omega$-asymmetry seen in Patil & Rigol Fig. 9(a) and producing an $O(L^{-1})$ directional log-derivative $\Gamma_S^{\mathrm{asym}}(\Omega) = \frac{1}{2}[\Gamma_S(+\Omega) - \Gamma_S(-\Omega)] \approx a_{\mathrm{eff}}(\Omega)\,\partial_{\bar{S}}\langle\Omega\rangle = O(L^{-1})$.

**Exact decomposition of Noh et al.'s fine-grained KMS parameter:** Define the fine-grained dynamical correlator on eigenstate $|\alpha, 0\rangle$ ($S_\alpha = S, E_\alpha \approx E(\beta, S)$):
$$\hat{\bar{C}}^{\mathrm{dyn}}_{OO}(\Omega, 0, \Delta S; \alpha, 0) = 2\pi \sum_{\beta \in S+\Delta S,\, \beta\neq\alpha} |\langle \beta, 0 | O | \alpha, 0 \rangle|^2 \delta(\Omega - [E_\beta - E_\alpha]),$$
and the KMS log-ratio $L_{k,0}(\Omega, \Delta S; S) = \ln\frac{\hat{\bar{C}}^{\mathrm{dyn}}(\Omega, \Delta S)}{\hat{\bar{C}}^{\mathrm{dyn}}(-\Omega, -\Delta S)}$ and effective parameter $(\beta\gamma)_{\mathrm{eff}}(\Omega; S) := \frac{1}{2\Delta S}\big[L_{k,0}(\Omega, -\Delta S; S) - L_{k,0}(\Omega, +\Delta S; S)\big]$ (Noh et al. Eq. (26) for $\Delta S = 2$). Using the geometric-mean ETH ansatz $|\langle \beta, 0 | O | \alpha, 0 \rangle|^2 = C(\Delta S | S, 0, k, k, 0)\, [D_{\mathrm{tot}}(E_\alpha, S)\,D_{\mathrm{tot}}(E_\beta, S+\Delta S)]^{-1/2}\, G_{\mathrm{sym}}(\bar{E}, \bar{S}; \Omega, \Delta S)$, where $C(\Delta S | S) := \langle S, 0 | S+\Delta S, 0; k, 0 \rangle \langle S+\Delta S, 0 | S, 0; k, 0 \rangle$, we obtain the **exact algebraic identity**:
$$(\beta\gamma)_{\mathrm{eff}}(\Omega; S) = \underbrace{\frac{1}{4\Delta S}\ln\frac{D_{\mathrm{tot}}(E+\Omega, S-\Delta S)\,D_{\mathrm{tot}}(E-\Omega, S-\Delta S)}{D_{\mathrm{tot}}(E+\Omega, S+\Delta S)\,D_{\mathrm{tot}}(E-\Omega, S+\Delta S)}}_{\text{exact multiplet-entropy term } -\Sigma_S^{\mathrm{geom}}(\Omega)} \;+\; \underbrace{\left(-\frac{1}{\Delta S}\ln\frac{C(+\Delta S | S)}{C(-\Delta S | S)}\right)}_{\text{exact kinematic CG term } \delta_{\mathrm{CG}}(S)} \;+\; \underbrace{\left(-\Gamma_S^{\mathrm{KMS}}(\Omega)\right)}_{\text{genuine dynamical ETH residual}}, \tag{12}$$
where $-\Gamma_S^{\mathrm{KMS}}(\Omega) = \frac{1}{2\Delta S}\ln\frac{G_{\mathrm{sym}}(\bar{E}_+, S-\Delta S/2; +\Omega, -\Delta S)\,G_{\mathrm{sym}}(\bar{E}_-, S-\Delta S/2; -\Omega, -\Delta S)}{G_{\mathrm{sym}}(\bar{E}_+, S+\Delta S/2; +\Omega, +\Delta S)\,G_{\mathrm{sym}}(\bar{E}_-, S+\Delta S/2; -\Omega, +\Delta S)}$.

Three consequences follow from Eq. (12); the third needs an additional assumption:
1. **Multiplet-entropy origin of $O(L^{-1/2})$:** At $\beta = 0$, $-\Sigma_S = -\partial_S \ln D_S(L) = \frac{4S}{L} - \frac{2}{2S+1} + O(L^{-1}, S^{-2})$, which is $O(L^{-1/2})$ at $S = y\sqrt{L}$ (vanishing at $y = \frac{1}{2}$). Similarly, switching between $S_{\mathrm{th}} = \ln D_{\mathrm{tot}}$ and $\tilde{S}_{\mathrm{th}} = S_{\mathrm{th}} + \ln(2S+1)$ shifts $-\Sigma_S$ by the Weyl degeneracy derivative $+\frac{2}{2S+1} = O(L^{-1/2})$. Both are purely kinematic/entropic.
2. **Exact $O(S^{-3})$ scaling of the kinematic CG term:** Setting $x = S + \tfrac{1}{2}$, $\ln[C(+\Delta S|S)/C(-\Delta S|S)]$ is an *odd* function of $x$ whose $x^{-1}$ term cancels identically. For $k=2, \Delta S=2$,
   $$\delta_{\mathrm{CG}}^{(2,2)}(S) = -\frac{1}{2}\ln\frac{(x+\tfrac{1}{2})(x+\tfrac{3}{2})(x-1)\sqrt{x-2}}{(x-\tfrac{1}{2})(x-\tfrac{3}{2})(x+1)\sqrt{x+2}} = +\frac{1}{2x^3} + O(x^{-5}),$$
   and for $k=4, \Delta S=2$, $\delta_{\mathrm{CG}}^{(4,2)}(S) = +\frac{4}{x^3} + O(x^{-5})$ (exact values: $+0.25327$ at $S=3$, $+0.07064$ at $S=4$, $+0.03220$ at $S=5$). This sharpens Noh et al. Eq. (B103)'s $O(S^{-2})$ bound to $O(S^{-3})$ ($O(L^{-3/2})$ at $S \sim \sqrt{L}$), while explaining why $T^{(4)}_0$ has a large positive offset at $S=3$.
3. **Cancellation of the $O(L^{-1})$ spectral shift in $-\Gamma_S^{\mathrm{KMS}}(\Omega)$:** By Hermiticity $G_{\mathrm{sym}}(\bar{E}, \bar{S}; +\Omega, -\Delta S) = G_{\mathrm{sym}}(\bar{E}, \bar{S}; -\Omega, +\Delta S)$, the $\Omega$-odd spectral shift $\Gamma_S^{\mathrm{asym}}(\Omega) = O(L^{-1})$ cancels identically between $+\Omega$ and $-\Omega$ in Eq. (12), leaving the derivative of the $\Omega$-symmetrized function. If the spectral function is analytic in $(S+\frac12)/L$ (an assumption at finite temperature, see Part III), it is even in this variable and $-\Gamma_S^{\mathrm{KMS}}(\Omega) = -\frac{1}{2}[\Gamma_S(+\Omega) + \Gamma_S(-\Omega)] = c_O(\beta, \Omega)\frac{S+1/2}{L^2} + \dots$, scaling as **$O(L^{-2})$ at $S=O(1)$**, **$O(L^{-3/2})$ at $S=O(\sqrt{L})$**, and **$O(L^{-1})$ at $S=O(L)$**.

---

## Part II: Exact Diagonalization Finite-Size Scaling ($L = 10\text{–}20$, $\lambda = 3$, PBC)

### Numerical Methodology

We perform full exact diagonalization of $H = -\sum_i \vec{S}_i \cdot \vec{S}_{i+1} - 3\sum_i \vec{S}_i \cdot \vec{S}_{i+2}$ (PBC) for even chain lengths $L = 10, 12, 14, 16, 18, 20$ in the $M = 0$ sector across all non-parity-symmetric quasimomenta $k = \frac{2\pi n_k}{L}$ ($n_k = 1, \dots, L/2 - 1$, identical to $-k$ by spatial reflection $P$) and both spin-inversion sectors $Z_2 = \pm 1$ (which cleanly separate even and odd $S$). Exploiting the antiunitary operator $\mathcal{C} = PK$ ($\mathcal{C}^2 = +1$, preserving $k$ and $Z_2$), every $(k, Z_2)$ Hamiltonian block (up to dimension $4652$ at $L=20$) is rendered strictly real symmetric (`su2_eth_ed.py`), verified against brute-force $M=0$ ED at $L=8$ to $\max|E_{\mathrm{sym}} - E_{\mathrm{full}}| = 1.8 \times 10^{-14}$. Total spin $S$ is resolved via sparse $\vec{S}^2$ with automatic degenerate-subspace rediagonalization, achieving $\max|\langle \vec{S}^2 \rangle - S(S+1)| \le 1.1 \times 10^{-12}$ across all $L \le 20$.

We study four spherical tensor observables spanning all ranks $k \in \{0, 1, 2, 4\}$ (all $q=0$, $k$-conserving, $P$-even):
- $A = -\frac{1}{\sqrt{3}L}\sum_i \vec{S}_i\cdot\vec{S}_{i+1}$ ($k=0$, $\Delta S = 0$; Patil & Rigol Eq. (6)),
- $V_1 = \frac{1}{L}\sum_i [(\vec{S}_i\cdot\vec{S}_{i+1})S_{i+2}^z + S_i^z(\vec{S}_{i+1}\cdot\vec{S}_{i+2})]$ ($k=1$, $Z_2$-odd, $\Delta S = \pm 1$),
- $B = \frac{1}{\sqrt{6}L}\sum_i (3 S_i^z S_{i+1}^z - \vec{S}_i\cdot\vec{S}_{i+1})$ ($k=2$, $\Delta S = 0, \pm 2$; Patil & Rigol Eq. (7) and Noh et al. $T^{(2)}_0$ up to $\sqrt{2}$),
- $T_4 = \frac{1}{\sqrt{70}L}\sum_i t^{(4)}_{0,(i,i+1,i+2,i+3)}$ ($k=4$, $\Delta S = 0, \pm 2, \pm 4$; Noh et al. Eq. (23)),

verified to obey $\|\mathrm{ad}_{\vec{S}}^2(O) - k(k+1)O\| = 0$ and selection rules to $<10^{-12}$. Error bars denote standard errors across the $L/2 - 1$ independent $k$-sectors; power-law fits $|y(L)| = c L^{-\alpha}$ use weighted log-log regression with $\max(1, \chi^2_{\mathrm{red}})$-inflated parameter uncertainties.

### 1. Diagonal ETH

We evaluate (i) the $k=0$ Murthy et al. (Suppl. Note 7) discrepancy $|\Delta A_{\mathrm{Murthy}}| = |\langle A \rangle_{\mathrm{NATS}, M=0}(\beta) - \langle A \rangle_{S=0}(\beta)|$ (weighting multiplets by $2S+1$) and (ii) the $k=2$ quadrupole reduced matrix element $T^{(2)}_{\mathrm{PR}}(\beta, S)$ (interpolated linearly in $S(S+1)$ to exact $S = \sqrt{L}$, plus fixed $S=2$ and $S=L/4$) at both $\beta_{\mathrm{PR}} = 0.0$ and $\beta_{\mathrm{PR}} = 0.1$ ($\beta_{\mathrm{Noh}} = 0.2$):

| $L$ | $|\Delta A|$ ($\beta=0$) | $L|\Delta A|$ | $T^{(2)}(\sqrt{L})$ ($\beta=0$) | $L T^{(2)}$ | $|\Delta A|$ ($\beta=0.1$) | $L|\Delta A|$ | $T^{(2)}(\sqrt{L})$ ($\beta=0.1$) | $L T^{(2)}$ | $T^{(2)}(S=2, \beta=0.1)$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 10 | $4.330\times 10^{-2}$ | $0.4330$ | $1.137\times 10^{-1}$ | $1.1375$ | $5.099\times 10^{-2}$ | $0.5099$ | $1.113\times 10^{-1}$ | $1.1134$ | $4.707\times 10^{-2}$ |
| 12 | $3.886\times 10^{-2}$ | $0.4663$ | $9.333\times 10^{-2}$ | $1.1200$ | $4.485\times 10^{-2}$ | $0.5381$ | $9.123\times 10^{-2}$ | $1.0948$ | $3.323\times 10^{-2}$ |
| 14 | $3.279\times 10^{-2}$ | $0.4590$ | $7.779\times 10^{-2}$ | $1.0890$ | $3.751\times 10^{-2}$ | $0.5252$ | $7.619\times 10^{-2}$ | $1.0667$ | $2.424\times 10^{-2}$ |
| 16 | $2.881\times 10^{-2}$ | $0.4609$ | $6.686\times 10^{-2}$ | $1.0697$ | $3.273\times 10^{-2}$ | $0.5236$ | $6.546\times 10^{-2}$ | $1.0474$ | $1.855\times 10^{-2}$ |
| 18 | $2.543\times 10^{-2}$ | $0.4578$ | $5.833\times 10^{-2}$ | $1.0499$ | $2.865\times 10^{-2}$ | $0.5157$ | $5.705\times 10^{-2}$ | $1.0269$ | $1.451\times 10^{-2}$ |
| 20 | $2.279\times 10^{-2}$ | $0.4558$ | $5.177\times 10^{-2}$ | $1.0354$ | $2.556\times 10^{-2}$ | $0.5112$ | $5.059\times 10^{-2}$ | $1.0119$ | $1.172\times 10^{-2}$ |

**FSS fits ($L = 12\text{–}20$):**
- $\beta_{\mathrm{PR}} = 0.0$: $|\Delta A_{\mathrm{Murthy}}| \propto L^{-1.038 \pm 0.011}$ (theory $1.000$), $T^{(2)}(\sqrt{L}) \propto L^{-1.153 \pm 0.005}$ (theory $1.000$ asymptotically; finite-$S$ prefactor $\mathcal{P}_2(\sqrt{L})/L \sim 1 + O(L^{-1/2})$ adds $+0.15$ to the pre-asymptotic exponent), $T^{(2)}(S=2) \propto L^{-2.061 \pm 0.006}$ (theory $2.000$).
- $\beta_{\mathrm{PR}} = 0.1$: $|\Delta A_{\mathrm{Murthy}}| \propto L^{-1.095 \pm 0.011}$, $T^{(2)}(\sqrt{L}) \propto L^{-1.154 \pm 0.003}$, $T^{(2)}(S=2) \propto L^{-2.041 \pm 0.006}$. Also $T^{(4)}(\sqrt{L})$ drops from $2.30 \times 10^{-2}$ ($L=10$) to $5.50 \times 10^{-3}$ ($L=20$), matching $O(L^{-2})$.
- The fitted exponents for $k=0$ and $k=2$ are close to 1 and not to $1/2$. The $k=2$ entry is the one relevant to the linear-term assumption of Murthy et al.; the $k=0$ entry is not a test of their example. The $\beta = 0.1 / \beta = 0.0$ ratio $T^{(2)}(\beta=0.1)/T^{(2)}(\beta=0.0) = 0.9772$ at $L=20$ matches our analytic high-$T$ ratio $0.7917/0.8165 = 0.9696$ to within $0.8\%$.

**Diagonal ETH fluctuations and GOE variance ratio ($L=20$):** Computing local linear-detrended fluctuations $\sigma_{\mathrm{diag}}$ in the central 40% of each $(k, S)$ spectrum and comparing with the low-frequency ($|\omega| \le 0.5$) off-diagonal variance $\sigma_{\mathrm{off}}^2(\omega\to 0)$ gives:
- $A_{\mathrm{PR}}$ ($L=20$): $\sigma_{\mathrm{diag}}\sqrt{L D_{\mathrm{DOS}}} = 0.1246$ ($S=0$), $0.1143$ ($S=4 \sim \sqrt{L}$), $0.1179$ ($S=5 = L/4$); GOE ratio $\sigma_{\mathrm{diag}}^2/\sigma_{\mathrm{off}}^2 = 2.19 \pm 0.06$ ($S=0$), $2.17 \pm 0.08$ ($S=4$), $2.41 \pm 0.09$ ($S=5$).
- $B_{\mathrm{PR}}$ ($L=20$): $\sigma_{\mathrm{diag}}\sqrt{L D_{\mathrm{DOS}}} = 0.1059$ ($S=1$), $0.0753$ ($S=4$), $0.0751$ ($S=5$); GOE ratio $\sigma_{\mathrm{diag}}^2/\sigma_{\mathrm{off}}^2 = 2.17 \pm 0.03$ ($S=1$), $2.12 \pm 0.05$ ($S=4$), $2.44 \pm 0.06$ ($S=5$).
(The slight excess above $2.0$ reflects the finite $\Delta\omega = 0.5$ bin averaging slightly down the low-$\omega$ diffusive/spectral peak.)

### 2. Off-Diagonal First Moments and Distribution ($L\le20$)

For every operator and spin transition $(S, S')$, we compute bin-wise $\Gamma_O(\omega) = \overline{|O_{\alpha\beta}|^2} / \overline{|O_{\alpha\beta}|}^2$ (Gaussian value $\pi/2 \approx 1.57080$) and excess kurtosis $\kappa_4(\omega) = \overline{|O_{\alpha\beta}|^4} / (\overline{|O_{\alpha\beta}|^2})^2 - 3$ (Gaussian value $0$) across bulk pairs ($|\bar{E} - \bar{E}_0|/L \le 0.05$, $\omega_{\mathrm{PR}} \in [1, 8]$, $\Delta\omega = 0.25$):

| Operator & $\Delta S$ | Regime ($L=20$) | $(S, S')$ | $N_{\mathrm{pairs}}$ | $\Gamma_O - \pi/2$ | $\kappa_4$ | $\langle \Omega \rangle / \Delta E_0$ (ED vs Exact) |
|---|---|---|---:|---:|---:|---|
| $A$ ($\Delta S = 0$) | $S = O(1)$ | $(0,0)$ | 303,096 | $+0.0010 \pm 0.0014$ | $+0.019 \pm 0.010$ | — |
| $A$ ($\Delta S = 0$) | $S \sim \sqrt{L}$ | $(4,4)$ | 723,760 | $+0.0024 \pm 0.0013$ | $+0.016 \pm 0.006$ | — |
| $A$ ($\Delta S = 0$) | $S = L/4$ | $(5,5)$ | 172,860 | $+0.0029 \pm 0.0026$ | $+0.027 \pm 0.013$ | — |
| $B$ ($\Delta S = 0$) | $S = O(1)$ | $(1,1)$ | 1,938,879 | $+0.0022 \pm 0.0004$ | $+0.017 \pm 0.002$ | — |
| $B$ ($\Delta S = 0$) | $S \sim \sqrt{L}$ | $(4,4)$ | 723,760 | $+0.0042 \pm 0.0007$ | $+0.024 \pm 0.005$ | — |
| $B$ ($\Delta S = 0$) | $S = L/4$ | $(5,5)$ | 172,860 | $+0.0100 \pm 0.0017$ | $+0.060 \pm 0.016$ | — |
| $B$ ($\Delta S = +2$) | $S = O(1)$ | $(0,2)$ | 839,426 | $+0.0015 \pm 0.0006$ | $+0.011 \pm 0.002$ | $+0.55959$ vs $19/34 = 0.55882$ |
| $B$ ($\Delta S = +2$) | $S \sim \sqrt{L}$ | $(4,6)$ | 79,887 | $+0.0189 \pm 0.0029$ | $+0.167 \pm 0.017$ | $+0.55885$ vs $0.55882$ |
| $B$ ($\Delta S = +2$) | $S = L/4$ | $(5,7)$ | 7,597 | $+0.030 \pm 0.018$ | $+0.085 \pm 0.063$ | $+0.55900$ vs $0.55882$ |
| $T_4$ ($\Delta S = +2$) | $S = O(1)$ | $(2,4)$ | 1,112,304 | $+0.0024 \pm 0.0009$ | $+0.016 \pm 0.005$ | $+0.54162$ |
| $V_1$ ($\Delta S = +1$) | $S = O(1)$ | $(0,1)$ | 749,950 | $+0.0010 \pm 0.0009$ | $+0.013 \pm 0.006$ | $+0.47783$ |
| $V_1$ ($\Delta S = +1$) | $S \sim \sqrt{L}$ | $(4,5)$ | 298,149 | $-0.0003 \pm 0.0010$ | $+0.005 \pm 0.007$ | $+0.49214$ |
| $V_1$ ($\Delta S = +1$) | $S = L/4$ | $(5,6)$ | 50,769 | $+0.0050 \pm 0.0036$ | $+0.035 \pm 0.027$ | $+0.49814$ |

Two observations:
1. The exact first-moment prediction $\langle\Omega\rangle / \Delta E_0 = \frac{L-1}{2(L-3)} = \frac{19}{34} = 0.55882$ agrees with the $L=20$ data in the three spin regimes to about 3 significant digits ($0.55959, 0.55885, 0.55900$).
2. In every well-populated bulk sector ($D_k \gtrsim 500$), $\Gamma_O - \pi/2$ is of order $10^{-3}$ (e.g. $-0.0003 \pm 0.0010$ for $V_1$ at $(4,5)$ with $298\text{k}$ pairs). The tiny positive $\kappa_4 \sim 0.01\text{–}0.16$ in wider bins or smaller shifted sectors like $B(4,6)$ (mean $D_k(6) = 185$, ranging $183\text{–}188$ across $k$, where $E_0(6) - E_0(4) = -4.63$ causes the DOS to vary across $|\bar{E} - \bar{E}_0| \le 1.0$) is attributed to a Gaussian variance-mixture effect $\kappa_4 = 3\,\mathrm{Var}(v)/\mathbb{E}[v]^2$. Using narrower bins $\Delta\omega = 0.1$ at $L=18$ (`su2_eth_ed.py`, Section 5), we obtain $\Gamma_B - \pi/2 = +0.0002 \pm 0.0019$, $\kappa_4 = +0.0027 \pm 0.0090$ for $B(1,1)$, $\kappa_4 = -0.0045 \pm 0.0153$ for $B(4,4)$, and $\kappa_4 = -0.0058 \pm 0.0522$ for $B(3,5)$, consistent with zero. This is a numerical finding for $L\le20$; for $S=O(L)$ the evidence is thin.

### 3. Fine-Grained KMS Relation: $\Delta S = 0$ and Full Decomposition of $\Delta(\beta\gamma)$ at $\Delta S \neq 0$

**$\Delta S = 0$ ($\Delta \beta_{\mathrm{eff}} = \beta_{\mathrm{eff}} - \beta$):** At $L=20$ over Noh et al.'s window $\Omega_{\mathrm{PR}} \in [4, 10]$ ($\Omega_{\mathrm{Noh}} \in [2, 5]$):
- $A$, $\beta_{\mathrm{PR}} = 0.0$: $L|\Delta\beta| = 0.802$ ($S=0$), $0.780$ ($S=4$), $0.714$ ($S=5$)—uniform $O(L^{-1})$ across all three spin regimes.
- $B$, $\beta_{\mathrm{PR}} = 0.1$: $L|\Delta\beta| = 0.475$ ($S=1$), $0.365$ ($S=4$), $0.321$ ($S=5$)—uniform $O(L^{-1})$ (and smaller than $A$, matching Noh et al. Fig. 2(b,d)).

**$\Delta S \neq 0$ (Complete Term-by-Term Decomposition of Eq. (12)):** Using the unbiased log-of-mean correlator estimator (and simultaneously tracking Noh et al.'s mean-of-log estimator `bg_mLog` to expose its small-sector Jensen bias), we decompose $(\beta\gamma)_{\mathrm{eff}}$ at $L = 16, 18, 20$ strictly on bulk frequencies where all four final-state bins have $\ge 10$ eigenstates:

#### Table A: Decomposition for the operator of Noh et al.'s Fig. 4(b) ($T_4$, $k=4, \Delta S = \pm 2, \beta_{\mathrm{PR}} = 0.1 \equiv \beta_{\mathrm{Noh}} = 0.2$)

| $L$ | $S$ | Window | $(\beta\gamma)_{\mathrm{eff}}$ | `bg_mLog` | $-\Sigma_S^{\mathrm{FD1}}$ | $-\Sigma_S^{\mathrm{geom}}$ | $\delta_{\mathrm{CG}}$ | $\Delta(\beta\gamma)_{\mathrm{Noh}}$ | **$-\Gamma_S^{\mathrm{KMS}}$** | $(L^2/S)(-\Gamma_S^{\mathrm{KMS}})$ |
|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 18 | 3 | $\Omega\in[1,3]$ | $+0.6620 \pm 0.0095$ | $+0.7098$ | $+0.2873$ | $+0.3075$ | $+0.2533$ | $+0.3747$ | **$+0.1012 \pm 0.0095$** | $+10.93$ |
| 18 | 4 | $\Omega\in[1,3]$ | $+0.8115 \pm 0.0192$ | $+1.1046$ | $+0.5615$ | $+0.6368$ | $+0.0706$ | $+0.2500$ | **$+0.1040 \pm 0.0192$** | $+8.43$ |
| 20 | 3 | $\Omega\in[1,3]$ | $+0.5530 \pm 0.0069$ | $+0.5629$ | $+0.2291$ | $+0.2322$ | $+0.2533$ | $+0.3239$ | **$+0.0675 \pm 0.0069$** | $+9.00$ |
| 20 | 4 | $\Omega\in[1,3]$ | $+0.6613 \pm 0.0062$ | $+0.7067$ | $+0.4718$ | $+0.5134$ | $+0.0706$ | **$+0.1894$** *(min)* | **$+0.0773 \pm 0.0062$** | $+7.73$ |
| 20 | 5 | $\Omega\in[1,3]$ | $+0.9307 \pm 0.0115$ | $+1.1622$ | $+0.7149$ | $+0.7984$ | $+0.0322$ | $+0.2158$ *(rises)* | **$+0.1001 \pm 0.0115$** | $+8.01$ |
| 20 | 3 | Noh $[4,10]$ | $+0.5979 \pm 0.0083$ | $+0.6147$ | $+0.2291$ | $+0.2660$ | $+0.2533$ | $+0.3688$ | **$+0.0786 \pm 0.0083$** | $+10.48$ |
| 20 | 4 | Noh $[4,10]$ | $+0.7538 \pm 0.0060$ | $+0.8621$ | $+0.4718$ | $+0.5554$ | $+0.0706$ | **$+0.2819$** *(min)* | **$+0.1278 \pm 0.0053$** | $+12.78$ |

At $L=20$, Noh et al.'s $\Delta(\beta\gamma)_{\mathrm{Noh}} = (\beta\gamma)_{\mathrm{eff}} - (-\Sigma_S^{\mathrm{FD1}})$ shows the nonmonotonic U-shape of arXiv:2507.07249 Fig. 4(b) (minimum at $S=4$: $0.369 \to 0.282 \to 0.419$ in Noh's window; $0.324 \to 0.189 \to 0.216$ in $[1,3]$). Subtracting the exact kinematic CG shift $\delta_{\mathrm{CG}}$ ($+0.2533$ at $S=3$, $69\%$–$78\%$ of $\Delta(\beta\gamma)_{\mathrm{Noh}}$) and the exact geometric-mean DOS shift removes the nonmonotonicity at these sizes: the residual $-\Gamma_S^{\mathrm{KMS}}$ increases with $S$, with $(L^2/S)(-\Gamma_S^{\mathrm{KMS}}) \approx 8\text{–}13$. Note also the substantial positive Jensen bias in `bg_mLog` at small $D_S$ (e.g., $+0.23$ at $L=20, S=5$).

#### Table B: Collapse of $(L^2/S)(-\Gamma_S^{\mathrm{KMS}})$ and Three-Regime FSS Exponents ($B$ and $V_1$)

| Op, $\beta_{\mathrm{PR}}$, Window | $L$ | $S$ | $S/\sqrt{L}$ | $-\Gamma_S^{\mathrm{KMS}}$ | $(L^2/S)(-\Gamma_S^{\mathrm{KMS}})$ | FSS Fit ($L \ge 16$ or $14$) |
|---|---:|---:|---:|---:|---:|---|
| $B$ ($\Delta S=\pm 2$), $\beta=0.0$, $[1,3]$ | 16 | 2 | 0.50 | $+0.2481 \pm 0.0254$ | $+31.76$ | **Regime I** ($S=2$): $\alpha = 2.58 \pm 0.36$ [th: $2.0$] |
| | 18 | 2, 3 | 0.47, 0.71 | $+0.1836 \pm 0.0070$, $+0.3007 \pm 0.0091$ | $+29.74, +32.48$ | **Regime II** ($y=0.50$): $\alpha = 1.99 \pm 0.30$ [th: $1.5$, Noh: $0.5$] |
| | 20 | 2, 3, 4 | 0.45, 0.67, 0.89 | $+0.1397 \pm 0.0042$, $+0.2259 \pm 0.0061$, $+0.3467 \pm 0.0099$ | $+27.95, +30.12, +34.67$ | **Regime III** ($s=0.167$): $\alpha = 1.32 \pm 0.31$ [th: $1.0$] |
| $B$ ($\Delta S=\pm 2$), $\beta=0.0$, $[4,10]$ | 18 | 2, 3 | 0.47, 0.71 | $+0.2087 \pm 0.0107$, $+0.3453 \pm 0.0369$ | $+33.80, +37.29$ | **Regime I** ($S=2$): $\alpha = 2.09 \pm 0.52$ [th: $2.0$] |
| | 20 | 2, 3, 4 | 0.45, 0.67, 0.89 | $+0.1705 \pm 0.0047$, $+0.2663 \pm 0.0026$, $+0.3855 \pm 0.0323$ | $+34.10, +35.51, +38.55$ | |
| $B$ ($\Delta S=\pm 2$), $\beta=0.1$, $[4,10]$ | 18 | 2, 3 | 0.47, 0.71 | $+0.1452 \pm 0.0111$, $+0.2489 \pm 0.0107$ | $+23.52, +26.88$ | **Regime I** ($S=2$): $\alpha = 1.85 \pm 0.71$ [th: $2.0$] |
| | 20 | 2, 3, 4 | 0.45, 0.67, 0.89 | $+0.1160 \pm 0.0047$, $+0.1984 \pm 0.0092$, $+0.2675 \pm 0.0087$ | $+23.19, +26.46, +26.75$ | |
| $V_1$ ($\Delta S=\pm 1$), $\beta=0.0$, $[4,10]$ | 18 | 1, 2, 3, 4 | 0.24–0.94 | $+0.0614, +0.1596, +0.2886, +0.3760$ | $+19.9, +25.9, +31.2, +30.5$ | **Regime I** ($S=2$): $\alpha = 2.08 \pm 0.48$ [th: $2.0$] |
| | 20 | 1, 2, 3, 4 | 0.22–0.89 | $+0.0720, +0.1317, +0.2168, +0.3291$ | $+28.8, +26.3, +28.9, +32.9$ | **Regime II** ($y=0.50$): $\alpha = 1.48 \pm 0.39$ [th: $1.5$, Noh: $0.5$] |
| $V_1$ ($\Delta S=\pm 1$), $\beta=0.1$, $[4,10]$ | 18 | 1, 2, 3, 4 | 0.24–0.94 | $+0.0469, +0.0939, +0.1780, +0.1974$ | $+15.2, +15.2, +19.2, +16.0$ | $(L^2/S)(-\Gamma_S)$ between 14 and 21 for $S=1..4$ |
| | 20 | 1, 2, 3, 4 | 0.22–0.89 | $+0.0347, +0.0798, +0.1310, +0.2129$ | $+13.9, +16.0, +17.5, +21.3$ | |

Note that the slightly steeper pre-asymptotic exponents for $B$ in $[1,3]$ ($\alpha = 2.58, 1.99, 1.32$ vs asymptotic $2.0, 1.5, 1.0$) may be explained by the exact $(L-3)^{-2}$ finite-size denominators of Eq. (11) and Patil–Rigol App. C: at $L=18$, $-\frac{d\ln(L-3)^{-2}}{d\ln L} = \frac{2L}{L-3} = 2.40$, giving pre-asymptotic effective exponents $(2.40, 1.90, 1.40)$ across Regimes I, II, III—compatible with $(2.58\pm0.36, 1.99\pm0.30, 1.32\pm0.31)$. The fitted exponents at $S\sim\sqrt L$ favor the $O(L^{-3/2})$ form over the $s/\sqrt N$ ansatz ($\alpha=0.5$) for $\Gamma_S$, but they rest on three sizes ($L=16,18,20$) with $S$ up to 4–5 and carry errors of about $0.3$.

Some fits stored in `ed_fss_summary.json` are uninformative or discrepant and do not support a scaling statement: $T_4$, $\beta=0.1$, $[1,3]$: $\alpha=5.50\pm1.62$; $B$, $\beta=0.1$, $[1,3]$: $2.81\pm0.46$; $V_1$, $\beta=0.1$, $[1,3]$: $-3.5\pm10.9$; $V_1$, $\beta=0$, $[4,10]$ at fixed $S=1$: $-1.15\pm1.39$.

**Second estimate (Direct $\Gamma_S(\pm \Omega)$ from Off-Diagonal Spectral Functions):** Extracting $G_{\mathrm{sym}}(\bar{E}_0(\bar{S}), \bar{S}; \pm\Omega, +\Delta S)$ directly from off-diagonal histograms at fixed $\beta = 0$ for $B$ ($\Delta S = +2$) at $\bar{S} = 2$ ($S=1$) gives the following two combinations:
- **Odd-in-$\Omega$ spectral-shift asymmetry** $\frac{1}{2}[\Gamma_S(+6) - \Gamma_S(-6)]$: $-0.1943$ ($L=16$), $-0.1765$ ($L=18$), $-0.1546$ ($L=20$), giving $L \cdot \mathrm{asym} = -3.11, -3.18, -3.09$, consistent with **$O(L^{-1})$** scaling and nearly constant across $\bar{S} = 2, 3, 4$ ($-0.155, -0.163, -0.156$ at $L=20$).
- **Even-in-$\Omega$ symmetrized derivative** $\frac{1}{2}[\Gamma_S(+2) + \Gamma_S(-2)]$: $-0.0985$ ($L=16$), $-0.0734$ ($L=18$), $-0.0495$ ($L=20$), decreasing at least as fast as the $O(S/L^2)$ form and close to Theorem 2's $\beta = 0$ integrated $6j$ sum-rule derivative ($-0.0439$ at $L=20, \bar{S}=2$) to within $12\%$. This estimate differentiates at fixed $\beta = 0$ ($\bar{E} = \bar{E}_0(\bar{S})$), whereas $-\Gamma_S^{\mathrm{KMS}}$ in Eq. (12) differentiates at fixed initial energy $E_\alpha = E_0(S)$ (giving $+0.1397$ at $L=20, S=2$); the two differ by the $O(S/L^2)$ thermodynamic chain-rule term $-\partial_{\bar{S}}\bar{E}_0 \cdot \partial_{\bar{E}} \ln G_{\mathrm{sym}}$ (and bandwidth narrowing for $T_4$).

---

## Part III: Scope, Weakest Steps, What Remains Open, and Reproduction

### Scope & Weakest Steps
- **Analytic theorems (Theorems 1–3):** Theorem 1 holds for *any* local $\mathrm{SU}(2)$-invariant lattice Hamiltonian in any finite-temperature paramagnetic phase with analytic free-energy density $f(\beta, i\phi)$ and finite $\xi(\beta)$ (all finite $\beta$ in 1D short-range chains); it does not apply inside a spontaneously symmetry-broken ferromagnetic phase ($\xi = \infty$, possible in $d \ge 3$ for $T < T_c$). Theorem 2 is exact at $\beta = 0$ for any spin-$1/2$ system. Theorem 3's frequency-resolved statement $-\Gamma_S^{\mathrm{KMS}}(\Omega) = O(S/L^2)$ relies on analyticity of the frequency-resolved spectral function $G_{\mathrm{sym}}(\bar{E}, \bar{S}; \Omega, \Delta S)$ in $(S+\tfrac{1}{2})/L$ (proven rigorously at $\beta = 0$ for all finite frequency moments $M_n$ via $\mathrm{ad}_H^n(T^{(k)}_0)$, and supported numerically at $\beta_{\mathrm{PR}} = 0.0, 0.1$ for $L=16$–$20$); at finite temperature it is an assumption.
- **Weakest step:** While exact $6j$ sum rules and generalized Weyl projections are established to $L \to \infty$ (verified numerically to $L = 10^4$), the ED finite-size scaling of the *frequency-resolved* dynamical KMS residual $-\Gamma_S^{\mathrm{KMS}}(\Omega)$ spans $L = 16, 18, 20$ for $k=2, 4$ (and $L = 14, 16, 18, 20$ for $k=1$), where pre-asymptotic $(L-3)^{-2}$ shifts affect fitted effective exponents by $\sim +0.3\text{–}0.5$ and Regime III ($s = S/L$ fixed with $S \pm 2$ both bulk) is constrained by finite sector dimensions at $L \le 20$. Additionally, our ED probes the paramagnetic 1D chain ($\lambda = 3$, PBC, $k \neq 0, \pi$); non-Gaussian higher-order free cumulants ($q \ge 4$ multi-point OTOC correlations of reduced matrix elements) beyond the single-element excess kurtosis $\kappa_4$ were not directly evaluated.
- **What remains open:** a proof of the frequency-resolved KMS statement at finite temperature, and of Gaussianity; (i) Direct finite-size scaling of $q \ge 4$ multi-point free cumulants (connected 4-point matrix-element correlations governing OTOCs) across $S = O(1), O(\sqrt{L}), O(L)$; (ii) extension of Theorem 1 to $d \ge 3$ $\mathrm{SU}(2)$-symmetric models *below* a ferromagnetic ordering transition ($T < T_c$, $\xi = \infty$), where non-analyticity of $Z(\beta, i\phi)$ at $\phi=0$ could realize Murthy et al.'s bound-cluster anomaly; (iii) generalization of Theorems 1–3 to higher-rank non-Abelian Lie groups such as $\mathrm{SU}(N \ge 3)$.

### Files and Exact Reproduction Commands

Files in this folder:
- `su2_eth_analytic.py` — Exact Weyl tensor-character orthogonality, discrete projection $\mathcal{P}_k(S)/A^k$, high-$T$ cumulants, $6j$ sum rules up to $L=10^4$, exact CG ratios, and exact $M_1$ checks (writes `analytic_results.json`).
- `su2_eth_ed.py` — Complete Numba-accelerated real-symmetric $(M=0, k\neq 0,\pi, Z_2=\pm 1, \mathcal{C}=PK)$ ED and FSS analysis suite for $L = 10\text{–}20$ (writes `ed_fss_summary.json`).
- `analytic_results.json` (36 KB) and `ed_fss_summary.json` (118 KB) — machine-readable data.

**Exact reproduction commands (capped to 2 CPU threads):**
```bash
# 1. Analytic verification suite (~15 s):
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 python3 su2_eth_analytic.py

# 2. Full ED + FSS for L = 10, 12, 14, 16, 18, 20 (~12 min total on 2 CPU threads):
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 python3 su2_eth_ed.py --sizes 10 12 14 16 18 20 --ed-dir ./ed_cache

# 2b. Fast verification subset L = 10..18 (~25 s on 2 CPU threads):
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 python3 su2_eth_ed.py --sizes 10 12 14 16 18 --ed-dir ./ed_cache
```
