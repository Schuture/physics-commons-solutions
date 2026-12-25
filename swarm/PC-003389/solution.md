# Relativistic Finite-Volume Quantization Condition and Integral Equations for Coupled $N\pi$ and $N\pi\pi$ Channels (PC-003389)

## 1. Summary, Scope, and Assumptions

We construct a relativistic, model-independent finite-volume quantization condition (`QC2+3`) relating discrete lattice-QCD energies in a cubic periodic box of side $L$ (total four-momentum $P = (E, \bm P)$ with $\bm P \in \frac{2\pi}{L}\mathbb{Z}^3$) to infinite-volume two- and three-particle $K$-matrices for coupled $N\pi$ and $N\pi\pi$ channels with definite total isospin $I = 1/2$ (including the $P_{11}$ Roper sector and the $s$-channel nucleon pole) and $I = 3/2$, valid up to exponentially suppressed corrections $\mathcal{O}(e^{-M_\pi L})$ (with the near-threshold gap caveat discussed in Sec. 8). We also derive the coupled nested integral equations mapping these cutoff-dependent $K$-matrices to unitary infinite-volume physical amplitudes $\mathcal{M}_{22}^I$ ($N\pi\to N\pi$), $\mathcal{M}_{23}^I$ ($N\pi\pi\to N\pi$), $\mathcal{M}_{32}^I$ ($N\pi\to N\pi\pi$), and $\mathcal{M}_{33}^I$ ($N\pi\pi\to N\pi\pi$).

### Scope and Assumptions
1. **Effective field theory and symmetries:** We work to all orders in a generic relativistic, local low-energy effective field theory of isospin-$1/2$ spin-$1/2$ nucleon fields ($\psi, \bar\psi$) and isospin-$1$ pseudoscalar pion fields ($\bm\pi$), invariant under isospin $SU(2)_I$, baryon number $U(1)_B$, $G$-parity, parity $P$, and time reversal $T$ (with $C, P, T$ in the strong sector, so $\pi\to\pi\pi$ is forbidden by $G$-parity while $N\leftrightarrow N\pi$ is allowed). We work in the isospin limit ($M_p = M_n \equiv M_N$, $M_{\pi^\pm} = M_{\pi^0} \equiv M_\pi$).
2. **Mass hierarchy and kinematic window:** We assume
   $$
   M_N > 3 M_\pi, \qquad E^\star \equiv \sqrt{E^2 - \bm P^2} < \min\!\big(M_N + 3M_\pi,\; M_N + M_\eta,\; M_\Lambda + M_K,\; M_\Sigma + M_K,\; 3M_N\big).
   $$
   (The condition $M_\pi < M_N/3$ is used for the $3\to 3$ tree-level analysis of Hansen–Romero-López–Sharpe [HRS, arXiv:2509.24778] App. B.2; $M_N > 2M_\pi$ already places $\pi\to N\bar N$ above $M_N + 3M_\pi$, since $3M_N > M_N + 3M_\pi \iff M_N > \frac{3}{2}M_\pi$.) We assume no stable two-body bound state in $\pi\pi$ or $N\pi$ below $M_N + M_\pi$ other than the nucleon $N$ itself (at $E^\star = M_N$). At heavy pion masses where the $\Delta(1232)$ becomes stable ($M_\Delta < M_N + M_\pi$), the modified cutoff $H_\pi^{\rm mod}$ could mask the $\Delta$ pole near $E^\star \to M_N + 3M_\pi$; this does not occur at physical masses.
3. **Energy regimes:**
   - **Elastic window** $M_N + M_\pi < E^\star < E_{\min} \equiv \sqrt{M_N^2 + 2M_\pi^2} + M_\pi$: the three-particle cutoff satisfies $H_3^{(N\pi\pi)} \equiv 0$, so $\widehat F_3^I \equiv 0$, $\widehat\rho_H \equiv 0$, and `QC2+3` reduces identically to the spin-$1/2$ Lüscher two-body quantization condition (`QC2`) with $\mathcal{K}_{22}^{N\pi,I} = \mathcal{K}_2^{N\pi,I}$.
   - **Overlap window** $E_{\min} < E^\star < M_N + 2M_\pi$: $H_3^{(N\pi\pi)}$ is nonzero (subthreshold $N\pi\pi$ turns on) while $N\pi\pi$ cannot yet go on shell; $\mathcal{K}_{22}^{N\pi,I}$ already differs from the physical elastic $K$-matrix $\mathcal{K}_2^{N\pi,I}$ entering $\widehat F_3^I$, obeying an exact consistency constraint (Sec. 6).
   - **Coupled on-shell window** $M_N + 2M_\pi < E^\star < M_N + 3M_\pi$: both $N\pi$ and $N\pi\pi$ can go on shell.
4. **Notation / sign convention:** We adopt the positive-sign RFT convention of Briceño–Hansen–Sharpe [BHS, arXiv:1701.07465] and Romero-López–Sharpe [RS, arXiv:2609.05006], where $\det(\widehat{\mathbf{1}} + \widehat{\mathcal{F}}^I \widehat{\mathcal{K}}^I) = 0$, $\widehat{\mathcal{M}}_{2,L} = (\widehat{\mathcal{K}}_{2,L}^{-1} + \widehat F)^{-1}$, and in infinite volume $F_2^{(N\pi)} \to \rho_2 = -i q_2^\star / (8\pi E^\star)$. We also document three minor typos/convention discrepancies found directly in the TeX sources of [HRS] and [RS] (Sec. 5.3).
5. **What is *not* claimed:** We do not claim an exhaustive all-loop Landau-equation classification of arbitrary higher-loop $2\to 3$ or $I=1/2$ $3\to 3$ subthreshold diagrams beyond the HRS App. B $M_{12} = M_N + 2M_\pi$ cut and all 10 tree-level $2\to 3$ partitions; nor do we implement a continuum numerical solver with singular $i\epsilon$ OPE pole contour deformation (Sec. 8).

---

## 2. Relation to Prior Work

Our construction builds directly on three relativistic field-theoretic (RFT) papers—[BHS] (`1701.07465`, scalar $\phi\phi + \phi\phi\phi$ with $1\leftrightarrow 2$ vertices), [HRS] (`2509.24778`, spin-$1/2$ $N\pi\pi$ at maximal isospin $I=5/2$, plus nonmaximal blocks ignoring $N\pi\leftrightarrow N\pi\pi$), and [RS] (`2609.05006`, spinless $2+3$ coupled channels $K\bar K + 3\pi$ and $\pi K + \pi\pi K$ with no $1\leftrightarrow 2$ vertices)—and addresses the open problem restated in Sharpe (`2601.04147`) and Wu–Döring–Mai (`2611.17139`), as well as the non-relativistic particle-dimer formulation of Severt–Mai–Meißner (`2212.02171`).

In particular, [HRS] explicitly showed that treating the nucleon as an LSZ pole in $p$-wave $N\pi$ scattering fails to include $N\pi$ states in $I=1/2$ because the $u$-channel nucleon-exchange left-hand cut starts at $M_N^2 + 2M_\pi^2 > M_N^2$, above the nucleon pole. Here we avoid that obstruction completely by treating $N\pi$ as an explicit two-particle channel coupled to $N\pi\pi$, shrinking the overall $s$-channel single-nucleon propagator into smooth effective vertices *before* time-ordered perturbation theory (TOPT), and keeping the subchannel nucleon pole strictly outside the support of the modified cutoff $H_\pi^{\rm mod}$.

---

## 3. Dirac On-Shell Renormalization, Class 2PI+, and the $s$-Channel Nucleon

### 3.1 Single-Nucleon Self-Energy and Arbitrary Self-Energy Chains
In the kinematic window $E^\star < M_N + 3M_\pi$, the pion self-energy receives no two-particle cut ($\pi\to\pi\pi$ is forbidden by $G$-parity); its lowest cuts are $\pi\to 3\pi$ (giving $N+3\pi$ at $M_N + 3M_\pi$) and $\pi\to N\bar N$ (at $3M_N > M_N + 3M_\pi$). Thus **only the nucleon propagator** carries a two-particle self-energy ($N \to N\pi \to N$) that opens a three-particle $N\pi\pi$ cut below $M_N + 3M_\pi$.

Write the bare/free renormalized Dirac propagator as $S_0(p) = \frac{i(\not p + M_N)}{p^2 - M_N^2 + i\epsilon}$ and any Lorentz-covariant, parity-conserving nucleon self-energy insertion (in particular the 2PI-dressed insertion $\Sigma_{\rm 2PI}(p)$ or the 3PI-dressed insertion $\Sigma_{\rm 3PI}(p)$) as
$$
-i\Sigma_i(p) = -i\big[A_i(p^2)\not p + B_i(p^2) M_N \mathbf{1}_4\big], \qquad i \in \{\mathrm{2PI}, \mathrm{3PI}\}.
$$
(For $\Sigma_{\rm 2PI}$ and $\Sigma_{\rm 3PI}$ we define the on-shell renormalization scheme independently for each class; recall that $\Sigma_{\rm 3PI}$ contains all $N\pi$ loops with $N\pi$ cuts and is smooth in $L$ only after separating the finite-volume $N\pi$ loop difference.) Imposing the standard two on-shell conditions (vanishing mass shift and unit residue at $p^2 = M_N^2$):
$$
A_i(M_N^2) + B_i(M_N^2) = 0, \qquad A_i(M_N^2) + 2M_N^2\big[A_i'(M_N^2) + B_i'(M_N^2)\big] = 0. \tag{3.1}
$$
Expanding in $\delta \equiv p^2 - M_N^2$ and using $(\not p + M_N)\not p(\not p + M_N) = (p^2 + M_N^2 + 2M_N\not p)(\not p + M_N) = (\delta + 2M_N^2 + 2M_N\not p)(\not p + M_N)$ together with $(\not p + M_N)^2 = (\delta + 2M_N^2 + 2M_N\not p)$, we get
$$
(\not p + M_N)\Sigma_i(p)(\not p + M_N) = \big[A_i(p^2) + B_i(p^2)\big] M_N (\not p + M_N)^2 + A_i(p^2)\delta(\not p + M_N).
$$
Notice $(\not p + M_N)^2 = 2M_N(\not p + M_N) + \delta$, so
$$
(\not p + M_N)\Sigma_i(p)(\not p + M_N) = \Big\{2M_N^2[A_i(p^2)+B_i(p^2)] + \delta A_i(p^2)\Big\}(\not p + M_N) + \delta M_N [A_i(p^2)+B_i(p^2)].
$$
Substituting $A_i(p^2) + B_i(p^2) = (A_i'+B_i')\delta + \mathcal{O}(\delta^2)$ and applying the second condition in Eq. (3.1), the $\mathcal{O}(\delta)$ coefficient of $(\not p + M_N)$ vanishes identically:
$$
(\not p + M_N)\Sigma_i(p)(\not p + M_N) = \mathcal{O}\big((p^2 - M_N^2)^2\big). \tag{3.2}
$$
Consequently, for **any** chain of $n \ge 1$ self-energy insertions on a nucleon line,
$$
S_0(p)\big[-i\Sigma_i(p) S_0(p)\big]^n = \frac{\text{polynomial in } (\not p, \delta) \cdot \mathcal{O}(\delta^{n+1})}{\delta^{n+1}} \tag{3.3}
$$
has **no pole** at either $p^0 = +\omega_N(\bm p)$ (particle) or $p^0 = -\omega_N(\bm p)$ (antiparticle)! In the CMF of $p = (W, \bm 0)$, the positive-energy component $\sigma_+(W) = W A_i(W^2) + M_N B_i(W^2)$ has a double zero at $W = M_N$ with quadratic coefficient
$$
c_2 = 4M_N^3 a_2 + 4M_N^3 b_2 + 2M_N a_1 - \frac{a_0}{2M_N},
$$
where $A_i = a_0 + a_1\delta + a_2\delta^2 + \cdots$ and $B_i = b_0 + b_1\delta + b_2\delta^2 + \cdots$ subject to Eq. (3.1). Both Eq. (3.2) and the $n=2$ divisibility of the $4\times 4$ Dirac numerator by $(p^2 - M_N^2)^3$ are verified symbolically in SymPy with exact zero remainder (`verify_algebra_and_spin.py` `[2]`).

### 3.2 Free Dirac Propagator Partial Fraction (No Instantaneous Term)
For any momentum $p = (p^0, \bm p)$ with $\omega_N(\bm p) = \sqrt{\bm p^2 + M_N^2}$,
$$
\frac{i(\not p + M_N)}{p^2 - M_N^2 + i\epsilon} = \frac{i}{2\omega_N(\bm p)}\left[\frac{\not p_+ + M_N}{p^0 - \omega_N(\bm p) + i\epsilon} + \frac{\not p_- + M_N}{-p^0 - \omega_N(\bm p) + i\epsilon}\right], \tag{3.4}
$$
where $p_\pm^\mu = (\pm\omega_N(\bm p), \bm p)$ are on shell ($p_\pm^2 = M_N^2$). Because the numerator is linear in $p^0$ and the denominator is quadratic in $p^0$, there is **zero** instantaneous contact term (verified identically as a $4\times 4$ matrix in SymPy). Only derivative couplings (such as the pseudovector $N\pi N$ vertex $\not k_\pi \gamma_5$) produce instantaneous terms, which are purely local in $p^0$ and are absorbed into smooth TOPT vertices just as in [BHS] App. B.

### 3.3 Why the $s$-Channel Single-Nucleon Propagator Is Harmless
The single-nucleon intermediate state appears in two distinct roles in $I=1/2$ $N\pi + N\pi\pi$:
1. **Overall $s$-channel nucleon propagator $S_N^{\rm 3PI}(P)$:** It carries total four-momentum $P = (E, \bm P)$. For the entire coupled-channel window $E^\star > M_N + M_\pi$, we have
   $$
   P^2 - M_N^2 = E^{\star 2} - M_N^2 > 2M_N M_\pi + M_\pi^2 > 0,
   $$
   strictly away from the nucleon pole. Following [BHS] App. B.3, we shrink every $s$-channel 3PI-dressed single-nucleon propagator $S_N^{\rm 3PI}(P)$ at the **Feynman-diagram level, prior to TOPT**, into smooth effective $2\to 2$, $2\to 3$, $3\to 2$, and $3\to 3$ vertices (so it creates no spurious TOPT energy-denominator cuts). In the CMF $P = (E^\star, \bm 0)$, $\not P + M_N = (E^\star + M_N)\frac{1+\gamma^0}{2} + (M_N - E^\star)\frac{1-\gamma^0}{2}$ couples the particle pole at $E^\star = +M_N$ purely to $J^P = 1/2^+$ ($P_{11}$, $\ell = 1$) and the antiparticle pole at $E^\star = -M_N$ purely to $J^P = 1/2^-$ ($S_{11}$, $\ell = 0$). Explicitly, for pseudovector vertices $\not k_{2f}\gamma_5 \frac{1+\gamma^0}{2} \not k_{2i}\gamma_5$, the $S_{11}$ projection residue is $2.44\times 10^{-19}$ while the $P_{11}$ residue is $3.224\times 10^{-2}$ (`verify_algebra_and_spin.py` `[3]`).
2. **Subchannel nucleon pole inside $\mathcal{K}_2^{N\pi, I_{N\pi}}$:** Inside the three-body sector $\widehat F_3^I$, the $N\pi$ subchannel invariant mass squared $\sigma_\pi(\bm p) = (E - \omega_\pi(\bm p))^2 - (\bm P - \bm p)^2$ is restricted on the support of $H_\pi^{\rm mod}(E^\star, \bm p)$ (Sec. 4) to satisfy
   $$
   \sigma_\pi(\bm p) \ge \sigma_\pi^{\rm min,mod}(E^\star) \ge M_N^2 + 2M_\pi^2 > M_N^2,
   $$
   and simultaneously $H_2^{(N\pi)}(\bm P - \bm p) = 0$. Therefore the $s$-channel nucleon pole at $\sigma_\pi = M_N^2$ lies strictly outside the support of $H_\pi^{\rm mod}$; the $s$-channel nucleon-exchange diagram $N\pi \to N \to N\pi$ is completely nonsingular on that support and enters $\overline B_2^{(N\pi)}$, producing the exact physical elastic $K$-matrix $\mathcal{K}_2^{N\pi, I_{N\pi}}(\sigma_\pi(\bm p))$ (including its $P_{11}$ nucleon pole below threshold, which lies smoothly in $\mathcal{K}_2^{N\pi, 1/2}$ for $E^\star > E_{\min}$).

Meanwhile, in the **two-body** sector $\mathcal{K}_{22}^{N\pi, 1/2}$, the $P_{11}$ nucleon pole at $E^\star = M_N$ lies smoothly below threshold $E^\star = M_N + M_\pi$, just as in standard elastic $N\pi$ `QC2` (with $1/\mathcal{K}_{22}^{N\pi, 1/2}$ vanishing at $E^\star = M_N$ when the channel is extrapolated below threshold, or equivalently $\mathcal{K}_{22}^{N\pi, 1/2}$ carrying a simple pole at $E^\star = M_N$).

### 3.4 Class 2PI+ Partial Reduction
Following [BHS] Sec. II.A–C, we define the **class 2PI+** of $s$-channel $2\to 2$ ($N\pi \to N\pi$) diagrams as all diagrams that are either 2PI, or become 2PI once every two-particle loop containing at least one 2PI-dressed nucleon self-energy insertion is multiplied by $H_2^{(N\pi)} + [1 - H_2^{(N\pi)}]$ and only the $[1 - H_2^{(N\pi)}]$ pieces are kept. Analogously, 3PI-dressed propagators on $s$-channel single-nucleon lines are shrunk into local vertices before TOPT. Every finite-volume $N\pi$ loop inside a nucleon self-energy dressed by $H_2^{(N\pi)}$ is forced away from the $N\pi\pi$ on-shell manifold by the exact non-overlap property (Sec. 4), so its momentum sum can be replaced by an infinite-volume integral up to $\mathcal{O}(e^{-\Delta L})$ corrections; the resulting smooth self-energy chain cancels its own nucleon pole via Eq. (3.3) and collapses to local vertices. Separating the $N\pi$ two-cuts ($H_2^{(N\pi)} \mathcal{C}_2^{(N\pi)}$) and $N\pi\pi$ three-cuts ($H_3^{(N\pi\pi)} \mathcal{C}_3^{(N\pi\pi)}$) then yields the exact partial-reduction structure with smooth kernels $B_{22}, B_{23}, B_{32}, B_{33}$ (and pairwise $\overline B_2^{(\pi\pi)}, \overline B_2^{(N\pi)}$). Note that the $3\to 3$ kernel $B_{33}$ is **not** strictly 3PI in the sense of excluding $s$-channel $N\pi$ cuts, because $1 - H_2^{(N\pi)}$ parts of $N\pi$ loops remain inside $B_{33}$ and $B_{23}, B_{32}, B_{22}$—which is precisely why $\mathcal{K}_{22}^{N\pi,I} \ne \mathcal{K}_2^{N\pi,I}$ in the overlap window (Sec. 6).

---

## 4. Non-Overlapping Modified Cutoffs and Singularity Freedom

### 4.1 Explicit Construction of $H_3^{(N\pi\pi)}$ and $H_2^{(N\pi)}$
Let $J(x)$ be the standard $C^\infty$ RFT interpolating function ([BHS] Eq. (`eq:Jdef`)): $J(x) = 0$ for $x \le 0$, $J(x) = 1$ for $x \ge 1$, and $J(x) = \exp\!\big[-x^{-1}\exp(-(1-x)^{-1})\big]$ for $0 < x < 1$. Define the spectator-indexed pair squared invariant masses:
$$
\sigma_N(\bm p) \equiv (E - \omega_N(\bm p))^2 - (\bm P - \bm p)^2, \qquad \sigma_\pi(\bm p) \equiv (E - \omega_\pi(\bm p))^2 - (\bm P - \bm p)^2.
$$
To exclude the $N\pi\pi\pi$ subthreshold Landau singularity found in [HRS] App. B (where an orthogonal real configuration reaches $M_{12} = M_N + 2M_\pi$ inside the naive cutoff $\sigma_\pi^{\rm min} = M_N^2 + 2M_\pi^2$), define $\sigma_\pi^{\rm landau}(E^\star)$ as the largest $\sigma_\pi = M_{23}^2 \in [M_N^2 + 2M_\pi^2, (M_N + M_\pi)^2)$ solving $M_{12}(E^\star, M_{23}) = M_N + 2M_\pi$ (where $\omega_1 = (E^{\star 2} + M_\pi^2 - M_{23}^2)/(2E^\star)$, $\omega_3^\star = (M_{23}^2 + M_\pi^2 - M_N^2)/(2M_{23})$, $\omega_3 = (E^\star - \omega_1)\omega_3^\star/M_{23}$, and $M_{12}^2 = E^{\star 2} - 2E^\star\omega_3 + M_\pi^2$), and choose a modified lower boundary
$$
\sigma_\pi^{\rm min,mod}(E^\star) \in \Big[\max\big(M_N^2 + 2M_\pi^2,\; \sigma_\pi^{\rm landau}(E^\star)\big),\; (M_N + M_\pi)^2\Big), \tag{4.1}
$$
for example $\sigma_\pi^{\rm min,mod}(E^\star) = b(E^\star) + \delta_s[(M_N+M_\pi)^2 - b(E^\star)]$ with $b(E^\star) = \max(M_N^2 + 2M_\pi^2, \sigma_\pi^{\rm landau}(E^\star))$ and $\delta_s > 0$ (in practice replaced by a $C^\infty$ upper envelope such as HRS App. B.4 quadratic interpolation when smooth $E^\star$-dependence is required). For the nucleon spectator, we raise the lower boundary from $0$ (used in pure $N\pi\pi$) to
$$
\sigma_N^{\rm min,2+3} = (1 + \alpha_N) M_\pi^2, \qquad 0 < \alpha_N < 3 \quad (\text{canonical choice: } \alpha_N = \tfrac{3}{2} \implies \sigma_N^{\rm min,2+3} = 2.5 M_\pi^2). \tag{4.2}
$$
We then define the three-particle cutoff factors (keeping the **full triple product**, matching [BHS] Eq. (`eq:GHdef`), stricter than [HRS] Eqs. (`eq:Gpipit`–`eq:GNpit`) which dropped the third factor):
$$
H_N^{2+3}(\bm p) = J\!\left((1+\epsilon_H)\frac{\sigma_N(\bm p) - \sigma_N^{\rm min,2+3}}{4M_\pi^2 - \sigma_N^{\rm min,2+3}}\right), \qquad
H_\pi^{\rm mod}(E^\star, \bm p) = J\!\left((1+\epsilon_H)\frac{\sigma_\pi(\bm p) - \sigma_\pi^{\rm min,mod}(E^\star)}{(M_N+M_\pi)^2 - \sigma_\pi^{\rm min,mod}(E^\star)}\right),
$$
$$
H_3^{(N\pi\pi)}(\bm p_N, \bm p_{\pi_1}, \bm p_{\pi_2}) = H_N^{2+3}(\bm p_N)\, H_\pi^{\rm mod}(E^\star, \bm p_{\pi_1})\, H_\pi^{\rm mod}(E^\star, \bm p_{\pi_2}), \tag{4.3}
$$
and the two-particle cutoff function (with nucleon momentum $\bm k_1$ and pion momentum $\bm k_2 = \bm P - \bm k_1$, analog of [BHS] App. B):
$$
H_2^{(N\pi)}(\bm k_1) = J\!\big(z_{2,N}(\bm k_1)\big)\, J\!\big(z_{2,\pi}(E^\star, \bm P - \bm k_1)\big),
$$
$$
z_{2,N}(\bm k_1) = \frac{\sigma_N^{\rm min,2+3} - \sigma_N(\bm k_1)}{\sigma_N^{\rm min,2+3} - M_\pi^2}, \qquad
z_{2,\pi}(E^\star, \bm k_2) = \frac{\sigma_\pi^{\rm min,mod}(E^\star) - \sigma_\pi(\bm k_2)}{\sigma_\pi^{\rm min,mod}(E^\star) - M_N^2}. \tag{4.4}
$$
(For $\epsilon_H > 0$, replace $\sigma_X^{\rm min}$ by the slightly shifted vanishing point or require $\delta_s > \epsilon_H$ so the non-overlap remains exact.)

### 4.2 Exact Non-Overlap, On-Shell Unity, and Threshold Reduction
- **On-shell unity:** When $(N(\bm k_1), \pi(\bm k_2))$ is on shell ($E = \omega_N(\bm k_1) + \omega_\pi(\bm k_2)$), $\sigma_N(\bm k_1) = M_\pi^2$ and $\sigma_\pi(\bm k_2) = M_N^2$, so $z_{2,N} = z_{2,\pi} = 1$ and $H_2^{(N\pi)}(\bm k_1) = 1$. When $(N, \pi_1, \pi_2)$ is on shell, $\sigma_N \ge 4M_\pi^2$ and $\sigma_\pi \ge (M_N + M_\pi)^2$, so $H_3^{(N\pi\pi)} = 1$. (As in [BHS] App. B, $H_2^{(N\pi)}(\bm k_1) = 1$ for $|\bm k_1| \to \infty$ because $\sigma_N, \sigma_\pi \to -\infty$; UV convergence of $F_2^{(N\pi)}$ is handled by the standard exponential regulator $e^{-\alpha(k_1^{\star 2} - q_2^{\star 2})}$ in the finite-volume sum-minus-integral.)
- **Exact non-overlap:** If $N$ momentum $\bm p_N$ is shared, $H_N^{2+3}(\bm p_N) > 0 \implies \sigma_N(\bm p_N) > \sigma_N^{\rm min,2+3} \implies z_{2,N}(\bm p_N) < 0 \implies H_2^{(N\pi)}(\bm p_N) = 0$. If $\pi$ momentum $\bm p_\pi$ is shared, $H_\pi^{\rm mod}(E^\star, \bm p_\pi) > 0 \implies \sigma_\pi(\bm p_\pi) > \sigma_\pi^{\rm min,mod}(E^\star) \implies z_{2,\pi}(E^\star, \bm p_\pi) < 0 \implies H_2^{(N\pi)}(\bm P - \bm p_\pi) = 0$. Hence $H_2^{(N\pi)} H_3^{(N\pi\pi)} = 0$ identically for all shared-momentum topologies.
- **Exact reduction below $E_{\min}$:** For $E^\star < E_{\min} = \sqrt{M_N^2 + 2M_\pi^2} + M_\pi$, the maximum possible $\sigma_\pi(\bm p)$ for real $\bm p$ is $(E^\star - M_\pi)^2 < M_N^2 + 2M_\pi^2 \le \sigma_\pi^{\rm min,mod}(E^\star)$, so $H_\pi^{\rm mod} \equiv 0$ and $H_3^{(N\pi\pi)} \equiv 0$ identically.
- **Subthreshold margins (verified in `verify_cutoffs_and_unitarity.py` `[1]`, $\delta_s = 0.05$, $\epsilon_H = 0$):**

| System | $M_\pi/M_N$ | $E_{\min}$ [GeV] | $E_{\max}$ [GeV] | $\min\frac{(M_N+M_\pi)^2-\sigma_\pi^{\rm min,mod}}{M_\pi^2}$ | $\min\frac{\sigma_\pi^{\rm min,mod}-M_N^2}{M_\pi^2}$ | $\max\frac{M_{12}-(M_N+2M_\pi)}{M_\pi}$ | $\max\frac{M_{13}-4M_\pi}{M_\pi}$ | Max overlap |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| physical ($0.93892/0.13957$) | 0.1486 | 1.0990 | 1.3576 | 0.342 | 2.623 | $-0.0042$ | $-1.4741$ | 0.0 |
| HRS App. B ($1.000/0.200$) | 0.2000 | 1.2392 | 1.6000 | 0.437 | 2.450 | $-0.0059$ | $-1.4518$ | 0.0 |
| HRS Sec. 5 ($1.100/0.300$) | 0.2727 | 1.4790 | 2.0000 | 0.563 | 2.317 | $-0.0098$ | $-1.4227$ | 0.0 |
| heavy $\pi$ ($1.000/0.320$) | 0.3200 | 1.4176 | 1.9600 | 0.643 | 2.263 | $-0.0071$ | $-1.4070$ | 0.0 |

*(Compare the analytic HRS App. B.4 $M_{12}^2$ gap scale $3M_\pi^3/(M_N+M_\pi) = 0.388, 0.500, 0.643, 0.727\,M_\pi^2$, respectively.)*

### 4.3 Analytic Singularity-Freedom Proof for All 10 Tree-Level $2\to 3$ Partitions
Consider $N(k_1)\pi(k_2) \leftarrow \pi(p_1)\pi(p_2)N(p_3)$ with $k_1 + k_2 = p_1 + p_2 + p_3 = P$, where the $2$-body pair $(k_1, k_2)$ is on shell ($k_1^2 = M_N^2, k_2^2 = M_\pi^2$) and the $3$-body state lies on the support of $H_3^{(N\pi\pi)}$. There are $\binom{5}{2} = 10$ partitions into $2+3$ determining an internal tree-level propagator $q$:
- **P1:** $q = P$ ($N$, $q^2 = E^{\star 2} > M_N^2$; shrunk into local vertices before TOPT).
- **P2:** $q = k_1 - p_1$ ($N$), **P3:** $q = k_1 - p_2$ ($N$), **P4:** $q = k_1 - p_3$ ($\pi$), **P5:** $q = k_2 - p_1$ ($\pi\pi$ cut $4M_\pi^2$), **P6:** $q = k_2 - p_2$ ($\pi\pi$ cut $4M_\pi^2$), **P7:** $q = p_3 - k_2$ ($N$), **P8:** $q = p_1 + p_2$ ($4\pi$ cut $16M_\pi^2$), **P9:** $q = p_1 + p_3$ ($N$ above $M_N^2$ and $N\pi\pi$ below $(M_N+2M_\pi)^2$), **P10:** $q = p_2 + p_3$ ($N$ above $M_N^2$ and $N\pi\pi$ below $(M_N+2M_\pi)^2$).

In subthreshold kinematics where one spectator is real and the remaining pair is boosted with CMF energy $m_{\rm pair}$ (so in the pair CMF the two subthreshold 3-momenta are purely imaginary, giving $\mathrm{Re}(p_a^\mu) = (\omega_a^\star / m_{\rm pair}) P_{\rm pair}^\mu$), the key bound is **Minkowski reverse Cauchy–Schwarz**: for any two future-directed timelike four-vectors $u, v$, $u\cdot v \ge \sqrt{u^2 v^2}$. For example, in case (b) ($p_1$ real $\pi$, $(p_2, p_3)$ subthreshold with $m_{23}^2 \in [\sigma_\pi^{\rm min,mod}, (M_N+M_\pi)^2)$), $(P - p_1)\cdot k_1 \ge m_{23} M_N$, which yields the exact closed-form bound on the tightest $t$-channel pion-exchange partition **P4** ($q = k_1 - p_3$):
$$
M_\pi^2 - \mathrm{Re}(q^2) = M_\pi^2 - 2M_N^2 + \frac{2\omega_3^\star}{m_{23}}(P-p_1)\cdot k_1 \ge M_\pi^2 - 2M_N^2 + \frac{M_N(m_{23}^2 + M_N^2 - M_\pi^2)}{m_{23}} = \frac{(m_{23} - M_N)\big[M_N(m_{23} - M_N) + M_\pi^2\big]}{m_{23}} > 0
$$
for **all** $m_{23} > M_N$ and **all** $M_N, M_\pi > 0$! (At physical masses and $m_{23}^2 = M_N^2 + 2M_\pi^2$, this analytic bound gives $+0.0425\,M_\pi^2$, while the direct kinematic scan gives $+0.1074\,M_\pi^2$.) Notice why the imaginary part of $q^2$ only moves the pole further off the real axis when $\mathrm{Re}(q^2) < m_{\rm pole}^2$. All 10 partitions are strictly pole-free across the entire window (`verify_cutoffs_and_unitarity.py` `[2]`, distances in units of $M_\pi^2$):

| System | P1 | P2 | P3 | P4 | P5 | P6 | P7 | P8 | P9 (min) | P10 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| physical | 16.750 | 6.740 | 1.946 | 0.107 | 3.293 | 2.492 | 14.004 | 9.641 | **0.0196** | 2.001 |
| HRS App. B | 13.394 | 5.023 | 1.908 | 0.165 | 3.389 | 2.671 | 10.400 | 9.501 | **0.0252** | 2.001 |
| HRS Sec. 5 | 10.861 | 3.709 | 1.846 | 0.257 | 3.520 | 2.918 | 7.537 | 9.374 | **0.0327** | 2.001 |

*(The tightest margin, P9 $\approx +0.020\,M_\pi^2$, is simply $M_{12}^2 < (M_N + 2M_\pi)^2$ as $E^\star \to M_N + 3M_\pi$.)*

---

## 5. Derivation of the Coupled-Channel Quantization Condition (`QC2+3`)

### 5.1 Charge Basis (2+10 = 12 Dimensions) and Isospin Block-Diagonalization
Fix $I_z = +1/2$. The two-body $N\pi$ charge basis is $\bm v_{\rm ch2} = \{p\pi^0,\; n\pi^+\}$, rotated to isospin $I = 3/2, 1/2$ by the orthogonal matrix
$$
C_{{\rm iso2}\leftarrow {\rm ch2}} = \begin{pmatrix} \sqrt{2/3} & \sqrt{1/3} \\ -\sqrt{1/3} & \sqrt{2/3} \end{pmatrix}, \qquad \bm v_{\rm iso2} = \big\{[N\pi]_{3/2},\; [N\pi]_{1/2}\big\}. \tag{5.1}
$$
The ten-dimensional three-body $N\pi\pi$ charge basis $\bm v_{\rm ch10}$ and orthogonal matrix $C_{{\rm iso10}\leftarrow {\rm ch10}}$ are identical to [HRS] Eqs. (`eq:chargebasis`–`eq:Cisotoch}), yielding
$$
\bm v_{\rm iso10} = \Big\{[(\pi\pi)_2 N]_{5/2},\; [(N\pi)_{3/2}\pi]_{5/2}\;\Big|\;[(\pi\pi)_2 N]_{3/2},\; [(\pi\pi)_1 N]_{3/2},\; [(N\pi)_{3/2}\pi]_{3/2},\; [(N\pi)_{1/2}\pi]_{3/2}\;\Big|\;[(\pi\pi)_1 N]_{1/2},\; [(\pi\pi)_0 N]_{1/2},\; [(N\pi)_{3/2}\pi]_{1/2},\; [(N\pi)_{1/2}\pi]_{1/2}\Big\}.
$$
Combining $\bm v_{\rm iso12} = \mathrm{diag}(C_{{\rm iso2}\leftarrow {\rm ch2}},\, C_{{\rm iso10}\leftarrow {\rm ch10}})\,\bm v_{\rm ch12}$ decomposes the entire 12-dimensional flavor space into three decoupled isospin blocks:
- **$I = 5/2$** (2-dim, purely $N\pi\pi$): $\mathcal{K}_{23}^{5/2} = 0$, reproducing [HRS] identically.
- **$I = 3/2$** (5-dim = $1 + 4$): $\big\{[N\pi]_{3/2}\;\big|\;[(\pi\pi)_2 N]_{3/2},\; [(\pi\pi)_1 N]_{3/2},\; [(N\pi)_{3/2}\pi]_{3/2},\; [(N\pi)_{1/2}\pi]_{3/2}\big\}$.
- **$I = 1/2$** (5-dim = $1 + 4$): $\big\{[N\pi]_{1/2}\;\big|\;[(\pi\pi)_1 N]_{1/2},\; [(\pi\pi)_0 N]_{1/2},\; [(N\pi)_{3/2}\pi]_{1/2},\; [(N\pi)_{1/2}\pi]_{1/2}\big\}$.

Keeping the exact parity projectors $\mathbb{P}_e = \frac{1+\mathbb{P}_\ell}{2}$ on $(\pi\pi)_{0,2}N$, $\mathbb{P}_o = \frac{1-\mathbb{P}_\ell}{2}$ on $(\pi\pi)_1 N$, and $\mathbb{P}_\ell$ on the $N\pi$-pair blocks, we verified symbolically in SymPy (with non-commuting symbolic operators `P_e, P_o, P_l`) that $\widehat F$, $\widehat G^H$, and $\widehat{\mathcal{K}}_{2,L}$ are strictly block-diagonal across $I = 5/2, 3/2, 1/2$ (`verify_algebra_and_spin.py` `[1]`).

### 5.2 TOPT Resummation, Asymmetric-to-Symmetric Reduction, and Final `QC2+3`
Applying the TOPT resummation of [BHS] Sec. II.D and [RS] App. D to the 12-dim coupled correlator (with $S_N^{\rm 3PI}(P)$ already shrunk, $H_2^{(N\pi)} H_3^{(N\pi\pi)} = 0$, and **lab-frame nucleon spin** $m_s = \pm 1/2$ kept fixed across every block as in [HRS] Sec. 2.1), the finite-volume correlator reduces in each isospin sector $I \in \{1/2, 3/2\}$ to
$$
\mathcal{C}_{23,L}^I = i\mathcal{A}'\,\widehat{\mathcal{F}}_G^I \big(\widehat{\mathbf{1}} + \widehat{\mathcal{K}}_{23,L}^{(u,u),I}\,\widehat{\mathcal{F}}_G^I\big)^{-1}\,\mathcal{A} + \text{smooth},
$$
where $\widehat{\mathcal{F}}_G^I = \mathrm{diag}\big(F_2^{(N\pi)},\; \widehat F^I + \widehat G^{H,I}\big)$, $\widehat{\mathcal{K}}_{23,L}^{(u,u),I} = \mathrm{diag}(0, \widehat{\mathcal{K}}_{2,L}^I) + \widehat{\mathcal{K}}^{(u,u),I}$, and $\widehat{\mathcal{K}}^{(u,u),I}$ collects the unsymmetrized divergence-free kernels. Defining $\widehat{\mathcal{M}}_{2,L}^I = [(\widehat{\mathcal{K}}_{2,L}^I)^{-1} + \widehat F^I]^{-1}$ and the ladder exchange amplitude
$$
\widehat{\mathcal{D}}_L^{(u,u),I} = -\widehat{\mathcal{M}}_{2,L}^I \widehat G^{H,I} \widehat{\mathcal{M}}_{2,L}^I \big(\mathbf{1} + \widehat G^{H,I} \widehat{\mathcal{M}}_{2,L}^I\big)^{-1}, \qquad \widehat{\mathcal{D}}_{23,L}^I \equiv \widehat{\mathcal{M}}_{2,L}^I + \widehat{\mathcal{D}}_L^{(u,u),I} = \big[(\widehat{\mathcal{K}}_{2,L}^I)^{-1} + \widehat F^I + \widehat G^{H,I}\big]^{-1},
$$
the exact algebraic matrix identity (analogous to [BHS] Eq. (59) and [RS] App. D.3, verified to $2.75\times 10^{-14}$ for $\widehat{\mathcal{M}}_{23,L}$ and $9.41\times 10^{-14}$ for the determinant in `verify_cutoffs_and_unitarity.py` `[3]`) gives
$$
\widehat{\mathcal{K}}_{23,L}^{(u,u),I}\big(\mathbf{1} + \widehat{\mathcal{F}}_G^I \widehat{\mathcal{K}}_{23,L}^{(u,u),I}\big)^{-1} = \mathrm{diag}(0, \widehat{\mathcal{D}}_{23,L}^I) + \widehat{\mathcal{L}}_L^{\rm raw}\widehat{\mathcal{K}}^{(u,u),I}\big(\mathbf{1} + \widehat{\mathcal{F}}_{\rm raw}^I\widehat{\mathcal{K}}^{(u,u),I}\big)^{-1}\widehat{\mathcal{R}}_L^{\rm raw},
$$
with $\widehat{\mathcal{L}}_L^{\rm raw} = \mathrm{diag}\big(\mathbf{1}, \mathbf{1} - \widehat{\mathcal{D}}_{23,L}^I(\widehat F^I + \widehat G^{H,I})\big)$, $\widehat{\mathcal{R}}_L^{\rm raw} = \mathrm{diag}\big(\mathbf{1}, \mathbf{1} - (\widehat F^I + \widehat G^{H,I})\widehat{\mathcal{D}}_{23,L}^I\big)$, and $\widehat{\mathcal{F}}_{\rm raw}^I = \mathrm{diag}\big(F_2^{(N\pi)}, (\widehat F^I + \widehat G^{H,I})\mathcal{L}_{3,L}^{\rm raw}\big)$. Applying the [BHS]/[HRS] symmetrization identity (replacing $\widehat F^I + \widehat G^{H,I} \to \widehat F^I/3$ and absorbing the finite-volume $G$-to-$F$ differences into the symmetric/antisymmetric infinite-volume kernels $\widetilde{\mathcal{K}}_{23}^I, \widetilde{\mathcal{K}}_{32}^I, \widetilde{\mathcal{K}}_{33}^I$—with $\widetilde{\mathcal{K}}_{32}^I = (\widetilde{\mathcal{K}}_{23}^I)^\dagger$ and $\mathcal{K}_{22}^{N\pi,I}$ in the $2\to 2$ block, noting that the $2\to 3$ and $3\to 2$ kernels receive the single-spectator factor $\boldsymbol{\mathcal{Y}}^{I;x}$ matching $\frac{1}{3}\boldsymbol{\mathcal{X}}^{I;x}\circ\boldsymbol{\mathcal{Y}}^{I;y,\dagger} = \delta_{xy}$) yields the **final coupled-channel quantization condition** for $I \in \{1/2, 3/2\}$:

$$
\boxed{\det\!\Big(\widehat{\mathbf{1}} + \widehat{\mathcal{F}}^I(E, \bm P, L)\,\widehat{\mathcal{K}}^I(E^\star)\Big) = 0,} \tag{5.2}
$$
up to exponentially suppressed corrections $\mathcal{O}(e^{-\Delta L})$ (see Sec. 8), where
$$
\widehat{\mathcal{F}}^I = \begin{pmatrix} F_2^{(N\pi)} & 0 \\ 0 & \widehat F_3^I \end{pmatrix}, \qquad
\widehat{\mathcal{K}}^I = \begin{pmatrix} \mathcal{K}_{22}^{N\pi, I} & \widetilde{\mathcal{K}}_{23}^I \\ \widetilde{\mathcal{K}}_{32}^I & \widetilde{\mathcal{K}}_{33}^I \end{pmatrix}, \tag{5.3}
$$
and every component matrix is specified explicitly as follows:

1. **Three-body finite-volume matrix $\widehat F_3^I$ (4-dim flavor space $\otimes$ $\{\bm p, \ell, m, m_s\}$):**
   $$
   \widehat F_3^I = \frac{\widehat F^I}{3} - \widehat F^I \big(\mathbf{1} + \widehat{\mathcal{M}}_{2,L}^I \widehat G^{H,I}\big)^{-1} \widehat{\mathcal{M}}_{2,L}^I \widehat F^I = \frac{\widehat F^I}{3} - \widehat F^I \big[(\widehat{\mathcal{K}}_{2,L}^I)^{-1} + \widehat F^I + \widehat G^{H,I}\big]^{-1} \widehat F^I. \tag{5.4}
   $$
   - $\widehat F^I = \mathrm{diag}\big(\mathbb{P}_o F_N,\; \mathbb{P}_e F_N,\; F_\pi,\; F_\pi\big)$ for $I = 1/2$, and $\mathrm{diag}\big(\mathbb{P}_e F_N,\; \mathbb{P}_o F_N,\; F_\pi,\; F_\pi\big)$ for $I = 3/2$. Here $F_N$ and $F_\pi$ carry $\delta_{m_s' m_s}$ and the modified cutoffs $H_N^{2+3}(\bm p)$ and $H_\pi^{\rm mod}(E^\star, \bm p)$ respectively (with the same normalization as [HRS] Eqs. (`eq:FNt`, `eq:Fpit`), so $\frac{1}{2}$ for identical pions sits in $\widehat{\mathcal{K}}_{2,L}(\pi\pi)$ below).
   - $\widehat G^{H,I}$ in the 4-dim flavor blocks (with $[\mathbb{P}_\ell]_{\ell' m' m_s'; \ell m m_s} = (-1)^\ell \delta_{\ell'\ell}\delta_{m'm}\delta_{m_s'm_s}$, and with the **full triple cutoff** $H_X(\bm p) H_Y(\bm r) H_Z(\bm P - \bm p - \bm r)$ inside $G^H_{XY}$):
     $$
     \widehat G^{H, I=1/2} = \begin{pmatrix}
     0 & 0 & \sqrt{\frac{2}{3}}\,\mathbb{P}_o G^H_{N\pi} & \sqrt{\frac{4}{3}}\,\mathbb{P}_o G^H_{N\pi} \\
     0 & 0 & \sqrt{\frac{4}{3}}\,\mathbb{P}_e G^H_{N\pi} & -\sqrt{\frac{2}{3}}\,\mathbb{P}_e G^H_{N\pi} \\
     \sqrt{\frac{2}{3}}\,G^H_{\pi N}\mathbb{P}_o & \sqrt{\frac{4}{3}}\,G^H_{\pi N}\mathbb{P}_e & \frac{1}{3}\,\mathbb{P}_\ell G^H_{\pi\pi}\mathbb{P}_\ell & -\frac{2\sqrt{2}}{3}\,\mathbb{P}_\ell G^H_{\pi\pi}\mathbb{P}_\ell \\
     \sqrt{\frac{4}{3}}\,G^H_{\pi N}\mathbb{P}_o & -\sqrt{\frac{2}{3}}\,G^H_{\pi N}\mathbb{P}_e & -\frac{2\sqrt{2}}{3}\,\mathbb{P}_\ell G^H_{\pi\pi}\mathbb{P}_\ell & -\frac{1}{3}\,\mathbb{P}_\ell G^H_{\pi\pi}\mathbb{P}_\ell
     \end{pmatrix}, \tag{5.5a}
     $$
     $$
     \widehat G^{H, I=3/2} = \begin{pmatrix}
     0 & 0 & -\sqrt{\frac{1}{3}}\,\mathbb{P}_e G^H_{N\pi} & -\sqrt{\frac{5}{3}}\,\mathbb{P}_e G^H_{N\pi} \\
     0 & 0 & -\sqrt{\frac{5}{3}}\,\mathbb{P}_o G^H_{N\pi} & \sqrt{\frac{1}{3}}\,\mathbb{P}_o G^H_{N\pi} \\
     -\sqrt{\frac{1}{3}}\,G^H_{\pi N}\mathbb{P}_e & -\sqrt{\frac{5}{3}}\,G^H_{\pi N}\mathbb{P}_o & -\frac{2}{3}\,\mathbb{P}_\ell G^H_{\pi\pi}\mathbb{P}_\ell & \frac{\sqrt{5}}{3}\,\mathbb{P}_\ell G^H_{\pi\pi}\mathbb{P}_\ell \\
     -\sqrt{\frac{5}{3}}\,G^H_{\pi N}\mathbb{P}_e & \sqrt{\frac{1}{3}}\,G^H_{\pi N}\mathbb{P}_o & \frac{\sqrt{5}}{3}\,\mathbb{P}_\ell G^H_{\pi\pi}\mathbb{P}_\ell & \frac{2}{3}\,\mathbb{P}_\ell G^H_{\pi\pi}\mathbb{P}_\ell
     \end{pmatrix}. \tag{5.5b}
     $$
     (Exact signs match the orthogonal rotation $C_{{\rm iso10}\leftarrow{\rm ch10}}$ verified in `verify_algebra_and_spin.py` `[1]`.)
   - **Two-particle $K$-matrices inside $\widehat F_3^I$:**
     $$
     \widehat{\mathcal{K}}_{2,L}^{I=1/2} = \mathrm{diag}\!\Big(\tfrac{1}{2}\mathcal{K}_{2,L}^{\pi\pi,1},\;\tfrac{1}{2}\mathcal{K}_{2,L}^{\pi\pi,0},\;\mathcal{K}_{2,L}^{N\pi,3/2},\;\mathcal{K}_{2,L}^{N\pi,1/2}\Big), \qquad
     \widehat{\mathcal{K}}_{2,L}^{I=3/2} = \mathrm{diag}\!\Big(\tfrac{1}{2}\mathcal{K}_{2,L}^{\pi\pi,2},\;\tfrac{1}{2}\mathcal{K}_{2,L}^{\pi\pi,1},\;\mathcal{K}_{2,L}^{N\pi,3/2},\;\mathcal{K}_{2,L}^{N\pi,1/2}\Big),
     $$
     where $\mathcal{K}_{2,L}^{\pi\pi,I_{\pi\pi}}$ is diagonal in $(\bm p, \ell, m, m_s)$ ([HRS] Eqs. (`eq:K2Lpipi`–`eq:K2ellpipi`) with $H_N^{2+3}(\bm p)$), and $\mathcal{K}_{2,L}^{N\pi,I_{N\pi}}$ carries the Wigner rotations transforming between the lab-frame nucleon spin and the pair CMF spin:
     $$
     [\mathcal{K}_{2,L}^{N\pi,I_{N\pi}}]_{\bm p';\bm p} = 2\omega_\pi(\bm p)L^3\delta_{\bm p'\bm p}\, D(\bm p)\,\mathcal{K}_{2}^{N\pi,I_{N\pi},\star}(q_\pi^\star(\bm p))\,\overline D(\bm p). \tag{5.6}
     $$
     Here $\mathcal{K}_2^{N\pi,I_{N\pi},\star}$ is diagonal in total pair angular momentum $j$ and parity (i.e. $S_{11}, P_{11}, P_{13}, \dots$ for $I_{N\pi}=1/2$ and $S_{31}, P_{31}, P_{33}, \dots$ for $I_{N\pi}=3/2$), with $[\mathcal{K}_{2,j\ell}^{N\pi,I_{N\pi},\star}]^{-1} = \frac{1}{8\pi\sqrt{\sigma_\pi(\bm p)}}\big\{q_\pi^\star\cot\delta_{j\ell}^{N\pi,I_{N\pi}} + |q_\pi^\star|[1 - H_\pi^{\rm mod}(E^\star, \bm p)]\big\}$ (and threshold factor $(q_\pi^\star)^{-2\ell}$ in the $\mathcal{Y}_{\ell m}/q^{\star\ell}$ basis). Notice $\overline D(\bm p) = D(\bm p)^{-1}$ when untruncated in $\ell$.

     **Exact Wigner-rotation sign convention:** In the Dirac representation, defining the pair boost $S(\bm\beta_{N\pi}) u(\bm a, m_s) = \sum_{m_s^\star} u(\bm a^\star, m_s^\star)\,\boldsymbol{\mathcal{D}}^{(1/2)}_{m_s^\star m_s}(\bm a, \bm p)$ with $\bm\beta_{N\pi} = -(\bm P - \bm p)/(E - \omega_\pi(\bm p))$ and $\bm\beta_a = \bm a / \omega_N(\bm a)$, we have
     $$
     \boldsymbol{\mathcal{D}}^{(1/2)}(\bm a, \bm p) = \bar c\,\mathbf{1}_2 + i\bar s\,\widehat{\bm\beta_{N\pi}\times\bm\beta_a}\cdot\bm\sigma, \qquad
     \cos\theta_W = \frac{(1+\gamma_\beta+\gamma_a+\gamma_{a^\star})^2}{(1+\gamma_\beta)(1+\gamma_a)(1+\gamma_{a^\star})} - 1, \quad \bar c = \cos\tfrac{\theta_W}{2},\; \bar s = \sin\tfrac{\theta_W}{2},
     $$
     verified against explicit Dirac boosts to $1.49\times 10^{-14}$ (`verify_algebra_and_spin.py` `[3]`).

2. **Two-body finite-volume matrix $F_2^{(N\pi)}$ ($\{\ell, m, m_s\}$):**
   $$
   \big[F_2^{(N\pi)}(E, \bm P, L)\big]_{\ell' m' m_s';\,\ell m m_s} = \delta_{m_s' m_s}\left[\frac{1}{L^3}\sum_{\bm k_1} - \mathrm{PV}\int\frac{d^3 k_1}{(2\pi)^3}\right] \frac{\mathcal{Y}_{\ell' m'}(\bm k_1^\star)}{(q_2^\star)^{\ell'}}\,\frac{H_2^{(N\pi)}(\bm k_1)\,e^{-\alpha(k_1^{\star 2} - q_2^{\star 2})}}{2\omega_N(\bm k_1)\,2\omega_\pi(\bm P - \bm k_1)\,(E - \omega_N - \omega_\pi)}\,\frac{\mathcal{Y}_{\ell m}^*(\bm k_1^\star)}{(q_2^\star)^\ell} - i\delta_{\ell'\ell}\delta_{m'm}\delta_{m_s'm_s}\frac{q_2^\star}{8\pi E^\star}, \tag{5.7}
   $$
   where $\bm k_1^\star$ is the nucleon momentum boosted to the $N\pi$ CMF and $q_2^\star = \lambda^{1/2}(E^{\star 2}, M_N^2, M_\pi^2)/(2E^\star)$. In the two-body $K$-matrix block, Wigner rotations act identically to Eq. (5.6):
   $$
   \mathcal{K}_{22}^{N\pi, I}(E^\star, \bm P) = D_2(\bm P)\,\mathcal{K}_{22}^{N\pi, I,\star}(E^\star)\,\overline D_2(\bm P), \tag{5.8}
   $$
   where $D_2(\bm P), \overline D_2(\bm P)$ use the total-system boost $\bm\beta_2 = -\bm P / E$. (Because $F_2^{(N\pi)}$ is evaluated in lab-frame nucleon spin $m_s$, its spin dependence is a trivial $\delta_{m_s' m_s}$, matching $\widehat F_3^I$.)

3. **Coupled $K$-matrix blocks $\widetilde{\mathcal{K}}_{23}^I, \widetilde{\mathcal{K}}_{32}^I, \widetilde{\mathcal{K}}_{33}^I$:**
   Using the projection operators $\boldsymbol{\mathcal{Y}}^{I;x}$ ($x \in \{S, A\}$) of [HRS] Eqs. (`eq:Y3SA`–`eq:Y1SA`), labeling the three-body momenta as $(p_1, p_2) = (\pi_1, \pi_2)$ and $p_3 = N$ (so $\boldsymbol{\mathcal{Y}}_{312}$ takes $p_3 = N$ as spectator and $(p_1, p_2)$ as the $\pi\pi$ pair, while $\boldsymbol{\mathcal{Y}}_{132}$ takes $p_1 = \pi_1$ as spectator and $(p_3, p_2)$ as the $N\pi$ pair):
   $$
   \boldsymbol{\mathcal{Y}}^{I=1/2;S\dagger} = \Big(0,\; \sqrt{\tfrac12}\boldsymbol{\mathcal{Y}}_{312}^{\leftarrow},\; \sqrt{\tfrac23}\boldsymbol{\mathcal{Y}}_{132}^{\leftarrow},\; -\sqrt{\tfrac13}\boldsymbol{\mathcal{Y}}_{132}^{\leftarrow}\Big), \qquad
   \boldsymbol{\mathcal{Y}}^{I=1/2;A\dagger} = \Big(\sqrt{\tfrac12}\boldsymbol{\mathcal{Y}}_{312}^{\leftarrow},\; 0,\; \sqrt{\tfrac13}\boldsymbol{\mathcal{Y}}_{132}^{\leftarrow},\; \sqrt{\tfrac23}\boldsymbol{\mathcal{Y}}_{132}^{\leftarrow}\Big),
   $$
   $$
   \boldsymbol{\mathcal{Y}}^{I=3/2;S\dagger} = \Big(\sqrt{\tfrac12}\boldsymbol{\mathcal{Y}}_{312}^{\leftarrow},\; 0,\; -\sqrt{\tfrac16}\boldsymbol{\mathcal{Y}}_{132}^{\leftarrow},\; -\sqrt{\tfrac56}\boldsymbol{\mathcal{Y}}_{132}^{\leftarrow}\Big), \qquad
   \boldsymbol{\mathcal{Y}}^{I=3/2;A\dagger} = \Big(0,\; \sqrt{\tfrac12}\boldsymbol{\mathcal{Y}}_{312}^{\leftarrow},\; -\sqrt{\tfrac56}\boldsymbol{\mathcal{Y}}_{132}^{\leftarrow},\; \sqrt{\tfrac16}\boldsymbol{\mathcal{Y}}_{132}^{\leftarrow}\Big),
   $$
   (with slot order matching $\bm v_{\rm iso10}$, where $\boldsymbol{\mathcal{Y}}_{\bm\sigma, p\ell m}\circ g = \frac{1}{\sqrt{4\pi}}\int d\Omega_{a^\star}\, Y^*_{\ell m}(\hat{\bm a}^\star) g(\{\bm p\})|_{p_{\sigma(1)}=p, p_{\sigma(2)}=a, p_{\sigma(3)}=b}$, and $\boldsymbol{\mathcal{Y}}_2$ defined with the same $1/\sqrt{4\pi}$ factor, paired with $\boldsymbol{\mathcal{X}}_2$ carrying $\sqrt{4\pi}$ so that $\boldsymbol{\mathcal{X}}_2\circ\boldsymbol{\mathcal{Y}}_2 = \mathbf{1}$ and $\boldsymbol{\mathcal{X}}^{I;x}\circ\boldsymbol{\mathcal{Y}}^{I;y,\dagger} = 3\delta_{xy}$):
   $$
   \widetilde{\mathcal{K}}_{23}^I = \sum_{x \in \{S,A\}} \boldsymbol{\mathcal{Y}}_2 \circ \mathcal{K}_{23;\,m_s',m_s}^{I;x}(\{k\}, \{p\}) \circ \boldsymbol{\mathcal{Y}}^{I;x,\dagger}, \qquad
   \widetilde{\mathcal{K}}_{32}^I = (\widetilde{\mathcal{K}}_{23}^I)^\dagger, \qquad
   \widetilde{\mathcal{K}}_{33}^I = \sum_{x,y\in\{S,A\}} \boldsymbol{\mathcal{Y}}^{I;x} \circ \mathcal{K}_{33;\,m_s',m_s}^{I;x,y}(\{p'\}, \{p\}) \circ \boldsymbol{\mathcal{Y}}^{I;y,\dagger}. \tag{5.9}
   $$
   Here the nucleon spins $m_s', m_s$ are evaluated in the lab frame directly from $\bar u(\bm p_N', m_s')\,\Gamma(\{k\}, \{p\})\,u(\bm p_N, m_s)$.

4. **Exact pseudo-Hermiticity below subchannel thresholds:** In the $\mathcal{Y}_{\ell m}/(q^\star)^\ell$ basis, when a pair goes subthreshold ($q^{\star 2} < 0$, so $q^\star = i|q^\star|$), $F_2$ satisfies $F_2^\dagger = \mathbb{P}_\ell F_2 \mathbb{P}_\ell$ (not $F_2^\dagger = F_2$), while $\det(\widehat{\mathbf{1}} + \widehat{\mathcal{F}}^I \widehat{\mathcal{K}}^I)$ remains strictly real (verified in `verify_fv_qc23.py` `[3]`).

### 5.3 Three Subtle Discrepancies Caught in Prior Published TeX Sources
All three were checked directly against the downloaded arXiv TeX sources:
1. **[HRS] `2509.24778` Eq. (`eq:F3`) sign typo:** writes $\widehat F_3 = \frac{\widehat F}{3} + \widehat F(1 - \widehat{\mathcal{M}}_{2,L}\widehat G)^{-1}\widehat{\mathcal{M}}_{2,L}\widehat F$ and $\widehat{\mathcal{M}}_{2,L} = (\widehat{\mathcal{K}}_{2,L}^{-1} - \widehat F)^{-1}$, whereas its own Sec. 3 (`eq:M3hatI`–`eq:DhatuuI`), [BHS] `1701.07465`, and [RS] `2609.05006` all use **plus** signs as in Eq. (5.4).
2. **[RS] `2609.05006` `eq:M23final`–`eq:M33final` and `eq:M23final3`–`eq:M33final3` $\mathcal{L}\leftrightarrow\mathcal{R}$ swap:** [RS] defines $\mathcal{L} = [\frac{1}{3}-\mathcal{M}_2\rho_H]\bar\delta - \mathcal{D}\rho_H$ (`eq:cLdef`) and $\mathcal{R} = \bar\delta[\frac{1}{3}-\rho_H\mathcal{M}_2] - \rho_H\mathcal{D}$ (`eq:cRdef`), but then writes $\mathcal{T}_{23}\mathcal{L}$, $\mathcal{R}\mathcal{T}_{32}$, and $\mathcal{R}\mathcal{T}_{33}\mathcal{L}$ in `eq:M23final`–`eq:M33final` (while writing the correct order $\widehat{\mathcal{L}}_L^{(u,)}\widehat{\mathcal{K}}\widehat{\mathcal{R}}_L^{(,u)}$ later in its own finite-volume derivation!). Exact unitarity and [BHS] `1701.07465` (`eq:M23_final`–`eq:M32_final`) require $\mathcal{T}_{23}\widehat{\mathcal{R}}$, $\widehat{\mathcal{L}}\mathcal{T}_{32}$, and $\widehat{\mathcal{L}}\mathcal{T}_{33}\widehat{\mathcal{R}}$ (Sec. 6). In our numerical test (`verify_cutoffs_and_unitarity.py` `[4]`), swapping $\widehat{\mathcal{L}}\leftrightarrow\widehat{\mathcal{R}}$ breaks coupled unitarity from $2.04\times 10^{-13}$ to $3.26\times 10^{-4}$ ($\times 1.6\times 10^9$).
3. **[RS] `2609.05006` `eq:X2def` $\sqrt{4\pi}$ normalization & [HRS] `2509.24778` App. D Wigner sign:** [RS] drops $\sqrt{4\pi}$ in $\boldsymbol{\mathcal{X}}_2$ while keeping $1/\sqrt{4\pi}$ in $\boldsymbol{\mathcal{Y}}_2$; keeping $1/\sqrt{4\pi}$ in $\boldsymbol{\mathcal{Y}}_2, \boldsymbol{\mathcal{Y}}^{I;x}$ and $\sqrt{4\pi}$ in $\boldsymbol{\mathcal{X}}_2, \boldsymbol{\mathcal{X}}^{I;x}$ restores $\boldsymbol{\mathcal{X}}_2\circ\boldsymbol{\mathcal{Y}}_2 = \mathbf{1}$ and $\boldsymbol{\mathcal{X}}^{I;x}\circ\boldsymbol{\mathcal{Y}}^{I;y,\dagger} = 3\delta_{xy}$. In [HRS] App. D (`eq:DtoD0`, Table 2), our Dirac-representation spinor boost convention gives $D^{(0)}(\bm p)$ equal to [HRS] Table 2 with $I_4, I_5 \to -I_4, -I_5$ (max err $1.57\times 10^{-12}$).

---

## 6. Nested Integral Equations and Physical Amplitudes

Taking $L \to \infty$ with the standard $i\epsilon$ prescription replaces $F_2^{(N\pi)} \to \rho_2 = -i q_2^\star/(8\pi E^\star)\,\mathbf{1}$, $\widehat F^I \to \widehat\rho_H^I(\bm p)\bar\delta(\bm p - \bm k)$, and $\widehat G^{H,I} \to \widehat G_\infty^{H,I}(\bm p, \bm k)$, where $\bar\delta(\bm p - \bm k) = 2\omega_X(\bm p)(2\pi)^3\delta^3(\bm p - \bm k)$ and $\int_r \equiv \int\frac{d^3 r}{(2\pi)^3 2\omega_Y(\bm r)}$ (with $X, Y$ matching the spectator flavor index of the matrix block), and
$$
\rho_{H,X}(\bm p) = \frac{H_X(\bm p)}{8\pi\sqrt{\sigma_X(\bm p)}}\times\begin{cases} -i q_X^\star(\bm p), & \sigma_X(\bm p) \ge \sigma_X^{\rm th}, \\ |q_X^\star(\bm p)|, & \sigma_X(\bm p) < \sigma_X^{\rm th}. \end{cases}
$$
First solve the infinite-volume pairwise ladder equation for $\widehat{\mathcal{D}}^I(\bm p, \bm k)$ (with $\widehat{\mathcal{M}}_2^I(\bm p) = [(\widehat{\mathcal{K}}_2^I(\bm p))^{-1} + \widehat\rho_{\rm tot}^I(\bm p)]^{-1}$, where $\widehat\rho_{\rm tot}^I$ equals $\rho_{H,X}$ with $H_X \to 1$ below threshold):
$$
\widehat{\mathcal{D}}^I(\bm p, \bm k) = -\widehat{\mathcal{M}}_2^I(\bm p)\,\widehat G_\infty^{H,I}(\bm p, \bm k)\,\widehat{\mathcal{M}}_2^I(\bm k) - \int_r \widehat{\mathcal{M}}_2^I(\bm p)\,\widehat G_\infty^{H,I}(\bm p, \bm r)\,\widehat{\mathcal{D}}^I(\bm r, \bm k). \tag{6.1}
$$
Define the left and right decoration operators (satisfying $\widehat F_{3,\infty}^I = \widehat\rho_H^I \widehat{\mathcal{L}}^I = \widehat{\mathcal{R}}^I \widehat\rho_H^I$):
$$
\widehat{\mathcal{L}}^I(\bm p, \bm k) = \Big[\tfrac{1}{3}\mathbf{1} - \widehat{\mathcal{M}}_2^I(\bm p)\widehat\rho_H^I(\bm p)\Big]\bar\delta(\bm p - \bm k) - \widehat{\mathcal{D}}^I(\bm p, \bm k)\widehat\rho_H^I(\bm k),
$$
$$
\widehat{\mathcal{R}}^I(\bm p, \bm k) = \bar\delta(\bm p - \bm k)\Big[\tfrac{1}{3}\mathbf{1} - \widehat\rho_H^I(\bm k)\widehat{\mathcal{M}}_2^I(\bm k)\Big] - \widehat\rho_H^I(\bm p)\widehat{\mathcal{D}}^I(\bm p, \bm k). \tag{6.2}
$$
Next solve the nested equations for the intermediate amplitudes $\mathcal{T}_{33}^I, \mathcal{T}_{23}^I, \mathcal{T}_{32}^I, \mathcal{T}_{22}^I$ (suppressing $I$ and matrix-multiplication indices $\{\ell, m, m_s, \text{flavor}\}$):
$$
\widehat{\mathcal{V}}(\bm p, \bm k) = \widetilde{\mathcal{K}}_{33}(\bm p, \bm k) - \widetilde{\mathcal{K}}_{32}(\bm p)\,\rho_2\big(\mathbf{1} + \mathcal{K}_{22}^{N\pi}\rho_2\big)^{-1}\widetilde{\mathcal{K}}_{23}(\bm k), \tag{6.3a}
$$
$$
\mathcal{T}_{33}(\bm p, \bm k) = \widehat{\mathcal{V}}(\bm p, \bm k) - \int_r\int_s \widehat{\mathcal{V}}(\bm p, \bm r)\,\widehat\rho_H(\bm r)\widehat{\mathcal{L}}(\bm r, \bm s)\,\mathcal{T}_{33}(\bm s, \bm k), \tag{6.3b}
$$
$$
\mathcal{T}_{23}(\bm k) = \big(\mathbf{1} + \mathcal{K}_{22}^{N\pi}\rho_2\big)^{-1}\!\left[\widetilde{\mathcal{K}}_{23}(\bm k) - \int_r\int_s \widetilde{\mathcal{K}}_{23}(\bm r)\,\widehat\rho_H(\bm r)\widehat{\mathcal{L}}(\bm r, \bm s)\,\mathcal{T}_{33}(\bm s, \bm k)\right], \tag{6.3c}
$$
$$
\mathcal{T}_{32}(\bm p) = \left[\widetilde{\mathcal{K}}_{32}(\bm p) - \int_r\int_s \mathcal{T}_{33}(\bm p, \bm s)\,\widehat{\mathcal{R}}(\bm s, \bm r)\widehat\rho_H(\bm r)\,\widetilde{\mathcal{K}}_{32}(\bm r)\right]\!\big(\mathbf{1} + \rho_2\mathcal{K}_{22}^{N\pi}\big)^{-1}, \tag{6.3d}
$$
$$
\mathcal{T}_{22} = \big(\mathbf{1} + \mathcal{K}_{22}^{N\pi}\rho_2\big)^{-1}\!\left[\mathcal{K}_{22}^{N\pi} - \int_r\int_s \widetilde{\mathcal{K}}_{23}(\bm r)\,\widehat\rho_H(\bm r)\widehat{\mathcal{L}}(\bm r, \bm s)\,\mathcal{T}_{32}(\bm s)\right]. \tag{6.3e}
$$
Finally, convert to on-shell momenta and sum over spectators (with $\widehat{\boldsymbol{\mathcal{X}}}_3^{I\dagger}$ acting on the right with $\widehat{\mathcal{R}}$, and $\widehat{\boldsymbol{\mathcal{X}}}_3^I$ acting on the left with $\widehat{\mathcal{L}}$; lab-frame nucleon spin $m_s$ can be rotated to the total CMF spin via $\boldsymbol{\mathcal{D}}^{(1/2)}(\bm k_1, \bm P)$):
$$
\mathcal{M}_{22}^I = \boldsymbol{\mathcal{X}}_2 \circ \mathcal{T}_{22} \circ \boldsymbol{\mathcal{X}}_2^\dagger, \qquad
\mathcal{M}_{23}^I = \boldsymbol{\mathcal{X}}_2 \circ \int_r \mathcal{T}_{23}(\bm r)\widehat{\mathcal{R}}(\bm r, \bm k) \circ \widehat{\boldsymbol{\mathcal{X}}}_3^{I\dagger}, \tag{6.4a}
$$
$$
\mathcal{M}_{32}^I = \widehat{\boldsymbol{\mathcal{X}}}_3^I \circ \int_r \widehat{\mathcal{L}}(\bm p, \bm r)\mathcal{T}_{32}(\bm r) \circ \boldsymbol{\mathcal{X}}_2^\dagger, \qquad
\mathcal{M}_{33}^I = \widehat{\boldsymbol{\mathcal{X}}}_3^I \circ \widehat{\mathcal{D}}^I \circ \widehat{\boldsymbol{\mathcal{X}}}_3^{I\dagger} + \widehat{\boldsymbol{\mathcal{X}}}_3^I \circ \int_r\int_s \widehat{\mathcal{L}}(\bm p, \bm r)\mathcal{T}_{33}(\bm r, \bm s)\widehat{\mathcal{R}}(\bm s, \bm k) \circ \widehat{\boldsymbol{\mathcal{X}}}_3^{I\dagger}. \tag{6.4b}
$$
**Exact algebraic equivalence** between Eqs. (6.3a–e) and the block inverse $\widehat{\mathcal{K}}^I(\widehat{\mathbf{1}} + \widehat{\mathcal{F}}_\infty^I\widehat{\mathcal{K}}^I)^{-1}$ holds to $4.09\times 10^{-13}$ (`verify_cutoffs_and_unitarity.py` `[3]`).

**Overlap-window consistency constraint ($E_{\min} < E^\star < M_N + 2M_\pi$):** In this window the physical $N\pi\to N\pi$ amplitude is purely elastic, $\mathcal{M}_{22}^I = \mathcal{M}_2^{N\pi, I} = [(\mathcal{K}_2^{N\pi, I})^{-1} + \rho_2]^{-1}$, so Eq. (6.3e) enforces the exact nonlinear relation
$$
\mathcal{K}_2^{N\pi, I} = \mathcal{K}_{22}^{N\pi, I} - \int_r\int_s \widetilde{\mathcal{K}}_{23}^I(\bm r)\,\widehat\rho_H^I(\bm r)\widehat{\mathcal{L}}^I(\bm r, \bm s)\,\big(\mathbf{1} + \mathcal{T}_{33}^I\widehat\rho_H^I\widehat{\mathcal{L}}^I\big)^{-1}\widetilde{\mathcal{K}}_{32}^I(\bm s) \tag{6.5}
$$
(equivalently $\mathcal{T}_{22} = [(\mathcal{K}_2^{N\pi,I})^{-1} + \rho_2]^{-1}$). Unlike the anomaly-suppressed WZW system in [RS] (`2609.05006`), $N\pi\leftrightarrow N\pi\pi$ is $\mathcal{O}(1)$ strong-interaction dynamics, so $\mathcal{K}_{22}^{N\pi,I} \approx \mathcal{K}_2^{N\pi,I}$ must **not** be assumed.

**Identical-pion phase-space check:** For $I = 1/2$, $\widetilde{\mathcal{K}}_2 = 0$, $\widehat G_\infty^H = 0$, and constant $\mathcal{K}_{23}^{1/2;S} = c_S$, the optical theorem gives
$$
\mathrm{Im}\!\big(-\widetilde{\mathcal{K}}_{23}^{1/2}\widehat F_{3,\infty}^{1/2}\widetilde{\mathcal{K}}_{32}^{1/2}\big) = \frac{1}{3}\left(\frac{1}{2} + \frac{2}{3} + \frac{1}{3}\right)\Phi_3 c_S^2 = \frac{1}{2}\Phi_3 c_S^2,
$$
reproducing the exact identical-pion symmetry factor $1/2$!

---

## 7. Threshold Expansion of $\mathcal{K}_{23}^{I;S/A}$ (Symmetries: $P$, $PT$, Hermiticity)

Let $N(k_1)\pi(k_2) \leftarrow \pi(p_1)\pi(p_2)N(p_3)$. Because there is one extra pseudoscalar pion on the right, parity requires $\bar u(-k_1) G(k^P, p^P) u(-p_3) = -\bar u(k_1) G(k, p) u(p_3)$, Hermiticity enforces $\mathcal{K}_{32} = \mathcal{K}_{23}^\dagger$, and $PT$ (with $T = -\gamma^1\gamma^3$ in the Dirac rep, $T u(\bm p, m_s)^* = (-1)^{1/2-m_s} u(-\bm p, -m_s)$) requires $[\mathcal{K}_{23}]_{m_s', m_s} = (-1)^{1 - m_s' - m_s}[\mathcal{K}_{23}]_{-m_s', -m_s}^*$. The leading allowed operators (all verified for $P = -1$, $PT = +1$, and $p_1 \leftrightarrow p_2$ symmetry/antisymmetry in `verify_algebra_and_spin.py` `[3]`) are:
- **Symmetric ($\mathcal{K}_{23}^{I;S}$, $p_1\leftrightarrow p_2$ even):** $i\gamma_5$ (`herm=+1`), $i\not k_2\gamma_5$ (`herm=-1`), $i\gamma_5\,[k_2\cdot(p_1+p_2)]$, etc. (Note $\not P\gamma_5$ reduces via the Dirac equation to $\gamma_5$ and $\not k_2\gamma_5$.)
- **Antisymmetric ($\mathcal{K}_{23}^{I;A}$, $p_1\leftrightarrow p_2$ odd):** $i(\not p_1 - \not p_2)\gamma_5$, $\sigma^{\mu\nu}\gamma_5\,k_{2,\mu}(p_1 - p_2)_\nu$ (`herm=-1`), etc.

For the leading constant term $\mathcal{K}_{23}^{(0),S} = c_S\,\bar u(k_1, m_s')\,i\gamma_5\,u(p_3, m_s)$, in the total CMF with nucleon spectator $\bm p_3 = \bm p$ (and $\ell = 0$ for $\pi\pi$), the exact partial-wave projection onto $N\pi$ angular momentum $(\ell_2, m_2)$ is
$$
\big[\mathcal{K}_{23}^{(0),S}\big]_{\ell_2 m_2;\,\bm p, 0, 0} = c_S\, i\sqrt{(\omega_{k_1} + M_N)(\omega_p + M_N)}\times\begin{cases} \dfrac{\bm\sigma\cdot\bm p}{\omega_p + M_N}, & (\ell_2, m_2) = (0, 0)\;[S_{11}], \\[6pt] -\dfrac{k_{\rm cm}}{\sqrt{3}(\omega_{k_1}+M_N)}\,\bm\sigma_{(m_2)}, & \ell_2 = 1\;[P_{11}], \end{cases}
$$
where $\bm\sigma_{(-1)} = (\sigma_x+i\sigma_y)/\sqrt{2}$, $\bm\sigma_{(0)} = \sigma_z$, $\bm\sigma_{(+1)} = -(\sigma_x-i\sigma_y)/\sqrt{2}$ (verified numerically to $2.05\times 10^{-15}$). Notice the exact parity selection rule: at $N\pi\pi$ threshold ($\bm p = \bm 0$, $J^P = 1/2^+$), the $S_{11}$ ($1/2^-$) coupling vanishes identically while $P_{11}$ ($1/2^+$, Roper channel) is nonzero!

---

## 8. Limitations and Weakest Steps

1. **Higher-loop subthreshold Landau cuts:** While we proved that $H_\pi^{\rm mod}$ removes the [HRS] App. B $M_{12} = M_N + 2M_\pi$ cut and that all 10 tree-level $2\to 3$ partitions are pole-free on the support of $H_3^{(N\pi\pi)}$, we have **not** performed an exhaustive all-loop Landau-equation (e.g. SOFIA) classification of higher-loop $2\to 3$ and $I=1/2$ $3\to 3$ subthreshold diagrams. (This limitation is shared by the published $I=5/2$ formalism [HRS].)
2. **Near-threshold gap narrowing and $J(z)$ non-analyticity:** As $E^\star \to M_N + 3M_\pi$, the gap $(M_N+M_\pi)^2 - \sigma_\pi^{\rm min,mod}(E^\star)$ narrows to $\sim 0.34\,M_\pi^2$ at physical masses ($\sim 0.44\,M_\pi^2$ at $M_\pi/M_N = 0.2$), and $J(z)$ is non-analytic at $z = 1$ (same caveat as [HRS] App. B.4), which can enhance the prefactor of $\mathcal{O}(e^{-\Delta L})$ finite-volume effects immediately below $M_N + 3M_\pi$. Moreover, for formal $C^\infty$ smoothness in $E^\star$ with $\epsilon_H > 0$, one should replace $\max(M_N^2+2M_\pi^2, \sigma_\pi^{\rm landau}(E^\star))$ with a smooth upper envelope and choose safety margin $\delta_s > \epsilon_H$.
3. **Numerical integral-equation tests vs. continuum OPE solver:** Our unitarity tests verify coupled $2+3$ unitarity (with spin-$1/2$, Wigner rotations, $I=1/2, 3/2$, and $G_{\rm PV} \ne 0$) on a discrete matrix model with real $G_{\rm PV}$, and our quadrature convergence table uses a smooth $s$-wave OPE-like kernel. Implementing a full continuum momentum-space solver with singular $i\epsilon$ OPE pole contour deformation and full spin-$1/2$ Wigner rotations remains future numerical work.
4. **Partial-wave truncation and heavy-$M_\pi$ stable $\Delta$:** Finite-$\ell_{\max}$ truncation of $D(\bm p)$ violates exact unitarity slightly (Table 1 below; error drops to $1.6\times 10^{-14}$ by $\ell_{\max} = 4$ on the $\ell^\star \le 1$ subspace). If $M_\pi$ is raised until $M_\Delta < M_N + M_\pi$, $H_\pi^{\rm mod}$ could suppress the subthreshold $\Delta$ pole near $E^\star \to M_N + 3M_\pi$.

---

## 9. Verification Results and Convergence Tables

All checks are implemented in three single-core Python scripts in `submission/PC-003389/` and reproduce JSON outputs `verify_part{1,2,3}_results.json`:

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  TMPDIR=./.tmp/PC-003389 bash -c '
  python3 submission/PC-003389/verify_algebra_and_spin.py &&
  python3 submission/PC-003389/verify_cutoffs_and_unitarity.py &&
  python3 submission/PC-003389/verify_fv_qc23.py'
```

*(Total wall time: ~48 s on 1 CPU core, <300 MB RAM.)*

### 9.1 Part 1 — Isospin, Dirac Renormalization, Wigner Rotations, and Operators (`verify_part1_results.json`)
- **Isospin algebra (SymPy):** `C2`, `C10`, `C12` orthogonal; `F`, `G` (with non-commuting symbolic `P_e, P_o, P_l`), and `K2_L` block-diagonal across $I = 5/2, 3/2, 1/2$; $\boldsymbol{\mathcal{X}}^{I;x}\circ\boldsymbol{\mathcal{Y}}^{I;y,\dagger} = 3\delta_{xy}$; $\frac{1}{3}\sum_i |Y_i^{1/2;S}|^2 = 1/2$; $\mathcal{K}_{23}^{5/2} = 0$.
- **Dirac double-pole cancellation (SymPy):** $\sigma_+(W)$ double zero at $W = M_N$ ($c_2 = 4M^3 a_2 + 4M^3 b_2 + 2M a_1 - a_0/(2M)$); $4\times 4$ $(\not p + M)\Sigma(\not p + M)$ divisible by $(p^2 - M^2)^2$ (exact remainder $0$); $n=2$ chain divisible by $(p^2 - M^2)^3$ (exact remainder $0$); free Dirac propagator partial fraction exact with zero instantaneous term.
- **Wigner rotations & threshold operators:** max spinor error $1.49\times 10^{-14}$; max bilinear relative error $2.47\times 10^{-13}$; [HRS] Table 2 ($I_4, I_5 \to -I_4, -I_5$) max error $1.57\times 10^{-12}$; $\mathcal{K}_{23}(i\gamma_5)$ projection max error $2.05\times 10^{-15}$; $s$-channel nucleon-pole residue in $S_{11} = 2.44\times 10^{-19}$ vs. $P_{11} = 3.224\times 10^{-2}$.

**Table 1: Convergence of $D^{(0)}(\bm p)$ unitarity ($\|\overline D^{(0)} D^{(0)} - \mathbf{1}\|_\infty$) on the $\ell^\star \le 1$ subspace (extra sizes $\ell_{\max}=5, 6$ beyond $\ell_{\max}=4$):**

| $\ell_{\max}$ | Error on $\ell^\star \le 1$ | Error on full truncated matrix |
|---:|---:|---:|
| 1 | $4.017\times 10^{-4}$ | $4.017\times 10^{-4}$ |
| 2 | $3.168\times 10^{-8}$ | $4.303\times 10^{-4}$ |
| 3 | $8.392\times 10^{-12}$ | $4.462\times 10^{-4}$ |
| 4 | $1.577\times 10^{-14}$ | $4.564\times 10^{-4}$ |
| 5 | $1.865\times 10^{-14}$ | $4.634\times 10^{-4}$ |
| 6 | $1.865\times 10^{-14}$ | $4.685\times 10^{-4}$ |

### 9.2 Part 2 — Cutoffs, Unitarity, Limits, and Integral-Equation Convergence (`verify_part2_results.json`)
- **Asymmetric-to-symmetric algebraic equivalence:** `err_M` $= 2.75\times 10^{-14}$, `err_det` $= 9.41\times 10^{-14}$, nested $\mathcal{T}_{ij}$ vs. direct $\mathcal{K}(\mathbf{1}+\mathcal{F}\mathcal{K})^{-1}$ `err_T` $= 4.09\times 10^{-13}$.
- **Coupled $2+3$ unitarity (spin-$1/2$, Wigner rotations, $I=1/2$ & $3/2$, $G_{\rm PV}\ne 0$):**

| Case | `rel_err_T_unit` | `rel_err_M22_opt` | `rel_err_D23_unit` | `rel_err_A_unit` | `err_A_unit` (abs) | `err_elastic` |
|---|---:|---:|---:|---:|---:|---:|
| $I=1/2$ (correct $\mathcal{L}/\mathcal{R}$) | $1.55\times 10^{-15}$ | $4.46\times 10^{-16}$ | $5.70\times 10^{-12}$ | $3.19\times 10^{-15}$ | $2.04\times 10^{-13}$ | $2.06\times 10^{-4}$ |
| $I=3/2$ (correct $\mathcal{L}/\mathcal{R}$) | $6.67\times 10^{-16}$ | $2.29\times 10^{-16}$ | $9.95\times 10^{-12}$ | $9.65\times 10^{-16}$ | $6.19\times 10^{-14}$ | $2.22\times 10^{-4}$ |
| $I=1/2$ **swapped $\mathcal{L}\leftrightarrow\mathcal{R}$** | $1.11\times 10^{-15}$ | $3.33\times 10^{-16}$ | $5.72\times 10^{-12}$ | **$5.09\times 10^{-6}$** | **$3.26\times 10^{-4}$** | $2.15\times 10^{-4}$ |
| $K_{23}\to 0$ (decoupled) | $2.27\times 10^{-16}$ | $2.29\times 10^{-16}$ | $8.74\times 10^{-12}$ | $2.74\times 10^{-15}$ | $1.75\times 10^{-13}$ | $1.00\times 10^{-14}$ |
| $H_3\to 0$ (below $E_{\min}$) | $2.27\times 10^{-16}$ | $2.29\times 10^{-16}$ | *(rhs$=0$; abs $4.4\times 10^{-11}$)* | $7.57\times 10^{-13}$ | $4.85\times 10^{-11}$ | $1.00\times 10^{-14}$ |
| $K_2\to 0$ (no 2-body) | $1.33\times 10^{-15}$ | $4.49\times 10^{-16}$ | $0.0$ | $1.33\times 10^{-15}$ | $8.53\times 10^{-14}$ | $2.26\times 10^{-4}$ |

*(In the $I=1/2$ row, `err_elastic` $= |M_{22} - M_{2,\rm el}| = 2.06\times 10^{-4} \ne 0$ confirms $\mathcal{K}_{22}\ne\mathcal{K}_2$ whenever $\mathcal{K}_{23}, H_3 \ne 0$, versus $1.00\times 10^{-14}$ when either vanishes. The identical-pion factor evaluates to $0.500000000000000$.)*

**Table 2: Quadrature convergence of the coupled $2+3$ integral equation ($s$-wave, smooth OPE-like $G_\infty \ne 0$, exact optical-theorem check at every $N_r$; extra size $N_r = 32$ beyond $N_r = 24$):**

| $N_r$ | $\mathrm{Re}\,T_{22}$ | $\mathrm{Im}\,T_{22}$ | Unitarity err | $|T_{22}(N_r) - T_{22}(32)|$ |
|---:|---:|---:|---:|---:|
| 6 | $+45.8338060605$ | $+24.7828563298$ | $7.11\times 10^{-15}$ | $9.64\times 10^{-8}$ |
| 10 | $+45.8338060026$ | $+24.7828562616$ | $7.11\times 10^{-15}$ | $3.17\times 10^{-8}$ |
| 14 | $+45.8338059799$ | $+24.7828562617$ | $1.42\times 10^{-14}$ | $1.93\times 10^{-8}$ |
| 18 | $+45.8338059731$ | $+24.7828562666$ | $1.42\times 10^{-14}$ | $1.49\times 10^{-8}$ |
| 24 | $+45.8338059709$ | $+24.7828562828$ | $2.13\times 10^{-14}$ | $6.77\times 10^{-9}$ |
| 32 | $+45.8338059774$ | $+24.7828562809$ | $1.42\times 10^{-14}$ | $0.0$ |

### 9.3 Part 3 — Finite-Volume Spectra and Convergence (`verify_part3_results.json`)

**Table 3: UV-cutoff convergence of $F_2^{(N\pi)}$ (`alpha` in GeV$^{-2}$, auto-sized `n_max`, GL=160; extra size $\alpha = 0.80$ beyond $\alpha = 1.50$):**

| $\alpha$ [GeV$^{-2}$] | $n_{\max}$ | $F_{00}$ | $F_{10}$ | $F_{11}$ | $F_{00,10}$ | Max diff vs. $\alpha=0.80$ |
|---:|---:|---:|---:|---:|---:|---:|
| 12.00 | 8 | $+0.0031676210$ | $+0.0138399464$ | $-0.0021743769$ | $-0.0074320455$ | $1.04\times 10^{-5}$ |
| 6.00 | 11 | $+0.0031673161$ | $+0.0138298019$ | $-0.0021639598$ | $-0.0074322991$ | $3.10\times 10^{-8}$ |
| 3.00 | 14 | $+0.0031673151$ | $+0.0138298325$ | $-0.0021639438$ | $-0.0074322950$ | $2.88\times 10^{-10}$ |
| 1.50 | 19 | $+0.0031673151$ | $+0.0138298328$ | $-0.0021639436$ | $-0.0074322950$ | $1.61\times 10^{-11}$ |
| 0.80 | 25 | $+0.0031673151$ | $+0.0138298328$ | $-0.0021639436$ | $-0.0074322950$ | $0.0$ |

**Table 4: Moving-frame $\bm P = (0,0,1)\frac{2\pi}{L}$ $N\pi$ `QC2` ($G_2, \mu = +3/2$): lab-frame spin + Wigner rotations vs. exact CMF-spin Lüscher `QC2` ($E_{\rm cmf} = 1.6331631431\text{ GeV}$):**

| $\ell_{\max}$ | $E_{\rm lab}$ [GeV] | $|E_{\rm lab} - E_{\rm cmf}|$ [GeV] |
|---:|---:|---:|
| 1 | 1.6331614239 | $1.719\times 10^{-6}$ |
| 2 | 1.6331635072 | $3.641\times 10^{-7}$ |
| 3 | 1.6331631360 | $7.068\times 10^{-9}$ |
| 4 | 1.6331631430 | $4.022\times 10^{-11}$ |

- **HRS $I = 5/2$ benchmark ($M_N = 1.1\text{ GeV}, M_\pi = 0.3\text{ GeV}, M_\pi L = 5.0, K_0 = 0$):** lowest interacting level $E = 1.7230\text{ GeV}$ (non-interacting $N\pi\pi = 1.7000\text{ GeV}$, repulsive shift $+23.0\text{ MeV}$, 1 MeV fine-grid resolution).
- **Below-$E_{\min}$ reduction:** at $E = 1.45\text{ GeV} < E_{\min} = 1.4790\text{ GeV}$, $\max|\widehat F| = \max|\widehat G^H| = 0.0$ identically (`QC2+3` reduces to `QC2`).

**Table 5: Coupled $I=1/2$ $G_{1g}$ ($\bm P = \bm 0$, $M_\pi L = 5.0$, $M_N = 1.1\text{ GeV}, M_\pi = 0.3\text{ GeV}$) avoided crossing using $\mathcal{K}_{23}^{(0),S} = c_{23}\,\bar u i\gamma_5 u$ (with $c_{33} = 0$, decoupled $N\pi\pi$ Kramers doublet at $E_3^{\rm dec} = 1.65566\text{ GeV}$, $P_{11}$ tuned to $k_{\rm shift} = -46.383$ so $E_2^{\rm dec} = E_3^{\rm dec}$):**

| $c_{23}$ [GeV$^{-2}$] | Lower level [GeV] | Upper level [GeV] | Splitting [MeV] |
|---:|---:|---:|---:|
| 0 | 1.65566 | 1.65566 | 0.00 |
| 1000 | 1.65483 | 1.65652 | 1.69 |
| 2000 | 1.65400 | 1.65739 | 3.38 |
| 4000 | 1.65241 | 1.65919 | 6.78 |
| 6000 | 1.65086 | 1.66108 | 10.22 |

*(Splitting scales nearly linearly with $c_{23}$, matching the degenerate two-channel avoided-crossing law $\Delta E \propto |c_{23}|$.)*

---

## References (All Opened Directly)

1. R. A. Briceño, M. T. Hansen, and S. R. Sharpe, *Relating the finite-volume spectrum and the two- and three-particle $S$ matrix for relativistic systems of identical scalar particles*, Phys. Rev. D 95, 074510 (2017) [arXiv:1701.07465]. *(Full TeX source read.)*
2. D. Severt, M. Mai, and U.-G. Meißner, *Particle-dimer approach for the Roper resonance in a finite volume*, JHEP 04 (2023) 100 [arXiv:2212.02171]. *(Abstract and summary read.)*
3. F. Romero-López, *Three-hadron dynamics from lattice QCD*, PoS (CD2024) 007 [arXiv:2504.00586]. *(Abstract opened.)*
4. M. T. Hansen, F. Romero-López, and S. R. Sharpe, *Finite-volume formalism for $N\pi\pi$ at maximal isospin*, JHEP 02 (2026) 221 [arXiv:2509.24778v2]. *(Full TeX source read.)*
5. S. R. Sharpe, *Three-particle scattering amplitudes from lattice QCD*, PoS LATTICE2025 021 [arXiv:2601.04147v2]. *(Full TeX source read.)*
6. F. Romero-López and S. R. Sharpe, *Accessing the Wess-Zumino-Witten term using Lattice QCD*, arXiv:2609.05006 (Sep 2026). *(Full TeX source read.)*
7. J. Wu, M. Döring, and M. Mai, *Three-body dynamics of the Roper resonance*, arXiv:2611.17139 (Nov 2026). *(Abstract and conclusion read.)*
