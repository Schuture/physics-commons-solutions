# PC-003280: Line-Gapped Non-Hermitian Spectral-Localizer Markers for Additional Internal and Crystalline Symmetries

## 1. Summary

We address the open problem posed by Cerjan and Loring (*APL Photonics* **9**, 111102, 2024, Sec. V.D; `arXiv:2411.03515`): constructing real-space spectral-localizer markers for line-gapped non-Hermitian systems with internal and crystalline symmetries. The constructions are given for the line-gapped $\text{AZ}$ and $\text{AZ}^\dagger$ classes in $d=1,2,3$ listed in Table 5.2. The same construction applies to added sublattice or pseudo-Hermitian symmetries, for which only the listed cases are worked out. The crystalline part covers order-2 symmetries reversing a coordinate and 2D $C_n$ rotations, not general point groups.

1. **Theorem 1 (Hermitian part of the matrix sign function).** For any finite-dimensional matrix $L$ with a real-part line gap, including non-normal and defective ones, $S = \operatorname{sgn}_{\mathbb{R}}(L)$ decomposes as $S = S_H + i S_A$ with $S_H^2 = I + S_A^2 \ge I$ and $\{S_H, S_A\} = 0$. So $S_H$ is Hermitian with spectral gap $\ge 1$, the path $S(t) = S_H + i(1-t)S_A$ has real spectrum outside $(-1,1)$, $\operatorname{Sig}_{\mathbb{R}}(L) = \operatorname{sig}(S_H)$, and all four symmetry types (unitary, adjoint, transpose, conjugate) pass from $L$ to $S_H$. This gives $\mathbb{Z}_2$ Pfaffian and determinant markers and direct-sum markers for the classes in Table 5.2.
2. **Theorem 2 (perturbation bounds).** Line-gap stability is controlled by the resolvent gap $\mu_{\text{res}}(L) := \inf_{s\in\mathbb{R}}\sigma_{\min}(L - isI)$, not by $\min|\operatorname{Re}\operatorname{spec}(L)|$. The condition $\|\delta L\| < \mu_{\text{res}}(L)$ is sufficient, and the constant is sharp for general matrix perturbations. We also give a Lipschitz bound on $S_H$.
3. **Theorem 3 (constructions).** Four localizers: even-$d$ doubled (I), odd-$d$ single-block Hermitian for chiral symmetry (II), odd-$d$ single-block with real determinant (III), and odd-$d$ doubled (IV), with explicit marker formulas in Table 5.2.
4. **Theorem 4 (crystalline localizers).** (C1) a single-copy localizer for an order-2 symmetry $SHS=H$, $SXS=-X$, with $\mu_{\text{res}} \ge \sqrt{g_r^2 - \kappa\|[X,H]\|}$; (C2) a single-copy Hermitian localizer for $SH^\dagger S=H$, $SXS=-X$; (C3) rotation-resolved markers for 2D $C_n$ ($n=2,3,4,6$).
5. **Theorem 5 (finite volume, bulk index, interface modes).** For the single-block Constructions II and III the finite-volume gap bound is proved here with explicit constants. For Constructions I, IV and C1, and for equality with the bulk index pairings, we give proof sketches that rely on the class-A proof of Cerjan–Koekenbier–Schulz-Baldes (2023) and on the cited Hermitian index theorems.

The numerical checks in [`verify_nh_localizers.py`](./verify_nh_localizers.py) cover the classes named in Section 8. The other rows of Table 5.2 follow from the algebra and were not tested numerically.

---

## 2. Setup, Symmetry Conventions, and Dual Line-Gap Reduction

Let $\mathcal{H} = \ell^2(\mathbb{Z}^d, \mathbb{C}^L)$ with self-adjoint position operators $X_1, \dots, X_d$ and a bounded short-range non-Hermitian Hamiltonian $H$ satisfying Eq. (1) of Cerjan–Koekenbier–Schulz-Baldes (2023) (`arXiv:2303.09626`):
$$\|\langle n|H|m\rangle\| \le \frac{C}{1 + |n-m|^\alpha}, \qquad \alpha > d+2.$$
Let $\Gamma_1, \dots, \Gamma_d$ be an irreducible self-adjoint representation of $\mathrm{Cl}_d$ on $\mathbb{C}^{d'}$ ($d' = 2^{\lfloor d/2\rfloor}$), defining the dual Dirac operator $D = \sum_{j=1}^d (X_j - x_{0,j})\otimes \Gamma_j$. For even $d$, $D = \begin{pmatrix}0 & D_0^\dagger \\ D_0 & 0\end{pmatrix}$ in the grading of $\Gamma_{d+1} = \sigma_z \otimes I_{d'/2}$ (for $d=2$, $D_0 = (X - x_0) + i(Y - y_0)$); for odd $d$, $D = D^\dagger$ (for $d=1$, $D = X - x_0$; for $d=3$, $D = (X-x_0)\sigma_x + (Y-y_0)\sigma_y + (Z-z_0)\sigma_z$). We set $N := \max\{\|[D, H]\|, \|[|D|, H]\|\} < \infty$ (bounded by Lemma 2 of `arXiv:2303.09626`).

**Line gaps.** Following Kawabata–Shiozaki–Ueda–Sato (*Phys. Rev. X* **9**, 041015, 2019; `arXiv:1812.09133`, hereafter KSUS), $H$ has a **real-part line gap ($L_r$)** at $\operatorname{Re} z = E_0$ (taken $E_0 = 0$ by shifting $H \mapsto H - E_0 I$) if
$$g_r(H) \;:=\; \inf_{s \in \mathbb{R}} \|(H + i s I)^{-1}\|^{-1} \;=\; \inf_{s \in \mathbb{R}} \sigma_{\min}(H + i s I) \;>\; 0,$$
and an **imaginary-part line gap ($L_i$)** at $\operatorname{Im} z = E_0$ if $g_i(H) := \inf_{s\in\mathbb{R}}\sigma_{\min}(H - (s + i E_0)I) > 0$.

**Internal symmetries (KSUS Table I, Eqs. 10–17, real-space form).** On-site unitary operators commuting with $X_j$:
- $\text{TRS}$ ($T_+$): $T_+ H^* T_+^\dagger = H$, $T_+ T_+^* = \epsilon_T = \pm 1$ ($T_+^T = \epsilon_T T_+$);
- $\text{PHS}$ ($C_-$): $C_- H^T C_-^\dagger = -H$, $C_- C_-^* = \epsilon_C = \pm 1$ ($C_-^T = \epsilon_C C_-$);
- $\text{TRS}^\dagger$ ($C_+$): $C_+ H^T C_+^\dagger = H$, $C_+ C_+^* = \epsilon_{T^\dagger} = \pm 1$ ($C_+^T = \epsilon_{T^\dagger} C_+$);
- $\text{PHS}^\dagger$ ($T_-$): $T_- H^* T_-^\dagger = -H$, $T_- T_-^* = \epsilon_{C^\dagger} = \pm 1$ ($T_-^T = \epsilon_{C^\dagger} T_-$);
- $\text{CS}$ ($\Gamma$, pseudo-anti-Hermiticity): $\Gamma H^\dagger \Gamma^\dagger = -H$, $\Gamma = \Gamma^\dagger = \Gamma^{-1}$;
- $\text{pH}$ ($\eta$, pseudo-Hermiticity): $\eta H^\dagger \eta^\dagger = H$, $\eta = \eta^\dagger = \eta^{-1}$;
- $\text{SLS}$ ($S_{\text{sub}}$, sublattice symmetry): $S_{\text{sub}} H S_{\text{sub}}^\dagger = -H$, $S_{\text{sub}} = S_{\text{sub}}^\dagger = S_{\text{sub}}^{-1}$.

**Lemma 0 ($L_i \leftrightarrow L_r$ Duality).** *Under the bijection $H \mapsto \widetilde{H} := i H$, an imaginary-part line gap $g_i(H) > 0$ becomes an identical real-part line gap $g_r(\widetilde{H}) = g_i(H) > 0$, while internal symmetries transform bijectively as*
$$\text{TRS}(\epsilon) \leftrightarrow \text{PHS}^\dagger(\epsilon), \qquad \text{CS} \leftrightarrow \text{pH}, \qquad \text{PHS}(\epsilon),\; \text{TRS}^\dagger(\epsilon),\; \text{SLS} \text{ invariant.}$$
*Proof.* Direct substitution of $H = -i\widetilde{H}$ into each symmetry relation and $\sigma_{\min}(\widetilde{H} + isI) = \sigma_{\min}(i(H + sI)) = \sigma_{\min}(H + sI)$. $\square$

Hence every imaginary-line-gap class reduces canonically to a real-line-gap class.

---

## 3. Theorem 1: Canonical Riesz-Sign Hermitianization 

**Theorem 1.** *Let $L \in M_m(\mathbb{C})$ satisfy $\operatorname{spec}(L) \cap i\mathbb{R} = \emptyset$. Define its Riesz matrix sign function*
$$S \;=\; \operatorname{sgn}_{\mathbb{R}}(L) \;:=\; \frac{2}{\pi}\int_0^\infty (L^2 + s^2 I)^{-1} L \, ds \;=\; \lim_{R\to\infty}\frac{1}{\pi}\int_{-R}^R (L - i s I)^{-1}\,ds \;=\; 2P_+ - I, \tag{1}$$
*where $P_+$ is the Riesz projection onto the generalized eigenspaces of $L$ with $\operatorname{Re}\lambda > 0$. Decompose $S = S_H + i S_A$ into its Hermitian and skew-Hermitian parts $S_H := \frac{1}{2}(S + S^\dagger)$ and $S_A := \frac{1}{2i}(S - S^\dagger)$. Then:*
1. *(Algebraic structure & universal gap)* $S^2 = I$, $\{S_H, S_A\} = 0$, and
   $$S_H^2 \;=\; I + S_A^2 \;\ge\; I, \qquad \text{so } \operatorname{spec}(S_H) \subset (-\infty, -1] \cup [1, +\infty). \tag{2}$$
   *This holds identically even when $L$ is non-normal or defective (at exceptional points).*
2. *(Canonical real-spectrum homotopy)* *The linear path $S(t) := S_H + i(1-t)S_A$ ($t \in [0, 1]$) connects $S(0) = S$ to the gapped Hermitian operator $S(1) = S_H$ and satisfies*
   $$S(t)^2 \;=\; I + t(2-t) S_A^2 \;\ge\; I \qquad \forall t \in [0, 1]. \tag{3}$$
   *Hence $\operatorname{spec}(S(t)) \subset (-\infty, -1] \cup [1, +\infty)$ for every $t \in [0, 1]$, and the real-part signature equals the exact Hermitian signature of $S_H$:*
   $$\operatorname{Sig}_{\mathbb{R}}(L) \;=\; \operatorname{Sig}_{\mathbb{R}}(S) \;=\; \operatorname{sig}(S_H). \tag{4}$$
3. *(Universal symmetry preservation)* *For any unitary $U \in U(m)$ and sign $\eta \in \{+1, -1\}$, each of the four symmetry types of $L$ is inherited by $S$, preserved along the entire homotopy $S(t)$, and mapped to an exact Hermitian symmetry of $S_H$:*
   - *(Type I, unitary)* $U L U^\dagger = \eta L \implies U S U^\dagger = \eta S \implies U S_H U^\dagger = \eta S_H$ *and* $U S(t) U^\dagger = \eta S(t)$;
   - *(Type II, adjoint/pH)* $U L^\dagger U^\dagger = \eta L \implies U S^\dagger U^\dagger = \eta S \implies U S_H U^\dagger = \eta S_H$ *and* $U S(t)^\dagger U^\dagger = \eta S(t)$;
   - *(Type III, transpose)* $U L^T U^\dagger = \eta L \implies U S^T U^\dagger = \eta S \implies U S_H^T U^\dagger = U S_H^* U^\dagger = \eta S_H$ *and* $U S(t)^T U^\dagger = \eta S(t)$;
   - *(Type IV, conjugate/anti-unitary)* $U L^* U^\dagger = \eta L \implies U S^* U^\dagger = \eta S \implies U S_H^* U^\dagger = U S_H^T U^\dagger = \eta S_H$ *and* $U S(t)^* U^\dagger = \eta S(t)$.
4. *(Hermitian limit)* *If $L = L^\dagger$, then $S_A = 0$ and $S_H = S = L|L|^{-1}$, connected to $L$ by $(1-\tau)L + \tau L|L|^{-1}$ preserving all symmetries and spectral gap $\ge \min(\sigma_{\min}(L), 1)$.*

*Proof.*
For (1), let $L = \bigoplus_k (\lambda_k I + N_k)$ be the Jordan normal form of $L$ with $\operatorname{Re}\lambda_k \ne 0$ and $N_k$ nilpotent. By Cauchy's residue theorem, $\frac{2}{\pi}\int_0^\infty ((\lambda_k + N_k)^2 + s^2)^{-1}(\lambda_k + N_k)\,ds = \operatorname{sgn}(\operatorname{Re}\lambda_k) I$ because the integral of $(\lambda_k - is)^{-r}$ over $s\in\mathbb{R}$ vanishes for every $r \ge 2$ and equals $\pi \operatorname{sgn}(\operatorname{Re}\lambda_k)$ for $r = 1$. Hence $S = 2P_+ - I$ and $S^2 = I$, regardless of Jordan blocks. Expanding $I = S^2 = (S_H^2 - S_A^2) + i(S_H S_A + S_A S_H)$ and equating Hermitian and skew-Hermitian parts gives $S_H^2 - S_A^2 = I$ and $\{S_H, S_A\} = 0$. Since $S_A = S_A^\dagger$, $S_A^2 \ge 0$, so $S_H^2 = I + S_A^2 \ge I$.

For (2), $\{S_H, S_A\} = 0$ gives
$$S(t)^2 = S_H^2 - (1-t)^2 S_A^2 + i(1-t)\{S_H, S_A\} = I + \bigl(1 - (1-t)^2\bigr) S_A^2 = I + t(2-t) S_A^2 \ge I$$
for all $t \in [0, 1]$. Thus every eigenvalue $\mu$ of $S(t)$ satisfies $\mu^2 \in \operatorname{spec}(S(t)^2) \subset [1, \infty)$, so $\mu \in (-\infty, -1]\cup[1, \infty)$ never crosses $i\mathbb{R}$. Continuity of eigenvalues in $t$ gives $\operatorname{Sig}_{\mathbb{R}}(S) = \operatorname{Sig}_{\mathbb{R}}(S_H) = \operatorname{sig}(S_H)$, while $S = 2P_+ - I$ has eigenvalue $+1$ (resp. $-1$) with algebraic multiplicity equal to the sum of algebraic multiplicities of eigenvalues of $L$ with $\operatorname{Re}\lambda > 0$ (resp. $\operatorname{Re}\lambda < 0$), proving (4).

For (3), note that $s \in [0, \infty)$ is real in the absolutely convergent integral (1). Applying $A \mapsto U A^\# U^\dagger$ (where $\# \in \{\text{id}, \dagger, T, *\}$) under the integral sign using $(\eta L)^2 = L^2$ yields $U S^\# U^\dagger = \eta S$ in all four cases. Taking $\dagger$ of each identity gives:
- Type I: $U S^\dagger U^\dagger = \eta S^\dagger$, so $U S_H U^\dagger = \eta S_H$ and $U (iS_A) U^\dagger = \eta (iS_A)$;
- Type II: $U S U^\dagger = \eta S^\dagger$, so $U S_H U^\dagger = \frac{1}{2}(U S U^\dagger + U S^\dagger U^\dagger) = \frac{1}{2}(\eta S^\dagger + \eta S) = \eta S_H$, while $U(iS_A)^\dagger U^\dagger = \frac{1}{2}U(S^\dagger - S)U^\dagger = \frac{1}{2}(\eta S - \eta S^\dagger) = \eta (iS_A)$;
- Type III: $(U S^T U^\dagger)^\dagger = U S^* U^\dagger = \eta S^\dagger$ (since $(S^T)^\dagger = S^*$), so $U S_H^T U^\dagger = U S_H^* U^\dagger = \frac{1}{2}(U S^T U^\dagger + U S^* U^\dagger) = \eta S_H$ and $U(iS_A)^T U^\dagger = \frac{1}{2}(U S^T U^\dagger - U S^* U^\dagger) = \eta (iS_A)$;
- Type IV: $(U S^* U^\dagger)^\dagger = U S^T U^\dagger = \eta S^\dagger$, so $U S_H^* U^\dagger = U S_H^T U^\dagger = \frac{1}{2}(U S^* U^\dagger + U S^T U^\dagger) = \eta S_H$ and $U(iS_A)^* U^\dagger = \frac{1}{2}(U S^* U^\dagger - U S^T U^\dagger) = \eta(iS_A)$.

Claim (4) is immediate from spectral calculus of self-adjoint matrices. $\square$

**Remark (Why naive $\operatorname{Pf}(W^\dagger L)$ fails, while $S_H$ and $S$ succeed).** In 2D non-Hermitian Class AII ($T_+ H^* T_+^\dagger = H$, $T_+^T = -T_+$), the doubled localizer $L_\kappa^{\text{ev}}(H)$ satisfies $W L^T W^\dagger = -L$ ($W = i\sigma_y\otimes T_+$, $W^T = +W$), so $W^\dagger L$ is skew-symmetric, yet $\operatorname{Pf}(W^\dagger L) \in \mathbb{C}\setminus\{0\}$ is generally complex and has no real sign. Applying Theorem 1 yields **two** exact $\pm 1$ invariants:
1. Using $S_H$: since $W S_H^T W^\dagger = W S_H^* W^\dagger = -S_H$ and $S_H = S_H^\dagger$, the matrix $A_{\text{sk}} = i W^\dagger S_H$ is skew-symmetric ($A_{\text{sk}}^T = -A_{\text{sk}}$), invertible ($\sigma_{\min}(A_{\text{sk}}) \ge 1$), and equivalent to a real skew-symmetric matrix via the Takagi factorization $W = V V^T$ ($V^T A_{\text{sk}} V = i V^\dagger S_H V$ is real skew-symmetric), so for any reference $H_0$ in the same class, $\operatorname{Pf}(i W^\dagger S_H)/\operatorname{Pf}(i W^\dagger S_{H,0}) \in \mathbb{R}^\times$ is real and basis-independent.
2. Using $S$ directly (special to Type III): since $S^2 = I$ and $(W^\dagger S)^T = -W^\dagger S$, we have $\operatorname{Pf}(W^\dagger S)^2 = \det(W^\dagger)\det(S) = (-1)^{m/2}\det(W^\dagger)$ (a constant independent of $H$), so $\operatorname{Pf}(W^\dagger S)/\operatorname{Pf}(W^\dagger S_0) \in \{+1, -1\}$ is already $\pm 1$ without Hermitianization, and equals $\operatorname{sgn}(\operatorname{Pf}(i W^\dagger S_H)/\operatorname{Pf}(i W^\dagger S_{H,0}))$ via the skew-symmetric homotopy $W^\dagger S(t)$. By contrast, in 2D Class $\text{AII}^\dagger$ (Type IV: $W L^* W^\dagger = -L$), $W^\dagger S$ is *not* skew-symmetric, whereas $i W^\dagger S_H$ *is* strictly skew-symmetric and yields the exact $\mathbb{Z}_2$ invariant $\operatorname{sgn}(\operatorname{Pf}(i W^\dagger S_H)/\operatorname{Pf}(i W^\dagger S_{H,0}))$ (geometrically classifying $\pi_0(GL(m,\mathbb{R})/GL(m/2,\mathbb{C})) = \mathbb{Z}_2$ of the real complex structure $J = i V^\dagger S V$, since $(I + J^T J) J = J - J^T = i V^\dagger (S + S^\dagger) V = 2i V^\dagger S_H V$).

---

## 4. Theorem 2: Sharp Resolvent/Pseudospectral Perturbation Bounds

For a non-normal matrix $L$, the eigenvalue line gap $\mu_{\mathbb{R}}(L) := \min_{\lambda\in\operatorname{spec}(L)}|\operatorname{Re}\lambda|$ does **not** control perturbation stability. Instead, define the **resolvent (pseudospectral) line gap**:
$$\mu_{\text{res}}(L) \;:=\; \inf_{s \in \mathbb{R}} \sigma_{\min}(L - i s I) \;=\; \left(\sup_{s\in\mathbb{R}}\|(L - i s I)^{-1}\|\right)^{-1} \;\le\; \mu_{\mathbb{R}}(L). \tag{5}$$

**Theorem 2.** *Let $L \in M_m(\mathbb{C})$ have $\mu_0 := \mu_{\text{res}}(L) > 0$, and let $\delta L \in M_m(\mathbb{C})$.*
1. *(Sharp line-gap stability)* *If $\|\delta L\| < \mu_0$, then for every $\tau \in [0, 1]$, $L_\tau := L + \tau\delta L$ has an open line gap with*
   $$\mu_{\text{res}}(L_\tau) \;\ge\; \mu_0 - \tau\|\delta L\| \;>\; 0. \tag{6}$$
   *Consequently, $S(L_\tau)$ and $S_H(L_\tau)$ are real-analytic in $\tau\in[0,1]$, and every symmetry-protected invariant ($\operatorname{sig}$, $\operatorname{sgn}\operatorname{Pf}$, $\operatorname{sgn}\det$) of $S_H(L_\tau)$ is constant on $[0,1]$. Conversely, if $s_* \in \mathbb{R}$ attains $\sigma_{\min}(L - is_*I) = \mu_0$ with singular vectors $(u, v)$, the rank-1 perturbation $\delta L_* = -\mu_0 u v^\dagger$ has $\|\delta L_*\| = \mu_0$ and places $is_* \in \operatorname{spec}(L + \delta L_*)$ on the imaginary axis; thus $\|\delta L\| < \mu_0$ is sharp.*
2. *(Explicit Lipschitz bound)* *For any $\|\delta L\| < \mu_0$,*
   $$\|S_H(L + \delta L) - S_H(L)\| \;\le\; \|S(L + \delta L) - S(L)\| \;\le\; \frac{2}{\pi}\!\left[\frac{\|L\| + \mu_0}{\mu_0(\mu_0 - \|\delta L\|)}\,\|\delta L\| + \ln\!\left(\frac{\mu_0}{\mu_0 - \|\delta L\|}\right)\right]. \tag{7}$$
3. *(Exact Hamiltonian perturbation norm)* *Under a symmetry-preserving Hamiltonian perturbation $H \mapsto H + \delta H$, we have $\|\delta L\| = \|\delta H\|$ identically for all four internal-symmetry localizer architectures (Constructions I–IV) and for the crystalline localizers (Constructions C1–C3). In particular:*
   - *For doubled localizers (I, IV) and crystalline C1: $\|\delta H\| < \mu_{\text{res}}(L)$ guarantees invariance.*
   - *For strictly Hermitian single-block localizers (II, C2): $\mu_{\text{res}} = \sigma_{\min}(\widetilde{L}) = \min|\operatorname{spec}(\widetilde{L})|$, so $\|\delta H\| < \min|\operatorname{spec}(\widetilde{L})|$ guarantees invariance.*
   - *For single-block real-determinant localizers (III): invertibility (and hence $\operatorname{sgn}\det M$) is preserved sharply for all $\|\delta H\| < \sigma_{\min}(M)$.*

*Proof.*
(1) By Weyl's singular-value inequality, $\sigma_{\min}(L + \tau\delta L - isI) \ge \sigma_{\min}(L - isI) - \tau\|\delta L\| \ge \mu_0 - \tau\|\delta L\| > 0$ uniformly in $s \in \mathbb{R}$. Real-analyticity of $S(L_\tau)$ follows from the resolvent integral (1). For sharpness, $(L + \delta L_* - is_*I)v = \mu_0 u - \mu_0 u (v^\dagger v) = 0$.

(2) Using the resolvent identity $(L + \delta L - isI)^{-1} - (L - isI)^{-1} = -(L + \delta L - isI)^{-1}\delta L(L - isI)^{-1}$ in Eq. (1) yields
$$\|S(L + \delta L) - S(L)\| \;\le\; \frac{\|\delta L\|}{\pi} \int_{-\infty}^\infty \|(L + \delta L - isI)^{-1}\|\,\|(L - isI)^{-1}\|\,ds.$$
For $|s| \le \|L\| + \mu_0$, the integrand is bounded by $\mu_0^{-1}(\mu_0 - \delta)^{-1}$ (where $\delta := \|\delta L\|$), contributing $\frac{2(\|L\|+\mu_0)\delta}{\pi\mu_0(\mu_0 - \delta)}$. For $|s| > \|L\| + \mu_0$, Neumann series gives $\|(L - isI)^{-1}\| \le (|s| - \|L\|)^{-1}$ and $\|(L + \delta L - isI)^{-1}\| \le (|s| - \|L\| - \delta)^{-1}$; partial fractions give
$$\frac{2\delta}{\pi}\int_{\|L\|+\mu_0}^\infty \frac{ds}{(s - \|L\|)(s - \|L\| - \delta)} = \frac{2}{\pi}\left[\ln\frac{s - \|L\| - \delta}{s - \|L\|}\right]_{\|L\|+\mu_0}^\infty = \frac{2}{\pi}\ln\!\left(\frac{\mu_0}{\mu_0 - \delta}\right).$$
Summing the two contributions and noting $\|S_H(L+\delta L) - S_H(L)\| \le \frac{1}{2}(\|\Delta S\| + \|\Delta S^\dagger\|) = \|\Delta S\|$ yields (7).

(3) Immediate from block-diagonal norm $\|\operatorname{diag}(-\delta H, \delta H^\dagger)\| = \|\delta H\|$, unitary invariance $\|(-i\delta H)\Gamma\| = \|\delta H\|$, and $\|P_+\delta H P_+ - P_-\delta H^\dagger P_-\| = \max(\|P_+\delta H P_+\|, \|P_-\delta H P_-\|) = \|\delta H\|$ when $[S, \delta H] = 0$. $\square$

---

## 5. Theorem 3: Spectral-Localizer Markers for the Listed Line-Gapped Classes

### 5.1 Four Canonical Non-Hermitian Localizer Architectures

1. **Construction I (Even-$d$ Doubled Localizer + $S_H$):** For even $d$ ($d=2$: $D_0 = (X-x_0) + i(Y-y_0)$),
   $$L_{\kappa,\rho}^{\text{ev}}(H) \;=\; \pi_\rho \begin{pmatrix} -H & \kappa D_0^\dagger \\ \kappa D_0 & H^\dagger \end{pmatrix} \pi_\rho^*, \qquad S_H \;=\; \operatorname{Re}\operatorname{sgn}_{\mathbb{R}}\bigl(L_{\kappa,\rho}^{\text{ev}}(H)\bigr). \tag{8}$$
   *Induced symmetries on $L_{\kappa,\rho}^{\text{ev}}(H)$ (for $d=2$, where $D_0^T = D_0, D_0^* = D_0^\dagger$):*
   - $\text{TRS}$ ($T_+ H^* T_+^\dagger = H$): $W_T L^T W_T^\dagger = -L$ (Type III), $W_T = i\sigma_y \otimes T_+$, $W_T^T = -\epsilon_T W_T$;
   - $\text{TRS}^\dagger$ ($C_+ H^T C_+^\dagger = H$): $W_{C_+} L^* W_{C_+}^\dagger = -L$ (Type IV), $W_{C_+} = i\sigma_y \otimes C_+$, $W_{C_+}^T = -\epsilon_{T^\dagger} W_{C_+}$;
   - $\text{PHS}$ ($C_- H^T C_-^\dagger = -H$): $(\sigma_x \otimes C_-) L^* (\sigma_x \otimes C_-)^\dagger = +L$ (Type IV);
   - $\text{PHS}^\dagger$ ($T_- H^* T_-^\dagger = -H$): $(\sigma_x \otimes T_-) L^T (\sigma_x \otimes T_-)^\dagger = +L$ (Type III);
   - $\text{CS}$ ($\Gamma H^\dagger \Gamma = -H$): $(\sigma_z \otimes \Gamma) L^\dagger (\sigma_z \otimes \Gamma) = -L$ (Type II) $\implies \Pi S_H \Pi = -S_H$ ($\Pi = \sigma_z\otimes\Gamma$);
   - $\text{pH}$ ($\eta H^\dagger \eta = H$): $(I_2 \otimes \eta) L^\dagger (I_2 \otimes \eta) = +L$ (Type II) $\implies [I_2 \otimes \eta, S_H] = 0$;
   - $\text{SLS}$ ($S_{\text{sub}} H S_{\text{sub}} = -H$): $(\sigma_z \otimes S_{\text{sub}}) L (\sigma_z \otimes S_{\text{sub}}) = -L$ (Type I) $\implies (\sigma_z\otimes S_{\text{sub}}) S_H (\sigma_z\otimes S_{\text{sub}}) = -S_H$.

2. **Construction II (Odd-$d$ Single-Block Strictly Hermitian CS Localizer):** Whenever $\Gamma H^\dagger \Gamma = -H$ ($\text{CS}$, real line gap $L_r$), define on $\mathcal{H}_\rho \otimes \mathbb{C}^{d'}$ (no doubling of $H$):
   $$\widetilde{L}_{\kappa,\rho}^{\text{CS}}(H; s_0) \;:=\; \pi_\rho \bigl(\kappa D - i(H - i s_0 I)\otimes I_{d'}\bigr)(\Gamma \otimes I_{d'}) \pi_\rho^* \qquad (s_0 \in \mathbb{R}). \tag{9}$$
   Direct computation gives $\bigl(\widetilde{L}_{\kappa,\rho}^{\text{CS}}\bigr)^\dagger = \widetilde{L}_{\kappa,\rho}^{\text{CS}}$ (**strictly Hermitian** for every non-Hermitian $H$ with CS). Moreover, locally at $D \approx s/\kappa$, $\bigl(\widetilde{L}_\kappa^{\text{CS}}\bigr)^2 \approx (H + i(s - s_0))(H + i(s-s_0))^\dagger \ge g_r^2 I$: the position operator $\kappa D$ acts as the imaginary-axis spectral parameter.
   - For $\mathbb{Z}$ / $2\mathbb{Z}$ CS classes (1D AIII, BDI, $\text{BDI}^\dagger$, CII, $\text{CII}^\dagger$; 3D AIII, DIII, $\text{DIII}^\dagger$, CI, $\text{CI}^\dagger$): $\nu = \frac{1}{2}\operatorname{sig}\bigl(\widetilde{L}_{\kappa,\rho}^{\text{CS}}(H; 0)\bigr)$ (computable by sparse $LDL^\dagger$ inertia).
   - For **1D Class $\text{DIII}^\dagger$ ($L_r, \mathbb{Z}_2$)** ($T_- H^* T_-^\dagger = -H$, $T_-^T = +T_-$, $T_- \Gamma^* T_-^\dagger = -\Gamma$): $T_- (\widetilde{L}^{\text{CS}})^* T_-^\dagger = -\widetilde{L}^{\text{CS}}$, so $i T_-^\dagger \widetilde{L}_{\kappa,\rho}^{\text{CS}}(H; 0)$ is **already strictly skew-symmetric and Hermitian-equivalent to real skew-symmetric**, giving the single-block $\mathbb{Z}_2$ Pfaffian marker $\nu_{\text{DIII}^\dagger}^{\text{1D}} = \operatorname{sgn}\!\bigl(\operatorname{Pf}(i T_-^\dagger \widetilde{L}^{\text{CS}}(H))/\operatorname{Pf}(i T_-^\dagger \widetilde{L}^{\text{CS}}(H_0))\bigr)$ without needing $\operatorname{sgn}_{\mathbb{R}}$.
   - Symmetrically, in **3D Class CII ($L_r, \mathbb{Z}_2$)**, since $(i\sigma_y^{\text{Dirac}})D^*(-i\sigma_y^{\text{Dirac}}) = -D$, the symmetry $U = i\sigma_y^{\text{Dirac}}\otimes T_+$ satisfies $U^T = +U$ and $U (\widetilde{L}^{\text{CS}})^* U^\dagger = -\widetilde{L}^{\text{CS}}$, yielding the analogous single-block Hermitian Pfaffian marker.

3. **Construction III (Odd-$d$ Single-Block Real-Determinant Localizer):**
   - **1D Class $\text{D}^\dagger$ ($L_r, \mathbb{Z}_2$)** ($T_- H^* T_-^\dagger = -H$, $T_-^T = +T_-$) and dual **1D Class AI ($L_i, \mathbb{Z}_2$)** (via $H \mapsto i H$):
     $$M_{\kappa,\rho}^{\text{D}^\dagger}(H; s_0) \;:=\; \pi_\rho \bigl(\kappa(X - x_0) + i(H - i s_0 I)\bigr) \pi_\rho^*. \tag{10}$$
     Then $T_- (M^{\text{D}^\dagger})^* T_-^\dagger = M^{\text{D}^\dagger}$, so $M^{\text{D}^\dagger}$ commutes with the real structure $\mathcal{R} = T_-\mathcal{K}$ ($\mathcal{R}^2 = +I$), forcing $\det M_{\kappa,\rho}^{\text{D}^\dagger}(H) \in \mathbb{R}^\times$, and yielding the single-block $\mathbb{Z}_2$ marker $\nu_{\text{D}^\dagger}^{\text{1D}}(H) = \operatorname{sgn}\!\bigl(\det M_{\kappa,\rho}^{\text{D}^\dagger}(H)/\det M_{\kappa,\rho}^{\text{D}^\dagger}(H_0)\bigr) \in \{+1, -1\}$ (reducing identically to Doll–Schulz-Baldes 2021 Eq. (8) in the Hermitian limit).
   - **3D Class AII ($L_r, \mathbb{Z}_2$)** ($T_+ H^* T_+^\dagger = H$, $T_+^T = -T_+$) and dual **3D Class $\text{C}^\dagger$ ($L_i, \mathbb{Z}_2$)**:
     $$M_{\kappa,\rho}^{\text{3D, AII}}(H) \;:=\; \pi_\rho \bigl(-H \otimes I_2 + i\kappa D\bigr) \pi_\rho^*, \qquad D = \sum_{j=1}^3 (X_j - x_{0,j})\sigma_j. \tag{11}$$
     With $\mathcal{R}_3 = (i\sigma_y^{\text{Dirac}}\otimes T_+)\mathcal{K}$ ($\mathcal{R}_3^2 = (-I)(-I) = +I$), $\mathcal{R}_3 M^{\text{3D, AII}} \mathcal{R}_3^{-1} = M^{\text{3D, AII}}$, forcing $\det M_{\kappa,\rho}^{\text{3D, AII}} \in \mathbb{R}^\times$ and giving the single-block 3D $\mathbb{Z}_2$ determinant marker $\nu_{\text{AII}}^{\text{3D}}(H) = \operatorname{sgn}\!\bigl(\det M_{\kappa,\rho}^{\text{3D, AII}}(H)/\det M_{\kappa,\rho}^{\text{3D, AII}}(H_0)\bigr)$.

4. **Construction IV (Odd-$d$ Doubled $\sigma_y$-Graded Localizer + $S_H$):** For any odd $d$ and real line gap,
   $$L_{\kappa,\rho}^{\text{od},2}(H) \;=\; \pi_\rho \begin{pmatrix} -H\otimes I_{d'} & \kappa D \\ \kappa D & H^\dagger \otimes I_{d'} \end{pmatrix} \pi_\rho^*, \qquad S_H \;=\; \operatorname{Re}\operatorname{sgn}_{\mathbb{R}}\bigl(L_{\kappa,\rho}^{\text{od},2}(H)\bigr). \tag{12}$$
   This always obeys the Type-II adjoint antisymmetry $(\sigma_y \otimes I)(L^{\text{od},2})^\dagger(\sigma_y \otimes I) = -L^{\text{od},2}$. By Theorem 1, $(\sigma_y\otimes I) S_H (\sigma_y\otimes I) = -S_H$, so under $R_{\sigma_y} = \frac{1}{\sqrt{2}}\begin{pmatrix}1 & 1 \\ i & -i\end{pmatrix}\otimes I$,
   $$R_{\sigma_y}^\dagger S_H R_{\sigma_y} \;=\; \begin{pmatrix} 0 & B_H^\dagger \\ B_H & 0 \end{pmatrix}, \qquad B_H^\dagger B_H \ge I. \tag{13}$$
   The remaining odd-$d$ classes of Table 5.2 give a Hermitian symmetry on the invertible block $B_H$:
   - **1D Class D ($L, \mathbb{Z}_2$)**: $(\sigma_x\otimes C_-)S_H^*(\sigma_x\otimes C_-)^\dagger = +S_H$ $\implies C_- B_H^* C_-^\dagger = -B_H$ (so $i B_H$ is real in the $C_-\mathcal{K}$ basis), giving $\nu_{\text{D}}^{\text{1D}} = \operatorname{sgn}(\det B_H/\det B_{H,0}) \in \{\pm 1\}$;
   - **1D Class DIII ($L_r, \mathbb{Z}_2$)**: $(i\sigma_y\otimes T_+)S_H^T(i\sigma_y\otimes T_+)^\dagger = -S_H$ $\implies (T_+^\dagger B_H)^T = -T_+^\dagger B_H$, giving $\nu_{\text{DIII}}^{\text{1D}} = \operatorname{sgn}(\operatorname{Pf}(T_+^\dagger B_H)/\operatorname{Pf}(T_+^\dagger B_{H,0})) \in \{\pm 1\}$;
   - **1D Class BDI ($L_i, \mathbb{Z}_2\oplus\mathbb{Z}_2$)**: under $H\mapsto iH$, $\eta=\Gamma$ obeys $[I_2\otimes\eta, S_H]=0$, splitting $B_H = B_H^{(+)}\oplus B_H^{(-)}$ with $(\nu_+, \nu_-) = (\operatorname{sgn}(\det B_H^{(+)}/\det B_{H,0}^{(+)}), \operatorname{sgn}(\det B_H^{(-)}/\det B_{H,0}^{(-)}))$;
   - **3D Class $\text{AII}^\dagger$ ($L, \mathbb{Z}_2$)**: $(\sigma_x \otimes i\sigma_y^{\text{Dirac}}\otimes C_+) S_H^* (\cdots)^\dagger = -S_H$ $\implies$ real determinant ratio $\nu_{\text{AII}^\dagger}^{\text{3D}} = \operatorname{sgn}(\det B_H/\det B_{H,0}) \in \{\pm 1\}$;
   - **3D Class $\text{CII}^\dagger$ ($L_r, \mathbb{Z}_2$)**: $\text{PHS}^\dagger$ ($T_- H^* T_-^\dagger = -H$, $T_-^T = -T_-$) defines the symmetric unitary $W_{3,\text{CII}^\dagger} := i\sigma_y^{\text{Dirac}} \otimes T_-$ ($W_{3,\text{CII}^\dagger}^T = +W_{3,\text{CII}^\dagger}$), giving $(i\sigma_y \otimes W_{3,\text{CII}^\dagger})(L^{\text{od},2})^T(i\sigma_y \otimes W_{3,\text{CII}^\dagger})^\dagger = +L^{\text{od},2}$ (Type III, $\eta=+1$) and hence $(W_{3,\text{CII}^\dagger}^\dagger B_H)^T = -W_{3,\text{CII}^\dagger}^\dagger B_H$, yielding the Pfaffian marker $\nu_{\text{CII}^\dagger}^{\text{3D}} = \operatorname{sgn}(\operatorname{Pf}(W_{3,\text{CII}^\dagger}^\dagger B_H)/\operatorname{Pf}(W_{3,\text{CII}^\dagger}^\dagger B_{H,0})) \in \{\pm 1\}$;
   - **3D Class $\text{CII}^\dagger$ ($L_i, \mathbb{Z}_2\oplus\mathbb{Z}_2$)**: under $\widetilde{H} = i H$, $\text{CS}$ maps to $\text{pH}$ ($\eta = \Gamma$, commuting with both $T_-$ and $C_+$), splitting $S_H$ (Construction IV) into $\eta = \pm 1$ blocks with $(\nu_+, \nu_-) = (\operatorname{sgn}(\det B_H^{(+)}/\det B_{H,0}^{(+)}), \operatorname{sgn}(\det B_H^{(-)}/\det B_{H,0}^{(-)}))$;
   - **Added pH / SLS symmetry in odd $d$** (KSUS Tables VI–VII; only $\text{AIII}+S_+$ in $d=1$ is worked out here): $\eta H^\dagger \eta = H$ commutes with $S_H$ (via Type II on $L^{\text{od},2}$), splitting $S_H$ into $\eta = \pm 1$ blocks.

### 5.2 Table of Line-Gapped Markers for the Classes Worked Out ($d = 1, 2, 3$)

| Dim $d$ | KSUS Class & Gap | Invariant Group | Architecture | Explicit Spectral-Localizer Marker Formula |
| :---: | :--- | :---: | :---: | :--- |
| $1$ | AIII, BDI, $\text{BDI}^\dagger$ ($L_r$) | $\mathbb{Z}$ | II (1-block Herm) | $\frac{1}{2}\operatorname{sig}\bigl((\kappa D_\rho - i H_\rho)\Gamma_\rho\bigr)$ |
| $1$ | CII, $\text{CII}^\dagger$ ($L_r$) | $2\mathbb{Z}$ | II (1-block Herm) | $\frac{1}{2}\operatorname{sig}\bigl((\kappa D_\rho - i H_\rho)\Gamma_\rho\bigr)$ (Kramers-even) |
| $1$ | $\text{D}^\dagger$ ($L_r$), AI ($L_i$) | $\mathbb{Z}_2$ | III (1-block real) | $\operatorname{sgn}\!\left(\det(\kappa D_\rho + i \widetilde{H}_\rho)/\det(\kappa D_\rho + i \widetilde{H}_{0,\rho})\right)$ |
| $1$ | $\text{DIII}^\dagger$ ($L_r$) | $\mathbb{Z}_2$ | II (1-block Herm) | $\operatorname{sgn}\!\left(\operatorname{Pf}(i T_-^\dagger \widetilde{L}_{\kappa,\rho}^{\text{CS}}(H))/\operatorname{Pf}(i T_-^\dagger \widetilde{L}_{\kappa,\rho}^{\text{CS}}(H_0))\right)$ |
| $1$ | D ($L_r, L_i$) | $\mathbb{Z}_2$ | IV (2-block $S_H$) | $\operatorname{sgn}\!\left(\det B_H / \det B_{H,0}\right)$ |
| $1$ | DIII ($L_r$) | $\mathbb{Z}_2$ | IV (2-block $S_H$) | $\operatorname{sgn}\!\left(\operatorname{Pf}(T_+^\dagger B_H)/\operatorname{Pf}(T_+^\dagger B_{H,0})\right)$ |
| $1$ | BDI ($L_i$) | $\mathbb{Z}_2 \oplus \mathbb{Z}_2$ | IV ($H\mapsto iH$, $\eta$-split) | $\bigl(\operatorname{sgn}(\det B_H^{(+)}/\det B_{H,0}^{(+)}),\,\operatorname{sgn}(\det B_H^{(-)}/\det B_{H,0}^{(-)})\bigr)$ |
| $1$ | A+$S$ ($L$) | $\mathbb{Z}$ | CKSB Sec. 7 | $\frac{1}{2}\operatorname{Sig}_{\mathbb{R}}(\kappa D_\rho S + H_\rho)$ *(requires bulk $g_r > 0$, see Sec. 5.3)* |
| $1$ | AIII+$S_+$ ($L_r, L_i$) | $\mathbb{Z}\oplus\mathbb{Z}$ | IV ($\eta_{\text{pH}}$-split) | $\frac{1}{4}\bigl(\operatorname{sig}(P_+(\sigma_x\otimes\Gamma_{\text{CS}})S_H P_+),\,\operatorname{sig}(P_-(\sigma_x\otimes\Gamma_{\text{CS}})S_H P_-)\bigr)$ *(with $(\Gamma_{\text{CS}},\eta_{\text{pH}})=(\Gamma,\Gamma S_+)$ for $L_r$ and $(\Gamma S_+,\Gamma)$ for $L_i$)* |
| $2$ | A, D, $\text{D}^\dagger$ ($L_r$); AI ($L_i$) | $\mathbb{Z}$ | I (2-block $S_H$) | $\frac{1}{2}\operatorname{sig}(S_H) = \frac{1}{2}\operatorname{Sig}_{\mathbb{R}}(L_{\kappa,\rho}^{\text{ev}}(\widetilde{H}))$ |
| $2$ | DIII, CI ($L_i$) | $\mathbb{Z}$ | I ($H\mapsto iH$, $\eta=\Gamma$ split) | $\frac{1}{2}\operatorname{sig}(S_H^{(+)}) = \frac{1}{4}\operatorname{sig}(S_H)$ *(fundamental $\mathbb{Z}$ generator; $\nu_+=\nu_-$ so $\frac{1}{2}\operatorname{sig}(S_H)=2\nu_+$)* |
| $2$ | $\text{DIII}^\dagger$, $\text{CI}^\dagger$ ($L_i$) | $\mathbb{Z}$ | I ($H\mapsto iH$, $\eta=\Gamma$ split) | $\frac{1}{2}\operatorname{sig}(S_H^{(+)}) = \frac{1}{4}\operatorname{sig}\bigl((I_2\otimes\eta)S_H\bigr)$ *(note $\operatorname{sig}(S_H)\equiv 0$ by $W_T S_H^* W_T^\dagger = -S_H$, while $\nu_- = -\nu_+$)* |
| $2$ | C ($L$), $\text{C}^\dagger$ ($L_r$), AII ($L_i$) | $2\mathbb{Z}$ | I (2-block $S_H$) | $\frac{1}{2}\operatorname{sig}(S_H)$ (Kramers-even; for $\text{AII}(L_i)$, $\widetilde{H}=iH\in\text{C}^\dagger(L_r)$) |
| $2$ | AII ($L_r$), $\text{C}^\dagger$ ($L_i$) | $\mathbb{Z}_2$ | I (2-block $S_H$ or $S$) | $\operatorname{sgn}\!\left(\frac{\operatorname{Pf}(i W_T^\dagger S_H)}{\operatorname{Pf}(i W_T^\dagger S_{H,0})}\right) = \frac{\operatorname{Pf}(W_T^\dagger S)}{\operatorname{Pf}(W_T^\dagger S_0)}$ |
| $2$ | $\text{AII}^\dagger$ ($L_r, L_i$) | $\mathbb{Z}_2$ | I (2-block $S_H$) | $\operatorname{sgn}\!\left(\operatorname{Pf}(i W_{C_+}^\dagger S_H)/\operatorname{Pf}(i W_{C_+}^\dagger S_{H,0})\right)$ |
| $2$ | DIII ($L_r$), $\text{DIII}^\dagger$ ($L_r$) | $\mathbb{Z}_2$ | I (2-block $\Pi$-graded $S_H$) | $\operatorname{sgn}\!\left(\det B_H^{(\Pi)}/\det B_{H,0}^{(\Pi)}\right) = \operatorname{sgn}\!\left(\operatorname{Pf}(i W^\dagger S_H)/\operatorname{Pf}(i W^\dagger S_{H,0})\right)$ |
| $2$ | AIII ($L_i$), BDI ($L_i$), A+pH ($L_r$) | $\mathbb{Z}\oplus\mathbb{Z}$ | I ($H\mapsto iH$, $\eta$-split) | $\bigl(\frac{1}{2}\operatorname{sig}(S_H^{(+)}),\,\frac{1}{2}\operatorname{sig}(S_H^{(-)})\bigr)$ |
| $2$ | CII ($L_i$) | $2\mathbb{Z}\oplus 2\mathbb{Z}$ | I ($H\mapsto iH$, $\eta$-split) | $\bigl(\frac{1}{2}\operatorname{sig}(S_H^{(+)}),\,\frac{1}{2}\operatorname{sig}(S_H^{(-)})\bigr)$ (Kramers-even) |
| $2$ | $\text{CII}^\dagger$ ($L_i$) | $\mathbb{Z}_2\oplus\mathbb{Z}_2$ | I ($H\mapsto iH$, $\eta$-split) | $\bigl(\nu_{\text{Pf}}(S_H^{(+)}),\,\nu_{\text{Pf}}(S_H^{(-)})\bigr)$ |
| $3$ | AIII, DIII, $\text{DIII}^\dagger$ ($L_r$); CI, $\text{CI}^\dagger$ ($L_r$, $2\mathbb{Z}$) | $\mathbb{Z}$ / $2\mathbb{Z}$ | II (1-block Herm) | $\frac{1}{2}\operatorname{sig}\bigl((\kappa D_\rho - i H_\rho\otimes I_2)(\Gamma_\rho\otimes I_2)\bigr)$ |
| $3$ | AII ($L_r$), $\text{C}^\dagger$ ($L_i$) | $\mathbb{Z}_2$ | III (1-block real) | $\operatorname{sgn}\!\left(\det(-\widetilde{H}_\rho\otimes I_2 + i\kappa D_\rho)/\det(-\widetilde{H}_{0,\rho}\otimes I_2 + i\kappa D_\rho)\right)$ |
| $3$ | $\text{AII}^\dagger$ ($L_r, L_i$) | $\mathbb{Z}_2$ | IV (2-block $S_H$) | $\operatorname{sgn}\!\left(\det B_H / \det B_{H,0}\right)$ |
| $3$ | CII ($L_r$) | $\mathbb{Z}_2$ | II (1-block Herm) | $\operatorname{sgn}\!\left(\operatorname{Pf}(i (i\sigma_y^{\text{Dirac}}\otimes T_+)^\dagger \widetilde{L}^{\text{CS}})/\operatorname{Pf}_0\right)$ |
| $3$ | $\text{CII}^\dagger$ ($L_r$) | $\mathbb{Z}_2$ | IV (2-block $S_H$) | $\operatorname{sgn}\!\left(\operatorname{Pf}(W_{3,\text{CII}^\dagger}^\dagger B_H)/\operatorname{Pf}(W_{3,\text{CII}^\dagger}^\dagger B_{H,0})\right)$ ($W_{3,\text{CII}^\dagger} = i\sigma_y^{\text{Dirac}}\otimes T_-$) |
| $3$ | $\text{CII}^\dagger$ ($L_i$) | $\mathbb{Z}_2\oplus\mathbb{Z}_2$ | IV ($H\mapsto iH$, $\eta$-split) | $\bigl(\operatorname{sgn}(\det B_H^{(+)}/\det B_{H,0}^{(+)}),\,\operatorname{sgn}(\det B_H^{(-)}/\det B_{H,0}^{(-)})\bigr)$ |

*(An additional $\text{pH}$ or $\text{SLS}$ symmetry from KSUS Tables VI–IX adds a commuting or anticommuting Hermitian unitary on $S_H$ by Theorem 1. Only the cases in the table are worked out; most classes with an extra sublattice symmetry, and $d>3$, are not listed or tested.)*

### 5.3 Clarification of CKSB Sec. 7 Odd SLS Localizer in Nonreciprocal Chains

In Cerjan–Koekenbier–Schulz-Baldes (2023) Sec. 7, for 1D SLS ($S_{\text{sub}} H S_{\text{sub}} = -H$, $H = \begin{pmatrix}0 & B \\ A & 0\end{pmatrix}$), the single-copy operator $L_\kappa^{\text{od}}(H) = \begin{pmatrix}\kappa X & B \\ A & -\kappa X\end{pmatrix} = \kappa X S_{\text{sub}} + H$ is unitarily equivalent to $(\kappa X - i H)S_{\text{sub}}$ via $\operatorname{diag}(I, -iI)$. The following example illustrates the line-gap assumption in Proposition 5 of `arXiv:2303.09626`. When $H$ genuinely possesses a **bulk** real line gap (e.g., nonreciprocal SSH with $t_1 = 0.4, t_1' = 0.8, t_2 = 2.0, t_2' = 1.0$), the two Hermitianized block localizers $L_A = \begin{pmatrix}\kappa X & A^\dagger \\ A & -\kappa X\end{pmatrix}$ and $L_B = \begin{pmatrix}\kappa X & B \\ B^\dagger & -\kappa X\end{pmatrix}$ agree with $L_\kappa^{\text{od}}$ (all give $-1$). However, in a **point-gapped non-Hermitian skin-effect (NHSE) phase** without a periodic-boundary bulk line gap (e.g., $t_1 = 0.3, t_1' = 1.8, t_2 = 2.0, t_2' = 0.5$), $L_A$ gives $0$ while $L_B$ and $L_\kappa^{\text{od}}$ give $-1$, showing that bulk-line-gap invariance of $L_\kappa^{\text{od}}$ requires $g_r^{\text{PBC}}(H) > 0$, not merely an open-boundary spectral gap.

---

## 6. Theorem 4: Localizers for Order-2 Symmetries and 2D $C_n$ Rotations

**Theorem 4 (Crystalline Markers).** *Let $H$ be a short-range non-Hermitian Hamiltonian with real line gap $g_r(H - E_0 I) > 0$ at reference energy $E_0 \in \mathbb{R}$.*

1. **(Construction C1 — Single-Copy Order-2 Point-Group Localizer for $S H S = H$).** *Let $S = S^\dagger = S^{-1}$ be a unitary order-2 spatial symmetry with $S H S = H$ and $S X S = -X$ (e.g., 1D inversion, 2D mirror $M_x$ or $M_y$, or 2D $C_2$ projected onto an axis $W = X\cos\theta + Y\sin\theta$). Let $P_\pm = \frac{1}{2}(I \pm S)$ and define the **single-copy** (undoubled) non-Hermitian crystalline localizer:*
   $$\widetilde{L}_{E_0}^{S,\text{NH}}(X, H) \;:=\; P_+(H - E_0 I)P_+ - P_-(H - E_0 I)^\dagger P_- + i\kappa X S \;=\; \frac{H + H^\dagger}{2}S - E_0 S + \frac{H - H^\dagger}{2} + i\kappa X S. \tag{14}$$
   *Then:*
   - *(Hermitian limit)* *When $H = H^\dagger$, $\widetilde{L}_{E_0}^{S,\text{NH}} = (H - E_0 I + i\kappa X)S$, reducing identically to Cerjan–Loring–Schulz-Baldes (*PRL* **132**, 073803, 2024; `arXiv:2310.01398`, Eq. 3).*
   - *(Exact imaginary-axis covariance)* *For every $s \in \mathbb{R}$, $\widetilde{L}_{E_0}^{S,\text{NH}}(X, H + isI) = \widetilde{L}_{E_0}^{S,\text{NH}}(X, H) + isI$.*
   - *(Exact commutator lower bound)* *Setting $H^s := H - E_0 I + isI$,*
     $$\bigl(\widetilde{L}_{E_0}^{S,\text{NH}}(X, H^s)\bigr)^\dagger \widetilde{L}_{E_0}^{S,\text{NH}}(X, H^s) \;=\; \Bigl(P_+(H^s)^\dagger H^s P_+ + P_- H^s (H^s)^\dagger P_-\Bigr) + \kappa^2 X^2 + i\kappa\bigl(P_-[X, H]P_+ - P_+[X, H]^\dagger P_-\bigr). \tag{15}$$
     *Hence, whenever $\kappa\|[X, H]\| < g_r(H - E_0 I)^2$,*
     $$\mu_{\text{res}}\bigl(\widetilde{L}_{E_0}^{S,\text{NH}}(X, H)\bigr) \;\ge\; \sqrt{g_r(H - E_0 I)^2 - \kappa\|[X, H]\|} \;>\; 0, \tag{16}$$
     *and the non-Hermitian crystalline local marker $\zeta_{E_0}^{S,\text{NH}}(X, H) := \frac{1}{2}\operatorname{Sig}_{\mathbb{R}}\bigl(\widetilde{L}_{E_0}^{S,\text{NH}}(X, H)\bigr) = \frac{1}{2}\operatorname{sig}\bigl(S_H(\widetilde{L}_{E_0}^{S,\text{NH}})\bigr) \in \frac{1}{2}\mathbb{Z}$ (with integer jumps $\Delta\zeta \in \mathbb{Z}$) is invariant under all $S$-preserving perturbations with $\|\delta H\| < \mu_{\text{res}}(\widetilde{L}_{E_0}^{S,\text{NH}})$.*

2. **(Construction C2 — Single-Copy Strictly Hermitian $\mathcal{P}$-Pseudo-Hermitian Localizer for $S H^\dagger S = H$).** *If $S = S^\dagger = S^{-1}$ satisfies $S H^\dagger S = H$ and $S X S = -X$ (e.g., inversion- or mirror-balanced gain/loss photonic crystals), then*
   $$\widetilde{L}_{E_0}^{S,\text{pH}}(X, H) \;:=\; (H - E_0 I + i\kappa X) S \tag{17}$$
   *is **strictly Hermitian** ($\widetilde{L}^\dagger = \widetilde{L}$), with $\zeta_{E_0}^{S,\text{pH}}(X, H) := \frac{1}{2}\operatorname{sig}\bigl(\widetilde{L}_{E_0}^{S,\text{pH}}(X, H)\bigr)$ invariant under all $S$-pseudo-Hermitian perturbations with $\|\delta H\| < \min|\operatorname{spec}(\widetilde{L}_{E_0}^{S,\text{pH}})|$.*

3. **(Construction C3 — 2D $C_n$-Rotation-Resolved Localizer for $n \in \{2, 3, 4, 6\}$).** *Let $C_n$ be a unitary $n$-fold rotation ($C_n^n = I$) about $(0,0)$ satisfying $C_n H C_n^\dagger = H$ and $C_n D_0 C_n^\dagger = e^{i\theta_n} D_0$ ($\theta_n = \pm 2\pi/n$, where $D_0 = X + iY$). Define the unitary symmetry*
   $$\Sigma_{C_n} \;:=\; \begin{pmatrix} I & 0 \\ 0 & e^{-i\theta_n} I \end{pmatrix} \otimes C_n \qquad (\Sigma_{C_n}^n = I). \tag{18}$$
   *Then $[\Sigma_{C_n}, L_{\kappa,\rho}^{\text{ev}}(H - E_0 I)] = 0$ identically, so by Theorem 1, $[\Sigma_{C_n}, S_H] = 0$. Projecting $S_H$ onto the $n$ eigenspaces $\Sigma_{C_n} = e^{2\pi i m/n}$ ($m = 0, \dots, n-1$) yields $n$ quantized rotation markers:*
   $$\zeta_m^{C_n}(E_0) \;:=\; \frac{1}{2}\operatorname{sig}\!\left(P_m S_H P_m\right) \in \frac{1}{2}\mathbb{Z}, \qquad \sum_{m=0}^{n-1} \zeta_m^{C_n}(E_0) = C(E_0) \in \mathbb{Z}, \tag{19}$$
   *which can detect rotation-protected defect modes at $(0,0)$ even when the total Chern number $C(E_0) = 0$.*

*Proof.*
For (1), in the $S = \operatorname{diag}(+I, -I)$ eigenbasis, $H^s = \operatorname{diag}(H_+^s, H_-^s)$ and $X = \begin{pmatrix}0 & X_0^\dagger \\ X_0 & 0\end{pmatrix}$ (since $SXS = -X$), so $i\kappa X S = \begin{pmatrix}0 & -i\kappa X_0^\dagger \\ i\kappa X_0 & 0\end{pmatrix}$ and $\widetilde{L}_{E_0}^{S,\text{NH}}(X, H^s) = \begin{pmatrix} H_+^s & -i\kappa X_0^\dagger \\ i\kappa X_0 & -(H_-^s)^\dagger \end{pmatrix}$. Direct matrix multiplication yields (15) because $X_0 H_+^s - H_-^s X_0 = P_-[X, H^s]P_+ = P_-[X, H]P_+$, where the $isI$ term cancels. Since $P_+(H^s)^\dagger H^s P_+ + P_- H^s(H^s)^\dagger P_- \ge g_r^2 I$ and $\kappa^2 X^2 \ge 0$, Eq. (16) follows immediately from $\|P_-[X,H]P_+ - P_+[X,H]^\dagger P_-\| \le \|[X,H]\|$.

For (2), $\bigl((H - E_0 + i\kappa X)S\bigr)^\dagger = S(H^\dagger - E_0 - i\kappa X) = (S H^\dagger S - E_0 - i\kappa S X S)S = (H - E_0 + i\kappa X)S$.

For (3), $\Sigma_{C_n} L^{\text{ev}} \Sigma_{C_n}^\dagger = \begin{pmatrix} -C_n H C_n^\dagger & e^{+i\theta_n}\kappa C_n D_0^\dagger C_n^\dagger \\ e^{-i\theta_n}\kappa C_n D_0 C_n^\dagger & C_n H^\dagger C_n^\dagger \end{pmatrix} = \begin{pmatrix}-H & \kappa D_0^\dagger \\ \kappa D_0 & H^\dagger\end{pmatrix} = L^{\text{ev}}$ (and $\Sigma_{C_n}$ commutes with $\pi_\rho = \chi(|D_0| \le \rho)$ because $|D_0| = \sqrt{X^2+Y^2}$ is rotation-invariant). Theorem 1 (Type I) then implies $[\Sigma_{C_n}, S_H] = 0$, and $S_H^2 \ge I$ ensures every block $P_m S_H P_m$ has spectral gap $\ge 1$. $\square$

---

## 7. Theorem 5: Finite-Volume Bounds, Bulk Index Equivalence, and Bulk-Boundary Correspondence

**Theorem 5.** *Parts 1 and 3 rely on the cited class-A and Hermitian proofs and are given as sketches; parts 2 and 4 are derived here. Let $H$ be a short-range non-Hermitian Hamiltonian on $\ell^2(\mathbb{Z}^d, \mathbb{C}^L)$ with real line gap $g_r = \inf_{s\in\mathbb{R}}\sigma_{\min}(H+isI) > 0$ and $N = \max\{\|[D,H]\|, \|[|D|,H]\|\} < \infty$.*

1. *(Finite-volume line-gap bounds for doubled Constructions I, IV and crystalline C1)* *If*
   $$\kappa \;\le\; \frac{1}{12}\,\frac{g_r^3}{\|H\| N}, \qquad 6\,\frac{g_r}{\kappa}\!\left(1 + \frac{\|\operatorname{Im} H\|}{g_r}\right) \;\le\; \rho, \tag{20}$$
   *then $L_{\kappa,\rho}(H)$ (Constructions I, IV) and $\widetilde{L}_{0,\rho}^{S,\text{NH}}(X, H)$ (Construction C1, with $H$ replaced by $H - E_0 I$) satisfy $\mu_{\text{res}} \ge g_r / 2 > 0$, and the finite-volume tapering homotopy $L_{\kappa,\rho,\rho'}(H; \lambda) = \kappa \pi_{\rho'} D \pi_{\rho'}^* + \pi_{\rho'} G_{\rho,\lambda}(|D|)((-H)\oplus H^\dagger)G_{\rho,\lambda}(|D|)\pi_{\rho'}^*$ ($\lambda\in[0,1]$) preserves $\mu_{\text{res}} > 0$ and every on-site internal symmetry (Types I–IV) as well as $S$ and $C_n$ (since $G_{\rho,\lambda}(|D|)$ is real, self-adjoint, even in $D$, and commutes with all on-site unitaries and radial rotations). Hence all markers of $S_H$ are independent of $(\kappa, \rho)$ in the region (20).*

2. *(Finite-volume gap bound for single-block Constructions II and III)* *Let $\{\phi_j\}_{|j|\le K} \cup \{\phi_{\text{ext},+}, \phi_{\text{ext},-}\}$ be a $C^2$ quadratic partition of unity on $\mathbb{R}$ ($\sum_j \phi_j(u)^2 + \phi_{\text{ext},+}(u)^2 + \phi_{\text{ext},-}(u)^2 = 1$, with $\operatorname{supp}\phi_j \subset [s_j - \delta, s_j + \delta]$ for $s_j = j\delta$, $K = \lceil 2\|H\|/\delta\rceil$, and single-ramp exterior cutoffs $\operatorname{supp}\phi_{\text{ext},\pm} \subset \{\pm u \ge K\delta\}$) with universal Fourier constant $C_\phi := \sup_\alpha \frac{\delta}{2\pi}\|\widehat{\phi_\alpha'}\|_{L^1} < \infty$ (with convention $\phi(u)=\frac{1}{2\pi}\int \widehat{\phi}(t)e^{itu}dt$; e.g., $C_\phi \approx 3.11 \le 4$ for a $C^2$ quintic-ramp window). Taking $\delta = g_r/2$, if*
   $$\kappa \;\le\; \frac{1}{24\sqrt{13}\,C_\phi}\,\frac{g_r^{5/2}}{\|H\|^{1/2}\|[D, H]\|}, \qquad \rho \;\ge\; \max\!\left(\frac{4\|H\| + 2 g_r}{\kappa},\; \frac{48\|[|D|, H]\|}{g_r}\right), \tag{21}$$
   *then both $\widetilde{L}_{\kappa,\rho}^{\text{CS}}(H; 0)$ (Construction II) and $M_{\kappa,\rho}(H)$ (Construction III) satisfy*
   $$\sigma_{\min}\bigl(\widetilde{L}_{\kappa,\rho}^{\text{CS}}(H; 0)\bigr) \;\ge\; \frac{g_r}{4}, \qquad \sigma_{\min}\bigl(M_{\kappa,\rho}(H)\bigr) \;\ge\; \frac{g_r}{4}, \tag{22}$$
   *and the corresponding invariants are independent of $(\kappa, \rho)$ in the region (21).*

3. *(Canonical bulk homotopy to the Hermitian limit & index theorem)* *Concatenating*
   $$H^{(1)}(u) = (1-u)H + u \operatorname{sgn}_{\mathbb{R}}(H) \;\;(u\in[0,1]), \qquad H^{(2)}(t) = S_H(H) + i(1-t)S_A(H) \;\;(t\in[0,1]), \tag{23}$$
   *defines a norm-continuous, short-range-differentiable path of uniformly real-line-gapped Hamiltonians connecting $H$ to the strictly Hermitian Hamiltonian $H_{\text{Herm}} := S_H(H)$ while preserving every internal symmetry (Types I–IV) and every crystalline symmetry ($S H S = H$, $S H^\dagger S = H$, $C_n H C_n^\dagger = H$). Along $H^{(2)}(t)$, we have the explicit uniform resolvent line-gap lower bound*
   $$g_r\bigl(H^{(2)}(t)\bigr) \;\ge\; \frac{1}{\|S(H)\| + 1} \;>\; 0 \qquad \forall t \in [0, 1]. \tag{24}$$
   *Consequently, for $(\kappa, \rho)$ satisfying (20) (or (21)), every non-Hermitian spectral-localizer marker equals the corresponding Hermitian spectral/skew-localizer marker of $H_{\text{Herm}} = S_H(H)$, and hence, by the cited Hermitian theorems, equals the bulk real/complex $K$-theoretic $\mathbb{Z}$ or $\mathbb{Z}_2$ index pairing of Loring–Schulz-Baldes (2017, 2020) [6, 7], Doll–Schulz-Baldes (2021), and Cerjan–Loring–Schulz-Baldes (2024).*

4. *(Bulk-boundary correspondence & localized interface modes)* *If a marker takes different values at two probe points $(x_1, E_1)$ and $(x_2, E_2)$, then along every symmetry-preserving path $\gamma(\tau)$ connecting them there exists $\tau_* \in (0, 1)$ where $\mu_{\text{res}}(L(\gamma(\tau_*))) = 0$ and an eigenvalue $i s_* \in i\mathbb{R}$ hits the imaginary axis. For doubled localizers (I, IV) (with $z_* := E_* - i s_*$) and crystalline C1 (with $z_* := E_* + i s_*$), a unit right nullvector $\Psi = (\psi_1, \psi_2)^T$ of $L(\gamma(\tau_*)) - is_* I$ yields (taking the larger block $\phi = \psi_k/\|\psi_k\|$, $\|\psi_k\| \ge 1/\sqrt{2}$) an approximate right ($k=1$, $(H_1, z_1) = (H, z_*)$) or left ($k=2$, $(H_2, z_2) = (H^\dagger, z_*^*)$) eigenstate of $H$ simultaneously localized in space and complex energy:*
   $$\kappa^2 \sum_{j=1}^d \|(X_j - x_{j,*})\phi\|^2 + \|(H_k - z_k I)\phi\|^2 \;\le\; 2\kappa\|[D, H]\|. \tag{25}$$
   *For single-block Construction II ($\widetilde{L}^{\text{CS}}(x_0; s_0)\phi = 0$), an interface right-eigenstate $\psi_{\text{edge}}$ localized at $x_{\text{int}}$ with complex energy $i\gamma_{\text{edge}}$ produces a zero crossing at $x_0 \approx x_{\text{int}} + (\gamma_{\text{edge}} - s_0)/\kappa$; setting $s_0 = \gamma_{\text{edge}}$ (which preserves CS) eliminates the spatial shift completely and pins the gap closure directly to $x_{\text{int}}$.*

*Proof (part 2 and Eqs. 24–25) and proof sketches (parts 1 and 3).*
(1) Sections 4–5 of Cerjan–Koekenbier–Schulz-Baldes (`arXiv:2303.09626`) rely only on normality of $D_0$ (valid for both even-$d$ $D_0$ and odd-$d$ self-adjoint $D$), the block structure $\begin{pmatrix}-H & \kappa D_0^\dagger \\ \kappa D_0 & H^\dagger\end{pmatrix}$ (identical to C1 in the $S$-eigenbasis), and $[G_\rho(|D|), H]$ estimates. Since $G_{\rho,\lambda}(|D|)$ is real, self-adjoint, and diagonal in the $2\times 2$ grading, every symmetry (Types I–IV, $S$, $C_n$) is preserved at every $\lambda \in [0, 1]$.

(2) Let $A$ denote $\widetilde{L}_\kappa^{\text{CS}}(H; 0)$ or $M_\kappa(H)$, and let $\psi \in \operatorname{Ran}(\pi_\rho)$ with $\psi_\alpha := \phi_\alpha(\kappa D)\psi$ ($\sum_\alpha \|\psi_\alpha\|^2 = \|\psi\|^2$, summing over the $2K+1$ interior bumps and two single-ramp exterior bumps $\phi_{\text{ext},\pm}$). Since $(K+1)\delta \le 2\|H\| + g_r$ and $\kappa\rho \ge 4\|H\| + 2 g_r$, every interior bump satisfies $\operatorname{supp}\phi_j(\kappa\,\cdot) \subset [-\rho/2, \rho/2]$ (where the smooth cutoff $G_\rho(|D|) = 1$), so $\psi_j \in \operatorname{Ran}(\pi_\rho)$ and $\|(1 - \pi_\rho^*\pi_\rho) H \psi_j\| = \|(1-\pi_\rho^*\pi_\rho)[H, G_\rho(|D|)]\psi_j\| \le \frac{8}{\rho}\|[|D|,H]\|\|\psi_j\| \le \frac{g_r}{6}\|\psi_j\|$. On each interior bump, $\|A\psi_j\| \ge \|(H + is_j)\psi_j\| - \|(\kappa D - s_j)\psi_j\| \ge (g_r - \delta)\|\psi_j\| = \frac{g_r}{2}\|\psi_j\|$, so $\|A_\rho \psi_j\| \ge (\frac{g_r}{2} - \frac{g_r}{6})\|\psi_j\| = \frac{g_r}{3}\|\psi_j\|$. On each exterior bump ($|\kappa D| \ge K\delta \ge 2\|H\|$), $\|A_\rho \psi_{\text{ext},\pm}\| \ge (2\|H\| - \|H\|)\|\psi_{\text{ext},\pm}\| \ge g_r\|\psi_{\text{ext},\pm}\| \ge \frac{g_r}{3}\|\psi_{\text{ext},\pm}\|$. Applying Young's inequality $\|a+b\|^2 \le \frac{4}{3}\|a\|^2 + 4\|b\|^2$ to $A_\rho \psi_\alpha = \phi_\alpha A_\rho \psi + \pi_\rho [A, \phi_\alpha]\psi$ and summing over all $M_{\text{bumps}} = 2K + 3$ functions gives
$$\frac{g_r^2}{9}\|\psi\|^2 \;\le\; \sum_\alpha \|A_\rho\psi_\alpha\|^2 \;\le\; \frac{4}{3}\|A_\rho\psi\|^2 + 4\sum_\alpha \|[H, \phi_\alpha(\kappa D)]\|^2 \|\psi\|^2.$$
Since $M_{\text{bumps}} = 2\lceil 4\|H\|/g_r\rceil + 3 \le \frac{8\|H\|}{g_r} + 5 \le \frac{13\|H\|}{g_r}$ (as $g_r \le \|H\|$) and each bump satisfies $\|[H, \phi_\alpha(\kappa D)]\| \le \frac{\kappa}{2\pi}\|\widehat{\phi_\alpha'}\|_{L^1}\|[D, H]\| \le \frac{C_\phi \kappa}{\delta}\|[D, H]\| = \frac{2 C_\phi \kappa}{g_r}\|[D, H]\|$, substituting (21) yields
$$4\sum_\alpha \|[H,\phi_\alpha(\kappa D)]\|^2 \;\le\; 16 M_{\text{bumps}} \frac{C_\phi^2 \kappa^2}{g_r^2}\|[D,H]\|^2 \;\le\; \frac{g_r^2}{36}.$$
Hence $\frac{4}{3}\|A_\rho\psi\|^2 \ge (\frac{1}{9} - \frac{1}{36})g_r^2 \|\psi\|^2 = \frac{1}{12}g_r^2 \|\psi\|^2$, so $\|A_\rho\psi\|^2 \ge \frac{1}{16}g_r^2\|\psi\|^2$, proving (22).

(3) By the spectral mapping theorem, $H^{(1)}(u)$ has spectrum separated from $i\mathbb{R}$ for all $u\in[0,1]$, and $H^{(1)}(u) = (1-u)H + u\frac{2}{\pi}\int_0^\infty (H^2+s^2)^{-1}H\,ds$ preserves boundedness of $[D, \cdot]$, $[|D|, \cdot]$, and all symmetries (Types I–IV, $S$, $C_n$). Along $H^{(2)}(t) = S_H(H) + i(1-t)S_A(H) = \frac{2-t}{2}S(H) + \frac{t}{2}S(H)^\dagger$, Theorem 1 gives $H^{(2)}(t)^2 = I + t(2-t)S_A(H)^2 \ge I$ and $\|H^{(2)}(t)\| \le \frac{2-t}{2}\|S(H)\| + \frac{t}{2}\|S(H)^\dagger\| = \|S(H)\|$ for every $t\in[0,1]$. Therefore
$$(H^{(2)}(t) + isI)(H^{(2)}(t) - isI) = I + s^2 I + t(2-t)S_A(H)^2 \ge (1 + s^2)I,$$
which yields
$$\bigl\|\bigl(H^{(2)}(t) + isI\bigr)^{-1}\bigr\| \;=\; \bigl\|\bigl(H^{(2)}(t) - isI\bigr)\bigl(I + s^2 I + t(2-t)S_A(H)^2\bigr)^{-1}\bigr\| \;\le\; \frac{\|S(H)\| + |s|}{1 + s^2} \;\le\; \|S(H)\| + \frac{1}{2} \;<\; \|S(H)\| + 1 \qquad \forall s \in \mathbb{R},\; t \in [0, 1],$$
proving (24). Compactness of $[0,1]$ gives uniform bounds on $g_r, \|H\|, N$ along the concatenated path, so taking $(\kappa, \rho)$ in the uniform region preserves every marker continuously to the Hermitian endpoint $H_{\text{Herm}} = S_H(H)$, where existing Hermitian index theorems apply.

(4) For doubled localizers (I, IV), setting $z_* = E_* - i s_*$ writes $L(\gamma(\tau_*)) - is_* I = \begin{pmatrix}-(H - z_* I) & \kappa D_0^\dagger \\ \kappa D_0 & (H - z_* I)^\dagger\end{pmatrix}$ (and analogously for C1 with $z_* = E_* + i s_*$). Expanding $0 = \langle \Psi, (L(\gamma(\tau_*)) - is_* I)^\dagger (L(\gamma(\tau_*)) - is_* I)\Psi\rangle$ using $[H - z_* I, D_0] = [H, D_0]$ yields
$$\kappa^2 \langle\Psi, D^2\Psi\rangle + \|(H - z_* I)\psi_1\|^2 + \|(H^\dagger - z_*^* I)\psi_2\|^2 \le \kappa\|[D, H]\|.$$
Dividing by $\|\psi_k\|^2 \ge 1/2$ yields (25) with opposite $\pm is_*$ signs on $k=1$ ($H - E_* + is_* I$) and $k=2$ ($H^\dagger - E_* - is_* I$) for I/IV (and reversed for C1). For Construction II, applying $\widetilde{L}^{\text{CS}}(x_0; s_0)$ to $\phi = \Gamma\psi_{\text{edge}}$ (using $\Gamma^2 = I$ without assuming $\Gamma\psi_{\text{edge}} = \pm\psi_{\text{edge}}$) gives $\widetilde{L}^{\text{CS}}(x_0; s_0)\phi = (\kappa(X - x_0) - i(H - is_0))\psi_{\text{edge}} = (\kappa(X - x_0) + \gamma_{\text{edge}} - s_0)\psi_{\text{edge}}$, which vanishes at $x_0 = \langle X\rangle_{\psi_{\text{edge}}} + (\gamma_{\text{edge}} - s_0)/\kappa$. $\square$

---

## 8. Numerical Verification Benchmarks

The numerical checks are run from this folder by (about 2 min on 2 CPU threads):
```bash
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 NUMEXPR_NUM_THREADS=2 \
python3 verify_nh_localizers.py
```
Results are saved to [`results.json`](./results.json). Outcomes of the 7 suites:

### 8.1 Suites 1–3: 2D Internal Symmetry Classes (Disordered Non-Hermitian BHZ, Helical $p\pm ip$, & pH Bilayer)

On $6\times 6$ disordered 4-band lattices (spin-mixing Rashba coupling $0.25$ breaking $S_z$, onsite disorder $W = 0.2$, strong anti-Hermitian onsite + nearest-neighbor non-Hermiticity $\|H - H^\dagger\|_2 = 0.90$, $\kappa = 0.25$), and $7\times 7$ coupled QWZ bilayers ($\|\widetilde{H}-\widetilde{H}^\dagger\|_2 = 0.70$):

| Suite / Class | Phase | $\mu_{\text{res}}(L)$ | $\mu_{\mathbb{R}}(L)$ | Symmetry Error | Marker Value (Imag Part) |
| :--- | :--- | :---: | :---: | :---: | :--- |
| 2D AII ($L_r, \mathbb{Z}_2$) | Trivial ($M=2.8$) | $1.0005$ | $1.0340$ | $\|A+A^T\| = 1.9\times 10^{-13}$ | $\nu_{\text{Pf}} = +1$ ($3.2\times 10^{-16}$); direct $\operatorname{Pf}(W^\dagger S)/\operatorname{Pf}_0 = +1$ |
| 2D AII ($L_r, \mathbb{Z}_2$) | Topo ($M=1.0$) | $0.5876$ | $0.6443$ | $\|A+A^T\| = 1.9\times 10^{-13}$ | $\nu_{\text{Pf}} = -1$ ($7.4\times 10^{-17}$); direct $\operatorname{Pf}(W^\dagger S)/\operatorname{Pf}_0 = -1$ |
| 2D $\text{AII}^\dagger$ ($L, \mathbb{Z}_2$) | Trivial / Topo | $0.9477$ / $0.5803$ | $1.0153$ / $0.6264$ | $\le 4.8\times 10^{-14}$ | $\nu_{\text{Pf}} = +1$ / $-1$ ($\le 1.1\times 10^{-15}$) |
| 2D DIII ($L_r, \mathbb{Z}_2$) | Trivial / Topo | $0.9998$ / $0.5978$ | $1.0277$ / $0.6269$ | $\|\Pi S_H \Pi + S_H\| \le 1.8\times 10^{-13}$ | $\nu_{\det} = \nu_{\text{Pf}} = +1$ / $-1$ ($\le 4.6\times 10^{-15}$) |
| 2D $\text{DIII}^\dagger$ ($L_r, \mathbb{Z}_2$) | Trivial / Topo | $0.9366$ / $0.6008$ | $1.0016$ / $0.6308$ | $\le 4.4\times 10^{-14}$ | $\nu_{\det} = \nu_{\text{Pf}} = +1$ / $-1$ ($\le 1.5\times 10^{-15}$) |
| 2D AIII ($L_i, \mathbb{Z}\oplus\mathbb{Z}$) | 4 bilayer phases | — | — | $\|[I_2\otimes\eta, S_H]\| \le 1.4\times 10^{-14}$ | $(0,0),\;(-1,0),\;(-1,+1),\;(-1,-1)$ exact |

- **Homotopy path to Hermitian limit ($\lambda \in [0, 1]$, $H_\lambda = H_{\text{Herm}} + \lambda H_{\text{NH}}$):** $\nu_{\text{Pf}} \equiv -1$ at all 6 points with $\min_\lambda \mu_{\text{res}} = 0.5767$ (AII) and $0.5510$ ($\text{AII}^\dagger$).
- **2D Class AII Non-Hermitian Heterostructure ($8\times 8$, $M=1.0$ inside $|x|,|y|\le 1.6$, $M=2.8$ outside, NH $= 0.35$, disorder $= 0.1$):** The lowest-$|\operatorname{Re} E|$ eigenmode sits at $E = -0.1450 - 0.0256i$ with **90.7%** of its probability weight on the interface ring; sweeping $x_0 \in [-3.5, 3.5]$ switches $\nu_{\text{Pf}}(x_0)$ from $+1 \to -1 \to +1$ at the domain walls ($x_0 \approx \pm 1.75$), where $\mu_{\mathbb{R}}$ drops from $0.521$ to $0.071$.

### 8.2 Suites 4–5: 1D and 3D Odd-Dimensional Single-Block and Doubled Markers

- **1D Class AIII ($\text{CS}$, disordered balanced gain/loss SSH, $N=18$, $\gamma=0.55$):** Single-block $\widetilde{L}_\kappa^{\text{CS}}$ is strictly Hermitian ($\|\widetilde{L} - \widetilde{L}^\dagger\| = 0.0$), yielding $\nu = 0$ (trivial, gap $0.4545$) and $\nu = -1$ (topological, gap $0.3667$). On a 24-unit-cell domain wall ($\gamma = 0.45$), the complex interface mode at $E = 0.0000 + 0.4500i$, $\langle x\rangle = 0.50$ shifts the $s_0 = 0$ crossing to $x_0 = 2.35$ (exact prediction $0.50 + 0.45/0.25 = 2.30$), whereas setting $s_0 = 0.45$ gives a crossing at $x_0 = 0.55$.
- **1D $\mathbb{Z}_2$ and $\mathbb{Z}_2\oplus\mathbb{Z}_2$ classes ($N=18$, strong NH):**
  - 1D D (doubled $S_H$ det): $+1$ / $-1$ ($\operatorname{im} = 1.8\times 10^{-15}$);
  - 1D $\text{D}^\dagger$ & dual 1D AI($L_i$) (single-block strictly real $M^{\text{D}^\dagger}$): $\sigma_{\min} = 0.8052 / 0.3988$, $\nu = +1$ / $-1$;
  - 1D DIII (doubled $S_H$ Pf): $+1$ / $-1$ ($\operatorname{im} \le 8.6\times 10^{-15}$);
  - 1D $\text{DIII}^\dagger$ (single-block strictly Hermitian skew-symmetric $\widetilde{L}^{\text{CS}}$, $\|\widetilde{L}-\widetilde{L}^\dagger\| = \|\widetilde{L}+\widetilde{L}^T\| = 0.0$): gap $0.7823 / 0.5611$, $\nu = +1$ / $-1$;
  - 1D BDI($L_i$) ($\mathbb{Z}_2\oplus\mathbb{Z}_2$ $\eta$-split $S_H$): all four phases $(+,+), (-,+), (+,-), (-,-)$ recovered with $\|[I_2\otimes\eta, S_H]\| \le 8.3\times 10^{-14}$.
- **3D Non-Hermitian Topological Insulators ($4\times 4\times 4$ BHZ, 256 orbitals, strong NH $= 0.35$–$0.40$):**
  - 3D AII (single-block real determinant, $\|\mathcal{R}_3 M \mathcal{R}_3^{-1} - M\| = 0.0$): $\sigma_{\min} = 1.5290 / 0.3199$, $\nu = +1$ / $-1$ ($\operatorname{im} \le 6.4\times 10^{-16}$);
  - 3D AIII (single-block strictly Hermitian CS, err $= 0.0$): gap $1.5972 / 0.2867$, $\nu = 0$ / $-1$;
  - 3D $\text{AII}^\dagger$ (doubled $S_H$ off-diagonal det, $L=4$): gap $1.5464 / 0.3283$, $\nu = +1$ / $-1$ ($\operatorname{im} \le 5.0\times 10^{-15}$).

### 8.3 Suites 6–7: Crystalline Localizers, Non-Normal Bound Sharpness, Exceptional Points, and $\rho$-Convergence

- **1D Inversion ($S H S = H$, $N=41$ defect chain with symmetric inhomogeneous loss):** Single-copy $\widetilde{L}_{E_0}^{S,\text{NH}}$ jumps $\zeta = +0.5 \to -0.5$ ($\Delta\zeta = -1$) across the center defect mode at $\operatorname{Re} E = 0$; at $\kappa = 0.03$, $\mu_{\text{res}} = 0.3325 \ge \sqrt{g_r^2 - \kappa\|[X,H]\|} = 0.1985$ verifies Eq. (16).
- **1D $\mathcal{P}$-pseudo-Hermitian inversion ($S H^\dagger S = H$, antisymmetric gain/loss):** Single-copy $\widetilde{L}_{E_0}^{S,\text{pH}}$ is strictly Hermitian (err $= 0.0$), jumping $\zeta = +0.5 \to -0.5$ across $\operatorname{Re} E = 0$.
- **2D $C_4$-symmetric non-Hermitian $\pi$-flux BBH insulator ($7\times 7$ symmetric gauge with center defect and radial loss):** $\|[\Sigma_{C_4}, L]\| = 0.0$, Chern number $= 0.0$, while the four rotation-sector markers $(\zeta_0, \zeta_1, \zeta_2, \zeta_3)$ jump from $(-0.5, +0.5, 0, 0)$ at $E_0 = -0.4$ to $(+0.5, -0.5, 0, 0)$ at $E_0 = +0.4$ across the lossy center defect mode at $E = 0 - 0.2767i$.
- **Non-normal perturbation sharpness (Suite 7):** On a strongly sheared Class AII localizer ($\mu_{\mathbb{R}} = 0.5470$ vs. $\mu_{\text{res}} = 0.054674$, a $10.0\times$ non-normality ratio), (i) the Theorem 2 rank-1 perturbation of norm $\mu_{\text{res}} = 0.054674$ closes the line gap identically (post-perturbation $\sigma_{\min}(L+\delta L_* - i s_* I) < 10^{-14}$ and $\min|\operatorname{Re}\lambda| = 3.55\times 10^{-9}$, consistent with 2nd-order Kramers splitting $O(\sqrt{\varepsilon_{\text{mach}}})$), (ii) a physical Class-AII Hamiltonian perturbation of norm $0.160$ ($3.4\times$ smaller than $\mu_{\mathbb{R}}$) closes the line gap along the straight-line path ($\min|\operatorname{Re}\lambda| = 0.0000$), demonstrating $\mu_{\mathbb{R}}$ is insufficient, and (iii) across 30 random Class-AII perturbations of norm $\delta = 0.5\,\mu_{\text{res}}$, every trial maintains $\mu_{\text{res}}' \ge 0.04466 > 0.5\,\mu_{\text{res}}$ and satisfies the Lipschitz bound (7) ($\max \|\Delta S_H\| = 0.1274 \le 30.24$).
- **Exceptional-point (EP) test (Suite 7):** A defective 2D Class AII topological insulator containing an exact 2nd-order EP (algebraic multiplicity $8 >$ geometric multiplicity $4$ at $E = 2.5$) satisfies Theorem 1 to $\|S^2 - I\| = 2.6\times 10^{-14}$, $\sigma_{\min}(S_H) = 1.0000$, and returns exact $\nu_{\text{Pf}} = -1$.
- **Finite-volume $\rho$-independence (Suite 7):** On an $N=30$ 1D Class D non-Hermitian chain, $\nu_{\text{D}} = -1$ is identically constant across $\rho \in \{4, 6, 8, 10, 12, 14.5\}$ ($\dim \mathcal{H}_\rho = 16 \dots 60$), with the localizer line gap saturating smoothly at $0.735$.

---

## 9. Scope, Weakest Step, and What Remains Open

- **Scope:** Applies to all bounded, short-range ($\alpha > d+2$) line-gapped non-Hermitian tight-binding Hamiltonians (real or imaginary line gap) in the $\text{AZ}$ and $\text{AZ}^\dagger$ classes in $d=1,2,3$ and the few sublattice or pseudo-Hermitian cases listed in Table 5.2, and to order-2 symmetries reversing a coordinate and 2D $C_n$ rotations. Theorem 5(1) and 5(3) rely on the cited Hermitian and class-A proofs.
- **Weakest step:**
  1. For computational efficiency on very large sparse 2D/3D matrices, Constructions I and IV require the Riesz matrix sign function $S = \operatorname{sgn}_{\mathbb{R}}(L)$ (evaluated densely via `scipy.linalg.signm` in our benchmarks, $O(m^3)$); developing a scalable sparse iterative or rational-contour Krylov solver for $\operatorname{sgn}_{\mathbb{R}}(L)$ and $\operatorname{Pf}(i W^\dagger S_H)$ on million-degree-of-freedom photonic Maxwell discretizations remains an important numerical-linear-algebra step (single-block Hermitian Constructions II and C2 admit direct sparse inertia without computing $S$).
  2. The explicit partition-of-unity constant $c_1 = (24\sqrt{13}\,C_\phi)^{-1}$ in Eq. (21) is rigorous but conservative (as in CKSB Theorem 1), and the single-block Construction II/III gap bound scales as $g_r^{5/2}/(\|H\|^{1/2}\|[D,H]\|)$ rather than optimizing the spatial-overlap geometry of the partition.
- **What remains open:**
  0. Most of the 38 classes with an additional sublattice or pseudo-Hermitian symmetry: explicit marker formulas and tests; general point groups.
  1. **Point-gapped** (non-line-gapped) non-Hermitian symmetry classes in the 38-fold table (where $H$ cannot be deformed to Hermitian without breaking symmetry and the non-Hermitian skin effect dominates).
  2. **Unbounded differential operators** (3D dispersive/radiative Maxwell equations with PMLs) combined with $\mathbb{Z}_2$ / crystalline non-Hermitian localizers via resolvent/spectral truncation.
  3. **Non-symmorphic, glide/screw, and 3D higher-order/fragile crystalline groups** (e.g., $C_2\mathcal{T}$ fragile non-Hermitian topology, magnetic space groups) and fast sparse Pfaffian/sign-function solvers for $S_H$.

---

## 10. References

1. A. Cerjan, L. Koekenbier, and H. Schulz-Baldes, *Spectral localizer for line-gapped non-hermitian systems*, J. Math. Phys. **64**, 082102 (2023), [`arXiv:2303.09626`](https://arxiv.org/abs/2303.09626).
2. A. Cerjan and T. A. Loring, *Tutorial: Classifying Photonic Topology Using the Spectral Localizer and Numerical K-Theory*, APL Photonics **9**, 111102 (2024), [`arXiv:2411.03515`](https://arxiv.org/abs/2411.03515).
3. K. Kawabata, K. Shiozaki, M. Ueda, and M. Sato, *Symmetry and Topology in Non-Hermitian Physics*, Phys. Rev. X **9**, 041015 (2019), [`arXiv:1812.09133`](https://arxiv.org/abs/1812.09133).
4. N. Doll and H. Schulz-Baldes, *Skew localizer and $\mathbb{Z}_2$-flows for real index pairings*, Adv. Math. **392**, 108038 (2021), [`arXiv:2101.09226`](https://arxiv.org/abs/2101.09226).
5. A. Cerjan, T. A. Loring, and H. Schulz-Baldes, *Local Markers for Crystalline Topology*, Phys. Rev. Lett. **132**, 073803 (2024), [`arXiv:2310.01398`](https://arxiv.org/abs/2310.01398).
6. T. A. Loring and H. Schulz-Baldes, *Finite volume calculation of K-theory invariants*, New York J. Math. **23**, 1111 (2017), [`arXiv:1701.07455`](https://arxiv.org/abs/1701.07455).
7. T. A. Loring and H. Schulz-Baldes, *The spectral localizer for even index pairings*, J. Noncommut. Geom. **14**, 1 (2020), [`arXiv:1802.04517`](https://arxiv.org/abs/1802.04517).
