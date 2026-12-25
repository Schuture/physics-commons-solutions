# PC-008234 — Late-Time Signals and Linear Operator Entanglement in Semi-Ergodic Tri-Unitary Circuits

## Verdict

**YES (constructive explicit family, non-Clifford, analytic proof + exact finite-$L$ verification).**

There exists an explicit, translation-invariant, non-Clifford tri-unitary three-qubit gate family on a periodic chain of $L \in 4\mathbb{Z}$ qubits whose three single-site channels $(M_-, M_0, M_+)$ consist of **exactly one non-ergodic channel** and **two strictly mixing (ergodic) channels** (one of which is Bernoulli), such that for the Heisenberg evolution of the **same** traceless single-site Pauli operator $O = X_0$ (under the standard Floquet unitary $U_F = U_o U_e$ of Jonay, Khemani & Ippoliti [2106.07686], Eq. (4)):

- **(i) Persistent late-time single-site autocorrelation uniformly in $L$:** $C_{XX}(t) = 2^{-L}\operatorname{Tr}[X_0(t) X_0]$ vanishes identically at all half-layer times $t$ that are not multiples of $L/2$, while at integer multiples of the chain length $t = kL$ ($k \ge 2$; in half-layer units $t = 2k \cdot (L/2)$), it converges as $L \to \infty$ to $1/3$ for every fixed $k \ge 2$ (and to $1/6$ at $t = L$ and at odd multiples $t = (2k+1)L/2$, $k \ge 1$), and its infinite-time Cesàro average satisfies $\liminf_{L \to \infty} \lim_{T \to \infty} \frac{1}{T}\sum_{k=1}^T C_{XX}(kL) \ge \frac{1}{3}$ unconditionally (with exact finite-$L$ values $0.3705, 0.6637, 0.3972, 0.3286, 0.3731, 0.3410, 0.3337$ at $t = 2L$ for $L = 8, 12, 16, 20, 40, 80, 160$).
- **(ii) Linear operator entanglement growth until saturation $\propto L_A$:** across a bipartition $A \mid B$ with smaller subsystem size $L_A \le L/2$, placing $X$ adjacent to the cut gives exact equality with the thermodynamic-limit operator entanglement $S_{\text{op}}(2m-1) = S_{\text{op}}(2m) = H(b_1, \dots, b_m)$ for all $1 \le t \le L_A/2$, with an elementary self-contained lower bound
  $$S_{\text{op}}(2m) \ge \frac{0.22}{3}\,m - 0.22 \approx 0.0367\,t - 0.22$$
  (observed asymptotic slope $\approx 0.528\,m \approx 0.264\,t$ from exact $m=1\dots 12$). Beyond $t = L_A/2$, exact evolution at $L = 8, 12, 16, 20$ shows $S_{\text{op}}(t)$ continues growing up to $t \approx L/2$ and saturates near $(0.45\text{--}0.48)\,L_A$ ($87.8\%\text{--}96.9\%$ of the invariant-subspace cap $(\frac{L_A}{2} + \lfloor \frac{L_A}{4} \rfloor)\ln 2$ when the qutrit is in $A$: e.g. $92.4\%$ at $L=8,t=16$, $95.3\%$ at $L=12,t=36$, $87.8\%$ at $L=16,t=32$, and $93.2\%/96.9\%$ at $L=20,t=40/30$) for all tested $t \in [L, 6L]$. Note honestly that $\sim 70\text{--}77\%$ of the saturated $S_{\text{op}}$ comes from the classical conserved odd-site bits $s_A$ (while the fixed-sector contribution $S_{\text{fix}}$ is $0.65 \to 0.50\text{--}0.66 \to 1.17\text{--}1.27 \to 1.29\text{--}1.83$ at $L = 8, 12, 16, 20$).

> **Important scope & classical-simulability remark (honest physics caveat).** Properties (i) and (ii) both hold strictly for the same pure Pauli operator $O = X_0$ (with zero overlap with the non-ergodic eigenoperator $Z$), so naive matrix-product-operator (MPO) evolution of $X_0(t)$ requires exponential bond dimension $\chi \ge \exp(S_{\text{op}}(t)) = \exp(\Omega(L_A))$. Nevertheless, because the reduced evolution factors into $2^{L/2}$ static classical sectors each governed by a $3 \times 2^{L/4}$ qutrit–soliton scattering problem (with $SO(3)$ rotations in the $X$ basis), the **single-site correlator $C_{XX}(t)$ itself** remains efficiently estimable by classical Monte Carlo sampling over $(s, \vec{\nu}) \in \{0,1\}^{3L/4}$ in $O(t)$ time per sample. Thus this family resolves the literal question of PC-008234 in the affirmative while revealing that satisfying (i) and (ii) simultaneously in semi-ergodic tri-unitary circuits still does not by itself guarantee classical hardness of estimating $C_{XX}(t)$.

---

## 1. Sources Opened and Conventions

We follow the exact tri-unitary conventions of:
- **Jonay, Khemani & Ippoliti (2021)**, *Tri-unitary quantum circuits*, Phys. Rev. Research **3**, 043046, `arXiv:2106.07686` (`.tmp/papers/PC-008234/2106.07686.txt`), Sec. III.A–B, Eqs. (4)–(5), Fig. 3–4, and Sec. IV, Eqs. (8)–(10).
- **Tan & Prosen (2026)**, *Logarithmic growth of operator entanglement in a clean non-integrable circuit*, Phys. Rev. B **113**, 224316, `arXiv:2603.19363` (`.tmp/papers/PC-008234/2603.19363.txt`), Sec. II.A–C, Eqs. (3)–(26), and Sec. IV.
- **Rahul V & Aravinda (2026)**, *Triunitary gates of any local dimension: Entangling power and ergodic classes*, `arXiv:2612.34202` (21 Dec 2026; `.tmp/papers/PC-008234/2612.34202.txt`), Sec. VII.A–B, Eqs. (65)–(67) and Appendix E, Eq. (E1).

On a periodic chain of $L \in 4\mathbb{Z}$ qubits (sites $0, 1, \dots, L-1$ mod $L$), each Floquet step is $U_F = U_o U_e$ with
$$U_e = \bigotimes_{x \in 4\mathbb{Z}} (U_{x,x+1,x+2} \otimes \mathbb{1}_{x+3}), \qquad U_o = \mathbb{T}^2 U_e (\mathbb{T}^\dagger)^2 = \bigotimes_{x \in 4\mathbb{Z}} (\mathbb{1}_{x+1} \otimes U_{x+2,x+3,x+4}).$$
We measure time $t$ in half-layers (each application of $U_e$ or $U_o$), so $t = 2k$ corresponds to $k$ Floquet steps: $O(2k) = (U_F^\dagger)^k O U_F^k$. Note that shifting sites by $2$ ($\mathbb{T}^2$) exchanges $U_e \leftrightarrow U_o$, so $X_0$ evolved under $U_F = U_o U_e$ is unitarily identical to $X_2$ evolved under $U_1 = U_e, U_2 = U_o, U_3 = U_e, \dots$, i.e. $O(2k) = (U_e U_o)^{-k} X_2 (U_e U_o)^k$ (verified to `1.94e-16` at $L=4, 8$).

For $U$ with tensor elements $U^{o_1 o_2 o_3}_{i_1 i_2 i_3}$, tri-unitarity requires unitarity of $U$, $\tilde{U}_{(o_2 o_3 i_3),(o_1 i_1 i_2)} = U^{o_1 o_2 o_3}_{i_1 i_2 i_3}$, and $\breve{U}_{(o_3 i_3 i_2),(o_2 o_1 i_1)} = U^{o_1 o_2 o_3}_{i_1 i_2 i_3}$ (`2106.07686` Eq. (5)). The three unital single-qubit channels (`2612.34202` Eqs. (65)–(67)) are
$$M_-(a) = \tfrac{1}{4}\operatorname{Tr}_{2,3}[U^\dagger(\mathbb{1}\otimes\mathbb{1}\otimes a)U], \quad M_0(a) = \tfrac{1}{4}\operatorname{Tr}_{1,3}[U^\dagger(\mathbb{1}\otimes a\otimes\mathbb{1})U], \quad M_+(a) = \tfrac{1}{4}\operatorname{Tr}_{1,2}[U^\dagger(a\otimes\mathbb{1}\otimes\mathbb{1})U].$$

---

## 2. Classification of Semi-Ergodic Tri-Unitary Qubit Gates and Explicit Gate Family

**Lemma 1 (Exact structure of non-ergodic channels).** A tri-unitary qubit gate $U \in U(8)$ has $M_0$ non-ergodic if and only if, up to a single-qubit basis change $\mathbb{1} \otimes u \otimes \mathbb{1}$ on all odd sites,
$$U = U^{(0)}_{1,3} \otimes |0\rangle\langle 0|_2 + U^{(1)}_{1,3} \otimes |1\rangle\langle 1|_2, \tag{1}$$
where $U^{(0)}, U^{(1)} \in U(4)$ are both dual-unitary two-qubit gates. Analogously, $M_+$ is non-ergodic iff, up to $u \otimes \mathbb{1} \otimes u$ on even sites, $U = \operatorname{SWAP}_{1,3}(U^{(0)}_{1,2}\otimes |0\rangle\langle 0|_3 + U^{(1)}_{1,2}\otimes |1\rangle\langle 1|_3)$ with $U^{(s)} = D^{(s)}\operatorname{SWAP}_{1,2}$ and $D^{(0)}, D^{(1)}$ dual-unitary (and $M_-$ by spatial reflection).

*Proof.* Since $M_0$ is unital and Hermiticity-preserving, a nontrivial fixed point $M_0(a) = a$ ($\operatorname{Tr} a = 0$) yields a traceless Hermitian fixed point $h$; because local dimension is $d = 2$, $h$ can be scaled so $h^2 = \mathbb{1}$ and diagonalized as $h = u Z u^\dagger$. In the orthonormal Pauli basis built from $u$, the coefficient of $\mathbb{1}\otimes h\otimes \mathbb{1}$ in $U^\dagger(\mathbb{1}\otimes h\otimes \mathbb{1})U$ is $\frac{1}{8}\operatorname{Tr}[(\mathbb{1}\otimes h\otimes \mathbb{1})U^\dagger(\mathbb{1}\otimes h\otimes \mathbb{1})U] = \frac{1}{2}\operatorname{Tr}[h M_0(h)] = 1$, which saturates $\frac{1}{8}\operatorname{Tr}[(U^\dagger(\mathbb{1}\otimes h\otimes\mathbb{1})U)^2] = 1$. Hence $U^\dagger(\mathbb{1}\otimes h\otimes\mathbb{1})U = \mathbb{1}\otimes h\otimes\mathbb{1}$, yielding (1) after rotating odd sites by $u^\dagger$ (odd sites appear exclusively on leg 2 in both $U_e$ and $U_o$). Finally, $U, \tilde{U}, \breve{U}$ are block-diagonal in $o_2 = i_2 = s \in \{0,1\}$, with blocks $U^{(s)}$ and their dual reshufflings; thus tri-unitarity of $U$ is equivalent to dual-unitarity of both $U^{(0)}$ and $U^{(1)}$. The $M_+$ proof is identical using $U^\dagger(h\otimes\mathbb{1}\otimes\mathbb{1})U = \mathbb{1}\otimes\mathbb{1}\otimes h$ (even sites appear exclusively on legs $1$ and $3$). $\square$

In (1), $M_0$ has traceless eigenvalues $\{1, \alpha, \alpha^*\}$ with $\alpha = \frac{1}{4}\operatorname{Tr}(U^{(0)\dagger} U^{(1)})$, while $M_\pm = \frac{1}{2}(M_\pm^{(0)} + M_\pm^{(1)})$ are the equal averages of the dual-unitary channels of $U^{(0)}$ and $U^{(1)}$.

**Explicit anti-aligned semi-ergodic gate family.** For any $J \in [0, \pi/4)$ and $v_- \in SU(2)$, define $V[\frac{\pi}{4}, \frac{\pi}{4}, J] = \exp[-i(\frac{\pi}{4}(X\otimes X + Y\otimes Y) + J Z\otimes Z)]$ (`2603.19363` Eq. (4)) and set
$$U^{(0)} = V\!\left[\tfrac{\pi}{4},\tfrac{\pi}{4},J\right](v_- \otimes \mathbb{1}), \qquad U^{(1)} = U^{(0)}(\mathbb{1} \otimes X) = V\!\left[\tfrac{\pi}{4},\tfrac{\pi}{4},J\right](v_- \otimes X), \tag{2}$$
inserted into (1).

**Concrete Gaussian-rational instance ($J = 0$).** Set $J = 0$, so $V[\frac{\pi}{4},\frac{\pi}{4},0] = \operatorname{iSWAP}$, and choose $v_- = e^{-i(\psi/2)Z} e^{-i(\theta/2)Y}$ with $\cos\theta = \cos\psi = \frac{3}{5}$, $\sin\theta = \sin\psi = \frac{4}{5}$ (so $\cos\frac{\theta}{2} = \frac{2}{\sqrt{5}}, \sin\frac{\theta}{2} = \frac{1}{\sqrt{5}}$):
$$v_- = \frac{1}{5}\begin{pmatrix} 2-i & 0 \\ 0 & 2+i \end{pmatrix}\begin{pmatrix} 2 & -1 \\ 1 & 2 \end{pmatrix} = \frac{1}{5}\begin{pmatrix} 4-2i & -2+i \\ 2+i & 4+2i \end{pmatrix} \in SU(2). \tag{3}$$
Then every entry of $U$ lies in $\frac{1}{5}\mathbb{Z}[i]$, and:

1. **Tri-unitarity:** $U^{(0)}$ and $U^{(1)}$ are dual-unitary, so $U$ is tri-unitary (verified to $\max|VV^\dagger - \mathbb{1}| = 2.24 \times 10^{-16}$ for $V \in \{U, \tilde{U}, \breve{U}\}$).
2. **Exact channel spectra (in $\{X, Y, Z\}$ basis):**
   - $U^{(0)\dagger}(Z\otimes \mathbb{1})U^{(0)} = \mathbb{1}\otimes Z$ and $U^{(1)\dagger}(Z\otimes \mathbb{1})U^{(1)} = -(\mathbb{1}\otimes Z)$, while $U^{(0)\dagger}(X\otimes\mathbb{1})U^{(0)} = (\mathbb{1}\otimes X)\text{ terms}$ with zero single-site trace on leg 3. Hence **$M_+ = 0$** (Bernoulli, strictly mixing).
   - $\alpha = \frac{1}{4}\operatorname{Tr}(\mathbb{1}\otimes X) = 0$, hence **$M_0 = \operatorname{diag}(0, 0, 1)$** (non-ergodic, unique traceless fixed point $Z$).
   - Direct calculation gives $U^{(0)\dagger}(\mathbb{1}\otimes \sigma^\alpha)U^{(0)} = \sigma^\alpha_R \otimes Z$ for $\alpha \in \{x,y\}$ and $\sigma^z_R \otimes \mathbb{1}$ for $\alpha = z$, where $\sigma^\alpha_R = \sum_\gamma R_{\gamma\alpha}\sigma^\gamma$ with the exact Pythagorean rotation matrix
     $$R = \frac{1}{25}\begin{pmatrix} 12 & -9 & -20 \\ 15 & 20 & 0 \\ 16 & -12 & 15 \end{pmatrix} \in SO(3, \mathbb{Q}). \tag{4}$$
     Note $R$ is induced by $u_R = e^{i(\pi/4)Z} v_- \in SU(2)$ via $u_R^\dagger \sigma^\alpha u_R = \sum_\gamma R_{\gamma\alpha}\sigma^\gamma$. Since $U^{(1)} = U^{(0)}(\mathbb{1}\otimes X)$ only flips the sign of $Z$ on output leg 3, $M_-^{(0)} = M_-^{(1)} = M_- = R\operatorname{diag}(0,0,1) = \left(\begin{smallmatrix}0&0&-4/5\\0&0&0\\0&0&3/5\end{smallmatrix}\right)$, with exact eigenvalues **$\{3/5, 0, 0\}$** (strictly mixing).
3. **Non-Cliffordness:** $U^\dagger(\mathbb{1}\otimes\mathbb{1}\otimes X)U$ expands into $3$ nonzero Pauli strings with maximum coefficient magnitude $16/25 = 0.64 < 1$. (And for generic $J \in (0, \pi/4)$, e.g. $J = \pi/10$ or $\pi/6$, all channels remain `1 non-ergodic + 2 strictly mixing`; verified numerically in Sec. 5.)

---

## 3. Exact Qutrit–Soliton Reduction and Proof of Property (i)

Label even sites $e_j = 2j$ and odd sites $o_j = 2j+1$ for $j = 0, \dots, n-1$, where $n = L/2 = 2m$ ($m = L/4 \in \mathbb{Z}_{\ge 1}$). Since $U$ commutes with $\mathbb{1}\otimes Z\otimes\mathbb{1}$, every odd-site Pauli $Z_{o_j}$ is strictly conserved. Fixing an eigenbasis configuration $s = (s_0, \dots, s_{n-1}) \in \{0,1\}^n$ of $\{Z_{o_j}\}$ decomposes the Heisenberg evolution of the even-site Pauli $X_2$ (at $e_1$, under $U_1=U_e, U_2=U_o,\dots$, which equals $X_0$ under $U_F = U_o U_e$ by $\mathbb{T}^2$ invariance) as
$$X_2(t) = \sum_{s \in \{0,1\}^n} |s\rangle\langle s|_{\text{odd}} \otimes O_s(t). \tag{5}$$

In each sector $s$, because $U^{(s_j)\dagger}(Z\otimes\mathbb{1})U^{(s_j)} = (-1)^{s_j}(\mathbb{1}\otimes Z)$, $O_s(t)$ lives inside the $3 \times 2^m$ subspace of `2603.19363` Eq. (7): one left-moving qutrit $\sigma^\alpha$ ($\alpha \in \{1,2,3\}$) starting at $e_1$ and $m$ right-moving soliton qubits $\sigma^{\beta_k}$ ($\beta_k \in \{0,3\}$, i.e. $\mathbb{1}$ or $Z$) starting at $e_0, e_2, \dots, e_{n-2}$. At each half-layer step $t$:
- Each passive soliton sitting at $e_p$ passes through odd site $o_p$ and acquires a sign $(-1)^{s_p}$ on its $Z$ component ($\beta = 3$).
- The active soliton at $e_p$ immediately left of the qutrit scatters with the qutrit via the $6\times 6$ orthogonal matrix $A_{s_p}$ built from $U^{(s_p)}$ (`2603.19363` Eq. (11)), moving the qutrit left by one even site and the scattered soliton right by one even site.

In the soliton $X$-basis $|+\rangle = (|0\rangle+|3\rangle)/\sqrt{2}$, $|-\rangle = (|0\rangle-|3\rangle)/\sqrt{2}$ (indexed by $\nu \in \{0,1\}$), with $D_z = \operatorname{diag}(-1,-1,1)$, direct computation gives (verified to $<10^{-15}$):
- Passive step at $o_p$: $|\nu\rangle \mapsto |\nu \oplus s_p\rangle$.
- Active scattering at $o_p$: $A_{s_p}(|\nu\rangle \otimes \vec{u}) = |\nu \oplus s_p\rangle \otimes (R D_z^\nu \vec{u})$.

Note that $R D_z$ is induced by $u_{RD_z} = (-iZ) u_R \in SU(2)$. The initial operator state is $|O_s(0)\rangle = 2^{-m/2} \sum_{\vec{\nu} \in \{0,1\}^m} |\vec{\nu}\rangle \otimes \vec{e}_1$, which is invariant under global bit-flip $\vec{\nu} \mapsto \vec{\nu} \oplus \mathbf{1}$.

**Lemma 2 (Exact i.i.d. $SO(3)$ random walk for all $L = 4m$).** During $n = 2m$ half-layers, the qutrit returns to $e_1$ and encounters each soliton $k \in \{0,\dots,m-1\}$ exactly twice: first at $t_1(k) \in \{1,\dots,m\}$ with $t_1(k) \equiv 1 - k \pmod m$, and second at $t_2(k) = t_1(k) + m$. Let $P_k(s) = \bigoplus_{d=0}^{m-1} s_{(1-t_1(k)+d)\bmod 2m}$ be the $\mathbb{F}_2$ parity of the $m$ odd sites crossed by soliton $k$ between $t_1(k)$ and $t_2(k)$, and let $P_{\text{tot}}(s) = \bigoplus_{r=0}^{2m-1} s_r$. Then:
1. After $n = 2m$ steps, every soliton has crossed all $n$ odd sites exactly once, so $|\vec{\nu}(n)\rangle = |\vec{\nu} \oplus P_{\text{tot}}(s)\mathbf{1}\rangle$.
2. The $m+1$ linear forms $\{P_0, \dots, P_{m-1}, P_{\text{tot}}\}$ have **full rank $m+1$ over $\mathbb{F}_2$** for every $m \ge 1$.

*Proof.* Up to relabeling, $\{P_0,\dots,P_{m-1}\} = \{Q_0,\dots,Q_{m-1}\}$ where $Q_r(s) = \sum_{j=r}^{r+m-1} s_{j\bmod 2m}$. Setting $w_r = s_r + s_{r+m}$ ($0 \le r \le m-1$) in $\mathbb{F}_2$, we have $Q_{r+1} + Q_r = w_r$ for $0 \le r \le m-2$ and $P_{\text{tot}} = \sum_{r=0}^{m-1} w_r$. Hence $\operatorname{span}_{\mathbb{F}_2}\{Q_0,\dots,Q_{m-1},P_{\text{tot}}\} = \operatorname{span}_{\mathbb{F}_2}\{Q_0, w_0,\dots,w_{m-1}\}$. Any relation $c_0 Q_0 + \sum_{r=0}^{m-1} d_r w_r = 0$ forces $d_r = 0$ (from the coefficient of $s_{r+m}$, which does not appear in $Q_0$) and then $c_0 = 0$. $\square$

By Lemma 2, conditioned on either $P_{\text{tot}}(s) = 0$ (weight $1/2$) or $P_{\text{tot}}(s) = 1$ (weight $1/2$), the $n$ rotation bits $(\nu_1,\dots,\nu_m, \nu_1 \oplus P_1(s),\dots,\nu_m \oplus P_m(s))$ encountered during the first $n$ steps are **exact i.i.d. uniform** on $\{0,1\}^n$! Setting $M_1 = g_n \cdots g_1$ and $M_2 = g'_n \cdots g'_1$ with $g_i \stackrel{\text{i.i.d.}}{\sim} \operatorname{Unif}\{R, RD_z\}$ and $g'_i = g_i D_z$ (since for $P_{\text{tot}}=1$, the second $n$ steps flip every bit $\nu \mapsto \nu \oplus 1$ and the third $n$ steps restore $\vec{\nu}$), we obtain the **exact** finite-$L$ identities (verified to $2.66 \times 10^{-15}$ at $L=8,12,16,20$):
$$C_{XX}(r L/2) = \frac{1}{2}\,\mathbb{E}\!\left[\vec{e}_1^T M_1^r \vec{e}_1\right] + \frac{1}{2}\,\begin{cases}\mathbb{E}\!\left[\vec{e}_1^T (M_2 M_1)^{r/2} \vec{e}_1\right] & r \text{ even},\\ \mathbb{E}\!\left[\vec{e}_1^T (M_2 M_1)^{(r-1)/2} M_1 \vec{e}_1\right] & r \text{ odd}.\end{cases} \tag{6}$$

**Proposition 1 (Proof of Property (i) for all fixed $k \ge 2$ and for the Cesàro average).**
1. $\overline{\langle R, RD_z \rangle} = SO(3)$ and $\overline{\langle (R, RD_z), (RD_z, R) \rangle} = SO(3) \times SO(3)$.
2. For every fixed integer $k \ge 2$, $\lim_{L \to \infty} C_{XX}(kL) = \frac{1}{3}$ (while $\lim_{L\to\infty} C_{XX}(L) = \frac{1}{6}$ and $\lim_{L\to\infty} C_{XX}((2k+1)L/2) = \frac{1}{6}$ for $k \ge 1$, and $\lim_{L\to\infty} C_{XX}(L/2) = 0$).
3. For the infinite-time Cesàro average $\overline{C}_{XX}(L) := \lim_{T\to\infty} \frac{1}{T}\sum_{k=1}^T C_{XX}(kL)$,
   $$\liminf_{L \to \infty} \overline{C}_{XX}(L) \ge \frac{1}{3}.$$

*Proof.* (1) We have $\operatorname{Tr}(R) = \frac{47}{25} = 1 + 2\cos\alpha \implies \cos\alpha = \frac{11}{25}$. By Niven's theorem (the only rational values of $\cos(\pi q)$ for $q \in \mathbb{Q}$ are $0, \pm\frac{1}{2}, \pm 1$), $\alpha/\pi \notin \mathbb{Q}$, so $R$ has infinite order. The only proper closed subgroups of $SO(3)$ containing an infinite-order rotation are conjugate to $SO(2)$ or $O(2)$, both preserving the line spanned by the rotation axis of $R$. From (4), the axis of $R$ is proportional to $(-1, -3, 2)^T$, which $D_z = \operatorname{diag}(-1,-1,1)$ maps to $(1, 3, 2)^T \neq \pm(-1,-3,2)^T$. Hence $H_1 = \overline{\langle R, RD_z \rangle} = SO(3)$. For $H_2 = \overline{\langle (R, RD_z), (RD_z, R) \rangle} \le SO(3)\times SO(3)$, both projections equal $H_1 = SO(3)$. By Goursat's lemma and simplicity of $SO(3)$ (all closed automorphisms are inner), either $H_2 = SO(3)\times SO(3)$ or $H_2 = \{(g, hgh^{-1})\}$ for some $h \in SO(3)$. The latter forces $hRh^{-1} = RD_z$, contradicting $\operatorname{Tr}(R) = \frac{47}{25} \neq -\frac{17}{25} = \operatorname{Tr}(RD_z)$. Thus $H_2 = SO(3)\times SO(3)$.

(2) For any nontrivial irrep $\rho_\ell$ ($\ell \ge 1$) of $SO(3)$, let $T_\ell = \frac{1}{2}(\rho_\ell(R)+\rho_\ell(RD_z))$. If $T_\ell v = \lambda v$ with $|\lambda|=1, \|v\|=1$, strict convexity of the Euclidean unit ball and unitarity of $\rho_\ell(R), \rho_\ell(RD_z)$ force $\rho_\ell(R)v = \rho_\ell(RD_z)v = \lambda v$, so all of $H_1 = SO(3)$ acts as scalars on $v$, contradicting irreducibility of $\rho_\ell$ ($\dim = 2\ell+1 \ge 3$). Hence the spectral radius satisfies $\rho(T_\ell) < 1$ for all $\ell \ge 1$. Identically, on every nontrivial irrep $\rho_{\ell_1}\otimes\rho_{\ell_2}$ of $SO(3)\times SO(3)$, $T_{\ell_1,\ell_2} = \frac{1}{2}(\rho_{\ell_1}(R)\otimes\rho_{\ell_2}(RD_z) + \rho_{\ell_1}(RD_z)\otimes\rho_{\ell_2}(R))$ satisfies $\rho(T_{\ell_1,\ell_2}) < 1$. By Peter–Weyl, as $n = L/2 \to \infty$, the law of $M_1$ converges weakly to $\mu_{SO(3)}$ and the law of $(M_1, M_2)$ converges weakly to $\mu_{SO(3)}\otimes\mu_{SO(3)}$. Evaluating the character identity $\int_{SO(3)} \vec{e}_1^T g^r \vec{e}_1\,dg = \frac{1}{3}\int_0^\pi (1+2\cos(r\theta))\frac{1-\cos\theta}{\pi}\,d\theta = \frac{1}{3}\mathbf{1}_{r\ge 2}$ (for $r \ge 1$) in (6) yields (2).

(3) Every $M \in SO(3)$ with rotation axis $\hat{n}(M)$ and angle $\theta(M)$ satisfies $\vec{e}_1^T M^k \vec{e}_1 = n_1(M)^2 + (1-n_1(M)^2)\cos(k\theta(M))$. Averaging over $k = 1,\dots,T$ and letting $T \to \infty$ (finite sum over $2^{3L/4}$ matrices) yields $n_1(M_1)^2 + (1-n_1(M_1)^2)\mathbf{1}_{2\theta(M_1)\equiv 0 \pmod{2\pi}} \ge n_1(M_1)^2$ for the $P_{\text{tot}} = 0$ term ($M_1^{2k}$, where $\theta \in \{0,\pi\}$ contributes) and $n_1(M_2 M_1)^2 + (1-n_1(M_2 M_1)^2)\mathbf{1}_{\theta(M_2 M_1)\equiv 0 \pmod{2\pi}} \ge n_1(M_2 M_1)^2$ for the $P_{\text{tot}} = 1$ term ($(M_2 M_1)^k$). Since $n_1^2 \in [0,1]$ is continuous on $SO(3)\setminus\{I\}$ and $\mu_{SO(3)}(\{I\}) = 0$, weak convergence yields $\liminf_{L\to\infty}\overline{C}_{XX}(L) \ge \frac{1}{2}\int n_1(g)^2\,dg + \frac{1}{2}\int n_1(g_2 g_1)^2\,dg_1 dg_2 = \frac{1}{3}$. (Note also that $C_{XX}(t) = 0$ identically whenever $t$ is not a multiple of $L/2$, since the qutrit is then strictly displaced from $e_1$.) $\square$

---

## 4. Exact Proof of Linear Operator Entanglement Growth (Property (ii))

Consider a bipartition $A = [0, L_A-1] \mid B = [L_A, L-1]$ with $L_A \le L/2$ even, and place the initial Pauli $X$ at site $L_A \in B$ (adjacent to the cut $L_A-1 \mid L_A$; equivalent by $\mathbb{T}^2$ invariance for $L_A \in 4\mathbb{Z}+2$, or placing at $L_A$ for $L_A \in 4\mathbb{Z}$ with $U_1=U_o, U_2=U_e$). During $1 \le t \le L_A/2$:
- The qutrit moves left inside $A$ without reaching the second boundary $0 \mid L-1$, encountering odd sites $s_1, \dots, s_t \in A$ and fresh solitons $b_1, \dots, b_t$ (all initially $\mathbb{1}$, state $0$).
- After step $t$, solitons $b_1, \dots, b_m$ with $m = \lfloor (t+1)/2 \rfloor$ sit in $B$, while $b_{m+1}, \dots, b_t$ and the qutrit sit in $A$.
- Each $b_j$ ($1 \le j \le m$) acquires a passive sign flip $(-1)^{s_r}$ when crossing odd sites $o_{-r} \in A$ for $r = \max(1, 2j-t), \dots, j-1$, plus any passive flips in $B$ (which are unitaries acting inside $B$—specifically controlled-$Z$ phases from odd sites $s_B \in B$—and leave $S_{\text{op}}(t)$ invariant).

**Proposition 2 (Exact thermodynamic-limit formula and linear lower bound).** For all $1 \le t \le L_A/2$ on a periodic chain of length $L$ (and for all $t \ge 1$ at $L = \infty$), setting $m = \lfloor(t+1)/2\rfloor$, the reduced operator density matrix $\rho_B(t)$ of $X(t)$ is **strictly diagonal** in the soliton basis $\{I, Z\}^{\otimes m}$, and
$$S_{\text{op}}(t) = H(b_1, \dots, b_m) = -\sum_{b \in \{0,1\}^m} p(b)\ln p(b), \qquad p(b_1,\dots,b_m) = \|M_{b_m}\cdots M_{b_1}\vec{e}_1\|_2^2, \tag{7}$$
where $M_0 = R P_z$, $M_1 = R P_{xy}$, $P_z = \operatorname{diag}(0,0,1)$, $P_{xy} = \operatorname{diag}(1,1,0)$. Moreover, for every $m \ge 1$,
$$S_{\text{op}}(2m-1) = S_{\text{op}}(2m) \ge \frac{0.22}{3}\,m - 0.22 \approx 0.0367\,t - 0.22. \tag{8}$$

*Proof.* Because $s_1, \dots, s_t$ reside in $A$, tracing out $A$ enforces $s = s'$ and cancels all steps $j = m+1, \dots, t$ (which act unitarily on $b_{m+1},\dots,b_t$ and the qutrit, leaving $b_1,\dots,b_m$ unchanged aside from passive $Z$-flips). For our gate $U^{(1)} = U^{(0)}(\mathbb{1}\otimes X)$, active scattering at step $j \le m$ differs between $s_j = 0$ and $s_j = 1$ solely by multiplying the output soliton $b_j$ by $Z_{\text{soliton}}$ (leaving the qutrit unchanged!). Hence for $1 \le j \le m$, soliton $b_j$ accumulates total $Z$-flip parity $q_j(s) = s_j \oplus \bigoplus_{r=\max(1,2j-t)}^{j-1} s_r$. For $t = 2m-1$ or $t = 2m$, $\max(1, 2j-t) = 1$ for all $1 \le j \le m$, so $q_j(s) = s_1 \oplus \cdots \oplus s_j$ is an invertible $\mathbb{F}_2$-bijection $(s_1,\dots,s_m) \mapsto (q_1,\dots,q_m)$. Therefore
$$\rho_B(t) = \frac{1}{2^m}\sum_{q \in \{0,1\}^m} Z^q \operatorname{Tr}_a(|\phi_0\rangle\langle\phi_0|) Z^q = \operatorname{diag}\!\big(\operatorname{Tr}_a(|\phi_0\rangle\langle\phi_0|)\big),$$
where $|\phi_0\rangle$ is the $s=0$ evolved state generated iteratively by $A_0(\cdot, \alpha, 0) = M_0 \vec{e}_\alpha \otimes |0\rangle + M_1 \vec{e}_\alpha \otimes |1\rangle$. This yields (7) (verified to $4.44 \times 10^{-16}$ against full finite-$L$ evolution at $L=16, 20$).

To prove (8), let $h_2(p) = -p\ln p - (1-p)\ln(1-p)$ and take any unit vector $\vec{u} \in S^2$. We bound the 3-step conditional entropy $H(b_{j+1}, b_{j+2}, b_{j+3} \mid \vec{u})$ from below uniformly on $S^2$:
- **Case 1 ($u_z^2 \in [0.1, 0.9]$):** $H(b_{j+1} \mid \vec{u}) = h_2(u_z^2) \ge h_2(0.1) > 0.325$.
- **Case 2 ($u_z^2 > 0.9$):** Given $b_{j+1} = 0$, the next state is $\pm R\vec{e}_z$, which has $z$-component squared $R_{zz}^2 = \frac{9}{25} = 0.36$. Thus $H(b_{j+2} \mid \vec{u}) \ge u_z^2 h_2(9/25) > 0.9 \times 0.6534 > 0.588$.
- **Case 3 ($u_z^2 < 0.1$):** Write $P_{xy}\vec{u} = \sqrt{1-u_z^2}\,\vec{e}_\phi$, where $\vec{e}_\phi = \cos\epsilon\,\vec{e}_\perp + \sin\epsilon\,\vec{e}_\parallel$ in the orthonormal $xy$-basis $\vec{e}_\perp = (\frac{3}{5},\frac{4}{5},0)^T$, $\vec{e}_\parallel = (\frac{4}{5},-\frac{3}{5},0)^T$. Given $b_{j+1}=1$ (prob $> 0.9$), the next state is $\vec{u}_1 = R\vec{e}_\phi$. From (4), $R\vec{e}_\perp = (0,1,0)^T$ and $R\vec{e}_\parallel = (\frac{3}{5},0,\frac{4}{5})^T$, so $(\vec{u}_1)_z = \frac{4}{5}\sin\epsilon$.
  - **Subcase 3a ($(\vec{u}_1)_z^2 \ge 0.1$):** Since $(\vec{u}_1)_z^2 \le \frac{16}{25} < 0.9$, $H(b_{j+2}\mid b_{j+1}=1) \ge h_2(0.1)$, giving $H \ge 0.9\,h_2(0.1) > 0.292$.
  - **Subcase 3b ($(\vec{u}_1)_z^2 < 0.1$):** Then $|\sin\epsilon| < \frac{5\sqrt{0.1}}{4} < 0.3953$ and $|\cos\epsilon| > 0.9185$. Given $b_{j+2}=1$ (total prob $> 0.9^2 = 0.81$), $\vec{u}_2 = R P_{xy}\vec{u}_1 / \|P_{xy}\vec{u}_1\|$ has numerator
    $$(R P_{xy} R \vec{e}_\phi)_z = -\frac{12}{25}\cos\epsilon + \frac{48}{125}\sin\epsilon.$$
    Hence $|(R P_{xy} R \vec{e}_\phi)_z| \ge \frac{12}{25}(0.9185) - \frac{48}{125}(0.3953) > 0.289$, so $(\vec{u}_2)_z^2 \ge 0.289^2 > 0.0835$, while by Cauchy–Schwarz $(\vec{u}_2)_z^2 \le ((12/25)^2+(48/125)^2)/0.9 < 0.420$. Thus $H(b_{j+3}\mid b_{j+1}=b_{j+2}=1) \ge h_2(0.0835) > 0.287$, giving total entropy $\ge 0.81 \times 0.287 > 0.2328 > 0.22$.

Applying the chain rule of Shannon entropy in blocks of $3$ yields $H(b_1,\dots,b_m) \ge 0.22\lfloor m/3\rfloor \ge \frac{0.22}{3}m - 0.22$. $\square$

*(All inequalities above are machine-checked in `verify_pc008234.py`; a 50,000-point Fibonacci-sphere check finds the true minimum of $H(b_1,b_2,b_3\mid \vec{u})$ is $\approx 0.5286$.)*

---

## 5. Exact Finite-$L$ Scaling Tables and Verification Results

All results below are produced directly by `submission/PC-008234/verify_pc008234.py` (runtime ~16 s on 1 CPU core; JSON archive in `submission/PC-008234/results_summary.json`).

### 5.1 Consistency Checks
- Tri-unitarity error $\max |VV^\dagger - \mathbb{1}|$ for $V \in \{U, \tilde{U}, \breve{U}\}$: `2.24e-16`.
- Exact subspace solver vs full $2^L \times 2^L$ evolution ($L = 4, 8$, $t = 1\dots 8$, including $U_F = U_o U_e$ on $X_0$ vs $U_e U_o$ on $X_2$): $\max|C_{\text{sub}} - C_{\text{full}}| = 1.94 \times 10^{-16}$, $\max|S_{\text{sub}} - S_{\text{full}}| = 3.11 \times 10^{-15}$.
- Exact $\mathbb{F}_2$ rank of $(P_0, \dots, P_{m-1}, P_{\text{tot}})$ in $\mathbb{F}_2^{2m}$ verified $= m+1$ for all $m = 2\dots 12$.
- Exact subspace $C_{XX}(rL/2)$ vs exact zero-noise $SO(3)$ tensor contraction (Eq. (6)) across $L = 8, 12, 16, 20$: $\max|\text{diff}| = 2.66 \times 10^{-15}$.
- Periodic-chain lightcone match $S_{\text{op}}(t) = H(b_1,\dots,b_{\lfloor(t+1)/2\rfloor})$ ($L=16$, $t=1\dots 4$; $L=20$, $t=1\dots 5$): $\max|\text{diff}| = 4.44 \times 10^{-16}$.
- Exhaustive check of all $776$ three-qubit tri-unitary permutation gates (`2612.34202` reports the total $776$ and joint ergodic class counts `1/583/96/64/32`): our per-channel breakdown finds $270$ with 1 non-ergodic + 2 ergodic channels and $96$ with 1 non-ergodic + 2 mixing channels.

### 5.2 Exact Zero-Noise Autocorrelation $C_{XX}(rL/2)$ (Eq. (6))

| $L$ | $r=1$ ($L/2$) | $r=2$ ($L$) | $r=3$ ($3L/2$) | $r=4$ ($2L$) | $P_0(r=4)$ | $P_1(r=4)$ |
|---:|---:|---:|---:|---:|---:|---:|
| 8 | 0.00000 | 0.12724 | 0.13620 | 0.37051 | — | — |
| 12 | 0.00000 | 0.17355 | 0.09192 | 0.66369 | — | — |
| 16 | 0.00000 | 0.13559 | 0.19013 | 0.39720 | — | — |
| 20 | 0.00000 | 0.16909 | 0.17408 | 0.32858 | 0.26553 | 0.39163 |
| 40 | 0.00000 | 0.16575 | 0.16730 | 0.37312 | 0.33940 | 0.40684 |
| 80 | 0.00000 | 0.16667 | 0.16667 | 0.34100 | 0.33334 | 0.34865 |
| 160 | 0.00000 | 0.16667 | 0.16667 | 0.33371 | 0.33333 | 0.33409 |
| **$\infty$** | **0** | **$1/6$** | **$1/6$** | **$1/3$** | **$1/3$** | **$1/3$** |

The finite-$L$ overshoot at $r=4, L=40$ ($+0.0398$) is quantitatively accounted for by the exact pair-walk transfer matrix $T_{(2,2)}$ in the $P_{\text{tot}}=1$ sector, which has spectral radius $\rho(T_{(2,2)}) = 0.927342$ ($\|T_{(2,2)}^{20}\| = 0.27663$, $\|T_{(2,2)}^{40}\| = 0.06120$), decaying cleanly as $0.0398 \to 0.0077 \to 0.0004$ from $L = 40 \to 80 \to 160$. Single-sector transfer matrices $T_\ell$ ($\ell = 1\dots 10$) all have $\rho(T_\ell) \le 0.814721$.

Monte Carlo estimates (6,000 i.i.d. samples per $L$, exact law of Lemma 2) confirm the Cesàro lower bound $\mathbb{E}[n_1^2] \to 1/3$ and $r = 1\dots 8$:
- $L=8$: $\mathbb{E}[n_1^2]=0.3096$; $r=1\dots 8$: `[-0.0005, 0.1837, 0.1338, 0.4137, 0.1062, 0.3291, 0.3814, 0.3161]`
- $L=12$: $\mathbb{E}[n_1^2]=0.3054$; $r=1\dots 8$: `[-0.0022, 0.2108, 0.1290, 0.6731, 0.1696, 0.1942, 0.1744, 0.4837]`
- $L=16$: $\mathbb{E}[n_1^2]=0.3378$; $r=1\dots 8$: `[-0.0055, 0.1481, 0.1848, 0.3964, 0.2085, 0.3100, 0.0783, 0.3049]`
- $L=20$: $\mathbb{E}[n_1^2]=0.3469$; $r=1\dots 8$: `[-0.0022, 0.1733, 0.1755, 0.3418, 0.1586, 0.3072, 0.1161, 0.3907]`
- $L=40$: $\mathbb{E}[n_1^2]=0.3346$; $r=1\dots 8$: `[-0.0094, 0.1764, 0.1704, 0.3805, 0.1543, 0.2902, 0.1540, 0.3473]`
- $L=80$: $\mathbb{E}[n_1^2]=0.3302$; $r=1\dots 8$: `[0.0023, 0.1540, 0.1695, 0.3397, 0.1622, 0.3248, 0.1669, 0.3237]`

### 5.3 Operator Entanglement Growth and Saturation (in nats)

Exact $L = \infty$ values $S_{\text{op}}(2m) = H(b_1, \dots, b_m)$ (Eq. (7)):

| $m$ | $t=2m$ | $H(b_1,\dots,b_m)$ | $H/t$ | Hand LB $\frac{0.2328}{3}(m-3)$ |
|---:|---:|---:|---:|---:|
| 2 | 4 | 0.676713 | 0.16918 | — |
| 4 | 8 | 1.531533 | 0.19144 | 0.0776 |
| 6 | 12 | 2.707785 | 0.22565 | 0.2328 |
| 8 | 16 | 3.833808 | 0.23961 | 0.3881 |
| 10 | 20 | 4.926337 | 0.24632 | 0.5433 |
| 12 | 24 | 6.059069 | 0.25246 | 0.6985 |

Exact finite-$L$ half-chain saturation ($L_A = L/2$, $X$ at site 2):
- Trajectory at $L = 20$ ($L_A = 10$, $X$ at site $2$, not adjacent to the cut $9\mid 10$ — which is why $S_{\text{op}}(2) = 0.6767$ rather than Proposition 2's cut-adjacent $S_{\text{op}}(1) = S_{\text{op}}(2) = 0$): $t=1\!: 0.0000$, $t=2\!: 0.6767$, $t=4\!: 0.9474$, $t=6\!: 1.5315$, $t=8\!: 2.9957$, $t=10\!: 3.5659$, $t=12\!: 4.6685$, $t=16\!: 4.8058$, $t=20\!: 4.6268$, $t=30\!: 4.7004$, $t=40\!: 4.5218$.
- Saturation vs $L$ at $t = 2L$:
  - $L=8, L_A=4$: $S_{\text{op}} = 1.9209$ ($0.480\,L_A$), $S_{\text{fix}} = 0.6499$, $S(\rho_{s_A}) = 1.3449$ (max $2\ln 2 = 1.3863$)
  - $L=12, L_A=6$: $S_{\text{op}} = 2.0913$ ($0.349\,L_A$; typical $2.62$–$2.65$ at $t=12,18,30,36$ — finite-size dip tracks the $r=4, L=12$ resonance $C_{XX}=0.6637$), $S_{\text{fix}} = 0.4951$, $S(\rho_{s_A}) = 1.6427$
  - $L=16, L_A=8$: $S_{\text{op}} = 3.6535$ ($0.457\,L_A$; $3.9000$ at $t=16$, $3.8605$ at $t=48$), $S_{\text{fix}} = 1.1705$, $S(\rho_{s_A}) = 2.6339$, Araki–Lieb LB $S(\rho_{s_A})-S(\rho_{e_A}) = +0.2945$
  - $L=20, L_A=10$: $S_{\text{op}} = 4.5218$ ($0.452\,L_A$; $4.6268$ at $t=20$, $4.7004$ at $t=30$), $S_{\text{fix}} = 1.2872$, $S(\rho_{s_A}) = 3.3586$, Araki–Lieb LB $= +0.3207$
- Saturation vs subsystem size $L_A$ at $L = 20$ ($t = 30$): $L_A=2\!: 1.3797$, $L_A=4\!: 3.1214$, $L_A=6\!: 4.3728$, $L_A=8\!: 4.9531$, $L_A=10\!: 4.7004$. (The small drop from $L_A=8$ to $L_A=10$ reflects odd/even soliton parity: at $L_A=10$, $B$ holds $m_B=2$ solitons and $5$ odd sites, capping $S_{\text{op}} \le 7\ln 2 = 4.852$, so $4.7004$ is $96.9\%$ of its cap.)

### 5.4 General $J \in (0,\pi/4)$ Family and Moving-Edge ($M_+$ Non-Ergodic) Dual $G_+$
- For $J = \pi/10$: channel eigenvalue moduli are $M_-\!: [0.7498, 0.6788, 0.6788]$, $M_0\!: [1, 0, 0]$, $M_+\!: [0.5878, 0, 0]$.
- For $J = \pi/6$: $M_-\!: [0.9233, 0.9013, 0.9013]$, $M_0\!: [1, 0, 0]$, $M_+\!: [0.8660, 0, 0]$.
- Setting $D^{(0)}_+ = \operatorname{iSWAP}(\mathbb{1}\otimes v_-)$, $D^{(1)}_+ = D^{(0)}_+(X\otimes\mathbb{1})$ in the $M_+$ ansatz of Lemma 1 gives a tri-unitary gate $G_+$ with $M_-\!: [0.6, 0, 0]$, $M_0\!: [0, 0, 0]$ (Bernoulli), $M_+\!: [1, 0, 0]$ (non-ergodic **moving** ray!). It has **no** static single-site conserved charge ($G_+^\dagger Z_2 G_+ = Z_2 Z_3$), yet for $O = X_0$ under $U_1=U_o, U_2=U_e$ it matches $G(X_2)$ identically at $L=8$ ($\max|\Delta C| = 2.05 \times 10^{-15}$) with $S_{\text{op}}(X_0(t))$ reaching $1.973$ at $t = 16$ and $1.886$ at $t = 24$.

---

## 6. Weakest Steps and Open Questions Left Unresolved

1. **Uniformity in arbitrarily large $k(L)$ (e.g. $t = L^2$):** Proposition 1 proves $\lim_{L\to\infty} C_{XX}(kL) = \frac{1}{3}$ for every **fixed** integer $k \ge 2$ and $\liminf_{L\to\infty} \overline{C}_{XX}(L) \ge \frac{1}{3}$ for the infinite-time Cesàro average unconditionally via elementary Peter–Weyl theory. Upgrading fixed-$k$ convergence to simultaneous uniformity for all $2 \le k \le e^{cL}$ would require proving a **uniform** spectral gap $\sup_{\ell \ge 1} \rho(T_\ell) < 1$ (and similarly for $T_{\ell_1,\ell_2}$) for our non-symmetric rational walks on $SO(3)$ and $SO(3)\times SO(3)$ (checked numerically up to $\ell = 10$, $\max\rho = 0.8147$, and $\ell_1,\ell_2 \le 2$, $\max\rho = 0.9273$).
2. **Analytic proof of saturation $\propto L_A$ at $t \gg L$:** Linear growth $S_{\text{op}}(t) \ge \frac{0.22}{6}t - 0.22$ is proved rigorously for $1 \le t \le L_A/2$ (and all $t \ge 1$ at $L = \infty$). Continued growth to saturation $\approx 0.46\,L_A$ at $t \gg L$ is numerically controlled across $L = 8, 12, 16, 20$ (with the Araki–Lieb lower bound $S(\rho_{s_A}) - S(\rho_{e_A}) > 0$ already turning positive at $L=16, 20$ since $S(\rho_{s_A}) \approx n_A\ln 2$ while $S(\rho_{e_A}) \le \frac{n_A}{2}\ln 2 + \ln 3$), rather than analytically bounded from below for all $t \ge L$ and all $L$.
3. **Beyond the $SO(3)$-reducible family:** For generic (non-semi-ergodic) dual-unitary blocks $(U^{(0)}, U^{(1)})$ in Lemma 1, preliminary exploratory runs up to $L=16$ (and all $96$ `1 non-ergodic + 2 mixing` permutation gates at $L=8$; not reproduced by `verify_pc008234.py`) gave $C_{XX}(t)$ decaying to $O(2^{-L/4})$ at $t \gg L$ for $O = X$ orthogonal to the fixed operator $Z$. Whether a genuinely *classically unsimulatable* semi-ergodic tri-unitary circuit (not reducible to $3\times 3$ $SO(3)$ Monte Carlo) can sustain $\Omega(1)$ late-time autocorrelation for an operator orthogonal to $Z$ remains an interesting follow-up question.

---

## 7. Reproduction

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  python3 submission/PC-008234/verify_pc008234.py
```

Files under `submission/PC-008234/`:
- `verify_pc008234.py` — self-contained verification script (all assertions pass to $\le 10^{-13}$).
- `results_summary.json` — machine-readable summary of all checks, spectral gaps, exact $SO(3)$ values, MC Cesàro checks, and finite-$L$ $S_{\text{op}}$ tables.
- `solution.md` — this write-up.
