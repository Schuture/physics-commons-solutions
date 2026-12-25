# PC-010281: Bell Locality of Two-Spin Marginals of Translation-Invariant Ground States

**Verdict: `partial`.**

We neither prove the full von Selzam–Marquardt conjecture (`arXiv:2407.04673`) nor find a counterexample among translation-invariant (TI) states. Instead, we establish rigorous exact results (backed by standalone exact-rational certificates verified in `verify_all.py`, zero floating-point trust on any theorem step) that:

1. Reduce the conjecture in all dimensions $d \ge 1$ and all displacements $r \in \mathbb{Z}^d \setminus \{0\}$ to nearest-neighbor marginals of 1D infinite TI states (without finite-range or ground-state hypotheses), and close a subtle swap-symmetry gap in the proof of Theorem 1 of `arXiv:1208.5503` for $\mathcal{B}_{\mathrm{CHSH}} \le 2$ (Theorem 1).
2. Prove a self-contained zero-marginal 2-norm ball LHV lemma (cf. Lemma 1 of `arXiv:2302.04721`), a Grothendieck-ball contraction criterion ($s_1(T) \le v_c^{\mathrm{Wer}} = 1/K_G(3)$), and an exact rational ellipsoidal LHV certification scheme generating six certificates `P1`–`P6` covering anisotropic correlation boxes up to $s_1 \le 0.978561$ (Theorem 2).
3. Prove unconditional Bell locality for **all** projective measurements on $S^2$ (for all $d \ge 1$, all $r \neq 0$, all TI states $\omega$ with zero single-site marginals $\vec r_A = \vec r_B = 0$) in three explicit classes (Theorem 3):
   - all isotropic ($T = \pm v I_3$) and chiral twisted-isotropic ($T = \pm v R$, $R \in SO(3)$) states ($v \le 2/3 < v_1 < v_c^{\mathrm{Wer}}$);
   - all XXZ-symmetric (and axially twisted chiral XXZ) states with $t_z \ge 0$ (separable, hence local even for all POVMs) or with $|t_\perp| \ge |t_z|$ ($|t_\perp| \le 2/\pi < 0.6828 < v_1 < v_c^{\mathrm{Wer}}$);
   - **all** symmetric ($T = T^T$, i.e., Bell-diagonal in a common local basis — covering zero-marginal XYZ, XXZ, and XY states) and axially twisted chiral XXZ states ($T = U R_{\hat w}(\theta)\,\mathrm{diag}(t_\perp, t_\perp, t_z)\,U^T$) satisfying
     $$s_1(T) \le s_1^{(6)} = \frac{9785611521837}{10^{13}} \approx 0.978561.$$
   In particular, the exact 1D anisotropic XY ground state $H_{\mathrm{XY}} = -\sum_j [(1+\gamma)\sigma_j^x\sigma_{j+1}^x + (1-\gamma)\sigma_j^y\sigma_{j+1}^y]$ ($\gamma \in [0, 1]$) is provably Bell-local for all $0 \le \gamma \le 0.5498$ (equivalently coupling ratio $c_2/c_1 = (1-\gamma)/(1+\gamma) \ge 0.291$).
4. Exhibit an explicit exact rational **2-extendible** pure three-qubit witness (`witness_2ext_i3322.json`) violating $I_{3322} = +0.0161082691 > 0$ while satisfying $\mathrm{CHSH} \le 2$ (Proposition 4), proving that 2-symmetric extendibility alone does **not** imply Bell locality beyond CHSH; the equal-marginal constraint $\rho_A = \rho_B$ forced by translation invariance is essential.

All remaining open cases (nonzero marginals $\vec r_A = \vec r_B \neq 0$, general non-symmetric chiral $T \neq T^T$ with $s_1(T) > v_1$, and the near-Ising tail $s_1(T) \in (s_1^{(6)}, 1)$) are explicitly documented in Section 6. Exploratory numerical counterexample searches are summarized separately in Section 5 and are not proofs.

---

## 0. Notation and Basic Symmetries

Every two-qubit state $\rho$ admits the Bloch representation
$$\rho = \frac{1}{4}\!\left(I_4 + (\vec r_A \cdot \vec\sigma)\otimes I_2 + I_2 \otimes (\vec r_B \cdot \vec\sigma) + \sum_{\alpha,\beta=1}^3 T_{\alpha\beta}\,\sigma_\alpha \otimes \sigma_\beta\right),$$
where $\vec r_A, \vec r_B \in \mathbb{R}^3$ and $T \in \mathbb{R}^{3\times 3}$ is real. We call $\rho$ **zero-marginal** when $\vec r_A = \vec r_B = 0$. Let $s_1(T) \ge s_2(T) \ge s_3(T) \ge 0$ denote the singular values of $T$.

For local binary projective measurements along unit vectors $\hat x, \hat y \in S^2$ (with outcomes $a, b \in \{-1, +1\}$ and projectors $\Pi_{a|\hat x} = \frac{1}{2}(I_2 + a\,\hat x\cdot\vec\sigma)$), the outcome statistics are
$$P(a, b \mid \hat x, \hat y) = \frac{1}{4}\bigl(1 + a\,\hat x\cdot\vec r_A + b\,\hat y\cdot\vec r_B + ab\,\hat x^T T \hat y\bigr).$$
A state $\rho$ is **Bell-local** (for all projective measurements) if there exists a probability space $(\Lambda, \mu)$ and measurable local response functions $p_A(a \mid \hat x, \lambda), p_B(b \mid \hat y, \lambda) \in [0, 1]$ with $\sum_a p_A = \sum_b p_B = 1$ such that
$$P(a, b \mid \hat x, \hat y) = \int_\Lambda p_A(a \mid \hat x, \lambda)\,p_B(b \mid \hat y, \lambda)\,d\mu(\lambda) \qquad \forall \hat x, \hat y \in S^2,\; a, b \in \{-1, +1\}.$$
When $\vec r_A = \vec r_B = 0$, this is equivalent to realizing the correlator $E(\hat x, \hat y) = \hat x^T T \hat y$ with zero local averages $\mathbb{E}_\mu[A(\hat x, \lambda)] = \mathbb{E}_\mu[B(\hat y, \lambda)] = 0$, where $A(\hat x, \lambda), B(\hat y, \lambda) \in [-1, 1]$ (equivalently $\{-1, +1\}$ by independent local coin flips). Indeed, any LHV model for $E(\hat x, \hat y)$ with outputs $A, B \in \{-1, +1\}$ can be symmetrized by mixing $(A, B)$ with $(-A, -B)$ at equal weight $\frac{1}{2}$, leaving $AB$ unchanged and forcing both marginals to vanish identically.

**Two elementary closure properties for zero-marginal Bell locality:**
1. **$O(3) \times O(3)$ invariance:** If $T_0$ admits a zero-marginal LHV model for all $\hat x, \hat y \in S^2$, then so does $T = U T_0 V^T$ for any $U, V \in O(3)$, simply by feeding $\hat x' = U^T \hat x \in S^2$ and $\hat y' = V^T \hat y \in S^2$ into the model for $T_0$. (Here $O(3)$ acts at the level of measurement directions on $S^2$, which is a bijection for both proper rotations and reflections.)
2. **Coordinate-box downward closure and convexity:** If $T_0 = \mathrm{diag}(d_1, d_2, d_3)$ admits a zero-marginal LHV model, then so does $\mathrm{diag}(\alpha_1 d_1, \alpha_2 d_2, \alpha_3 d_3)$ for every $(\alpha_1, \alpha_2, \alpha_3) \in [-1, 1]^3$. Proof: to multiply row $k$ of $T_0$ by $\alpha_k \in [-1, 1]$ while preserving the other rows and zero marginals, Alice replaces her input $\hat x$ by $\hat x$ with probability $\frac{1+\alpha_k}{2}$ and by its reflection across the coordinate plane $\{u_k = 0\}$ with probability $\frac{1-\alpha_k}{2}$ (which replaces $x_k$ by $-x_k$ in expectation, giving $\alpha_k x_k$, while leaving $x_j$ unchanged for $j \neq k$). Doing this independently for $k = 1, 2, 3$ yields $\mathrm{diag}(\alpha_1 d_1, \alpha_2 d_2, \alpha_3 d_3)$. Moreover, the set of zero-marginal Bell-local correlation matrices is convex (by mixing LHV models).

Combining (1) and (2): certifying a zero-marginal LHV model for a single diagonal point $\mathrm{diag}(-x, -y, -y)$ ($x, y \ge 0$) certifies Bell locality for **every** zero-marginal two-qubit state whose correlation matrix $T$ satisfies $s_1(T) \le x$ and $s_2(T) \le y$ (since $s_3(T) \le s_2(T) \le y$).

---

## 1. Theorem 1: Universal 1D Reduction and Swap-Asymmetric CHSH No-Go

**Theorem 1.** Let $d \ge 1$, let $\omega$ be any translation-invariant (TI) state on the infinite spin-$1/2$ lattice $\mathbb{Z}^d$ (no finite-range or ground-state assumption is required), and let $r \in \mathbb{Z}^d \setminus \{0\}$. Let $\rho_r = \omega_{x, x+r}$ be the two-qubit reduced state on sites $x$ and $x+r$.
1. *(1D sublattice reduction.)* There exists a 1D infinite TI state $\omega_1$ on $\mathbb{Z}$ whose nearest-neighbor marginal equals $\rho_r$ on every bond $(j, j+1)$ ($j \in \mathbb{Z}$). In particular, $\vec r_A = \vec r_B$, and $\rho_r$ admits a $(1,2)$-TI extension $\rho_{0,1,2}$ with $\mathrm{Tr}_2(\rho_{0,1,2}) = \mathrm{Tr}_0(\rho_{0,1,2}) = \rho_r$, as well as $L$-site TI marginals $\rho_{0,\dots,L-1}$ for every $L \ge 2$.
2. *(Unconditional CHSH no-go without swap symmetry.)* $\mathcal{B}_{\mathrm{CHSH}}(\rho_r) := \max_{\hat a, \hat a', \hat b, \hat b' \in S^2} |\langle B_{\mathrm{CHSH}}\rangle_{\rho_r}| \le 2$, even when $\rho_r \neq \mathrm{SWAP}(\rho_r)$.

*Proof.*
(1) Define $\omega_1$ to be the restriction of $\omega$ to the 1D sublattice $\{x + k r : k \in \mathbb{Z}\} \subset \mathbb{Z}^d$, identifying site $k \in \mathbb{Z}$ with $x + kr \in \mathbb{Z}^d$. Because $r \neq 0$, these sites are pairwise distinct. Translation of $\omega_1$ by $+1$ corresponds to translation of $\omega$ by $+r$, under which $\omega$ is invariant; hence $\omega_1$ is a 1D TI state, and $\omega_{1; j, j+1} = \omega_{x+jr, x+(j+1)r} = \omega_{x, x+r} = \rho_r$ for every $j \in \mathbb{Z}$. Tracing $\omega_1$ to $\{0, 1, 2\}$ (resp. $\{0, \dots, L-1\}$) yields $\rho_{0,1,2}$ with $\mathrm{Tr}_2(\rho_{0,1,2}) = \rho_{0,1} = \rho_r = \rho_{1,2} = \mathrm{Tr}_0(\rho_{0,1,2})$ and single-site marginals $\rho_A = \rho_0 = \rho_1 = \rho_B$.

(2) Consider the three-qubit marginal $\rho_{0,1,2}$ of $\omega_1$, and relabel the middle qubit $1$ as the shared party paired with $0$ and $2$. By translation invariance, $\rho_{1,2} = \rho_r$ and $\rho_{0,1} = \rho_r$, so $\rho_{1,0} = \mathrm{SWAP}(\rho_r)$. Because swapping Alice and Bob merely exchanges $(\hat a, \hat a') \leftrightarrow (\hat b, \hat b')$ in the CHSH operator $B_{\mathrm{CHSH}}$, we have $\mathcal{B}_{\mathrm{CHSH}}(\rho_{1,0}) = \mathcal{B}_{\mathrm{CHSH}}(\mathrm{SWAP}(\rho_r)) = \mathcal{B}_{\mathrm{CHSH}}(\rho_{1,2}) = \mathcal{B}_{\mathrm{CHSH}}(\rho_r)$. By Toner–Verstraete monogamy of CHSH correlations (quoted as Eq. (1) in `arXiv:1208.5503`),
$$\mathcal{B}_{\mathrm{CHSH}}(\rho_{1,2})^2 + \mathcal{B}_{\mathrm{CHSH}}(\rho_{1,0})^2 \le 8,$$
whence $2\,\mathcal{B}_{\mathrm{CHSH}}(\rho_r)^2 \le 8$, i.e., $\mathcal{B}_{\mathrm{CHSH}}(\rho_r) \le 2$. $\square$

*Remark on `arXiv:1208.5503`.* The proof of Theorem 1 in `arXiv:1208.5503` (whose published Erratum added the requirement of a third independent qubit at distance $r$ to handle even finite periodic chains, citing `arXiv:1308.0131`) states that TI implies $\rho_{i,j}$ depends only on the unsigned distance $|i-j|$, and thus writes $\rho_{1,2} = \rho_{1,3}$ for sites $1 = x, 2 = x+r, 3 = x-r$. Strictly, TI only equates reduced states with the same *directed* displacement ($j - i = l - k$), giving $\rho_{1,3} = \mathrm{SWAP}(\rho_{1,2})$; for chiral/Dzyaloshinskii–Moriya states, $\rho_{1,3} \neq \rho_{1,2}$ in general. Swapping symmetry of $\mathcal{B}_{\mathrm{CHSH}}$ repairs the CHSH proof immediately, whereas for asymmetric Bell inequalities (such as $I_{3322}$), $\rho_{0,1,2}$ is **not** in general a $(1,2)$-symmetric extension of $\rho_r$ (only a $(1,2)$-TI extension satisfying $\mathrm{Tr}_2 \rho_{0,1,2} = \mathrm{Tr}_0 \rho_{0,1,2} = \rho_r$).

---

## 2. Theorem 2: Exact Ellipsoidal LHV Certification Framework

### Lemma 2.1 (Unit 2-Norm Ball of Zero-Marginal Full Correlators; cf. `arXiv:2302.04721`, Lemma 1)

*For every $m \ge 1$ and every matrix $R = [r_{xy}] \in \mathbb{R}^{m\times m}$ with Frobenius norm $\|R\|_F = (\sum_{x,y=1}^m r_{xy}^2)^{1/2} \le 1$, the correlation matrix $R$ is a convex combination of deterministic matrices $D_{a,b} = a b^T$ with $a, b \in \{-1, +1\}^m$. Consequently, $R$ admits a zero-marginal LHV model on $[m] \times [m]$.*

*Proof (self-contained for $N=2$, following Appendix B of `arXiv:2302.04721`).* For each $(a, b) \in \{-1, +1\}^m \times \{-1, +1\}^m$ with $a_1 b_1 = 1$, define $w_{a,b} = \sum_{x',y'=1}^m r_{x'y'} a_{x'} b_{y'}$. Flipping $a \mapsto -a$ preserves $(a_x a_{x'})(b_y b_{y'})$ while negating $a_1 b_1$, so the restricted sum equals half the unrestricted sum over all $2^{2m}$ pairs:
$$\sum_{a_1 b_1 = 1} (a_x a_{x'})(b_y b_{y'}) = \frac{1}{2}\sum_{a,b \in \{\pm 1\}^m} (a_x a_{x'})(b_y b_{y'}) = 2^{2m-1}\,\delta_{x,x'}\delta_{y,y'}.$$
Therefore,
$$R = \sum_{a_1 b_1 = 1} \frac{w_{a,b}}{2^{2m-1}}\,D_{a,b} = \sum_{a_1 b_1 = 1} \frac{|w_{a,b}|}{2^{2m-1}}\,D_{\mathrm{sgn}(w_{a,b})\,a,\,b}$$
(taking $\mathrm{sgn}(0) = +1$). By Cauchy–Schwarz and the same orthogonality relation,
$$\left(\sum_{a_1 b_1 = 1} \frac{|w_{a,b}|}{2^{2m-1}}\right)^2 \le \left(\sum_{a_1 b_1 = 1} \frac{1}{2^{4m-2}}\right)\left(\sum_{a_1 b_1 = 1} w_{a,b}^2\right) = \frac{1}{2^{2m-1}}\cdot 2^{2m-1}\sum_{x,y=1}^m r_{xy}^2 = \|R\|_F^2 \le 1.$$
Any remaining weight $1 - \sum_{a_1 b_1 = 1} |w_{a,b}| / 2^{2m-1} \ge 0$ is assigned to the zero matrix $0 = \frac{1}{2} D_{a_0, b_0} + \frac{1}{2} D_{-a_0, b_0}$, giving a valid convex combination of deterministic matrices $D_{a,b}$. Symmetrizing $(a,b) \leftrightarrow (-a,-b)$ forces zero marginals. $\square$

### Proposition 2.2 (Grothendieck-Ball Contraction Criterion)

*Let $v_c^{\mathrm{Wer}} = 1/K_G(3)$ be the critical projective-measurement visibility of the two-qubit Werner state $\rho_v = v|\psi^-\rangle\langle\psi^-| + (1-v)I_4/4$. Every zero-marginal two-qubit state $\rho$ with $s_1(T) = \|T\|_{\mathrm{op}} \le v_c^{\mathrm{Wer}}$ is Bell-local for all projective measurements on $S^2$.*

*Proof.* The Werner state $\rho_v$ is zero-marginal with correlation matrix $T_0 = -v I_3$, and by definition of $v_c^{\mathrm{Wer}}$ admits a (zero-marginal) LHV model for all projective measurements on $S^2$ whenever $0 \le v \le v_c^{\mathrm{Wer}}$. Taking $v = v_c^{\mathrm{Wer}}$, the $O(3) \times O(3)$ and coordinate-box closure properties from Section 0 yield a zero-marginal LHV model for every $T$ with $s_1(T) \le v_c^{\mathrm{Wer}}$. $\square$

**Verified lower bounds on $v_c^{\mathrm{Wer}}$ from opened sources:**
- **`arXiv:1609.06114` (Hirsch–Quintino–Vértesi–Navascués–Brunner):** Proves the closed-form lower bound
  $$v_c^{\mathrm{Wer}} \ge v_1 = \frac{999 \cdot 689}{10^6}\cos^4\!\left(\frac{\pi}{50}\right) \approx 0.682894162.$$
  Using $\cos x \ge 1 - x^2/2$ and $\pi < 3.1416$, `verify_all.py` certifies in exact `Fraction` arithmetic that $v_1 \ge 0.682892359 > \frac{6828}{10000} = 0.6828$. (Note: $v_1$ is strictly *less* than $0.6829$, so we strictly use $0.6828$.)
- **`arXiv:2302.04721` (Designolle–Iommazzo–Besançon–Knebel–Gelß–Pokutta):** States in Eq. (4) $v_c^{\mathrm{Wer}} \ge v_{\mathrm{low}} = \eta^2 \nu_2 v_0 \approx 0.6875$; the accompanying `DIB+23_sup.jl` evaluates this exact algebraic product to $0.6874583132193997 > 0.6874$ (strictly *less* than $0.6875$) and notes that the raw atom list is available upon request from the authors. We therefore anchor our primary certified statement on `arXiv:1609.06114`'s closed-form $v_1 > 0.6828$, and also verify the chord table for $v_{\mathrm{low}} > 0.6874$.

### Lemma 2.3 (Exact Ellipsoidal Inclusion and Certified Zero-Marginal LHV Box)

Let $V = \{v_1, \dots, v_m\} \subset \mathbb{Q}^3$ satisfy $\|v_i\|_2^2 = 1$ for all $i$ with all $2m$ points $\pm V$ distinct. Let $\mathcal{F}$ be a finite collection of ordered triples $f = (u_0, u_1, u_2)$ of vertices from $\pm V$, and let $a_1^2, a_2^2, t_1, t_2, \nu \in \mathbb{Q}_{>0}$ with $\nu < 1$. Suppose:
1. *(Closed outward-supporting surface covering $S^2$.)* For each $f = (u_0, u_1, u_2) \in \mathcal{F}$, setting $n_f = (u_1 - u_0) \times (u_2 - u_0)$ and $h_f = n_f \cdot u_0$, we have $h_f > 0$ and $n_f \cdot w \le h_f$ for all $w \in \pm V$. Every directed edge $(u_a, u_b)$ occurring in $\mathcal{F}$ appears once and its reverse $(u_b, u_a)$ also appears once in $\mathcal{F}$.
2. *(Ellipsoidal inclusion.)* For each $f \in \mathcal{F}$,
   $$a_1^2 n_{f,1}^2 + a_2^2 (n_{f,2}^2 + n_{f,3}^2) \le h_f^2.$$
3. *(Exact local decomposition up to 2-norm ball.)* Setting $P_{ij} = -(t_1 v_{i,1} v_{j,1} + t_2 (v_{i,2} v_{j,2} + v_{i,3} v_{j,3}))$, there exists a finite list of positive integers $w_\lambda > 0$, integer denominator $W_{\mathrm{denom}} > 0$ with $\sum_\lambda w_\lambda \le W_{\mathrm{denom}}$, and sign vectors $a^{(\lambda)}, b^{(\lambda)} \in \{-1, +1\}^m$ such that $X = \frac{1}{W_{\mathrm{denom}}}\sum_\lambda w_\lambda a^{(\lambda)} (b^{(\lambda)})^T$ satisfies
   $$\left(\frac{\nu}{1-\nu}\right)^2 \sum_{i,j=1}^m (P_{ij} - X_{ij})^2 \le 1.$$

Then every zero-marginal two-qubit state with $s_1(T) \le \nu a_1^2 t_1$ and $s_2(T) \le \nu a_2^2 t_2$ is Bell-local for all projective measurements on $S^2$.

*Proof.*
First, we show $\mathcal{E} := \{u \in \mathbb{R}^3 : u_1^2/a_1^2 + (u_2^2 + u_3^2)/a_2^2 \le 1\} \subseteq \mathrm{conv}(\pm V)$. Let $S = \bigcup_{f \in \mathcal{F}} T_f \subseteq \mathrm{conv}(\pm V)$ be the union of closed triangles $T_f = \mathrm{conv}(u_0, u_1, u_2)$, and let $\pi : S \to S^2$, $\pi(u) = u/\|u\|$, be radial projection (well-defined because $h_f > 0$ implies $0 \notin T_f$). Since $h_f = \det(u_0, u_1, u_2) > 0$, $\pi|_{T_f}$ is a homeomorphism onto a spherical triangle contained in an open hemisphere, lying strictly on the positive (left) side of the oriented great-circle arc from $\pi(u_0)$ to $\pi(u_1)$. Across any shared edge $(u_a, u_b)$ paired with its reverse $(u_b, u_a)$ in $T_g$, we have $\det(u_a, u_b, u_c) > 0$ and $\det(u_a, u_b, u_{c'}) = -\det(u_b, u_a, u_{c'}) < 0$, so the two projected triangles lie on opposite sides of the arc and together cover an open neighborhood of every interior edge point. Hence $\pi(S) \setminus \pi(\pm V)$ is both open and closed (by compactness of $S$) in the connected space $S^2 \setminus \pi(\pm V)$; since $S \neq \emptyset$, $\pi(S) \setminus \pi(\pm V) = S^2 \setminus \pi(\pm V)$, and compactness yields $\pi(S) = S^2$. (As an additional consistency check, `verify_all.py` confirms that two generic rays pierce the strict interior of exactly $1$ triangle each, confirming degree $1$ and connectedness.)

Now take any $u \in \mathcal{E} \setminus \{0\}$. Since $\pi(S) = S^2$, there exist $f \in \mathcal{F}$ and $\lambda > 0$ with $w = \lambda u \in T_f \subseteq \mathrm{conv}(\pm V)$, so $n_f \cdot w = h_f > 0$. By Cauchy–Schwarz and condition (2),
$$n_f \cdot u = \left(\frac{u_1}{a_1}\right)(a_1 n_{f,1}) + \left(\frac{u_2}{a_2}\right)(a_2 n_{f,2}) + \left(\frac{u_3}{a_2}\right)(a_2 n_{f,3}) \le \sqrt{a_1^2 n_{f,1}^2 + a_2^2(n_{f,2}^2+n_{f,3}^2)} \le h_f.$$
Thus $\lambda = h_f / (n_f \cdot u) \ge 1$, so $u = \frac{1}{\lambda} w + (1 - \frac{1}{\lambda}) 0 \in \mathrm{conv}(\pm V)$ (since $0 = \frac{1}{2} v_1 + \frac{1}{2}(-v_1) \in \mathrm{conv}(\pm V)$). Hence $\mathcal{E} \subseteq \mathrm{conv}(\pm V)$.

Second, write $\nu P = \nu X + (1-\nu) R$ with $R = \frac{\nu}{1-\nu}(P - X)$. Condition (3) says $\|R\|_F \le 1$, so Lemma 2.1 shows $R$ is a convex combination of deterministic matrices $a b^T$. Since $X$ is also a convex combination of deterministic matrices (placing the slack $1 - \sum w_\lambda / W_{\mathrm{denom}} \ge 0$ on $0$), so is $\nu P$. Symmetrizing $(a,b) \leftrightarrow (-a,-b)$ gives a zero-marginal LHV model $(\Lambda, \mu)$ with $\mathbb{E}_\mu[a_i(\lambda) b_j(\lambda)] = \nu P_{ij}$.

Third, set $D = \mathrm{diag}(a_1, a_2, a_2)$. For any $\hat x, \hat y \in S^2$, we have $D\hat x, D\hat y \in \mathcal{E} \subseteq \mathrm{conv}(\pm V)$, so there exist weights $p_i^\pm(\hat x), q_j^\pm(\hat y) \ge 0$ with $\sum_{i=1}^m (p_i^+ + p_i^-) = \sum_{j=1}^m (q_j^+ + q_j^-) = 1$ such that $D\hat x = \sum_i (p_i^+ - p_i^-) v_i$ and $D\hat y = \sum_j (q_j^+ - q_j^-) v_j$. Setting $\alpha_i(\hat x) = p_i^+ + p_i^-$ (and $\beta_j(\hat y) = q_j^+ + q_j^-$), Alice samples index $i$ with probability $\alpha_i(\hat x)$ and, given $i$, independently samples sign $\sigma_i \in \{+1, -1\}$ with $\Pr(\sigma_i = \pm 1 \mid i) = p_i^\pm / \alpha_i(\hat x)$ (so $\mathbb{E}[\sigma_i \mid i] = (p_i^+ - p_i^-)/\alpha_i(\hat x)$), outputting $\sigma_i a_i(\lambda)$; Bob samples $(j, \tau_j)$ analogously from $q_j^\pm(\hat y)$ and outputs $\tau_j b_j(\lambda)$. Their marginals vanish identically and their correlator is
$$\sum_{i,j} \alpha_i(\hat x)\beta_j(\hat y)\,\mathbb{E}[\sigma_i \mid i]\,\mathbb{E}[\tau_j \mid j]\,(\nu P_{ij}) = \sum_{i,j} (p_i^+ - p_i^-)(q_j^+ - q_j^-)\,(\nu P_{ij}) = (D\hat x)^T \bigl(\nu\,\mathrm{diag}(-t_1, -t_2, -t_2)\bigr) (D\hat y) = \hat x^T\,\mathrm{diag}(-\nu a_1^2 t_1, -\nu a_2^2 t_2, -\nu a_2^2 t_2)\,\hat y.$$
The closure properties in Section 0 extend this to all $T$ with $s_1(T) \le \nu a_1^2 t_1$ and $s_2(T) \le \nu a_2^2 t_2$. $\square$

### Theorem 2 (Six Exact Rational Certificates `P1`–`P6`)

Placing the exact pole $(1, 0, 0) \in V \subset \mathbb{Q}^3 \cap S^2$ (with rings parametrized by rational stereographic half-angle tangents so $\|v_i\|_2^2 = 1$ holds identically) enables anisotropic ellipsoids with $a_1^2 \approx 0.998$ and $a_2^2 \approx 0.88$, avoiding the isotropic $\eta^2$ blowup of $s_1$ near $1$. Running the single-threaded C blended pairwise conditional gradient solver `bpcg_cert.c` (adapted from Algorithm 2 of `arXiv:2302.04721`) and rounding weights conservatively to denominator $W_{\mathrm{denom}} = 10^9$ produces six exact rational certificates in `certs/P1.json.gz`–`P6.json.gz` (641,652 bytes total). Every condition of Lemma 2.3 is verified in exact Python arbitrary-precision `int` / `Fraction` arithmetic by `verify_all.py`:

| Cert | $m$ | Faces | Atoms | $a_1^2$ | $a_2^2$ | $(t_1, t_2)$ | $\nu$ | $\|P - X\|_F$ | Certified $(s_1^{(k)}, s_2^{(k)})$ | File bytes |
|---|---:|---:|---:|---|---|---|---|---|---|---:|
| `P1` | 59 | 232 | 2700 | `4883/5000` | `8969/10000` | `(3799/5000, 3133/5000)` | `99521/100000` | `4.711280e-3` | `(0.738466401, 0.559305572)` | 41,403 |
| `P2` | 59 | 232 | 3059 | `1971/2000` | `8841/10000` | `(83/100, 5407/10000)` | `49897/50000` | `2.015290e-3` | `(0.816279992, 0.477048122)` | 47,201 |
| `P3` | 59 | 232 | 2911 | `9893/10000` | `1753/2000` | `(9057/10000, 1041/2500)` | `99693/100000` | `3.014020e-3` | `(0.893258262, 0.363854128)` | 46,122 |
| `P4` | 84 | 332 | 5366 | `9953/10000` | `4401/5000` | `(1909/2000, 2931/10000)` | `12429/12500` | `5.592895e-3` | `(0.944617771, 0.256521256)` | 105,455 |
| `P5` | 111 | 440 | 7665 | `399/400` | `4409/5000` | `(1213/1250, 449/2000)` | `24909/25000` | `3.572449e-3` | `(0.964450575, 0.197243511)` | 189,678 |
| `P6` | 111 | 440 | 8815 | `9983/10000` | `7/8` | `(9837/10000, 1691/10000)` | `99647/100000` | `3.465211e-3` | `(0.978561152, 0.147440192)` | 211,793 |

Exact rational values of the endpoint `P6`:
$$s_1^{(6)} = \frac{9785611521837}{10^{13}} \approx 0.978561152, \qquad s_2^{(6)} = \frac{1179521539}{8 \cdot 10^9} \approx 0.147440192.$$

Consequently, by convexity and downward closure (Section 0), every zero-marginal two-qubit state whose ordered singular values $(s_1(T), s_2(T))$ lie in the lower convex hull of the anchor box $P_0^{\mathrm{box}} = [0, v_0]^2$ and $\{P_1, \dots, P_6\}$ (i.e., $s_1 \le s_1^{(6)}$ and $s_2 \le f(s_1)$ where $f$ is the piecewise-linear curve through $Q = (v_0, 0.62) \in P_0^{\mathrm{box}}$ and $P_1, \dots, P_6$) is Bell-local for all projective measurements on $S^2$.

---

## 3. Theorem 3: Unconditional Bell Locality for Zero-Marginal TI Classes

**Theorem 3.** Let $d \ge 1$, let $\omega$ be any TI state on $(\mathbb{C}^2)^{\otimes \mathbb{Z}^d}$, let $r \in \mathbb{Z}^d \setminus \{0\}$, and suppose $\rho_r$ is zero-marginal ($\vec r_A = \vec r_B = 0$) with correlation matrix $T$ and ordered singular values $s_1 \ge s_2 \ge s_3 \ge 0$.

1. **(Three-site open Heisenberg chain bound.)**
   - If $T = T^T$ is symmetric, then $s_1 + s_2 - \mathrm{sgn}(\det T)\,s_3 \le 2$ (with $s_1 + s_2 \le 2$ when $\det T = 0$).
   - If $T = -v R$ or $T = +v R$ for any $R \in SO(3)$ and $v \ge 0$ (covering all isotropic and chiral twisted-isotropic states), then $v \le \frac{2}{3}$ (and $v \le \frac{1}{3}$ in the $+vR$ case). Since $\frac{2}{3} < 0.6828 < v_1 \le v_c^{\mathrm{Wer}}$, $\rho_r$ is Bell-local for all projective measurements on $S^2$.

2. **(Anisotropic periodic-ring Jordan–Wigner XY bound.)** Suppose either (i) $T = T^T$ is symmetric, or (ii) $T$ is **axially twisted chiral XXZ**, meaning $T = U R_{\hat e_1}(\theta)\,\mathrm{diag}(t_1, t_\perp, t_\perp)\,V^T$ with $U, V \in O(3)$ and $V = U$ (equivalently $T = U R_{\hat w}(\theta)\,\mathrm{diag}(t_\perp, t_\perp, t_z)\,U^T$ where $\hat w$ is the $t_z$ principal axis and $R_{\hat w}(\theta) \in SO(3)$ fixes $\hat w$). Then for all $c_1, c_2 \ge 0$,
   $$c_1 s_1 + c_2 s_2 \le e_{\mathrm{XY}}(c_1, c_2) := \frac{1}{\pi}\int_0^\pi \sqrt{c_1^2 + c_2^2 + 2 c_1 c_2 \cos(2k)}\,dk.$$
   In particular, taking $c_1 = c_2 = 1$ yields $s_2 \le \frac{2}{\pi} \approx 0.636620 < 0.6828 < v_1 \le v_c^{\mathrm{Wer}}$.

3. **(Certified Bell-locality corollary.)** Under the hypothesis of (2) (any symmetric $T = T^T$ or any axially twisted chiral XXZ state), if $s_1(T) \le s_1^{(6)} \approx 0.978561$, then $\rho_r$ is Bell-local for all projective measurements on $S^2$.

4. **(XXZ-symmetry sub-corollary.)** If after untwisting, $T = \mathrm{diag}(t_\perp, t_\perp, t_z)$ (zero-marginal XXZ-symmetric or axially twisted chiral XXZ):
   - if $t_z \ge 0$, then $\rho_r$ is **separable** (hence Bell-local for all POVMs, not just projective measurements);
   - if $t_z < 0$ and $|t_\perp| \ge |t_z|$, then $s_1(T) = |t_\perp| \le 2/\pi < v_1$, so $\rho_r$ is Bell-local;
   - if $t_z < 0$ and $|t_z| \le s_1^{(6)}$, then $\rho_r$ is Bell-local by (3).

*Proof.*
By Theorem 1(1), pass to the 1D infinite TI state $\omega_1$ on $\mathbb{Z}$ with nearest-neighbor correlation matrix $T$ on every bond $(j, j+1)$ and zero single-site marginals.

**(1) Three-site open Heisenberg chain.** Writing $\vec S_j = \frac{1}{2}\vec\sigma_j$, $\vec S_{\mathrm{tot}} = \vec S_1 + \vec S_2 + \vec S_3$, and $\vec S_{13} = \vec S_1 + \vec S_3$, we have
$$H_3 := \vec\sigma_1\cdot\vec\sigma_2 + \vec\sigma_2\cdot\vec\sigma_3 = 4\vec S_2\cdot\vec S_{13} = 2\bigl(\vec S_{\mathrm{tot}}^2 - \vec S_{13}^2 - \vec S_2^2\bigr).$$
Since $\vec S_2^2 = \frac{3}{4}I$, $\vec S_{13}^2 \in \{0, 2\}$, and $\vec S_{\mathrm{tot}}^2 \in \{\frac{3}{4}, \frac{15}{4}\}$ (with $\vec S_{13} = 0$ forcing $\vec S_{\mathrm{tot}} = \frac{1}{2}$), the spectrum of $H_3$ lies in $[-4, +2]$:
$$-4I \le \vec\sigma_1\cdot\vec\sigma_2 + \vec\sigma_2\cdot\vec\sigma_3 \le 2I.$$
(Cross-checked by ED in `verify_all.py`.)
- For symmetric $T = T^T$, pick $U \in SO(3)$ with $U^T T U = \mathrm{diag}(t_1, t_2, t_3)$ and $|t_1| \ge |t_2| \ge |t_3|$. Conjugating every site by the $SU(2)$ unitary $W_U$ implementing $U^T$ gives $\tilde T_{12} = \tilde T_{23} = \mathrm{diag}(t_1, t_2, t_3)$. Additionally conjugating the middle site $2$ by a Pauli matrix in $\{I, \sigma_x, \sigma_y, \sigma_z\}$ flips any chosen pair of diagonal signs in both $\tilde T_{12}$ and $\tilde T_{23}$ simultaneously (preserving the product $t_1 t_2 t_3 = \det T$). Choose this Pauli matrix so the first two entries become $-s_1, -s_2$; then the third entry is $-\mathrm{sgn}(\det T)\,s_3$ (or $0$ if $\det T = 0$). Applying $\langle H_3 \rangle \ge -4$ gives $-2(s_1 + s_2 - \mathrm{sgn}(\det T)\,s_3) \ge -4$, i.e., $s_1 + s_2 - \mathrm{sgn}(\det T)\,s_3 \le 2$.
- For $T = \pm v R$ with $R \in SO(3)$, let $W_R \in SU(2)$ satisfy $W_R^\dagger \vec\sigma W_R = R\vec\sigma$. Define $V_1 = I$, $V_2 = W_R$, $V_3 = W_R^2$ (note $M_j = R^{j-1}$ satisfies $M_j (\pm v R) M_{j+1}^T = \pm v R^{j-1} R R^{-j} = \pm v I_3$). Thus the rotated three-qubit state $\tilde\rho_{123}$ has $\tilde T_{12} = \tilde T_{23} = \pm v I_3$. Then $-4 \le \langle H_3 \rangle_{\tilde\rho} = \pm 6v \le 2$, giving $v \le \frac{2}{3}$ (for $-vR$) and $v \le \frac{1}{3}$ (for $+vR$). Proposition 2.2 gives Bell locality since $\frac{2}{3} < 0.6828 < v_1 \le v_c^{\mathrm{Wer}}$.

**(2) Jordan–Wigner anisotropic XY bound.** First reduce $T$ to a common diagonal matrix $\tilde T = \mathrm{diag}(s_1, s_2, \pm s_3)$ on every bond $(j, j+1)$ via site-dependent $SU(2)$ unitaries $V_j$ (transforming $\vec\sigma_j \mapsto M_j \vec\sigma_j$ with $M_j \in SO(3)$):
- In case (i) ($T = T^T$), write $T = U\,\mathrm{diag}(t_1, t_2, t_3)\,U^T$ with $U \in SO(3)$ and $|t_1| \ge |t_2| \ge |t_3|$. Set $M_j = U^T$ for all $j \in \mathbb{Z}$, yielding $\mathrm{diag}(t_1, t_2, t_3)$ on every bond. Next apply a Pauli matrix $P \in \{I, \sigma_x, \sigma_y, \sigma_z\}$ on all odd sites $j$ (which flips any chosen pair of signs on every bond $(j, j+1)$, since every bond has one even and one odd endpoint) so that the first two entries equal $+s_1, +s_2 \ge 0$ on every bond.
- In case (ii) (axially twisted chiral XXZ), write $T = U R_{\hat e_1}(\theta)\,\mathrm{diag}(t_1, t_\perp, t_\perp)\,U^T$ (choosing $U \in SO(3)$ so the twisted plane is the $23$-plane; swap axes by a permutation in $SO(3)$ if $|t_\perp| > |t_1|$). Note that $R_{\hat e_1}(\phi)$ commutes with $\mathrm{diag}(t_1, t_\perp, t_\perp)$. Setting $M_j = R_{\hat e_1}(j\theta) U^T \in SO(3)$ on site $j$ (implemented by $V_j = e^{-i j \theta \sigma_1 / 2} W_U$, checking $e^{+i\phi\sigma_1/2}(\sigma_2, \sigma_3)e^{-i\phi\sigma_1/2} = (\cos\phi\,\sigma_2 - \sin\phi\,\sigma_3,\,\sin\phi\,\sigma_2 + \cos\phi\,\sigma_3)$) yields
  $$\tilde T_{j,j+1} = M_j T M_{j+1}^T = R_{\hat e_1}(j\theta) R_{\hat e_1}(\theta)\,\mathrm{diag}(t_1, t_\perp, t_\perp)\,R_{\hat e_1}(-(j+1)\theta) = \mathrm{diag}(t_1, t_\perp, t_\perp)$$
  on every bond $(j, j+1)$ (and $O(3)$ permutation moves the two largest singular values $s_1, s_2$ to the first two entries). Finally, applying one Pauli matrix in $\{I, \sigma_x, \sigma_y, \sigma_z\}$ on all odd sites makes both first entries equal to $+s_1, +s_2 \ge 0$ on every bond.

Let $\tilde\omega_1(\cdot) = \omega_1(V^\dagger(\cdot)V)$ be the transformed state on $\mathbb{Z}$ (still satisfying $\langle \sigma_j^x \sigma_{j+1}^x \rangle_{\tilde\omega_1} = s_1$ and $\langle \sigma_j^y \sigma_{j+1}^y \rangle_{\tilde\omega_1} = s_2$ for all $j \in \mathbb{Z}$). For any even integer $L \ge 4$ and any $c_1, c_2 \ge 0$, define the periodic XY Hamiltonian (indices mod $L$)
$$H_L^{\mathrm{PBC}} = -\sum_{j=1}^L \bigl(c_1 \sigma_j^x \sigma_{j+1}^x + c_2 \sigma_j^y \sigma_{j+1}^y\bigr).$$
Because $\|\sigma_L^x \sigma_1^x\|_{\mathrm{op}} = \|\sigma_L^y \sigma_1^y\|_{\mathrm{op}} = 1$,
$$-(L-1)(c_1 s_1 + c_2 s_2) = \bigl\langle H_L^{\mathrm{PBC}} + c_1 \sigma_L^x \sigma_1^x + c_2 \sigma_L^y \sigma_1^y \bigr\rangle_{\tilde\omega_1} \ge \lambda_{\min}\bigl(H_L^{\mathrm{PBC}}\bigr) - (c_1 + c_2).$$

We lower-bound $\lambda_{\min}(H_L^{\mathrm{PBC}})$ via the standard Jordan–Wigner transformation: set $\sigma_j^z = Z_j := 1 - 2n_j$, $\sigma_j^x = \bigl(\prod_{l<j} Z_l\bigr)(c_j^\dagger + c_j)$, and $\sigma_j^y = +i\bigl(\prod_{l<j} Z_l\bigr)(c_j^\dagger - c_j)$, where $\{c_j, c_k^\dagger\} = \delta_{jk}$, $\{c_j, c_k\} = 0$, $n_j = c_j^\dagger c_j$. Using $(c_j^\dagger + c_j)Z_j = c_j^\dagger - c_j$, $(c_j^\dagger - c_j)Z_j = c_j^\dagger + c_j$, $Z_L(c_L^\dagger + c_L) = -(c_L^\dagger - c_L)$, $Z_L(c_L^\dagger - c_L) = -(c_L^\dagger + c_L)$, and the conserved parity operator $P = \prod_{l=1}^L Z_l \in \{+1, -1\}$:
- for $1 \le j \le L-1$: $\sigma_j^x\sigma_{j+1}^x = (c_j^\dagger - c_j)(c_{j+1}^\dagger + c_{j+1})$ and $\sigma_j^y\sigma_{j+1}^y = -(c_j^\dagger + c_j)(c_{j+1}^\dagger - c_{j+1})$;
- for the boundary bond $(L, 1)$: $\sigma_L^x\sigma_1^x = -P(c_L^\dagger - c_L)(c_1^\dagger + c_1)$ and $\sigma_L^y\sigma_1^y = +P(c_L^\dagger + c_L)(c_1^\dagger - c_1)$.

Thus on each parity sector $P = \pm 1$,
$$H_L^{\mathrm{PBC}}\big|_{P=\pm 1} = -\sum_{j=1}^L \Bigl[(c_1 + c_2)(c_j^\dagger c_{j+1} + c_{j+1}^\dagger c_j) + (c_1 - c_2)(c_j^\dagger c_{j+1}^\dagger + c_{j+1} c_j)\Bigr]$$
with boundary condition $c_{L+1} = -P c_1$ (antiperiodic for $P = +1$, periodic for $P = -1$). Fourier-transforming $c_j = L^{-1/2}\sum_{k \in K_\pm} e^{ikj} c_k$ with $K_+ = \{\frac{(2n+1)\pi}{L} : 0 \le n < L\}$ and $K_- = \{\frac{2n\pi}{L} : 0 \le n < L\}$ yields
$$H_L^{\mathrm{PBC}}\big|_{P=\pm 1} = \sum_{k \in K_\pm \cap (0,\pi)} h_k + \sum_{k \in K_\pm \cap \{0,\pi\}} \bigl(-2(c_1+c_2)\cos k\bigr)\,n_k,$$
where for each pair $(k, -k)$ with $k \in (0, \pi)$,
$$h_k = -2(c_1+c_2)\cos k\,(n_k + n_{-k}) + 2i(c_1-c_2)\sin k\,(c_k^\dagger c_{-k}^\dagger - c_{-k} c_k).$$
On the odd-pair subspace $\{|10\rangle, |01\rangle\}$, $h_k$ equals $-2(c_1+c_2)\cos k\,I_2$. On the even-pair subspace $\{|00\rangle, |11\rangle\}$, $h_k$ is the $2\times 2$ Hermitian matrix $\begin{pmatrix} 0 & -2i(c_1-c_2)\sin k \\ 2i(c_1-c_2)\sin k & -4(c_1+c_2)\cos k \end{pmatrix}$ with eigenvalues $-2(c_1+c_2)\cos k \pm 2\varepsilon_k$, where
$$\varepsilon_k := \sqrt{(c_1+c_2)^2\cos^2 k + (c_1-c_2)^2\sin^2 k} = \sqrt{c_1^2 + c_2^2 + 2 c_1 c_2 \cos(2k)} \ge |(c_1+c_2)\cos k|.$$
Hence $h_k \ge \bigl(-2(c_1+c_2)\cos k - 2\varepsilon_k\bigr) I$, and for $k \in \{0, \pi\}$ we have $-2(c_1+c_2)\cos k\,n_k \ge \bigl(-(c_1+c_2)\cos k - \varepsilon_k\bigr) I$. Since $\sum_{k \in K_\pm} \cos k = 0$ for all even $L \ge 4$, summing over all modes yields
$$H_L^{\mathrm{PBC}}\big|_{P=\pm 1} \ge -\left(\sum_{k \in K_\pm} \varepsilon_k\right) I.$$
(Cross-checked against exact diagonalization for $L = 4, 6, 8$ in `verify_all.py`.) Dividing the inequality $-(L-1)(c_1 s_1 + c_2 s_2) \ge -\max_\pm \sum_{k \in K_\pm} \varepsilon_k - (c_1 + c_2)$ by $-(L-1)$ and letting $L \to \infty$ through even integers gives (by Riemann-sum convergence of the continuous integrand $\varepsilon_k$)
$$c_1 s_1 + c_2 s_2 \le \frac{1}{\pi}\int_0^\pi \varepsilon_k\,dk = e_{\mathrm{XY}}(c_1, c_2).$$
At $c_1 = c_2 = 1$, $\varepsilon_k = 2|\cos k|$, so $e_{\mathrm{XY}}(1, 1) = \frac{4}{\pi}$; since $s_1 \ge s_2$, this implies $2s_2 \le s_1 + s_2 \le \frac{4}{\pi}$, i.e., $s_2 \le \frac{2}{\pi} < \frac{2}{3.14159} < 0.636620 < 0.6828 < v_1 \le v_c^{\mathrm{Wer}}$.

**(3) Certified polygonal envelope.** Set $v_0 = \frac{6828}{10000} < v_1 \le v_c^{\mathrm{Wer}}$ (and separately check $v_0 = \frac{6874}{10000} < v_{\mathrm{low}} \le v_c^{\mathrm{Wer}}$). Take any $(s_1, s_2)$ with $0 \le s_2 \le s_1 \le s_1^{(6)}$ satisfying (2):
- If $s_1 \le v_0$, then $(s_1, s_2) \in [0, v_0]^2 = P_0^{\mathrm{box}}$, so $\rho_r$ is Bell-local by Proposition 2.2.
- If $v_0 < s_1 \le s_1^{(6)}$, let $(x_0, y_0) = Q = (v_0, \frac{62}{100}) \in P_0^{\mathrm{box}}$ and $(x_k, y_k) = P_k = (s_1^{(k)}, s_2^{(k)})$ for $k = 1, \dots, 6$. Choose $i \in \{0, \dots, 5\}$ with $x_i \le s_1 \le x_{i+1}$, and write $s_1 = (1-\lambda)x_i + \lambda x_{i+1}$ ($\lambda \in [0, 1]$). Set $c_1 = y_i - y_{i+1} > 0$, $c_2 = x_{i+1} - x_i > 0$, and $b_i = c_1 x_i + c_2 y_i = c_1 x_{i+1} + c_2 y_{i+1}$. Using the exact rational upper Riemann bound $e_{\mathrm{XY}}^{\mathrm{UB}}(c_1, c_2)$ computed in `verify_all.py` (using $\pi > 3.1415926$, monotonicity of $\cos(2k)$ on $[0, \pi/2]$, an even-order Taylor upper bound on $\cos$, and exact integer-ceiling square roots), we verify $e_{\mathrm{XY}}^{\mathrm{UB}}(c_1, c_2) \le b_i$ for all six chords:

| Chord | $e_{\mathrm{XY}}^{\mathrm{UB}}(c_1, c_2)$ | $b_i$ | Margin $b_i - e_{\mathrm{XY}}^{\mathrm{UB}}$ | $N$ |
|---|---:|---:|---:|---:|
| `Q(0.6828, 0.6200) -> P1` | `0.074542` | `0.075955` | `+0.001413` | 300 |
| `Q(0.6874, 0.6200) -> P1` | `0.072203` | `0.073383` | `+0.001180` | 300 |
| `P1 -> P2` | `0.102339` | `0.104266` | `+0.001927` | 300 |
| `P2 -> P3` | `0.126970` | `0.129120` | `+0.002150` | 300 |
| `P3 -> P4` | `0.113742` | `0.114563` | `+0.000822` | 300 |
| `P4 -> P5` | `0.061015` | `0.061082` | `+0.000068` | 300 |
| `P5 -> P6` | `0.050814` | `0.050816` | `+0.000002` | 2400 |

*(Note: for `P5 -> P6`, with exact rational endpoints we have $e_{\mathrm{XY}} = 0.050807910$ and $b_5 = 0.050816059$, so the true integral margin is $+0.000008149$; increasing the Riemann partition from $N=300$ to $N=2400$ reduces the discretization slack below $6\times 10^{-6}$, yielding the exact rational margin $+0.000002264$.)*

Thus $c_1 s_1 + c_2 s_2 \le e_{\mathrm{XY}}(c_1, c_2) \le e_{\mathrm{XY}}^{\mathrm{UB}}(c_1, c_2) \le b_i$, which rearranges to $s_2 \le (1-\lambda)y_i + \lambda y_{i+1}$. Hence $(s_1, s_2)$ lies in the convex hull of the certified local boxes $P_i^{\mathrm{box}}$ and $P_{i+1}^{\mathrm{box}}$, specifically writing $\mathrm{diag}(t_1, t_2, t_3) = (1-\lambda)\,\mathrm{diag}(\alpha_1 x_i, \alpha_2 y_i, \alpha_3 y_i) + \lambda\,\mathrm{diag}(\alpha_1 x_{i+1}, \alpha_2 y_{i+1}, \alpha_3 y_{i+1})$ with $\alpha_1 \in \{\pm 1\}$ and $\alpha_2, \alpha_3 \in [-1, 1]$ (since $s_3 \le s_2 \le (1-\lambda)y_i + \lambda y_{i+1}$). By Theorem 2 and Section 0, $\rho_r$ is Bell-local for all projective measurements on $S^2$.

**(4) XXZ-symmetry sub-corollary.** After applying the local $SU(2)$ untwisting $I \otimes W$ (which preserves separability and Bell locality), the state is Bell-diagonal: $\tilde\rho = \frac{1}{4}(I_4 + t_\perp(\sigma_x\otimes\sigma_x + \sigma_y\otimes\sigma_y) + t_z \sigma_z\otimes\sigma_z)$, with eigenvalues $\frac{1}{4}(1+t_z)$ (multiplicity $2$) and $\frac{1}{4}(1 - t_z \pm 2 t_\perp)$. Positivity requires $1 - t_z - 2|t_\perp| \ge 0$. When $t_z \ge 0$, we have $1 + t_z \ge 1 - t_z \ge 2|t_\perp|$. The partial transpose $\tilde\rho^{T_B}$ flips the sign of $t_y$, giving correlations $(t_\perp, -t_\perp, t_z)$ and eigenvalues $\frac{1}{4}(1 - t_z)$ (multiplicity $2$) and $\frac{1}{4}(1 + t_z \pm 2 t_\perp)$, all nonnegative since $1 - t_z \ge 0$ and $1 + t_z \ge 2|t_\perp|$. By the Peres–Horodecki criterion for two qubits (every PPT two-qubit state is separable), $\tilde\rho$ (and hence $\rho_r$) is separable! The cases $t_z < 0$ follow immediately from (2) and (3). $\square$

### Benchmarks: 1D XY and 1D XXZ Models

- **1D anisotropic XY chain (exact):** For $H_{\mathrm{XY}} = -\sum_j [(1+\gamma)\sigma_j^x\sigma_{j+1}^x + (1-\gamma)\sigma_j^y\sigma_{j+1}^y]$ ($\gamma \in [0, 1]$), the exact thermodynamic-limit ground state attains equality in Theorem 3(2) with $(c_1, c_2) = (1+\gamma, 1-\gamma)$. By Hellmann–Feynman differentiation of $e_{\mathrm{XY}}(c_1, c_2)$, $s_1(\gamma)$ increases monotonically from $2/\pi \approx 0.636620$ at $\gamma = 0$ to $1$ at $\gamma = 1$, crossing $s_1^{(6)} \approx 0.978561152$ at $\gamma_* \approx 0.549826$ (equivalently coupling ratio $c_2/c_1 = (1-\gamma_*)/(1+\gamma_*) \approx 0.290468$; e.g., $s_1(0.5498) \approx 0.978558 < s_1^{(6)}$ while $s_1(0.7) \approx 0.992168 > s_1^{(6)}$). Hence every nearest-neighbor marginal of the exact 1D ground state of $H_{\mathrm{XY}}$ with $0 \le \gamma \le 0.5498$ (coupling ratio $c_2/c_1 \ge 0.291$) is provably Bell-local for all projective measurements.
- **1D XXZ antiferromagnet (illustrative finite-size ED):** For $H_{\mathrm{XXZ}} = \sum_j (S_j^x S_{j+1}^x + S_j^y S_{j+1}^y + \Delta S_j^z S_{j+1}^z)$ (the model studied numerically in `arXiv:2407.04673`), periodic $L=12$ ED gives $(|t_z|, |t_\perp|) = (0.59860, 0.59860)$ at $\Delta = 1.0$, $(0.96059, 0.19786)$ at $\Delta = 5.0$, $(0.97258, 0.16517)$ at $\Delta = 6.0$, $(0.97661, 0.15259)$ at $\Delta = 6.5$, $(0.97797, 0.14808)$ at $\Delta = 6.7$, and $(0.97861, 0.14593)$ at $\Delta = 6.8$. Thus Theorem 3(3) covers the 1D XXZ antiferromagnet numerically up to $\Delta \approx 6.7$ (note: the proved theorem is the exact condition $|t_z| \le s_1^{(6)} \approx 0.978561$, not the finite-size $L=12$ estimate). For spontaneously symmetry-broken ground states on bipartite lattices (e.g., Néel order), the equal mixture of symmetry-broken partners restores TI and zero single-site marginals, so Theorem 3 applies directly.

---

## 4. Proposition 4: Exact Rational 2-Extendible Witness Violating $I_{3322}$

In correlator form, the Collins–Gisin $I_{3322}$ inequality reads
$$I_{3322} := -1 + \frac{1}{4}\bigl(A_1 + A_2 - B_1 - B_2 + A_1(B_1 + B_2 + B_3) + A_2(B_1 + B_2 - B_3) + A_3(B_1 - B_2)\bigr) \le 0.$$

**Proposition 4.** There exists an explicit exact rational pure three-qubit state $|\psi_{AB_1B_2}\rangle \in \mathbb{C}^2 \otimes \mathrm{Sym}^2(\mathbb{C}^2)$ (`witness_2ext_i3322.json`) whose two-qubit reduced state $\rho_{AB_1} = \rho_{AB_2}$ is 2-symmetric extendible, satisfies $\mathcal{B}_{\mathrm{CHSH}}(\rho_{AB_1}) \le 2$ (proven in exact `Fraction` arithmetic), and strictly violates $I_{3322}$:
$$I_{3322}(\rho_{AB_1}) = +0.0161082691 > 0.016, \qquad \|\vec r_A\| \approx 0.58582, \qquad \|\vec r_B\| \approx 0.78822.$$

*Verification (`verify_all.py`).*
1. Exhaustive enumeration over all $2^3 \times 2^3 = 64$ deterministic strategies $(a, b) \in \{\pm 1\}^3 \times \{\pm 1\}^3$ confirms $\max_{a,b} I_{3322}(a, b) = 0$ identically.
2. The real rational tensor `T3[a][b1][b2]` satisfies `T3[a][0][1] == T3[a][1][0]`, so $\rho_{AB_1} = \mathrm{Tr}_{B_2}(|\psi\rangle\langle\psi|/\|T_3\|_F^2)$ equals $\rho_{AB_2}$ entrywise in exact `Fraction` arithmetic, has trace $1$, and is real symmetric PSD.
3. All six measurement vectors `a_vecs[0..2]`, `b_vecs[0..2]` lie in the $xz$-plane with exact Pythagorean rational coordinates satisfying $\|v\|_2^2 = 1$ identically, and evaluating $I_{3322}$ in exact `Fraction` arithmetic yields $+0.0161082691 > \frac{16}{1000}$.
4. Because $\rho_{AB_1}$ is real, its correlation matrix $T$ is block-diagonal into the $2\times 2$ $xz$-block $M$ and the scalar $T_{yy}$. Exact `Fraction` checks confirm both $\mathrm{Tr}(M^T M) \le 1$ and that $(1 - T_{yy}^2)I_2 - M^T M$ is PSD ($\mathrm{Tr} \ge 0$, $\det \ge 0$), proving that the sum of the two largest squared singular values of $T$ is at most $1$, hence $\mathcal{B}_{\mathrm{CHSH}}(\rho_{AB_1}) \le 2$ identically.

*Significance.* By Terhal–Doherty–Schwab / Toner–Verstraete monogamy, every 2-extendible two-qubit state obeys $\mathrm{CHSH} \le 2$. Proposition 4 shows that 2-extendibility alone does **not** force locality for 3-setting Bell inequalities such as $I_{3322}$; the asymmetry $\|\vec r_A\| \neq \|\vec r_B\|$ is decisive, and the TI equal-marginal condition $\vec r_A = \vec r_B$ (Theorem 1(1)) is strictly stronger than 2-extendibility.

---

## 5. Exploratory Counterexample Hunt (Non-Proof Numerical Evidence)

Before constructing the certificates above, we searched extensively (in `.tmp/` scripts, using 1 core with `CLARABEL` / `SCS` / PyTorch / NumPy) for a TI violation of Bell locality. These searches are **purely exploratory numerical evidence**, not proofs:

- **Fixed Bell inequalities (`I3322`, `I4422_a`, `Chain3/4/5`, `Elegant34`, `M33_corr`, `M44_tri`, `M55_tri`):** While unconstrained 2-extendible states violated `I3322` (`+0.016108`) and `I4422_a` (`+0.006096`), imposing equal marginals (`2ext_eqmarg`), swap symmetry (`2ext_swap`), or 3-site TI extendibility (`TI3`: $\rho_{12} = \rho_{23}$, without swap symmetry) yielded `0.000000` across all tested inequalities. A gap sweep on pure 3-qubit 2-extendible states showed the `I3322` violation decaying to zero as $|\|\vec r_B\| - \|\vec r_A\|| \to 0$.
- **LP visibility scans over finite setting sets:** Over 230 targets (XYZ, magnetic fields, DM chiral couplings, rank-2/3 mixtures, random pure states) tested against $3\times 3$ and $4\times 4$ deterministic-strategy LPs gave `best_t = 1.000000` (`best_viol <= 4e-8`) on both `TI3` (205 entangled states) and `2ext_eqmarg` (209 entangled states). Rank-2/3 boundary states (`singlet + |00>`, `psi(0.1) + |01><01|+|10><10|`, `psi(0.1) + I/4`) up to `TI4` and `5x5` LP likewise gave `0` violation (while known nonlocal controls violated properly).
- **Continuous spherical-harmonics LHV detector (`deg = 3, 5`, `Nh = 1024`):** Cleanly separated nonlocal controls (`Werner_0.695`, `Werner_0.710`, and the non-CHSH `2ext` `I3322` witness) from tested TI states (`Werner_0.667`, `XXZ_0.689_0.612_TI3`, `XXZ_0.707_0.50_TI3`, `XXZ_XY_1D`, `XY_g0.45_1D`, `singlet+00_0.667`, `psi(0.1)+0110_0.9806`), all matching the separable `|00>` noise floor.
- **Chiral non-commuting `TI3` test:** For twisted non-symmetric states (`XXZ(1,1,0.5)*Rx(pi/2)` and `XYZ(1,0.9,0.8)*Ry(pi/2)`), requiring `TI3` reduced the maximum allowed singular-value visibility strictly below `2ext` (`0.5717 < 0.6667` and `0.6558 < 0.7316`).

---

## 6. Open Scope and Limitations

This work does **not** resolve the full PC-010281 conjecture. Specifically, the following regimes remain completely open:

1. **Nonzero single-site marginals ($\vec r_A = \vec r_B \neq 0$):** Neither Lemma 2.1 nor Theorems 2–3 cover nonzero Bloch vectors (e.g., spin chains in transverse/longitudinal magnetic fields, or rank-2 states such as $p|\psi(\theta)\rangle\langle\psi(\theta)| + (1-p)|00\rangle\langle 00|$).
2. **General non-symmetric chiral correlation matrices ($T \neq T^T$):** Beyond twisted-isotropic $T = \pm v R$ and axially twisted chiral XXZ ($T = U R_{\hat w}(\theta)\,\mathrm{diag}(t_\perp, t_\perp, t_z)\,U^T$), states with $s_1(T) > v_1$ (e.g., anisotropic XYZ with Dzyaloshinskii–Moriya coupling) are not covered by Theorem 3.
3. **The near-Ising tail $s_1(T) \in (s_1^{(6)}, 1)$:** Because the boundary curve $s_2(s_1)$ of the 1D XY bound has vertical tangent $ds_2/ds_1 \to -\infty$ as $(s_1, s_2) \to (1, 0)$, no finite collection of interior certified points $(s_1^{(k)}, s_2^{(k)})$ with $s_1^{(k)} < 1$ can cover the entire interval $[0, 1)$. Covering $s_1 \to 1$ requires an analytic (non-polyhedral) LHV construction near the Ising limit.
4. **Certificate-margin remark:** On `P5 -> P6`, the exact rational margin using $N=2400$ Riemann subintervals is narrow (`+0.000002`, specifically `+0.000002264`; true integral margin `+0.000008149`); all other chords have margins between `+0.000068` and `+0.002150`.
5. **Projective measurements only:** Theorems 2–3 establish Bell locality for projective measurements on $S^2$ (as asked by PC-010281), not for general POVMs (except the separable case $t_z \ge 0$ in Theorem 3(4)).

---

## 7. Citations (Opened Sources Only)

1. N. von Selzam and F. Marquardt, *"Discovering Local Hidden-Variable Models for Arbitrary Multipartite Entangled States and Arbitrary Measurements"*, `arXiv:2407.04673` (source files inspected: `main.tex`, `abstract.tex`, `body.tex`, `conclusion.tex`, `appendix.tex`).
2. T. R. de Oliveira, A. Saguia, and M. S. Sarandy, *"Nonviolation of Bell's Inequality in Translation Invariant Systems"*, `arXiv:1208.5503` (including the published Erratum citing `arXiv:1308.0131`; source file inspected: `Non-Locality-TI-EPL-Published-Errata.tex`).
3. F. Hirsch, M. T. Quintino, T. Vértesi, M. Navascués, and N. Brunner, *"Better local hidden variable models for two-qubit Werner states and an upper bound on the Grothendieck constant $K_G(3)$"*, `arXiv:1609.06114` (source file inspected: `WernerGrothendieck_QUANTUM.tex`, proving $v_1 = \frac{999\cdot 689}{10^6}\cos^4(\pi/50) \simeq 0.682894$).
4. S. Designolle, G. Iommazzo, M. Besançon, S. Knebel, P. Gelß, and S. Pokutta, *"Improved local models and new Bell inequalities via Frank-Wolfe algorithms"*, `arXiv:2302.04721` (source files inspected: `DIB+23.tex`, dated 5th October 2026, and `DIB+23_sup.jl`, proving Lemma 1 and $v_{\mathrm{low}} \approx 0.687458$).

*(Classic textbook facts — Toner–Verstraete monogamy quoted in `arXiv:1208.5503`, the Peres–Horodecki two-qubit separability criterion, and the Jordan–Wigner transformation — are used only where stated; the $N=2$ unit 2-norm ball lemma, the 3-site Heisenberg chain bound, and the periodic-ring Jordan–Wigner XY bound are all proved from scratch above.)*

---

## 8. Files and Reproduction

Files in `submission/PC-010281/`:
- `solution.md` — this document.
- `verify_all.py` — standalone exact `int` / `Fraction` verifier for `certs/P1..P6.json.gz`, the rational XY-envelope chords (for both $v_1 > 0.6828$ and $v_{\mathrm{low}} > 0.6874$), `witness_2ext_i3322.json` (64-strategy bound, $I_{3322}$, exact $\mathrm{CHSH} \le 2$), and ED spot-checks for open/periodic XY chains and the 3-site open Heisenberg chain.
- `certs/P1.json.gz`–`P6.json.gz` — six exact rational ellipsoidal LHV certificates (641,652 bytes total).
- `witness_2ext_i3322.json` — exact rational pure three-qubit 2-extendible witness violating $I_{3322} > 0.016$.
- `bpcg_cert.c` — single-threaded C BPCG solver used to generate the certificate decompositions.

**Exact reproduction command** (1 core, ~30 s, ~34 MB peak RAM):
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -u submission/PC-010281/verify_all.py
```
Expected final line: `ALL EXACT CHECKS PASSED!` (exit code `0`).
