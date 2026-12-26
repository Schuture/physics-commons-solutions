# A PPT entangled state that stays Bell local under single-copy filtering

## Main result

**Yes for the existence question in PC-003112.** Let $\sigma_x,\sigma_y,\sigma_z$ be the Pauli matrices, with $\langle0|\sigma_y|1\rangle=-i$. On Bob's $\mathbb C^4=\mathbb C^2\otimes\mathbb C^2$ set

$$
\begin{array}{rl}
\tau_x &= (\sqrt3\, I_2\otimes \sigma_x+\sigma_y\otimes\sigma_y)/2,\\
\tau_y &= (\sqrt3\, I_2\otimes \sigma_y+\sigma_y\otimes\sigma_x)/2,\\
\tau_z &= \sigma_z\otimes I_2 .
\end{array}
$$

On $\mathbb C^2\otimes\mathbb C^4$ define

$$
S_\tau=\sum_{j=x,y,z}\sigma_j\otimes\tau_j,\qquad
\boxed{\displaystyle \rho_{95}=\frac{I_8-(19/40)S_\tau}{8}} .
$$

**Theorem (computer-assisted).** Both $\rho_{95}$ and $\rho_{95}^{T_B}$ are positive definite. The state is entangled. For each pair of single-copy success operators $F_A:\mathbb C^2\to\mathbb C^{d_A}$ and $F_B:\mathbb C^4\to\mathbb C^{d_B}$ with joint success probability $p_{\rm succ}>0$, the state

$$
\rho'=(F_A\otimes F_B)\rho_{95}(F_A\otimes F_B)^\dagger/p_{\rm succ}
$$

is unsteerable from Alice to Bob for every finite collection of Alice POVMs. It is therefore Bell local for every finite collection of local POVMs. Success is decided before the settings are chosen. The model can depend on the fixed filters. The statement includes identity filters, rank-deficient filters and changes of output dimension.

The argument concerns this example on one copy. It makes no assertion about the specific candidate of Tendick, Kampermann and Bruß [7], about activation on several copies, or about PPT states in general.

**How to check the result.** Run `python3 -u verify_all.py` from the folder containing this file. The continuous filter problem reduces to 61 closed intervals and 1,044 vertices. Sections 1–3 give the reduction. Section 4 checks the measurement simulation with two scalar variables. Sections 5–6 describe the certificates, including the ten replacement archives and the exact inequalities tested on them. Section 7 gives commands and records. The algebraic and integer tests supply the computational part of the proof. The numerical fits and diagnostics help reproduce and cross-check it.

## 1. State, witness and symmetries

### 1.1 Spectrum and PPT

Each $\tau_j$ is a traceless Hermitian involution. Direct multiplication gives

$$
S_\tau^3=4S_\tau,\qquad \operatorname{Tr} S_\tau=0,\qquad
\operatorname{Tr} S_\tau^2=24.
$$

Thus the eigenvalues $-2,0,2$ have multiplicities $3,2,3$. The state has trace one, eigenvalues $1/160,1/8,39/160$ with the same multiplicities, purity $2683/12800$ and marginals $I_2/2,I_4/4$. The name $\rho_{95}$ comes from mixing $(I_8-S_\tau/2)/8$ with $I_8/8$ in proportions $19/20,1/20$.

Under transposition $\tau_x,\tau_z$ are unchanged and $\tau_y$ changes sign. Hence

$$
(\sigma_y\otimes I_4)\rho_{95}^{T_B}(\sigma_y\otimes I_4)
=\frac{I_8+(19/40)S_\tau}{8},
$$

which has the same positive spectrum. For use below, write $\rho_{95}=\begin{pmatrix}A&C\\ C^\dagger&B\end{pmatrix}$. In the displayed tensor ordering,

$$
\begin{array}{rl}
320A&=\operatorname{diag}(21,21,59,59),\quad
320B=\operatorname{diag}(59,59,21,21),\\
320C&=19\begin{pmatrix}
0&0&0&1\\ -\sqrt3&0&0&0\\ 0&-1&0&0\\ 0&0&-\sqrt3&0
\end{pmatrix}.
\end{array}
$$

These identities are checked symbolically in `rho95_exact.py`.

### 1.2 Entanglement

Put $A_{ij}=\tau_i\tau_j+\tau_j\tau_i$. In cyclic order the three anticommutators are

$$
A_{xy}=\sqrt3\,\sigma_y\otimes I_2,\qquad
A_{yz}=\sqrt3\,\sigma_z\otimes\sigma_y,\qquad
A_{zx}=\sqrt3\,\sigma_z\otimes\sigma_x .
$$

They square to $3I_4$ and anticommute pairwise. For a real unit vector $u$,

$$
((u\cdot\tau)^2-I_4)^2
=3(u_x^2u_y^2+u_y^2u_z^2+u_z^2u_x^2)I_4\ \le I_4 .
$$

The inequality follows by summing the squares of the pairwise differences of $u_i^2$. Thus $\|u\cdot\tau\|_{\rm op}\le\sqrt2$. Taking $u$ to be the Bloch vector of a pure qubit shows that $W=I_8+S_\tau/\sqrt2$ is nonnegative on every product vector, hence on every separable state. But

$$
\operatorname{Tr}(W\rho_{95})=1-\frac{19}{320\sqrt2}\operatorname{Tr}S_\tau^2
=1-\frac{57\sqrt2}{80}<0,\qquad 2\cdot57^2>80^2.
$$

This also explains the choice of coefficient. For $(I_8-tS_\tau)/8$, the witness and strict PPT conditions hold together for $\sqrt2/3<t<1/2$. The value $19/40$ lies in this interval.

The entanglement is bound. Tensor products and local Kraus branches preserve PPT, as seen by conjugating Bob's Kraus matrices entrywise after partial transpose. A normalized PPT output on two qubits has fidelity at most $1/2$ with a maximally entangled pair, since the partial transpose of the pair's projector is unitarily equivalent to the swap divided by two. This precludes singlet distillation.

### 1.3 Signed permutations

Let $J_j$ denote the spin-$3/2$ generators in descending order of $J_z$ and $V$ the isometry into the symmetric subspace of three qubits, using normalized equal sums of strings of each Hamming weight. Then

$$
J_j=V^\dagger\Big(\frac12\sum_{\ell=1}^3\sigma_j^{(\ell)}\Big)V,\qquad
\tau_j=\frac{13}{6}J_j-\frac{2}{3}J_j^3 .
$$

The odd polynomial takes value $+1$ at both positive spin eigenvalues. Whenever $U\in SU(2)$ sends Pauli axes to signed Pauli axes, $V^\dagger U^{\otimes3}V$ acts on the $J_j$ by the same signed permutation, hence also on the $\tau_j$. The joint action fixes $S_\tau$. This step only uses axis permutations with signs.

The rotations generated on Alice by

$$
U_z=\operatorname{diag}(1-i,1+i)/\sqrt2,\qquad
U_c=(I_2-i(\sigma_x+\sigma_y+\sigma_z))/2
$$

give the proper octahedral rotations. Since $S_\tau$ is real, simultaneous complex conjugation also preserves the state and reverses the qubit's $y$ coordinate. `rho95_exact.py` verifies the generators, their paired invariances and closure on all 48 signed permutation matrices.

## 2. From filters to a qubit wedge

For a Hermitian operator $M$ define its Bob assemblage by

$$
\mathcal A_M(E)=\operatorname{Tr}_A[(E\otimes I_4)M].
$$

An Alice-to-Bob local hidden state (LHS) representation for a family of measurements means that

$$
\mathcal A_M(E_{a|s})=\sum_\lambda p_A(a|s,\lambda)H_\lambda,\qquad
H_\lambda\ge0,\qquad \sum_a p_A(a|s,\lambda)=1.
$$

The same $H_\lambda$ serve all settings $s$ in the family. We use unnormalized operators, so the sum of the $H_\lambda$ is $\operatorname{Tr}_A M$. Positive sums of such models are models, by taking the disjoint union of their hidden labels. Separable positive operators have models by the local Born rule. For auxiliary Hermitian matrices we use only this assemblage identity. The input and actual postselected states are positive by construction.

**Lemma 1.** It suffices to give a POVM-LHS representation for

$$
M(z,r)=(F(z,r)\otimes I_4)\rho_{95}(F(z,r)^\dagger\otimes I_4),
\quad F(z,r)=\begin{pmatrix}1&z\\0&r\end{pmatrix},\quad z=x-iy,
$$

throughout

$$
0\le r\le1,\qquad (x,y)\in\mathcal D(r)
:=\{0\le y\le x,\ (1+x)^2+y^2\le2-r^2\}.
$$

*Proof.* First suppose we have a model after Alice's filter alone. Bob may replace each $H_\lambda$ by $H'_\lambda=F_BH_\lambda F_B^\dagger$. The hidden distribution and his responses can then be taken to be

$$
\pi_\lambda=\frac{\operatorname{Tr}H'_\lambda}{p_{\rm succ}},\qquad
p_B(b|t,\lambda)=\frac{\operatorname{Tr}(N_{b|t}H'_\lambda)}{\operatorname{Tr}H'_\lambda},
$$

discarding zero-weight labels. Their normalization follows by summing over outcomes. For the normalized state this gives $\sum_\lambda\pi_\lambda p_A(a|s,\lambda)p_B(b|t,\lambda)$, with $\pi_\lambda$ independent of $s,t$. This is the filtering argument used in the proof of [1, Theorem 1] and in [2, Lemma 1].

If Alice's filter has rank one, the output is product. Otherwise its range is two-dimensional. An isometry from $\mathbb C^2$ onto that range pulls output POVMs back to qubit POVMs, so scalar factors and left isometries can be removed. Write

$$
F_A^\dagger F_A=c(I_2+w\cdot\sigma),\qquad c>0,\qquad \|w\|\le1.
$$

Right multiplication of $F_A$ by the inverse of an Alice symmetry only induces the paired unitary on Bob's output. Conjugation pulls back the POVM by entrywise conjugation and conjugates the hidden states. Section 1.3 thus allows $0\le w_y\le w_x\le w_z$.

Set $z=(w_x-iw_y)/(1+w_z)$ and $r=\sqrt{1-\|w\|^2}/(1+w_z)$. Direct multiplication gives

$$
F(z,r)^\dagger F(z,r)=\frac{F_A^\dagger F_A}{c(1+w_z)},\qquad
2-r^2-(1+x)^2-y^2=\frac{2(w_z-w_x)}{1+w_z}.
$$

The Gram matrix fixes the filter up to the left isometry, and the ordered coordinates imply all the stated constraints. The identity gives $r=1,z=0$. At $r=0$ the state has support on a fixed vector on Alice's side. $\square$

## 3. Reduction of each closed slice to vertices

Using the blocks in Section 1, set $A(z)=A+zC^\dagger+\bar z C+|z|^2B$ and $L(z)=C+zB$. Then

$$
M(z,r)=\begin{pmatrix}A(z)&rL(z)\\rL(z)^\dagger&r^2B\end{pmatrix}.
$$

Let $z=\sum_{v=1}^3\lambda_v z_v$ in a triangle of diameter $h$, with $\lambda_v\ge0$ and $\sum_v\lambda_v=1$. Choose $h_v\ge h$ for each vertex. We will use

$$
V_\lambda=\sum_v\lambda_v|z_v|^2-|z|^2
=\sum_{u<v}\lambda_u\lambda_v|z_u-z_v|^2
\le\frac{h^2}{2}\Big(1-\sum_v\lambda_v^2\Big)\le h^2/3 .
$$

Writing $G_v=A(z_v)-h_v^2B/3$, this gives $A(z)=\sum_v\lambda_v G_v+R$ with $R=(\sum_v\lambda_v h_v^2/3-V_\lambda)B\ge0$.

### Lemma 2. Geometric slices

Let $0<r_{\min}\le r\le r_0$, $\alpha=r_0/r_{\min}$ and $s=r/r_0$. Suppose $G_v\ge0$ and each

$$
M_{{\rm geom},v}=\begin{pmatrix}
G_v&r_0 L(z_v)\\r_0 L(z_v)^\dagger&r_0r_{\min}B
\end{pmatrix}
$$

has a POVM-LHS model. Then so does $M(z,r)$ throughout the triangle and slice. Indeed,

$$
M(z,r)-s\sum_v\lambda_v M_{{\rm geom},v}
=\begin{pmatrix}
(1-s)\sum_v\lambda_v G_v+R&0\\
0&s(s-1/\alpha)r_0^2 B
\end{pmatrix}.
$$

This is separable because both diagonal blocks are positive and $1/\alpha\le s\le1$. $\square$

### Lemma 3. Slice touching zero

Take $\mu>0$ and $0<\eta_{\rm cap}\le1$. Suppose that for each vertex

$$
A_{0,v}=\frac{G_v-\mu^2 B}{1+\eta_{\rm cap}^2}\ge0,\qquad
M_{{\rm asym},v}=\begin{pmatrix}
A_{0,v}&\mu L(z_v)\\ \mu L(z_v)^\dagger&\mu^2 B
\end{pmatrix}
$$

has a projective LHS model. Then $M(z,r)$ has a POVM-LHS model for $0\le r\le\eta_{\rm cap}\mu$.

*Proof.* Fix $v$, suppress its subscript and put $t=r/\mu$, $D_t=\operatorname{diag}(1,t^2)$. Refine each qubit POVM into rank-one effects $E_k$, keeping labels for coarse-graining. The following is an asymmetric version of [3, Protocol 2]. Draw $k$ with probability $q_k=\operatorname{Tr}(D_t E_k)/(1+t^2)$. For $q_k>0$ simulate the binary projective measurement with plus projector

$$
P_k=D_t^{1/2} E_k D_t^{1/2}/\operatorname{Tr}(D_t E_k)
$$

on $M_{\rm asym}$. On plus return $k$. On minus sample $\ell$ with probability $\langle0|E_\ell|0\rangle$. Both distributions sum to one and a zero $q_k$ needs no projector. This also handles $t=0$.

Since $(1+t^2)\sum_k q_k(I_2-P_k)=\operatorname{diag}(t^2,1)$, multiplying the resulting hidden weights by $1+t^2$ gives the assemblage of

$$
\begin{pmatrix}A_0&rL(z_v)\\rL(z_v)^\dagger&r^2B\end{pmatrix}
+|0\rangle\langle0|\otimes(t^2A_0+\mu^2 B).
$$

Add the separable term $|0\rangle\langle0|\otimes(\eta_{\rm cap}^2-t^2)A_0$. The upper-left block is now $G_v$. Average over the vertices and add $|0\rangle\langle0|\otimes R$ to obtain $M(z,r)$. The projective model is common to all settings, so the randomization and coarse-graining leave the hidden ensemble independent of the setting. $\square$

## 4. Biased qubit POVM simulation

For a qubit state $\xi=(I_2+v\cdot\sigma)/2$ let

$$
\mathcal N_{\eta,\xi}(E)=\eta E+(1-\eta)\operatorname{Tr}(\xi E)I_2.
$$

Call a POVM projective-simulable if it is a convex mixture of post-processings of two-outcome projective measurements, including the possibility of ignoring the result [4,5].

**Lemma 4.** For each row in the table, every finite qubit POVM becomes projective-simulable after applying $\mathcal N_{\eta,\xi}$ to all effects, whenever $\|v\|\le p$. The last four columns report the integer checks in `lemma4_exact.py`.

| $p$ | $\eta$ | $\varepsilon$ | Variance test | Extreme pair test | Total boxes | Max depth |
|---:|---:|---:|---:|---:|---:|---:|
| 0.998 | 0.750 | 0.00001 | 683 | 1,100 | 1,783 | 14 |
| 0.995 | 0.750 | 0.00005 | 84 | 76 | 160 | 9 |
| 0.99 | 0.750 | 0.0001 | 41 | 32 | 73 | 8 |
| 0.98 | 0.750 | 0.0001 | 24 | 13 | 37 | 6 |
| 0.96 | 0.750 | 0.0001 | 18 | 4 | 22 | 5 |
| 0.88 | 0.775 | 0.0001 | 17 | 5 | 22 | 5 |
| 0.83 | 0.785 | 0.0001 | 20 | 11 | 31 | 5 |
| 0.73 | 0.795 | 0.0001 | 18 | 10 | 28 | 5 |
| 0.60 | 0.802 | 0.0001 | 11 | 5 | 16 | 4 |
| 0.31 | 0.811 | 0.0001 | 1 | 0 | 1 | 0 |
| 0 | 0.816 | 0 | 1 | 0 | 1 | 0 |

### 4.1 Reducing simulation to a pair of directions

Fix one row. Set $e=\eta+\varepsilon$ and $a=(1-e)p$. It suffices to treat visibility $e$ and $v=p\hat z$. Unitary rotations give all directions of that length, convexity gives the whole ball, and mixing with the trivial POVM of effects $\operatorname{Tr}(\xi E_k)I_2$ in proportion $1-\eta/e$ gives visibility $\eta$.

For a fixed number of outcomes, the simulable set is compact and convex. It is the convex hull of the compact family of binary projectors followed by deterministic relabelings. If simulation fails, a real linear functional $L$ strictly separates some noisy POVM from this set. Maximize $L(\mathcal N_{e,\xi}(M))$ over **all** POVMs $M$ with those labels. Compactness gives a maximizer whose value is strictly larger than the simulable maximum.

We can choose a maximizer obtained by merging at most four nonzero rank-one pieces

$$
E_i=\lambda_i(I_2+u_i\cdot\sigma),\qquad \lambda_i>0,\quad
\|u_i\|=1,\quad \sum_i\lambda_i=1,\quad\sum_i\lambda_i u_i=0 .
$$

Indeed, split effects into spectral pieces retaining the output labels. If there are more than four, some real linear dependence $\sum_i b_i E_i=0$ has coefficients of both signs, by taking traces. Replace $E_i$ by $(1+t b_i)E_i$ at each endpoint of the allowed interval of $t$. The original POVM is a convex mixture of these two, each with fewer pieces. Linearity preserves the maximum and iteration gives the claim.

We show below that there are distinct pieces $i,j$ and a unit vector $b$ such that

$$
(u_i+a\hat z)\cdot b>e,\qquad -(u_j+a\hat z)\cdot b>e. \tag{1}
$$

For $P_\pm=(I_2\pm b\cdot\sigma)/2$ the inverse images under the noise are

$$
D_\pm=\tfrac12\big[(1\mp a b_z/e)I_2 \ \pm\ b\cdot\sigma/e\big].
$$

Subtract $qD_+$ from $E_i$ and $qD_-$ from $E_j$. At $q=0$ both determinants vanish. The first determinant has derivative $\lambda_i((u_i+a\hat z)\cdot b-e)/e>0$ and the second has derivative $\lambda_j(-(u_j+a\hat z)\cdot b-e)/e>0$. Their traces stay positive for small enough $q>0$. The modified pieces are positive, and their sum is $(1-q)I_2$ since $D_++D_-=I_2$. Divide by $1-q$ and merge according to the original labels to get a valid POVM $M'$.

Thus the maximizing noisy POVM equals $qP+(1-q)\mathcal N_{e,\xi}(M')$, where $P$ outputs the labels of $i,j$ on plus and minus. Even if those labels coincide, $P$ is simulable. Applying $L$ contradicts maximality. It remains to establish (1).

### 4.2 A two-variable test for (1)

Write $w_i=u_i+a\hat z$, $z_i=u_i\cdot\hat z$, $c=1+a^2-e^2$ and

$$
d_i=\sqrt{\|w_i\|^2-e^2}=\sqrt{c+2az_i}>0
$$

because $1-a>e$. Suppose (1) fails for all pairs. The segment from $w_i$ to $-w_j$ must meet the closed ball of radius $e$ about zero. Otherwise its nearest point $v_*$ has norm $>e$, and projection onto $v_*/\|v_*\|$ is at least $\|v_*\|$ along the whole segment, giving (1). Now

$$
\|t w_i-(1-t)w_j\|^2-e^2
=(t d_i-(1-t)d_j)^2+2t(1-t)(d_i d_j-w_i\cdot w_j-e^2).
$$

The endpoints are outside this ball, so for every $i\ne j$ we need

$$
w_i\cdot w_j\ge d_i d_j-e^2,\qquad
\|u_i-u_j\|^2\le4e^2+(d_i-d_j)^2 . \tag{2}
$$

Average the distance bound over ordered distinct pairs with weights $\lambda_i\lambda_j$. The left side sums to $2$ since the mean of $u_i$ vanishes. On the right the constant contributes $4e^2(1-\sum_i\lambda_i^2)\le3e^2$ and the squared differences contribute twice the weighted variance. Hence

$$
\operatorname{Var}_\lambda(d_i)\ge1-\tfrac32 e^2. \tag{3}
$$

Only the two extreme heights are now needed. Put $x=-\min_i z_i$, $y=\max_i z_i$, both in $[0,1]$. Define $d=\sqrt{c-2ax}$ and $g=\sqrt{c+2ay}$. We have $d\le d_i\le g$ and $\sum_i\lambda_i d_i^2=c$. Averaging $(d_i-d)(g-d_i)\ge0$ gives $\sum_i\lambda_i d_i\ge(c+dg)/(d+g)$. Thus

$$
\operatorname{Var}_\lambda(d_i)
\le c-\frac{(c+dg)^2}{(d+g)^2}
=\frac{(c-d^2)(g^2-c)}{(d+g)^2}
=\frac{4a^2xy}{(d+g)^2} . \tag{4}
$$

This upper bound is nondecreasing in each of $x,y$. For example the derivatives with respect to $g,d$ are $2(c-d^2)(c+dg)/(d+g)^3\ge0$ and $2(c-g^2)(c+dg)/(d+g)^3\le0$, respectively.

For the extreme pair, (2) and Cauchy–Schwarz in the horizontal plane also require

$$
dg+(x-a)(y+a)-e^2\le\sqrt{(1-x^2)(1-y^2)} . \tag{5}
$$

If all heights coincide then they vanish and (3)–(4) already contradict one another. These inequalities also cover poles. No azimuthal coordinate or division by a horizontal length is used.

### 4.3 Integer certificate for the square

`lemma4_exact.py` checks that (3)–(5) cannot hold together anywhere in the closed unit square for any table row. For a box $[x_0,x_1]\times[y_0,y_1]$ there are two ways to finish.

1. **Variance.** Evaluate the right side of (4) at $(x_1,y_1)$. If it is strictly less than (3), the entire box is excluded.
2. **Extreme pair.** Bound $dg$ below by $\sqrt{(c-2ax_1)(c+2ay_0)}$. Bound $(x-a)(y+a)$ below by $(x_0-a)(y_*+a)$, using $y_*=y_0$ if $x_0\ge a$ and $y_*=y_1$ otherwise. If the resulting lower bound on the left of (5) strictly exceeds its right side at $(x_0,y_0)$, the box is excluded.

The code clears denominators with $Q=10^8\,2^{20}$, so the input decimals, $a,e$ and every dyadic split through depth 20 are exact. It uses `math.isqrt`, rounding each square root down in the denominator of (4) and on the left of (5). In the latter test an integer lower bound in units $Q^{-2}$ must **strictly** exceed the floor of the scaled right side. This puts it above the actual right side. Any undecided box is split into its four closed children or raises an error at the depth limit. The table accounts for 2,174 terminal boxes with no undecided box. This proves (1) and Lemma 4. $\square$

The unbiased row also follows from $3(0.816)^2<2$ and [4, Lemma 2]. The original four-height interval calculation for the ten biased rows is retained separately in `lemma4_iv.py`.

## 5. Verifying a vertex model

For each vertex take $M_{\rm raw}=M_{{\rm geom},v}$ or $M_{{\rm asym},v}$ as appropriate. We work in a convenient qubit basis with

$$
M=(U^\dagger\otimes I_4)\frac{M_{\rm raw}}{\operatorname{Tr}M_{\rm raw}}(U\otimes I_4)
=\tfrac12\left(I_2\otimes M_B+\sum_{j=x,y,z}\sigma_j\otimes M_j\right).
$$

A positive rescaling and a unitary change of qubit basis preserve existence of the model. No accuracy of an eigensolver is needed to choose that basis.

### 5.1 Spheroids and finite sets of directions

Each slice specifies $m$ vectors $d_\ell$ and an ellipsoid of semiaxes $(a_{xy},a_{xy},b_z)$, also called a spheroid here. The required inclusion is

$$
\{\,(a_{xy}u_x,a_{xy}u_y,b_z u_z):\|u\|\le1\,\}
\ \subseteq\ \operatorname{conv}\{\pm d_\ell:1\le\ell\le m\}. \tag{6}
$$

The proposals in `polyhedra.py` use two sets. $D_p$ has the north pole and seven staggered rings at polar angles $2.5,6,13,25,42,62,81$ degrees, with $6,8,10,12,14,16,16$ directions respectively. $D_{46}$ comes from a threefold subdivision of the icosahedron followed by radial projection.

| Set | $m$ | Signed points | Triangles | $(a_{xy},b_z)$ used |
|---|---:|---:|---:|---|
| $D_p$ | 83 | 166 | 328 | $(0.8971,0.9993)$, $(0.9084,0.9990)$, $(0.9252,0.9980)$, $(0.9339,0.9970)$, $(0.9467,0.9950)$ |
| $D_{46}$ | 46 | 92 | 180 | $(0.9716,0.9716)$ |

For the proof, `rational_checks.py` uses a grid denominator $D=10^{15}$. It takes integer proposals by rounding $(D-20)$ times the point coordinates, and divides by $D$. It checks the exact antipodal pairing, nonzero norms at most one, and the following conditions on the triangles. For an oriented triangle $A,B,C$ define $n=(B-A)\times(C-A)$ and $h=n\cdot A$. All triangles have $h>0$, each directed edge occurs once with a reverse edge, and for every used spheroid on that set,

$$
a_{xy}^2(n_x^2+n_y^2)+b_z^2 n_z^2<h^2. \tag{7}
$$

Here is why this suffices even if rounding changes coplanarity. Project the triangles radially onto the sphere. Each projects injectively, with positive orientation because $h>0$. The number of covering triangle interiors at a generic point is constant across each open edge arc. The two faces sharing it have opposite boundary orientations, hence their changes in count cancel. A path avoiding vertices and isolated arc crossings and crossing edges transversely connects generic points. Coincident arcs contribute paired cancellations too. Thus the count is constant and positive, since there is at least one triangle. Closure covers the remaining directions. Each ray therefore meets a triangle, and (7) puts the spheroid's support strictly behind its plane. The ray up to that triangle is in the convex hull by central symmetry. This proves (6). The vectors need no exact unit-length assumption.

### 5.2 Sign moments and continuous projective measurements

The data at a vertex specify $K$ sign strings $s_k\in\{-1,1\}^m$, positive Bob matrices $H_k,R_0,R_1$, and three Hermitian matrices $\chi_x,\chi_y,\chi_z$. Put

$$
\chi_B=\sum_k H_k,\qquad
E_\ell=\sum_k s_{k,\ell}H_k-d_\ell\cdot\chi .
$$

The signed moments can be made exact. Write $E_\ell=E_\ell^+-E_\ell^-$ for its positive and negative parts. For each string $s$ put

$$
H(s)=\sum_{k:s_k=s} H_k+
2^{-(m-1)}\sum_{\ell=1}^m
\left(\mathbf 1_{s_\ell=1} E_\ell^-+\mathbf 1_{s_\ell=-1} E_\ell^+\right).
$$

Every $H(s)$ is positive semidefinite. Summing over strings gives

$$
\sum_s H(s)=\chi_B+\Delta_E,\qquad
\Delta_E=\sum_\ell |E_\ell|,\qquad
\sum_s s_\ell H(s)=d_\ell\cdot\chi .
$$

Indeed, for a fixed $\ell$ there are $2^{m-1}$ choices for the remaining signs, and each different sign has mean zero among them. This argument avoids storing the exponentially large correction.

For a unit measurement direction $u$, write its scaled vector in (6) as $\sum_\ell (q_\ell^+-q_\ell^-)d_\ell$ where all $q_\ell^\pm\ge0$ and $\sum_\ell(q_\ell^++q_\ell^-)=1$. Alice outputs $s_\ell$ with probability $q_\ell^+$ and $-s_\ell$ with probability $q_\ell^-$. The sum and difference of the two assemblage elements give exactly the projective model for the blocks

$$
(\chi_B+\Delta_E,\ a_{xy}\chi_x,\ a_{xy}\chi_y,\ b_z\chi_z).
$$

The hidden ensemble is independent of $u$.

For geometric slices use the scheduled $\xi=(I_2+p_\xi\sigma_z)/2$, $\eta_p$ and Lemma 4. Measuring a simulated $\mathcal N_{\eta_p,\xi}(E)$ on these blocks gives the desired model for effect $E$ with the transformed blocks below. In slice 00 take $\eta_p=1,p_\xi=0$ and keep the projective model, as required by Lemma 3. In both cases add $|0\rangle\langle0|\otimes R_0+|1\rangle\langle1|\otimes R_1$. Writing $\beta=(1-\eta_p)p_\xi$, the modeled operator $\widehat M$ now has blocks

$$
\begin{array}{rl}
\widehat M_B&=\chi_B+\Delta_E+R_0+R_1,\\
\widehat M_x&=\eta_p a_{xy}\chi_x,\qquad
\widehat M_y=\eta_p a_{xy}\chi_y,\\
\widehat M_z&=\beta(\chi_B+\Delta_E)+\eta_p b_z\chi_z+R_0-R_1.
\end{array}
$$

### 5.3 Absorbing both residuals

Let $\widehat M_0$ denote these formulas with $\Delta_E$ set to zero and put $\xi'=(I_2+\beta\sigma_z)/2$. The two positive scalar reserves are $\delta_{\rm abs},\delta_1$. Compute

$$
\delta M=M-\widehat M_0-\xi'\otimes(\delta_{\rm abs}I_4/4)-\delta_1 I_8/8.
$$

Then

$$
M-\widehat M=\xi'\otimes\big(\delta_{\rm abs} I_4/4-\Delta_E\big)
+\frac{\delta_1}{8}\left(I_8+\frac{8}{\delta_1}\delta M\right). \tag{8}
$$

The first term is a positive product if $\sum_\ell\|E_\ell\|_F<\delta_{\rm abs}/4$, since $\|\Delta_E\|_{\rm op}\le\sum_\ell\|E_\ell\|_F$. The second is separable if $\|\delta M\|_F\le\delta_1/8$, by the unnormalized Frobenius ball of Gurvits and Barnum [6, Theorem 1]. Thus satisfying the two norm tests gives exact assemblages for $M$. The residuals are paid for by (8) even when they are nonzero.

### 5.4 What the integer checks certify

The fields for vertex $v$ in a slice archive are `U_v`, `S_v`, `sig_v`, `R0_v`, `R1_v`, `chi_v` and `d_v`, where the suffix is the decimal vertex index. `V` is the vertex count and `m` the number of directions. `S_v` stores bits in big-endian order within each byte, with one representing $+1$. `d_v` stores the reserves. The stored real vectors have the four diagonals followed by the six real and six imaginary upper-triangular components in lexicographic order, the latter twelve scaled by $\sqrt2$.

The verifier treats these data as proposals for witnesses. All proof inequalities use the resulting rational data. In particular, the grid rounding need not approximate any particular optimizer to a specified error.

* **Positive matrices.** Undo the off-diagonal scaling, multiply by $D$ and round to integers. Divide the resulting Hermitian matrices by $D$ to define the witnesses. `positive4` tests strict positivity by replacing a Hermitian block $\begin{pmatrix}a&v^\dagger\\v&B\end{pmatrix}$ with $aB-vv^\dagger$ after checking $a>0$. This is a positively scaled Schur complement. For all $H_k,R_0,R_1$ it succeeds even after subtracting $4\cdot10^{-8}I_4$. For the raw upper-left blocks $G_v$ or $A_{0,v}$ it succeeds after subtracting $0.034 I_4$.
* **Basis and exact target.** Remove an approximate global phase from the proposed qubit unitary and choose Gaussian integers $a,b$ by rounding its scaled first column. Use exactly $U=\begin{pmatrix}a&-\bar b\\ b&\bar a\end{pmatrix}/\sqrt{|a|^2+|b|^2}$ with nonzero denominator. The square root cancels in conjugation. The coordinates and $h_v^2$ of Section 6 are rational. The only remaining irrational input is $\sqrt3$ in $C$. Evaluate the target at both ends of $[k/D,(k+1)/D]$ for $k=\lfloor\sqrt{3D^2}\rfloor$. The trace is positive and identical at the two ends because $C$ has zero trace. The normalized target is therefore affine in this input. Positivity of the shifted upper-left block and the Frobenius bound on $\delta M$ follow throughout by convexity.
* **Norm bounds.** The sign sums use signed 64-bit integers only after checking that $K D<2^{63}$ and every summed entry has magnitude at most $D$. Larger products use Python integers. For a Hermitian block the squared Frobenius norm counts each off-diagonal component twice. For a Pauli expansion with factor $1/2$ it equals half the sum of the four squared block norms. `check_vertex` upper-bounds each norm by taking an integer square root after clearing denominators and adding one unit, in units of $D^{-2}$ for $E_\ell$ and $D^{-1}$ for $\delta M$. It checks the strict inequalities before converting anything to decimal for display.

These tests use no eigenvalue tolerance or floating-point residual pad. Section 6 reports the original padded numerical calculation separately.

## 6. Filter coverage and certificate results

### 6.1 Why the meshes cover a continuum

The decimal strings in `certs/schedule.json` specify exact rationals. `inventory` checks consecutively numbered slices, strict increase within each slice, equality of adjacent endpoints, initial endpoint zero, final endpoint one and the presence of precisely the scheduled archives. Slice 00 uses $\mu=0.20$ and $\eta_{\rm cap}=0.40$, so $\mu\eta_{\rm cap}=0.080$ exactly. Slices 01–60 use Lemma 2. In each slice $\mathcal D(r)\subseteq\mathcal D(r_{\min})$.

`geometry.py` proposes a polygon and triangulation of the wedge by intersecting tangents to the circle with center $(-1,0)$ and radius $\sqrt{2-r_{\min}^2}$, and subdividing radially. For the proof, `rational_checks.mesh` rounds the proposed coordinates after expanding about zero by $1+10^{-10}$, with the grid denominator $D$ of Section 5.4. The small expansion provides room for rounding. The checks on the resulting coordinates are exact.

1. Each vertex has $0\le y\le x$. All triangles are strictly counterclockwise. After canceling oppositely directed edges, the remaining edges form a single cycle from the origin out along $y=0$, then in strictly increasing polar angle, then back along $y=x$.
2. For each edge $A\to B$ of the intervening chain, take $n=(B_y-A_y,A_x-B_x)$. It satisfies

   $$
   n\cdot(A+(1,0))>0,\qquad
   (n\cdot(A+(1,0)))^2\ge (2-r_{\min}^2)\|n\|^2 .
   $$

   Thus the whole disk is on the inward side. Every ray of the wedge meets this angular chain, and the part of the disk on that ray is covered up to the intersection. This proves enclosure. The signed triangle boundaries sum to the cycle, so the sum of triangle winding numbers equals one at every interior point away from their edges. The closed triangles cover the whole enclosed region by continuity.
3. For each vertex set $h_v^2$ to the maximum squared diameter of its incident triangles, computed from the rounded points. This gives the hypotheses on every $h_v$ used in Section 3.

Consequently the models of Section 5 imply the hypotheses of Lemmas 2 and 3 for the full wedge. Lemma 1 now gives the theorem, including the success-conditioned shared distribution for each filter pair.

### 6.2 The ten replacement archives

The original 51 archives account for 864 vertices. They and the schedule are unchanged. The ten files below were fitted anew. The seed column identifies an original archive used to initialize the search. Every stored solution is tested against the mesh and target **of its own row**. Here $K_{\max}$ counts stored sign strings before the analytic correction.

| Archive in `certs/` | Closed $r$ interval | Vertices | Seed | $K_{\max}$ |
|---|---|---:|---:|---:|
| [slice_02.npz](certs/slice_02.npz) | [0.0832, 0.0865] | 23 | 01 | 351 |
| [slice_05.npz](certs/slice_05.npz) | [0.0934, 0.0971] | 23 | 04 | 323 |
| [slice_13.npz](certs/slice_13.npz) | [0.1262, 0.1312] | 23 | 12 | 291 |
| [slice_14.npz](certs/slice_14.npz) | [0.1312, 0.1364] | 23 | 15 | 251 |
| [slice_21.npz](certs/slice_21.npz) | [0.1664, 0.1730] | 18 | 20 | 283 |
| [slice_26.npz](certs/slice_26.npz) | [0.195, 0.2047] | 18 | 27 | 277 |
| [slice_28.npz](certs/slice_28.npz) | [0.2149, 0.2256] | 18 | 27 | 289 |
| [slice_45.npz](certs/slice_45.npz) | [0.4725, 0.480] | 13 | 40 | 500 |
| [slice_53.npz](certs/slice_53.npz) | [0.6741, 0.7145] | 13 | 52 | 500 |
| [slice_54.npz](certs/slice_54.npz) | [0.7145, 0.720] | 8 | 55 | 248 |
| **Total** | | **180** | | **500** |

`restore_slices.py` eliminates $\chi_B,\chi_x,\chi_y,\chi_z$ using the four target blocks, leaving affine moment constraints and positive matrices. It uses relaxed Douglas–Rachford iterations, projecting onto the affine equations and positive cones, and searches for additional sign strings when needed. In slices 45 and 53 it also uses the preceding fit within a slice and selects columns by pivoted QR to retain the span. This is a way to *find* certificates. Neither convergence nor optimality of the search is assumed.

### 6.3 Margins

Let $E^+$ and $M^+$ be the vertex-wise upper bounds computed in Section 5.4 for $\sum_\ell\|E_\ell\|_F$ and $\|\delta M\|_F$. The following are conservative bounds, rounded outward. Each slack is formed using the reserve of that vertex **before** taking the minimum.

| Certified quantity | 180 replacements | All 1,044 vertices |
|---|---:|---:|
| $\max E^+$ | $<3.124\cdot10^{-12}$ | $<3.496\cdot10^{-5}$ |
| $\min(\delta_{\rm abs}/4-E^+)$ | $>1.9999\cdot10^{-5}$ | $>5.9068\cdot10^{-6}$ |
| $\max M^+$ | $<1.932\cdot10^{-11}$ | $<2.035\cdot10^{-11}$ |
| $\min(\delta_1/8-M^+)$ | $>2.4998\cdot10^{-7}$ | $>2.4997\cdot10^{-7}$ |

All 61 intervals and 1,044 vertices pass. The smallest raw upper-left block eigenvalue exceeds $0.034$ and all hidden and boundary matrices exceed $4\cdot10^{-8} I_4$. See [per-slice integer results](trace/rational-checks.txt).

For comparison, the original float64 diagnostic in `cert_core.py` uses the original high-precision mesh, a numerical polar factor, a diagonal lift and explicit residual pads. On the same archives its displayed minimum upper-left eigenvalue is $0.034099$, minimum pre-lift hidden or boundary eigenvalue $4.931\cdot10^{-8}$, maximum moment sum $3.496\cdot10^{-5}$ and maximum matrix residual $7.236\cdot10^{-11}$. The minimum padded slacks are $5.906\cdot10^{-6}$ and $2.482\cdot10^{-7}$. The two sets of diagnostics concern slightly different realizations of the stored proposals. In particular the integer check uses no lift. The maximum $K$ is now 500.

## 7. Reproduction and records

The checked environment used Python 3.10.19 with the packages in `requirements.txt`. Run with Python assertions enabled from the folder containing this file. The verifier needs no optimization solver, network access or saved solver state.

```bash
python3 -u verify_all.py
```

The verifier checks the inventory, symbolic identities, the integer Lemma 4 partition, both radial covers, all slice meshes, all vertex inequalities and the original padded numerical diagnostics. Its last lines should report **61 slices / 1044 vertex certificates verified** and **ALL CHECKS PASSED**. The [verification log](trace/verify-all.txt) gives the output from a clean copy. The following commands are optional.

```bash
sha256sum -c certs/SHA256SUMS
python3 lemma4_exact.py
python3 rational_checks.py
python3 test_revision.py
python3 -u verify_all.py --also-iv
```

The manifest covers the schedule and all 61 archives. The two stand-alone proof scripts give the box counts and the per-slice bounds. [Regression tests](trace/tests.txt) compare the Schur pivots to exact principal minors, compare the integer targets to direct matrix products and test rejection of missing archives, endpoint gaps and damaged witnesses. The last command additionally repeats the slower, original `mpmath.iv` calculation for the ten biased parameter pairs. The integer test of Section 4 is sufficient on its own.

To reproduce the ten replacements without touching any existing archive, choose a fresh directory name, for example `rebuild`, and run

```bash
python3 -u restore_slices.py --fresh rebuild
python3 -u rebuild/verify_all.py
```

The first command copies the verification code, schedule and 51 input archives into the new directory, then fits the other 180 vertices. The same two commands work from the [public follow-up](https://github.com/Schuture/physics-commons-solutions/tree/21a565fafb98ec6cd025f5b675d1e0a6c89adb4f/swarm/PC-003112), which includes the fitting code and the required 51 inputs. The public tree at that commit has only 55 archives in total. Use the 61 files in this release or verify the new `rebuild` directory. In the [repeat run](trace/rebuild-check.txt) the schedule and all 61 archives matched the manifest byte for byte. Platform-dependent floating-point iterations can produce different valid witnesses. Verify the resulting files directly. The original `generate_certs.py` remains available for the broader search with Clarabel, which is unnecessary for either command above.

**Provenance.** The [original team's export](https://github.com/Schuture/physics-commons-solutions/tree/21a565fafb98ec6cd025f5b675d1e0a6c89adb4f/swarm/PC-003112/trace) was linked in the [author's follow-up](https://github.com/OpenRSI-Foundation/physics-commons/issues/7568#issuecomment-8101635031). The [local index](trace/README.md) identifies the [solver's search and proof development](trace/original/10.jsonl) and the [verifier's audit](trace/original/18.jsonl), with an extraction script to check the selected timestamped tool events. The [revision log](trace/events.md) separately records the new fits, the two-height test and the integer checks.

## References

1. F. Hirsch, M. T. Quintino, J. Bowles, T. Vértesi and N. Brunner, [Entanglement without hidden nonlocality](https://arxiv.org/abs/1606.02215).
2. J. Bowles, F. Hirsch, M. T. Quintino and N. Brunner, [Sufficient criterion for guaranteeing that a two-qubit state is unsteerable](https://arxiv.org/abs/1510.06721).
3. F. Hirsch, M. T. Quintino, J. Bowles and N. Brunner, [Genuine hidden quantum nonlocality](https://arxiv.org/abs/1307.4404).
4. F. Hirsch, M. T. Quintino, T. Vértesi, M. Navascués and N. Brunner, [Better local hidden variable models for two-qubit Werner states and an upper bound on the Grothendieck constant $K_G(3)$](https://arxiv.org/abs/1609.06114).
5. M. Oszmaniec, L. Guerini, P. Wittek and A. Acín, [Simulating positive-operator-valued measures with projective measurements](https://arxiv.org/abs/1609.06139).
6. L. Gurvits and H. Barnum, [Largest separable balls around the maximally mixed bipartite quantum state](https://arxiv.org/abs/quant-ph/0204159), *Phys. Rev. A* **66**, 062311 (2002).
7. L. Tendick, H. Kampermann and D. Bruß, [Activation of nonlocality in bound entanglement](https://arxiv.org/abs/1904.07899).
