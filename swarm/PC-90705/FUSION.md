**Summary — proved.** For the spin-one chain (18) of [K] and the antiferromagnetic sign of the polynomials in (20) I obtain a uniform bound $S_N(n)\le C_s\log(1+n)$. The proof works directly with finite lattices, for every fixed spin. It also gives an alternative proof of the logarithmic upper bound for spin $1/2$ without an external critical-model theorem. The exact coefficient for higher antiferromagnetic spins remains open here. See §11 of [NOTES.md](NOTES.md) for the distinction between the two signs.

# Appendix S. Rational spin chains and simultaneous estimates for many intervals

## S.1. Model and conclusions — proved

Fix $m=2s\in\{1,2,\ldots\}$, $d=m+1$, $V=\mathbb C^d$, with spin $s$ in the usual orthonormal weight basis $|j\rangle$, $S^z=j-s$, $0\le j\le m$. The raising operator takes $j$ to $j+1$ with coefficient $\sqrt{(m-j)(j+1)}$. Write $H_l^{\rm har}=\sum_{a=1}^l 1/a$, including $H_0^{\rm har}=0$. For the total bond spin projectors $\Pi_l$ of §11 use
\[
 h=\sum_{l=0}^m 2(H_l^{\rm har}-H_m^{\rm har})\Pi_l,\qquad
 H=\sum_{x\bmod N}h_{x,x+1}.
\]
Thus $h=-F(\mathbf S_1\cdot\mathbf S_2)$ for the polynomial of [K, (20)]. At spin one $2h=X-X^2$ for $X=\mathbf S_1\cdot\mathbf S_2$, exactly (18). At spin $1/2$, $h=2X-1/2$. This appendix uses **physical**, unconjugated spin coordinates and this normalization, with natural logarithms. Constants may depend on $m$. For every even $N\ge4$ the ground state is a unique singlet. Write $e_N$ for its energy per site and put
\[
 e_\infty=-H_m^{\rm har}-\int_0^\infty\sum_{j=1}^m e^{-jt}\tanh(t/2)\,dt .
\]
We prove the estimates
\[
 \begin{split}
 0\le e_\infty-e_N&\le C/N^2,\\
 2 S_N(n)-S_N(n-1)-S_N(n+1)&\ge 2(e_\infty-e_N),\qquad 1\le n<N,\\
 S_N(n)&\le C\log(1+n),\qquad 1\le n\le N/2.                 \tag{S1}
 \end{split}
\]
The proof does not require an ansatz for complex Bethe roots or completeness of the Bethe vectors. We adapt Appendix A, based on [T], and the circuit proof in Appendix G. We also use an estimate on the spectrum that allows a **polynomial** loss in the number of levels on a bounded rescaled window. This loss could cost a logarithm in the entropy at *each* doubling from §4.4. We give a different iteration that pays a total of order $\log n$.

**Ground state.** Conjugate temporarily by the diagonal $(-1)^j$ on alternate sites. Then on each fixed bond magnetization, $A=2X+2s(s+1)$ is an irreducible tridiagonal matrix with negative off-diagonals between neighbors. Its eigenvalues are $l(l+1)$. For $t>0$ the matrix with eigenvalues $e^{-tl}$ on these eigenspaces has strictly positive entries in each such block. Indeed
\[
 e^{-t\sqrt{a}}=\frac{t}{2\sqrt\pi}\int_0^\infty u^{-3/2}e^{-t^2/(4u)}e^{-ua}\,du
 \qquad(a>0).
\]
To see this, substitute $x=t/(2\sqrt u)$ and differentiate $\int_0^\infty e^{-x^2-b^2/x^2}dx$ for $b>0$. Substitution $x\mapsto b/x$ gives derivative equal to $-2$ times the integral, and the value at zero is $\sqrt\pi/2$. Use $a=A+1/4$, multiply by $e^{t/2}$, and note that $e^{-uA}$ is strictly positive by the exponential series after adding a scalar to $-A$. Now
\[
 H_l^{\rm har}=\int_0^\infty\frac{1-e^{-tl}}{e^t-1}\,dt
\]
by a finite geometric sum. Hence the conjugated bond $h$ has strictly negative off-diagonals within each block.

All configurations with a given total magnetization are connected by unit transfers between adjacent sites. For example moving units towards the left whenever a space is available packs them into a unique left-justified configuration. The ground state in magnetization zero is therefore simple with strictly positive coefficients by Perron–Frobenius, shifting and negating the Hamiltonian. The product of singlets on disjoint nearest-neighbor pairs has nonnegative coefficients after the same conjugation and a choice of phase, since each singlet is proportional to $\sum_j(-1)^j|j,m-j\rangle$. It has nonzero overlap. Returning to physical coordinates, the unique sector ground state must have spin zero by spin invariance. Every multiplet on an even ring has a zero weight. This proves the asserted global uniqueness.

## S.2. Local algebra — proved

Let $P$ be the flip of two tensor factors, and put
\[
 \begin{split}
 \check R(z)&=\sum_{l=0}^m r_l(z)\Pi_l,\quad R(z)=P\check R(z),\\
 r_l(z)&=\prod_{a=1}^l(1-z/a)\prod_{a=l+1}^m(1+z/a),\quad
 \Phi(z)=\prod_{a=1}^m(1-z^2/a^2).
 \end{split}
\]
We have $R(0)=P$, $\check R'(0)=-h-H_m^{\rm har}$ and $R(z)R(-z)=\Phi(z)1$. The leading coefficient of $R$ is $(-1)^m/m!$ times the identity. Indeed $P$ on spin $l$ acts by $(-1)^{m-l}$, as is also seen by subtracting its traces on the weight $l+1$ and weight $l$ spaces in the order $\operatorname{Tr}_l-\operatorname{Tr}_{l+1}$. A weight $q\ge0$ has one fixed basis vector for $q\equiv m\bmod 2$ and none otherwise.

We record proofs of the two identities needed for rows. With $C|j\rangle=(-1)^j|m-j\rangle$, write $R^{\tau_i}$ for transpose on index $i$ followed by conjugation by $C$ there. The identities are
\[
 \begin{split}
 \check R_{12}(u-v)R_{13}(u)R_{23}(v)
    &= R_{13}(v)R_{23}(u)\check R_{12}(u-v),\\
 R(z)^{\tau_i}&=(-1)^m R(1-z).                                \tag{S2}
 \end{split}
\]
On a common two-dimensional auxiliary space use the Pauli matrices and $L_j(a)=a1+\boldsymbol\sigma\cdot\mathbf S_j$. Then
\[
 \check R_{12}(b-a)L_1(a)L_2(b)=L_1(b)L_2(a)\check R_{12}(b-a).
                                                                    \tag{S3}
\]
The scalar coefficient in Pauli coordinates is $ab+X$. The vector coefficient on the left before multiplication by $\check R$ is $b\mathbf S_1+a\mathbf S_2+[X,\mathbf S_1]$, since $[X,\mathbf S_1]=i\mathbf S_1\times\mathbf S_2$. Its diagonal blocks in spin $l$ match because exchanging sites exchanges $\mathbf S_1,\mathbf S_2$ and the flip is scalar on that block. The off-diagonal blocks of $\mathbf S_1$ can connect only adjacent spins. In fact the map from a vector and a state of spin $l'$ to the corresponding spin component acting on that state intertwines spin $1$ times spin $l'$ with the output, by the commutation relations. The former contains just spins $l'-1,l',l'+1$ for $l'\ge1$ and spin one for $l'=0$, by weight counting. On neighboring $l,l'$ the required scalar identity is
\[
 r_l(z)(z+y_l-y_{l'})=(-z+y_l-y_{l'})r_{l'}(z),
 \qquad y_l=l(l+1)/2-s(s+1),\quad z=b-a.
\]
It follows from $y_l-y_{l-1}=l$ and the ratio of consecutive $r_l$.

Multiplication by $P$ turns (S3) into the relation for $R_{12}(x_1-x_2)$ reversing the order of $L_1(t-x_1)L_2(t-x_2)$, for all $t$. For generic parameters, operators reversing the order of two or three such factors are unique up to scalar. Indeed a product of the pair intertwiners is invertible for generic parameters. Dividing by such a product gives an operator commuting with all entries of the ordered product as a matrix in the Pauli space, at every $t$. Those entries generate the full matrix algebra on the sites. To verify genericity set $x_j=B c_j$ with distinct constants $c_j$, take $t=x_i$ for each $i$ and divide by $B^{q-1}$ for $q$ factors. As $B\to\infty$ the products tend to nonzero multiples of $\boldsymbol\sigma\cdot\mathbf S_i$. Their entries generate the individual site algebras by weight projections and raising and lowering. A finite list of words spanning in this limit has a nonzero minor, so the same generation holds off a proper polynomial zero set. Thus the two ways to reverse three factors by adjacent exchanges agree up to scalar. Both products act by the same scalar on the all-highest-weight vector. In detail the products are $R_{12}(x_1-x_2)R_{13}(x_1-x_3)R_{23}(x_2-x_3)$ and the reverse product. Polynomial continuation and multiplication by $P_{12}$ give the first identity of (S2).

For the second, apply $\tau_1$ to $R_{12}(b-a)L_1(a)L_2(b)=L_2(b)L_1(a)R_{12}(b-a)$. Transpose reverses the site-one factors but leaves the order of the Pauli matrices fixed. With $\bar L_1(a)=a1-\boldsymbol\sigma\cdot\mathbf S_1$ we get
\[
 \bar L_1(a)R^{\tau_1}L_2(b)=L_2(b)R^{\tau_1}\bar L_1(a).
\]
Here $C(S^a)^t C^{-1}=-S^a$ by the weight-basis matrices. Since $(\boldsymbol\sigma\cdot\mathbf S)^2=s(s+1)-\boldsymbol\sigma\cdot\mathbf S$, the inverse of $\bar L_1(a)$ is proportional to $L_1(a+1)$. Hence $R^{\tau_1}$ reverses $L_2(b)L_1(a+1)$ for all simultaneous shifts of the parameters and must be proportional to $R(1-z)$, $z=b-a$. The proportionality is rational, then polynomial because the entries of $R(1-z)$ have no common polynomial factor ($r_0$ and $r_m$ have disjoint roots). Degree and leading coefficient give the constant $(-1)^m$. The other site follows by exchange.


## S.3. Strip norm and inversion — proved

Use $T_N(z)=\operatorname{Tr}_a R_{a1}(z)\cdots R_{aN}(z)$ with auxiliary space $V$. All $R$ have real coefficients and are symmetric matrices. As in Appendix A, (S2) gives commuting normal rows with
\[
 T_N(z)^*=T_N(1-\bar z),\qquad
 T_N(0)^* T_N'(0)=-H-N H_m^{\rm har}.
\]
For the adjoint, transposing the physical site turns the vertex into $(-1)^m R(1-\bar z)$ up to conjugation by $C$ on the auxiliary space, since $R$ commutes with $C\otimes C$ by simultaneous spin rotation. The signs cancel for even $N$. The derivative follows by using $P$ at every site except one where the insertion is $P\check R'(0)$, so after undoing the shift we sum $\check R'(0)$ over bonds. By uniqueness the ground vector $\Omega$ is a common eigenvector. Denote its eigenvalue by $\Lambda_0(z)$, with $N$ implicit, and write $\Lambda(z)$ for any joint eigenvalue. We claim
\[
 \begin{split}
 \|T_N(z)\|=|\Lambda_0(z)|>0
        &\qquad(0\le\Re z\le1),\\
 \left\|T_N(z)T_N(z+1)/\Phi(z)^N-1\right\|
       \le(d^2-1)|\tan(\pi z/2)|^N
        &\qquad(|\Re z|<1/2).                                 \tag{S4}
 \end{split}
\]

First $T_N(z)$ is never zero. The linear map $B\mapsto\operatorname{Tr}_2(R(z)(1\otimes B))$ on $\operatorname{End}(V)$ is nonzero as $R(z)\ne0$. It is equivariant for spin conjugations. The representation on $\operatorname{End}(V)$ has each spin $0,\ldots,m$ once, by counting the differences of weights. Each spin space is closed under adjoint, since the Casimir $\sum_a[S^a,[S^a,\cdot]]$ respects it and commutes with adjoint. Choose a nonzero Hermitian $B$ in a spin space on which the map acts by a nonzero scalar $b$. Then $\operatorname{Tr}(T_N(z) B^{\otimes N})=b^N\operatorname{Tr} B^N\ne0$.

In the matrix coordinates of Appendix A use reversal and $C$ on the right half in place of reversal and bit flip. More precisely the right basis vector with coordinates $r$ is $C^{\otimes N/2}|r^{\rm rev}\rangle$. Right monodromy entries with exchanged auxiliary indices are the complex conjugates of the left ones at $v'=1-\bar z$, multiplied by $(-1)^{mN/2}$. This follows by transposing the auxiliary indices and applying (S2), since conjugations by $C$ and by $C^{-1}$ coincide. The signs cancel in the product of two rows. For $0<\Re z<1$, $\check R(z-v')$ is real positive definite since each factor defining $r_l$ is positive. Consequently (A3) at zero twist holds with these $R$ and this $\check R$. In particular $\mathcal K=T_N(z)T_N(z)^*$ preserves the cone of positive semidefinite matrices. Its top eigenspace contains a nonzero positive semidefinite matrix by taking powers as in Appendix A.

For small positive real $z$ the unique top eigenvector of $\mathcal K$ is $\Omega$, by $\mathcal K=1-2z(H+N H_m^{\rm har})+O_N(z^2)$ and common diagonalization. Choose its phase so that the representing matrix is positive semidefinite. It is an eigenmatrix for all $\mathcal K$ and its range is invariant under every Kraus matrix in (A3), since each summand there is positive on this matrix. Now the range proof after (A3) applies word for word with auxiliary dimension $d$. Invariance holds under all left monodromy entry products at $z,1-\bar z$, hence by polynomial identity also at $0,0$. These products generate all site matrix units using the half-ring shift and its square, as $R(0)=P$. Thus the matrix of $\Omega$ is positive definite. Pair it with a nonzero positive semidefinite top eigenmatrix to see that $\Omega$ has the top eigenvalue for each $\mathcal K$. This proves the first line of (S4), including the edges by continuity.

For inversion put
\[
 M(z)=R_{13}(z)R_{23}(z+1)/\Phi(z)
\]
with auxiliaries $1,2$ and physical site $3$. On the auxiliary singlet tensored with the physical site it acts by $(-1)^m$. Indeed pulling the second auxiliary action across $\sum_j |j\rangle\otimes C|j\rangle$ applies $\tau$ to its matrix on that factor, so one gets $(-1)^m R_{13}(z)R_{13}(-z)/\Phi(z)$. Denote the induced matrix on the quotient by $Q(z)$. It vanishes at $0$ since $R_{23}(1)$ has singlet range and $R_{13}(0)$ exchanges sites $1,3$.

On $\Re z=-1/2$, $z+1=-\bar z$ and
\[
 G M(z)=M(z)^{-*}G,\qquad G=\check R_{12}(-1).
\]
Indeed by (S2) the product on the left equals $R_{13}(z+1)R_{23}(z)G/\Phi(z)$, giving the claim by unitarity in the form $R(w)R(-w)=\Phi(w)1$. Here $G$ is positive semidefinite with kernel just the auxiliary singlet, since $r_l(-1)>0$ for $l>0$. Thus $Q(z)$ is unitary on this line in a single fixed metric on the auxiliary quotient tensored with the ordinary site metric. Contracting a product over $N$ sites by the auxiliary trace gives a norm bound $d^2-1$ for the quotient contribution. The singlet contribution is one, using evenness. On $\Re z=1/2$ the same bound follows by taking the adjoint of the closed product at $-\bar z$. The quotient contribution is analytic and bounded for fixed $N$ in the closed strip, including at imaginary infinity by degrees. It vanishes to order at least $N$ at zero. Division by $\tan^N(\pi z/2)$ and the maximum principle as in Appendix A prove (S4).

## S.4. Bulk function, pressure, curvature — proved

Put $a(t)=\sum_{j=1}^m e^{-jt}$ and
\[
 f(z)=\exp\int_0^\infty \frac{a(t)}{t}
 \left(1-\frac{e^{-zt}+e^{(z-1)t}}{1+e^{-t}}\right)dt .
\]
As in Appendix G this is analytic and nonvanishing on a strip containing the closed physical strip, with $f(0)=1$, $f'(0)=-e_\infty-H_m^{\rm har}$ and
\[
 |f(iy)|^2=|f(1+iy)|^2=\Phi(iy).
\]
In that closed strip $0\le\log|f(x+iy)|\le C\log(2+|y|)$ by convexity in $x$ of the numerator exponentials at $y=0$, the boundary formula, and $1-\cos(yt)\le\min(2,y^2t^2/2)$. More explicitly the bracket in the real part is $1-q_x(t)\cos(yt)$, where $0<q_x\le1$ and $1-q_x(t)=O(t^2)$ uniformly near zero.

Write $l_N(z)=\log|\Lambda_0(z)|-N\log|f(z)|$. Then
\[
        0\le l_N(1/2+iy)\le C/N,\qquad |y|\le1.                 \tag{S5}
\]
We claim the following pointwise control on both edges.
\[
 0\le l_N(it)=l_N(1+it)
    \le \tfrac12\log(1+(d^2-1)\tanh^N(\pi |t|/2)).                \tag{S6}
\]
The upper bound follows from (S4). To prove the lower bound let $U=R(it)/\sqrt{\Phi(it)}$, a unitary, and consider
\[
 \mathcal D(B)=d^{-1}\operatorname{Tr}_2 U(B\otimes1)U^*
\]
on the auxiliary matrix algebra. This unital map commutes with spin conjugations. It acts on each spin space by a real scalar since it preserves adjoints, as seen using the spin decomposition of S.3. Therefore
\[
 d^{-N}\operatorname{Tr}(T_N(it)T_N(it)^*)/\Phi(it)^N
                    =\operatorname{Tr}_{\operatorname{End}(V)}\mathcal D^N\ge1 .
\]
Indeed the matrix for one step on the pair of auxiliary indices has entries $d^{-1}\sum_{b,c} U_{ib,jc}\overline{U_{i'b,j'c}}$ in row $(i,i')$, column $(j,j')$, exactly those arising from the physical normalized trace at a vertex. The inequality uses even $N$ and the eigenvector $1$. Bound the mean squared singular value by the top one to finish (S6).

By (S4) the function $l_N$ is harmonic on the strip and continuous up to the edges, of growth $O_N(\log(2+|\Im z|))$ by polynomiality. Hence for $0<x<1$,
\[
 l_N(x+iy)=\int_{\mathbb R}l_N(it)\frac{\sin(\pi x)}2
  \left(\frac1{\cosh(\pi(t-y))-\cos(\pi x)}
       +\frac1{\cosh(\pi(t-y))+\cos(\pi x)}\right)dt .
\]
Indeed use the upper half-plane map $\exp(i\pi(z-iy))$ and the two half-lines of its boundary. The Poisson formula for this growth follows by mapping to the disc and using the mean value formula on increasing radii with the evaluation point mapped to the center. Close to the two exceptional ends the integrand in angle is dominated by a constant depending on $N,x,y$ times one plus the absolute log of angular distance to those ends. At $x=1/2$ the kernel is $1/\cosh(\pi(t-y))$. For $t\ge0$ use $\tanh(\pi t/2)\le 1-e^{-\pi t}$. Integration with the weight bounded by $C e^{-\pi|t|}$ for $|y|\le1$ gives (S5), by substituting $u=e^{-\pi|t|}$.

At $y=0$ divide by $x$ and let $x$ decrease to zero. By (S6), domination at zero follows from $l_N(it)=O_N(|t|^N)$, and at infinity from exponential kernel decay. Thus
\[
 N(e_\infty-e_N)=\partial_x l_N(0)
        =\pi\int_{\mathbb R}l_N(it)
             \frac{\cosh(\pi t)}{\sinh^2(\pi t)}\,dt=O(1/N)
\]
with a nonnegative right side. For the bound, integrate as for (S5) away from zero. On $|t|\le 1/4$ absorb $t^{-2}$ into two powers of the hyperbolic tangent, leaving exponential decay in $N$.

For the curvature bound in (S1) apply Appendix G with the gate $\check R(z)/f(z)$. At $z=iy$ it is unitary by $R(iy)R(-iy)=\Phi(iy)1$. Its reshaping from left input and output to right input and output is unitary at $z=1+iy$. Indeed the entry of $\check R$ with output $a',b'$ and input $a,b$ is $R_{b'a',ab}$, which as a matrix at $(b',b),(a,a')$ is $(R^{t_2})_{b'b,aa'}$. Apply (S2) and the ordinary unitarity at $-iy$. The gate at zero is one, with derivative $e_\infty-h$. All the norm and interpolation arguments of Appendix G now apply, with polynomial growth for each finite circuit as $|f|\ge1$. The factor 4 in (G2) is replaced by 2. Taking one gate gives the curvature bound.

## S.5. Counting with a polynomial prefactor — proved

Use $K_N=N(H-Ne_N)/\pi$, with eigenvalues $u_i=N\epsilon_i/\pi$, where $\epsilon_i$ are the physical excitation energies. For the center row write $\lambda_N=|\Lambda_0(1/2)|$, $U_N=T_N(1/2)/\lambda_N$. Put $g(z)=-\log|\Lambda(z)/\Lambda_0(z)|$ for a level and $D=g(1/2)$. A zero gives $+\infty$. As in (7),(9),(10) and (C5) we have
\[
 \epsilon=\partial_x g(0)\ge\pi\tanh(D/2),\qquad
 u_i\le C(1+N D_i)\quad(D_i\le D_*),                            \tag{S7}
\]
for some $D_*>0$. In detail, the strip map in (7) and (S4) give the first inequality. On compact subsets of $|\Re z|<1/2$ inversion in (S4) gives harmonicity for large $N$ and $g(z)+g(-\bar z)=O(e^{-cN})$. Thus (10) applies to each level with the new constants. It gives
$g(1/4)\le C\epsilon+O(e^{-cN})$ and $\epsilon\le Cg(1/4)+O(e^{-cN})$. When $D$ is small, $g(1/4)\le C D$ by the two-point argument of (C5). These facts prove (S7) with small widths absorbed into the constants.

At $z=1/2+iy$, where the rows are Hermitian, put $Z_{N,M}(z)=\operatorname{Tr}T_N(z)^M$ for even $N,M\ge4$. Then
\[
 Z_{N,M}(z)=Z_{M,N}(z)
\]
by interchanging the two array coordinates since $PRP=R$ (take the outgoing indices left and up). At $z=1/2$ set $F_{N,M}=\log Z_{N,M}(1/2)-NM\log f(1/2)$. Increasing $M$ by two increases $F_{N,M}$ by at most $2l_N(1/2)\le C/N$, by bounding two factors of the center row by its norm. By symmetry increase $N$ also by two. Iterating gives $F_{N,N}\le C\log N$. Consequently
\[
 \operatorname{Tr} U_N^N\le N^C,\qquad
 \operatorname{Tr} U_N^M\le M^C e^{C N/M}\quad(4\le M\le N,\ M\text{ even}) .
                                                                    \tag{S8}
\]
For the second use $Z_{M,N}\le\lambda_M^{N-M}Z_{M,M}$ and (S5).

For **all** $X\ge0$ we claim
\[
           \#\{i:u_i\le X\}\le N^C e^{C\sqrt{1+X}} .             \tag{S9}
\]
When $E=\pi X/N\le\pi/2$ use $D_i\le C X/N$ from (S7) in (S8), choosing even $M$ comparable to $N/\sqrt{1+X}$. For bounded $N$ use $d^N$.

When $E>\pi/2$, a zero at the center can invalidate that argument. Let $G$ be the mean of $g$ on the levels being counted. Then $G$ is nonnegative superharmonic on the strip, $G(1/4)\le C(1+E)$. There exists $z$ on the segment $I=\{1/2+iy:|y|\le1/10\}$ with
\[
                         G(z)\le C(1+E).
\]
Indeed in the disc of radius $3/8$ centered at $1/2$ integrate its positive Dirichlet Green function over poles on $I$ against length. In coordinates $p,q$ scaled to the unit disc this kernel is $\log|(1-\bar q p)/(p-q)|$. Its integral $J$ is bounded continuous by local integrability of the logarithm along the segment, zero on the circle, harmonic off the segment and positive at $1/4$. Apply the minimum principle on the slit disc to $G-(\min_I G)J/\max_I J$. Logarithmic singularities of $G$ are positive infinite and may be excised by small discs. This proves the assertion.

For every even $4\le M\le N$, Jensen's inequality, rotation at this **same** $z$, and (S5) now give
\[
 \#\{i:u_i\le X\}\,e^{-CM(1+E)}
     \le \frac{Z_{N,M}(z)}{|\Lambda_{0,N}(z)|^M}
     \le d^M \frac{|\Lambda_{0,M}(z)|^N}{|\Lambda_{0,N}(z)|^M}
     \le d^M e^{C N/M}.
\]
Take $M\asymp\sqrt{N/(1+E)}$, using $d^N$ alone if the optimizing value is below four. Since $X>N/2$, this proves (S9).


## S.6. Many separated components — proved

In the rest of the proof $W$ denotes an even comparison width. Let $A$ be a sufficiently large fixed integer divisible by eight and set $p_0=AW$. Use the state
\[
 Q_W=U_W^{2p_0}/\operatorname{Tr} U_W^{2p_0}.
\]
For every effect $Y$ supported in a matching arc of at most $W/2$ sites, $N\ge W$, the ground state of the $N$-ring satisfies
\[
                  \omega_N(Y)^2\le W^C\operatorname{Tr} Q_W Y .  \tag{S10}
\]
This is the argument of (18),(C4). For clarity, reflect the two vertical strips of widths $W/2,N-W/2$ in the trace of the $p$-th power of $T_N(1/2)^{p_0}Y T_N(1/2)^{p_0}$. In the adjoint strip each vertex is transposed on its horizontal pair. By (S2) this is the original vertex conjugated on the vertical spin by $C$, with sign $(-1)^m$. The signs cancel as there are $2p_0 p$ vertices per column. The new insertion is the complex conjugate of $Y$ with reversed site order and unitary site conjugations, another effect. Thus the Hilbert–Schmidt argument of §3.3 through the middle inequality of (18) applies, using Hermiticity of the center row and that $\Omega$ attains its norm in modulus. Replace the reflected effect by one, then bound the norm of the positive sandwich on width $W$ by its trace. The exponential factor there is bounded by $\exp(Cp_0/W)$ by (S5). The normalizing trace in $Q_W$ is between one and $W^C$ by (S8), proving (S10).

Fix any desired $B>0$. In a purification of $Q_W$ put a set of sites $X$ on the first side and a disjoint set $Y$ together with the whole purifier on the second. Suppose the graph distance between $X,Y$ is at least $r$, where $C_B\log W\le r\le W$ and $C_B$ is sufficiently large. Put $k=\lceil W/r\rceil$. For the state $\rho$ of the two sides we prove an approximate version of (15),
\[
 \left\|\rho-\sum_l x_l\otimes y_l\right\|_1\le W^{-B},\qquad
 \sum_l \sqrt{\|x_l\|_1\|y_l\|_1}\le\exp(C(k+\log W)).              \tag{S11}
\]
The sets can have arbitrarily many components. The proof will estimate the commutator error in trace norm and choose the frequency filter depending on $k$.

**Commutator estimate.** On the physical ring write $Z=\sum_l a_l\otimes b_l$ for a contraction on $X,Y$. For physical time $t$ with $|t|\le c_0 r$ we have
\[
 \left\|\sum_l[\tau_t(a_l),b_l]\right\|\le C W |t| e^{-c r} .       \tag{S12}
\]
To see this cut all bonds separating the sites of distance $\le \lfloor r/2\rfloor$ from $X$ from the other sites. Both endpoints of a cut bond have distance $\ge r/3$ from $Y$ for large $r$. Write $H_0$ for the cut Hamiltonian, $B_0=H-H_0$ and $V_t=e^{itH}e^{-itH_0}$. Then $\partial_t V_t=i\tau_t(B_0)V_t$.

On the full ring use the projective norm across $Y^c,Y$, the infimum of $\sum_j\|P_j\|\|Q_j\|$ over expansions $\sum_j P_j\otimes Q_j$. This norm is submultiplicative, adjoint invariant and unchanged by multiplication by unitaries of either side. Replace the evolution of each cut bond in $\tau_t(B_0)$ by evolution restricted to radius $\lfloor r/4\rfloor$ about the bond. The new selfadjoint generator acts on $Y^c$. The difference has projective norm at most $C W e^{-c r}$. In detail, telescope successive restrictions over integer radii $j$ from $\lfloor r/4\rfloor$ to the full ring. A difference is supported on at most $2j+4$ sites. Expanding in matrix units on its sites in $Y$ bounds its projective norm by $d^{4j+8}$ times its operator norm, since each matrix coefficient on the other side is a compression between unit columns. The operator norm is at most $C_\mu(1+|t|)e^{-\mu j+C_\mu |t|}$ by Duhamel and (14) with the bond norm included in the velocity. Choose $\mu>4\log d+2$, then $c_0$ sufficiently small. Summation proves the asserted estimate.

Write $V_t^0$ for evolution with the new time-dependent generator. The integral equation in the interaction picture gives
\[
 \|V_t-V_t^0\|_{\rm proj}\le\exp(CW|t|e^{-cr})-1\le C'W|t|e^{-cr}
\]
by increasing $C_B$. Write $a'_l=e^{itH_0}a_l e^{-itH_0}$, supported on $Y^c$. We have $\|\sum_l a'_l b_l\|\le1$ by the cut evolution on the component union containing $X$. For any $U,V$,
\[
 \max\left(\left\|\sum_l U a'_l V b_l\right\|,
           \left\|\sum_l b_l U a'_l V\right\|\right)
 \le \|U\|_{\rm proj}\|V\|_{\rm proj}.
\]
For simple tensors move the $Y^c$ factors past the $b_l$ and the $Y$ factors past the $a'_l$, then sum and take the infimum. With $U=V_t,V=V_t^*$ subtract the corresponding expressions for $V_t^0$, which commute with the second side in the sense that the two orders give identical sums. This proves (S12).

**Filter.** Choose a smooth even probability density $\varphi$ on $[-a,a]$ with $0\le\widehat\varphi(u)\le1$ and $\widehat\varphi(u)\le C e^{-c|u|^{2/3}}$, by convolving a rescaled density from §3.2 with its reflection. Choose $a$ so small that $a W/(\pi k)\le c_0 r$. Form the density of the sum of $k$ independent variables with this law, each divided by $k^2$, and divide that density by its value at zero. The resulting $w_k$ has support $[-a/k,a/k]$, $w_k(0)=1$, $0\le w_k\le1$. Indeed its unnormalized Fourier transform is $\widehat\varphi(u/k^2)^k\ge0$, giving maximal density at zero, at least $k/(2a)$. The function $p_k$ made from $w_k$ as in §3.2 is between zero and one on the whole line since $p_k(u)=\int_u^\infty \widehat w_k(v)\,dv/(2\pi)$. For $u\ge C_0 k^2$,
\[
             p_k(u)\le C\exp(-c k (u/k^2)^{2/3}).
\]
In fact beyond a fixed scaled threshold the $k$-th power of the Fourier transform is bounded by this expression, absorbing the original prefactor inside the power. Integrating the tail with half the exponent retained costs at most a polynomial in $k$, absorbed by further reducing $c$.

Use the purification from C.2 on width $W$ proportional to $\sum_i e^{-p_0D_i} e_i\otimes\bar e_i$. Its normalizing vector norm is at least one. Insert the filter $p_k$ in the two sums there. Explicitly an expectation $\langle e_i,a b_{ij}e_j\rangle$ for $a$ on $X$, $b$ on the second side with purifier matrix element $b_{ij}$, has approximant
\[
 \sum_l\left(
 p_k(u_l-u_i)\langle e_i,a e_l\rangle\langle e_l,b_{ij}e_j\rangle
 +p_k(u_l-u_j)\langle e_i,b_{ij} e_l\rangle\langle e_l,a e_j\rangle
 \right).
\]
As in (16) the error is the integral of a difference of commutators against $w_k(t)/(2\pi i t)$ up to sign, at physical times $\pm Wt/\pi$. On an arbitrary two-side contraction first take its $ij$ purifier entry, still a contraction, and apply (S12). Hence the trace norm error per $i,j$ is at most $C W^2 e^{-c r}$. Summing with the weights costs at most a polynomial in $W$ by (S8), since $p_0$ is even and at least $W$. This proves the first inequality of (S11) with $C_B$ large enough.

For the second, (S9) and the filter tail give
\[
      \sum_l\sqrt{p_k(u_l-u_i)}
      \le W^C \exp(C(k+\sqrt{1+u_i})).
\]
Indeed count $u_l\le 2u_i+C_1 k^2$ directly. For larger $u_l$ the tail in unit energy bins has exponent at most
$C\sqrt{1+u_l}-c k^{-1/3}u_l^{2/3}\le -c'\sqrt{1+u_l}$ by taking $C_1$ large. For $D_i\le D_*$ absorb the $u_i$ term in $C+p_0D_i/4$ by (S7), increasing $A$ as needed. For $D_i>D_*$ bound the sum simply by $d^W$ and take $AD_*/4\ge\log d$. Each matrix-element functional in the approximant has norm at most one. Thus after weighting by $e^{-p_0(D_i+D_j)/2}$ the square-root sum is bounded by $\exp(C(k+\log W))$ times $(\sum_i e^{-p_0 D_i/4})^2$, itself acceptable by (S8) and evenness of $p_0/4$. This proves (S11).


## S.7. Passing to the large ring — proved

Let $J$ be an arc of length at most $W/2$ on the $N$-ring, $N\ge W$. Suppose $X\subset J$ lies at distance at least $r$ from the exterior and $Y\subset J$ is at distance at least $r$ from $X$, with $C_*\log W\le r\le W$ and $C_*$ sufficiently large. We claim
\[
        I_N(X:Y\cup J^c)\le C(W/r+\log W).                       \tag{S13}
\]
The set $Y$ may be empty. Only the distance from $X$ to the second party matters. On width $W$ identify $J$ with the same length arc. The distance to the exterior is still at least $r$, and any path between $X$ and $Y$ leaving $J$ already has length at least $r$.

Write $P,Q$ for the marginals on $J$ of $\omega_N,Q_W$. By (S10),
\[
      \delta_K=\operatorname{Tr}(P-KQ)_+\le W^C/K .
\]
This follows by maximizing $W^{C/2}\sqrt q-Kq$ over $q\ge0$. Choose $K=W^b$ with $b$ a fixed exponent large enough that $3\sqrt{\delta_K}\le W^{-4}$ for large $W$. As in §4.2 the large-ring purification of $P$ is approximated, after forming density matrices, to trace error $3\sqrt{\delta_K}$ by applying a linear filter of operator norm $\le\sqrt K$ to the purifying system of a purification of $Q$. In this application the latter system is the physical exterior of $J$ on the $W$-ring together with the purifier of $Q_W$. The filter acts only on that system and outputs on $J^c$ of the $N$-ring. We may thus apply (S11) with second physical set $Y\cup J^c$ on the $W$-ring before filtering. Take $B>b+5$. Filtering increases its trace error by at most $K$ and its square-root sum by at most $\sqrt K$. After tracing out the other sites we have an approximation to the joint state $P'$ on the desired pair with error $\delta\le C W^{-4}$ and square-root sum $R\le \exp(C(W/r+\log W))$.

We spell out the entropy step because the dimension of the exterior can be arbitrarily large. Taking the Hermitian part of this approximant preserves the error bound. By (21) it is bounded above by $M\sigma_1\otimes\sigma_2$ for density matrices $\sigma_i$ and $M=\max(1,2R^2)$. The proof of (22) applies to this approximation even without positivity, since the approximant enters only through its upper bound after conjugation by contractions and its trace error. Consequently, for $t\ge M$,
\[
        E_t(P',P'_1\otimes P'_2)\le \delta+4(M/t)^{1/4}.
\]
There is also an exact expansion on the first side in at most $d^{2W}$ matrix units with coefficient trace norms at most one. This gives the same bound with $\delta=0$ and $M_0=2d^{4W}$. In (19) use the bound one up to $M$, the first estimate to $\max(M,M_0)$ and the exact estimate thereafter. The second integral in (19) is at most one. Altogether $I(P')\le\log M+C+\delta\log M_0$, proving (S13).

## S.8. Doubling the number of blocks — proved

Take $n$ a power of two, $8n\le N$, and $W=8n$. For $k=1,2,4,\ldots,n$ let $b=n/k$ and let $k a_k$ be the entropy of the union of $k$ blocks of length $b$ starting every $3b$ sites, the first at an arbitrary site. Thus $a_1=S_N(n)$. We prove for $r=b/2\ge C_*\log W$ that
\[
                 a_k\le a_{2k}+C(1+k^{-1}\log W).                \tag{S14}
\]

Arrange an arc $J$ as follows, with $k$ copies of the parenthesized pattern followed by one extra gap.
\[
        (\,G\ X\ G\ D\,)^k\ G .
\]
Each gap has length $r$ and each $X,D$ block length $b$. Write $X,D$ also for the respective unions, $G_{\rm all}$ for all the gaps and $L=J^c$. The length of $J$ is $3n+r\le W/2$. Let $A,B$ be the first and the second gaps in the repeated pattern, respectively, each symbol denoting the union of its $k$ copies. They are translates, and $A\cup B$ has $2k$ blocks of length $r$ at period $3r$. In particular,
\[
 S(A)=S(B),\qquad S(A\cup B)=2k a_{2k},\qquad S(X)=S(D)=k a_k .
\]
Here all entropies are in the $N$-ring ground state. We have
\[
 \begin{split}
 2k(a_k-a_{2k})
  &\le I_N(X:D\cup L)+I_N(D:L)+I_N(A:B).
 \end{split}
\]
In fact the excess of the right side over the left is
$S(L)+S(A)+S(B)-S(G_{\rm all})$, by purity. This is nonnegative by subadditivity and $S(L)=S(J)\ge S_N(r)$ by monotonicity up to half the ring. The final gap and the exterior must be accounted for in this calculation.

The first two informations are bounded by $C(k+\log W)$ by (S13). For the third, the second gaps $B$ are buffered from $J^c$ by at least $r$ and from the first gaps $A$ by at least $r$. Use (S13) with $B$ as first system, then discard the exterior by data processing. This proves (S14). Sum until $b$ is at most $2 C_*\log W$ and use $a_k\le b\log d$ there. The sum of $1/k$ over these dyadic $k$ is at most two. We obtain $S_N(n)\le C\log(1+n)$.

For general $1\le n\le N/16$ round up to the next power of two and use monotonicity. For $N/16<n\le N/2$ apply concavity from $S_N(0)=0$ at $\lfloor N/16\rfloor$, enlarging the constant for bounded rings. This finishes (S1).

**Numerical.** The checks in `tests/fusion.py` include the intertwiners, conjugated signs, quotient metric, two gate unitarities, row reflection, inversion, edge channel, pressure and scalar curvature estimates. The checks in `tests/multiscale.py` include the entropy recursion with its full excess term, the Fourier decay mechanism using a finite convolution, and projective-norm bounds for sums of commutators. For the small-ring entropy checks $n=4$, $N=16,18$ already suffice for $S(L)\ge S_N(r)$ by $|L|\ge r$ and $|J|\ge r$ even though the hypothesis $N\ge8n$ used for (S13) is stronger. Outputs are in `output/fusion.txt` and `output/multiscale.txt`.

**Limit of the result.** The polynomial factor in (S9) may allow many low-lying levels. This argument controls the total entropy, but gives neither their limiting multiplicities nor a matching logarithmic lower bound for the higher-spin antiferromagnets.

