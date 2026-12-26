**Summary — proved.** This supplement verifies the largest-eigenvalue input for the torus argument and gives quantitative error bounds for both the physical ground energies and the row eigenvalues. In the zero-magnetization sector the errors in the $1/N$ coefficients are $O((\log N)^{-3})$. For each fixed nonzero magnetization the leading logarithmic correction is also obtained. These bounds concern spectra. They do not give bounds of the same precision for entropies.

# Sector ground energies and row eigenvalues

We use the notation and the analytic results of Appendix A of [the main notes](NOTES.md), and the coarse pressure bound (C2), which is independent of the present supplement. We give the details to reduce the number of recent external inputs. The basic formulae and the counting argument are due to Pei [P, Proposition 3.1, Lemmas 3.2–3.4, Sections 3.2, 3.4 and Appendix A]. We give a direct verification with the algebraic Bethe ansatz at the start, sharpen the half-line error estimate, and pass from energy to row by a separate convexity argument. The references of the main notes apply throughout.

## E.1. Results — proved

Let $k\in\mathbb Z$ be fixed and let $N$ tend to infinity through even numbers. Write $E_k(N)$ for the least physical energy with $N/2-k$ up spins, and $\lambda_{N,k}$ for the Perron eigenvalue of the row with weights $1,1,2$ in that sector. Set
\[
 e_\infty=\tfrac14-\log2,\qquad v=\pi/2,\qquad
 c_k(N)=\frac{\pi}{6}-\pi k^2+\frac{\pi k^2}{2\log N},\qquad
 b_k(N)=
 \begin{cases}
 (\log N)^{-3}, & k=0,\\
 (\log\log N)(\log N)^{-2}, & k\ne0 .
 \end{cases}
\]
For $f$ of (C2),
\[
 \begin{split}
 N\big(E_k(N)-N e_\infty\big)&=-v c_k(N)+O_k(b_k(N)),\\
 N\big(\log\lambda_{N,k}-N f\big)&= c_k(N)+O_k(b_k(N)).
 \end{split}                                                        \tag{E1}
\]
An arrow flip exchanges $k,-k$, so take $k\ge0$. Put $n=N/2-k\ge1$ for sufficiently large $N$. In this supplement $n$ counts particles.

## E.2. Starting the eigenvalue continuation — proved

We derive the functional equation used in [P, Appendix A]. Compare also H. Duminil-Copin, K. K. Kozlowski, D. Krachun, I. Manolescu and T. Tikhonovskaia, [On the six-vertex model's free energy](https://arxiv.org/pdf/2012.11675v2), Comm. Math. Phys. **395** (2022), (2), (10)–(14) and Appendix A.1. Below we verify the needed eigenvector at a regular starting parameter, so no assertion about arbitrary solutions of the Bethe equations or their completeness is needed.

For $0<\zeta\le\pi/2$ let $R(w)$ be the local matrix of Section 2.1 with
\[
 a(w)=\sin(\zeta-w),\qquad b(w)=\sin w,\qquad c=\sin\zeta .
\]
Write
$M(w)=R_1(w)\cdots R_N(w)=\left(\begin{smallmatrix}A(w)&B(w)\\ C(w)&D(w)\end{smallmatrix}\right)$
in the auxiliary indices $0,1$, with input from the right. Write $F(z)=a(z)/b(z)$, $J(z)=c/b(z)$ in this paragraph. The local identity
\[
 R_{12}(w-t)R_{13}(w)R_{23}(t)=R_{23}(t)R_{13}(w)R_{12}(w-t)
\]
follows by multiplying on the spaces with one bit set and two bits set, which are related by bit flip. On the former space in order $100,010,001$ the three matrices on the left have the blocks $\left(\begin{smallmatrix}b&c\\c&b\end{smallmatrix}\right)$ on coordinates $(1,2),(1,3),(2,3)$ respectively and the remaining entry $a$. The product is symmetric by the sine addition formulas. On the other two one-dimensional sectors the claim is scalar. Multiplying over sites gives the relation with $M_1(w),M_2(t)$ in the last two places. In particular the transfer matrices commute, and
\[
 \begin{split}
 B(w)B(t)&=B(t)B(w),\\
 A(w)B(t)&=F(t-w)B(t)A(w)-J(t-w)B(w)A(t),\\
 D(w)B(t)&=F(w-t)B(t)D(w)-J(w-t)B(w)D(t).
 \end{split}                                                       \tag{E2}
\]
For instance the $00,01$ entry gives
$a(w-t)A(w)B(t)=b(w-t)B(t)A(w)+cA(t)B(w)$.
Eliminate the last product using the same equation with $w,t$ interchanged and $a(z)a(-z)=c^2-b(z)^2$. The $10,11$ entry gives the last identity directly. All identities with denominators can be used at regular parameters first.

Set
\[
 p_\zeta(u)=2\arctan(\tanh(\zeta u)\cot(\zeta/2)),\qquad
 d_\zeta(u)=2\arctan(\tanh(\zeta u)\cot\zeta).
\]
Use the equations
\[
 Np_\zeta(u_i)-\sum_{j=1}^n d_\zeta(u_i-u_j)=2\pi I_i,\qquad
 I_i=i-(n+1)/2.                                                    \tag{E3}
\]
At $\zeta=\pi/2$ these have a unique increasing finite real list, since $d_\zeta=0$ and $|2\pi I_i/N|<\pi/2$. The Jacobian in the $u_i$ is positive diagonal. The implicit function theorem gives an analytic ordered real list for $\zeta$ near $\pi/2$, symmetric under negation by local uniqueness. Write $t_j=\zeta/2-i\zeta u_j$ where $i$ in front of $\zeta$ denotes the imaginary unit. From (E3),
\[
 a(t_j)^N\prod_{l\ne j}F(t_l-t_j)
       =b(t_j)^N\prod_{l\ne j}F(t_j-t_l).
\]
Indeed $a(t_j)/b(t_j)=e^{i p_\zeta(u_j)}$ and
$F(t_j-t_l)/F(t_l-t_j)=-e^{i d_\zeta(u_j-u_l)}$.

On the all-zero vector the eigenvalues of $A(w),D(w)$ are $a(w)^N,b(w)^N$. Therefore
$\psi=\prod_j B(t_j)|0\cdots0\rangle$
satisfies the transfer eigenvector equation for $A(w)+D(w)$ with eigenvalue
\[
 a(w)^N\prod_j F(t_j-w)+b(w)^N\prod_j F(w-t_j).                   \tag{E4}
\]
To see the cancellation explicitly, commute $A(w)$ through the product by (E2). The coefficient of the term with $A(w)$ still present at the right is $\prod_j F(t_j-w)$. The coefficient ending with $A(t_j)$ and containing $B(w)$ in place of $B(t_j)$ is
$-J(t_j-w)\prod_{l\ne j} F(t_l-t_j)$. For the induction, when a last factor $B(t)$ is appended all old coefficients get the no-exchange factor appropriate to their rightmost $A$. The coefficient at the new $A(t)$ is the sum over previous rightmost arguments $z=w,t_1,\dots,t_{n-1}$ of the corresponding coefficient times $-J(t-z)$. It equals $-J(t-w)\prod_{l<n}F(t_l-t)$ by partial fractions in $t$. Indeed both sides have the same residues at $w$ and the $t_l$, since $F(z)$ and $J(z)$ have residue $c$ at zero and $J$ is odd. The difference is entire, antiperiodic with step $\pi$, and tends to zero as $|\Im t|\to\infty$. This proves the induction. For $D$ simply negate all the arguments in (E2). The terms with a replacement cancel on the all-zero vector by the preceding Bethe equations.

**Nonvanishing and the leading eigenvalue.** At $\zeta=\pi/2$ identify bit strings with ordered exterior basis vectors, using a set bit for an occupied coordinate. As a map from input order (site, auxiliary) to output order (auxiliary, site), the local matrix is $a(w)$ times the exterior powers of
\[
 a(w)^{-1}\begin{pmatrix}1&b(w)\\b(w)&1\end{pmatrix}.
\]
The determinant is one. Successively moving the auxiliary from right to left thus uses ordinary multiplication of one-particle maps, since all intermediate coordinate orders agree. For $r=b(w)/a(w)$ set $d(r)_j=r^{N-j}$ and let $S$ be the left shift with zero appended at the end. The site-to-site block of the resulting one-particle map is
\[
 C_r=r1+(1+r^2)\sum_{l=1}^{N-1}r^{l-1}S^l,
\]
and the column from the auxiliary input to the sites is $a(w)^{-1}d(r)$. These follow by following the coefficient passed along the auxiliary wire. Thus $B(w)$ takes the exterior power of $C_r$ on the site inputs and appends $a(w)^{-1}d(r)$ at the right in the wedge, with overall scalar $a(w)^N$. For $p\ne r$,
\[
 C_r d(p)=\frac{1+pr}{p-r}d(p)-\frac{1+r^2}{p-r}d(r).
\]
The $r_j=b(t_j)/a(t_j)=e^{-2\pi i I_j/N}$ are distinct and lie in the open right semicircle, so $1+r_jr_l\ne0$. Consequently $\psi$ is a nonzero multiple of the exterior product of all $d(r_j)$. Its coefficients for $1\le y_1<\cdots<y_n\le N$ are proportional by a common nonzero factor to
\[
 \det(e^{2\pi i I_l y_j/N})_{j,l}
     = \prod_{j<l} 2i\sin(\pi(y_l-y_j)/N).
\]
This is the Vandermonde identity after extracting the row factors. All entries have a common phase. After rotation by that phase, their real parts stay strictly positive for $\zeta$ sufficiently close to $\pi/2$ at fixed $N$. For $w=\zeta(1-x)/2$ with $|x|<1$ the transfer in the sector is primitive by adjacent exchanges and positive diagonal. Its positive left Perron vector has nonzero pairing with $\psi$. Thus (E4) is the Perron eigenvalue there, wherever the displayed expression has no pole.

## E.3. Continuation and rational roots — proved

We give the continuation argument of [P, Lemmas A.1, A.2 and 3.2] to make explicit why only a neighbourhood of the free point was needed. Use $w=\zeta(1-x)/2$, dividing the local weights by $\sin(\zeta/2)$. They are now
\[
 a_\zeta(x)=\sin((1+x)\zeta/2)/\sin(\zeta/2),\quad
 b_\zeta(x)=a_\zeta(-x),\quad c_\zeta=2\cos(\zeta/2).
\]
For $|x|<1$ the Perron eigenvalue $\Lambda_\zeta(x)$ is real analytic in $x,\zeta$ by simplicity in the sector. Multiplying (E4) by $Q(x)=\prod_j\sin(\zeta(x/2-i u_j))$ gives
\[
 \Lambda_\zeta(x) Q(x)=(-1)^n
        \big(a_\zeta(x)^N Q(x-2)+b_\zeta(x)^N Q(x+2)\big).           \tag{E5}
\]
This identity holds including the possible zero at $x=0$, for all $\zeta$ sufficiently close to $\pi/2$.

Consider (E5) as a linear system indexed by real $x\in(-1,1)$ for the $n+1$ coefficients of $Q$ in the basis $e^{i\zeta(j-n/2)x}$, $0\le j\le n$. All maximal determinants vanish identically by continuation in $\zeta$. For irrational $\zeta/\pi$ the nullity is one. Indeed for two solutions put $W(x)=Q_1(x)Q_2(x+2)-Q_2(x)Q_1(x+2)$. Eliminating $\Lambda_\zeta$ gives $b_\zeta(x)^N W(x)=a_\zeta(x)^N W(x-2)$, valid by analyticity for all complex $x$. At $-1$ this gives a zero of order at least $N$. The two extreme frequencies cancel, so $e^{i\zeta(n-1)x}W(x)$ is a polynomial in $e^{i\zeta x}$ of degree at most $2n-2<N$. Hence $W=0$, and the ratio of two nonzero solutions has periods $2,2\pi/\zeta$, forcing constancy. Choose $n$ independent rows at one irrational value. Their signed maximal minors define an analytic vector of solutions, nonzero except for isolated parameter values. At a zero divide out the least common vanishing order. This gives a line of solutions with local analytic nonzero representatives, agreeing with the line of the displayed product $Q$ near $\pi/2$ by irrational values and continuity.

Follow the ordered symmetric real solutions of (E3) with $Q$ in this line downwards in $\zeta$. They cannot stop at a positive $\zeta_*$. In fact the derivatives of $p_\zeta,d_\zeta$ are bounded uniformly even as $\zeta\downarrow0$, using $\zeta\cot(\zeta/2)\le2$ and $\zeta\cot\zeta\le1$. Thus consecutive roots at fixed $N$ stay a positive distance apart by (E3). Along any sequence with extended-real limits, suppose that $h\ge1$ largest roots escape to $+\infty$. Summing their equations cancels all internal pairs. For an argument tending to $+\infty$ the two phases tend to $\pi-\zeta_*,\pi-2\zeta_*$, also when $\zeta_*=0$ since $\tanh(\zeta u)/\zeta\to\infty$ in that case. We obtain
\[
 N(\pi-\zeta_*)-(n-h)(\pi-2\zeta_*)=\pi(n-h).
\]
This requires $N=2(n-h)$, impossible. By symmetry all limits are finite. At positive $\zeta_*$ the line of solutions determines the roots uniquely as the imaginary zeros of the product, at $2i u_j$. They are simple. Hence the limits do not depend on the sequence. They continue analytically on both sides by the simple-zero implicit function theorem. The imaginary-axis constraint, symmetry and (E3) persist by real analyticity. To see that the continued product stays in the line, multiply by the lowest-frequency inverse to get a polynomial of degree at most $n$ with these $n$ distinct roots in $e^{i\zeta x}$. This proves the continuation.

At $\zeta=0$ take any of the finite limiting ordered lists just obtained. Write
\[
 p(x)=2\arctan(2x),\quad d(x)=2\arctan x,\qquad
 F(x)=\frac1{2\pi}\left(Np(x)-\sum_j d(x-u_j)\right).
\]
Thus $F(u_j)=I_j$, and the list is symmetric. The rational row is $2^N T_N((1-x)/2)$. Multiply (E5) by $(2/\zeta)^n$ to obtain its eigenvalue equation with $Q(x)$ replaced by $q(x)=\prod_j(x-2i u_j)$ and weights $1+x,1-x,2$. Here the sector Perron eigenvalue $\Lambda(x)$ is polynomial in $x$, since commutation from Appendix A gives the same positive eigenvector as at $x=0$. The identity continues through $x=1$.

That positive eigenvector minimizes $G H_N G^{-1}$ in the sector. Indeed it is an eigenvector by (A4), and a large constant minus this Hamiltonian has nonnegative entries and is irreducible in the sector. The row at $x=1$ acts on it by $2^N$, since the translation eigenvalue of the positive vector is one. By (A4), logarithmic differentiation at $x=1$ gives
\[
 E_k(N)+N/4=\frac{\Lambda'(1)}{\Lambda(1)}
     =\frac N2+\frac{q'(-1)}{q(-1)}-\frac{q'(1)}{q(1)}.
\]
In particular
\[
 E_k(N)=\frac N4-\sum_{j=1}^n\frac{2}{1+4u_j^2}.                    \tag{E6}
\]
We use just this formula and the counting equations.

## E.4. The counting error — proved

Put $C_a(x)=a/(\pi(a^2+x^2))$,
\[
 s=C_{1/2},\quad K=C_1,\quad
 \rho(x)=\frac1{2\cosh(\pi x)},\quad P(x)=\int_0^x\rho,\quad R=C_{1/2}*\rho .
\]
Here $F$ and $R$ have the counting-function and convolution meanings, respectively. With transform $\int e^{itx}f(x)\,dx$, the transforms of $C_a,\rho$ are $e^{-a|t|},1/(2\cosh(t/2))$. These follow by closing a semicircle for the first and shifting the integration path by $i$ for the second, using the pole at $i/2$. Consequently
\[
 (\delta_0+K)*\rho=s,\qquad (\delta_0+K)*R=K,\qquad
 \int R=1/2 .
\]
The kernel $R$ is positive, smooth and even, with
\[
 |R^{(j)}(x)|\le C_j(1+|x|)^{-2-j},\qquad
 R(x)=\frac1{4\pi x^2}+O(|x|^{-4})\quad (|x|\to\infty).           \tag{E7}
\]
For these bounds split the convolution at $|y|=|x|/2$ with $\rho(y)$, and use its exponential tails and evenness.

Let $\mu=\sum_j\delta_{u_j}$, $B(x)=\#\{j:u_j<x\}-n/2$, $e=F-B$. Then $e$ is bounded for each $N$, odd almost everywhere, has left and right limits $1/2,-1/2$ at every root, and tends to $k$ at $+\infty$. Substituting $\mu=F' dx-e'$ into $F'=Ns-K*\mu$ and inverting by $\delta_0-R$ yields
\[
 F=N P+R*e,\qquad \mu=N\rho\,dx-e'+(R'*e)\,dx .                   \tag{E8}
\]
The integration constant vanishes by oddness.

First $\|e\|_\infty\le C_k$ uniformly in $N$. We recall the argument of [P, Lemma 3.3]. If $M=\|e\|_\infty>\max(k,1/2)$, a positive maximum occurs in a gap between roots, allowing unbounded gaps. Let $x$ realize it and $x_+$ be the right endpoint. The increase of $P$ and $2\|R\|_1=1$ imply $e(y)\ge0$ for $x<y<x_+$. For $x_+=\infty$, the decrease to $k$ is at most $M/2-k/2$ by (E8), impossible. Otherwise,
\[
 M-1/2\le (R*e)(x)-(R*e)(x_+).
\]
If $x_+-x\ge1$, the right side is at most $M(1-\int_0^1 R)$ by nonnegativity of $e$ on the last unit interval. If $x_+-x<1$, the translates of $R$ overlap on $[x,x+1]$ by at least $\min_{[-1,1]}R>0$, so their $L^1$ distance is at most $1-2\min_{[-1,1]}R$. This proves the uniform bound. In particular $F^{(j)}=N P^{(j)}+O_{j,k}(1)$ for every $j\ge0$ and $B=NP+O_k(1)$.

Write $\delta=1$ for odd $n$, zero otherwise. Put $L=(\log N)/\pi-C_0$ for a sufficiently large constant $C_0$ depending only on $k$. On $[-L-1,L+1]$, $F'\ge N\rho/2$, and every unit interval in this range contains a root, by the bounds just obtained and a sufficiently large $C_0$. Between the roots on $[-L,L]$,
\[
 e(x)=S_\delta(F(x)),\qquad
 S_0(u)=u-\lfloor u+1/2\rfloor,\qquad S_1(u)=u-\lfloor u\rfloor-1/2 .
\]
Their mean-zero periodic primitives $J_\delta$ are continuous and $J_\delta(0)=-1/24+\delta/8$ by integration. Thus
\[
 \left|\int_0^x e(y)\,dy\right|\le C/(N\rho(x))\le C' e^{-\pi(L-x)}
 \qquad(0\le x\le L).                                              \tag{E9}
\]
Indeed integrate $(J_\delta(F))'/F'$ by parts and use $|F''|\le C N\rho$ there.

For any fixed $b$ on $[0,\infty)$ with $|b|+|b'|+|b''|\le C\rho^3$,
\[
 \int_0^\infty eb=-\frac{J_\delta(0)b(0)}{F'(0)}+O_k(N^{-2}).       \tag{E10}
\]
The tail from $L$ is $O_k(N^{-3})$. On $[0,L]$, integrate by parts as before with $b/F'$ and then use a bounded periodic primitive of $J_\delta$ to integrate by parts again. The function $b/F'$ and its first two derivatives are $O(\rho^2/N)$ since $F'',F'''=O_k(N\rho)$, and $(b/F')'/F'$ and its derivative are $O(\rho/N^2)$. These estimates give (E10) including the boundary terms.

## E.5. Logarithmic corrections from the two ends — proved

The half-line identity of [P, Lemma 3.4] before discarding the cross term reads
\[
 N\int_0^\infty e\rho
      =\frac{k^2}{4}-\frac{\delta}{8}-\mathcal J_N,\qquad
 \mathcal J_N=-\int_0^\infty\!\int_0^\infty
                      e(x)R'(x+y)e(y)\,dx\,dy .                       \tag{E11}
\]
Indeed $e^2/2$ is continuous across the roots when defined by its limits. Its derivative is $eF'$ off the roots. Thus $\int_0^\infty eF'=k^2/2-\delta/8$. Substitute (E8) and first integrate the outer variable of $e(R'*e)$ up to $A$. The integral over $0<x,y<A$ vanishes by antisymmetry. The part with $y>A$ tends, as $A\to\infty$ at fixed $N$, to
$-k^2\int_0^\infty r R'(r)\,dr=k^2/4$,
by putting $x=A-u$, $y=A+w$ and using (E7). The negative-$y$ contribution is $\mathcal J_N$ by oddness and absolute convergence on that quadrant. This proves (E11).

We need the following refinement,
\[
 \mathcal J_N=\frac{k^2}{8\log N}+O_k(b_k(N)).                     \tag{E12}
\]
Here are the tail bounds in detail. All roots satisfy $|u_j|\le L+C_1$ for some $C_1$ independent of $N$. In fact
\[
 e(x)\ge k/2-N(1/4-P(x))+(R*e)(x)                                 \tag{E13}
\]
by $B(x)\le n/2$. Take the liminf over $x-L\to+\infty$, uniformly in large $N$. If it is $d_*$ then $d_*\ge k/2+d_*/2$. To justify this, the middle term is $O(e^{-\pi(x-L)})$, and in the convolution one can first restrict to bounded offsets and then use $\|e\|_\infty\le C_k$ on the remaining tail. Equivalently take the limit of the infima over $N\ge N_0,\ x\ge L+C$ as $C\to\infty$. Thus $d_*\ge k$, whereas immediately to the right of a root $e$ tends to $-1/2$. This proves the bound on the roots.

For $k=0$,
\[
                 \int_L^\infty |e(x)|\,dx\le C .                  \tag{E14}
\]
For $x>L+C_1$, (E13) is an equality. The part of $R*e$ from $[-L,L]$ is $O((1+x-L)^{-2})$ by integrating by parts using (E9), its reflected version and (E7). The integral of the primitive in (E9) on that interval is bounded in absolute value even with absolute values inside. Reflect at zero and absorb the bounded transition intervals of length $C_1$. On $D=\{|x|\ge L\}$ we obtain
\[
 |e(x)|\le C(1+|x|-L)^{-2}+\int_D R(x-y)|e(y)|\,dy.
\]
The integral operator has norm at most $1/2$ in both $L^\infty$ and $L^1$. Iterate on the bounded function, letting the remainder go to zero in sup norm. The resulting majorant has bounded $L^1$ norm by the geometric series, as asserted.

For fixed $k>0$ we use
\[
 |e(x)-k|\le C_k(1+x-L)^{-1},\qquad x\ge L.                      \tag{E15}
\]
Subtract $k=k/2+R*k$ in the equality in (E13) for $x>L+C_1$. The contribution from $y<L$ is $O_k((1+x-L)^{-1})$ by (E7), and again the bounded transition interval can be included. Iterate on $[L,\infty)$ with the same contraction. To bound term $j$ use $2R$ as a probability density for $j$ independent displacements, discarding the paths leaving the half-line. If the total displacement is at most $(x-L)/2$ in absolute value, the final majorizing function is bounded by $2C_k/(1+x-L)$. Otherwise some displacement exceeds $(x-L)/(2j)$ in absolute value. For $j\ge1$ the probability is at most $C j^2/(1+x-L)$ by (E7) and a union bound. Summing with the factors $2^{-j}$ gives (E15).

Now integrate (E11) by parts on each coordinate that falls in $[0,L]$. For clarity the integration in such a coordinate, with the other variable $y\ge0$ fixed, is bounded in absolute value by $C(1+L+y)^{-3}$ and its derivative in $y$ by $C(1+L+y)^{-4}$. This follows from (E7),(E9), splitting the integral of the primitive times the derivative at $L/2$. The factor from $[0,L/2]$ is exponentially small in $L$, with decay in $y$ of the indicated order. Thus the integral with both coordinates there is $O(L^{-3})$ by a second integration by parts. When just one coordinate is there, the bound is $O(L^{-3})$ for $k=0$ by (E14), and $O_k(L^{-2})$ otherwise by boundedness of $e$.

On $[L,\infty)^2$ the integral is $O(L^{-3})$ for $k=0$ by (E14) and (E7). For $k>0$ replace both copies of $e$ by $k$. The change is bounded by
\[
 C_k\int_0^\infty\frac{dx}{(1+x)(1+2L+x)^2}
       =O_k((\log L)L^{-2})
\]
by (E15). The resulting term is
$k^2\int_{2L}^\infty R(z)\,dz=k^2/(8\pi L)+O_k(L^{-3})$.
This proves (E12).

Finally (E6) and (E8) give
\[
 E_k(N)=N/4-\pi N\int_\mathbb R s\rho-2\pi\int_0^\infty e\rho'.
\]
Here $s-R*s=\rho$, by the transform above. Also $\pi\int s\rho=\int_0^\infty dt/(1+e^t)=\log2$. On the half-line,
$\rho'=-\pi\rho+b$ with $b(x)=\pi\rho(x)(1-\tanh\pi x)$ satisfying (E10) and $b(0)=\pi/2$. Since $F'(0)=N/2+O(1)$, (E10),(E11) give
\[
 N(E_k(N)-N e_\infty)=
 2\pi^2\left(\frac{k^2}4-\frac{\delta}8-\mathcal J_N+J_\delta(0)\right)
       +O_k(N^{-1}).
\]
The two parity terms cancel. Applying (E12) proves the energy part of (E1).

## E.6. Transferring a finite-size correction through the strip — proved

For this part we give an alternative to evaluating the logarithmic singularity of the transfer eigenvalue at the central spectral parameter. The key property is convexity with respect to the width throughout the complex strip.

Use the untwisted notation of Appendix A, writing $\Lambda_{0,N}(u)$ for the Perron branch on width $N$ with local weights $1-u,u,1$. Set $l_N(u)=\log|\Lambda_{0,N}(u)|$. For each $0<\Re u<1$,
\[
 l_N(u)+l_{5N}(u)-2l_{3N}(u)\ge0.                                  \tag{E16}
\]
In fact the same inequality holds for any three equally spaced even widths. Let $v'=1-\bar u$. Contracting the torus first along columns gives for integers $p\ge1$
\[
 \operatorname{Tr}\big(T_N(u)T_N(v')\big)^p
       =\operatorname{Tr} V^N,\qquad
 V=\operatorname{Tr}_a L_{1a}(u)L_{2a}(v')\cdots
                        L_{2p-1,a}(u)L_{2p,a}(v').
\]
The trace at $a$ is over the vertical bit, with the other indices the $2p$ horizontal bits. Indeed expanding the product of row traces gives this order at each site. Taking the adjoint, then transposing on $a$ inside the trace, reverses the order twice, and crossing as in Appendix A gives $V^*$ with the two parameters swapped everywhere. By (A1),
\[
 V^*=J V J^{-1},\qquad J=\check R(u-v')^{\otimes p}>0.
\]
In particular $J^{1/2}VJ^{-1/2}$ is selfadjoint. Cauchy–Schwarz over its real eigenvalues gives the log convexity of $\operatorname{Tr} V^N$ on even widths. Divide the logarithm by $2p$ and let $p\to\infty$ to get (E16), using (A2).

Consider the harmonic function
\[
 H_N(u)=N(l_N(u)+l_{5N}(u)-2l_{3N}(u)).
\]
It is nonnegative in the strip by (E16), symmetric about $\Re u=1/2$ and harmonic across the vertical boundaries locally by (A2). We will also consider $H_N(u)=g_N(u)$ for an individual level as in Section 2.1 with $D\le C_*/N$ for any fixed $C_*$. For both choices we show
\[
 |\partial_x H_N(0)-\pi H_N(1/2)|
 \ \le\ C\frac{(\log N)^2}{N^2}H_N(1/2)+O(N^{-10}) .              \tag{E17}
\]
Take a sufficiently large fixed constant $A$ and height
$Y=\pi^{-1}\log(N/(A\log N))$. We work at sufficiently large $N$. For $|\Re z|\le1/4$, $|\Im z|\le Y+1$,
\[
 |\tan(\pi z/2)|^2=\frac{\cosh(\pi\Im z)-\cos(\pi\Re z)}
                         {\cosh(\pi\Im z)+\cos(\pi\Re z)}
       \le1-c e^{-\pi Y}.
\]
By (3) the logarithms extend harmonically to this rectangle and
\[
 H_N(z)+H_N(-\bar z)=O(N^{-12}).
\]
For the convexity combination the terms $N\log|1-z^2|$ in the single-width inversion formula cancel by linearity in the width. The coefficient $A$ can absorb the additional multiplier $N$. The reflected estimate at the other side follows by symmetry. In particular the boundary values on the two vertical sides for $|\Im z|\le Y$ are $O(N^{-12})$. In the case of $g_N$, harmonicity also holds in the middle half of the rectangle between the sides. Indeed $1-|\phi(z)|\ge c e^{-\pi Y}$ there, for $\phi$ of Section 2.2. A zero of $r_N(z)$ there would force $e^{-D}\le|\phi(z)|$ by the two-point Schwarz lemma, which is impossible for large $N$.

On $[0,1]\times[-Y,Y]$ form the harmonic function $H_N^0$ with the same data on the two horizontal edges and zero on the two vertical ones, ignoring the four corners. Its difference from $H_N$ is bounded by $C N^{-12}$ by the maximum principle. For instance the bounded solution with these edge data is obtained by the sine series on each horizontal edge, or by a limit with the data continuously cut off at the corners. The corner points do not affect comparison for bounded harmonic functions, by adding arbitrarily small positive multiples of the logarithmic barriers at the corners. At the origin the derivative difference is $O(N^{-12})$ as well. Indeed $H_N^0$ has an odd harmonic extension across this side, and on a fixed disc the corresponding odd part of $H_N$ differs from $H_N$ by $O(N^{-12})$ by the inversion estimate. Use the interior derivative bound for the difference.

Let $a_m^\pm=2\int_0^1 H_N(x\pm iY)\sin(m\pi x)\,dx$. Then $a_m^\pm=0$ for even $m$ by symmetry, and $|a_m^\pm|\le m a_1^\pm$ by nonnegativity and the elementary multiple-angle bound. Separation of variables gives
\[
 H_N^0(x)=\sum_{m\ge1}\frac{a_m^++a_m^-}{2\cosh(m\pi Y)}\sin(m\pi x)
                    \qquad (0\le x\le1,\ \Im x=0).
\]
The terms with $m\ge3$ in value and first derivative together are bounded by $C e^{-2\pi Y}$ times the first coefficient, including when it is zero. The first coefficient is therefore at most twice $H_N^0(1/2)$ for large $N$. The ratio for the first sine is exactly $\pi$ between derivative at zero and value at the center. This proves (E17).

Take first the convexity combination for $H_N$. By (A4),
$\partial_x l_N(0)=-2(E_0(N)+N/4)$. Also $l_N(1/2)=\log\lambda_N-N\log2$. From (C2), $H_N(1/2)=O(1)$. Consequently the energy result of E.5 and $2v=\pi$ imply, with $a_N=N(\log\lambda_N-Nf)-\pi/6$,
\[
              a_N+\tfrac15 a_{5N}-\tfrac23 a_{3N}
                           =O((\log N)^{-3}).
\]
Take the supremum of $|a_m|$ over even $m\ge N$, finite by (C2). It is bounded by $1/5+2/3<1$ times itself plus $O((\log N)^{-3})$. This proves the row part of (E1) at zero magnetization.

For fixed $k>0$ apply (7) to the common sector Perron vector of E.3. Since its physical energy difference is $O_k(1/N)$ we have $D=O_k(1/N)$. With $H_N=g_N$, (E17) and (2) now give
\[
 N\log(\lambda_N/\lambda_{N,k})
       =N(E_k(N)-E_0(N))/v+O_k((\log N)^2/N^2).
\]
This proves the remaining case of (E1). The same argument with (E17) gives the displayed precision in (8) for any bounded window of $ND$.

## E.7. Checks and limitation

**Numerical.** The scripts `tests/bethe.py` and `tests/convex.py` check (E2), (E4), the wedge construction at the starting point, the rational roots, the energy and row comparisons with direct matrices, the scaling of the cross term in (E11), the column relation, log convexity, and the sine-series argument. Outputs are in `output/bethe.txt` and `output/convex.txt`. In the first test the Bethe vectors are rescaled at each step by ordinary positive scalars, since the product of unnormalized row weights can be very small.

**Proved scope.** The error estimates hold for each fixed integer $k$. They include neither a uniform statement over the whole Bethe spectrum nor a completeness assumption. Section 2 of the main notes uses a positive heat trace to handle completeness.
