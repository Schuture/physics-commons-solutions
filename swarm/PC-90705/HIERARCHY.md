**Summary — proved.** For the spin-$s$ antiferromagnetic chains of Appendix S I calculate the coefficient of the finite-size ground energy, including its first inverse-logarithmic correction. In particular I obtain a curvature lower bound with a leading factor $s/(s+1)$ for the entropy on the ring. It is sharp at the scale of the *minimum* in the spin-$1/2$ model by Appendix G. This calculation alone does not give the leading entropy for $s>1/2$.

# Appendix T. Auxiliary spins and the first logarithmic correction to the energy

## T.1. Result and comparisons — proved

Use the Hamiltonian, normalization and notation of [FUSION.md](FUSION.md), with $s=m/2$, $m\ge1$ fixed, $N$ even. In particular $e_N$ is the energy **per site**, and $l_N$ is the log modulus of the dominant row eigenvalue after removing its bulk part. Set
\[
 c_m=\frac{3m}{m+2},\qquad
 B_m(N)=\frac{\pi}{6}\left(c_m+\frac{3m^2}{8\log^3 N}\right).
\]
I obtain
\[
 N l_N(1/2)=B_m(N)+o(\log^{-3}N),\qquad
 \frac{N^2}{\pi}(e_\infty-e_N)=B_m(N)+o(\log^{-3}N).              \tag{T1}
\]
Thus by (S1), uniformly in $1\le n<N$,
\[
 N^2(2S_N(n)-S_N(n-1)-S_N(n+1))
 \ge \pi^2\left(\frac{m}{m+2}+\frac{m^2}{8\log^3 N}
                    +o(\log^{-3}N)\right).                      \tag{T2}
\]
For $m=1$ the bond here is twice the bond in the question minus $1/2$. Thus (T1) refines the vacuum case of (E1). It is independent of the Bethe calculation there. The ground energy and curvature in this appendix do not require the entropy result of §§1–10.

**Context.** The coefficient in (T1) agrees with the field-theoretic calculation of C. Itoi, [Three loop renormalization group for a marginally perturbed SU(2) WZW model](https://arxiv.org/pdf/cond-mat/9804075), (35)–(37), with level $m$ and velocity $\pi$ in the present units. For the fusion relations and dilogarithm calculation compare J. Suzuki, [Spinons in Magnetic Chains of Arbitrary Spins at Finite Temperatures](https://arxiv.org/pdf/cond-mat/9807076v2), (15),(18),(37)–(41), and A. N. Kirillov, [Dilogarithm Identities](https://arxiv.org/pdf/hep-th/9408113v2), Theorem 2, (1.28) at $j=0,n=2,r=m$. These are comparisons. We prove the functional and integral equations for our finite ground state, including the nonvanishing required to pass to logarithms. We also give the dilogarithm proof and estimate the interaction of the two ends of the finite-size profile directly.

## T.2. Unequal spins — proved

Write $V_r$ for spin $r/2$, and for a pair $V_r,V_m$ set
\[
 a=|r-m|/2,\quad b=(r+m)/2,\quad I_r=\{a+1,\ldots,b\},\quad
 \Phi_r(z)=\prod_{j\in I_r}(j^2-z^2).
\]
We use unnormalized polynomials in this appendix. The vertex $R^{rm}(z)$ acts on total spin $l=a,a+1,\ldots,b$ by
\[
 (-1)^{b-l}\prod_{a<j\le l}(j-z)\prod_{l<j\le b}(j+z),
 \qquad j\in I_r.                                                \tag{T3}
\]
Here $R^{mm}$ is $m!$ times the vertex of S.2 and $R^{0m}=1$. Each spin occurs once by weight counting. Denote by $T_r(z)$ the trace of the product of these vertices over the width $N$, using auxiliary $V_r$.

All the rows commute. In fact (T3) intertwines
$L_1(t-x_1)L_2(t-x_2)$ with the reverse product at $z=x_1-x_2$, using the Pauli $L$ from S.2 on the corresponding spins. The diagonal spin blocks commute with the scalar $R^{rm}$ there, since the only change under reversal is the sign of $[X,\mathbf S_1]$, which is zero on those blocks. Off-diagonal blocks join adjacent spins. From input $l-1$ to output $l$, the coefficient of $\mathbf S_1$ is $z+l$ before reversal, $z-l$ after, agreeing with the ratio of (T3) on $l$ and $l-1$. The reverse direction is identical with $l$ replaced in these coefficients by $-l$. This proves the intertwining. The uniqueness argument of S.2 for a triple with distinct generic shifts uses only that each local spin generates its matrix algebra. Thus Yang–Baxter holds for all the mixed vertices, giving row commutation. The same partial transpose argument shows that (S2) holds for crossing with sign $(-1)^{\min(r,m)}$, by the degree and the scalar leading term. The two extremal eigenvalues again have disjoint roots. Also $R^{rm}(z)R^{rm}(-z)=\Phi_r(z)1$.

Every row has the same ground vector $\Omega$ as an eigenvector by commutation and simplicity. Write $\Lambda_r$ for that branch. We have
\[
     \|T_r(z)\|=|\Lambda_r(z)|>0\qquad(0\le\Re z\le1).             \tag{T4}
\]
Indeed $T_r(z)^*=T_r(1-\bar z)$, and in the matrix coordinates of S.3 the product with the adjoint again preserves the positive matrix cone. In (A3) the square root now uses the positive definite $\check R^{rr}(z-(1-\bar z))$, with the auxiliary spin in both slots. The full rank positive matrix of $\Omega$ was proved for the physical ring in S.3 and is unchanged. Pairing with a positive top eigenmatrix proves the norm identity. For nonvanishing the partial trace map of S.3 intertwines conjugation on $\operatorname{End}(V_m)$ with conjugation on $\operatorname{End}(V_r)$. It is nonzero on at least one common spin component, where the intertwining space is one dimensional. There it takes Hermitians to a fixed nonzero scalar times Hermitians. Indeed the transform $F\mapsto(B\mapsto F(B^*)^*)$ is an antilinear involution on the intertwining line, which has a nonzero fixed vector. The even trace test of S.3 therefore works in these dimensions too.

Put $a_r(t)=\sum_{j\in I_r}e^{-jt}$ and define the bulk function $f_r$ by the formula of S.4 with $a_r$ in place of $a$, multiplied by $\prod_{j\in I_r}j$. Set
\[
 h_r^N(y)=\log\frac{|\Lambda_r(iy)|^2}{\Phi_r(iy)^N},
 \qquad s_0(y)=\frac1{2\cosh(\pi y)} .
\]
Thus $h_0^N=0$ and $h_m^N(y)=2l_N(iy)$. The channel calculation in (S6) works on the auxiliary spin $r/2$ with a normalized physical trace on $V_m$. On the other hand a trace over the auxiliary factor of a product of unitaries has norm at most $r+1$. Consequently
\[
 \begin{split}
 0\le h_r^N(y)&\le 2\log(r+1),\\
 \log|\Lambda_r(1/2+iy)|-N\log|f_r(1/2+iy)|
             &=(s_0*h_r^N)(y).                                  \tag{T5}
 \end{split}
\]
The second equality is the strip Poisson formula of S.4, using (T4). All convolutions are on the real line.

## T.3. Local fusion and the equation on the real axis — proved

For $r\ge1$ the exact row relation is
\[
 T_r(z)T_r(z+1)=\Phi_r(z)^N 1+
  (-z)^{N1_{\{r=m\}}}T_{r+1}(z+1/2)T_{r-1}(z+1/2).              \tag{T6}
\]
We include the local verification. As in S.3 the product
$R_{13}^{rm}(z)R_{23}^{rm}(z+1)$ preserves the auxiliary singlet times the physical space and acts there by $(-1)^{\min(r,m)}\Phi_r(z)$. We identify the quotient action.

The pair of auxiliary Pauli factors to be moved past $L_3(t)$ is
\[
           L_1(w+1/2)L_2(w-1/2),\qquad w=t-z-1/2.
\]
It preserves the singlet because the coefficient of the transition $0\to1$ is $-1+1=0$. The quotient is the sum of spins $1,\ldots,r$. On that quotient the product is equivalent by a fixed invertible intertwiner, independent of $w$, to $L'_1(w)L'_2(w)$ on spins $(r+1)/2,(r-1)/2$. Here are details. The scalar Pauli part is $w^2-1/4+X=w^2+X'$ on corresponding spin blocks by the Casimir formula. In the vector part the diagonal is $w\mathbf S_{\rm tot}$ for both pairs. The coefficients multiplying off-diagonal blocks of $\mathbf S_1$ for transitions $l-1\to l$ and $l\to l-1$ are $l-1,-l-1$ for the original pair and $l,-l$ for the new pair.

For two spins $j_1,j_2$ and $a=|j_1-j_2|,\ b=j_1+j_2$, the squared size of the transition is given by
\[
  \sum_\alpha \Pi_l S_1^\alpha\Pi_{l-1} S_1^\alpha\Pi_l
    =D_l\Pi_l,\quad
  D_l=\frac{(l^2-a^2)((b+1)^2-l^2)}{4l(2l+1)},\qquad l>a .
\]
For verification put $J_i=j_i(j_i+1),\,P_l=l(l+1)$. On spin $l>0$ the diagonal vector is $\mathbf S_{\rm tot}(P_l+J_1-J_2)/(2P_l)$ by taking the dot product with the total spin and using the multiplicity-one vector intertwining space. Sum the squares and use traces for the upward transition to get
\[
 D_l+\frac{2l+3}{2l+1}D_{l+1}
       =J_1-\frac{(P_l+J_1-J_2)^2}{4P_l}.
\]
The formula follows by substitution and descending from $D_{b+1}=0$. The vector transitions between each adjacent pair are unique up to scalar by the weight counting of S.2. Under unitary identifications of corresponding spins, the new vector transition has squared ratio $1-1/l^2$ to the old one for $2\le l\le r$. Thus the products of forward and backward scalar factors agree, since $l^2(1-1/l^2)=l^2-1$. Rescaling successive spin identifications to match one direction matches both. This proves the equivalence, including $r=1$ where the quotient has one spin.

To conclude, both the induced product of $R$'s and $R_{13}^{r+1,m}(z+1/2)R_{23}^{r-1,m}(z+1/2)$ move that same pair past $L_3(t)$, in the identified spaces. They are proportional for generic $z$. Indeed the entries of the new auxiliary pair generate the whole matrix algebra. The coefficient linear in $w$ gives total spin, generating all the diagonal spin blocks by Casimir projections and raising and lowering. The constant vector coefficient connects each two neighboring blocks in both directions by the just-proved formula. This supplies all matrix units. The entries of the triple product with $L_3$ generate generically by the limiting argument of S.2, now sending $z$ to infinity. Evaluate at fixed $w$ after dividing by $z$ to get the auxiliary pair, and at fixed $t$ after dividing by $z^2$ to get $L_3(t)$. The second moving operator is generically invertible, so its inverse times the first commutes with this full algebra.

On the highest vector the proportionality factor is
\[
 \frac{p_r(z)p_r(z+1)}
      {p_{r+1}(z+1/2)p_{r-1}(z+1/2)},\qquad
 p_r(z)=\prod_{j\in I_r}(j-z).
\]
Cancelling the products gives one for $r\ne m$ and $-z$ for $r=m$. The local statement holds by polynomial continuation. Trace the product over the auxiliaries, using the singlet and quotient, to get (T6).

For the bulk factors at real $y$,
\[
 \frac{|y|^{1_{\{r=m\}}}|f_{r+1}(1/2+iy)f_{r-1}(1/2+iy)|}
      {\Phi_r(iy)}
  =
 \begin{cases}
  |\tanh(\pi y/2)|,&r=m,\\
  1,&r\ne m.
 \end{cases}                                                    \tag{T7}
\]
Indeed $a_{r+1}+a_{r-1}=2\cosh(t/2)a_r-1_{\{r=m\}} e^{-t/2}$. Differentiate the log of the left side for $y>0$. It gives zero except at $r=m$, where it gives
\[
   \frac1y-\int_0^\infty\frac{2\sin(ty)}{e^t+1}dt
       =\frac1y+2y\sum_{k\ge1}\frac{(-1)^k}{k^2+y^2}
       =\frac{\pi}{\sinh(\pi y)} .
\]
The sum follows by expanding the exponential denominator with dominated convergence, and the last identity by the cosine series of $\cosh(yx)$ on $[-\pi,\pi]$ evaluated at zero. The integration constant is fixed at infinity since
$\log|f_r(1/2+iy)|-\frac12\log\Phi_r(iy)$ is the cosine transform of $a_r(t)(1-1/\cosh(t/2))/t$, integrable. This proves (T7).

With $\mathcal S h_r=s_0*(h_{r-1}+h_{r+1})$, combining (T5)–(T7) gives the real system
\[
 h_r^N=\log(1+\exp(\mathcal S h_r^N-1_{\{r=m\}}d_N)),\qquad
 d_N(y)=-N\log|\tanh(\pi y/2)|.                                 \tag{T8}
\]
Indeed take (T6) on the ground vector at $z=iy$ and subtract the singlet term. The left difference is nonnegative by (T5), so taking its modulus introduces no error. A drive $+\infty$ is allowed, with exponential zero.


## T.4. One end of the profile — proved

Replace $d_N$ in (T8) by any measurable $d\ge0$. There is exactly one bounded-in-each-coordinate solution with $h_0=0$ and $0\le h_r\le h_r^+=2\log(r+1)$. For existence iterate from zero, using monotonicity, the constant supersolution $h^+$ (an exact solution at zero drive) and dominated convergence. This gives comparison of solutions in the opposite order to the drives. For uniqueness the absolute difference between two solutions has suprema $b_r$ satisfying $b_r\le(b_{r-1}+b_{r+1})/2$, since $s_0$ has integral $1/2$ and the log expression is 1-Lipschitz in $\mathcal S h_r$. Thus $b_r\le (r/R)b_R$ for $r<R$, and $b_R=O(\log R)$. This also works for pointwise inequalities with a common drive when comparing lower and upper solutions, by taking positive parts of differences.

Use now $d(x)=2e^{-\pi x}$, with $h$ denoting this solution. It is nondecreasing in $x$ by comparison with translates, and smooth by convolution. Put $W_r=h'_r\ge0$. The limits at both infinities are obtained by dominated convergence and uniqueness, the two drives there being zero on the right and $+\infty$ on the left. With $\theta=\pi/(m+2)$ they are $h^+$ on the right and
\[
 h_r^-=
 \begin{cases}
  2\log(\sin((r+1)\theta)/\sin\theta),&0\le r\le m,\\
  2\log(r+1-m),&r\ge m
 \end{cases}                                                    \tag{T9}
\]
on the left, by substitution using $\sin^2 u-\sin^2\theta=\sin(u+\theta)\sin(u-\theta)$. In particular the two formulas agree at zero value for $r=m$. For every nonnegative drive $h^-\le h\le h^+$. Write $A_r=h_r^+-h_r^-=\int W_r$, which is $O_m(1/r)$ as $r\to\infty$.

We evaluate
\[
        C_\infty=\int_{\mathbb R} d(x) h_m(x)\,dx
                =\frac{\pi}{6}\frac{3m}{m+2}.                    \tag{T10}
\]
Let $P(u)=\log(e^u-1)$, $u>0$, and use the Rogers dilogarithm
\[
 \mathcal L(z)=-\frac12\int_0^z
       \left(\frac{\log(1-t)}{t}+\frac{\log t}{1-t}\right)dt ,
         \qquad 0\le z\le1 .
\]
By a change of variables $\mathcal L(z)+\mathcal L(1-z)=\mathcal L(1)=\pi^2/6$, the last value by the series $\sum_{j\ge1}1/j^2$ (equivalently use the Fourier series of $x^2$). Direct differentiation gives
\[
  2\partial_x\mathcal L(1-e^{-h_r})
       =h_r \partial_x P(h_r)-P(h_r) W_r.
\]
Now $P(h_r)=\mathcal S h_r-1_{\{r=m\}}d$. Sum the integrals for $1\le r\le R$, $R>m$. Convolution contributions cancel in pairs by symmetry of $s_0$, apart from the pair $R,R+1$. Its remaining terms tend to zero by $A_R+A_{R+1}=O(1/R)$ and $h_{R+1}^++h_R^+=O(\log R)$. The integrations are absolutely convergent pairwise by these same bounds since $W_r\ge0$. The drive terms give $2\pi C_\infty$ by integration by parts. In particular $h_m=O_m(e^{-d})$ at the left and $d h_m$ tends to zero at both ends. Thus
\[
 \begin{split}
 \pi C_\infty
 &=\lim_{R\to\infty}\sum_{r=1}^R
       \left[\mathcal L(1-e^{-h_r^+})-\mathcal L(1-e^{-h_r^-})\right]\\
 &=m\mathcal L(1)-\sum_{r=1}^{m-1}
          \mathcal L(1-\sin^2\theta/\sin^2((r+1)\theta))\\
 &=\sum_{j=1}^{m}\mathcal L(\sin^2\theta/\sin^2(j\theta)).
 \end{split}
\]
The shift by $m$ in (T9) gives the second line by cancellation.

Here is a verification of the last sum. For $p=m+2$ cyclically ordered distinct points on a circle, let $d_{ij}$ be the chord lengths. For each unordered pair of disjoint edges with starting indices $i,j$ take
\[
 z_{ij}=\frac{d_{i,i+1}d_{j,j+1}}{d_{ij}d_{i+1,j+1}},\qquad
 1-z_{ij}=\frac{d_{i,j+1}d_{i+1,j}}{d_{ij}d_{i+1,j+1}} .
\]
These identities follow from the sine formula for chords. The sum of $\mathcal L(z_{ij})$ over such pairs is constant. To see it write $e_{ij}=\log d_{ij}$ and assign $e_{ii}=0$ formally. In the derivative use the alternating bilinear expression $a\wedge b=a\,db-b\,da$. The sum of $\log z_{ij}\wedge\log(1-z_{ij})$ vanishes. Indeed extend the sum to all ordered pairs using the displayed log expressions, since for neighbors the first log expression vanishes, and for $i=j$ both agree. The terms with $e_{i,i+1}$ or $e_{j,j+1}$ from the first numerator cancel on summing over the other index by cyclic telescoping. The rest is the negative of the sum of
$(e_{ij}+e_{i+1,j+1})\wedge(e_{i,j+1}+e_{i+1,j})$, zero by shifting indices. The configurations are connected, proving constancy. Shrink an edge to a point. Its own disjoint-edge terms vanish, the pair of edges on either side gives $\mathcal L(1)$, and the other terms give the sum for the smaller polygon. Starting from a triangle the sum is $(p-3)\mathcal L(1)$. On a regular polygon it is $p/2$ times the sum in the last line above with $j=1$ omitted. Adding this term proves (T10).

## T.5. Bounds on transmission between different scales — proved

We give the kernel estimates for the interaction of the two ends. At any profile between $h^-,h^+$ the linearization of the log expression in (T8), in the variable $\mathcal S h_r$, is bounded above by
\[
       q_r=1-(r+1)^{-2}
\]
when the neighbors are in the indicated range and the drive is nonnegative. At an actual solution it is $1-e^{-h_r}$. For $r>m$ this is at least $q_r^-=1-(r+1-m)^{-2}$, also for a secant slope between two such solutions by monotonicity of the derivative.

We use $\mathcal S$ as a positive transition kernel in the coordinates $(r,x)$. Each step goes to $r\pm1$ with density $s_0(x-y)dy$ in $y$ for each choice. At $r=0$ stop. Weight a step leaving $r\ge1$ by $q_r$. For $r\ge M\ge1$ the kernel $K_{r,M}$ of first arrival at $M$ from $r$, with these weights above $M$, is a convolution kernel. Include the zero-step mass for $r=M$. With $u=|p|/2$ in the transform convention $\hat f(p)=\int e^{ipx}f(x)dx$, it is
\[
   \widehat K_{r,M}(p)=
   e^{-(r-M)u}\frac{\tanh u+1/(r+1)}{\tanh u+1/(M+1)}.            \tag{T11}
\]
For verification $\widehat s_0(p)=1/(2\cosh u)$, by shifting the contour through $i$ and taking the residue at $i/2$. The transform from the path sum satisfies
$k_r=q_r(k_{r-1}+k_{r+1})/(2\cosh u)$ above $M$, with $k_M=1$. The displayed expression satisfies this recurrence by substitution. Both solutions are bounded in $r$, so the convexity uniqueness argument of T.4, with left boundary $M$, gives equality. For weights $q_r^-$ and $M>m$ subtract $m$ from $r,M$ in (T11).

For $r<M$ also write $K_{r,M}$ for first arrival, stopped if zero is reached first. Its transform is the solution of the same recurrence on the finite interval with endpoints zero and one. It is smooth and even, with exponential decay at infinity with all derivatives for fixed $0<r<M$. Indeed the finite coefficient matrix for the internal transitions has sup norm strictly below one uniformly in frequency, since every $q_j<1$. The right side includes a factor $\widehat s_0$. Set $K_{0,M}=0$.

Two consequences will be useful.

* For fixed $r,M$ the kernel summing the weights of **all** visits to $M$, started at $r$, is a possible unit atom at zero plus a density bounded by $C_{r,M}(1+|x|)^{-4}$. Its transform is
\[
 \frac{\widehat K_{r,M}}
 {1-q_M\widehat s_0(\widehat K_{M-1,M}+\widehat K_{M+1,M})}.
\]
This is the first-return geometric sum, with return mass at most $q_M<1$. After removal of the constant term $1_{\{r=M\}}$ the transform decays exponentially at infinity with all derivatives. On $p\ge0$ it extends smoothly to zero and its first derivative there is zero, by (T11). Fourier inversion and four integrations by parts on the half-line prove the bound.
* Let $B_n$ denote $s_0*K_{M+1,M}$ for $n=M+1$, or the analogous convolution with weights $q_r^-$ for $n=M+1-m$. Then
\[
   0\le B_n(x)\le C_n(1+|x|)^{-4},\qquad
       \lim_{|x|\to\infty}x^4 B_n(x)=\frac{3n^2}{8\pi}.          \tag{T12}
\]
In fact its transform is
\[
       \frac{e^{-u}}{2\cosh u}
                 \frac{\tanh u+1/(n+1)}{\tanh u+1/n}.
\]
There is no linear term and the coefficient of $u^3$ is $n^2/2$ at zero. Thus the third right derivative in $p$ is $3n^2/8$. Four integrations by parts in the cosine inversion integral give (T12), with a remainder $o(x^{-4})$ by the Riemann–Lebesgue lemma for the fourth derivative. Nonnegativity follows from the path sum.

We will use these estimates to dominate nonnegative $v$ with $\sup_x v_r(x)=O(\log(2+r))$ satisfying $v_0=0$ and
\[
         v_r\le q_r\mathcal S v_r+1_{\{r=M\}}b,\qquad b\ge0.
\]
It is bounded above by the all-visits kernel applied to $b$. Indeed first stop paths on reaching zero or $R>r,M$. Iterating on this finite interval leaves no interior term since its maximal weight is strictly below one. The cost of the boundary at $R$ is at most $(r/R)\sup_x v_R(x)$ by the unweighted walk exit probability, which follows from the linear function $r/R$. Send $R$ to infinity. The same argument on $r>M$ proves representation by first arrival at $M$ for a solution of the homogeneous equality there, even with variable weights in $[0,q_r]$.

In particular
\[
                  W_r(x)\le C_r(1+|x|)^{-4}.                     \tag{T13}
\]
Indeed differentiating the one-end equation gives
$W_r=(1-e^{-h_r})(\mathcal S W_r+1_{\{r=m\}}\pi d)$, with source bounded by $C_m d e^{-d}$. The derivative is bounded by $O_m(\log(2+r))$ by differentiating the convolution kernel. The all-visits estimate gives (T13).


## T.6. Restoring the second end — proved

Let $L=(\log N)/\pi$ in this appendix only, and write $D=[-L,\infty)$. Use the translated coordinate $x=y-L$. Define $g$ as the solution of T.4 with drive
\[
             d_2(x)=\min\{d(x),d(-2L-x)\}.
\]
It is symmetric about $-L$ and satisfies $h\le g\le h^+$. Put $\Delta=g-h$. We have, for fixed $r$,
\[
 \begin{split}
 \sup_x |h_r^N(L+x)-g_r(x)|&\le C_r N^{-2},\\
 0\le\Delta_r(x)&\le C_r(1+\max(0,2L+x))^{-3},\\
 0\le\Delta_m(x)&\le C_m L^{-3} e^{-d(x)}
                                         \qquad(x\in D,\ L\ge1). \tag{T14}
 \end{split}
\]
For the first line put $w=e^{-\pi|y|}$. Then
\[
      0\le e^{-2Nw}-\left(\frac{1-w}{1+w}\right)^N\le C N^{-2}.
\]
For $w\le1/2$ use the log expansion with remainder $O(w^3)$ after the linear term to bound the difference by $CNw^3e^{-2Nw}$. Above $1/2$ use $e^{-N}$. Since the log expression at $m$ is Lipschitz in the exponential of the negative drive for the bounded neighboring values, the all-visits comparison at $m$ gives the first line. For the second, compare the two drives of $g,h$. Their negative exponentials differ only on $x<-L$ and by at most $\exp(-2e^{\pi(2L+x)})$. Apply the all-visits estimate with this source. Convolving $C(1+|x|)^{-4}$ with the step on $x\le-2L$ gives the stated power, and the remainder is bounded by the same estimate by exponential decay away from this step. For the last line the two drives coincide on $D$. The derivative in the neighbor sum at $m$ is then at most $C_m e^{-d(x)}$. On $D$ the previous line convolved with $s_0$ costs $O_m(L^{-3})$ by exponential decay, proving (T14).

In terms of $h^N$ the two left sides of (T1) are respectively
\[
       N\int_0^\infty h_m^N(y)\frac{dy}{\cosh(\pi y)},\qquad
       N\int_0^\infty h_m^N(y)
                  \frac{\cosh(\pi y)}{\sinh^2(\pi y)}\,dy
\]
by S.4 and evenness. Both equal
\[
     \int_D d(x)g_m(x)\,dx+O_m(N^{-1})
       = C_\infty+\int_D d(x)\Delta_m(x)\,dx+O_m(N^{-1}).        \tag{T15}
\]
To verify this, for $y\le1/4$ use $h_m^N\le C_m\tanh^N(\pi y/2)$ and absorb the inverse square into two powers, giving an exponentially small contribution even with the kernel $2e^{-\pi y}$. For $y\ge1/4$ replace either kernel by $2e^{-\pi y}$ with error $O(e^{-3\pi y})$. Integrating this error times $N h_m^N$ costs $O_m(N^{-2})$ since $h_m^N\le C_m e^{-2Ne^{-\pi y}}$. Apply the first line of (T14) to the new kernel. The one-end integral for $x<-L$ is exponentially small in $N$.

## T.7. Computing the interaction — proved

Fix $M>m$ and send $L$ to infinity first. We use an adjoint identity for the first $M$ coordinates, leaving the higher ones as a boundary term. For $r\le M$ on $D$,
\[
 \begin{split}
 P'(h_r)W_r-\mathcal S W_r&=1_{\{r=m\}}\pi d,\\
 P'(h_r)\Delta_r-\mathcal S\Delta_r&=O_M(L^{-6}).
 \end{split}
\]
The second follows by subtracting the equations for $P(g_r),P(h_r)$ and using Taylor's formula. For $r\ne m$ the lower bound $h_r^->0$ applies. At $m$ use $h_m\ge\log(1+e^{-d})\ge e^{-d}/2$, $|P''(u)|\le C_m u^{-2}$ on the relevant range, and the last line of (T14).

Multiply the first equation by $\Delta_r$, the second by $W_r$, subtract, integrate on $D$ and sum over $1\le r\le M$. Then
\[
 \pi\int_D d\Delta_m
 = \int_D\left(W_M(s_0*\Delta_{M+1})-\Delta_M(s_0*W_{M+1})\right)dx
     +O_M(L^{-6}).                                               \tag{T16}
\]
Indeed the $D\times D$ terms for neighboring coordinates up through $M$ cancel by symmetry. For $D\times D^c$ in these terms, within distance $L/2$ of $-L$ on each side the two factors cost $O_M(L^{-4})$ and $O_M(L^{-3})$ by (T13),(T14). The integral of the kernel across the cut is bounded by its first absolute moment. Outside those neighborhoods the kernel tail is exponential, with the same cross-cut bound using the truncated moment. The Taylor error integrates against $W_r$ of finite mass.

For $r>M$, both $W_r$ and $\Delta_r$ solve homogeneous equations with real variable weights. In the first case write $p_r^0=1-e^{-h_r}$ and for the second take
\[
        p_r^L=\frac{g_r-h_r}{P(g_r)-P(h_r)}
\]
with continuous extension at equality. Both are between $q_r^-$ and $q_r$. For $j=0,L$ define the integral kernel $\mathcal B^j(x,y)$ of the following sum of paths. Begin at $(M,x)$ with one unweighted step to coordinate $M+1$ with density $s_0$. Continue from there until first reaching $M$ at $y$, weighting departures above $M$ by $p_r^j$ at the current position. By the first-arrival representation of T.5,
\[
       s_0*W_{M+1}=\mathcal B^0 W_M,\qquad
       s_0*\Delta_{M+1}=\mathcal B^L\Delta_M .
\]
The kernels are symmetric by path reversal, since each internal vertex contributes its weight once and neither endpoint is weighted. Moreover
\[
  B_{M+1-m}(x-y)\le \mathcal B^j(x,y)\le B_{M+1}(x-y),\qquad
       \mathcal B^L(x,y)\longrightarrow\mathcal B^0(x,y).         \tag{T17}
\]
The bounds are termwise comparisons. For convergence apply (T14) at each fixed coordinate and position and dominate by the upper path sum. In detail the kernels can be defined by the sums of the iterated integrals, almost everywhere finite by (T12). Dominated convergence in this series of integrals gives the stated convergence almost everywhere.

The $D\times D$ terms of (T16) are now $o_M(L^{-3})$. By symmetry they pair $W_M(x)$ and $\Delta_M(y)$ against the kernel difference. Use (T17), $1_D\Delta_M\le C_M L^{-3}$ and integrability of $W_M$ and $B_{M+1}$. The part $x\in D,y\notin D$ involving $W_M(y)$ is $O_M(L^{-6})$ by the same bound on $\Delta_M(x)$ and (T13) in the left tail. We conclude
\[
 \pi\int_D d\Delta_m
  =\int_{D\times D^c} W_M(x)\mathcal B^L(x,y)\Delta_M(y)\,dx\,dy
       +o_M(L^{-3}).                                             \tag{T18}
\]

It remains to evaluate two explicit bounds on this nonnegative integral. Replace $\mathcal B^L$ by $B_n$ from (T17), for $n=M+1-m$ and $M+1$. For either replacement the integral multiplied by $L^3$ tends to
\[
                         \frac{n^2 A_M^2}{64\pi}.                \tag{T19}
\]
For $-L\le x\le-L/2$ the integral before multiplication is $O_M(L^{-4})$ by (T13), boundedness of $\Delta_M$, and the finite first moment of $B_n$. For $x\ge-L/2$ change variable $y=L z$ with $z<-1$. Then $L^4 B_n(x-Lz)\le C_n |z|^{-4}$, tending for fixed $x,z$ to $3n^2/(8\pi |z|^4)$ by (T12). Also
\[
             \Delta_M(Lz)\to A_M 1_{\{z<-2\}}\qquad(z<-1,\ z\ne-2).
\]
Indeed use the symmetry $g_M(Lz)=g_M(L(-2-z))$, (T14) on the right half, and the two limits of $h_M$. Dominated convergence, $\int W_M=A_M$ and $\int_2^\infty z^{-4}dz=1/24$ give (T19).

The liminf and limsup of $L^3\pi\int_D d\Delta_m$ lie between these bounds for every $M>m$. Both bounds tend to $m^2/(16\pi)$ as $M\to\infty$, since $A_M=2\log((M+1)/(M+1-m))$. Recalling $L=(\log N)/\pi$, (T15) and (T10) now give (T1), including the sign and constant in the first logarithmic correction.

**Numerical.** `tests/hierarchy.py` checks the mixed vertices, commutation, dominance, the scalar normalization of fusion, (T6), the integral equations at finite width and the cyclic dilogarithm identity, including formal alternating coefficients. `tests/edge.py` checks the Fourier recurrence, the tail constant of (T12), the scalar drive approximation, and discretizations of (T10) and (T16). The latter discretizations truncate the auxiliary spins and the real line. Their errors do not enter the proof. See `output/hierarchy.txt` and `output/edge.txt`.

**Scope.** The result determines the ground energy to an accuracy beyond the leading Casimir term. Transferring its coefficient to the von Neumann entropy of larger spins would require further control of the states. In particular, (T2) is independent of the length of the block at fixed width. Summed twice it contributes only a bounded quantity to the midpoint entropy.

