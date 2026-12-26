**Summary — proved.** A pair of neighboring columns with opposite imaginary displacements gives the first variation of the block density matrix when the circumference increases by two. The approximation is in trace norm, even for a half-ring. Combining this with a moment estimate on small Schmidt probabilities and the current response of Appendices K and M gives the additive constant in the Calabrese–Cardy law with a rate uniform over the circumference. This is another proof of the Task. It does not use the translation interpolation in Appendix L, nor does it require computing any continuum entropy.

# Varying the circumference

## P.1. Results and dependencies — proved

With $N,n$ as in [NOTES.md](NOTES.md), define
\[
  L_0(n)=\log(2+n),\qquad b(n)=1+\log L_0(n),\qquad
  \delta(n)=\frac{b(n)^2}{L_0(n)^2},\qquad \theta=\pi n/N .
\]
Use $S_N(n)=S_N(N-n)$ across the midpoint. For each fixed $B>2$, uniformly for $n\le N/2+1$ and $N/n\le L_0(n)^B$, we prove
\[
 S_{N+2}(n)-S_N(n)=\frac{2}{3N}(1-\theta\cot\theta)
                              +O_B(\delta(n)/N).                  \tag{P1}
\]
This one-step estimate will give the following bounds uniformly in even $N\ge 2n$ as $n\to\infty$, where $S(n)=\lim_{N\to\infty}S_N(n)$ and $s_*$ is a finite constant:
\[
 \begin{split}
 S_N(n)&=\tfrac13\log\!\left(\tfrac N\pi\sin\theta\right)+s_*
                         +O\!\left(b(n)^2/L_0(n)\right),\\
 S_N(n)-S(n)&=\tfrac13\log(\sin\theta/\theta)
                         +O\!\left(b(n)^3/L_0(n)^2\right),\\
 n(S_N(n)-S_N(n-1))&=\tfrac13\theta\cot\theta+
                         O\!\left(b(n)^{3/2}/L_0(n)\right).
 \end{split}                                                       \tag{P2}
\]
In particular the rate in the first line of (L1) applies on all the finite rings, with the chord as the argument of the logarithm.

Use the first four sections and Appendix A of the notes, [BETHE.md](BETHE.md) and the spectral and operator results (5),(8),(30),(55). The latter are available by any of the three routes in §1. Use (36),(37), the bounded approximation argument of §7.1, (64)–(67) and Appendix G. For the current estimates use [STRESS.md](STRESS.md), [FIELDS.md](FIELDS.md), [RESPONSES.md](RESPONSES.md), [DILATION.md](DILATION.md) and [SUM_RULE.md](SUM_RULE.md), respectively Appendices H, I, J, K and M. We use M only through $a_*=-v^2/3$ at the end of M.3. It does not depend on L. When using the spectral proof in F and N, the observation at the end of §1 lets one omit current duality and §§10.3–10.4 here as well.

Write $D_H=H_N-E_0(N)$, and $D_H^{-1}$ for the inverse off the vacuum and zero on it. We allow the same common conjugation by $G$ as throughout. In particular all reduced states being compared are in the same local basis. Let $I=[1,n]$ and let the bond $i$ be well inside its exterior, say at least $N/8$ sites away from $I$. Write $t_i$ for the flux (H1), and set
\[
 V_i=4D_H^{-1}t_i\Omega_N,\qquad
 \mathcal D_i=\operatorname{Tr}_{I^c}
   \big(|V_i\rangle\langle\Omega_N|+|\Omega_N\rangle\langle V_i|\big).
\]
Here $V_i$ is a vector, distinct from the height unitaries in §5. Our first estimate is
\[
 \left\|\rho_{N+2,n}-\rho_{N,n}-\frac{2}{\pi^2}\mathcal D_i\right\|_1
                           \le C(\log N)^C/N^2 .                  \tag{P3}
\]
It applies for $1\le n\le N/2+1$ without the upper bound on $N/n$. In using (P3) we can always take $i$ near the center of the exterior.

## P.2. The displaced columns — proved

Put a displacement $-z$ at site $i$ and $z$ at site $i+1$ in the rational row, with all other displacements zero. Thus $s_{i-1}=-z,\ s_i=z$ in (H4). Use $z=i y$ (here $i$ multiplying $y$ is the imaginary unit). Denote the resulting row at spectral parameter $1/2$ by $T_y$. We use the local normalization $L(u)$ of Appendix A without multiplication by two. For real $y$ the row is selfadjoint by the partial transpose identity there, since each argument $u$ satisfies $1-\bar u=u$. For small $y$ at each fixed sufficiently large $N$ it has a simple largest eigenvalue in modulus by the row gap at zero. Its eigenprojection is analytic near zero. Write $P(y)$ for this projection, extended analytically to complex $y$ near zero.

The coefficient of $y^2$ in $\operatorname{Tr}_{I^c}P(y)$ is $\mathcal D_i$. To prove this use the commuting logarithmic derivative $D(z)$ at spectral parameter zero of H.2 for these displacements. In the expansion $D_0+zD_1+z^2 D_2+O_N(z^3)$, (H4) gives
\[
 \begin{split}
 D_0&=\sum_j B_j=-2H_N-N/2,\\
 D_1&=-A_{i-1}+A_i=-[D_0,B_i],\qquad A_j=[B_j,B_{j+1}],\\
 D_2&=B_{i-1}+2B_i+B_{i+1}-W_{i-1}^b-W_i^b-C_i .
 \end{split}
\]
Use the unitary conjugation by $e^{-zB_i}$ for real $y$, supported outside $I$. The linear term vanishes and the coefficient of $z^2$ becomes
\[
 D_2+\tfrac12[D_1,B_i]=2B_i-C_i=-8t_i
\]
by the bond identities in H.2. Thus the conjugated derivative equals $D_0+8 y^2 t_i+O_N(y^3)$. The eigenvector of the conjugated row is also an eigenvector of this operator by commutation and simplicity. Choose its norm one and its overlap with $\Omega_N$ real positive. Its linear coefficient vanishes by simplicity for $D_0$ and the chosen normalization. At second order projection onto the orthogonal complement gives exactly $V_i$, and the vacuum component is zero by normalization. This proves the assertion since the conjugation does not affect the block.

The derivatives of this normalized state can be obtained on a finite torus with an error as small as a fixed inverse power. Take an even integer $M$ within two of $A N\log N$, with a sufficiently large fixed $A$. For an operator $a$ on $I$ with $\|a\|\le1$, put
\[
       F_N(y,a)=\frac{\operatorname{Tr}(T_y^M a)}
                              {\operatorname{Tr} T_y^M}.
\]
The constant and quadratic coefficients of this function differ from those of $\operatorname{Tr}(P(y)a)$ by $O(N^{-10})$ uniformly in $a$. We justify this use of the derivative. Put $Q_y=T_y/\Lambda_{0,N}(1/2)$ using the **undisplaced** ground eigenvalue. On $|y|\le N^{-5}$,
\[
 |Q_y|\le_{\rm ent}(1+2|y|)^2 U_N,\qquad
 |Q_y-U_N|\le_{\rm ent} C|y|U_N .
\]
These are entrywise absolute values and inequalities, by the two changed weights in each product. In particular $\|Q_y-U_N\|\le C|y|$ since $U_N$ is nonnegative entrywise and has norm one. The contour about one of radius $c/N$ inside the gap at zero gives $\|P(y)-P(0)\|\le C N|y|$. Indeed the unperturbed resolvent has norm $O(N)$ there, and the Neumann series and integration give the bound and rank one. The eigenvalue $\lambda(y)$ of $Q_y$ on this projection has $|\lambda(y)-1|\le C|y|$, by the same resolvent bound in terms of distance to the spectrum of $U_N$. Hence
$\|Q_y(1-P(y))\|\le 1-c'/N$
for large $N$, using $N d_N\to\pi$ in the notation of §2.1. Also
\[
 \|Q_y^N\|_1\le\|Q_y^{N/2}\|_2^2
        \le (1+2|y|)^{4N}\operatorname{Tr}U_N^N\le C
\]
by the entrywise bound and (6). It follows that
$\|Q_y^M-\lambda(y)^M P(y)\|_1\le C\exp(-c'(M-N)/N)$,
while $\lambda(y)^M=1+o(1)$. This proves the coefficient estimates by Cauchy's formula on the indicated disc, taking $A$ sufficiently large. For width $N+2$ we need only the constant-coefficient estimate, with the same $M$.


## P.3. Rotate the two columns — proved

Use the same torus with horizontal transfer on $M$ bits. Put
\[
 Z(m)=\operatorname{Tr}U_M^m,\qquad
 R_M(u)=T_M(u)/\Lambda_{0,M}(u),\qquad R_M(1/2)=U_M .
\]
For positive even $m=N+O(1)$ we have $Z(m)/Z(N)\le C$ and $Z(m)\le N^C$. Also the latter polynomial bound holds for $m$ comparable to $N$. In fact
\[
 Z(m)=\left(\frac{\lambda_m^M}{\lambda_M^m}\right)
                         \operatorname{Tr}U_m^M
\]
by rotation, with $\lambda_m$ in the weight convention $1,1,2$. The last trace lies between one and a fixed constant by (6) at aspect ratio one and monotonicity. For the polynomial bound use (4) or (E1). For the ratio bound use (E1), since for $m=N+O(1)$
\[
 M(\log\lambda_m-\log\lambda_N)-(m-N)\log\lambda_M=O(1).
\]
Here the bulk terms cancel, the difference of the $1/m$ corrections is $O(1/N^2)$ before multiplication by $M$, and the errors in (E1) cost $O(1/\log^2 N)$ afterwards.

Extend the insertion $a$ by identities to a strip of width
$l=\max(n,N/2)$, so $l=N/2$ or $N/2+1$. This strip can be chosen disjoint from the displaced columns. Contract the strip with the insertion at one time seam to a matrix $C_a$ on the $M$ horizontal bits, dividing by $\Lambda_{0,M}(1/2)^l$. It obeys
\[
                        \|C_a\|_2^2\le Z(2l).                      \tag{P4}
\]
Indeed the product with its adjoint closes the reflected doubled strip as in §3.3 with one seam, giving the partition function with insertion $a\otimes\widetilde a$ on the $2l$ ring in the same normalization. Its modulus is bounded by the partition function without that insertion since $T_{2l}(1/2)^M$ is positive and the insertion has norm at most one. This also proves (P4) for non-Hermitian $a$.

The remaining columns, which have no seam insertion, are ordinary row transfers in this direction. More explicitly a column with vertical endpoints $s,t$ left uncontracted there gives the $s,t$ auxiliary matrix entry of the ordered product of $M$ local $L$'s, by exchanging the site and auxiliary labels and numbering the rows in contraction order. A seam insertion has the weights $a_{t,s}$ with strings of such indices. On an ordinary column summing $s=t$ gives $T_M$. The local matrix is symmetric in its two bit spaces. Thus for
\[
 C(y)=R_M(1/2+i y) R_M(1/2-i y),\qquad
 G(y,a)=\frac{\operatorname{Tr}\big(C_a U_M^{N-l-2} C(y)\big)}{Z(N)}
\]
we have $F_N(y,a)=G(y,a)/G(y,1)$. Scalar normalizations cancel. In particular $G(0,1)=1$, and $G(y,a)$ is even since the horizontal rows commute. For width $N+2$ the corresponding constant term is $H(a)/H(1)$ with
\[
                   H(a)=\operatorname{Tr}(C_a U_M^{N+2-l})/Z(N).
\]

We compare a pair of displaced columns with four ordinary ones. Put $C_2=[y^2]C(y)$. This operator has bounded norm by (A2) and Cauchy's formula at radius $1/4$. In the joint eigenbasis on width $M$, let $\lambda$ be the eigenvalue of $U_M$ and $d=-\log|\lambda|$. For all sufficiently small $d$ we have, on that eigenvector,
\[
              C_2=-\pi^2 d e^{-2d}+O(d^2),\qquad
          \lambda^4=\lambda^2+\tfrac{2}{\pi^2}C_2+O(d^2).         \tag{P5}
\]
The claims are exact at $d=0$. For $d>0$, $g_M(u)=-\log|r_M(u)|$ is harmonic near $1/2$ and
$\partial_y^2 g_M(1/2)=\pi^2d+O(d^2)$.
Here the derivative is in the imaginary direction. To verify the precision one can use N.1 or directly the rectangle in E.6 with height $(2\pi)^{-1}\log(1/d)$. The inversion error near the two sides is $O(e^{-c M\sqrt d})$, smaller than every power of $d$ since $Md$ is bounded below. On the middle half $1-|\phi(u)|\ge c\sqrt d$ excludes zeros as in E.6. The sine series with zero side data therefore approximates the harmonic function and its first two derivatives at the center to this same accuracy. The terms above the first have size, also in the second derivative, at most $C d$ times the first amplitude, by the bound $|a_j^\pm|\le j a_1^\pm$ there and summing $j^3 e^{-(j-1)\pi Y}$ over odd $j\ge3$. The first amplitude is $d+O(d^2)$. This proves the derivative estimate. On the vertical line the eigenvalue $r_M$ is real and has constant sign near the center by the adjoint relation and nonvanishing. Thus the eigenvalue of $C(y)$ for real $y$ near zero is the exponential of
$-g_M(1/2+i y)-g_M(1/2-i y)$,
even if $\lambda<0$. This proves (P5).

Set $h_N=(\log N)^2/N$. In the expectation defining $G$, an additional bounded multiplier $Q$ in the joint basis, in place of $C(y)$, gives the bound
\[
 \left|\frac{\operatorname{Tr}(C_a U_M^{N-l-2} Q)}{Z(N)}\right|
 \le
 \frac{\sqrt{Z(2l)}}{Z(N)}
       \left(\sum_j|\lambda_j|^{2(N-l-2)}|Q_j|^2\right)^{1/2}.     \tag{P6}
\]
The prefactor times the square root of the unweighted sum is bounded, by the choice of $l$ and the ratio bound above. The part with $d>h_N$ is smaller than every inverse power of $N$ for bounded $Q$. Indeed remove an even power of order $N/4$, gaining $\exp(-c(\log N)^2)$, and use the polynomial bound for the remaining even trace. By (P5)–(P6)
\[
 \begin{split}
  |[y^2]G(y,a)|&\le C h_N,\\
  H(a)&=G(0,a)+\tfrac{2}{\pi^2}[y^2]G(y,a)+O(h_N^2).
 \end{split}
\]
Apply also with $a=1$. Division of the last expansions, using evenness, gives
\[
 F_{N+2}(0,a)=F_N(0,a)+\tfrac{2}{\pi^2}[y^2]F_N(y,a)+O(h_N^2).
\]
The coefficient comparison of P.2 and trace duality prove (P3). In the Hilbert–Schmidt bound it was useful to extend even a very short block to the full half-width. It ensures that both traces in the Cauchy–Schwarz estimate have width $N+O(1)$.


## P.4. Entropy of the perturbed state — proved

We give a moment bound that lets us use (P3) with a remainder of smaller order than $1/N$ in entropy. For a unit vector $\psi$ and a subsystem $A$ define
\[
        H_p(A)=\big(\operatorname{Tr}\rho_A(-\log\rho_A)^p\big)^{1/p}
                     \qquad (p\ge1),
\]
using its state and the support convention of J.1. This is a logarithmic moment, distinct from Rényi entropy. If the vector satisfies (J6) at scale $N$, then for every fixed $p\ge1$ and $\alpha>0$
\[
              H_p(A)\le C_{p,\alpha}(1+|A|)^\alpha                \tag{P7}
\]
on intervals. Bounds are uniform for families with the same constants in (J6).

First, J.3 for quartets of any scale $s\le N$ gives a bounded $p$-th absolute moment of the variable in (J1) for each complementary pair. The proof for the fourth moment works for every fixed moment by choosing the decay exponent in (J6) sufficiently large. In (J8) take $H$ a sufficiently small multiple of $\log K$ for large $K$ up to $\log K\le C_2 s$, giving arbitrarily high inverse powers of $\log K$ in the tail, and use the dimension estimate there above this range.

Consider a block of size $m\le N/2$ and split it into $A,B,C$ of lengths $l,m-2l,l$, with $l=\lfloor\epsilon m\rfloor$, $0<\epsilon<1/4$ fixed. Let $D$ be its exterior. For $m$ sufficiently large in terms of $\epsilon$ these arcs are a quartet at scale $m$ in the sense of J.3. In the joint eigenvalue law of (J1) for $B,D$ the variable $-\log q_j$ is a sum of two nonnegative variables with the respective marginal laws of the log probabilities on $B,D$. Indeed choose the $v_j$ as product eigenvectors and sum their diagonal probabilities in the joint state. The variable $-\log p_i$ has the log probability law on $BD$. Their difference has bounded $p$-th moment as just shown. Using positivity, Minkowski's inequality and purity gives
\[
 H_p(ABC)=H_p(D)\le H_p(BD)+C=H_p(AC)+C
                     \le H_p(A)+H_p(C)+2C .
\]
The last inequality uses the analogous law on $A,C$. Thus the maximal moment norm at size $m$ is bounded by twice that at $l$ plus a constant depending on $\epsilon,p$. Choose $\epsilon$ so that $2\epsilon^\alpha<1$. Induction from bounded lengths gives (P7), since on a bounded number of sites all such moments are bounded by dimension. One may use $C' m^\alpha$ in the induction and increase $C'$ for the fixed additive term. Use purity across the midpoint.

If two interval densities satisfy (P7), say with $p=12,\alpha=1/50$, and differ in trace norm by $\le C (\log N)^C/N^2$, their entropies differ by $O(N^{-3/2})$. Indeed replace $-x\log x$ by $x\min(-\log x,T)$ with $T=N^{1/4}$. The error in the trace for either is at most $H_p^p/T^{p-1}$. The truncated trace difference is at most $(T+1)$ times the trace distance. For example smooth the Lipschitz function with derivative bound $T+1$ and differentiate the trace on the linear segment of densities, as in J.1, then take the smoothing to zero at each fixed dimension.

Next we may replace $V_i$ in (P3) by a vector of norm $O(1/N)$ and rapidly decaying spectral tails on the scale of $K_N$. Take $i$ near the middle of the exterior. By (H2)
\[
             V_i-V_{i-1}=-4i j_i\Omega_N,                          \tag{P8}
\]
where $j_i$ has zero mean by reality. The two partial traces defining the tangent therefore agree whenever $j_i$ is supported outside $I$, since the difference is the partial trace of a commutator with an exterior operator. Thus we may first use $\widetilde t_i$ from K.1 in $V_i$ by averaging neighboring bonds.

Take the smooth real even $w$ of K.2 with sufficiently short support and Fourier transform $\phi$. Put
\[
                     v_i=4D_H^{-1}\phi(ND_H)\widetilde t_i\Omega_N .
\]
For any $p$ there is $C_p$ such that
\[
              \|1_{\{K_N\ge u\}}v_i\|\le C_p N^{-1}(1+u)^{-p},
                           \qquad u\ge0.                           \tag{P9}
\]
Indeed (I1) on the projection to $K_N\le j+1$ gives a bound $C(1+j)^2/N^2$ for the compressed norm of $\widetilde t_i-t_\infty$, using the trivial bound for $j+1>N/2$. The gap above the vacuum for $D_H$ is at least $v/N$ for large $N$. Sum unit bins with the rapidly decreasing multiplier $\phi(ND_H)$, discarding the vacuum.

The removal of the remaining term changes the partial trace of the tangent by $O(e^{-cN})$. Let $k_N(\tau)$ be the real compactly supported odd kernel with distributional derivative $w(\tau/N)/N-\delta_0$. Then for $\epsilon\ne0$,
\[
           \int k_N(\tau)e^{i\tau\epsilon}d\tau
                            =i(\phi(N\epsilon)-1)/\epsilon .
\]
Thus the removed vector is $4iY\Omega_N$ with $Y=\int k_N(\tau)\widetilde t_i(\tau)\,d\tau$, using physical time as in K.1. The kernel has zero integral and $L^1$ norm $O(N)$. The selfadjoint operator $Y$ is supported in the exterior up to an exponentially small norm error by (14), cutting the evolution well before it reaches $I$. Again the partial trace of the commutator vanishes for the cut operator.

Normalize $\Omega_N+(2/\pi^2)v_i$ to a unit vector $\psi$. Its block density differs from $\rho_{N+2,n}$ by $O((\log N)^C/N^2)$ in trace norm by (P3),(P9) and orthogonality of $v_i$ to the vacuum. Both vectors satisfy (J6) at their own full circumference by (P9), so (P7) gives the entropy comparison above. Along the curve obtained by normalizing $\Omega_N+u N v_i$ for $|u|\le1$, (J6) holds uniformly. In J.4 every scale can therefore use the first argument of J.3. This gives the first-order entropy expansion with remainder $O(\log N\, |u|^{5/4})$. More explicitly the first two derivatives of the curve are uniformly bounded, and the endpoint decomposition has $O(\log N)$ terms, each with bounded norm and $1/4$-Hölder modulus for its log vector by (J3) and J.4. This argument needs no support condition on $v_i$ since every scale is at most $N$. At $u=2/(\pi^2N)$ the result is
\[
 S_{N+2}(n)-S_N(n)=\tfrac{2}{\pi^2} d_{\rm out}+O(N^{-6/5}),\qquad
 d_{\rm out}=d_i,\qquad d_i=2\Re\langle V_i,z_I(\Omega_N)\rangle .     \tag{P10}
\]
Indeed the first variation with $v_i$ can be changed back to that with $V_i$, by (P8) and the vanishing responses of exterior operators, using (J11) to bound the exponentially small cutting error. This also holds when $n=N/2+1$ by using purity for the norm bound on $z_I$.


## P.5. The exterior response — proved

For the remainder of the proof of (P1) assume $N/n\le L_0(n)^B$. First take $n\le N/2$. By (P8) and K.1,
\[
 d_i-d_{i-1}=4 R_I(j_i).
\]
This vanishes except at the two cuts. In particular $d_{\rm out}$ is constant throughout the exterior away from the ends. Lift the bond indices to a string of $N$ successive integers starting just after a bond in the middle of that exterior, so the two ends of $I$ have coordinates $1/2,n+1/2$ in the site convention of K.1. Multiply the difference identity by $i$ and sum through the string. The wrap contributes $N d_{\rm out}$, giving
\[
 \begin{split}
 N d_{\rm out}&=\sum_i d_i +4(n a_{n,N}+2 b_{n,N}),\\
 \sum_i d_i&=8\Re\big\langle D_H^{-1}X_{\rm tot}\Omega_N,
                                     z_I(\Omega_N)\big\rangle,\qquad
 X_{\rm tot}=\sum_i\widetilde X_i .
 \end{split}                                                       \tag{P11}
\]
The second identity follows because the totals of $t$ and $\widetilde X$ differ by $v^2H_N$ and a scalar. We will use
\[
 \begin{split}
 \frac N\pi\sin\theta\, a_{n,N}&=\cos\theta\,a_*+O_B(\delta(n)),\\
 b_{n,N}&=b_*+O_B(n^{-\gamma}),\\
 \sum_i d_i&=-32 M_*+O_B(\delta(n)).
 \end{split}                                                       \tag{P12}
\]
Here $a_*=8M_*-2 b_*=-v^2/3$ by K.5 and M.3.

We detail the extensions of the scale sums of K to these statements. In K.1 the argument for $b_{n,N}$ using (J13) is valid throughout $n\le N/2$ in the present range. Use (K2) with no small-angle expansion. In K.2 and K.3 through (K9) the estimates apply verbatim, since $N/n\le L_0(n)^B$ and $n\le N/2$. In the replacement of weights and kernels on small scales $r<n/L_0(n)^A$, the cost for $r\ge \log N$ by (K6) sums to at most
\[
 \frac C N\sum_{\rm small} r(1+\log(n/r))
                 \le C_A\frac nN L_0(n)^{-A}b(n).
\]
The sum here is dyadic. This suffices even at $n=N/2$ by taking $A$ large. For $r<\log N$ the same small cost as in K.3 applies. K.4–K.5 therefore give $R_I(F)=8\cos\theta\,M_*+O_B(\delta(n))$ also in this range. Substitution in (K2) proves the first line of (P12).

For the third line take the zero-frequency kernels of K.3 with the same successive scales up to $N$, including the initial difference and any final ratio in $(1,2]$. They sum to $k_N$ of P.4, since the derivatives telescope to $w(\tau/N)/N-\delta_0$. Set
\[
              Y_{\rm tot}=\int k_N(\tau)X_{\rm tot}(\tau)\,d\tau .
\]
This time the spatial weights are all one. The locality truncation following (K8) and (K9) apply to the responses to these kernels, with $Q_g$ replaced by $X_{\rm tot}$. For the small scales there is no replacement error, and each retained boundary contribution is exactly the one treated in K.4, with no factor of $\cos\theta$. Thus K.4–K.5 give
\[
                      R_I(Y_{\rm tot})=8M_*+O_B(\delta(n)).
\]
On the other hand the Fourier transform in P.4 gives
\[
 -iY_{\rm tot}\Omega_N
             =D_H^{-1}(\phi(ND_H)-1)X_{\rm tot}\Omega_N .
\]
The part with $\phi$ has inner product $O(L_0(N)^{-2})$ with $z_I$. Indeed in (P9) use the improved bound (K4) for $\widetilde X_i$, with $N$ sites summed, giving bin norms at most $C_p(1+j)^{-p}L_0(N)^{-2}$ for every $p$ in the $K_N$ bins. Pair with the orthogonal part in (J11) as in (K6). Hence $\sum_i d_i=-4R_I(Y_{\rm tot})+O(L_0(N)^{-2})$, as claimed.

If $n=N/2+1$ use these estimates for $N-n$. The sum of $d_i$ is unchanged by complementation since $z_I=z_{I^c}$. The same holds for all $R_I(j_i)$. The right cut of $I$ is the left cut of its complement, so $a_{n,N}=-a_{N-n,N}$ and $b_{n,N}=b_{N-n,N}$. This gives exactly (P12) with $\theta$ as defined, since the complementary angle is $\pi-\theta$. The exterior value in (P11) is always taken for the prescribed $I$.

Multiplying the first line of (P12) by $\theta/\sin\theta$, which is bounded in our range, and using (P11), we obtain
\[
 N d_{\rm out}=4a_*(\theta\cot\theta-1)+O_B(\delta(n)).
\]
With $v=\pi/2$, formula (P10) now gives (P1).


## P.6. Uniform estimates — proved

Put
\[
   f(x,t)=\tfrac13\log\big((x/\pi)\sin(\pi t/x)\big),\qquad
   E_N(n)=S_N(n)-f(N,n),\qquad g(n)=E_{2n}(n).
\]
We use $E_N(n)$ here only for the entropy error. The derivative $2\partial_x f(N,n)$ is the main term in (P1), and $\partial_x^2 f(x,n)=O(x^{-2})$ for $x\ge 2n-2$ and $n$ sufficiently large, by continuity of $\theta\cot\theta$ and its derivative at zero. Thus in the range of (P1)
\[
                  |E_{N+2}(n)-E_N(n)|\le C_B\delta(n)/N .         \tag{P13}
\]
First use this at $(N,n)=(2n,n)$ and then at $(2n+2,n+2)$. Between these steps $E_{2n+2}(n)=E_{2n+2}(n+2)$ by purity and symmetry of the sine. This gives
\[
                 |g(n+2)-g(n)|\le C\delta(n)/n .
\]
Hence $g$ converges along each parity class, with error $O(b(n)^2/L_0(n))$ by summing this bound to infinity, or integrating with the substitution $t=\log n$. The limits agree. Indeed $g(n+1)-g(n)=O(1/n)$ by the first step just used and the slope bound from (24) and concavity on the ring $2n+2$. More explicitly, the last increment before its midpoint is nonnegative and bounded by the average increment from $\lceil(n+1)/2\rceil$ to $n+1$, and the logarithmic chord has derivative $O(1/n)$ in that range. Write $s_*$ for the common limit. We also have
\[
         |g(l)-g(n)|\le C\delta(n)\qquad(n/2\le l\le 2n)           \tag{P14}
\]
by summing over only this range, allowing one parity change.

Now keep $n$ fixed and sum (P13) from $2n$ up to any even $N\le n L_0(n)^B$. This gives
\[
                     E_N(n)=g(n)+O_B(b(n)\delta(n)).
\]
Take $B$ fixed sufficiently large that $B\gamma_1>3$ for (67). For every larger even ring compare with the largest even integer in this range by (67), at cost $O(L_0(n)^{-3})$. The chord logarithms differ by $O(L_0(n)^{-2B})$ there by the sine expansion. Thus the last estimate holds uniformly for all even $N\ge2n$, and for the limiting error $S(n)-\frac13\log n$ by (67). This proves the first two lines of (P2).

For the third line take $l$ with $|l-n|\le n/4$, allowing $l>N/2$. Using purity if necessary and (P14) gives
\[
 S_N(l)-S_N(n)= f(N,l)-f(N,n)+O(b(n)\delta(n)),
\]
since the shorter length at $l$ is in $[n/2,2n]$. By concavity $S_N(n)-S_N(n-1)$ lies between the two secant slopes on the intervals to the left and right of $n$ of length $h=\lceil n\sqrt{b(n)\delta(n)}\rceil$. The second derivative in the length of $f$ is $O(n^{-2})$ throughout these intervals. The error after multiplying by $n$ is $O(h/n+(n/h)b(n)\delta(n))$, which proves (P2). In particular the two limits in the Task have coefficient $1/3$ in the specified order. All estimates for sufficiently large lengths imply the bounded remainder of milestone 2(a) also at smaller lengths by the dimension bound and $2n/\pi\le (N/\pi)\sin(\pi n/N)\le n$.

**Numerical.** See `tests/width.py`, `tests/width_trace.py` and `output/width.txt`, `output/width_trace.txt`. These test the pair perturbation, the strip rotation and Hilbert–Schmidt estimate, the transfer eigenvalue coefficient, the trace-distance comparison, the moment inequality, (P8),(P11) and the signs in the width response on small rings. In developing the tests the derivative of the inhomogeneous row needed the product rule also at the displaced sites. A tentative diagnostic threshold $8/N^2$ for the trace error failed at $(N,n)=(6,4)$, where the measured error times $N^2$ was about $9.65$. We report the errors directly. The estimate (P3) has unspecified constants and no quantitative small-size threshold.

