# Removing the logarithm by a bounded product

**Proved, computer assisted through the polygon estimate.** For every
\[
 0<\delta\le \exp(-56)
 \qquad\text{we have}\qquad
                  W_2(\delta)\ \ge\ 1.35\cdot10^{-4}\delta^{4/3}.         \tag{B1}
\]
This attains the conjectured exponent on the lower side. The constant can be raised to \(.0176\) if \(0<\delta\le e^{-18000}\) and to \(.033\) if \(0<\delta\le e^{-10^8}\). The construction changes the physical polynomial in [polygon.md](polygon.md). When \(\ell=\log(1/\delta)\) is large enough we use the product below and the spectral estimate from §§2–5 of [polygon.md](polygon.md), which holds for **every** list of vertex phases. For the remaining range (P1) and (P16) already give (B1). The product argument here is analytic, including the [three-shift estimate](triples.md). The computer-assisted part is confined to the two integer checks in the polygon proof.

The point of the modification is to control the maximum over a large physical cell without paying for the number of samples. Divide one semicircle of vertices into consecutive blocks. In a block, every retained pair connects an even index to an odd one. Flipping all even signs there reverses the entire sum, so a single product using the block sums enjoys independent sign symmetry. Its imaginary part retains the desired linear term. The extra terms contain factors from at least three different blocks. We show that their action, weighted by distance to the energy circle, is small. This requires a bound uniform over all the degrees of the extra terms. At the smallest contrasts we also average the product over its scale to improve the amplitude constant.

## 1. Constants and objective (proved)

Use the notation of [polygon.md](polygon.md) for a general \(N\equiv1\bmod4\) with
\[
 L=\log N\ge600,\qquad h=\pi/N,\qquad M=N^{1/3},
 \qquad \gamma=10^{-6}h^2,\qquad \Gamma=\gamma\mathbb Z^2 .
\]
This replaces the choice of \(N\) in §1 of that file. Keep exactly the same rounded polygon, coefficients \(g_l\) and fourth-root phases \(\eta_{j+N}=\overline{\eta_j}\). Let \(P\) be (P3) there. The conclusion of that proof before (P1) is the following weighted bound, uniformly in the fundamental square \(k\in[0,\gamma)^2\) and \(-.003\le E\le.017\),
\[
 \left\|J^{-1/2}(d-E+\mathcal T_P)J^{-1/2}z\right\|
       \ge10^{-5}\|z\| .                                \tag{B2}
\]
Here \(p\in k+\Gamma,\ d(p)=(|p|^2-1)/h^2,\ J(p)=1+|d(p)|\), and \(\mathcal T_F\) denotes convolution by the Fourier coefficients of a periodic polynomial \(F\). For a finite vector, orthogonality of characters gives \(\|\mathcal T_F\|\le\|F\|_\infty\) by multiplication on the physical square, hence the same bound on the whole space. Products of polynomials give products of convolution operators.

We construct phases and a real trigonometric polynomial \(Q\) on the same cell such that
\[
 \|Q\|_\infty\le C_0\sqrt N,\qquad
 \sup_k\|J^{-1/2}\mathcal T_{Q-P}J^{-1/2}\|
                  \le10^{-8}.                           \tag{B3}
\]
The following table gives parameters and the resulting constants. Use any row for which the lower bound on \(L\) holds. The parameter \(T_0\) controls the size of the factors in the product. The last column is used in the contrast choice in §5.1 and satisfies \(K>C_0\pi^2\).

| lower bound on \(L\) | \(T_0\) | \(C_0\) | \(K\) |
|---|---|---|---|
| \(600\) | \(.02\) | \(15.5\) | \(155\) |
| \(1000\) | \(.125\) | \(2.8\) | \(28\) |
| \(12000\) | \(1\) | \(.615\) | \(6.1\) |
| \(6\cdot10^7\) | \(64\) | \(.3795\) | \(3.75\) |

## 2. A matrix moment estimate (proved)

We give details to specify precisely the dimension dependence. For a complex rectangular matrix write \(\operatorname{tr}|B|^{2p}=\operatorname{tr}(B^*B)^p\), \(p\) a positive integer. For a sum \(X=\sum_j\sigma_j A_j\) of Hermitian matrices with independent uniform signs,
\[
 \mathbb E\operatorname{tr} X^{2p}
       \le(2p-1)^p\operatorname{tr}\left(\sum_j A_j^2\right)^p .
\]
For \(p=1\) this is immediate. For \(p\ge2\), flip sign \(j\) to get \(X_j'\). In \(\sum_j\mathbb E\operatorname{tr} \sigma_j A_j X^{2p-1}\) replace \(X^{2p-1}\) by \((X^{2p-1}-(X_j')^{2p-1})/2\), using symmetry of the signs. Telescoping, with \(X-X_j'=2\sigma_j A_j\), gives the sum of
\(\mathbb E\operatorname{tr} A_j X^q A_j(X_j')^{2p-2-q}\) over \(j\) and \(0\le q\le2p-2\). In eigenbases of the two powers, bound the product of the two scalar powers by the weighted arithmetic mean of the absolute \((2p-2)\)-powers with weights \(q/(2p-2)\) and its complement. The coefficients in this sum are squares of moduli of the entries of \(A_j\) between the two bases. Since \(X,X_j'\) have the same law, the result for each term is at most \(\mathbb E\operatorname{tr} A_j^2 X^{2p-2}\). Sum and apply scalar Hölder to the trace in the two eigenbases and to expectation. For positive \(U,V\), the bound used is \(\operatorname{tr} UV\le(\operatorname{tr} U^p)^{1/p}(\operatorname{tr} V^{p/(p-1)})^{1-1/p}\), by scalar Hölder with weights the squared overlaps of their eigenbases. Dividing out the resulting power of the left hand side proves the inequality.

Apply this to the Hermitian dilations with \(A_j\) and \(A_j^*\) off the diagonal for arbitrary rectangular \(A_j\). The left trace doubles, while the two right traces are the \(2p\) traces of the horizontal and vertical concatenations of all \(A_j\). For \(m\) separate groups of independent signs, consider
\[
   Y=\sum_{j_1,\ldots,j_m}\sigma_{1,j_1}\cdots\sigma_{m,j_m}
                                      A_{j_1,\ldots,j_m}.
\]
Condition on all groups but one and then iterate the rectangular inequality on each resulting concatenation. This gives
\[
 \mathbb E\operatorname{tr}|Y|^{2p}
       \le(2p)^{mp}\sum_{U\sqcup V=\{1,\ldots,m\}}
                \operatorname{tr}|A_{U,V}|^{2p}.                 \tag{B4}
\]
The matrix \(A_{U,V}\) has block rows indexed by the tuple in \(U\), block columns by the tuple in \(V\), with the original coefficient matrices as blocks. This describes the induction since each new concatenation puts that group on one side or the other. If all such matrices have rank at most \(r_0\), it follows that
\[
 \mathbb E\|Y\|\le(2p)^{m/2}2^{m/(2p)}r_0^{1/(2p)}
                             \max_{U,V}\|A_{U,V}\| .              \tag{B5}
\]
## 3. Blocks of consecutive vertices (proved)

Use the independent phases on \(0,\ldots,N-1\) from [polygon.md](polygon.md), each \(\eta_j=\sigma_j r_j\) uniform on the fourth roots of unity. The paired form of (P3) is
\[
 P(X)=g_N+\sum_{\substack{1\le l<N\\l\ \mathrm{odd}}}
       \sum_{j=0}^{N-1}
       2g_l\Re\big(\eta_j\eta_{j+l} e^{\mathrm i q_{j,l}\cdot X}\big),
                  \qquad q_{j,l}=v_j+v_{j+l}.                  \tag{B6}
\]
In this formula both the phase and the vertex at \(j+l\) use the antipodal convention if \(j+l\ge N\). As in the calculation of \(\operatorname{tr}B^2\) there, the sign pairs in this sum are distinct.

Divide these \(N\) indices into consecutive blocks of length
\[
                        B=\lceil L^2\rceil,
\]
allowing a last shorter block. Here \(B\) denotes length, not a matrix. In a block \(a\) let \(H_a\) be the sum in (B6) over pairs with **both** \(j,j+l\) in the block, without wrapping. Discard blocks of size one from the list of \(H_a\)'s. Denote by \(P_{\rm out}\) all the other nonconstant terms together. We leave this part unchanged.

### 3.1 Terms outside the blocks

With probability at least .99 we have
\[
           |g_N|+\|P_{\rm out}\|_\infty
                  \le 3.02\sqrt{2.001\log L/L}\sqrt N.           \tag{B7}
\]
Indeed, at a fixed \(X\), condition on the \(r_j\)'s. We have a zero-diagonal real quadratic form of the signs. For a fixed lag \(l<B\) at most \(\lceil N/B\rceil l\) terms of the full sum are in this part, by counting crossings of block ends, including the final end. For \(l\ge B\) use \(N\). Thus by \(|g_l|\le A/l\) and \(\lceil N/B\rceil\le 1.001N/B\), the squared Frobenius norm of the matrix is bounded above by
\[
        \frac{2A^2N}{B}
            \left(1.001(1+(\log B)/2)+B/(B-1)\right)
                      \le .15(\log B) N/B .
\]
Its operator norm is at most \(2A(1+L)\le L\) by absolute row sums. In (P3a) take \(|a|=9\sqrt{LB/(N\log B)}\). We have \(2|a|L<.0001\) and the log moment is at most \(.16 a^2(\log B)N/B\). At threshold \(3\sqrt{NL\log B/B}\), exponential Markov for both signs gives a failure probability bounded by \(2e^{-14L}\) since \(27-81\cdot.16>14\). Use the mesh of spacing at most \(N^{-3}\) with at most \(N^{12}\) points as in the trace estimate before (P4). The gradient of this polynomial is bounded by \(10 NL\) by summing absolute coefficients. A union bound, interpolation, \(g_N=A/N\), and \(\log B\le2.001\log L\) prove (B7).

### 3.2 A simultaneous bound on the pointwise sum of squares

In each block \(a\) let \(\epsilon_a\) be the sign \(\sigma_j\) at its first even index, and put \(F_a=\epsilon_a H_a\). Conditional on the functions \(F_a\), the \(\epsilon_a\)'s are independent uniform signs. Indeed in one block flip all the signs at even indices. Each of its terms has odd lag, so this flips \(H_a\). The operation toggles just that \(\epsilon_a\) while preserving all the \(F_a\). It preserves the probability measure. There is no conditioning on \(P_{\rm out}\).

Put \(S_B=.0901N\). We have with probability at least .99
\[
                 \sup_X \sum_a F_a(X)^2\le S_B.                 \tag{B8}
\]
For fixed \(X\) the sum has expectation at most \(A^2 N=.09N\). Indeed \(F_a^2=H_a^2\), and in \(H_a^2\) all terms between different edges average to zero by distinctness of the sign pairs. For each edge the remaining expectation is \(2g_l^2\) by the fourth roots, so the claim follows by \(2\sum_{1\le l<N,\ l\ \mathrm{odd}}g_l^2=A^2-g_N^2\).

The \(H_a\)'s are independent. The sum of absolute Fourier coefficients in one block, retaining all multiplicities, is at most
\[
              2B A(1+(\log B)/2)\le .4B\log B
\]
since \(\log B>12\). Each \(H_a^2\) thus has range of length at most \(B^3\). There are at most \(2N/B\) blocks. The bounded difference estimate following (P3a), at excess \(.00005N\), gives failure probability \(\le\exp(-2.5\cdot10^{-9}N/B^5)\). The gradient of the sum of squares has norm at most \(12 NB^2\) by the coefficient bound and the frequencies of length at most 3. On the same mesh as in (B7) interpolation costs at most \(24 B^2/N^2<.00005N\). We have \(2.5\cdot10^{-9}N/B^5\ge14L\) by \(L\ge600\) and \(B\le2 L^2\), proving (B8).

## 4. The product and its higher terms (proved)

At a parameter \(t>0\) let
\[
       U_t(X)=\frac{\sqrt{S_B}}{t}
             \Im\prod_a\left(1+\mathrm i t H_a(X)/\sqrt{S_B}\right).
\]
For \(T_0\le1\) use \(U=U_{T_0}\). For \(T_0=64\) use the average \(U\) specified below. In either case let
\(Q=g_N+P_{\rm out}+U\).
For the first three rows of the table, on (B8), \(|U_{T_0}|\le\sqrt{S_B} e^{T_0^2/2}/T_0\) by multiplying the moduli. Adding (B7) gives the first bound of (B3), by evaluation at the lower end of each range and monotonicity of \(\log L/L\).

**Averaging for the last row.** Use this paragraph only when \(T_0=64\). Define
\[
  g(y)=(1-2|y|)_+,\qquad
  j(y)=3\int_{\mathbb R} g(v)g(v-y)\,dv,\qquad
  U=\frac{\int_0^{T_0} j(t/T_0)e^{-t^2/2}U_t\,dt}
            {\int_0^{T_0} j(t/T_0)e^{-t^2/2}\,dt}.
\]
The apparent singularity in \(U_t\) at 0 is removable, and the average is a finite trigonometric polynomial. The even function \(j\) vanishes off \([-1,1]\), and \(0\le j\le j(0)=1\). Also \(j(y)\ge1-6y^2\) since \(1-j(y)\) is \(3/2\) times the squared \(L^2\) translation difference of \(g\) and \(\int |g'|^2=4\). Thus the denominator is at least \(\sqrt{\pi/2}(1-6/T_0^2)\) by integration against the Gaussian on the positive half-line.

Write \(h_a=H_a(X)/\sqrt{S_B},\ u=\sum h_a^2,\ r=\sum h_a\) locally. We have \(u\le1\) on (B8), and \(\max_a|h_a|\le e^{-80}\) from the block coefficient bound. For \(0<t\le64\),
\[
 e^{-t^2/2}\left|\prod_a(1+\mathrm i t h_a)
                    -\exp(\mathrm i t r+t^2u/2)\right|
         \le 2t^3\max_a|h_a|.
\]
Use the power series of the logarithm, since \(t|h_a|<1/2\), and integrate the derivative of the exponential along the segment between the exponents. The real parts on this segment are at most \(t^2/2\). Therefore the numerator divided by \(\sqrt{S_B}\) differs by less than \(10^{-20}\) from
\[
        \int_0^{T_0} j(t/T_0)e^{-(1-u)t^2/2}\sin(t r)\,\frac{dt}{t}.
\]
This expression has modulus at most \(\pi/2\). Indeed for \(u=1\) it is an odd function of \(r\), with derivative
\[
 \int_0^{T_0} j(t/T_0)\cos(t r)\,dt
     =\frac{3T_0}{2}\left|\int_{\mathbb R}g(v)e^{\mathrm i T_0rv}\,dv\right|^2 .
\]
This is nonnegative with integral \(\pi\) on the line by Plancherel, since \(\int g^2=1/3\). For \(u<1\), average the formula at \(u=1\) with \(r\) translated by a centered Gaussian of variance \(1-u\). The characteristic function follows by differentiation under the integral and integration by parts, and the exchange of integrals uses \(|\sin(ty)|/t\le |y|\). This proves the bound. Consequently
\[
 \|U\|_\infty/\sqrt N
       \le \sqrt{.0901}\,\frac{\pi/2+10^{-20}}{\sqrt{\pi/2}(1-6/64^2)} .
\]
Adding (B7) gives at most \(.3795\) in the same normalization at \(L\ge 6\cdot10^7\). This proves the remaining amplitude bound.

**Error in the weighted operator.** Work first at \(k=0\), with
\[
    W(p)=\mathbf1_{\{|p|\le N\}}/\sqrt{J(p)},\qquad p\in\Gamma .
\]
Conditional on any functions \(F_a\) satisfying (B8), we prove
\[
        \mathbb E_\epsilon\left\|W\mathcal T_{U-\sum_a H_a}W\right\|
                          \le 10^{-10}.                           \tag{B9}
\]
The expansion of \(U\) gives the desired linear term \(\sum_a H_a\) exactly. Each further degree \(m\) is odd and at least 3. The term of degree \(m\) is the elementary symmetric sum of the \(H_a=\epsilon_a F_a\) of that degree, times a coefficient of modulus at most \((T_0/\sqrt{S_B})^{m-1}\), also for the average.

Fix \(m\) and assign each block independently and uniformly to one of \(m\) classes. The symmetric sum equals
\[
       \frac{m^m}{m!}\ \mathbb E_{\rm classes}
                  \prod_{j=1}^m \sum_{a\text{ in class }j}\epsilon_a F_a ,
                                                               \tag{B10}
\]
since a given set of \(m\) indices hits all classes with probability \(m!/m^m\). The prefactor is at most \(e^m\) by the exponential series. Use the triangle inequality to fix the classes, with an empty class giving zero. We have \(m\le N\). In (B4)–(B5) the matrix coefficients are now
\[
                 A_{a_1,\ldots,a_m}=W\mathcal T_{\prod_j F_{a_j}} W .
\]
In the following calculation \(U,V\) refer to subsets of class numbers.

### 4.1 All ways of grouping rows and columns

For any subset \(U\) of the class numbers define
\[
 \mathcal N(U)^2=
 \left\|\sum_{\mathbf a_U}
     \mathcal T_{\prod_{j\in U} F_{a_j}}\,
       W^2\,\mathcal T_{\prod_{j\in U} F_{a_j}}\right\|.
\]
All functions are real, so this is the squared norm of the block column with blocks \(W\mathcal T_{\prod F_{a_j}}\). For \(U=\varnothing\), \(\mathcal N(U)\le1\). Every \(A_{U,V}\) in (B4) factors as this block column times the adjoint of the corresponding column for \(V\), by commutativity of multiplication. In particular
\[
     \|A_{U,V}\|\le\mathcal N(U)\mathcal N(V),\qquad
                    \operatorname{rank} A_{U,V}\le N^{10}.       \tag{B11}
\]
For the rank, the intermediate momentum in this product must have modulus at most \(N+3m\le4N\), since each shift in an \(F_a\) has length at most 3. There are at most \((1+8N/\gamma)^2\le N^{10}\) such lattice points. This rank bound avoids a dimension penalty growing with the degree.

Here is a bound for simultaneously removing any \(t\ge1\) classes in a set \(D\subset U\), with \(t=|D|\)
\[
             \mathcal N(U)^2\le (S_B/t)^t\mathcal N(U\setminus D)^2 .
                                                               \tag{B12}
\]
To see this, write \(\mathcal S\) for the positive operator defining \(\mathcal N(U\setminus D)^2\). The sum defining \(\mathcal N(U)^2\) is
\(\sum_{\mathbf a_D}\mathcal T_{\prod_{j\in D}F_{a_j}}\,\mathcal S\,
                 \mathcal T_{\prod_{j\in D}F_{a_j}}\).
Bound \(\mathcal S\) from above by its norm times the identity. The remaining operator is multiplication in physical space by
\[
                \prod_{j\in D}\sum_{a\text{ in class }j} F_a(X)^2
                              \ \le\ (S_B/t)^t
\]
by the arithmetic-geometric mean inequality at each \(X\) and (B8). This is why a bound on the pointwise sum suffices.

For one or three retained classes we claim that
\[
 \mathcal N(U)^2\le
 \begin{cases}
 1000 D_B,& |U|=1,\\
 10^{12} L^4 D_B^3 N^2 M^{-1},& |U|=3 ,
 \end{cases}
       \qquad D_B=.08 B(\log B)^2 .                           \tag{B13}
\]
Here is a proof that allows coincidences of frequencies. Each \(F_a\) has a shift list with absolute sum at most \(.4B\log B\). A shift of lag \(l\) has coefficient of modulus \(|g_l|\). For a tuple of \(r'=|U|\) indices, expand the product in the list with all multiplicities. By Cauchy–Schwarz at a fixed output momentum, with absolute weights, for any vector \(v\),
\[
 \left\|W\mathcal T_{\prod F_{a_j}}v\right\|^2
 \le (.4B\log B)^{r'}\!\sum_{\text{shift tuples}}\!
       \left(\prod_j |g_{l_j}|\right)\!
           \sum_z \frac{|v(z)|^2}{J(z+q_1+\cdots+q_{r'})}.
\]
For each class each possible shift label \((j,l)\) occurs at most once among the lists. Both directions of an opposite pair of frequencies are covered by the \(2N\) choices of \(j\). Sum over all class tuples, enlarge to all shift tuples at the given lags, and apply (T1) of [triples.md](triples.md), since \(l_j<B\le2L^3\). The remaining sum over each odd lag costs at most \(A(1+(\log B)/2)\le .2\log B\). This proves (B13).

For a split \(U,V\) with both parts nonempty retain one class in each, using (B12) on the rest. With an empty part retain three classes in the other part. If \(a,b\) classes are removed on the two sides with \(a+b=m-k\), use \(a^a b^b\ge((m-k)/2)^{m-k}\) by convexity, with \(0^0=1\). Thus
\[
 \begin{split}
 \|A_{U,V}\| &\le 1000 D_B (2S_B/(m-2))^{(m-2)/2}
                                            &&(U,V\ne\varnothing),\\
 \|A_{U,V}\| &\le 10^6 L^2 D_B^{3/2} N M^{-1/2}
                 (2S_B/(m-3))^{(m-3)/2}       &&(\text{one part empty}).
 \end{split}                                                     \tag{B14}
\]
An empty product is interpreted as 1. The saving in the second line uses three shifts. A uniform single-shift estimate alone would give too large an error here.

### 4.2 Summing over the degrees

In (B5) denote the moment factor, including the rank bound, by
\[
      Z(p,m)=N^{5/p}\big(\sqrt{2p}\,2^{1/(2p)}\big)^m .
\]
For \(k=2,3\), \(m\ge3\) we have
\[
         (m-k)^{-(m-k)/2}\le e^{k/2}m^{k/2} m^{-m/2}
                     \le 30\cdot 1.25^m m^{-m/2}.
\]
For the first inequality use \((1+k/(m-k))^{m-k}\le e^k\) or the empty-product convention at \(m=k\). For the second, \(m^{3/2}/1.25^m<5\) by maximizing over real \(m>0\).

Using (B14) multiplied by \((T_0/\sqrt{S_B})^{m-1}\), and (B10), we bound the expected norm of the contribution of degree \(m\) by
\[
        10^7 L^{6.5} N^{-1/6}
             Z(p,m)\,T_0^{m-1}
                  \left(\frac{1.25\sqrt2 e}{\sqrt m}\right)^m .
                                                               \tag{B15}
\]
Indeed the factor before the moment and partition estimates, apart from \(T_0^{m-1}\) and \((2/(m-k))^{(m-k)/2}\), is
\(10^6 L^2 D_B^{3/2} N M^{-1/2}/S_B\)
for the split with one empty part. In the case of nonempty parts it is \(1000 D_B/\sqrt{S_B}\). Both are at most
\[
     3\cdot10^5 L^2 B^{3/2}(\log B)^3 N^{-1/6}
                  \le (10^7/30)L^{6.5} N^{-1/6}
\]
since \(S_B\ge.09N,\ M=N^{1/3},\ B^{3/2}\le1.01L^3,\ \log B\le\sqrt L\).

Take \(p=\lceil10L/m\rceil\) at \(m\le L\), \(p=10\) otherwise. Then
\[
   N^{5/p}\le e^{m/2},\qquad
    \sqrt{2p}\,2^{1/(2p)}\le 5\max(1,\sqrt{L/m}).
\]
Combining \(Z(p,m)\), \(T_0^m\) and the last power in (B15) gives at most
\((40 T_0\sqrt L/m)^m\le\exp(15 T_0\sqrt L)\)
for \(m\le L\), by maximizing over \(m>0\). For \(m>L\) we get
\((40T_0/\sqrt m)^m\le2^{-m}\)
by the table. Thus the sum over degrees is at most
\[
             (2\cdot10^7/T_0)L^{7.5}\exp(-L/6+15T_0\sqrt L)
                           \le10^{-10}.
\]
Its logarithm is less than \(-23.9,-36,-269,-10^6\), respectively, at the four left endpoints in the table. It is decreasing thereafter on each row since \(7.5/L+7.5 T_0/\sqrt L<1/6\) at those endpoints. This proves (B9).

## 5. Simultaneous choice, all fibers and the width (proved)

Set the norm in (B9) to zero on failure of (B8). Its expectation is at most \(10^{-10}\) by conditioning on the functions \(F_a\). Thus with probability at least .9 it is at most \(10^{-9}\). By a union bound with (B7) and (B8) there are phases with both amplitude estimates and
\[
                       \|W\mathcal T_{Q-P}W\|\le10^{-9}.
\]
The construction is a finite choice. One may take the lexicographically first successful phase list using the displayed supremum and finite-matrix tests.

For all phases, summing coefficients gives \(\|P\|_\infty\le 4NL\), and we have proved \(\|Q\|_\infty\le 15.5\sqrt N\) for the chosen phases. Thus \(\|Q-P\|_\infty\le5NL\). At \(k=0\), removing the cutoff \(|p|\le N\) in the two weights increases the norm bound by at most \(100 L/N\), since on omitted momenta \(J^{-1/2}\le h/\sqrt{N^2-1}<5/N^2\). On replacing \(p\in\Gamma\) by \(p+k\) with \(k\in[0,\gamma)^2\), the convolution matrix does not change. The new weight satisfies \(J(p+k)\ge J(p)/2\). Indeed
\[
             |J(p+k)-J(p)|
                \le (2|p||k|+|k|^2)/h^2\le10^{-5}(1+|p|),
\]
and \(J(p)\ge1\) for \(|p|\le2\), \(J(p)\ge |p|\) for \(|p|>2\). Multiplying the two sides of the matrix by diagonal weight ratios gives the second bound of (B3) since \(2(10^{-9}+100L/N)<10^{-8}\).

### 5.1 Choice of the medium

For \(\ell=\log(1/\delta)\ge56\), set
\[
 K(\ell)=
 \begin{cases}
    8\sqrt\ell, &56\le\ell<76,\\
    7.8\sqrt\ell, &76\le\ell<900,\\
    155, &900\le\ell<1500,\\
    28, &1500\le\ell<18000,\\
    6.1, &18000\le\ell<10^8,\\
    3.75,&\ell\ge10^8 .
 \end{cases}
\]
Let \(N_0=(K(\ell)/\delta)^{2/3}\) and let \(N\) be the least integer at least \(N_0\) congruent to 1 modulo 4. Thus \(N\le1.00001N_0\). In the first two cases use \(V=-h^2P/\delta\) as in §6 of [polygon.md](polygon.md) for \(56\le\ell<76\), and with (P4) for \(76\le\ell<900\). In each of the last four cases the corresponding row of the table of §1 applies since \(L\ge 2\ell/3\). Use \(V=-h^2Q/\delta\) with the simultaneous phase choice above. The table gives \(\|V\|_\infty\le1\) since \(C_0\pi^2<K(\ell)\). The weighted estimate (B3) preserves a positive lower bound in (B2), uniformly throughout the same \(E\)-interval.

When \(56\le\ell<76\), (P16) gives \(w\ge .01599h^2\ge .0098\ell^{-2/3}\delta^{4/3}\), sufficient for (B1). For \(\ell\ge76\), the argument of §5.2 of [polygon.md](polygon.md) gives a gap containing 1 with relative width at least
\[
        .01999 h^2\ge\frac{.01999\pi^2\delta^{4/3}}{1.00001^2 K(\ell)^{4/3}}
          \ge \delta^{4/3}\max\{1.35\cdot10^{-4},.0127\ell^{-2/3}\},
\]
since \(K(\ell)\le\min(234,7.8\sqrt\ell)\). For \(\ell\ge18000\) this is at least \(.0176\delta^{4/3}\) by \(K\le6.1\), and for \(\ell\ge10^8\) it is at least \(.033\delta^{4/3}\) by \(K=3.75\). This proves (B1) and gives the stronger lower bounds with a single medium at each contrast. The square has side
\[
        10^6(N/\pi)^2\sqrt{\lambda_{\rm mid}}
   \quad\text{in wavelengths},\qquad
 \frac1{\sqrt{1+\delta}}\le \sqrt{\lambda_{\rm mid}}\le
                                  \frac1{\sqrt{1-\delta}} .
\]
This is a genuinely coupled medium independently of any separable upper bound. For \(P\) it was shown in [polygon.md](polygon.md). In (B3) test an individual matrix entry at \(k=0\), between \(p=v_j\) and \(p'=-v_{j+1}\). At both points \(J<1.3\) by rounding. Thus the corresponding Fourier coefficient changed by at most \(1.3\cdot10^{-8}\) from \(P\), where it had modulus \(g_1\ge .6/\pi\) and was distinct from every other frequency by §1 of [polygon.md](polygon.md). These surviving frequencies are on more than two lines through the origin.

**Numerical.** [parity.py](scripts/parity.py) tests the fourth-root and parity identities, concentration, the averaging function and the estimates for its integral, and the table of constants including the degree summation. See [output](output/parity.txt). [bounded_product.py](scripts/bounded_product.py) checks the rectangular moment inequalities on all signs of small arrays, the factorization and shift bounds, the rank estimate on a finite torus, the product identity and averaging over all partitions in a small case. See [output](output/bounded_product.txt). [refinement.py](scripts/refinement.py) and [power.py](scripts/power.py) include earlier tests of a version that used multiple products on dyadic lag intervals. See [the first output](output/refinement.txt) and [the new checks](output/power.txt). Intermediate estimates including the change to \(M=N^{1/3}\) are tested in [third.py](scripts/third.py), with [output](output/third.txt).
