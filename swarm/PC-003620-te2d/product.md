# Bounded amplitude without a logarithm

**Proved.** The result of [lower.md](lower.md) holds for arbitrary vertex signs. Here we choose signs and modify the polynomial by terms with at least three shifts so that its supremum is small. The modification has small norm between the two Fourier weights. We use the approach of the supplied `wg3-lower2d/bounded_product.md` and `triples.md`. The exceptional angular sets in the three-shift count below use just one power threshold each. We allow the wider range of lags in the *linear* term and use real signs. Sections 1–5 are **proved** and use no computer assistance. Section 6 lists numerical checks.

## 1. Statement and the product

Use the construction and parameters of lower.md, in particular \(L=\log N\ge10^8\). Write \(\mathcal T_F\) for the convolution by the Fourier coefficients of \(F\), with no polarization factor. This operator has norm at most \(\|F\|_\infty\) on every translate of \(\Gamma\) by multiplication on the period cell. The bound follows by testing on finite vectors using orthogonality, then by continuity.

**Lemma P.** For some choice of signs in (2) of lower.md there is a real trigonometric polynomial \(Q\) with the same period such that
\[
 \|Q\|_\infty\le 2\cdot10^6\sqrt N,\qquad
 \sup_{k_0}\|J^{-1/2}\mathcal T_{Q-P}J^{-1/2}\|\le10^{-8}.          \tag{1}
\]
The second bound then holds with \(U_{\rm E}\) as well, by the isometric compression which commutes with these weights.

Let the first \(N\) signs be independent and uniform. Partition \(0,\ldots,N-1\) consecutively into blocks of length \(B=\lceil L^2\rceil\), the last possibly shorter. Discard singleton blocks for purposes of the product. In each remaining block \(a\) define
\[
 H_a(X)=2\!\!\sum_{\substack{j<k\text{ both in }a\\ k-j\ {\rm odd}}}
    g_{k-j}\eta_j\eta_k\cos((v_j+v_k)\cdot X).
\]
The \(g_l\) are the original coefficients in (1) of angles.md. The cosine combines both antipodal terms. All changes of coefficients in (3) of angles.md are thus left in \(P_{\rm out}=P-\sum_a H_a\). Set
\[
 t=10^{-6},\qquad
 U=\frac{\sqrt N}{t}\Im\prod_a(1+\mathrm i t H_a/\sqrt N),\qquad
 Q=P_{\rm out}+U .                                               \tag{2}
\]
The linear term of \(U\) is exactly \(\sum H_a\). Define \(\epsilon_a\) to be the sign of the first even index in block \(a\), and \(F_a=\epsilon_a H_a\). Flipping all even-index signs of that block reverses \(H_a,\epsilon_a\) while fixing \(F_a\) and every other block. This measure-preserving bijection proves that conditional on the entire list of functions \(F_a\), the \(\epsilon_a\)'s are independent uniform signs. We do not condition on \(P_{\rm out}\).

## 2. Amplitude estimates

We prove that each of the following events has probability at least .99.
\[
        \sum_a H_a(X)^2\le N\quad\text{for every }X,\qquad
        \|P_{\rm out}\|_\infty\le2\sqrt N .                       \tag{3}
\]
The first event depends just on the \(F_a\)'s. It implies \(|U|\le(\sqrt N/t)\exp(t^2/2)\) by taking the modulus of each factor, so (3) suffices for the first part of (1).

Use a square mesh of spacing \(\le N^{-3}\) in the square of side \(2\pi/\gamma\) with \(\lceil 2\pi N^3/\gamma\rceil\) intervals per side, giving at most \(N^{12}\) mesh points. Each block has sum of absolute coefficients at most
\[
                2BA(1+\log B)\le L^3
\]
by (2) of angles.md. At fixed \(X\) the sum of the squares has expectation at most \(4N\sum_{1\le l<N} g_l^2\le .18 N\), since distinct sign pairs are orthogonal and \(2\sum_{l=1}^{N-1}g_l^2=A^2-g_N^2\). The terms \(H_a^2\) are independent, take values in \([0,L^6]\), and number at most \(N\). Thus the probability of exceeding \(.9 N\) is at most \(\exp(-N/(2L^{12}))\). Indeed the log moment generating function of a centered random variable in an interval of length \(d\) is at most \(d^2 u^2/8\) at real \(u\). Its second derivative is a tilted variance bounded by \(d^2/4\) by comparison to the midpoint. Add these bounds and optimize exponential Markov for the sum. The gradient of \(\sum H_a^2\) is bounded by \(6NL^6\) as all linear shifts have norm at most 3. Union over the mesh and interpolation give the first event.

At a fixed \(X\), the deterministic terms of \(P_{\rm out}\) are the constant and the repeated pairs, together bounded by 3 in modulus, using (4) of angles.md. The rest is a real symmetric zero-diagonal form \(\eta^T C\eta\) on the first \(N\) signs. There are four lifts of an unordered pair of distinct sign indices. Assign half of the combined real coefficient to each of the two matrix entries. We have
\[
  \|C\|\le10 L,\qquad
  \operatorname{tr}C^2\le 10N(1+\log B)/B\le N/L^{3/2}.           \tag{4}
\]
For the norm use absolute row sums at the two lifts of one vertex, with at most two incident edges per lag at each, and coefficients bounded by \(A/l+.6/N\) for \(l\ge1\). For the trace, Cauchy–Schwarz over each set of four gives at most twice the sum of squares of individual residual edge coefficients. Split those coefficients into the change from \(g_l\) and the original terms outside the blocks, at cost a factor two. All changes together have squared sum at most \(2N^2(.6/N)^2\). For \(1\le l<B\), at most \(2\lceil N/B\rceil l\) original terms of lag \(l\) were left out, counting crossings of the block ends in both semicircles, including their final ends. For \(l\ge B\) use all \(2N\). By \(|g_l|\le A/l\) these two ranges cost at most \(2A^2((N/B+1)(1+\log B)+N/(B-1))\) in squared sum. These bounds give (4).

For \(2|\alpha|\|C\|<1\),
\[
 \mathbb E\exp(\alpha\eta^T C\eta)
 \le\det(I-2\alpha C)^{-1/2}
 \le\exp\!\left(\frac{\alpha^2\operatorname{tr}C^2}
                             {1-2|\alpha|\|C\|}\right).          \tag{5}
\]
Replace one sign at a time by an independent standard real Gaussian. The exponent is affine in that variable conditionally, and \(\cosh z\le\exp(z^2/2)\) by the scalar series. Integrating after diagonalization gives the determinant, and expanding its logarithm gives the bound since \(\operatorname{tr} C=0\) and \(|\operatorname{tr} C^j|\le\|C\|^{j-2}\operatorname{tr} C^2\) for \(j\ge2\). At \(|\alpha|=50L/\sqrt N\) the last exponent is at most \(2600\sqrt L<L\). Thus \(\Pr(|\eta^T C\eta|>\sqrt N)\le2e^{-49L}\). Since the gradient of \(P_{\rm out}\) has norm at most \(100NL\) by the absolute coefficients, the mesh gives the second event of (3).

## 3. Counting triples of shifts

For a fixed odd \(1\le l<B\), put \(q_{j,l}=v_j+v_{j+l}\), \(0\le j<2N\). In this section \(J(z)=1+h^{-2}\big||z|^2-1\big|\) is defined on the whole plane. Uniformly over all \(z\) and all such lags, with \(\eta_*=1/1000\),
\[
 \begin{split}
 \sum_j J(z+q_{j,l})^{-1}&\le1000,\\
 \sum_{i,j,k} J(z+q_{i,l_1}+q_{j,l_2}+q_{k,l_3})^{-1}
                                  &\le N^{2-\eta_*}.             \tag{6}
 \end{split}
\]
An individual lag has ideal shift radius \(2r\cos(lh/2)>1.9\). For \(T\ge1\), the number with \(J\le T\) is at most \(100\sqrt T\). If \(Th^2\ge.01\) use the full \(2N\), otherwise a contributing \(z\) has length at least \(1/2\) and we can use (5) of lower.md. Integrating the count as in (6) there gives the first inequality and a bound \(1000/\sqrt T\) on the sum restricted to \(J\ge T\).

For the second inequality fix \(T=N^{.01}\). The tail \(J\ge T\) in the triple sum costs at most \(4000 N^{2-.005}\) by using the last index alone. For each \(i\) set \(u=z+q_{i,l_1}\), \(a=|u|\). Exclude indices with
\[
                a<N^{-.01}\quad\text{or}\quad |a^2-1|<N^{-.02}.
\]
There are at most \(200N^{.99}\) of them. The second bound follows by the one-lag count with cutoff \(1+N^{-.02}/h^2\). For the first, the ideal shifts lie in a disk of radius \(2N^{-.01}\) and on a circle of radius \(>1\), so their angular distance from any one of them is at most \(2\pi N^{-.01}\) by the chord formula. The excluded contribution is at most \(4\cdot10^5 N^{1.99}\) by the first part of (6) on the third index.

For remaining \(i\), count pairs \((j,k)\) with \(J<T\), called hits. If there is a hit, \(a\le6\). Let \(\omega=\arg u\), and let \(\theta,\phi\) be the half sum and half difference of the two angles \((j+l_2/2)h,(k+l_3/2)h\). Modulo \(2\pi\) each is on the grid of step \(h/2\), and together they determine the pair by addition and subtraction. Put \(X=\cos\phi\). Replacing the last two shifts by vectors of radius 2 at those angles costs at most \(100 L^4/N^2\) per vector by rounding, \(l<B\le2L^2\), and the cosine estimate. Consequently
\[
        |a^2+16X^2+8aX\cos(\theta-\omega)-1|
                            \le 20T/N^2=20 N^{-1.99}.            \tag{7}
\]
Here the length at a hit is \(<2\), and \(2000L^4<T\) by \(L\ge10^8\). By the exclusions, \(|X|\ge .01 N^{-.02}\) since \(16X^2+8a|X|\le64|X|\). At each possible \(\phi\), the cosine interval argument bounds the number of \(\theta\)'s by
\[
            2+100\sqrt{T/(a|X|)}\le 10^4 N^{.02}.                \tag{8}
\]

Define
\[
 \begin{split}
 F(X)&=(1-a^2)/(8aX)-2X/a,\\
 P(X)&=(8a)^2 X^2(1-F^2)
        =-256 X^4+32(a^2+1)X^2-(1-a^2)^2,\\
 Q_1(X)&=(8a)^3 X^5\big((1-F^2)((1-X^2)F''-XF')
                                       +(1-X^2)F(F')^2\big)\\
      &=-3072X^6+832(a^2-1)X^4+
                       (-48a^4-32a^2+80)X^2+(a^2-1)^3.
 \end{split}                                                     \tag{9}
\]
These identities follow by multiplication. Discard the angles satisfying
\[
              |P|\le N^{-.12}\quad\text{or}\quad
              |Q_1|\le N^{-.18}.
\]
There are at most \(1000 N^{.97}\) such grid angles. For a polynomial of degree \(d=2,3\) in \(Y=X^2\) as in (9), the set where its absolute value is \(\le s\) lies in at most \(d\) intervals of radius \(s^{1/d}\) in \(Y\). Otherwise one could choose \(d+1\) points separated by at least \(s^{1/d}\) and interpolate. In the Lagrange interpolation formula their total contribution to the leading coefficient has modulus at most \(d+1\), impossible. On each quarter-circle an interval of length \(v\) in \(Y=\cos^2\phi\) has preimage of length at most \((\pi/2)\sqrt v\). Indeed the difference in \(Y\) for angular separation \(w\) is at least \(\sin^2 w\) by the product formula. These estimates and the grid spacing prove the count. By (8) the number of hits discarded here is at most \(10^7 N^{.99}\) per \(i\).

For the remaining hits \(P>N^{-.12}\). In fact as the cosine in (7) moves to \(F\), the change of \((8aX)^2(1-\cos^2(\theta-\omega))\), replacing the cosine along this segment, is at most \(2000 N^{-1.99}\) by (7) and \(|8aX|\le48\). Thus a lift of \(\theta\) is within
\[
             \rho=100 N^{-1.93}
\]
of one of \(H(\phi)=\omega\pm\arccos F(\cos\phi)\). This follows by bounding the derivative of arccosine on that segment by \(\sqrt2\,|8aX|/\sqrt P\). The lifted angle stays on the same grid. Differentiation gives
\[
           |H''(\phi)|=\frac{|Q_1(X)|}{|X|^2 P(X)^{3/2}}.
\]
The conditions \(|X|\ge .01N^{-.02}\), \(P>N^{-.12}\), \(|Q_1|> N^{-.18}\) define at most 100 intervals, including possible endpoints separately if necessary, by the degrees in (9) on four quarter circles. On each, \(H''\) has constant sign and
\[
           10^{-6}N^{-.18}\le |H''|\le 10^{11}N^{.22}
\]
using \(P\le48^2,\ |Q_1|\le10^6\).

Split each interval into pieces of length at most \(b=N^{-.76}\). On any such piece for either graph, every triangle of hits after lifting has area at most
\[
        2b(10^{11}N^{.22} b^2+\rho)< (h/2)^2/2.
\]
Subtract the tangent line at a point of the piece, preserving area, and use Taylor's inequality for the vertical range. A nondegenerate triangle on this grid has area at least \((h/2)^2/2\) by its integer determinant. Hence the hits are collinear. They have at most one point per vertical line since \(2\rho<h/2\). Subtract their affine line and change sign if necessary. The resulting function has second derivative at least \(\mu=10^{-6}N^{-.18}\). The set on which its modulus is \(\le\rho\) is a union of at most two intervals of length at most \(4\sqrt{\rho/\mu}\) each, by comparing the midpoint to the mean at the ends. The number of hits per piece and graph is at most \(2+8\sqrt{\rho/\mu}\cdot 2N/\pi\le10^6 N^{.125}\), also valid for at most two points. There are at most \(200N^{.76}\) pieces per graph. Thus this part costs at most \(10^9 N^{.885}\) per \(i\). Adding the discarded hits, summing in \(i\), and including the exclusions and the large-\(J\) tail give (6) by \(L\ge10^8\).

## 4. Matrix moments for sums of products

For finite rectangular matrices write \(\operatorname{tr}|A|^{2p}=\operatorname{tr}(A^*A)^p\) at integer \(p\ge1\). Consider
\[
       Y=\sum_{j_1,\ldots,j_m}\epsilon_{1,j_1}\cdots
                     \epsilon_{m,j_m} A_{j_1,\ldots,j_m}
\]
with all signs independent and uniform. For each split \(I\sqcup K=\{1,\ldots,m\}\) form the block matrix \(A_{I,K}\) with block rows indexed by the tuple in \(I\) and columns by the tuple in \(K\). We use
\[
 \mathbb E\operatorname{tr}|Y|^{2p}
     \le(2p)^{mp}\sum_{I,K}\operatorname{tr}|A_{I,K}|^{2p}.       \tag{10}
\]

For completeness first let \(X=\sum_j \epsilon_j A_j\) with Hermitian \(A_j\). Then
\[
        \mathbb E\operatorname{tr} X^{2p}
            \le (2p-1)^p\operatorname{tr}\left(\sum_j A_j^2\right)^p .
\]
For \(p=1\) this is equality. For \(p\ge2\), let \(X_j'\) denote the result of flipping sign \(j\). Write the left side as \(\sum_j\mathbb E\operatorname{tr}\epsilon_j A_j X^{2p-1}\) and replace \(X^{2p-1}\) by \((X^{2p-1}-(X_j')^{2p-1})/2\) by symmetry. Telescoping gives the sum over \(j,\ 0\le q\le2p-2\) of
\(\mathbb E\operatorname{tr} A_j X^q A_j (X_j')^{2p-2-q}\). In eigenbases for these powers the coefficients of the products of scalar powers are squared absolute entries of \(A_j\). Bound the products by the weighted arithmetic mean of the absolute \((2p-2)\)-powers. The two matrices have the same law, so each expectation is bounded by \(\mathbb E\operatorname{tr} A_j^2 X^{2p-2}\). Sum and apply Hölder in the trace and in expectation, dividing out the resulting power \(1-1/p\) of the left side when nonzero. The trace step for \(U,V\ge0\) uses
\(\operatorname{tr} UV\le(\operatorname{tr} U^p)^{1/p}(\operatorname{tr} V^{p/(p-1)})^{1-1/p}\), by scalar Hölder with the squared overlaps of the eigenbases as weights.

For rectangular \(A_j\) apply the Hermitian result to matrices with \(A_j,A_j^*\) off diagonal and zero diagonal blocks. The left trace doubles. The two terms on the right are the power traces of the horizontal and vertical concatenations of the \(A_j\)'s. Condition on all groups except one, and repeat on each concatenation. At each step the next index goes into either the block rows or the block columns, proving (10). Thus if \(\operatorname{rank} A_{I,K}\le N^8\) for all splits, with \(p=\lceil L\rceil\),
\[
  \mathbb E\|Y\|
  \le(2p)^{m/2} 2^{m/(2p)} N^{8/(2p)}
                  \max_{I,K}\|A_{I,K}\|
  \le e^4(4\sqrt L)^m\max_{I,K}\|A_{I,K}\|.                      \tag{11}
\]
Here we used the largest singular value's contribution to the trace on the left and bounded each trace by rank times norm to the \(2p\) on the right.

## 5. Controlling all higher degrees

First take \(k_0=0\) and use the finite-rank weight
\[
              W(p)=\mathbf1_{\{|p|\le N\}} J(p)^{-1/2}
                          \quad(p\in\Gamma).
\]
Condition on the \(F_a\)'s satisfying the first event of (3). Each further degree \(m\) in (2) is odd, \(m\ge3\), with scalar coefficient of modulus \((t/\sqrt N)^{m-1}\) on the elementary symmetric sum of that degree of the \(H_a\)'s. Assign each block independently and uniformly to one of \(m\) classes. Then this symmetric sum equals
\[
  \frac{m^m}{m!}\, \mathbb E_{\rm classes}
               \prod_{j=1}^m\sum_{a\ \text{in class }j}\epsilon_a F_a ,
                                                                    \tag{12}
\]
since a set of \(m\) distinct indices visits all classes with probability \(m!/m^m\). The prefactor is at most \(e^m\) by the exponential series. Use the triangle inequality to bound the expectation for fixed classes, with empty classes giving zero.

Apply (10)–(11) to \(A_{a_1,\ldots,a_m}=W\mathcal T_{\prod F_{a_j}} W\), one index from each class. For a subset \(I\) of the classes let
\[
 {\cal N}(I)^2=
   \left\|\sum_{\mathbf a_I}
      \mathcal T_{\prod_{j\in I}F_{a_j}} W^2
      \mathcal T_{\prod_{j\in I}F_{a_j}}\right\|.
\]
For \(I=\varnothing\) this is at most one. Since the functions are real, \(\mathcal N(I)\) is the norm of the block column with rows \(W\mathcal T_{\prod_{j\in I}F_{a_j}}\). Each \(A_{I,K}\) factors as this column times the adjoint of the corresponding column for \(K\), by commutativity of multiplication. Thus
\[
    \|A_{I,K}\|\le\mathcal N(I)\mathcal N(K),\qquad
    \operatorname{rank} A_{I,K}\le N^8 .                           \tag{13}
\]
The intermediate index in the product has momentum of norm at most \(N+3m\le4N\), with at most \((1+8N/\gamma)^2\le N^8\) choices. These bounded-support statements also justify treating all block matrices as finite matrices.

For any \(d\) classes \(D\subset I\), \(d\ge1\),
\[
                 \mathcal N(I)^2\le (N/d)^d\mathcal N(I\setminus D)^2 .
                                                                    \tag{14}
\]
Indeed, in the positive operator for \(\mathcal N(I)^2\) write the sum over the remaining classes on the inside. Bound this inner operator by its norm times identity. The outer sum is then multiplication, up to that factor, by \(\prod_{j\in D}\sum_{a\text{ in class }j} F_a(X)^2\le(N/d)^d\) pointwise by (3) and arithmetic-geometric mean.

For one and three classes we have better estimates,
\[
 \mathcal N(I)^2\le
 \begin{cases}
 L^5,& |I|=1,\\
 L^{12} N^{2-\eta_*},& |I|=3 .
 \end{cases}                                                       \tag{15}
\]
For a fixed tuple of length \(k=|I|\), expand the product into shifts, keeping multiplicities. By Cauchy–Schwarz with absolute weights at each output, for any vector \(v\),
\[
 \|W\mathcal T_{\prod F_{a_j}}v\|^2\le
 L^{3k}\sum_{\text{shift tuples}}\Big(\prod |g_{l_j}|\Big)
                   \sum_z\frac{|v(z)|^2}{J(z+\sum q_j)}.
\]
Here \(L^3\) bounds the absolute coefficients per factor including both signs of a frequency. For each fixed class every shift label of a given lag occurs at most once among its blocks, since the two signs are represented by antipodal starting vertices. Sum the bound over tuples and enlarge to all possible shift lists at those lags. Use (6) and \(\sum_{1\le l<B}|g_l|\le L\), obtaining (15).

For both parts of a split nonempty retain one class on each side in (15). For an empty part retain three on the other side. Use (14) for the rest. If the two numbers removed add up to \(n\), then their product of self-powers is at least \((n/2)^n\) by convexity, with \(0^0=1\). Therefore a bound on the maximum in (11) is
\[
 L^5 (2N/(m-2))^{(m-2)/2}
   +L^6 N^{1-\eta_*/2}(2N/(m-3))^{(m-3)/2},
\]
with a power of exponent zero read as one. The saving in the last term is the reason for the triple count.

Combining (11)–(15) including the coefficient of each degree, writing \(u=12t\sqrt L\), gives
\[
 \begin{split}
 \mathbb E_\epsilon\|W\mathcal T_{Q-P}W\|
 &\le e^4 L^6 t^{-1} N^{-\eta_*/2}(u^2+u^3)
                       \sum_{n\ge0}u^n(2/n)^{n/2}\\
 &\le e^4 L^6 t^{-1} N^{-\eta_*/2}(u^2+u^3)
                       \sqrt2 \exp(2u^2)
       \le N^{-\eta_*/4}.                                         \tag{16}
 \end{split}
\]
For the first term, the actual factor \(N^{-1/2}\) has been increased to \(N^{-\eta_*/2}\). The scalar series bound uses \(n!\le n^n\) and Cauchy–Schwarz with \(\sum 2^{-n}=2\). For the last inequality \(2u^2=288\cdot10^{-12}L\), the other prefactors outside the power of \(N\) are bounded by \(L^{20}\), and \(20\log L<.0001 L\) in the indicated range.

The conditional probability of error \(>10^{-9}\) is thus below .01 by Markov. Integrate over the first event of (3) and use a union bound with the second event of (3). We get signs satisfying both amplitude estimates and \(\|W\mathcal T_{Q-P}W\|\le10^{-9}\). One may take the first sign list satisfying these three inequalities in any fixed ordering.

Finally \(\|P\|_\infty\le10NL\) by the list in lower.md and \(\|Q\|_\infty\le2\cdot10^6\sqrt N\) by (2)–(3). Removing the cutoff at \(|p|=N\) in both outside weights costs at most \(200L/N\) by \(\|\mathcal T_{Q-P}\|\le 20NL\) and \(J^{-1/2}\le 5/N^2\) on the omitted set. Taking \(k_0\in[0,\gamma)^2\) changes no convolution entries and satisfies
\[
 |J(p+k_0)-J(p)|\le (2|p||k_0|+|k_0|^2)/h^2
                    \le10^{-10}(1+|p|)\le J(p)/2 .
\]
Changing both weights therefore costs a factor at most 2. This gives (1).

## 6. Tests

**Numerical.** [product_tests.py](scripts/product_tests.py) verifies the splitting of the ordered lags, the real-sign laws, moment estimates and conditional symmetry on every sign vector of small examples, together with sublevel and exponent checks ([output](output/product_tests.txt)). The two supplied seed diagnostics [bounded_product.py](scripts/bounded_product.py) and [triple_count.py](scripts/triple_count.py) verify the identities for the moments, block matrices, partitions, angular polynomials and area bounds and test finite shift sums ([output](output/bounded_product.txt), [output](output/triple_count.txt)). The peak sampled triple count divided by \(N^2\) exceeds 2 at \(N=17\), so the power bound in (6) should not be used down to small \(N\). At \(N=5\) in a first diagnostic the two angular junction neighborhoods themselves overlapped, making the six-entry local list test inapplicable. The disjoint tests start at \(N=9\).

