# Fourth power for Maxwell media with bounded Fourier support

**Theorem 18 (proved).** In the 3D Maxwell problem of [NOTES.md](NOTES.md), suppose there are at most \(N\) nonconstant pairs of Fourier modes of the permittivity. Put
\[
                    K=10^{20}(2N+1)^{100},\qquad G=K^{10^8}.
\]
For \(0<\delta\le1/2\) the relative width satisfies
\[
                            w\le G^{10}\delta^4.                  \tag{H1}
\]
In particular it is \(o(\delta^2)\) at fixed \(N\), uniformly in the period cell, without separation of the frequencies from one another or from zero. This complements the higher-order scalar result of Theorem 2. The exponent 4 is an upper bound here. We do not have a matching lower bound on this class.

**Idea.** A spectral projection below a gap must change by a definite amount on an angular patch as the momentum moves radially. A nearly conserved matrix that tests just this patch gives an upper bound on that change. For the upper bound we first prove a trace norm estimate on the motion of spectral projections of a quadratic pencil. Its proof uses a unitary rational function, whose divided-difference kernel has small rank. We then correct the patch cutoff by successive commutators. Some generators of these commutators can grow without bound as the frequencies approach each other. The corrected observable itself stays bounded through order three, using a particular ordering of the operations and the fact that the first-order electric perturbation is scalar at zero transfer. All assertions in H.1–H.6 are **proved**.

## H.1. Integrated spectral flux

Let \(H(x)=H_0+xH_1+x^2 H_2\) be an \(n\times n\) Hermitian matrix on a compact real interval \(I\), with no spectrum in \((-t,t)\), \(t>0\). Let \(P(x)={\bf1}_{(-\infty,0)}(H(x))\). For any continuous matrix \(X(x)\) of the same size we have
\[
        \int_I |\operatorname{tr} X(x) P'(x)|\,dx
             \le \frac{512 n}{t}\sup_{x\in I}\|[X(x),H(x)]\| .       \tag{H2}
\]
Here and below \(\|\cdot\|\) is operator norm and \(\|\cdot\|_1\) is trace norm. Neither a bound on \(H_i\) nor definiteness of the velocity is required.

For \(a>0\) let \(R(x)=(H(x)-ia)^{-1}\), \(S(x)=I_n+2ia R(x)\). This matrix \(S\) is unitary. On \(I\times I\) consider the continuous kernel
\[
 K_a(x,y)=\frac{I_n-S(x)^*S(y)}{x-y}
       =-2ia S(x)^*R(x)(H_1+(x+y)H_2)R(y) .
\]
The second identity follows by subtraction of inverses. In particular the rank of the associated integral operator on \(L^2(I,\mathbb C^n)\) is at most \(2n\), by factoring out the two right factors \(R(y)\) and \(yR(y)\). Its operator norm is at most 16. Indeed truncate to \(u<|x-y|<v\), \(v>|I|\). On this region it is the difference of two operators, the first with scalar kernel \(1/(x-y)\) times the identity, the second its conjugation by multiplication by \(S\). The first has norm at most 8 by extension by zero and Plancherel. Its line multiplier has size at most \(2|\int_u^v\sin(\xi z)\,dz/z|\le8\) by splitting at \(|\xi|z=1\) and integrating by parts beyond it. Now take \(u\to0\), with convergence in Hilbert–Schmidt norm for the difference because the untruncated kernel is continuous. Hence the trace norm is at most \(32n\).

For any such finite-rank continuous kernel the integral of the trace norm of the diagonal matrices is bounded by the trace norm of the operator. This follows by using its singular value expansion, whose left and right functions at nonzero singular values are continuous by the kernel formula. The finite expansion therefore holds everywhere. Each pair of unit functions costs at most 1 by Cauchy–Schwarz. On the diagonal our kernel gives
\[
           \int_I 2a\|R H' R\|_1\,dx\le32n.
\]
Write \(E_a={\bf1}_{|H|\le a}\). Multiplying by \(E_a(H-ia)\) on each side costs at most \(2a^2\). Thus
\[
                       \int_I\|E_a H' E_a\|_1\,dx\le 32na .         \tag{H3}
\]

The projection \(P\) is differentiable, for instance by integrating the inverse \( (z-H(x))^{-1}\) around the negative spectrum at fixed positive distance from both parts, as follows by the finite spectral theorem and the elementary residue integral. At a given \(x\), differentiate \(P^2=P\) and \([H,P]=0\) in a fixed basis diagonalizing \(H\) at \(x\). The only entries of \(P'\) are between negative and positive eigenvalues \(-u,v\), and there they are the entries of \(-H'/(u+v)\). For \(X\) each such entry is, up to sign, the corresponding entry of \([X,H]/(u+v)\). Split the pairs by \(\max(u,v)\) using \(a=2t,4t,\ldots\), upper endpoint \(a\) and lower endpoint \(a/2\) (including \(t\) in the first interval). Each piece is the disjoint union of at most two rectangles, according to whether \(u\) is in the current interval or smaller. Use
\[
                          (u+v)^{-2}=\int_0^\infty s e^{-su}e^{-sv}\,ds.
\]
The absolute contribution on a rectangle is at most \(4 a^{-2}\|[X,H]\|\,\|E_a H' E_a\|_1\) because the exponential on the larger side has norm at most \(e^{-sa/2}\), so trace duality applies to the resulting product. There are two orientations in the trace. By (H3) the integral thus costs at most \(512 n\sup\|[X,H]\|/a\) per scale. Sum the geometric series to get (H2).

## H.2. A finite quadratic pencil and a nonresonant patch

Write \(V=(\varepsilon-1)/\delta\), so \(0\le V\le1\), and let \(\mathcal L\) be its Fourier support with 0 included. Write \(\mathcal L_j\) for the set of sums of at most \(j\) members, including the empty sum. This is symmetric and has at most \((2N+1)^j\) members. Argue under failure of (H1). Then \(w\le 2\delta\) gives \(\delta<G^{-3}\). Set
\[
           t=w/8,\qquad \eta=K^{-1},\qquad a=K^{-2},
           \qquad I=[-a,a].
\]

Choose a unit vector \(e\) with
\[
 \begin{split}
 |e+u|&\ge 10\eta &&(u\in\mathcal L_{20}),\\
 \left||e+u|^2-|e+v|^2\right|&\ge 10\eta\,|u-v|
                         &&(u\ne v,\ u,v\in\mathcal L_{20}).         \tag{H4}
 \end{split}
\]
Indeed each second condition excludes probability at most \(5\eta\) for a uniform unit vector by uniform spherical height, after dividing the squares by \(|u-v|\). Each first one excludes at most \(100\eta^2\), by a cap of chordal radius \(20\eta\) about \(-\hat u\) for nonzero \(u\). The union bound is less than one by \(K\). Choose also a unit vector \(d\) for which every direction of \(e+u,\ u\in\mathcal L_{20}\), has cross product with \(d\) of length at least \(10\eta^{1/2}\). The two excluded caps have probability at most \(100\eta\) per direction by spherical height.

At each \(k\) in a reciprocal cell \(\mathcal B\), take the base Fourier labels \(p\in k+\Gamma^*\) in the set
\[
                  \mathcal F=\bigcup_{u\in\mathcal L_4}
                                      (\overline{B_2(0)}+u).
\]
There are three components on each retained label. The integrated dimension \(n(k)\) satisfies
\[
              \int_{\mathcal B}n(k)\,dk\le 110(2N+1)^4\le K            \tag{H5}
\]
by unfolding. The full electric pencil compressed to these labels at physical shift \(xe\) is
\[
 H(x)=A(x)-\delta V,\qquad
 A_p(x)=(|p+xe|^2-1)I_3-(p+xe)(p+xe)^{\mathsf T} .                 \tag{H6}
\]
Here \(V\) on a finite set means the compression of multiplication, with entries \(v_{p-p'}I_3\). Hats on the Fourier coefficients are suppressed. Use (H2) in the **physical component basis**, so this is quadratic.

The spectrum of (H6) misses \((-t,t)\). Suppose there is an eigenvalue \(\lambda\) there and a unit eigenvector \(u\). For \(1\le j\le4\) consider the labels outside the union of \(\overline{B_2(0)}+q\) for \(q\in\mathcal L_{j-1}\). On these labels the inverse of \(A_p(x)-\lambda\) has norm at most 2 since \(|p|>2\), including the longitudinal eigenvalue \(-1\) of \(A_p\). Thus the projection of \(u\) onto these labels has norm at most \((2\delta)^j\) by induction. Indeed their neighbors in a single multiplication are outside the previous union, taking the initial norm bound to be 1. On extending by zero the residual at energy 1 for \(C^2-\varepsilon\) in the notation of [NOTES.md](NOTES.md) is at most \(t+\delta(2\delta)^4\), since an omitted label can be reached only from the last such exterior. By (4) this is at least \(w/2\), a contradiction.

## H.3. The observable to be corrected

Let
\[
 \chi(p)=\left(1-16|p-e|^2/a^2\right)_+^8,\qquad
 X_0(p,x)=\chi(p)\left(I_3-\frac{(p+xe)(p+xe)^{\mathsf T}}{|p+xe|^2}\right).
\]
Outside the support use zero. We will prove the existence of a differentiable matrix
\[
            X=X_0+\delta X_1+\delta^2 X_2+\delta^3 X_3
\]
in the same finite space as (H6), satisfying
\[
        \|X-X_0\|+\|\partial_x(X-X_0)\|\le G\delta,\qquad
                         \|[H,X]\|\le G\delta^4.                    \tag{H7}
\]
The construction is algebraic and local in momentum, and gives bounds uniform in \(k\).

First we show how (H7) proves the theorem. At \(x=-a\), on the support of \(\chi\), the transverse eigenvalue of \(A\) is at most \(-a\). At \(x=a\) it is at least \(a\), by the triangle inequality. For a transverse unit vector on one such label, at the first endpoint its projection on \(1-P\) has norm at most \(\delta/a\), using \(\|(H-\lambda_0)v\|\le\delta\) for its free eigenvalue \(\lambda_0\le-a\). At the other endpoint its projection on \(P\) has the same bound. Consequently the decrease of \(\operatorname{tr}X_0 P\) between endpoints is at least \(1.5\sum_p\chi(p)\). Also \(\|\partial_x X_0(p,x)\|_1\le 8\chi(p)\) on each label, by differentiating the unit direction. The integral of \(\sum_p\chi(p)\) over \(k\) is at least \(10^{-4}a^3\) by integrating on \(|p-e|\le a/10\). From the product rule, (H5) and (H7),
\[
  10^{-5}a^3\le \int_{\mathcal B}dk\int_I |\operatorname{tr}X P'|\,dx
                         \le 512 K G\delta^4/t .
\]
For the first bound the endpoint and derivative errors from \(X-X_0\) sum to at most \(4KG\delta\), negligible since \(\delta<G^{-3}\). The last bound is (H2). This contradicts the assumed failure of (H1).

## H.4. Formal operations

Here we describe and bound the correction. Use the formal variable \(z\) for the contrast, and truncate all polynomial operations at degree 3, equivalently working modulo \(z^4\). No convergence of series of changes of basis is involved. We first work on Fourier labels before restriction to \(\mathcal F\).

A symbol of transfer \(q\) is a matrix \(B_q(p,x)\) acting from the input label \(p\) to the output \(p+q\). A term of degree \(j\) uses only transfers in \(\mathcal L_j\). In particular
\[
  [B_q,C_r](p,x)=B_q(p+r,x) C_r(p,x)-C_r(p+q,x) B_q(p,x).           \tag{H8}
\]
For a generator \(S\) of degree \(j\ge1\), with the factor \(z^j\) understood, use the operation
\[
         \exp(\operatorname{ad} S)T
            =T+[S,T]+\tfrac12[S,[S,T]]+\tfrac16[S,[S,[S,T]]].
\]
This preserves products modulo \(z^4\), by the ordinary binomial rule for the derivation \([S,\cdot]\). Its inverse changes \(S\) to \(-S\). We use a succession of these operations on \(A-z V\). After the operations the resulting formal matrix will commute with \(X_0\) near the patch. Apply the inverse operations to \(X_0\) in reverse order to get the required \(X\).

Here are conventions concerning locality. All products use walks of at most three original transfers. A commutator with a further \(V\) can use a fourth. A term involving \(X_0\) vanishes unless some label on such a walk lies in \(\operatorname{supp}\chi\). Therefore the labels for its calculation and for all coefficients of the Hamiltonian used along it are contained in the balls about \(e+u,\ u\in\mathcal L_{10}\), of radius \(a/4\) (even \(\mathcal L_4\) suffices for the original walks). We explain the count in more detail. A degree-\(j\) generator coefficient below uses the already computed degree-\(j\) Hamiltonian entry between the same two labels and fixed multipliers of the endpoints. Recursively inserting those coefficients in a product giving a term of degree \(i\le3\) uses at most \(i\) letters in total, by additivity of degrees. Commuting with \(A\) adds no letters. Each expanded entry is a sum over such walks with specified intermediate labels. Thus it suffices that the algebraic cancellation rules hold wherever a nonzero term of the commutator with the observable can be evaluated. All those walks lie inside \(\mathcal F\). There are no terms lost at its boundary.

For estimates we may use at these labels neighborhoods of radius up to \(\eta^2\) beyond the patch radius, with \(x\in I\). The first two separations (H4) still hold with \(5\eta\) in place of \(10\eta\), since the difference of squares divided by the transfer length varies by at most twice the displacement. The axis separation is at least \(5\sqrt\eta\) there. For example a vector of length at least \(10\eta\) changes direction by at most \(2(3\eta^2)/(10\eta)\) for these displacements. At each label use the orthonormal frame with last column \(\widehat{p+xe}\) and first column \(((p+xe)\times d)/|(p+xe)\times d|\), completing it by the cross product. This gives a pair of transverse components \(T\) and one longitudinal component \(L\). The zeroth-order diagonal in these frames has energies
\[
                 A_T(p)=|p+xe|^2-1,\qquad A_L(p)=-1.
\]
The observable \(X_0\) becomes \(\operatorname{diag}(\chi(p) I_2,0)\).

It is enough to regard the formulas as local formulas on these neighborhoods. Equivalently extend the frames by arbitrary orthonormal frames elsewhere (diagonalize the free matrix also at zero), and set any generator formula to zero where its denominator is too small for the indicated separation. The resulting global formal operations are legitimate for each fixed lattice, since there are finitely many nonzero transfers at every degree. Only their values on the indicated walks enter \(X\) and its commutator. No regularity of such extensions is used.

### Eliminating the cross-polarization entries

For each successive degree \(j=1,2,3\) remove all \(T,L\) and \(L,T\) blocks by one generator. If the degree-\(j\) coefficient there from \(p\) to \(p+q\) is \(D_{ab}\), take
\[
                S_{ab}=\frac{D_{ab}}{A_a(p+q)-A_b(p)}
                         \qquad (a\ne b,\quad a,b\in\{T,L\}).
\]
All other blocks of \(S\) are zero. The denominators have modulus at least \((5\eta)^2\). Thus \([S,A]_{ab}=-D_{ab}\). The operations preserve all lower degrees. No factors depending on the largest frequency need to be bounded, since the first commutator with \(A\) is always replaced by the removed term with minus sign.

On the patch this leaves two separate formal blocks through degree three. We need no further operations on the longitudinal block, since \(X_0\) is zero there. On the transverse block the first-order coefficient from \(p\) to \(p+q\) remains
\[
             -v_q F(p+q,x)^* F(p,x),                               \tag{H9}
\]
where \(F\) consists of the first two frame columns. In particular it is scalar plus an error of order \(|q|\), also after differentiation in \(p,x\). At transfer 0 it equals the constant \(-v_0 I_2\).

## H.5. The order of the transverse corrections

Order all pairs \((j,q)\) with \(1\le j\le3,\ q\in\mathcal L_j,\ q\ne0\) by **decreasing**
\[
                             |q|/4^{j-1},
\]
breaking ties arbitrarily. Work just on the transverse block. At each pair use one generator of this degree and transfer, taking \(D_q(p,x)\) to be the current degree-\(j\) coefficient there and setting
\[
             S_q(p,x)=
                \frac{D_q(p,x)}{2(p+xe)\cdot q+|q|^2} .              \tag{H10}
\]
By (H4) the denominator has modulus at least \(5\eta |q|\). Again \([S,A]=-D_q\) on this transfer. We can process a shift and its negative separately. These are formal products and individual operations need not be unitary.

An already removed coefficient cannot be regenerated. In fact any bracket of positive degrees \(i,j\), with respective transfers \(r,q\), produces a transfer with
\[
          \frac{|r+q|}{4^{i+j-1}}
                 \le (4^{-j}+4^{-i})
                   \max\big(|r|/4^{i-1},|q|/4^{j-1}\big).
\]
This is at most half the larger value. The same applies to further brackets with \(S_q\), including ones starting from \([S_q,A]=-D_q\). Inductively all terms still present have ordering value at most the one being processed (zero transfers have value zero). The final transverse coefficients have only zero transfer and hence commute with the scalar cutoff. Together with H.4 this proves formal commutation after applying the indicated inverse operations to \(X_0\).

### Cancellation of small divisors

We spell out why these formal steps yield uniformly bounded coefficients for \(X\), despite (H10). A coefficient is called scalar to first order in its transfer here if it has the form
\[
                      b(p,x) I_2 + |q|\,C(p,x)                       \tag{H11}
\]
at shift \(q\), with both terms bounded in the indicated smooth norms, and with the entire matrix also bounded. At \(q=0\) this requires an exactly scalar matrix. At a large shift one may simply take \(b=0\). Equation (H9) has this property by subtracting \(F(p,x)^* F(p,x)=I_2\) at short shifts and using the derivative of \(F\). This property is preserved in the first-order Hamiltonian, since each operation there only erases a coefficient.

Write \(S_q=B_q/|q|\) in (H10). The denominator in \(B_q\) has modulus at least \(5\eta\) and is affine with gradient bounded by 4, independently of the transfer length. To bound \([S_q,C_r]\), use (H8) in the form
\[
 \frac{1}{|q|}\left(
    (B_q(p+r)-B_q(p)) C_r(p)
      +[B_q(p),C_r(p)] + (C_r(p)-C_r(p+q)) B_q(p)
                    \right).                                      \tag{H12}
\]
Here \(x\) is fixed in the notation, and the middle bracket is just of two matrices at the same argument. For the first and third differences use one derivative for short shifts, or the two values for long ones. In every needed use of (H12) we have \(|r|\le 100|q|\). Also either \(B_q\) has (H11) or \(C_r\) has (H11). The middle term is therefore bounded after division as well. This argument applies with derivatives, by the product rule.

* In the forward operations a positive-degree \(i\) term being acted on has \(|r|/4^{i-1}\le |q|/4^{j-1}\). This holds also inside nested brackets as seen above. If \(j=1\), \(B_q\) has (H11). If \(j=2\), only \(i=1\) needs a bound, and its coefficient has (H11). If \(j=3\) only the commutator with \(A\) is needed. When computing the exponential by nested brackets, terms starting with \([S_q,A]\) use the same argument, including (H11) if the resulting degree is 1.
* In the reverse operations on \(X_0\), the initial bracket is with \(\chi I_2\). Its transfer-0 scalar nature permits (H12) for any \(j\). If \(j=1\) the result also has (H11), since it is the product of \(B_q\) with the scalar difference quotient of \(\chi\). These are the only contributions to the first-order transverse observable. All shifts in any positive-degree coefficient already formed are sums of at most three shifts of ordering value no greater than the current one. Thus \(|r|\le 3\cdot4^2 |q|\), also inside a nested bracket. The preceding check for \(j=1,2\) applies. At the very end we undo the three operations coupling \(T\) and \(L\), which have no small transfer denominators.

In particular this argument handles a small transfer obtained by cancellation of large shifts. Dividing arbitrary nonscalar entries of degree 2 by such a transfer causes no divergence in their brackets with first-order terms under this ordering. At degree 4 one would have to estimate a bracket of two terms of degree 2, for which this same reason does not apply.

## H.6. Explicit bounds on the formal calculation

We include details to bound constants in this local algebra. For a coefficient use the maximum of the operator norms of partial derivatives of total order up to \(k\le6\) in \(p,x\). For (H11) include these norms of \(b,C\) as well. We only need up to three successive difference estimates on any path of positive-degree brackets. Indeed, after replacing each \([S,A]\) by its specified degree-\(j\) coefficient, forming a Hamiltonian term of degree \(i\) uses at most \(i-1\) brackets on a single expanded term, not counting those replaced identities. This follows inductively since a bracket adds positive degrees, and the coefficient of a generator divided by its denominator uses the already formed term of its degree. A term of the observable of degree \(i\) similarly uses at most \(i\) brackets, counting the original cutoff as degree 0. Thus derivatives through order 5 on the original terms, with a loss of one at each bracket, suffice even to leave the first derivative at the end. The estimates of first-order scalar remainders in (H9) use one more initial frame derivative.

For differences or (H9) call a displacement short if of length at most \(\eta^2/20\). In each mean-value estimate the intermediate argument can be obtained by adding that displacement times a parameter to the original base point, translating the whole relevant walk by it. Evaluating the resulting formulas on the shifted walk can enlarge the required neighborhood by at most \(\eta^2/20\) per such use. Thus all derivative estimates fit in H.4's neighborhoods. For a longer displacement divide the sum of the two supremum bounds by \(\eta^2/20\) when estimating a difference quotient. If a shift in (H11) is long, taking \(b=0\) costs the same factor.

Here are conservative numerical bounds for the bookkeeping.

* Each frame and its derivatives through order 6 have bound \(K^{100}\). For a normalized linear vector \(v\) the derivatives of \(v/|v|\) of order \(j\le6\) cost at most \(10^{12}|v|^{-j}\) for directions of norm \(\le2\), by expanding the inverse square root of \(1+(2v\cdot h+h\cdot h)/|v|^2\). Use this for the two normalized columns in H.4 whose unnormalized lengths exceed \(\eta^2\), then a cross product. Derivatives of the reciprocal of \(A_T-A_L\) cost at most \(K^{100}\) as well, using \(|p+xe|^{-2}\) at the transverse end. Derivatives of the reciprocal of the normalized denominator in (H10) cost at most \(K^{100}\) by the affine formula. The cutoff and its derivatives through order 6 cost below \(K^{100}\) by the displayed polynomial. Hence (H9), including its scalar remainder, and all the initial frame coefficients of \(V\) have bounds \(\le K^{500}\) through order 5, since \(|v_q|\le1\).
* Each bracket on positive-order terms or with the observable, including formation of the generator from its coefficient, costs at most \(K^{1000}\) times the product of the two input bounds for one pair of transfers, losing one derivative. For (H12) this includes the factor 100 on relative shift sizes, \(40/\eta^2\) in a long difference, \(K^{100}\) for a normalized denominator and factors \(2^6\) from each product differentiation. For the middle commutator take the nonscalar remainder in just the factor having (H11), using the **entire** bound on the other factor. This also covers forming (H11) for the first-order observable by the scalar difference quotient, and the nonsingular operations of H.4 and their inverses.
* There are \(<K\) operations, even if the individual transfers in the three \(T,L\) operations are counted separately. At each degree the number of candidate shifts is \(<K\). For clarity, for a fixed transfer a current Hamiltonian coefficient of degree \(i\le3\) is the initial coefficient, possibly erased, plus the additions since its most recent erasure in that block. An erasure is just subtraction of that block by \([S,A]\). Each addition is a bracket or a nested bracket with at most three copies of the current generator, acting either on an earlier coefficient of positive degree or on \([S,A]\) after the first bracket. Thus for \(i\ge2\) there are at most \(K^{10}\) such summands before expanding inputs of lower degree, allowing choices of operation, block and up to four transfers. Their inputs have individual degrees \(<i\) summing to \(i\), after the replacement of \([S,A]\). This is why there is no iterated product of large constants over the number of operations. The bounds at degrees 1, 2, 3 can be taken as \(K^{1000},K^{10000},K^{100000}\), respectively, through order \(6-i\). At degree 2 the largest product of input bounds is \(K^{2000}\), and at degree 3 it is at most \(K^{11000}\). The three bracket costs and summation fit these choices. In the reverse operations the same count of additions per degree works, permitting now an initial input of degree 0 and generators through degree 3. Induction gives bounds \(K^{200000},K^{500000},K^{1000000}\) at the three degrees through derivative order \(5-i\). Indeed each term uses a smaller-degree observable and at most three generators with total degree at most 3. All required derivative orders are retained by the preceding bracket count, or by first bounding the fully expanded expression term by term.

Returning to the physical basis costs at most \(K^{300}\) by the frame bounds. Summing operator norms over shifts costs at most \(K\) since a single shift has norm bounded by the supremum of its entries in block norm. Thus the coefficients of \(X\) through degree 3 and their first derivatives have norm at most \(G/100\), also after restriction. Formal commutation cancels all coefficients through order 3 in the true commutator. The only remaining term is \(-\delta^4[V,X_3]\), with norm at most \(2\delta^4\|X_3\|\). This proves (H7) and completes the proof of (H1).

## H.7. Numerical checks and limits

**Numerical.** cayley_flux.py checks the rational kernel identity, rank, diagonal bound, (H3), the dyadic flux integrand and the outer-path estimate. The largest sampled integrated unitary speed divided by dimension was below 5.35. flux_patch.py tests (H4), the axis choice, the endpoint projection estimate, cutoff derivative and volume. polarization_series.py computes the formal operations on finite electric matrices, inspecting entries from a central label with all paths through order four included. It tests the fourth-order residual at several contrasts and the commutator cancellation in (H12). Examples include two almost coincident frequencies and two frequencies tending to zero together. At the smallest tested scale \(3\cdot10^{-5}\), in one case a generator exceeded 8400 in norm on the central columns. The first three observable corrections all stayed below .19 in that case. The largest lower-order commutation error was below \(2\cdot10^{-10}\). The tests use numerically resolved parameters, not the tiny asymptotic range of the explicit constant.

**Scope.** A formal removal in increasing frequency order would act with a \(1/|q|\) coefficient on larger transfers before they were removed. In (H12) this loses the key relative-size bound. Even with the descending order, the argument uses scalar structure at first order. It does not give arbitrarily high orders for the two polarizations.
