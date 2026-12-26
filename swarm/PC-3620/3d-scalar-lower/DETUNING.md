# Filtering the difference of free energies

**Summary [proved].** For arbitrary three-dimensional scalar media I get
\[
       \boxed{\quad W_3(\delta)\le
       10^{70}\delta^{5/3}(1+\log(1/\delta))^5 .\quad}                    \tag{F1}
\]
In particular \(W_3=o(\delta^p)\) for every \(p<5/3\). This note changes the comparison of a large cube with its subdivision in TWOSCALE.md. A continuous filter on momentum transfers generates a commutator. In the squared norm of a resolvent difference the common rotation cancels. The next term can be estimated in trace norm with *two* energy-localized factors. For large transfers their product is small. For small transfers one must first cancel two convolution products in the interior, and count the boundary errors using the shorter of the two transfers.

The proof uses AVERAGING.md and TWOSCALE.md. From NORMAL.md it uses just the elementary Fourier cutoff, strip norm estimate and free integral (N7), and the calculation proving (N6). It does not require the \(13/8\) result.

## 1. New scales [proved]

Put
\[
 \epsilon=27\delta,\quad L=1+\log(1/\epsilon),\quad
 R=\epsilon^{1/3},\quad r=\epsilon^{2/3},\quad
 s=r^2=\epsilon^2/r,\quad t=10^{65} L^5\epsilon^{5/3}.
\]
First assume \(\epsilon\le10^{-48}\) and \(t<s\). Use (B2)–(B6) of TWOSCALE.md with bound \(\epsilon\), the above scales, and the contradiction assumption \(g=(1-\delta)b/2>2t\) for a gap of relative width \(b\) normalized to midpoint 1. The normalized perturbation is \(-\delta V\). As before, \(t>\epsilon^2\), there are at most \(4L\) dyadic windows, and the Schur correction outside the annulus costs at most \(4\epsilon^2\).

In this proof subdivide each large cube by a **sharp** Cartesian grid of side \(r\), with an additional independent uniform offset. Include this expectation in all the brackets. In the notation of (B7)–(B13) the isometry \(C\) now just reorders the indices. Identify both spaces so that \(C=I\), \(D_f\) is the direct sum of the compressions of \(D\) to the new pieces and \(W_f=W\). The supports have diameter less than \(4r\). None of (B9), (B11) and (B13) requires the Lipschitz bound (B7). These three estimates continue to hold since (A8), the norm and support bounds, and the separation across a nonzero block of \(W\) all still apply.

We prove the following replacement for (B10):
\[
 \boxed{\quad \left\langle\|Q_z^{-1}\Delta_z(u)\|_2^2\right\rangle
              \le10^{60} L^4\,\frac{\epsilon^2 u}{r z},
        \qquad s\le z<1,\quad 0<u\le z .\quad}                           \tag{F2}
\]
Here \(Q_z=F_z(D_f)^{1/2}\), with the scalar filter from AVERAGING.md. The norm with subscript 2 is Hilbert-Schmidt, with subscript 1 trace norm, and with no subscript operator norm. The brackets integrate over the reciprocal cell, the shift \(k\) and both offsets with the conventions of TWOSCALE.md. Use the concentric shift boxes \(Q,Q^+,Q^{++}\) of half-lengths \(.01,.013,.016\), respectively. A subscript \(*\) omits the shift integral. We use \(d=d(k)\) for the diagonal of free energies, with entries \(d_p=|p+k|^2-1\).

### 1.1 Resolvent comparison sufficient for (F2)

Put \(Z=D_f-D\). For a pair with transfer \(q\), the probability of separation by the fine grid is at most \(3|q|/r\). Thus \(\langle M(Z)\rangle_*\le30\epsilon^2/r\) by (A2), tiling the annulus and Parseval. For \(z\ge\epsilon\), the proof of (B10) using (A5) at width \(z\) gives (F2) directly.

For \(s\le z\le\epsilon\) define
\[
     S_z(H)=z(H+i z)^{-1},\qquad X=S_z(D_f)-S_z(D).
\]
We will prove
\[
             \left\langle\|X\|_2^2\right\rangle_{Q^+}
                          \le10^{42}L^4 s .                               \tag{F3}
\]
This suffices. In every unit direction of differentiation in \(k\),
\[
 X=-S_z(D_f)Z S_z(D)/z,\qquad
 \partial X=-\big(S_z(D_f)(\partial d)X+X(\partial d) S_z(D)\big)/z .
\]
So \(z\|\partial X\|_2\le6\|X\|_2\). With \(P_u=P_u(D)\),
\[
 \|Q_z Z P_u\|_2=\|S_z(D_f) Z P_u\|_2\le\sqrt2 z\|X P_u\|_2 .
\]
Use (A4) with length parameter \(z\) on the adjoint of \(X\) and the estimate \(\|Q_z^{-1}\Delta_z(u)\|_2\le (6/z)\|Q_z ZP_u\|_2\) from the algebra in (B10). This gives (F2) since \(72\cdot10^5\cdot37\cdot10^{42}<10^{60}\).

## 2. A family of compressed Hamiltonians [proved]

Write \(B\) for the full convolution by the Fourier coefficients of \(-\delta V\). Use the spatial-frequency cutoffs \(B_a\) of NORMAL.md §1.1, which have norm at most \(\epsilon\) and transfers \(|q|\le4a\). The two families below use the same full-lattice matrices compressed either to the large cubes in the annulus or to their subdivisions. For a family of projections \(\Pi\) onto these pieces, write \([M]=\bigoplus_\Pi\Pi M\Pi\), specifying the choice when necessary.

Fix \(s\le z\le\epsilon\). For \(z\le\tau\le1\) use dyadic spatial cutoffs \(a_j=2^j r\), ending at the last one \(a_{\max}\le R\), which is greater than \(R/2\). Take
\[
   a=a(\tau)=\max\{a_j:\epsilon\sqrt{a_j}\le\tau\},
       \qquad \epsilon a/\tau\le\sqrt a\le\sqrt R\le10^{-8}.               \tag{F4}
\]
This is defined since \(\epsilon\sqrt r=s\). At a jump we also use its one-sided limits. In computations at a fixed scale let
\[
 b_0(v)=(1+v^2)^{-1},\quad f_0(v)=-2i v(1+v^2)^{-2},
 \quad v_q(p)=(d_{p+q}-d_p)/\tau,quad w_q=\widehat B_a(q)
\]
where \(w_q\) denotes the convolution coefficient. Define full matrices
\[
    A_{p+q,p}=w_q b_0(v_q(p)),\qquad
    F_{p+q,p}=\tau^{-1} w_q f_0(v_q(p)).
\]
Both are Hermitian, and \(\|A\|\le\epsilon\) by the formula
\[
         A=\tfrac12\int_{\mathbb R} e^{-|v|}
                          e^{ivd/\tau} B_a e^{-ivd/\tau}\,dv.
\]
On each open interval of constant \(a\), use a dot for differentiation in \(\log\tau\). Then
\[
          H=d+[A],\qquad \dot H=i[d,[F]]=i[H,[F]]-E,
                       \qquad E=i[[A],[F]].                             \tag{F5}
\]
The brackets with two arguments denote a commutator. In fact \(-v b_0'(v)=i v f_0(v)\). Set \(S=S_z(H)\). We have
\[
                      \dot S=i[S,[F]]+S E S/z .                           \tag{F6}
\]

### 2.1 Averaging with a moving perturbation

We give the details needed for both choices of compression. Define
\[
 \mathcal D(M)^2=\epsilon^{-1}
   \left\langle\|M G_\epsilon\|_2^2+
         \epsilon^2\sum_{j=1}^3\|(\partial_{k_j} M)G_\epsilon\|_2^2
   \right\rangle_{Q^{++}},
        \qquad G_\epsilon=(1+d^2/\epsilon^2)^{-1/2}.
\]
For \(M\) smooth in the shift and mapping from the appropriate indices to any finite direct sum, we have
\[
            \left\langle\|M S\|_2^2\right\rangle_{Q^+}
                        \le10^{10}z\,\mathcal D(M)^2 .                    \tag{F7}
\]
The same holds with \(S^*\), or for the unfiltered compressions with any fixed perturbation of norm \(\le\epsilon\).

To justify this extension of (N6), we only need (A3) on short segments, for (A4) at length parameter \(\epsilon\). In each piece take the direction \(e\) of a momentum in its large cube. Along \(k=k_0+x e\), the operator Taylor coefficients \(A_j\) of the perturbation about \(x=0\) satisfy
\[
                          \|A_j\|\le\epsilon(100a/\tau)^j .
\]
Indeed in the integral for \(A\), each derivative inserts a commutator with \(2iv\operatorname{diag}(p\cdot e)/\tau\) on the convolution. Its norm costs at most \(100|v|a/\tau\) by the strip proof of (N9), in rotated coordinates. The \(j\)-th absolute moment of \(e^{-|v|}/2\) is \(j!\). The series agrees with the entries on \(|x|\le\epsilon\) either by the rational formula or the derivative bounds and Taylor remainders. In particular
\[
                  \sum_{j\ge1}j\|A_j\|\epsilon^{j-1}<.001
\]
by (F4), and the slopes of ordered eigenvalues are between 1 and 3 with room.

As in (A3), at a fixed energy stack orthonormal bases over the distinct roots of these eigenvalues in a segment \(|x|\le\epsilon\) into \(Y\), with parameters on the diagonal of \(T\). In the divided difference argument, besides the constant diagonal \(B_1=\operatorname{diag}(2(p+k_0)\cdot e)\) and the scalar quadratic part, the new term is
\[
              \sum_{j\ge1}\sum_{i=0}^{j-1}
                  T^i Y^* A_j Y T^{j-1-i}.
\]
Its norm is at most \(.001\|Y\|^2\). The complete divided difference matrix, using derivatives at equal parameters, is block diagonal by parameter, with norm at most 3. More precisely if \(p_0\) determines \(e\), then \(B_1\) is within .1 of \(2|p_0|I\) on the boxes in use, and the diagonal blocks have norm at most \(2|p_0|+.11\). The quadratic part costs at most \(2\epsilon\|Y\|^2\). Therefore
\[
             (2|p_0|-.11)\|Y\|^2\le2|p_0|+.11,qquad \|Y\|^2<2 .
\]
This proves (A3) on the needed short segments by the same integration of inverse eigenvalues. The proof of (A4) with length \(\epsilon\) now applies between \(Q^+\) and \(Q^{++}\). The proof of (N6), with this \(H\) and \(l=\epsilon\), gives
\[
       \langle\|M P_u(H)\|_2^2\rangle_{Q^+}
                             \le10^8 u\mathcal D(M)^2\qquad(0<u\le\epsilon).
\]
Here \(\|\partial H\|\le3\) in unit directions by the same estimates. For (F7) expand the squared resolvent weight on \(|H|\le\epsilon\) using dyadic projections from \(z\) up to \(\epsilon\), truncating the last scale to \(\epsilon\). The sum of scale weights times widths is at most \(12 z\) by the geometric series as in (A7). On \(|H|>\epsilon\) bound it by \(2(z/\epsilon)^2 F_\epsilon(H)\le8(z/\epsilon)^2 G_\epsilon^2\) by (A5)'s comparison. This proves (F7). The adjoint case has identical weight.

### 2.2 Localized factors

We record useful consequences of (F7). Let \(Q_1\) denote a transfer size. Use dyadic groups \(Q_1/2<|q|\le Q_1\), starting with a group \(|q|\le s\) denoted by \(Q_1=s\), through \(4R\), ending as soon as all transfers are included. For a full matrix supported on such a group, consider entries of the form
\[
   w_q g(q) b_j(v_q(p))\quad\hbox{or}\quad w_q g(q) f_j(v_q(p)),\qquad
   b_j=b_0^{(j)}/j!,\quad f_j=f_0^{(j)}/j!,\quad |g(q)|\le1 .               \tag{F8}
\]
Here \(g(q)\) is independent of \(k\) and can include products of coordinate factors \(q_i/Q_1\). We can also use convolution coefficients of a difference of two cutoffs, with sum of squared moduli at most \(4\epsilon^2\), as long as \(\epsilon |q|/\tau\le1\) on the support. This holds for (F8) by (F4) and for the jumps to be used later.

Let \(M\) consist of restrictions of such entries, with columns in the large cubes and with possible further subdividing or indexing by pieces. All restrictions are independent of \(k\). Suppose for each fixed \(q\) the volume of input indices after tiling and averaging offsets, counted with multiplicity, is at most \(10^6\beta\). We use \(\beta=1\) for unrestricted annulus inputs. Then
\[
 \left\langle\|M S\|_2^2\right\rangle_{Q^+}
           \le10^{23} z\epsilon^2 (j+2)^4\beta\min(1,\tau/Q_1).             \tag{F9}
\]
For the full factor from \(F\), remember also the separate \(1/\tau\) in its definition. We also use (F9) for a left factor \(S M\) when the stated hypotheses hold for \(M^*\). The coefficient bounds are preserved on reversing a transfer and replacing \(v\) by \(-v\).

Here are the estimates for (F9). Using partial fractions at \(\pm i\) for \(b_0,f_0\) gives
\[
 |b_j(v)|,|f_j(v)|\le 2(j+1)(1+v^2)^{-1/2},\qquad
 |b'_j(v)|,|f'_j(v)|\le 2(j+1)(j+2)(1+v^2)^{-1/2}.
\]
The derivative in a shift coordinate adds the factor \(2|q|/\tau\) at most. For fixed \(p,q\) the shift integral
\[
    \int_{Q^{++}} G_\epsilon(p)^2(1+v_q(p)^2)^{-1}\,dk
                 \le 32\epsilon\min(1,\tau/Q_1).
\]
Indeed the first bound follows by integrating the free weight along the direction of \(p\), with derivative of the energy at least 1 and transverse area below 1. The other follows from (N7) with \(h=\epsilon\), multiplied by \(\tau^2\), and \(|q|>Q_1/2\). The first group needs only the first bound. With (F7) the numerical multiplier is bounded by
\(10^{10}\cdot10^6\cdot4\cdot32\cdot(4+3\cdot16)<10^{23}\).
This proof permits using a separate volume factor \(\beta_q\) for each transfer before summing its squared coefficient, and replacing the last minimum by \(\min(1,\tau/|q|)\) with the same constant, taking the minimum to be 1 at zero.

## 3. The trace estimate for the commutator [proved]

For each family of pieces and throughout the continuous portions of the path, we claim
\[
               \left\langle\|S E S\|_1\right\rangle_{Q^+}
                         \le10^{34} L^2 z\,\epsilon^2/r .                 \tag{F10}
\]
We first calculate with the full commutator and then estimate the difference caused by the boundaries.

### 3.1 Full-lattice products

Use transfer group sizes \(a_1,a_2\) as in (F8) for \(A\) and \(F\) respectively. If \(a_1a_2\ge .01\tau\), consider either order of multiplication. Compress the product on the outside only. For each piece factor it at the intermediate index, which may be outside. Use \(\|MN\|_1\le\|M\|_2\|N\|_2\) and Cauchy-Schwarz over pieces and averages. Each squared factor including the neighboring \(S\) is estimated by (F9) with \(j=0,\beta=1\), at an input or, on taking adjoints, an output in the piece. The resulting bound for the two products together is at most
\[
            10^{25}\frac{z\epsilon^2}{\sqrt{a_1a_2}}
                       \le10^{26}\frac{z\epsilon^2}{\sqrt\tau}.
\]
We used \(\min(1,\tau/a_j)\le\tau/a_j\) and the extra \(1/\tau\) on \(F\).

For \(a_1 a_2<.01\tau\), write \(q,\ell\) for transfers of \(A,F\), respectively. Put
\[
       Y=v_q(p+\ell),\qquad X_0=v_{\ell}(p),\qquad
       c=2q\cdot\ell/\tau.
\]
In the full commutator the contribution at input \(p\) and output \(p+q+\ell\), with these particular transfers, is \(w_q w_{\ell}/\tau\) times
\[
  b_0(Y) f_0(X_0)-b_0(Y-c) f_0(X_0+c)
      =-\sum_{m\ge1}\sum_{j=0}^m(-c)^j c^{m-j}\,b_j(Y) f_{m-j}(X_0).
                                                                         \tag{F11}
\]
Indeed the reversed product uses \(v_q(p)=Y-c\) and \(v_\ell(p+q)=X_0+c\). Its two coefficients are unchanged because the original perturbation is a convolution. The series converges since \(|c|\le .02\).

Each summand now has the correct arguments for a matrix product in the first order, with intermediate momentum \(p+\ell\). Expand \((q\cdot\ell)^m\) into \(3^m\) ordered coordinate products. Divide the factors belonging to \(q\) by \(a_1\) and those belonging to \(\ell\) by \(a_2\) as in (F8), restoring \((a_1a_2)^m\) in front. Apply (F9) and the same trace argument, bounding the sum over \(j\) with \((m+2)^5\). This gives
\[
   10^{23}\frac{z\epsilon^2}{\sqrt{a_1a_2}}
      \sum_{m\ge1}(m+2)^5(6a_1a_2/\tau)^m
       \le 10^{29}\frac{z\epsilon^2 \sqrt{a_1 a_2}}{\tau}
       \le 10^{29}\frac{z\epsilon^2}{\sqrt\tau}.
\]
For the series, the successive ratio is at most \(.06(4/3)^5<.26\), so the constant \(10^6\) times \(a_1a_2/\tau\) is ample. In both cases \(\sqrt\tau\ge r\).

### 3.2 Boundary products

For a piece \(\Pi\) the two additional products are, up to signs,
\[
              \Pi A(I-\Pi)F\Pi,\qquad \Pi F(I-\Pi)A\Pi .
\]
In each product both transfers must cross the boundary of the same piece. Put \(b=\min(a_1,a_2)\). The intermediate momentum is outside the piece and within \(b\) of its boundary. Insert this restriction on **both** factors at their common index.

For each transfer on either factor, with the outer index in the piece, the volume for (F9) is at most
\[
                          10^6\min(1,b/r).
\]
Indeed if \(b\ge r\) the outer index alone costs less than 9. Otherwise the intermediate index must lie within \(b\) of one of the two grids or the annulus boundary. For a fixed transfer the intermediate point is a translation of the outer point. The probability of lying in a grid strip is at most \(6b/r+600 b\), and the two annulus boundaries together have strip volume less than \(200 b\). Sum over outer indices by tiling, using the uniqueness of the piece containing each such index. This also works for the large cubes alone. Thus in the trace estimate, after taking the product of the two square roots from (F9), the boundary bound for these two products is
\[
            10^{25}\frac{z\epsilon^2}{\sqrt{a_1a_2}}\min(1,b/r)
                      \le10^{25} z\epsilon^2/r .
\]
This uses the shorter transfer on both sides even when the other transfer is much longer. Summing over at most \((4L)^2\) pairs of groups proves (F10).

## 4. Comparing the two resolvents [proved]

Use subscripts \(f\) for the fine compression. Denote the two compressed generators by \(F^c=[F]\) and \(F^c_f\), and put
\[
             X_\tau=S_f-S,\qquad m_\tau=\langle\|X_\tau\|_2^2\rangle_{Q^+}.
\]
The only entries of \(F^c_f-F^c\) cross fine boundaries. With the volume factor \(3|q|/r\) in (F9) for each transfer we have
\[
             \big\langle\|(F^c_f-F^c) S\|_2^2\big\rangle_{Q^+}
                \le10^{25}z\epsilon^2/(\tau r)\le10^{25}s.               \tag{F12}
\]
In detail the factor \(\tau^{-2}\) from the generator meets
\(\min(1,\tau/|q|)|q|/r\le\tau/r\). The two possible resolvent adjoints have identical squared weights. Subtract (F6) for the two compressions to obtain
\[
     \dot X_\tau=i[X_\tau,F^c_f]+i[S,F^c_f-F^c]+
                                  (S_f E_f S_f-S E S)/z .
\]
The first term has zero real pairing with \(X_\tau\) in Hilbert-Schmidt norm by cyclicity of trace and Hermiticity of \(F^c_f\). In the next term the norms of the two products are equal by normality of \(S\) and Hermiticity of the generator difference. Use (F12), Cauchy-Schwarz and \(\|X_\tau\|\le2\) for the trace-norm terms in (F10). This gives
\[
              |\dot m_\tau|\le 10^{14}\sqrt{s m_\tau}+10^{36} L^2 s .
                                                                         \tag{F13}
\]
Differentiation under the integrals on these intervals is legitimate by finite dimension with bounds for fixed lattice and positive \(z\).

### 4.1 Jumps and endpoints

At a jump from \(a\) to \(2a\), \(\tau=\epsilon\sqrt{2a}\). The filtered difference \(M\) of Hamiltonians has transfers of length at least \(a\) and at most \(8a\). By the resolvent identity and (F9) with the difference of the cutoff coefficients, each resolvent changes by a matrix with averaged squared norm at most
\[
       z^{-2}\langle\|M S\|_2^2\rangle_{Q^+}
              \le 10^{25}\epsilon^2\tau/(az)\le10^{26}s .
\]
Indeed \(a\ge r\), \(z\ge s\), and \(\tau/a\le\sqrt2\,\epsilon/\sqrt r=\sqrt2 r\). The derivative condition on transfers holds since the larger cutoff still satisfies (F4).

At the lower endpoint \(\tau=z\) apply the same argument to \(H_f-H\) with the crossing probability as in (F12). Here there is no generator denominator \(1/\tau\). This gives \(m_z\le10^{25}\epsilon^2/r\).

We also compare the resolvents at \(\tau=1\) to those for the actual unfiltered Hamiltonians. First removing the filter \(b_0\) costs an operator perturbation bounded by \(10^4 R^2\epsilon\). To see this, in the integral for \(A\) expand the conjugation through first order with a second derivative remainder. The linear term averages to zero. For each piece \(\Pi\), the double commutator of \(d\) with \(\Pi B_{a_{\max}}\Pi\) has norm bounded by \(10^4 R^2\epsilon\). Indeed the entries are supported on \(|d_p-d_{p'}|\le12R\) by the momentum cutoff and the momentum lengths below 1.4. Group indices into strips of width \(13R\) **in free energy**. The strip argument gives at most \(6\cdot13 R\) per commutator. The second moment of the exponential weight divided by two is 1. This proves the claimed perturbation bound. By (F7) for \(M=I\) we have \(\langle\|S\|_2^2\rangle_{Q^+}\le10^{12}z\), since the directional integral of the free weight is at most \(\pi\epsilon\) and the annulus volume is below 9. The squared change in the resolvent therefore costs at most
\(10^{20}R^4\epsilon^2/z\le10^{20}s\).

Finally add the remaining convolution \(B-B_{a_{\max}}\) to either compression. It has no entries at distances below \(R/2\), so \(\langle M([B-B_{a_{\max}}])\rangle_*\le18\epsilon^2/R\) with \(M\) as in (A2). For the difference of resolvents, bound the left resolvent weight by \(4G_\epsilon^2\) as in (A5), and use the second estimate of (A7) or its proof with \(G_\epsilon\) in place of \(G_\epsilon^{1/2}\). This costs at most
\[
               10^{15} L\,\frac{\epsilon^3}{R z}\le10^{15} L s
\]
in averaged squared norm, by the resolvent identity and \(R s^2=\epsilon^3\). These bounds also apply to the fine direct sum because the comparison and directional estimates apply to each block.

### 4.2 Completion of the comparison

Let \(M_*\) be the largest \(\sqrt{m_\tau}\) on the continuous path pieces, including both limits at the jumps and the additional endpoint comparisons. There are at most \(4L\) jumps and endpoint comparisons together, with each change in the resolvent difference having averaged root mean square norm at most \(10^{14}\sqrt{L s}\). Thus each changes the squared norm average by at most \(2 M_*\cdot10^{14}\sqrt{L s}\). Integrate (F13) over total log length at most \(2L\), starting at the lower endpoint. We obtain
\[
                M_*^2\le 10^{16} L^2 M_*\sqrt{s}+10^{38} L^3 s
                                   \le\tfrac12 M_*^2+10^{39} L^4 s .
\]
This proves (F3), and hence (F2).

## 5. Counting [proved]

Run (B12)–(B15) using (F2) instead of (B10). In (B14) the price for each error term is now
\[
                   10^{43}L^2\sqrt{uv}\,\epsilon^2/\sqrt r
                      =10^{43}L^2\sqrt{uv}\,\epsilon^{5/3}.
\]
Here (B11) has the factor \(10^{26}\), with the square root taken in the trace estimate. We have
\(\epsilon r=\epsilon^{5/3}\) and \(\epsilon^2 s/t\le\epsilon^{5/3}\) in the other two estimates. The \(16L^2\) pairs of windows and \(4L\) scales per pair, two error terms, two weights costing \(2/\sqrt{uv}\), and the constants in (B5) give an average large singular value count below \(10^{49}L^5\epsilon^{5/3}\). This is incompatible with (B3) and (B4), which give at least \(10^{-9}t/2\). Hence \(g\le2t\), giving \(b\le8t\).

For \(t\ge s\) with \(\epsilon\le10^{-48}\) use (U1), since \(8000\epsilon^{3/2}<s\) there. As \(8\cdot27^{5/3}<10^5\) this proves (F1) in the small range, and \(b\le4\delta\) proves it for \(27\delta>10^{-48}\).

## 6. Audit

**Numerical.** The tests in scripts/detuning.py check the scalar filter coefficients, the Taylor series and both orders of the full-lattice convolution, the determinant-free short-interval frame argument for three moving pencils, the differential identity and cancellation in (F13), the compressed boundary products, the resolvent difference and its derivative, and the scale comparisons. See detuning.out. For example, in the 45-mode models the differential identity residual was below \(2\cdot10^{-16}\) and the error in a separate log-step finite difference was below \(4\cdot10^{-11}\). These checks supplement normal_weights.py, joint_frames.py, two_scale.py and telescope.py for the estimates adopted from the other notes.

**Dependencies [proved as used].** No external estimates on matrix flows or scattering are used. The ingredients are derived here and in the companion proofs listed in §1. The operator bounds on momentum cutoffs are needed before the matrix variation in (F7). Merely bounding entries in modulus would not justify those operator bounds.

**Remaining gap [heuristic].** Two factors meet in (F10) at transfer product of order \(\tau\), where the interior cancellation estimate and the unexpanded product bound agree. That argument and the \(r^2\) threshold for the joint frame do not give an unrestricted quadratic upper bound.
